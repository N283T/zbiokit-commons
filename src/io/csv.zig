//! RFC 4180 compliant CSV / TSV streaming reader, header-indexed table loader, and writer.
//!
//! Handles quoted fields, embedded commas/tabs/newlines, `""` quote escaping,
//! CRLF/LF line endings, and UTF-8 BOM. Zero external dependencies, WASM-safe.

const std = @import("std");
const Allocator = std.mem.Allocator;

pub const Error = error{
    UnterminatedQuote,
} || Allocator.Error;

pub const Options = struct {
    delimiter: u8 = ',',
    quote: u8 = '"',
    /// Strip a leading UTF-8 BOM (`\xEF\xBB\xBF`) if present.
    strip_bom: bool = true,
};

/// Streaming row reader reusing internal buffers across rows.
pub const RowIterator = struct {
    allocator: Allocator,
    source: []const u8,
    pos: usize,
    opts: Options,
    fields: std.ArrayList([]const u8) = .empty,
    scratch: std.ArrayList(u8) = .empty,
    /// Temporary spans `(start, len)` into `scratch` or `source` so `scratch` reallocations
    /// never invalidate field slices.
    spans: std.ArrayList(Span) = .empty,

    const Span = struct {
        start: usize,
        len: usize,
        in_scratch: bool,
    };

    pub fn init(allocator: Allocator, source_in: []const u8, opts: Options) RowIterator {
        const src = if (opts.strip_bom and std.mem.startsWith(u8, source_in, "\xef\xbb\xbf"))
            source_in[3..]
        else
            source_in;
        return .{
            .allocator = allocator,
            .source = src,
            .pos = 0,
            .opts = opts,
        };
    }

    pub fn deinit(self: *RowIterator) void {
        self.fields.deinit(self.allocator);
        self.scratch.deinit(self.allocator);
        self.spans.deinit(self.allocator);
        self.* = undefined;
    }

    /// Parse the next row. Returned slice and any unescaped strings remain valid
    /// until the next call to `next()` or `deinit()`.
    pub fn next(self: *RowIterator) Error!?[]const []const u8 {
        if (self.pos >= self.source.len) return null;

        self.fields.clearRetainingCapacity();
        self.scratch.clearRetainingCapacity();
        self.spans.clearRetainingCapacity();

        const src = self.source;
        const delim = self.opts.delimiter;
        const quote = self.opts.quote;

        while (true) {
            if (self.pos < src.len and src[self.pos] == quote) {
                // Quoted field.
                self.pos += 1;
                const s_start = self.scratch.items.len;
                var closed = false;
                while (self.pos < src.len) {
                    const c = src[self.pos];
                    self.pos += 1;
                    if (c == quote) {
                        if (self.pos < src.len and src[self.pos] == quote) {
                            try self.scratch.append(self.allocator, quote);
                            self.pos += 1;
                        } else {
                            closed = true;
                            break;
                        }
                    } else {
                        try self.scratch.append(self.allocator, c);
                    }
                }
                if (!closed) return error.UnterminatedQuote;
                try self.spans.append(self.allocator, .{
                    .start = s_start,
                    .len = self.scratch.items.len - s_start,
                    .in_scratch = true,
                });
                // Consume delimiter or line break.
                if (self.pos < src.len) {
                    if (src[self.pos] == delim) {
                        self.pos += 1;
                        continue;
                    }
                    if (src[self.pos] == '\r') self.pos += 1;
                    if (self.pos < src.len and src[self.pos] == '\n') self.pos += 1;
                }
                break;
            } else {
                // Unquoted field (zero-copy slice into `source`).
                const f_start = self.pos;
                while (self.pos < src.len and
                    src[self.pos] != delim and
                    src[self.pos] != '\n' and
                    src[self.pos] != '\r')
                {
                    self.pos += 1;
                }
                try self.spans.append(self.allocator, .{
                    .start = f_start,
                    .len = self.pos - f_start,
                    .in_scratch = false,
                });
                if (self.pos < src.len and src[self.pos] == delim) {
                    self.pos += 1;
                    continue;
                }
                if (self.pos < src.len and src[self.pos] == '\r') self.pos += 1;
                if (self.pos < src.len and src[self.pos] == '\n') self.pos += 1;
                break;
            }
        }

        try self.fields.ensureTotalCapacity(self.allocator, self.spans.items.len);
        for (self.spans.items) |sp| {
            const slice = if (sp.in_scratch)
                self.scratch.items[sp.start .. sp.start + sp.len]
            else
                src[sp.start .. sp.start + sp.len];
            self.fields.appendAssumeCapacity(slice);
        }
        return self.fields.items;
    }
};

/// In-memory CSV/TSV table with header column lookup.
pub const Table = struct {
    arena: std.heap.ArenaAllocator,
    headers: []const []const u8,
    rows: []const []const []const u8,

    pub fn deinit(self: *Table) void {
        self.arena.deinit();
        self.* = undefined;
    }

    pub fn colIndex(self: *const Table, name: []const u8) ?usize {
        for (self.headers, 0..) |h, i| {
            if (std.mem.eql(u8, h, name)) return i;
        }
        return null;
    }

    pub fn get(self: *const Table, row: usize, col_name: []const u8) ?[]const u8 {
        if (row >= self.rows.len) return null;
        const ci = self.colIndex(col_name) orelse return null;
        if (ci >= self.rows[row].len) return null;
        return self.rows[row][ci];
    }

    pub fn parse(allocator: Allocator, source: []const u8, opts: Options) Error!Table {
        var arena = std.heap.ArenaAllocator.init(allocator);
        errdefer arena.deinit();
        const aa = arena.allocator();

        var it = RowIterator.init(allocator, source, opts);
        defer it.deinit();

        const hdr_raw = (try it.next()) orelse {
            return .{ .arena = arena, .headers = &.{}, .rows = &.{} };
        };
        const headers = try dupeRow(aa, hdr_raw);

        var rows: std.ArrayList([]const []const u8) = .empty;
        while (try it.next()) |r| {
            // Skip trailing empty line with a single empty field.
            if (r.len == 1 and r[0].len == 0 and it.pos >= it.source.len) break;
            try rows.append(aa, try dupeRow(aa, r));
        }

        return .{
            .arena = arena,
            .headers = headers,
            .rows = rows.items,
        };
    }

    fn dupeRow(aa: Allocator, raw: []const []const u8) Allocator.Error![]const []const u8 {
        const out = try aa.alloc([]const u8, raw.len);
        for (raw, 0..) |f, i| out[i] = try aa.dupe(u8, f);
        return out;
    }
};

/// RFC 4180 CSV/TSV writer with automatic quoting and quote-doubling.
pub const Writer = struct {
    out: *std.Io.Writer,
    opts: Options = .{},

    pub fn init(out: *std.Io.Writer, opts: Options) Writer {
        return .{ .out = out, .opts = opts };
    }

    pub fn writeRow(self: *Writer, fields: []const []const u8) std.Io.Writer.Error!void {
        for (fields, 0..) |field, i| {
            if (i > 0) try self.out.writeByte(self.opts.delimiter);
            try self.writeField(field);
        }
        try self.out.writeByte('\n');
    }

    pub fn writeField(self: *Writer, field: []const u8) std.Io.Writer.Error!void {
        var needs_q = false;
        for (field) |c| {
            if (c == self.opts.delimiter or c == self.opts.quote or c == '\n' or c == '\r') {
                needs_q = true;
                break;
            }
        }
        if (!needs_q) {
            try self.out.writeAll(field);
            return;
        }
        try self.out.writeByte(self.opts.quote);
        for (field) |c| {
            if (c == self.opts.quote) try self.out.writeByte(self.opts.quote);
            try self.out.writeByte(c);
        }
        try self.out.writeByte(self.opts.quote);
    }
};

test "CSV RFC 4180 quotes, embedded newlines, BOM, TSV, and writer round-trip" {
    const alloc = std.testing.allocator;
    const src = "\xef\xbb\xbfid,smiles,note\r\n1,\"CC(=O)O\",\"acetic, \"\"acid\"\"\nline2\"\r\n2,CCO,\r\n";

    var tbl = try Table.parse(alloc, src, .{});
    defer tbl.deinit();
    try std.testing.expectEqual(@as(usize, 2), tbl.rows.len);
    try std.testing.expectEqualStrings("CC(=O)O", tbl.get(0, "smiles").?);
    try std.testing.expectEqualStrings("acetic, \"acid\"\nline2", tbl.get(0, "note").?);
    try std.testing.expectEqualStrings("", tbl.get(1, "note").?);

    // Round-trip through Writer.
    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();
    var w = Writer.init(&aw.writer, .{});
    try w.writeRow(tbl.headers);
    for (tbl.rows) |r| try w.writeRow(r);

    var tbl2 = try Table.parse(alloc, aw.written(), .{});
    defer tbl2.deinit();
    try std.testing.expectEqualStrings("acetic, \"acid\"\nline2", tbl2.get(0, "note").?);

    // TSV mode.
    var tsv_tbl = try Table.parse(alloc, "a\tb\n1\t2\n", .{ .delimiter = '\t' });
    defer tsv_tbl.deinit();
    try std.testing.expectEqualStrings("2", tsv_tbl.get(0, "b").?);
}
