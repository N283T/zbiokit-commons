//! Zero-copy POSIX USTAR / PAX TAR archive reader and writer.
//!
//! Combines cleanly with `io/compress.zig` (`decompressMaybeSlice`) to stream
//! `.tar`, `.tar.gz`, `.tar.zst`, and `.tar.lz4` structure collections (such as
//! AlphaFold DB proteomes and PDB batch archives).
//!
//! Zero external dependencies, WASM-safe.

const std = @import("std");

pub const Error = error{
    CorruptTar,
    ChecksumMismatch,
    NameTooLong,
    SizeTooLarge,
};

pub const EntryType = enum(u8) {
    file = '0',
    hardlink = '1',
    symlink = '2',
    char_dev = '3',
    block_dev = '4',
    directory = '5',
    fifo = '6',
    pax_header = 'x',
    pax_global = 'g',
    gnu_longname = 'L',
    _,
};

pub const Entry = struct {
    /// Entry path (for USTAR entries without prefix or GNU/PAX long names, points directly
    /// into the archive buffer; for USTAR prefix+name, formatted into `Iterator.path_buf`).
    name: []const u8,
    size: u64,
    mode: u32,
    mtime: u64,
    entry_type: EntryType,
    /// Payload bytes borrowing directly from the TAR buffer.
    data: []const u8,
};

fn trimNullSpace(s: []const u8) []const u8 {
    var end = s.len;
    while (end > 0 and (s[end - 1] == 0 or s[end - 1] == ' ')) end -= 1;
    var start: usize = 0;
    while (start < end and s[start] == ' ') start += 1;
    return s[start..end];
}

fn parseOctalOrBase256(field: []const u8) Error!u64 {
    if (field.len > 0 and (field[0] & 0x80) != 0) {
        // GNU base-256 big-endian encoding.
        var v: u64 = field[0] & 0x7f;
        for (field[1..]) |b| v = (v << 8) | b;
        return v;
    }
    const s = trimNullSpace(field);
    if (s.len == 0) return 0;
    return std.fmt.parseInt(u64, s, 8) catch return error.CorruptTar;
}

fn verifyHeaderChecksum(hdr: *const [512]u8) Error!void {
    const stored = try parseOctalOrBase256(hdr[148..156]);
    var unsigned_sum: u64 = 0;
    var signed_sum: i64 = 0;
    for (hdr, 0..) |b, i| {
        const eff: u8 = if (i >= 148 and i < 156) ' ' else b;
        unsigned_sum += eff;
        signed_sum += @as(i8, @bitCast(eff));
    }
    if (unsigned_sum != stored and @as(u64, @bitCast(signed_sum)) != stored) {
        return error.ChecksumMismatch;
    }
}

fn isZeroBlock(blk: *const [512]u8) bool {
    for (blk) |b| if (b != 0) return false;
    return true;
}

/// Zero-copy streaming iterator over entries in an in-memory TAR archive.
pub const Iterator = struct {
    data: []const u8,
    pos: usize = 0,
    path_buf: [512]u8 = undefined,

    pub fn init(data: []const u8) Iterator {
        return .{ .data = data, .pos = 0 };
    }

    pub fn next(self: *Iterator) Error!?Entry {
        var pax_path: ?[]const u8 = null;
        var pax_size: ?u64 = null;
        var gnu_name: ?[]const u8 = null;

        while (self.pos + 512 <= self.data.len) {
            const hdr: *const [512]u8 = self.data[self.pos..][0..512];
            self.pos += 512;
            if (isZeroBlock(hdr)) return null;

            try verifyHeaderChecksum(hdr);

            const raw_size = try parseOctalOrBase256(hdr[124..136]);
            const mode: u32 = @truncate(try parseOctalOrBase256(hdr[100..108]));
            const mtime = try parseOctalOrBase256(hdr[136..148]);
            const type_byte = hdr[156];
            const entry_type: EntryType = if (type_byte == 0) .file else @fromBackingInt(@intCast(type_byte));

            const size = pax_size orelse raw_size;
            const size_usize = std.math.cast(usize, size) orelse return error.CorruptTar;
            const padded = (size_usize + 511) & ~@as(usize, 511);
            if (padded > self.data.len - self.pos) return error.CorruptTar;

            const payload = self.data[self.pos .. self.pos + size_usize];
            self.pos += padded;

            if (entry_type == .pax_header) {
                parsePaxRecords(payload, &pax_path, &pax_size);
                continue;
            }
            if (entry_type == .pax_global) {
                continue;
            }
            if (entry_type == .gnu_longname) {
                gnu_name = trimNullSpace(payload);
                continue;
            }

            const name = if (pax_path) |pp|
                pp
            else if (gnu_name) |gn|
                gn
            else blk: {
                const base = trimNullSpace(hdr[0..100]);
                const prefix = trimNullSpace(hdr[345..500]);
                if (prefix.len > 0) {
                    const total = prefix.len + 1 + base.len;
                    if (total > self.path_buf.len) return error.NameTooLong;
                    @memcpy(self.path_buf[0..prefix.len], prefix);
                    self.path_buf[prefix.len] = '/';
                    @memcpy(self.path_buf[prefix.len + 1 .. total], base);
                    break :blk self.path_buf[0..total];
                }
                break :blk base;
            };

            return .{
                .name = name,
                .size = size,
                .mode = mode,
                .mtime = mtime,
                .entry_type = entry_type,
                .data = payload,
            };
        }
        return null;
    }
};

fn parsePaxRecords(payload: []const u8, path_out: *?[]const u8, size_out: *?u64) void {
    var pos: usize = 0;
    while (pos < payload.len) {
        const sp = std.mem.indexOfScalarPos(u8, payload, pos, ' ') orelse break;
        const rec_len = std.fmt.parseInt(usize, payload[pos..sp], 10) catch break;
        if (rec_len == 0 or pos + rec_len > payload.len) break;
        const body = std.mem.trimEnd(u8, payload[sp + 1 .. pos + rec_len], "\n");
        if (std.mem.indexOfScalar(u8, body, '=')) |eq| {
            const k = body[0..eq];
            const v = body[eq + 1 ..];
            if (std.mem.eql(u8, k, "path")) {
                path_out.* = v;
            } else if (std.mem.eql(u8, k, "size")) {
                size_out.* = std.fmt.parseInt(u64, v, 10) catch null;
            }
        }
        pos += rec_len;
    }
}

/// POSIX USTAR TAR writer.
pub const Writer = struct {
    out: *std.Io.Writer,

    pub fn init(out: *std.Io.Writer) Writer {
        return .{ .out = out };
    }

    pub fn writeFile(self: *Writer, name: []const u8, data: []const u8, mode: u32, mtime: u64) (Error || std.Io.Writer.Error)!void {
        if (name.len > 100) return error.NameTooLong;
        var hdr: [512]u8 = @splat(0);
        @memcpy(hdr[0..name.len], name);
        writeOctal(hdr[100..108], mode);
        writeOctal(hdr[108..116], 0);
        writeOctal(hdr[116..124], 0);
        writeOctal(hdr[124..136], data.len);
        writeOctal(hdr[136..148], mtime);
        @memset(hdr[148..156], ' ');
        hdr[156] = '0';
        @memcpy(hdr[257..263], "ustar\x00");
        @memcpy(hdr[263..265], "00");

        var sum: u64 = 0;
        for (hdr) |b| sum += b;
        writeOctal(hdr[148..155], sum);
        hdr[155] = ' ';

        try self.out.writeAll(&hdr);
        try self.out.writeAll(data);
        const rem = data.len % 512;
        if (rem != 0) try self.out.splatByteAll(0, 512 - rem);
    }

    /// Write the two trailing 512-byte zero blocks marking end-of-archive.
    pub fn finish(self: *Writer) std.Io.Writer.Error!void {
        try self.out.splatByteAll(0, 1024);
    }
};

fn writeOctal(buf: []u8, val_in: u64) void {
    var val = val_in;
    buf[buf.len - 1] = 0;
    var i: usize = buf.len - 1;
    while (i > 0) {
        i -= 1;
        buf[i] = '0' + @as(u8, @intCast(val & 7));
        val >>= 3;
    }
}

test "TAR writer and zero-copy Iterator round-trip" {
    const alloc = std.testing.allocator;
    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();

    var tw = Writer.init(&aw.writer);
    try tw.writeFile("structures/1crn.pdb", "ATOM 1\n", 0o644, 1700000000);
    try tw.writeFile("meta.json", "{\"ok\":true}\n", 0o644, 1700000001);
    try tw.finish();

    var it = Iterator.init(aw.written());
    const e1 = (try it.next()).?;
    try std.testing.expectEqualStrings("structures/1crn.pdb", e1.name);
    try std.testing.expectEqualStrings("ATOM 1\n", e1.data);
    try std.testing.expectEqual(@as(u32, 0o644), e1.mode);

    const e2 = (try it.next()).?;
    try std.testing.expectEqualStrings("meta.json", e2.name);
    try std.testing.expectEqualStrings("{\"ok\":true}\n", e2.data);
    try std.testing.expectEqual(@as(?Entry, null), try it.next());
}
