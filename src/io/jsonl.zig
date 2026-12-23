//! JSON Lines (`.jsonl` / `.ndjson`) reader and low-level streaming JSON writer.
//!
//! Designed for batch analysis logs, benchmark records, and scientific dataset
//! pipelines. The writer automatically sanitizes non-finite floats (`NaN`, `±Inf`)
//! to JSON `null` so scientific outputs are always valid RFC 8259 JSON.
//!
//! Zero external dependencies, WASM-safe.

const std = @import("std");
const Allocator = std.mem.Allocator;

/// Line-by-line JSONL / NDJSON iterator over an in-memory buffer.
pub const LineIterator = struct {
    lines: std.mem.SplitIterator(u8, .scalar),
    line_num: usize = 0,

    pub fn init(source: []const u8) LineIterator {
        return .{ .lines = std.mem.splitScalar(u8, source, '\n') };
    }

    /// Return the next non-empty trimmed JSON line, or `null` at EOF.
    pub fn nextRaw(self: *LineIterator) ?[]const u8 {
        while (self.lines.next()) |raw| {
            self.line_num += 1;
            const trimmed = std.mem.trim(u8, raw, " \t\r");
            if (trimmed.len == 0) continue;
            return trimmed;
        }
        return null;
    }

    /// Parse the next non-empty line into a typed Zig struct `T` via `std.json`.
    pub fn nextTyped(self: *LineIterator, comptime T: type, allocator: Allocator) !?std.json.Parsed(T) {
        const line = self.nextRaw() orelse return null;
        return try std.json.parseFromSlice(T, allocator, line, .{ .ignore_unknown_fields = true });
    }

    /// Parse the next non-empty line into a dynamic `std.json.Value`.
    pub fn nextValue(self: *LineIterator, allocator: Allocator) !?std.json.Parsed(std.json.Value) {
        const line = self.nextRaw() orelse return null;
        return try std.json.parseFromSlice(std.json.Value, allocator, line, .{});
    }
};

/// Compact streaming RFC 8259 JSON writer (no intermediate DOM allocation).
pub const JsonWriter = struct {
    out: *std.Io.Writer,
    depth: usize = 0,
    need_comma: [64]bool = @splat(false),

    pub fn init(out: *std.Io.Writer) JsonWriter {
        return .{ .out = out };
    }

    fn beforeValue(self: *JsonWriter) std.Io.Writer.Error!void {
        if (self.depth > 0 and self.need_comma[self.depth - 1]) {
            try self.out.writeByte(',');
        }
        if (self.depth > 0) self.need_comma[self.depth - 1] = true;
    }

    pub fn beginObject(self: *JsonWriter) std.Io.Writer.Error!void {
        try self.beforeValue();
        try self.out.writeByte('{');
        std.debug.assert(self.depth < self.need_comma.len);
        self.need_comma[self.depth] = false;
        self.depth += 1;
    }

    pub fn endObject(self: *JsonWriter) std.Io.Writer.Error!void {
        std.debug.assert(self.depth > 0);
        self.depth -= 1;
        try self.out.writeByte('}');
    }

    pub fn beginArray(self: *JsonWriter) std.Io.Writer.Error!void {
        try self.beforeValue();
        try self.out.writeByte('[');
        std.debug.assert(self.depth < self.need_comma.len);
        self.need_comma[self.depth] = false;
        self.depth += 1;
    }

    pub fn endArray(self: *JsonWriter) std.Io.Writer.Error!void {
        std.debug.assert(self.depth > 0);
        self.depth -= 1;
        try self.out.writeByte(']');
    }

    pub fn fieldKey(self: *JsonWriter, key: []const u8) std.Io.Writer.Error!void {
        std.debug.assert(self.depth > 0);
        if (self.need_comma[self.depth - 1]) {
            try self.out.writeByte(',');
        }
        try writeEscapedString(self.out, key);
        try self.out.writeByte(':');
        // Next value call belongs to this field, so suppress leading comma once.
        self.need_comma[self.depth - 1] = false;
    }

    pub fn writeNull(self: *JsonWriter) std.Io.Writer.Error!void {
        try self.beforeValue();
        try self.out.writeAll("null");
    }

    pub fn writeBool(self: *JsonWriter, v: bool) std.Io.Writer.Error!void {
        try self.beforeValue();
        try self.out.writeAll(if (v) "true" else "false");
    }

    pub fn writeInt(self: *JsonWriter, v: anytype) std.Io.Writer.Error!void {
        try self.beforeValue();
        try self.out.print("{d}", .{v});
    }

    /// Write a float, automatically emitting `null` for `NaN` or `±Inf`.
    pub fn writeFloat(self: *JsonWriter, v: f64) std.Io.Writer.Error!void {
        try self.beforeValue();
        if (!std.math.isFinite(v)) {
            try self.out.writeAll("null");
        } else {
            try self.out.print("{d}", .{v});
        }
    }

    pub fn writeString(self: *JsonWriter, s: []const u8) std.Io.Writer.Error!void {
        try self.beforeValue();
        try writeEscapedString(self.out, s);
    }

    pub fn fieldString(self: *JsonWriter, key: []const u8, s: []const u8) std.Io.Writer.Error!void {
        try self.fieldKey(key);
        try self.writeString(s);
    }

    pub fn fieldInt(self: *JsonWriter, key: []const u8, v: anytype) std.Io.Writer.Error!void {
        try self.fieldKey(key);
        try self.writeInt(v);
    }

    pub fn fieldFloat(self: *JsonWriter, key: []const u8, v: f64) std.Io.Writer.Error!void {
        try self.fieldKey(key);
        try self.writeFloat(v);
    }

    pub fn fieldBool(self: *JsonWriter, key: []const u8, v: bool) std.Io.Writer.Error!void {
        try self.fieldKey(key);
        try self.writeBool(v);
    }

    pub fn fieldNull(self: *JsonWriter, key: []const u8) std.Io.Writer.Error!void {
        try self.fieldKey(key);
        try self.writeNull();
    }

    /// Terminate a JSONL line with `\n`.
    pub fn endLine(self: *JsonWriter) std.Io.Writer.Error!void {
        try self.out.writeByte('\n');
    }
};

pub fn writeEscapedString(w: *std.Io.Writer, s: []const u8) std.Io.Writer.Error!void {
    try w.writeByte('"');
    for (s) |c| {
        switch (c) {
            '"' => try w.writeAll("\\\""),
            '\\' => try w.writeAll("\\\\"),
            '\n' => try w.writeAll("\\n"),
            '\r' => try w.writeAll("\\r"),
            '\t' => try w.writeAll("\\t"),
            0x08 => try w.writeAll("\\b"),
            0x0c => try w.writeAll("\\f"),
            else => {
                if (c < 0x20) {
                    try w.print("\\u{x:0>4}", .{c});
                } else {
                    try w.writeByte(c);
                }
            },
        }
    }
    try w.writeByte('"');
}

test "JsonWriter + LineIterator round-trip with NaN sanitization" {
    const alloc = std.testing.allocator;
    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();

    var jw = JsonWriter.init(&aw.writer);
    try jw.beginObject();
    try jw.fieldString("id", "1CRN");
    try jw.fieldInt("atoms", 327);
    try jw.fieldFloat("sasa", 2154.5);
    try jw.fieldFloat("bad", std.math.nan(f64));
    try jw.fieldKey("tags");
    try jw.beginArray();
    try jw.writeString("xray");
    try jw.writeString("quoted \"x\"");
    try jw.endArray();
    try jw.endObject();
    try jw.endLine();

    const Row = struct {
        id: []const u8,
        atoms: usize,
        sasa: f64,
        bad: ?f64,
        tags: []const []const u8,
    };

    var it = LineIterator.init(aw.written());
    var parsed = (try it.nextTyped(Row, alloc)).?;
    defer parsed.deinit();
    try std.testing.expectEqualStrings("1CRN", parsed.value.id);
    try std.testing.expectEqual(@as(usize, 327), parsed.value.atoms);
    try std.testing.expectApproxEqAbs(@as(f64, 2154.5), parsed.value.sasa, 1e-6);
    try std.testing.expectEqual(@as(?f64, null), parsed.value.bad);
    try std.testing.expectEqualStrings("quoted \"x\"", parsed.value.tags[1]);
    try std.testing.expectEqual(@as(?[]const u8, null), it.nextRaw());
}
