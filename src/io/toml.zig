//! Lightweight TOML 1.0 configuration & manifest parser.
//!
//! Supports tables (`[section]`, `[a.b]`), arrays of tables (`[[items]]`),
//! dotted keys, basic/literal strings (including escapes), integers (decimal,
//! hex, underscores), floats (`inf`, `nan`), booleans, arrays (multi-line),
//! and inline tables (`{ k = v }`).
//!
//! Zero external dependencies, WASM-safe.

const std = @import("std");
const Allocator = std.mem.Allocator;

pub const Error = error{
    UnexpectedEof,
    SyntaxError,
    UnterminatedString,
    InvalidEscape,
    InvalidNumber,
    DuplicateKey,
    TypeConflict,
} || Allocator.Error;

pub const Value = union(enum) {
    string: []const u8,
    integer: i64,
    float: f64,
    boolean: bool,
    array: []Value,
    table: Table,
};

pub const Entry = struct {
    key: []const u8,
    value: Value,
};

pub const Table = struct {
    entries: []Entry = &.{},

    pub fn get(self: Table, key: []const u8) ?Value {
        for (self.entries) |e| {
            if (std.mem.eql(u8, e.key, key)) return e.value;
        }
        return null;
    }

    /// Look up a dotted path such as `"classifier.probe_radius"`.
    pub fn getPath(self: Table, path: []const u8) ?Value {
        var cur: Value = .{ .table = self };
        var it = std.mem.splitScalar(u8, path, '.');
        while (it.next()) |part| {
            if (cur != .table) return null;
            cur = cur.table.get(part) orelse return null;
        }
        return cur;
    }

    pub fn getString(self: Table, path: []const u8) ?[]const u8 {
        const v = self.getPath(path) orelse return null;
        return if (v == .string) v.string else null;
    }

    pub fn getInt(self: Table, path: []const u8) ?i64 {
        const v = self.getPath(path) orelse return null;
        return if (v == .integer) v.integer else null;
    }

    pub fn getFloat(self: Table, path: []const u8) ?f64 {
        const v = self.getPath(path) orelse return null;
        return switch (v) {
            .float => |f| f,
            .integer => |i| @floatFromInt(i),
            else => null,
        };
    }

    pub fn getBool(self: Table, path: []const u8) ?bool {
        const v = self.getPath(path) orelse return null;
        return if (v == .boolean) v.boolean else null;
    }
};

pub const Document = struct {
    arena: std.heap.ArenaAllocator,
    root: Table,

    pub fn deinit(self: *Document) void {
        self.arena.deinit();
        self.* = undefined;
    }

    pub fn getPath(self: *const Document, path: []const u8) ?Value {
        return self.root.getPath(path);
    }

    pub fn getString(self: *const Document, path: []const u8) ?[]const u8 {
        return self.root.getString(path);
    }

    pub fn getInt(self: *const Document, path: []const u8) ?i64 {
        return self.root.getInt(path);
    }

    pub fn getFloat(self: *const Document, path: []const u8) ?f64 {
        return self.root.getFloat(path);
    }

    pub fn getBool(self: *const Document, path: []const u8) ?bool {
        return self.root.getBool(path);
    }
};

// Mutable builder node converted to immutable `Value` on completion.
const Node = union(enum) {
    string: []const u8,
    integer: i64,
    float: f64,
    boolean: bool,
    array: std.ArrayList(*Node),
    table: TableBuilder,
};

const TableBuilder = struct {
    keys: std.ArrayList([]const u8) = .empty,
    vals: std.ArrayList(*Node) = .empty,

    fn find(self: *TableBuilder, key: []const u8) ?*Node {
        for (self.keys.items, 0..) |k, i| {
            if (std.mem.eql(u8, k, key)) return self.vals.items[i];
        }
        return null;
    }

    fn putNew(self: *TableBuilder, aa: Allocator, key: []const u8, node: *Node) Error!void {
        if (self.find(key) != null) return error.DuplicateKey;
        try self.keys.append(aa, key);
        try self.vals.append(aa, node);
    }

    fn getOrCreateSubtable(self: *TableBuilder, aa: Allocator, key: []const u8) Error!*TableBuilder {
        if (self.find(key)) |existing| {
            return switch (existing.*) {
                .table => |*t| t,
                .array => |arr| blk: {
                    if (arr.items.len == 0) return error.TypeConflict;
                    const last = arr.items[arr.items.len - 1];
                    if (last.* != .table) return error.TypeConflict;
                    break :blk &last.table;
                },
                else => error.TypeConflict,
            };
        }
        const n = try aa.create(Node);
        n.* = .{ .table = .{} };
        try self.keys.append(aa, key);
        try self.vals.append(aa, n);
        return &n.table;
    }
};

const Parser = struct {
    aa: Allocator,
    src: []const u8,
    pos: usize = 0,

    fn skipWs(self: *Parser) void {
        while (self.pos < self.src.len and (self.src[self.pos] == ' ' or self.src[self.pos] == '\t')) {
            self.pos += 1;
        }
    }

    fn skipWsAndComments(self: *Parser) void {
        while (self.pos < self.src.len) {
            switch (self.src[self.pos]) {
                ' ', '\t', '\r', '\n' => self.pos += 1,
                '#' => {
                    while (self.pos < self.src.len and self.src[self.pos] != '\n') self.pos += 1;
                },
                else => break,
            }
        }
    }

    fn skipRestOfLine(self: *Parser) Error!void {
        self.skipWs();
        if (self.pos >= self.src.len) return;
        if (self.src[self.pos] == '#') {
            while (self.pos < self.src.len and self.src[self.pos] != '\n') self.pos += 1;
        }
        if (self.pos < self.src.len) {
            if (self.src[self.pos] == '\r') self.pos += 1;
            if (self.pos < self.src.len and self.src[self.pos] == '\n') {
                self.pos += 1;
            } else if (self.pos < self.src.len) {
                return error.SyntaxError;
            }
        }
    }

    fn parseKeySegment(self: *Parser) Error![]const u8 {
        self.skipWs();
        if (self.pos >= self.src.len) return error.UnexpectedEof;
        if (self.src[self.pos] == '"') return self.parseBasicString();
        if (self.src[self.pos] == '\'') return self.parseLiteralString();
        const start = self.pos;
        while (self.pos < self.src.len) {
            const c = self.src[self.pos];
            if (std.ascii.isAlphanumeric(c) or c == '_' or c == '-') {
                self.pos += 1;
            } else break;
        }
        if (self.pos == start) return error.SyntaxError;
        return self.src[start..self.pos];
    }

    fn parseDottedKey(self: *Parser) Error![][]const u8 {
        var parts: std.ArrayList([]const u8) = .empty;
        while (true) {
            try parts.append(self.aa, try self.parseKeySegment());
            self.skipWs();
            if (self.pos < self.src.len and self.src[self.pos] == '.') {
                self.pos += 1;
            } else break;
        }
        return parts.items;
    }

    fn parseBasicString(self: *Parser) Error![]const u8 {
        self.pos += 1; // opening `"`
        const multiline = self.pos + 1 < self.src.len and self.src[self.pos] == '"' and self.src[self.pos + 1] == '"';
        if (multiline) {
            self.pos += 2;
            if (self.pos < self.src.len and self.src[self.pos] == '\r') self.pos += 1;
            if (self.pos < self.src.len and self.src[self.pos] == '\n') self.pos += 1;
        }
        var out: std.ArrayList(u8) = .empty;
        while (self.pos < self.src.len) {
            const c = self.src[self.pos];
            if (c == '"') {
                if (multiline) {
                    if (self.pos + 2 < self.src.len and self.src[self.pos + 1] == '"' and self.src[self.pos + 2] == '"') {
                        self.pos += 3;
                        return out.items;
                    }
                    try out.append(self.aa, '"');
                    self.pos += 1;
                    continue;
                } else {
                    self.pos += 1;
                    return out.items;
                }
            }
            if (!multiline and (c == '\n' or c == '\r')) return error.UnterminatedString;
            if (c == '\\') {
                self.pos += 1;
                if (self.pos >= self.src.len) return error.UnterminatedString;
                const esc = self.src[self.pos];
                self.pos += 1;
                switch (esc) {
                    'n' => try out.append(self.aa, '\n'),
                    'r' => try out.append(self.aa, '\r'),
                    't' => try out.append(self.aa, '\t'),
                    'b' => try out.append(self.aa, 0x08),
                    'f' => try out.append(self.aa, 0x0c),
                    '"' => try out.append(self.aa, '"'),
                    '\\' => try out.append(self.aa, '\\'),
                    else => return error.InvalidEscape,
                }
            } else {
                try out.append(self.aa, c);
                self.pos += 1;
            }
        }
        return error.UnterminatedString;
    }

    fn parseLiteralString(self: *Parser) Error![]const u8 {
        self.pos += 1; // opening `'`
        const multiline = self.pos + 1 < self.src.len and self.src[self.pos] == '\'' and self.src[self.pos + 1] == '\'';
        if (multiline) {
            self.pos += 2;
            if (self.pos < self.src.len and self.src[self.pos] == '\r') self.pos += 1;
            if (self.pos < self.src.len and self.src[self.pos] == '\n') self.pos += 1;
            const start = self.pos;
            while (self.pos + 2 < self.src.len) : (self.pos += 1) {
                if (self.src[self.pos] == '\'' and self.src[self.pos + 1] == '\'' and self.src[self.pos + 2] == '\'') {
                    const res = self.src[start..self.pos];
                    self.pos += 3;
                    return res;
                }
            }
            return error.UnterminatedString;
        }
        const start = self.pos;
        while (self.pos < self.src.len and self.src[self.pos] != '\'' and self.src[self.pos] != '\n' and self.src[self.pos] != '\r') {
            self.pos += 1;
        }
        if (self.pos >= self.src.len or self.src[self.pos] != '\'') return error.UnterminatedString;
        const res = self.src[start..self.pos];
        self.pos += 1;
        return res;
    }

    fn parseValue(self: *Parser) Error!*Node {
        self.skipWs();
        if (self.pos >= self.src.len) return error.UnexpectedEof;
        const node = try self.aa.create(Node);
        switch (self.src[self.pos]) {
            '"' => {
                node.* = .{ .string = try self.parseBasicString() };
                return node;
            },
            '\'' => {
                node.* = .{ .string = try self.parseLiteralString() };
                return node;
            },
            '[' => {
                self.pos += 1;
                var items: std.ArrayList(*Node) = .empty;
                while (true) {
                    self.skipWsAndComments();
                    if (self.pos >= self.src.len) return error.UnexpectedEof;
                    if (self.src[self.pos] == ']') {
                        self.pos += 1;
                        break;
                    }
                    try items.append(self.aa, try self.parseValue());
                    self.skipWsAndComments();
                    if (self.pos < self.src.len and self.src[self.pos] == ',') {
                        self.pos += 1;
                    } else if (self.pos < self.src.len and self.src[self.pos] == ']') {
                        self.pos += 1;
                        break;
                    } else return error.SyntaxError;
                }
                node.* = .{ .array = items };
                return node;
            },
            '{' => {
                self.pos += 1;
                var tb: TableBuilder = .{};
                while (true) {
                    self.skipWs();
                    if (self.pos >= self.src.len) return error.UnexpectedEof;
                    if (self.src[self.pos] == '}') {
                        self.pos += 1;
                        break;
                    }
                    const kparts = try self.parseDottedKey();
                    self.skipWs();
                    if (self.pos >= self.src.len or self.src[self.pos] != '=') return error.SyntaxError;
                    self.pos += 1;
                    const v = try self.parseValue();
                    try insertDotted(&tb, self.aa, kparts, v);
                    self.skipWs();
                    if (self.pos < self.src.len and self.src[self.pos] == ',') {
                        self.pos += 1;
                    } else if (self.pos < self.src.len and self.src[self.pos] == '}') {
                        self.pos += 1;
                        break;
                    } else return error.SyntaxError;
                }
                node.* = .{ .table = tb };
                return node;
            },
            else => {
                const start = self.pos;
                while (self.pos < self.src.len) {
                    const c = self.src[self.pos];
                    if (c == ' ' or c == '\t' or c == '\r' or c == '\n' or c == '#' or c == ',' or c == ']' or c == '}') break;
                    self.pos += 1;
                }
                const raw = self.src[start..self.pos];
                if (std.mem.eql(u8, raw, "true")) {
                    node.* = .{ .boolean = true };
                    return node;
                }
                if (std.mem.eql(u8, raw, "false")) {
                    node.* = .{ .boolean = false };
                    return node;
                }
                if (std.mem.eql(u8, raw, "inf") or std.mem.eql(u8, raw, "+inf")) {
                    node.* = .{ .float = std.math.inf(f64) };
                    return node;
                }
                if (std.mem.eql(u8, raw, "-inf")) {
                    node.* = .{ .float = -std.math.inf(f64) };
                    return node;
                }
                if (std.mem.eql(u8, raw, "nan") or std.mem.eql(u8, raw, "+nan") or std.mem.eql(u8, raw, "-nan")) {
                    node.* = .{ .float = std.math.nan(f64) };
                    return node;
                }

                // Strip TOML digit underscores.
                var clean_buf: [128]u8 = undefined;
                if (raw.len > clean_buf.len) return error.InvalidNumber;
                var clen: usize = 0;
                for (raw) |c| {
                    if (c != '_') {
                        clean_buf[clen] = c;
                        clen += 1;
                    }
                }
                const clean = clean_buf[0..clen];
                if (std.mem.indexOfAny(u8, clean, ".eE") != null and !std.mem.startsWith(u8, clean, "0x")) {
                    const fv = std.fmt.parseFloat(f64, clean) catch return error.InvalidNumber;
                    node.* = .{ .float = fv };
                    return node;
                }
                const iv = std.fmt.parseInt(i64, clean, 0) catch return error.InvalidNumber;
                node.* = .{ .integer = iv };
                return node;
            },
        }
    }
};

fn insertDotted(root: *TableBuilder, aa: Allocator, parts: []const []const u8, val: *Node) Error!void {
    var cur = root;
    for (parts[0 .. parts.len - 1]) |k| {
        cur = try cur.getOrCreateSubtable(aa, k);
    }
    try cur.putNew(aa, parts[parts.len - 1], val);
}

fn freezeNode(aa: Allocator, node: *const Node) Allocator.Error!Value {
    return switch (node.*) {
        .string => |s| .{ .string = s },
        .integer => |i| .{ .integer = i },
        .float => |f| .{ .float = f },
        .boolean => |b| .{ .boolean = b },
        .array => |arr| blk: {
            const out = try aa.alloc(Value, arr.items.len);
            for (arr.items, 0..) |item, i| out[i] = try freezeNode(aa, item);
            break :blk .{ .array = out };
        },
        .table => |tb| blk: {
            const entries = try aa.alloc(Entry, tb.keys.items.len);
            for (tb.keys.items, tb.vals.items, 0..) |k, v, i| {
                entries[i] = .{ .key = k, .value = try freezeNode(aa, v) };
            }
            break :blk .{ .table = .{ .entries = entries } };
        },
    };
}

/// Parse a TOML 1.0 document from `source`.
pub fn parse(allocator: Allocator, source: []const u8) Error!Document {
    var arena = std.heap.ArenaAllocator.init(allocator);
    errdefer arena.deinit();
    const aa = arena.allocator();

    var root_tb: TableBuilder = .{};
    var current_tb: *TableBuilder = &root_tb;
    var p: Parser = .{ .aa = aa, .src = source };

    while (true) {
        p.skipWsAndComments();
        if (p.pos >= p.src.len) break;

        if (p.src[p.pos] == '[') {
            p.pos += 1;
            const is_array_table = p.pos < p.src.len and p.src[p.pos] == '[';
            if (is_array_table) p.pos += 1;

            const parts = try p.parseDottedKey();
            p.skipWs();
            if (is_array_table) {
                if (p.pos + 1 >= p.src.len or p.src[p.pos] != ']' or p.src[p.pos + 1] != ']') return error.SyntaxError;
                p.pos += 2;
                var cur = &root_tb;
                for (parts[0 .. parts.len - 1]) |k| cur = try cur.getOrCreateSubtable(aa, k);
                const last_key = parts[parts.len - 1];
                const arr_node: *Node = if (cur.find(last_key)) |existing| blk: {
                    if (existing.* != .array) return error.TypeConflict;
                    break :blk existing;
                } else blk: {
                    const n = try aa.create(Node);
                    n.* = .{ .array = .empty };
                    try cur.keys.append(aa, last_key);
                    try cur.vals.append(aa, n);
                    break :blk n;
                };
                const elem = try aa.create(Node);
                elem.* = .{ .table = .{} };
                try arr_node.array.append(aa, elem);
                current_tb = &elem.table;
            } else {
                if (p.pos >= p.src.len or p.src[p.pos] != ']') return error.SyntaxError;
                p.pos += 1;
                var cur = &root_tb;
                for (parts) |k| cur = try cur.getOrCreateSubtable(aa, k);
                current_tb = cur;
            }
            try p.skipRestOfLine();
        } else {
            const parts = try p.parseDottedKey();
            p.skipWs();
            if (p.pos >= p.src.len or p.src[p.pos] != '=') return error.SyntaxError;
            p.pos += 1;
            const val = try p.parseValue();
            try insertDotted(current_tb, aa, parts, val);
            try p.skipRestOfLine();
        }
    }

    const root_val = try freezeNode(aa, &Node{ .table = root_tb });
    return .{
        .arena = arena,
        .root = root_val.table,
    };
}

test "TOML 1.0 tables, array of tables, inline tables, arrays, and numbers" {
    const alloc = std.testing.allocator;
    const src =
        \\# Example manifest
        \\title = "zbiokit\nconfig"
        \\threads = 1_024
        \\
        \\[sasa]
        \\probe_radius = 1.4
        \\hydrogens = false
        \\inline = { mode = 'fast', n = 100 }
        \\
        \\[[targets]]
        \\name = "1CRN"
        \\chains = ["A", "B"]
        \\
        \\[[targets]]
        \\name = "1UBQ"
        \\chains = ["A"]
        \\
    ;
    var doc = try parse(alloc, src);
    defer doc.deinit();

    try std.testing.expectEqualStrings("zbiokit\nconfig", doc.getString("title").?);
    try std.testing.expectEqual(@as(i64, 1024), doc.getInt("threads").?);
    try std.testing.expectApproxEqAbs(@as(f64, 1.4), doc.getFloat("sasa.probe_radius").?, 1e-6);
    try std.testing.expectEqual(false, doc.getBool("sasa.hydrogens").?);
    try std.testing.expectEqualStrings("fast", doc.getString("sasa.inline.mode").?);

    const targets = doc.getPath("targets").?.array;
    try std.testing.expectEqual(@as(usize, 2), targets.len);
    try std.testing.expectEqualStrings("1UBQ", targets[1].table.getString("name").?);
}
