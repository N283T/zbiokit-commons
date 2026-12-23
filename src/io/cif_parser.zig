//! High-level mmCIF parsers and writer built on `io/cif.zig` (CIF 1.1 SIMD tokenizer).
//!
//! Provides two complementary parsing patterns plus a spec-compliant writer so
//! new ZBioKit tools can start from whichever pattern fits their workload:
//!
//! 1. **Coordinate-focused fast parser (`parseAtomSites`)**: scans only `_atom_site`
//!    using the 64-byte SIMD `nextPlainValue` fast path and skips all other categories
//!    with zero extra allocations.
//! 2. **Full metadata + multi-category parser (`Document.parse`)**: loads every
//!    `data_` block, single tag-value pair, and `loop_` category (`_entry`, `_exptl`,
//!    `_refine`, `_entity`, `_struct_conn`, `_chem_comp`, `_atom_site`, ...) into
//!    a uniform arena-backed table representation preserving `Value.quoted`.
//! 3. **CIF 1.1 writer (`Writer`)**: writes data blocks, tag-value pairs, and loops
//!    with automatic CIF 1.1 quoting (single/double quotes and semicolon text blocks).
//!
//! WASM-safe, zero external dependencies.

const std = @import("std");
const Allocator = std.mem.Allocator;
const cif = @import("cif.zig");

pub const Error = error{
    UnexpectedToken,
    MalformedLoop,
    InvalidNumber,
    LexError,
} || Allocator.Error;

// ============================================================================
// Pattern 1: Coordinate-focused fast `_atom_site` parser
// ============================================================================

pub const AtomSite = struct {
    is_hetatm: bool = false,
    id: i32 = 0,
    type_symbol: []const u8 = "",
    atom_name: []const u8 = "",
    alt_id: u8 = 0,
    comp_id: []const u8 = "",
    chain_id: []const u8 = "",
    auth_chain_id: []const u8 = "",
    seq_id: i32 = 0,
    auth_seq_id: i32 = 0,
    ins_code: u8 = 0,
    x: f64 = 0,
    y: f64 = 0,
    z: f64 = 0,
    occupancy: f64 = 1.0,
    b_factor: f64 = 0.0,
    model_num: i32 = 1,
};

pub const AtomSiteOptions = struct {
    /// If non-null, keep only atoms belonging to this `pdbx_PDB_model_num`.
    model_num: ?i32 = null,
    /// Include `HETATM` records alongside `ATOM` records.
    include_hetatm: bool = true,
    /// Prefer `auth_asym_id` / `auth_seq_id` when populating `chain_id` / `seq_id` fallback.
    prefer_auth: bool = false,
};

pub const AtomSiteList = struct {
    allocator: Allocator,
    atoms: []AtomSite,

    pub fn deinit(self: *AtomSiteList) void {
        self.allocator.free(self.atoms);
        self.* = undefined;
    }
};

const AtomCol = enum {
    none,
    group_pdb,
    id,
    type_symbol,
    label_atom_id,
    auth_atom_id,
    label_alt_id,
    label_comp_id,
    auth_comp_id,
    label_asym_id,
    auth_asym_id,
    label_seq_id,
    auth_seq_id,
    pdbx_pdb_ins_code,
    cartn_x,
    cartn_y,
    cartn_z,
    occupancy,
    b_iso_or_equiv,
    pdbx_pdb_model_num,
};

fn classifyAtomSiteItem(item: []const u8) AtomCol {
    if (std.mem.eql(u8, item, "group_PDB")) return .group_pdb;
    if (std.mem.eql(u8, item, "id")) return .id;
    if (std.mem.eql(u8, item, "type_symbol")) return .type_symbol;
    if (std.mem.eql(u8, item, "label_atom_id")) return .label_atom_id;
    if (std.mem.eql(u8, item, "auth_atom_id")) return .auth_atom_id;
    if (std.mem.eql(u8, item, "label_alt_id")) return .label_alt_id;
    if (std.mem.eql(u8, item, "label_comp_id")) return .label_comp_id;
    if (std.mem.eql(u8, item, "auth_comp_id")) return .auth_comp_id;
    if (std.mem.eql(u8, item, "label_asym_id")) return .label_asym_id;
    if (std.mem.eql(u8, item, "auth_asym_id")) return .auth_asym_id;
    if (std.mem.eql(u8, item, "label_seq_id")) return .label_seq_id;
    if (std.mem.eql(u8, item, "auth_seq_id")) return .auth_seq_id;
    if (std.mem.eql(u8, item, "pdbx_PDB_ins_code")) return .pdbx_pdb_ins_code;
    if (std.mem.eql(u8, item, "Cartn_x")) return .cartn_x;
    if (std.mem.eql(u8, item, "Cartn_y")) return .cartn_y;
    if (std.mem.eql(u8, item, "Cartn_z")) return .cartn_z;
    if (std.mem.eql(u8, item, "occupancy")) return .occupancy;
    if (std.mem.eql(u8, item, "B_iso_or_equiv")) return .b_iso_or_equiv;
    if (std.mem.eql(u8, item, "pdbx_PDB_model_num")) return .pdbx_pdb_model_num;
    return .none;
}

/// Fast coordinate-focused `_atom_site` parser. Slices inside returned `AtomSite`
/// borrow directly from `source` (zero string copies).
pub fn parseAtomSites(allocator: Allocator, source: []const u8, opts: AtomSiteOptions) Error!AtomSiteList {
    var tok = cif.Tokenizer.init(source);
    var atoms: std.ArrayList(AtomSite) = .empty;
    errdefer atoms.deinit(allocator);

    var cols: std.ArrayList(AtomCol) = .empty;
    defer cols.deinit(allocator);

    var pending: ?cif.Token = null;
    while (true) {
        const t = if (pending) |p| blk: {
            pending = null;
            break :blk p;
        } else tok.next();

        switch (t) {
            .eof => break,
            .err => return error.LexError,
            .loop => {
                cols.clearRetainingCapacity();
                var is_atom_site = false;
                var saw_tag = false;
                while (true) {
                    const nt = tok.next();
                    switch (nt) {
                        .tag => |tag| {
                            saw_tag = true;
                            const parts = cif.splitTag(tag);
                            if (std.mem.eql(u8, parts.category, "atom_site")) {
                                is_atom_site = true;
                                try cols.append(allocator, classifyAtomSiteItem(parts.item));
                            } else {
                                try cols.append(allocator, .none);
                            }
                        },
                        .err => return error.LexError,
                        else => {
                            pending = nt;
                            break;
                        },
                    }
                }
                if (!saw_tag) return error.MalformedLoop;

                if (!is_atom_site) {
                    // Fast skip of all non-`_atom_site` loop values.
                    while (true) {
                        const nt = if (pending) |p| blk: {
                            pending = null;
                            break :blk p;
                        } else tok.next();
                        switch (nt) {
                            .value => {},
                            .err => return error.LexError,
                            else => {
                                pending = nt;
                                break;
                            },
                        }
                    }
                    continue;
                }

                // Consume `_atom_site` rows using SIMD plain-value fast path where possible.
                const ncols = cols.items.len;
                var row_buf: [64]cif.Value = undefined;
                const use_stack = ncols <= row_buf.len;
                const heap_row: []cif.Value = if (!use_stack) try allocator.alloc(cif.Value, ncols) else &.{};
                defer if (!use_stack) allocator.free(heap_row);
                const row: []cif.Value = if (use_stack) row_buf[0..ncols] else heap_row;

                while (true) {
                    // Fetch first column (might already be in `pending`).
                    const first_val: cif.Value = if (pending) |p| blk: {
                        pending = null;
                        switch (p) {
                            .value => |v| break :blk v,
                            .err => return error.LexError,
                            else => {
                                pending = p;
                                break;
                            },
                        }
                    } else if (tok.nextPlainValue()) |plain|
                        .{ .text = plain, .quoted = false }
                    else switch (tok.next()) {
                        .value => |v| v,
                        .err => return error.LexError,
                        else => |other| {
                            pending = other;
                            break;
                        },
                    };
                    row[0] = first_val;

                    var c: usize = 1;
                    while (c < ncols) : (c += 1) {
                        if (tok.nextPlainValue()) |plain| {
                            row[c] = .{ .text = plain, .quoted = false };
                        } else {
                            switch (tok.next()) {
                                .value => |v| row[c] = v,
                                .err => return error.LexError,
                                else => return error.MalformedLoop,
                            }
                        }
                    }

                    var atom: AtomSite = .{};
                    var label_atom: []const u8 = "";
                    var auth_atom: []const u8 = "";
                    var label_comp: []const u8 = "";
                    var auth_comp: []const u8 = "";
                    var label_asym: []const u8 = "";
                    var auth_asym: []const u8 = "";
                    var label_seq: ?i32 = null;
                    var auth_seq: ?i32 = null;

                    for (cols.items, 0..) |col_kind, i| {
                        const val = row[i].get() orelse continue;
                        switch (col_kind) {
                            .none => {},
                            .group_pdb => atom.is_hetatm = std.mem.eql(u8, val, "HETATM"),
                            .id => atom.id = std.fmt.parseInt(i32, val, 10) catch 0,
                            .type_symbol => atom.type_symbol = val,
                            .label_atom_id => label_atom = val,
                            .auth_atom_id => auth_atom = val,
                            .label_alt_id => atom.alt_id = if (val.len > 0) val[0] else 0,
                            .label_comp_id => label_comp = val,
                            .auth_comp_id => auth_comp = val,
                            .label_asym_id => label_asym = val,
                            .auth_asym_id => auth_asym = val,
                            .label_seq_id => label_seq = std.fmt.parseInt(i32, val, 10) catch null,
                            .auth_seq_id => auth_seq = std.fmt.parseInt(i32, val, 10) catch null,
                            .pdbx_pdb_ins_code => atom.ins_code = if (val.len > 0) val[0] else 0,
                            .cartn_x => atom.x = std.fmt.parseFloat(f64, val) catch return error.InvalidNumber,
                            .cartn_y => atom.y = std.fmt.parseFloat(f64, val) catch return error.InvalidNumber,
                            .cartn_z => atom.z = std.fmt.parseFloat(f64, val) catch return error.InvalidNumber,
                            .occupancy => atom.occupancy = std.fmt.parseFloat(f64, val) catch 1.0,
                            .b_iso_or_equiv => atom.b_factor = std.fmt.parseFloat(f64, val) catch 0.0,
                            .pdbx_pdb_model_num => atom.model_num = std.fmt.parseInt(i32, val, 10) catch 1,
                        }
                    }

                    atom.atom_name = if (opts.prefer_auth and auth_atom.len > 0) auth_atom else if (label_atom.len > 0) label_atom else auth_atom;
                    atom.comp_id = if (opts.prefer_auth and auth_comp.len > 0) auth_comp else if (label_comp.len > 0) label_comp else auth_comp;
                    atom.chain_id = if (opts.prefer_auth and auth_asym.len > 0) auth_asym else if (label_asym.len > 0) label_asym else auth_asym;
                    atom.auth_chain_id = if (auth_asym.len > 0) auth_asym else label_asym;
                    atom.seq_id = if (opts.prefer_auth) (auth_seq orelse label_seq orelse 0) else (label_seq orelse auth_seq orelse 0);
                    atom.auth_seq_id = auth_seq orelse label_seq orelse 0;

                    if (!opts.include_hetatm and atom.is_hetatm) continue;
                    if (opts.model_num) |want| {
                        if (atom.model_num != want) continue;
                    }
                    try atoms.append(allocator, atom);
                }
            },
            .tag => {
                // Single tag-value pair outside loop: skip its value.
                const vt = tok.next();
                if (vt == .err) return error.LexError;
            },
            else => {},
        }
    }

    return .{
        .allocator = allocator,
        .atoms = try atoms.toOwnedSlice(allocator),
    };
}

// ============================================================================
// Pattern 2: Full metadata + multi-category Document parser
// ============================================================================

/// A CIF category represented uniformly as a table of columns and rows
/// (single tag-value categories simply have `row_count == 1`).
pub const Category = struct {
    name: []const u8,
    /// Item names (the part after `_category.`).
    items: []const []const u8,
    /// Row-major values of length `row_count * items.len`.
    values: []const cif.Value,
    row_count: usize,

    pub fn colIndex(self: *const Category, item: []const u8) ?usize {
        for (self.items, 0..) |it, i| {
            if (std.mem.eql(u8, it, item)) return i;
        }
        return null;
    }

    pub fn cell(self: *const Category, row: usize, col: usize) cif.Value {
        return self.values[row * self.items.len + col];
    }

    /// Look up cell `(row, item)` returning `null` if the column is absent or CIF null (`.`/`?`).
    pub fn get(self: *const Category, row: usize, item: []const u8) ?[]const u8 {
        if (row >= self.row_count) return null;
        const ci = self.colIndex(item) orelse return null;
        return self.cell(row, ci).get();
    }

    /// Look up single-row metadata value `item` (row 0).
    pub fn scalar(self: *const Category, item: []const u8) ?[]const u8 {
        return self.get(0, item);
    }
};

pub const DataBlock = struct {
    name: []const u8,
    categories: []const Category,

    pub fn category(self: *const DataBlock, name: []const u8) ?*const Category {
        for (self.categories) |*c| {
            if (std.mem.eql(u8, c.name, name)) return c;
        }
        return null;
    }
};

/// Full mmCIF/CIF document preserving every data block, metadata pair, and loop category.
/// All string slices borrow from the original `source` buffer; metadata tables live in `arena`.
pub const Document = struct {
    arena: std.heap.ArenaAllocator,
    blocks: []const DataBlock,

    pub fn deinit(self: *Document) void {
        self.arena.deinit();
        self.* = undefined;
    }

    pub fn block(self: *const Document, name: []const u8) ?*const DataBlock {
        for (self.blocks) |*b| {
            if (std.mem.eql(u8, b.name, name)) return b;
        }
        return null;
    }

    /// Parse all data blocks, metadata tag-value pairs, and loops in `source`.
    pub fn parse(allocator: Allocator, source: []const u8) Error!Document {
        var arena = std.heap.ArenaAllocator.init(allocator);
        errdefer arena.deinit();
        const aa = arena.allocator();

        const CatBuilder = struct {
            name: []const u8,
            items: std.ArrayList([]const u8) = .empty,
            values: std.ArrayList(cif.Value) = .empty,
            row_count: usize = 0,
            is_loop: bool = false,
        };
        const BlockBuilder = struct {
            name: []const u8,
            cats: std.ArrayList(CatBuilder) = .empty,
            cat_index: std.StringHashMapUnmanaged(usize) = .empty,

            fn getOrCreateSingle(self: *@This(), a: Allocator, cat_name: []const u8) !*CatBuilder {
                if (self.cat_index.get(cat_name)) |idx| {
                    return &self.cats.items[idx];
                }
                const idx = self.cats.items.len;
                try self.cats.append(a, .{ .name = cat_name, .row_count = 1, .is_loop = false });
                try self.cat_index.put(a, cat_name, idx);
                return &self.cats.items[idx];
            }
        };

        var block_builders: std.ArrayList(BlockBuilder) = .empty;
        var cur_block: ?usize = null;

        var tok = cif.Tokenizer.init(source);
        var pending: ?cif.Token = null;

        while (true) {
            const t = if (pending) |p| blk: {
                pending = null;
                break :blk p;
            } else tok.next();

            switch (t) {
                .eof => break,
                .err => return error.LexError,
                .data_block => |name| {
                    cur_block = block_builders.items.len;
                    try block_builders.append(aa, .{ .name = name });
                },
                .tag => |tag| {
                    if (cur_block == null) {
                        cur_block = block_builders.items.len;
                        try block_builders.append(aa, .{ .name = "" });
                    }
                    const vt = tok.next();
                    const val = switch (vt) {
                        .value => |v| v,
                        .err => return error.LexError,
                        else => return error.UnexpectedToken,
                    };
                    const parts = cif.splitTag(tag);
                    const bb = &block_builders.items[cur_block.?];
                    const cb = try bb.getOrCreateSingle(aa, parts.category);
                    try cb.items.append(aa, parts.item);
                    try cb.values.append(aa, val);
                },
                .loop => {
                    if (cur_block == null) {
                        cur_block = block_builders.items.len;
                        try block_builders.append(aa, .{ .name = "" });
                    }
                    var cb: CatBuilder = .{ .name = "", .is_loop = true };
                    while (true) {
                        const nt = tok.next();
                        switch (nt) {
                            .tag => |tag| {
                                const parts = cif.splitTag(tag);
                                if (cb.items.items.len == 0) cb.name = parts.category;
                                try cb.items.append(aa, parts.item);
                            },
                            .err => return error.LexError,
                            else => {
                                pending = nt;
                                break;
                            },
                        }
                    }
                    const ncols = cb.items.items.len;
                    if (ncols == 0) return error.MalformedLoop;

                    while (true) {
                        const nt = if (pending) |p| blk: {
                            pending = null;
                            break :blk p;
                        } else if (tok.nextPlainValue()) |plain|
                            cif.Token{ .value = .{ .text = plain, .quoted = false } }
                        else
                            tok.next();

                        switch (nt) {
                            .value => |v| try cb.values.append(aa, v),
                            .err => return error.LexError,
                            else => {
                                pending = nt;
                                break;
                            },
                        }
                    }
                    if (cb.values.items.len % ncols != 0) return error.MalformedLoop;
                    cb.row_count = cb.values.items.len / ncols;

                    const bb = &block_builders.items[cur_block.?];
                    const idx = bb.cats.items.len;
                    try bb.cats.append(aa, cb);
                    try bb.cat_index.put(aa, cb.name, idx);
                },
                else => {},
            }
        }

        const out_blocks = try aa.alloc(DataBlock, block_builders.items.len);
        for (block_builders.items, 0..) |*bb, bi| {
            const out_cats = try aa.alloc(Category, bb.cats.items.len);
            for (bb.cats.items, 0..) |*cb, ci| {
                out_cats[ci] = .{
                    .name = cb.name,
                    .items = cb.items.items,
                    .values = cb.values.items,
                    .row_count = cb.row_count,
                };
            }
            out_blocks[bi] = .{
                .name = bb.name,
                .categories = out_cats,
            };
        }

        return .{
            .arena = arena,
            .blocks = out_blocks,
        };
    }
};

// ============================================================================
// Pattern 3: CIF 1.1 Writer with automatic quoting
// ============================================================================

pub const Writer = struct {
    out: *std.Io.Writer,

    pub fn init(out: *std.Io.Writer) Writer {
        return .{ .out = out };
    }

    pub fn writeDataBlock(self: *Writer, name: []const u8) std.Io.Writer.Error!void {
        try self.out.writeAll("data_");
        try self.out.writeAll(name);
        try self.out.writeAll("\n#\n");
    }

    pub fn writeComment(self: *Writer, text: []const u8) std.Io.Writer.Error!void {
        try self.out.writeAll("# ");
        try self.out.writeAll(text);
        try self.out.writeByte('\n');
    }

    pub fn writePair(self: *Writer, tag: []const u8, value: ?[]const u8) std.Io.Writer.Error!void {
        try self.out.writeAll(tag);
        if (value) |v| {
            if (needsSemicolonBlock(v)) {
                try self.out.writeAll("\n;");
                try self.out.writeAll(v);
                if (v.len == 0 or v[v.len - 1] != '\n') try self.out.writeByte('\n');
                try self.out.writeAll(";\n");
                return;
            }
            try self.out.writeByte(' ');
            try writeQuotedInline(self.out, v);
            try self.out.writeByte('\n');
        } else {
            try self.out.writeAll(" ?\n");
        }
    }

    pub fn beginLoop(self: *Writer, tags: []const []const u8) std.Io.Writer.Error!void {
        try self.out.writeAll("loop_\n");
        for (tags) |tag| {
            try self.out.writeAll(tag);
            try self.out.writeByte('\n');
        }
    }

    pub fn writeLoopRow(self: *Writer, values: []const ?[]const u8) std.Io.Writer.Error!void {
        for (values, 0..) |maybe_v, i| {
            if (maybe_v) |v| {
                if (needsSemicolonBlock(v)) {
                    if (i > 0) try self.out.writeByte('\n');
                    try self.out.writeAll(";");
                    try self.out.writeAll(v);
                    if (v.len == 0 or v[v.len - 1] != '\n') try self.out.writeByte('\n');
                    try self.out.writeAll(";");
                    if (i + 1 < values.len) try self.out.writeByte('\n');
                    continue;
                }
                if (i > 0) try self.out.writeByte(' ');
                try writeQuotedInline(self.out, v);
            } else {
                if (i > 0) try self.out.writeByte(' ');
                try self.out.writeByte('?');
            }
        }
        try self.out.writeByte('\n');
    }

    pub fn endCategory(self: *Writer) std.Io.Writer.Error!void {
        try self.out.writeAll("#\n");
    }
};

fn needsSemicolonBlock(s: []const u8) bool {
    if (std.mem.indexOfAny(u8, s, "\n\r") != null) return true;
    const has_sq_space = hasQuoteFollowedBySpace(s, '\'');
    const has_dq_space = hasQuoteFollowedBySpace(s, '"');
    return has_sq_space and has_dq_space;
}

fn hasQuoteFollowedBySpace(s: []const u8, q: u8) bool {
    for (s, 0..) |c, i| {
        if (c == q) {
            if (i + 1 == s.len or s[i + 1] == ' ' or s[i + 1] == '\t') return true;
        }
    }
    return false;
}

fn needsQuoting(s: []const u8) bool {
    if (s.len == 0) return true;
    // Literal "." or "?" must be quoted so they are not confused with CIF nulls.
    if (s.len == 1 and (s[0] == '.' or s[0] == '?')) return true;
    switch (s[0]) {
        '_', '#', '$', '\'', '"', ';', '[', ']' => return true,
        else => {},
    }
    if (std.ascii.eqlIgnoreCase(s, "loop_") or
        std.ascii.eqlIgnoreCase(s, "stop_") or
        std.ascii.eqlIgnoreCase(s, "global_") or
        std.ascii.startsWithIgnoreCase(s, "data_") or
        std.ascii.startsWithIgnoreCase(s, "save_"))
    {
        return true;
    }
    for (s) |c| {
        if (c <= ' ' or c >= 0x7f) return true;
    }
    return false;
}

fn writeQuotedInline(w: *std.Io.Writer, s: []const u8) std.Io.Writer.Error!void {
    if (!needsQuoting(s)) {
        try w.writeAll(s);
        return;
    }
    if (!hasQuoteFollowedBySpace(s, '\'')) {
        try w.writeByte('\'');
        try w.writeAll(s);
        try w.writeByte('\'');
    } else {
        try w.writeByte('"');
        try w.writeAll(s);
        try w.writeByte('"');
    }
}

test "fast atom_site parser vs full metadata Document parser and writer round-trip" {
    const alloc = std.testing.allocator;
    const sample =
        \\data_1CRN
        \\_entry.id 1CRN
        \\_exptl.method 'X-RAY DIFFRACTION'
        \\_refine.ls_d_res_high 1.50
        \\#
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_alt_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.occupancy
        \\_atom_site.B_iso_or_equiv
        \\_atom_site.pdbx_PDB_model_num
        \\ATOM 1 N N . THR A 1 17.047 14.099 3.625 1.00 13.79 1
        \\ATOM 2 C CA . THR A 1 16.967 12.784 4.338 1.00 10.80 1
        \\HETATM 3 O O . HOH B . 20.000 10.000 5.000 1.00 25.00 1
        \\#
        \\
    ;

    // Pattern 1: fast coordinate-only parser
    var fast = try parseAtomSites(alloc, sample, .{ .include_hetatm = false });
    defer fast.deinit();
    try std.testing.expectEqual(@as(usize, 2), fast.atoms.len);
    try std.testing.expectEqualStrings("CA", fast.atoms[1].atom_name);
    try std.testing.expectApproxEqAbs(@as(f64, 16.967), fast.atoms[1].x, 1e-6);

    // Pattern 2: full metadata document parser
    var doc = try Document.parse(alloc, sample);
    defer doc.deinit();
    const blk = doc.block("1CRN").?;
    try std.testing.expectEqualStrings("1CRN", blk.category("entry").?.scalar("id").?);
    try std.testing.expectEqualStrings("X-RAY DIFFRACTION", blk.category("exptl").?.scalar("method").?);
    try std.testing.expectEqualStrings("1.50", blk.category("refine").?.scalar("ls_d_res_high").?);
    const asite = blk.category("atom_site").?;
    try std.testing.expectEqual(@as(usize, 3), asite.row_count);
    try std.testing.expectEqual(@as(?[]const u8, null), asite.get(2, "label_seq_id"));

    // Pattern 3: writer with quoting edge cases round-trips through Document.parse
    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();
    var w = Writer.init(&aw.writer);
    try w.writeDataBlock("TEST");
    try w.writePair("_meta.title", "hello 'world' test");
    try w.writePair("_meta.literal_dot", ".");
    try w.writePair("_meta.multiline", "line1\nline2");
    try w.writePair("_meta.missing", null);
    try w.beginLoop(&.{ "_tbl.id", "_tbl.label" });
    try w.writeLoopRow(&.{ "1", "loop_" });
    try w.writeLoopRow(&.{ "2", "plain" });
    try w.endCategory();

    var doc2 = try Document.parse(alloc, aw.written());
    defer doc2.deinit();
    const b2 = doc2.block("TEST").?;
    try std.testing.expectEqualStrings("hello 'world' test", b2.category("meta").?.scalar("title").?);
    // Literal quoted "." survives as non-null ".".
    try std.testing.expectEqualStrings(".", b2.category("meta").?.scalar("literal_dot").?);
    try std.testing.expectEqualStrings("line1\nline2", b2.category("meta").?.scalar("multiline").?);
    try std.testing.expectEqual(@as(?[]const u8, null), b2.category("meta").?.scalar("missing"));
    try std.testing.expectEqualStrings("loop_", b2.category("tbl").?.get(0, "label").?);
}
