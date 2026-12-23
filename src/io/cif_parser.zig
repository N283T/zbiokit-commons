//! High-level mmCIF parsers and writer built on `io/cif.zig` (CIF 1.1 SIMD tokenizer)
//! and `io/fast_parse.zig` (bit-exact fast decimal/int parser).
//!
//! Provides three complementary parsing patterns plus a spec-compliant writer so
//! new ZBioKit tools can start from whichever pattern fits their workload:
//!
//! 1. **Generic SIMD category row scanner (`CategoryScanner`)**: zero-copy,
//!    zsasa-grade fast streaming over *any* mmCIF category (`_atom_site`,
//!    `_struct_conn`, `_chem_comp_atom`, `_entry`, ...). Uses 64B SIMD
//!    `skipPlainValues()` to leap over irrelevant loops, `nextPlainValues()` to
//!    batch-read rows, handles both `loop_` and single-record tag/value pairs,
//!    matches category/item names case-insensitively (CIF 1.1), and preserves
//!    per-cell `quoted` flags so quoted `'.'` / `'?'` are never confused with null.
//! 2. **Coordinate-focused fast parser (`parseAtomSites`)**: built directly on
//!    `CategoryScanner` + `fast_parse` + row-count preallocation + pre-parse
//!    filtering (`include_hetatm`, `model_num`, `first_model_only`).
//! 3. **Full metadata + multi-category parser (`Document.parse`)**: loads every
//!    `data_` block, single tag-value pair, and `loop_` category into an arena-backed
//!    table representation (using SIMD batch reads for loop values).
//! 4. **CIF 1.1 writer (`Writer`)**: automatic CIF 1.1 quoting (single/double
//!    quotes and semicolon text blocks).
//!
//! WASM-safe, zero external dependencies.

const std = @import("std");
const Allocator = std.mem.Allocator;
const cif = @import("cif.zig");
const fast_parse = @import("fast_parse.zig");

pub const Error = error{
    UnexpectedToken,
    MalformedLoop,
    InvalidNumber,
    LexError,
} || Allocator.Error;

// ============================================================================
// Pattern 1: Generic SIMD CategoryScanner (any category, loop_ or pairs)
// ============================================================================

/// Zero-copy, SIMD-accelerated row scanner for any single mmCIF category
/// (either a `loop_` table or single-record tag/value pairs).
///
/// Typical usage:
/// ```zig
/// if (try CategoryScanner.open(alloc, source, "struct_conn")) |*sc_val| {
///     var sc = sc_val.*;
///     defer sc.deinit();
///     const c_type = sc.colIndex("conn_type_id");
///     while (try sc.nextRow()) |row| { ... }
/// }
/// ```
pub const CategoryScanner = struct {
    allocator: Allocator,
    tokenizer: cif.Tokenizer,
    category_name: []const u8,
    items: [][]const u8,
    row_text: [][]const u8,
    row_quoted: []bool,
    is_pairs: bool,
    done: bool = false,

    pub const Row = struct {
        texts: []const []const u8,
        quoted: []const bool,

        pub inline fn raw(self: Row, col: usize) []const u8 {
            return self.texts[col];
        }

        pub inline fn value(self: Row, col: usize) cif.Value {
            return .{ .text = self.texts[col], .quoted = self.quoted[col] };
        }

        /// Returns the cell text, or `null` if it is an unquoted CIF null (`.` or `?`).
        pub inline fn get(self: Row, col: usize) ?[]const u8 {
            return self.value(col).get();
        }
    };

    /// Scan `source` for the first occurrence of `category_name` (without leading `_`,
    /// case-insensitive). Returns `null` if the category is not present.
    pub fn open(allocator: Allocator, source: []const u8, category_name: []const u8) Error!?CategoryScanner {
        var tok = cif.Tokenizer.init(source);
        var items: std.ArrayList([]const u8) = .empty;
        errdefer items.deinit(allocator);

        var in_target = false;
        var in_loop_header = false;
        var is_pairs = false;
        var pairs_start_pos: usize = 0;
        var pairs_start_line: usize = 1;
        var pairs_start_col: usize = 1;

        while (true) {
            if (!in_target) {
                if (tok.skipPlainValues() != 0) in_loop_header = false;
            }

            const saved_pos = tok.pos;
            const saved_line = tok.line;
            const saved_col = tok.col;
            const token = tok.next();

            switch (token) {
                .err => return error.LexError,
                .eof => {
                    if (in_target and items.items.len > 0) {
                        if (is_pairs) {
                            tok.pos = pairs_start_pos;
                            tok.line = pairs_start_line;
                            tok.col = pairs_start_col;
                        }
                        return try finishOpen(allocator, tok, category_name, &items, is_pairs);
                    }
                    items.deinit(allocator);
                    return null;
                },
                .loop => {
                    if (is_pairs and items.items.len > 0) {
                        tok.pos = pairs_start_pos;
                        tok.line = pairs_start_line;
                        tok.col = pairs_start_col;
                        return try finishOpen(allocator, tok, category_name, &items, true);
                    }
                    in_loop_header = true;
                    is_pairs = false;
                    in_target = false;
                    items.clearRetainingCapacity();
                },
                .tag => |tag| {
                    const parts = cif.splitTag(tag);
                    if (std.ascii.eqlIgnoreCase(parts.category, category_name)) {
                        if (!in_target) {
                            is_pairs = !in_loop_header;
                            if (is_pairs) {
                                pairs_start_pos = saved_pos;
                                pairs_start_line = saved_line;
                                pairs_start_col = saved_col;
                            }
                        }
                        in_target = true;
                        try items.append(allocator, parts.item);
                    } else if (in_target) {
                        if (is_pairs) {
                            tok.pos = pairs_start_pos;
                            tok.line = pairs_start_line;
                            tok.col = pairs_start_col;
                        } else {
                            tok.pos = saved_pos;
                            tok.line = saved_line;
                            tok.col = saved_col;
                        }
                        return try finishOpen(allocator, tok, category_name, &items, is_pairs);
                    }
                },
                .value => {
                    if (in_target and is_pairs) continue;
                    in_loop_header = false;
                    if (in_target) {
                        tok.pos = saved_pos;
                        tok.line = saved_line;
                        tok.col = saved_col;
                        return try finishOpen(allocator, tok, category_name, &items, false);
                    }
                },
                .data_block => {
                    if (in_target and items.items.len > 0) {
                        if (is_pairs) {
                            tok.pos = pairs_start_pos;
                            tok.line = pairs_start_line;
                            tok.col = pairs_start_col;
                        } else {
                            tok.pos = saved_pos;
                            tok.line = saved_line;
                            tok.col = saved_col;
                        }
                        return try finishOpen(allocator, tok, category_name, &items, is_pairs);
                    }
                    in_loop_header = false;
                },
                else => {},
            }
        }
    }

    fn finishOpen(
        allocator: Allocator,
        tok: cif.Tokenizer,
        category_name: []const u8,
        items: *std.ArrayList([]const u8),
        is_pairs: bool,
    ) Allocator.Error!CategoryScanner {
        const owned_items = try items.toOwnedSlice(allocator);
        errdefer allocator.free(owned_items);
        const ncols = owned_items.len;
        const row_text = try allocator.alloc([]const u8, ncols);
        errdefer allocator.free(row_text);
        const row_quoted = try allocator.alloc(bool, ncols);
        errdefer allocator.free(row_quoted);
        @memset(row_quoted, false);
        return .{
            .allocator = allocator,
            .tokenizer = tok,
            .category_name = category_name,
            .items = owned_items,
            .row_text = row_text,
            .row_quoted = row_quoted,
            .is_pairs = is_pairs,
        };
    }

    pub fn deinit(self: *CategoryScanner) void {
        self.allocator.free(self.items);
        self.allocator.free(self.row_text);
        self.allocator.free(self.row_quoted);
        self.* = undefined;
    }

    pub fn colCount(self: *const CategoryScanner) usize {
        return self.items.len;
    }

    pub fn itemNames(self: *const CategoryScanner) []const []const u8 {
        return self.items;
    }

    /// Find column index by item name (case-insensitive per CIF 1.1).
    pub fn colIndex(self: *const CategoryScanner, item: []const u8) ?usize {
        for (self.items, 0..) |it, i| {
            if (std.ascii.eqlIgnoreCase(it, item)) return i;
        }
        return null;
    }

    /// Heuristic estimate of remaining rows for pre-sizing output buffers.
    pub fn estimatedRows(self: *const CategoryScanner) usize {
        if (self.is_pairs) return 1;
        const remaining = self.tokenizer.source.len - self.tokenizer.pos;
        if (remaining == 0) return 16;
        const min_row_bytes = @max(self.items.len * 4, 96);
        return @max(@as(usize, 16), @min(remaining / min_row_bytes, 128 * 1024));
    }

    /// Read the next row into the scanner's internal buffers (zero allocation).
    /// Returned `Row` slices remain valid until the next `nextRow()` or `deinit()`.
    pub fn nextRow(self: *CategoryScanner) Error!?Row {
        if (self.done) return null;
        const ncols = self.items.len;

        if (self.is_pairs) {
            self.done = true;
            var col: usize = 0;
            while (col < ncols) {
                switch (self.tokenizer.next()) {
                    .tag => |tag| {
                        const parts = cif.splitTag(tag);
                        if (!std.ascii.eqlIgnoreCase(parts.category, self.category_name)) {
                            return error.MalformedLoop;
                        }
                        switch (self.tokenizer.next()) {
                            .value => |v| {
                                self.row_text[col] = v.text;
                                self.row_quoted[col] = v.quoted;
                                col += 1;
                            },
                            .err => return error.LexError,
                            else => return error.MalformedLoop,
                        }
                    },
                    .err => return error.LexError,
                    else => return error.MalformedLoop,
                }
            }
            return .{ .texts = self.row_text, .quoted = self.row_quoted };
        }

        // Fast SIMD batch path: nearly every row consists solely of plain unquoted values.
        const n0 = self.tokenizer.nextPlainValues(self.row_text);
        if (n0 == ncols) {
            @memset(self.row_quoted, false);
            return .{ .texts = self.row_text, .quoted = self.row_quoted };
        }

        var col: usize = n0;
        if (n0 > 0) @memset(self.row_quoted[0..n0], false);

        while (col < ncols) {
            const n = self.tokenizer.nextPlainValues(self.row_text[col..]);
            if (n > 0) {
                @memset(self.row_quoted[col .. col + n], false);
                col += n;
                continue;
            }
            switch (self.tokenizer.next()) {
                .value => |v| {
                    self.row_text[col] = v.text;
                    self.row_quoted[col] = v.quoted;
                    col += 1;
                },
                .eof, .loop, .data_block, .tag, .save_begin, .save_end, .global, .stop => {
                    self.done = true;
                    if (col == 0) return null;
                    return error.MalformedLoop;
                },
                .err => return error.LexError,
            }
        }
        return .{ .texts = self.row_text, .quoted = self.row_quoted };
    }
};

// ============================================================================
// Pattern 2: Coordinate-focused fast `_atom_site` parser (built on CategoryScanner)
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
    /// If true, keep only atoms matching the model number of the first `_atom_site` row.
    first_model_only: bool = false,
    /// Include `HETATM` records alongside `ATOM` records.
    include_hetatm: bool = true,
    /// Prefer `auth_asym_id` / `auth_seq_id` when populating `chain_id` / `seq_id`.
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

const atom_u32 = std.mem.readInt(u32, "ATOM", .little);
const hetatm_prefix_u32 = std.mem.readInt(u32, "HETA", .little);

inline fn isAtomGroup(s: []const u8) bool {
    return s.len == 4 and std.mem.readInt(u32, s[0..4], .little) == atom_u32;
}

inline fn isHetatmGroup(s: []const u8) bool {
    return s.len == 6 and std.mem.readInt(u32, s[0..4], .little) == hetatm_prefix_u32 and s[4] == 'T' and s[5] == 'M';
}

/// Fast coordinate-focused `_atom_site` parser built on `CategoryScanner` and `fast_parse`.
/// Uses SIMD skip/batch-row tokenization, row-count preallocation, pre-parse filtering,
/// and bit-exact fast decimal/int parsing. Slices inside returned `AtomSite` borrow
/// directly from `source` (zero string copies).
pub fn parseAtomSites(allocator: Allocator, source: []const u8, opts: AtomSiteOptions) Error!AtomSiteList {
    var scanner = (try CategoryScanner.open(allocator, source, "atom_site")) orelse {
        return .{ .allocator = allocator, .atoms = &.{} };
    };
    defer scanner.deinit();

    const c_group = scanner.colIndex("group_PDB");
    const c_id = scanner.colIndex("id");
    const c_sym = scanner.colIndex("type_symbol");
    const c_latom = scanner.colIndex("label_atom_id");
    const c_aatom = scanner.colIndex("auth_atom_id");
    const c_alt = scanner.colIndex("label_alt_id");
    const c_lcomp = scanner.colIndex("label_comp_id");
    const c_acomp = scanner.colIndex("auth_comp_id");
    const c_lasym = scanner.colIndex("label_asym_id");
    const c_aasym = scanner.colIndex("auth_asym_id");
    const c_lseq = scanner.colIndex("label_seq_id");
    const c_aseq = scanner.colIndex("auth_seq_id");
    const c_ins = scanner.colIndex("pdbx_PDB_ins_code");
    const c_x = scanner.colIndex("Cartn_x");
    const c_y = scanner.colIndex("Cartn_y");
    const c_z = scanner.colIndex("Cartn_z");
    const c_occ = scanner.colIndex("occupancy");
    const c_bfac = scanner.colIndex("B_iso_or_equiv");
    const c_model = scanner.colIndex("pdbx_PDB_model_num");

    const atom_col_primary = if (opts.prefer_auth) c_aatom orelse c_latom else c_latom orelse c_aatom;
    const atom_col_fallback = if (opts.prefer_auth) c_latom else c_aatom;
    const comp_col_primary = if (opts.prefer_auth) c_acomp orelse c_lcomp else c_lcomp orelse c_acomp;
    const comp_col_fallback = if (opts.prefer_auth) c_lcomp else c_acomp;
    const chain_col_primary = if (opts.prefer_auth) c_aasym orelse c_lasym else c_lasym orelse c_aasym;
    const chain_col_fallback = if (opts.prefer_auth) c_lasym else c_aasym;

    var atoms: std.ArrayList(AtomSite) = .empty;
    errdefer atoms.deinit(allocator);
    try atoms.ensureTotalCapacity(allocator, scanner.estimatedRows());

    var first_model: ?[]const u8 = null;

    while (try scanner.nextRow()) |row| {
        // Pre-parse filter 1: group_PDB (`ATOM` vs `HETATM`) before touching floats.
        var is_het = false;
        if (c_group) |ci| {
            const g = row.raw(ci);
            if (!opts.include_hetatm) {
                if (!isAtomGroup(g)) continue;
            } else {
                is_het = isHetatmGroup(g);
            }
        }

        // Pre-parse filter 2: model number before touching floats.
        var model_num: i32 = 1;
        if (c_model) |ci| {
            if (row.get(ci)) |ms| {
                if (opts.first_model_only) {
                    if (first_model) |fm| {
                        if (!(ms.len == fm.len and (ms.len == 1 and ms[0] == fm[0] or std.mem.eql(u8, ms, fm)))) {
                            continue;
                        }
                    } else {
                        first_model = ms;
                    }
                }
                model_num = fast_parse.parseInt(i32, ms) catch 1;
                if (opts.model_num) |want| {
                    if (model_num != want) continue;
                }
            }
        }

        const x = if (c_x) |ci| blk: {
            const s = row.get(ci) orelse return error.InvalidNumber;
            break :blk try fast_parse.parseFloatEsd(s);
        } else 0.0;
        const y = if (c_y) |ci| blk: {
            const s = row.get(ci) orelse return error.InvalidNumber;
            break :blk try fast_parse.parseFloatEsd(s);
        } else 0.0;
        const z = if (c_z) |ci| blk: {
            const s = row.get(ci) orelse return error.InvalidNumber;
            break :blk try fast_parse.parseFloatEsd(s);
        } else 0.0;

        const id = if (c_id) |ci| blk: {
            const s = row.get(ci) orelse break :blk @as(i32, 0);
            break :blk fast_parse.parseInt(i32, s) catch 0;
        } else 0;

        const sym = if (c_sym) |ci| row.get(ci) orelse "" else "";

        const atom_name = if (atom_col_primary) |ci|
            row.get(ci) orelse (if (atom_col_fallback) |fb| row.get(fb) orelse "" else "")
        else
            "";
        const comp_id = if (comp_col_primary) |ci|
            row.get(ci) orelse (if (comp_col_fallback) |fb| row.get(fb) orelse "" else "")
        else
            "";
        const chain_id = if (chain_col_primary) |ci|
            row.get(ci) orelse (if (chain_col_fallback) |fb| row.get(fb) orelse "" else "")
        else
            "";
        const auth_chain_id = if (c_aasym) |ci|
            row.get(ci) orelse (if (c_lasym) |fb| row.get(fb) orelse "" else "")
        else
            chain_id;

        const lseq: ?i32 = if (c_lseq) |ci|
            if (row.get(ci)) |s| fast_parse.parseInt(i32, s) catch null else null
        else
            null;
        const aseq: ?i32 = if (c_aseq) |ci|
            if (row.get(ci)) |s| fast_parse.parseInt(i32, s) catch null else null
        else
            null;

        const alt_id: u8 = if (c_alt) |ci|
            if (row.get(ci)) |s| (if (s.len > 0) s[0] else 0) else 0
        else
            0;
        const ins_code: u8 = if (c_ins) |ci|
            if (row.get(ci)) |s| (if (s.len > 0) s[0] else 0) else 0
        else
            0;

        const occ = if (c_occ) |ci|
            if (row.get(ci)) |s| fast_parse.parseFloatEsd(s) catch 1.0 else 1.0
        else
            1.0;
        const bfac = if (c_bfac) |ci|
            if (row.get(ci)) |s| fast_parse.parseFloatEsd(s) catch 0.0 else 0.0
        else
            0.0;

        try atoms.append(allocator, .{
            .is_hetatm = is_het,
            .id = id,
            .type_symbol = sym,
            .atom_name = atom_name,
            .alt_id = alt_id,
            .comp_id = comp_id,
            .chain_id = chain_id,
            .auth_chain_id = auth_chain_id,
            .seq_id = if (opts.prefer_auth) (aseq orelse lseq orelse 0) else (lseq orelse aseq orelse 0),
            .auth_seq_id = aseq orelse lseq orelse 0,
            .ins_code = ins_code,
            .x = x,
            .y = y,
            .z = z,
            .occupancy = occ,
            .b_factor = bfac,
            .model_num = model_num,
        });
    }

    return .{
        .allocator = allocator,
        .atoms = try atoms.toOwnedSlice(allocator),
    };
}

// ============================================================================
// Pattern 3: Full metadata + multi-category Document parser (SIMD-batched loops)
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
            if (std.ascii.eqlIgnoreCase(it, item)) return i;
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
            if (std.ascii.eqlIgnoreCase(c.name, name)) return c;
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
        var plain_batch: [64][]const u8 = undefined;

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

                    if (pending) |p| {
                        pending = null;
                        switch (p) {
                            .value => |v| try cb.values.append(aa, v),
                            .err => return error.LexError,
                            else => pending = p,
                        }
                    }

                    // Batch-read plain unquoted values 64 at a time via SIMD.
                    if (pending == null) {
                        while (true) {
                            const n = tok.nextPlainValues(&plain_batch);
                            if (n > 0) {
                                try cb.values.ensureUnusedCapacity(aa, n);
                                for (plain_batch[0..n]) |txt| {
                                    cb.values.appendAssumeCapacity(.{ .text = txt, .quoted = false });
                                }
                                continue;
                            }
                            const nt = tok.next();
                            switch (nt) {
                                .value => |v| try cb.values.append(aa, v),
                                .err => return error.LexError,
                                else => {
                                    pending = nt;
                                    break;
                                },
                            }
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
// Pattern 4: CIF 1.1 Writer with automatic quoting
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

test "CategoryScanner handles arbitrary loops, single-record pairs, quoted nulls, and ESD" {
    const alloc = std.testing.allocator;
    const sample =
        \\data_SINGLE
        \\_entry.id SINGLE
        \\_atom_site.group_PDB ATOM
        \\_atom_site.id 1
        \\_atom_site.type_symbol C
        \\_atom_site.label_atom_id CA
        \\_atom_site.label_comp_id '.'
        \\_atom_site.cartn_x 12.345(6)
        \\_atom_site.cartn_y -4.500
        \\_atom_site.cartn_z 0.000
        \\#
        \\loop_
        \\_struct_conn.id
        \\_struct_conn.conn_type_id
        \\disulf1 disulf
        \\metalc1 metalc
        \\#
        \\
    ;

    // Single-atom non-loop pairs + case-insensitive tag + quoted '.' + ESD
    var fast = try parseAtomSites(alloc, sample, .{});
    defer fast.deinit();
    try std.testing.expectEqual(@as(usize, 1), fast.atoms.len);
    try std.testing.expectEqualStrings(".", fast.atoms[0].comp_id);
    try std.testing.expectApproxEqAbs(@as(f64, 12.345), fast.atoms[0].x, 1e-6);

    // Arbitrary category streaming via CategoryScanner
    var sc = (try CategoryScanner.open(alloc, sample, "struct_conn")).?;
    defer sc.deinit();
    const c_id = sc.colIndex("id").?;
    const c_type = sc.colIndex("CONN_TYPE_ID").?;
    const r1 = (try sc.nextRow()).?;
    try std.testing.expectEqualStrings("disulf1", r1.get(c_id).?);
    try std.testing.expectEqualStrings("disulf", r1.get(c_type).?);
    const r2 = (try sc.nextRow()).?;
    try std.testing.expectEqualStrings("metalc1", r2.get(c_id).?);
    try std.testing.expectEqual(@as(?CategoryScanner.Row, null), try sc.nextRow());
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

    var fast = try parseAtomSites(alloc, sample, .{ .include_hetatm = false });
    defer fast.deinit();
    try std.testing.expectEqual(@as(usize, 2), fast.atoms.len);
    try std.testing.expectEqualStrings("CA", fast.atoms[1].atom_name);
    try std.testing.expectApproxEqAbs(@as(f64, 16.967), fast.atoms[1].x, 1e-6);

    var doc = try Document.parse(alloc, sample);
    defer doc.deinit();
    const blk = doc.block("1CRN").?;
    try std.testing.expectEqualStrings("1CRN", blk.category("entry").?.scalar("id").?);
    try std.testing.expectEqualStrings("X-RAY DIFFRACTION", blk.category("exptl").?.scalar("method").?);
    try std.testing.expectEqualStrings("1.50", blk.category("refine").?.scalar("ls_d_res_high").?);
    const asite = blk.category("atom_site").?;
    try std.testing.expectEqual(@as(usize, 3), asite.row_count);
    try std.testing.expectEqual(@as(?[]const u8, null), asite.get(2, "label_seq_id"));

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
    try std.testing.expectEqualStrings(".", b2.category("meta").?.scalar("literal_dot").?);
    try std.testing.expectEqualStrings("line1\nline2", b2.category("meta").?.scalar("multiline").?);
    try std.testing.expectEqual(@as(?[]const u8, null), b2.category("meta").?.scalar("missing"));
    try std.testing.expectEqualStrings("loop_", b2.category("tbl").?.get(0, "label").?);
}
