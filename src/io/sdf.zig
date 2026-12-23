//! Small-molecule structure I/O: MDL MOL/SDF (V2000 & V3000), Tripos MOL2, and XYZ / Extended XYZ.
//!
//! Designed as a zero-dependency, WASM-safe starter/reference module covering:
//! - Multi-record SDF streaming (`SdfIterator`), single MOL/SDF parsing (`parseMol`),
//!   full V2000 + V3000 atom/bond/charge/isotope/radical/SD-property blocks, and V2000 writer.
//! - Multi-record Tripos MOL2 parser (`mol2.parseAll`) preserving Sybyl atom types and partial charges.
//! - Multi-frame XYZ / Extended XYZ parser & writer (`xyz.parseAll`, `xyz.writeFrame`).

const std = @import("std");
const Allocator = std.mem.Allocator;
const fast_parse = @import("fast_parse.zig");

pub const Error = error{
    MalformedMol,
    MalformedMol2,
    MalformedXyz,
    InvalidNumber,
    UnsupportedVersion,
} || Allocator.Error;

// ============================================================================
// MDL MOL / SDF (V2000 & V3000)
// ============================================================================

pub const MolVersion = enum { v2000, v3000 };

pub const BondOrder = enum(u8) {
    single = 1,
    double = 2,
    triple = 3,
    aromatic = 4,
    query_single_or_double = 5,
    query_single_or_aromatic = 6,
    query_double_or_aromatic = 7,
    any = 8,
    _,
};

pub const Atom = struct {
    x: f64,
    y: f64,
    z: f64,
    symbol: []const u8,
    formal_charge: i8 = 0,
    isotope: u16 = 0,
    radical: u8 = 0,
};

pub const Bond = struct {
    /// 0-based atom indices.
    atom1: u32,
    atom2: u32,
    order: BondOrder,
    /// V2000 stereo (0=none, 1=up, 6=down, 4=either) or V3000 CFG (0..3).
    stereo: u8 = 0,
};

pub const Property = struct {
    key: []const u8,
    value: []const u8,
};

pub const Record = struct {
    arena: std.heap.ArenaAllocator,
    name: []const u8,
    program_line: []const u8,
    comment: []const u8,
    version: MolVersion,
    atoms: []Atom,
    bonds: []Bond,
    properties: []Property,

    pub fn deinit(self: *Record) void {
        self.arena.deinit();
        self.* = undefined;
    }

    pub fn getProperty(self: *const Record, key: []const u8) ?[]const u8 {
        for (self.properties) |p| {
            if (std.mem.eql(u8, p.key, key)) return p.value;
        }
        return null;
    }
};

fn trimLine(raw: []const u8) []const u8 {
    return std.mem.trimEnd(u8, raw, "\r");
}

fn sliceCol(line: []const u8, start: usize, end: usize) []const u8 {
    if (start >= line.len) return "";
    return std.mem.trim(u8, line[start..@min(end, line.len)], " \t");
}

fn parseIntField(comptime T: type, s: []const u8) Error!T {
    const t = std.mem.trim(u8, s, " \t");
    if (t.len == 0) return error.InvalidNumber;
    return fast_parse.parseInt(T, t) catch return error.InvalidNumber;
}

fn parseF64Field(s: []const u8) Error!f64 {
    const t = std.mem.trim(u8, s, " \t");
    if (t.len == 0) return error.InvalidNumber;
    return fast_parse.parseFloat(t) catch return error.InvalidNumber;
}

fn v2000ChargeCodeToFormal(code: i32) i8 {
    return switch (code) {
        1 => 3,
        2 => 2,
        3 => 1,
        5 => -1,
        6 => -2,
        7 => -3,
        else => 0,
    };
}

/// Parse a single MOL or SDF record block (up to `$$$$` or EOF).
pub fn parseRecord(allocator: Allocator, block: []const u8) Error!Record {
    var arena = std.heap.ArenaAllocator.init(allocator);
    errdefer arena.deinit();
    const aa = arena.allocator();

    var lines = std.mem.splitScalar(u8, block, '\n');
    const name = trimLine(lines.next() orelse return error.MalformedMol);
    const program_line = trimLine(lines.next() orelse return error.MalformedMol);
    const comment = trimLine(lines.next() orelse return error.MalformedMol);
    const counts = trimLine(lines.next() orelse return error.MalformedMol);

    const is_v3000 = std.mem.indexOf(u8, counts, "V3000") != null;

    var atoms: std.ArrayList(Atom) = .empty;
    var bonds: std.ArrayList(Bond) = .empty;
    var props: std.ArrayList(Property) = .empty;

    if (is_v3000) {
        try parseV3000Body(aa, &lines, &atoms, &bonds);
    } else {
        const natoms = try parseIntField(usize, sliceCol(counts, 0, 3));
        const nbonds = try parseIntField(usize, sliceCol(counts, 3, 6));
        try atoms.ensureTotalCapacity(aa, natoms);
        try bonds.ensureTotalCapacity(aa, nbonds);

        for (0..natoms) |_| {
            const line = trimLine(lines.next() orelse return error.MalformedMol);
            const x = try parseF64Field(sliceCol(line, 0, 10));
            const y = try parseF64Field(sliceCol(line, 10, 20));
            const z = try parseF64Field(sliceCol(line, 20, 30));
            const sym = sliceCol(line, 31, 34);
            const chg_code = parseIntField(i32, sliceCol(line, 36, 39)) catch 0;
            const formal = v2000ChargeCodeToFormal(chg_code);
            const rad: u8 = if (chg_code == 4) 2 else 0;
            try atoms.append(aa, .{
                .x = x,
                .y = y,
                .z = z,
                .symbol = sym,
                .formal_charge = formal,
                .radical = rad,
            });
        }

        for (0..nbonds) |_| {
            const line = trimLine(lines.next() orelse return error.MalformedMol);
            const a1 = try parseIntField(u32, sliceCol(line, 0, 3));
            const a2 = try parseIntField(u32, sliceCol(line, 3, 6));
            const ord = try parseIntField(u8, sliceCol(line, 6, 9));
            const stereo = parseIntField(u8, sliceCol(line, 9, 12)) catch 0;
            if (a1 == 0 or a2 == 0 or a1 > atoms.items.len or a2 > atoms.items.len) {
                return error.MalformedMol;
            }
            try bonds.append(aa, .{
                .atom1 = a1 - 1,
                .atom2 = a2 - 1,
                .order = @fromBackingInt(@intCast(ord)),
                .stereo = stereo,
            });
        }

        // Property lines until `M  END`.
        var cleared_legacy_chg = false;
        while (lines.next()) |raw| {
            const line = trimLine(raw);
            if (std.mem.startsWith(u8, line, "M  END")) break;
            if (std.mem.startsWith(u8, line, "M  CHG")) {
                if (!cleared_legacy_chg) {
                    for (atoms.items) |*a| a.formal_charge = 0;
                    cleared_legacy_chg = true;
                }
                const count = parseIntField(usize, sliceCol(line, 6, 9)) catch continue;
                var k: usize = 0;
                while (k < count) : (k += 1) {
                    const base = 10 + k * 8;
                    const idx = parseIntField(usize, sliceCol(line, base, base + 3)) catch break;
                    const val = parseIntField(i8, sliceCol(line, base + 4, base + 7)) catch break;
                    if (idx >= 1 and idx <= atoms.items.len) {
                        atoms.items[idx - 1].formal_charge = val;
                    }
                }
            } else if (std.mem.startsWith(u8, line, "M  ISO")) {
                const count = parseIntField(usize, sliceCol(line, 6, 9)) catch continue;
                var k: usize = 0;
                while (k < count) : (k += 1) {
                    const base = 10 + k * 8;
                    const idx = parseIntField(usize, sliceCol(line, base, base + 3)) catch break;
                    const val = parseIntField(u16, sliceCol(line, base + 4, base + 7)) catch break;
                    if (idx >= 1 and idx <= atoms.items.len) {
                        atoms.items[idx - 1].isotope = val;
                    }
                }
            } else if (std.mem.startsWith(u8, line, "M  RAD")) {
                const count = parseIntField(usize, sliceCol(line, 6, 9)) catch continue;
                var k: usize = 0;
                while (k < count) : (k += 1) {
                    const base = 10 + k * 8;
                    const idx = parseIntField(usize, sliceCol(line, base, base + 3)) catch break;
                    const val = parseIntField(u8, sliceCol(line, base + 4, base + 7)) catch break;
                    if (idx >= 1 and idx <= atoms.items.len) {
                        atoms.items[idx - 1].radical = val;
                    }
                }
            }
        }
    }

    // Parse SD data items (`> <KEY>\nvalue\n\n`) until `$$$$` or EOF.
    while (lines.next()) |raw| {
        const line = trimLine(raw);
        if (std.mem.eql(u8, std.mem.trim(u8, line, " \t"), "$$$$")) break;
        if (line.len > 0 and line[0] == '>') {
            const lb = std.mem.indexOfScalar(u8, line, '<') orelse continue;
            const rb = std.mem.indexOfScalarPos(u8, line, lb + 1, '>') orelse continue;
            const key = line[lb + 1 .. rb];
            var val_buf: std.ArrayList(u8) = .empty;
            var first = true;
            while (lines.next()) |vraw| {
                const vline = trimLine(vraw);
                if (vline.len == 0) break;
                if (std.mem.eql(u8, std.mem.trim(u8, vline, " \t"), "$$$$")) break;
                if (!first) try val_buf.append(aa, '\n');
                try val_buf.appendSlice(aa, vline);
                first = false;
            }
            try props.append(aa, .{ .key = key, .value = val_buf.items });
        }
    }

    return .{
        .arena = arena,
        .name = name,
        .program_line = program_line,
        .comment = comment,
        .version = if (is_v3000) .v3000 else .v2000,
        .atoms = atoms.items,
        .bonds = bonds.items,
        .properties = props.items,
    };
}

fn parseV3000Body(
    aa: Allocator,
    lines: *std.mem.SplitIterator(u8, .scalar),
    atoms: *std.ArrayList(Atom),
    bonds: *std.ArrayList(Bond),
) Error!void {
    const State = enum { top, atom, bond };
    var state: State = .top;
    var id_to_idx: std.AutoHashMapUnmanaged(u32, u32) = .empty;

    while (lines.next()) |raw| {
        const line = trimLine(raw);
        if (std.mem.startsWith(u8, line, "M  END")) break;
        if (!std.mem.startsWith(u8, line, "M  V30 ")) continue;
        const body = std.mem.trim(u8, line[7..], " \t");

        if (std.mem.eql(u8, body, "BEGIN ATOM")) {
            state = .atom;
            continue;
        } else if (std.mem.eql(u8, body, "END ATOM")) {
            state = .top;
            continue;
        } else if (std.mem.eql(u8, body, "BEGIN BOND")) {
            state = .bond;
            continue;
        } else if (std.mem.eql(u8, body, "END BOND")) {
            state = .top;
            continue;
        }

        switch (state) {
            .atom => {
                var tok = std.mem.tokenizeAny(u8, body, " \t");
                const id_s = tok.next() orelse return error.MalformedMol;
                const sym = tok.next() orelse return error.MalformedMol;
                const xs = tok.next() orelse return error.MalformedMol;
                const ys = tok.next() orelse return error.MalformedMol;
                const zs = tok.next() orelse return error.MalformedMol;
                _ = tok.next(); // aamap
                const id = try parseIntField(u32, id_s);
                var atom: Atom = .{
                    .x = try parseF64Field(xs),
                    .y = try parseF64Field(ys),
                    .z = try parseF64Field(zs),
                    .symbol = sym,
                };
                while (tok.next()) |kv| {
                    if (std.mem.startsWith(u8, kv, "CHG=")) {
                        atom.formal_charge = parseIntField(i8, kv[4..]) catch 0;
                    } else if (std.mem.startsWith(u8, kv, "MASS=")) {
                        atom.isotope = parseIntField(u16, kv[5..]) catch 0;
                    } else if (std.mem.startsWith(u8, kv, "RAD=")) {
                        atom.radical = parseIntField(u8, kv[4..]) catch 0;
                    }
                }
                const idx: u32 = @intCast(atoms.items.len);
                try id_to_idx.put(aa, id, idx);
                try atoms.append(aa, atom);
            },
            .bond => {
                var tok = std.mem.tokenizeAny(u8, body, " \t");
                _ = tok.next() orelse return error.MalformedMol; // bond id
                const ord_s = tok.next() orelse return error.MalformedMol;
                const a1_s = tok.next() orelse return error.MalformedMol;
                const a2_s = tok.next() orelse return error.MalformedMol;
                const a1_id = try parseIntField(u32, a1_s);
                const a2_id = try parseIntField(u32, a2_s);
                const idx1 = id_to_idx.get(a1_id) orelse return error.MalformedMol;
                const idx2 = id_to_idx.get(a2_id) orelse return error.MalformedMol;
                var stereo: u8 = 0;
                while (tok.next()) |kv| {
                    if (std.mem.startsWith(u8, kv, "CFG=")) {
                        stereo = parseIntField(u8, kv[4..]) catch 0;
                    }
                }
                try bonds.append(aa, .{
                    .atom1 = idx1,
                    .atom2 = idx2,
                    .order = @fromBackingInt(@intCast(try parseIntField(u8, ord_s))),
                    .stereo = stereo,
                });
            },
            .top => {},
        }
    }
}

/// Streaming multi-record SDF iterator over an in-memory buffer.
pub const SdfIterator = struct {
    source: []const u8,
    pos: usize = 0,

    pub fn init(source: []const u8) SdfIterator {
        return .{ .source = source, .pos = 0 };
    }

    pub fn next(self: *SdfIterator, allocator: Allocator) Error!?Record {
        // Skip leading blank lines if at end of file.
        while (self.pos < self.source.len and
            (self.source[self.pos] == '\n' or self.source[self.pos] == '\r'))
        {
            if (std.mem.trim(u8, self.source[self.pos..], " \t\r\n").len == 0) return null;
            break;
        }
        if (self.pos >= self.source.len) return null;
        if (std.mem.trim(u8, self.source[self.pos..], " \t\r\n").len == 0) return null;

        const start = self.pos;
        // Locate `$$$$` delimiter on its own line.
        var cursor = start;
        var end = self.source.len;
        var next_pos = self.source.len;
        while (cursor < self.source.len) {
            const nl = std.mem.indexOfScalarPos(u8, self.source, cursor, '\n') orelse self.source.len;
            const line = std.mem.trim(u8, self.source[cursor..nl], " \t\r");
            if (std.mem.eql(u8, line, "$$$$")) {
                end = nl;
                next_pos = if (nl < self.source.len) nl + 1 else self.source.len;
                break;
            }
            cursor = if (nl < self.source.len) nl + 1 else self.source.len;
        }
        self.pos = next_pos;
        return try parseRecord(allocator, self.source[start..end]);
    }
};

/// Write a single SDF record in V2000 format (including `M  CHG`, SD properties, and `$$$$`).
pub fn writeSdfV2000(w: *std.Io.Writer, rec: *const Record) std.Io.Writer.Error!void {
    try w.writeAll(rec.name);
    try w.writeByte('\n');
    try w.writeAll(if (rec.program_line.len > 0) rec.program_line else "  zbiokit-commons");
    try w.writeByte('\n');
    try w.writeAll(rec.comment);
    try w.writeByte('\n');
    try w.print("{d:3}{d:3}  0  0  0  0  0  0  0  0999 V2000\n", .{ rec.atoms.len, rec.bonds.len });

    for (rec.atoms) |a| {
        try w.print(
            "{d:10.4}{d:10.4}{d:10.4} {s:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n",
            .{ a.x, a.y, a.z, a.symbol },
        );
    }
    for (rec.bonds) |b| {
        try w.print("{d:3}{d:3}{d:3}{d:3}  0  0  0\n", .{
            b.atom1 + 1,
            b.atom2 + 1,
            @backingInt(b.order),
            b.stereo,
        });
    }

    // Emit M  CHG in groups of up to 8 entries.
    var chg_indices: [8]usize = undefined;
    var chg_count: usize = 0;
    for (rec.atoms, 0..) |a, i| {
        if (a.formal_charge != 0) {
            chg_indices[chg_count] = i;
            chg_count += 1;
            if (chg_count == 8) {
                try writeMChgLine(w, rec.atoms, chg_indices[0..chg_count]);
                chg_count = 0;
            }
        }
    }
    if (chg_count > 0) {
        try writeMChgLine(w, rec.atoms, chg_indices[0..chg_count]);
    }

    try w.writeAll("M  END\n");
    for (rec.properties) |p| {
        try w.print("> <{s}>\n{s}\n\n", .{ p.key, p.value });
    }
    try w.writeAll("$$$$\n");
}

fn writeMChgLine(w: *std.Io.Writer, atoms: []const Atom, idxs: []const usize) std.Io.Writer.Error!void {
    try w.print("M  CHG{d:3}", .{idxs.len});
    for (idxs) |idx| {
        try w.print(" {d:3} {d:3}", .{ idx + 1, atoms[idx].formal_charge });
    }
    try w.writeByte('\n');
}

// ============================================================================
// Tripos MOL2
// ============================================================================

pub const mol2 = struct {
    pub const Mol2Atom = struct {
        id: u32,
        name: []const u8,
        x: f64,
        y: f64,
        z: f64,
        sybyl_type: []const u8,
        subst_id: i32 = 0,
        subst_name: []const u8 = "",
        charge: f64 = 0.0,
    };

    pub const Mol2Bond = struct {
        id: u32,
        atom1: u32,
        atom2: u32,
        bond_type: []const u8,
    };

    pub const Mol2Record = struct {
        name: []const u8,
        mol_type: []const u8,
        charge_type: []const u8,
        atoms: []Mol2Atom,
        bonds: []Mol2Bond,
    };

    pub const Mol2List = struct {
        arena: std.heap.ArenaAllocator,
        records: []Mol2Record,

        pub fn deinit(self: *Mol2List) void {
            self.arena.deinit();
            self.* = undefined;
        }
    };

    /// Parse all `@<TRIPOS>MOLECULE` records from a MOL2 buffer.
    pub fn parseAll(allocator: Allocator, source: []const u8) Error!Mol2List {
        var arena = std.heap.ArenaAllocator.init(allocator);
        errdefer arena.deinit();
        const aa = arena.allocator();

        var records: std.ArrayList(Mol2Record) = .empty;
        var lines = std.mem.splitScalar(u8, source, '\n');

        const Section = enum { none, molecule, atom, bond, other };
        var section: Section = .none;
        var mol_line_idx: usize = 0;

        var cur_name: []const u8 = "";
        var cur_mol_type: []const u8 = "";
        var cur_chg_type: []const u8 = "";
        var cur_atoms: std.ArrayList(Mol2Atom) = .empty;
        var cur_bonds: std.ArrayList(Mol2Bond) = .empty;
        var have_mol = false;

        while (lines.next()) |raw| {
            const line = std.mem.trim(u8, trimLine(raw), " \t");
            if (line.len == 0 or line[0] == '#') continue;

            if (std.mem.startsWith(u8, line, "@<TRIPOS>")) {
                const tag = line["@<TRIPOS>".len..];
                if (std.mem.eql(u8, tag, "MOLECULE")) {
                    if (have_mol) {
                        try records.append(aa, .{
                            .name = cur_name,
                            .mol_type = cur_mol_type,
                            .charge_type = cur_chg_type,
                            .atoms = cur_atoms.items,
                            .bonds = cur_bonds.items,
                        });
                        cur_atoms = .empty;
                        cur_bonds = .empty;
                    }
                    have_mol = true;
                    section = .molecule;
                    mol_line_idx = 0;
                    cur_name = "";
                    cur_mol_type = "";
                    cur_chg_type = "";
                } else if (std.mem.eql(u8, tag, "ATOM")) {
                    section = .atom;
                } else if (std.mem.eql(u8, tag, "BOND")) {
                    section = .bond;
                } else {
                    section = .other;
                }
                continue;
            }

            switch (section) {
                .molecule => {
                    switch (mol_line_idx) {
                        0 => cur_name = line,
                        1 => {}, // counts line
                        2 => cur_mol_type = line,
                        3 => cur_chg_type = line,
                        else => {},
                    }
                    mol_line_idx += 1;
                },
                .atom => {
                    var tok = std.mem.tokenizeAny(u8, line, " \t");
                    const id = try parseIntField(u32, tok.next() orelse return error.MalformedMol2);
                    const name = tok.next() orelse return error.MalformedMol2;
                    const x = try parseF64Field(tok.next() orelse return error.MalformedMol2);
                    const y = try parseF64Field(tok.next() orelse return error.MalformedMol2);
                    const z = try parseF64Field(tok.next() orelse return error.MalformedMol2);
                    const stype = tok.next() orelse return error.MalformedMol2;
                    const sid = if (tok.next()) |s| parseIntField(i32, s) catch 0 else 0;
                    const sname = tok.next() orelse "";
                    const chg = if (tok.next()) |s| parseF64Field(s) catch 0.0 else 0.0;
                    try cur_atoms.append(aa, .{
                        .id = id,
                        .name = name,
                        .x = x,
                        .y = y,
                        .z = z,
                        .sybyl_type = stype,
                        .subst_id = sid,
                        .subst_name = sname,
                        .charge = chg,
                    });
                },
                .bond => {
                    var tok = std.mem.tokenizeAny(u8, line, " \t");
                    const id = try parseIntField(u32, tok.next() orelse return error.MalformedMol2);
                    const a1 = try parseIntField(u32, tok.next() orelse return error.MalformedMol2);
                    const a2 = try parseIntField(u32, tok.next() orelse return error.MalformedMol2);
                    const btype = tok.next() orelse return error.MalformedMol2;
                    try cur_bonds.append(aa, .{
                        .id = id,
                        .atom1 = a1,
                        .atom2 = a2,
                        .bond_type = btype,
                    });
                },
                .none, .other => {},
            }
        }

        if (have_mol) {
            try records.append(aa, .{
                .name = cur_name,
                .mol_type = cur_mol_type,
                .charge_type = cur_chg_type,
                .atoms = cur_atoms.items,
                .bonds = cur_bonds.items,
            });
        }

        return .{ .arena = arena, .records = records.items };
    }
};

// ============================================================================
// XYZ / Extended XYZ
// ============================================================================

pub const xyz = struct {
    pub const XyzAtom = struct {
        symbol: []const u8,
        x: f64,
        y: f64,
        z: f64,
    };

    pub const Frame = struct {
        comment: []const u8,
        /// Optional 3x3 lattice vectors parsed from Extended XYZ `Lattice="..."`.
        lattice: ?[9]f64 = null,
        atoms: []XyzAtom,
    };

    pub const FrameList = struct {
        arena: std.heap.ArenaAllocator,
        frames: []Frame,

        pub fn deinit(self: *FrameList) void {
            self.arena.deinit();
            self.* = undefined;
        }
    };

    fn parseLattice(comment: []const u8) ?[9]f64 {
        const key = "Lattice=\"";
        const start = (std.mem.indexOf(u8, comment, key) orelse return null) + key.len;
        const end = std.mem.indexOfScalarPos(u8, comment, start, '"') orelse return null;
        var tok = std.mem.tokenizeAny(u8, comment[start..end], " \t");
        var out: [9]f64 = undefined;
        for (0..9) |i| {
            const s = tok.next() orelse return null;
            out[i] = std.fmt.parseFloat(f64, s) catch return null;
        }
        return out;
    }

    pub fn parseAll(allocator: Allocator, source: []const u8) Error!FrameList {
        var arena = std.heap.ArenaAllocator.init(allocator);
        errdefer arena.deinit();
        const aa = arena.allocator();

        var frames: std.ArrayList(Frame) = .empty;
        var lines = std.mem.splitScalar(u8, source, '\n');

        while (lines.next()) |raw| {
            const count_line = std.mem.trim(u8, trimLine(raw), " \t");
            if (count_line.len == 0) continue;
            const n = parseIntField(usize, count_line) catch return error.MalformedXyz;
            const comment = trimLine(lines.next() orelse return error.MalformedXyz);
            const atoms = try aa.alloc(XyzAtom, n);
            for (atoms) |*a| {
                const aline = trimLine(lines.next() orelse return error.MalformedXyz);
                var tok = std.mem.tokenizeAny(u8, aline, " \t");
                const sym = tok.next() orelse return error.MalformedXyz;
                const x = try parseF64Field(tok.next() orelse return error.MalformedXyz);
                const y = try parseF64Field(tok.next() orelse return error.MalformedXyz);
                const z = try parseF64Field(tok.next() orelse return error.MalformedXyz);
                a.* = .{ .symbol = sym, .x = x, .y = y, .z = z };
            }
            try frames.append(aa, .{
                .comment = comment,
                .lattice = parseLattice(comment),
                .atoms = atoms,
            });
        }

        return .{ .arena = arena, .frames = frames.items };
    }

    pub fn writeFrame(w: *std.Io.Writer, frame: Frame) std.Io.Writer.Error!void {
        try w.print("{d}\n{s}\n", .{ frame.atoms.len, frame.comment });
        for (frame.atoms) |a| {
            try w.print("{s:<3} {d:14.6} {d:14.6} {d:14.6}\n", .{ a.symbol, a.x, a.y, a.z });
        }
    }
};

test "SDF V2000 & V3000 multi-record streaming and writer round-trip" {
    const alloc = std.testing.allocator;
    const sdf_text =
        \\acetate
        \\  zbiokit
        \\
        \\  3  2  0  0  0  0  0  0  0  0999 V2000
        \\    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        \\    1.2500    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
        \\   -0.6250    1.0825    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
        \\  1  2  2  0  0  0  0
        \\  1  3  1  0  0  0  0
        \\M  CHG  1   3  -1
        \\M  END
        \\> <SMILES>
        \\CC(=O)[O-]
        \\
        \\$$$$
        \\water_v3000
        \\  zbiokit
        \\
        \\  0  0  0  0  0  0  0  0  0  0999 V3000
        \\M  V30 BEGIN CTAB
        \\M  V30 COUNTS 3 2 0 0 0
        \\M  V30 BEGIN ATOM
        \\M  V30 1 O 0.0 0.0 0.0 0
        \\M  V30 2 H 0.96 0.0 0.0 0
        \\M  V30 3 H -0.24 0.93 0.0 0
        \\M  V30 END ATOM
        \\M  V30 BEGIN BOND
        \\M  V30 1 1 1 2
        \\M  V30 2 1 1 3
        \\M  V30 END BOND
        \\M  V30 END CTAB
        \\M  END
        \\> <ID>
        \\HOH
        \\
        \\$$$$
        \\
    ;

    var it = SdfIterator.init(sdf_text);
    var r1 = (try it.next(alloc)).?;
    defer r1.deinit();
    try std.testing.expectEqualStrings("acetate", r1.name);
    try std.testing.expectEqual(MolVersion.v2000, r1.version);
    try std.testing.expectEqual(@as(usize, 3), r1.atoms.len);
    try std.testing.expectEqual(@as(i8, -1), r1.atoms[2].formal_charge);
    try std.testing.expectEqualStrings("CC(=O)[O-]", r1.getProperty("SMILES").?);

    // Round-trip write & re-parse V2000.
    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();
    try writeSdfV2000(&aw.writer, &r1);
    var r1_rt = try parseRecord(alloc, aw.written());
    defer r1_rt.deinit();
    try std.testing.expectEqual(@as(i8, -1), r1_rt.atoms[2].formal_charge);
    try std.testing.expectEqualStrings("CC(=O)[O-]", r1_rt.getProperty("SMILES").?);

    var r2 = (try it.next(alloc)).?;
    defer r2.deinit();
    try std.testing.expectEqual(MolVersion.v3000, r2.version);
    try std.testing.expectEqual(@as(usize, 3), r2.atoms.len);
    try std.testing.expectEqual(@as(usize, 2), r2.bonds.len);
    try std.testing.expectEqualStrings("HOH", r2.getProperty("ID").?);
    try std.testing.expectEqual(@as(?Record, null), try it.next(alloc));
}

test "MOL2 and Extended XYZ parsing" {
    const alloc = std.testing.allocator;
    const m2 =
        \\@<TRIPOS>MOLECULE
        \\ethanol
        \\ 2 1 0 0 0
        \\SMALL
        \\GASTEIGER
        \\@<TRIPOS>ATOM
        \\ 1 C1 0.000 0.000 0.000 C.3 1 LIG 0.12
        \\ 2 O1 1.430 0.000 0.000 O.3 1 LIG -0.38
        \\@<TRIPOS>BOND
        \\ 1 1 2 1
        \\
    ;
    var ml = try mol2.parseAll(alloc, m2);
    defer ml.deinit();
    try std.testing.expectEqual(@as(usize, 1), ml.records.len);
    try std.testing.expectEqualStrings("C.3", ml.records[0].atoms[0].sybyl_type);
    try std.testing.expectApproxEqAbs(@as(f64, -0.38), ml.records[0].atoms[1].charge, 1e-6);

    const xyz_src =
        \\2
        \\Lattice="10.0 0.0 0.0 0.0 10.0 0.0 0.0 0.0 10.0" Properties=species:S:1:pos:R:3
        \\O 0.0 0.0 0.0
        \\H 0.96 0.0 0.0
        \\
    ;
    var fl = try xyz.parseAll(alloc, xyz_src);
    defer fl.deinit();
    try std.testing.expectEqual(@as(usize, 1), fl.frames.len);
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), fl.frames[0].lattice.?[0], 1e-6);
    try std.testing.expectEqualStrings("H", fl.frames[0].atoms[1].symbol);
}
