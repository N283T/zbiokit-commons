//! PDB and PQR record I/O with hybrid-36 encoding/decoding.
//!
//! Provides both:
//! 1. **Coordinate-focused fast parser (`parseAtoms`)** — zero-copy `ATOM`/`HETATM`
//!    extraction with element fallback and `MODEL` tracking.
//! 2. **Full metadata record iterator (`RecordIterator`)** — zero-copy streaming over
//!    `HEADER`, `TITLE`, `EXPDTA`, `REMARK`, `SEQRES`, `CRYST1`, `SSBOND`, `CONECT`,
//!    `MODEL`, `ENDMDL`, `TER`, `ATOM`, `HETATM`, and `END`.
//! 3. **Hybrid-36 & fixed-column writers (`hybrid36`, `writeAtomRecord`, `writePqrRecord`)**.
//!
//! WASM-safe, zero external dependencies.

const std = @import("std");
const Allocator = std.mem.Allocator;
const fast_parse = @import("fast_parse.zig");

pub const Error = error{
    InvalidHybrid36,
    InvalidNumber,
    MalformedRecord,
    ValueOutOfRange,
} || Allocator.Error;

// ============================================================================
// Hybrid-36 (CCTBX / PDB standard for >99,999 atoms or >9,999 residues)
// ============================================================================

pub const hybrid36 = struct {
    const digits_upper = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";
    const digits_lower = "0123456789abcdefghijklmnopqrstuvwxyz";

    /// Decode a PDB hybrid-36 integer field of `width` (typically 4 or 5).
    /// Standard base-10 integers (including negative residue numbers) decode directly;
    /// leading `A..Z` encodes values >= 10^width, leading `a..z` encodes the upper range.
    pub fn decode(comptime width: usize, field: []const u8) Error!i32 {
        const s = std.mem.trim(u8, field, " \t\r\n");
        if (s.len == 0) return error.InvalidHybrid36;

        // Plain decimal (including negative values).
        if (s[0] == '-' or s[0] == '+' or std.ascii.isDigit(s[0])) {
            return std.fmt.parseInt(i32, s, 10) catch return error.InvalidHybrid36;
        }

        const dec_limit: i64 = comptime std.math.powi(i64, 10, @intCast(width)) catch unreachable;
        const base36_pow: i64 = comptime std.math.powi(i64, 36, @intCast(width - 1)) catch unreachable;

        if (s[0] >= 'A' and s[0] <= 'Z') {
            if (s.len != width) return error.InvalidHybrid36;
            var val: i64 = 0;
            for (s) |c| {
                const d: i64 = if (c >= '0' and c <= '9')
                    c - '0'
                else if (c >= 'A' and c <= 'Z')
                    10 + (c - 'A')
                else
                    return error.InvalidHybrid36;
                val = val * 36 + d;
            }
            const offset = 10 * base36_pow;
            return std.math.cast(i32, val - offset + dec_limit) orelse error.ValueOutOfRange;
        } else if (s[0] >= 'a' and s[0] <= 'z') {
            if (s.len != width) return error.InvalidHybrid36;
            var val: i64 = 0;
            for (s) |c| {
                const d: i64 = if (c >= '0' and c <= '9')
                    c - '0'
                else if (c >= 'a' and c <= 'z')
                    10 + (c - 'a')
                else
                    return error.InvalidHybrid36;
                val = val * 36 + d;
            }
            const upper_span = 26 * base36_pow;
            const offset = 10 * base36_pow;
            return std.math.cast(i32, val - offset + dec_limit + upper_span) orelse error.ValueOutOfRange;
        }

        return error.InvalidHybrid36;
    }

    /// Encode an integer into a right-justified `width`-character PDB field using hybrid-36.
    pub fn encode(comptime width: usize, value: i32) Error![width]u8 {
        var buf: [width]u8 = @splat(' ');
        const dec_limit: i64 = comptime std.math.powi(i64, 10, @intCast(width)) catch unreachable;
        const dec_min: i64 = -(comptime std.math.powi(i64, 10, @intCast(width - 1)) catch unreachable) + 1;
        const base36_pow: i64 = comptime std.math.powi(i64, 36, @intCast(width - 1)) catch unreachable;
        const upper_span = 26 * base36_pow;
        const v: i64 = value;

        if (v >= dec_min and v < dec_limit) {
            var tmp: [32]u8 = undefined;
            const s = std.fmt.bufPrint(&tmp, "{d}", .{value}) catch unreachable;
            if (s.len > width) return error.ValueOutOfRange;
            @memcpy(buf[width - s.len ..], s);
            return buf;
        }
        if (v < dec_min) return error.ValueOutOfRange;

        const above = v - dec_limit;
        if (above < upper_span) {
            var n = above + 10 * base36_pow;
            var i: usize = width;
            while (i > 0) {
                i -= 1;
                buf[i] = digits_upper[@intCast(@mod(n, 36))];
                n = @divTrunc(n, 36);
            }
            return buf;
        }
        const above2 = above - upper_span;
        if (above2 < upper_span) {
            var n = above2 + 10 * base36_pow;
            var i: usize = width;
            while (i > 0) {
                i -= 1;
                buf[i] = digits_lower[@intCast(@mod(n, 36))];
                n = @divTrunc(n, 36);
            }
            return buf;
        }
        return error.ValueOutOfRange;
    }
};

// ============================================================================
// Typed PDB records
// ============================================================================

pub const AtomLine = struct {
    is_hetatm: bool,
    serial: i32,
    /// Raw 4-character atom name slice (untrimmed) and trimmed slice.
    raw_name: []const u8,
    name: []const u8,
    alt_loc: u8,
    res_name: []const u8,
    chain_id: u8,
    res_seq: i32,
    i_code: u8,
    x: f64,
    y: f64,
    z: f64,
    occupancy: f64,
    temp_factor: f64,
    element: []const u8,
    charge: []const u8,
    model_num: i32 = 1,
};

pub const Cryst1 = struct {
    a: f64,
    b: f64,
    c: f64,
    alpha: f64,
    beta: f64,
    gamma: f64,
    space_group: []const u8,
    z_value: ?i32,
};

pub const Ssbond = struct {
    serial: i32,
    chain1: u8,
    seq1: i32,
    icode1: u8,
    chain2: u8,
    seq2: i32,
    icode2: u8,
    length: ?f64,
};

pub const Conect = struct {
    serial: i32,
    bonded: [4]i32,
    bonded_count: u8,
};

pub const Seqres = struct {
    ser_num: i32,
    chain_id: u8,
    num_res: i32,
    residues_raw: []const u8,
};

pub const Record = union(enum) {
    header: []const u8,
    title: []const u8,
    expdta: []const u8,
    remark: struct { num: i32, text: []const u8 },
    seqres: Seqres,
    cryst1: Cryst1,
    ssbond: Ssbond,
    conect: Conect,
    model: i32,
    endmdl,
    ter: struct { serial: ?i32, chain_id: u8 },
    atom: AtomLine,
    end,
    other: []const u8,
};

fn fieldSlice(line: []const u8, start: usize, end: usize) []const u8 {
    if (start >= line.len) return "";
    return line[start..@min(end, line.len)];
}

fn trimField(line: []const u8, start: usize, end: usize) []const u8 {
    return std.mem.trim(u8, fieldSlice(line, start, end), " \t\r\n");
}

fn parseF64(s: []const u8) Error!f64 {
    const t = std.mem.trim(u8, s, " \t\r\n");
    if (t.len == 0) return error.InvalidNumber;
    return fast_parse.parseFloat(t) catch return error.InvalidNumber;
}

/// Infer element symbol from a 4-column PDB atom name when columns 77-78 are absent.
pub fn inferElementFromAtomName(raw_name: []const u8) []const u8 {
    if (raw_name.len == 0) return "";
    // Column 13 (index 0) space or digit typically indicates a 1-character element (e.g. " CA ", "1HB ").
    if (raw_name[0] == ' ' or std.ascii.isDigit(raw_name[0])) {
        const trimmed = std.mem.trim(u8, raw_name, " 0123456789");
        if (trimmed.len > 0) return trimmed[0..1];
        return "";
    }
    // Left-aligned 2-letter elements (e.g. "FE  ", "ZN  ", "CL  ", "NA  ", "MG  ", "CA  ").
    const trimmed = std.mem.trim(u8, raw_name, " ");
    if (trimmed.len >= 2 and std.ascii.isAlphabetic(trimmed[0]) and std.ascii.isAlphabetic(trimmed[1])) {
        // Distinguish 4-char hydrogen names like "HD11" or "HG21" from 2-letter metals.
        if (trimmed[0] == 'H' and trimmed.len == 4) return "H";
        return trimmed[0..2];
    }
    return if (trimmed.len > 0) trimmed[0..1] else "";
}

/// Parse a single PDB `ATOM  ` or `HETATM` line (zero-copy slices borrow from `line`).
pub fn parseAtomLine(line: []const u8, model_num: i32) Error!AtomLine {
    if (line.len < 54) return error.MalformedRecord;
    const is_het = std.mem.startsWith(u8, line, "HETATM");
    if (!is_het and !std.mem.startsWith(u8, line, "ATOM  ")) return error.MalformedRecord;

    const serial = try hybrid36.decode(5, fieldSlice(line, 6, 11));
    const raw_name = fieldSlice(line, 12, 16);
    const name = std.mem.trim(u8, raw_name, " ");
    const alt_raw = if (line.len > 16) line[16] else ' ';
    const alt_loc: u8 = if (alt_raw == ' ') 0 else alt_raw;
    const res_name = trimField(line, 17, 20);
    const chain_raw = if (line.len > 21) line[21] else ' ';
    const chain_id: u8 = if (chain_raw == ' ') ' ' else chain_raw;
    const res_seq = try hybrid36.decode(4, fieldSlice(line, 22, 26));
    const ic_raw = if (line.len > 26) line[26] else ' ';
    const i_code: u8 = if (ic_raw == ' ') 0 else ic_raw;

    const x = try parseF64(fieldSlice(line, 30, 38));
    const y = try parseF64(fieldSlice(line, 38, 46));
    const z = try parseF64(fieldSlice(line, 46, 54));
    const occupancy = parseF64(fieldSlice(line, 54, 60)) catch 1.0;
    const temp_factor = parseF64(fieldSlice(line, 60, 66)) catch 0.0;
    const elem_col = trimField(line, 76, 78);
    const element = if (elem_col.len > 0) elem_col else inferElementFromAtomName(raw_name);
    const charge = trimField(line, 78, 80);

    return .{
        .is_hetatm = is_het,
        .serial = serial,
        .raw_name = raw_name,
        .name = name,
        .alt_loc = alt_loc,
        .res_name = res_name,
        .chain_id = chain_id,
        .res_seq = res_seq,
        .i_code = i_code,
        .x = x,
        .y = y,
        .z = z,
        .occupancy = occupancy,
        .temp_factor = temp_factor,
        .element = element,
        .charge = charge,
        .model_num = model_num,
    };
}

/// Zero-copy streaming iterator over every record in a PDB buffer (metadata + coordinates).
pub const RecordIterator = struct {
    lines: std.mem.SplitIterator(u8, .scalar),
    model_num: i32 = 1,
    saw_model: bool = false,

    pub fn init(source: []const u8) RecordIterator {
        return .{
            .lines = std.mem.splitScalar(u8, source, '\n'),
        };
    }

    pub fn next(self: *RecordIterator) Error!?Record {
        while (self.lines.next()) |raw| {
            const line = std.mem.trimEnd(u8, raw, "\r");
            if (line.len == 0) continue;

            if (std.mem.startsWith(u8, line, "ATOM  ") or std.mem.startsWith(u8, line, "HETATM")) {
                return .{ .atom = try parseAtomLine(line, self.model_num) };
            }
            if (std.mem.startsWith(u8, line, "MODEL ")) {
                const m = std.fmt.parseInt(i32, trimField(line, 6, 14), 10) catch
                    if (self.saw_model) self.model_num + 1 else 1;
                self.model_num = m;
                self.saw_model = true;
                return .{ .model = m };
            }
            if (std.mem.startsWith(u8, line, "ENDMDL")) return .endmdl;
            if (std.mem.startsWith(u8, line, "TER")) {
                const ser = hybrid36.decode(5, fieldSlice(line, 6, 11)) catch null;
                const ch: u8 = if (line.len > 21) line[21] else ' ';
                return .{ .ter = .{ .serial = ser, .chain_id = ch } };
            }
            if (std.mem.startsWith(u8, line, "CRYST1")) {
                return .{ .cryst1 = .{
                    .a = try parseF64(fieldSlice(line, 6, 15)),
                    .b = try parseF64(fieldSlice(line, 15, 24)),
                    .c = try parseF64(fieldSlice(line, 24, 33)),
                    .alpha = try parseF64(fieldSlice(line, 33, 40)),
                    .beta = try parseF64(fieldSlice(line, 40, 47)),
                    .gamma = try parseF64(fieldSlice(line, 47, 54)),
                    .space_group = trimField(line, 55, 66),
                    .z_value = std.fmt.parseInt(i32, trimField(line, 66, 70), 10) catch null,
                } };
            }
            if (std.mem.startsWith(u8, line, "SSBOND")) {
                return .{ .ssbond = .{
                    .serial = std.fmt.parseInt(i32, trimField(line, 7, 10), 10) catch 0,
                    .chain1 = if (line.len > 15) line[15] else ' ',
                    .seq1 = hybrid36.decode(4, fieldSlice(line, 17, 21)) catch 0,
                    .icode1 = if (line.len > 21 and line[21] != ' ') line[21] else 0,
                    .chain2 = if (line.len > 29) line[29] else ' ',
                    .seq2 = hybrid36.decode(4, fieldSlice(line, 31, 35)) catch 0,
                    .icode2 = if (line.len > 35 and line[35] != ' ') line[35] else 0,
                    .length = parseF64(fieldSlice(line, 73, 78)) catch null,
                } };
            }
            if (std.mem.startsWith(u8, line, "CONECT")) {
                const ser = hybrid36.decode(5, fieldSlice(line, 6, 11)) catch continue;
                var bonded: [4]i32 = @splat(0);
                var count: u8 = 0;
                const starts = [_]usize{ 11, 16, 21, 26 };
                for (starts) |st| {
                    const f = trimField(line, st, st + 5);
                    if (f.len == 0) continue;
                    if (hybrid36.decode(5, f)) |b| {
                        bonded[count] = b;
                        count += 1;
                    } else |_| {}
                }
                return .{ .conect = .{ .serial = ser, .bonded = bonded, .bonded_count = count } };
            }
            if (std.mem.startsWith(u8, line, "SEQRES")) {
                return .{ .seqres = .{
                    .ser_num = std.fmt.parseInt(i32, trimField(line, 7, 10), 10) catch 0,
                    .chain_id = if (line.len > 11) line[11] else ' ',
                    .num_res = std.fmt.parseInt(i32, trimField(line, 13, 17), 10) catch 0,
                    .residues_raw = trimField(line, 19, 70),
                } };
            }
            if (std.mem.startsWith(u8, line, "HEADER")) return .{ .header = trimField(line, 6, 80) };
            if (std.mem.startsWith(u8, line, "TITLE ")) return .{ .title = trimField(line, 10, 80) };
            if (std.mem.startsWith(u8, line, "EXPDTA")) return .{ .expdta = trimField(line, 10, 80) };
            if (std.mem.startsWith(u8, line, "REMARK")) {
                const num = std.fmt.parseInt(i32, trimField(line, 6, 10), 10) catch 0;
                return .{ .remark = .{ .num = num, .text = trimField(line, 11, 80) } };
            }
            if (std.mem.eql(u8, std.mem.trimEnd(u8, line, " "), "END")) return .end;
            return .{ .other = line };
        }
        return null;
    }
};

pub const AtomParseOptions = struct {
    model_num: ?i32 = null,
    include_hetatm: bool = true,
};

/// Fast coordinate-focused parser returning only `ATOM`/`HETATM` records.
pub fn parseAtoms(allocator: Allocator, source: []const u8, opts: AtomParseOptions) Error![]AtomLine {
    var list: std.ArrayList(AtomLine) = .empty;
    errdefer list.deinit(allocator);

    var it = RecordIterator.init(source);
    while (try it.next()) |rec| {
        if (rec == .atom) {
            const a = rec.atom;
            if (!opts.include_hetatm and a.is_hetatm) continue;
            if (opts.model_num) |want| {
                if (a.model_num != want) continue;
            }
            try list.append(allocator, a);
        }
    }
    return list.toOwnedSlice(allocator);
}

// ============================================================================
// Writers (PDB 80-column with hybrid-36 + PQR)
// ============================================================================

/// Format an atom name into the 4-column PDB field (columns 13-16) following
/// standard PDB alignment conventions.
pub fn formatAtomName(name: []const u8, element: []const u8) [4]u8 {
    var out: [4]u8 = @splat(' ');
    const n = @min(name.len, 4);
    if (n == 4 or element.len >= 2) {
        @memcpy(out[0..n], name[0..n]);
    } else if (n > 0) {
        @memcpy(out[1 .. 1 + n], name[0..n]);
    }
    return out;
}

/// Write a standard 80-column PDB `ATOM`/`HETATM` line with automatic hybrid-36
/// encoding for serial >= 100,000 and res_seq >= 10,000.
pub fn writeAtomRecord(w: *std.Io.Writer, atom: AtomLine) (Error || std.Io.Writer.Error)!void {
    const ser = try hybrid36.encode(5, atom.serial);
    const rseq = try hybrid36.encode(4, atom.res_seq);
    const aname = formatAtomName(atom.name, atom.element);

    var res_buf: [3]u8 = @splat(' ');
    const rn = @min(atom.res_name.len, 3);
    @memcpy(res_buf[3 - rn ..], atom.res_name[0..rn]);

    var elem_buf: [2]u8 = @splat(' ');
    const en = @min(atom.element.len, 2);
    @memcpy(elem_buf[2 - en ..], atom.element[0..en]);

    const rec = if (atom.is_hetatm) "HETATM" else "ATOM  ";
    const alt: u8 = if (atom.alt_loc == 0) ' ' else atom.alt_loc;
    const ch: u8 = if (atom.chain_id == 0) ' ' else atom.chain_id;
    const ic: u8 = if (atom.i_code == 0) ' ' else atom.i_code;

    try w.print(
        "{s}{s} {s}{c}{s} {c}{s}{c}   {d:8.3}{d:8.3}{d:8.3}{d:6.2}{d:6.2}          {s}  \n",
        .{ rec, ser, aname, alt, res_buf, ch, rseq, ic, atom.x, atom.y, atom.z, atom.occupancy, atom.temp_factor, elem_buf },
    );
}

/// Write a whitespace-delimited PQR record (APBS / PDB2PQR convention).
pub fn writePqrRecord(
    w: *std.Io.Writer,
    is_hetatm: bool,
    serial: i32,
    name: []const u8,
    res_name: []const u8,
    chain_id: u8,
    res_seq: i32,
    x: f64,
    y: f64,
    z: f64,
    charge: f64,
    radius: f64,
) std.Io.Writer.Error!void {
    const rec = if (is_hetatm) "HETATM" else "ATOM  ";
    const ch: u8 = if (chain_id == 0) 'A' else chain_id;
    try w.print(
        "{s} {d:5} {s:<4} {s:>3} {c} {d:4}   {d:8.3} {d:8.3} {d:8.3} {d:7.4} {d:6.4}\n",
        .{ rec, serial, name, res_name, ch, res_seq, x, y, z, charge, radius },
    );
}

test "hybrid36 encode/decode round-trip across decimal, uppercase, and lowercase ranges" {
    const cases_5 = [_]i32{ 1, 99999, 100000, 100001, 250000, 43770015, 43770016, 87440031 };
    for (cases_5) |v| {
        const enc = try hybrid36.encode(5, v);
        const dec = try hybrid36.decode(5, &enc);
        try std.testing.expectEqual(v, dec);
    }
    try std.testing.expectEqualStrings("A0000", &(try hybrid36.encode(5, 100000)));
    try std.testing.expectEqualStrings("a0000", &(try hybrid36.encode(5, 43770016)));

    const cases_4 = [_]i32{ -99, 0, 9999, 10000, 50000, 1223055, 1223056, 2436111 };
    for (cases_4) |v| {
        const enc = try hybrid36.encode(4, v);
        const dec = try hybrid36.decode(4, &enc);
        try std.testing.expectEqual(v, dec);
    }
    try std.testing.expectEqualStrings("A000", &(try hybrid36.encode(4, 10000)));
}

test "pdb RecordIterator metadata + coordinates and writer round-trip" {
    const alloc = std.testing.allocator;
    const sample =
        \\HEADER    PLANT PROTEIN                           30-APR-81   1CRN
        \\CRYST1   40.960   18.650   22.520  90.00  90.77  90.00 P 1 21 1      2
        \\SSBOND   1 CYS A    3    CYS A   40                          1555   1555  2.02
        \\MODEL        1
        \\ATOM      1  N   THR A   1      17.047  14.099   3.625  1.00 13.79           N
        \\ATOM  A0000  CA  ALA AA000      16.967  12.784   4.338  1.00 10.80           C
        \\CONECT    1    2    3
        \\ENDMDL
        \\END
        \\
    ;

    var it = RecordIterator.init(sample);
    var saw_cryst = false;
    var saw_ss = false;
    var saw_conect = false;
    var atom_count: usize = 0;
    while (try it.next()) |rec| {
        switch (rec) {
            .cryst1 => |c| {
                saw_cryst = true;
                try std.testing.expectApproxEqAbs(@as(f64, 40.96), c.a, 1e-6);
                try std.testing.expectEqualStrings("P 1 21 1", c.space_group);
            },
            .ssbond => |s| {
                saw_ss = true;
                try std.testing.expectEqual(@as(i32, 3), s.seq1);
                try std.testing.expectEqual(@as(i32, 40), s.seq2);
            },
            .conect => |c| {
                saw_conect = true;
                try std.testing.expectEqual(@as(u8, 2), c.bonded_count);
                try std.testing.expectEqual(@as(i32, 2), c.bonded[0]);
            },
            .atom => |a| {
                atom_count += 1;
                if (atom_count == 2) {
                    try std.testing.expectEqual(@as(i32, 100000), a.serial);
                    try std.testing.expectEqual(@as(i32, 10000), a.res_seq);
                }
            },
            else => {},
        }
    }
    try std.testing.expect(saw_cryst and saw_ss and saw_conect);
    try std.testing.expectEqual(@as(usize, 2), atom_count);

    // Writer round-trip for hybrid-36 serial/resseq.
    const atoms = try parseAtoms(alloc, sample, .{});
    defer alloc.free(atoms);
    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();
    try writeAtomRecord(&aw.writer, atoms[1]);
    const reparsed = try parseAtomLine(std.mem.trimEnd(u8, aw.written(), "\n"), 1);
    try std.testing.expectEqual(@as(i32, 100000), reparsed.serial);
    try std.testing.expectEqual(@as(i32, 10000), reparsed.res_seq);
    try std.testing.expectEqualStrings("CA", reparsed.name);
}
