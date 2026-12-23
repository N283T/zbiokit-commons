//! Bioinformatics tabular annotation I/O: VCF 4.x, BED (BED3–BED12), and GFF3 / GTF.
//!
//! Zero-copy line iterators and clean writers. Zero external dependencies, WASM-safe.

const std = @import("std");

pub const Error = error{
    MalformedRecord,
    InvalidNumber,
};

fn trimCr(line: []const u8) []const u8 {
    return std.mem.trimEnd(u8, line, "\r");
}

fn parseOptF64(s: []const u8) Error!?f64 {
    if (s.len == 0 or (s.len == 1 and s[0] == '.')) return null;
    return std.fmt.parseFloat(f64, s) catch return error.InvalidNumber;
}

// ============================================================================
// VCF 4.x (Variant Call Format)
// ============================================================================

pub const vcf = struct {
    /// Zero-copy VCF record borrowing directly from the source buffer.
    pub const Record = struct {
        chrom: []const u8,
        /// 1-based genomic position.
        pos: u64,
        id: []const u8,
        ref: []const u8,
        alt: []const u8,
        qual: ?f64,
        filter: []const u8,
        info: []const u8,
        /// Optional FORMAT column (column 9) and remaining sample columns slice.
        format: []const u8 = "",
        samples_raw: []const u8 = "",

        /// Look up a `KEY=VALUE` entry in `INFO` (returns `""` for flag-only keys, `null` if absent).
        pub fn getInfo(self: Record, key: []const u8) ?[]const u8 {
            if (self.info.len == 0 or std.mem.eql(u8, self.info, ".")) return null;
            var it = std.mem.splitScalar(u8, self.info, ';');
            while (it.next()) |entry| {
                if (std.mem.indexOfScalar(u8, entry, '=')) |eq| {
                    if (std.mem.eql(u8, entry[0..eq], key)) return entry[eq + 1 ..];
                } else if (std.mem.eql(u8, entry, key)) {
                    return "";
                }
            }
            return null;
        }

        pub fn hasFlag(self: Record, flag: []const u8) bool {
            return self.getInfo(flag) != null;
        }
    };

    pub const Iterator = struct {
        lines: std.mem.SplitIterator(u8, .scalar),
        /// Header line (`#CHROM\tPOS\t...`) captured when encountered.
        column_header: ?[]const u8 = null,

        pub fn init(source: []const u8) Iterator {
            return .{ .lines = std.mem.splitScalar(u8, source, '\n') };
        }

        pub fn next(self: *Iterator) Error!?Record {
            while (self.lines.next()) |raw| {
                const line = trimCr(raw);
                if (line.len == 0) continue;
                if (std.mem.startsWith(u8, line, "##")) continue;
                if (line[0] == '#') {
                    self.column_header = line;
                    continue;
                }

                var cols = std.mem.splitScalar(u8, line, '\t');
                const chrom = cols.next() orelse return error.MalformedRecord;
                const pos_s = cols.next() orelse return error.MalformedRecord;
                const id = cols.next() orelse return error.MalformedRecord;
                const ref = cols.next() orelse return error.MalformedRecord;
                const alt = cols.next() orelse return error.MalformedRecord;
                const qual_s = cols.next() orelse return error.MalformedRecord;
                const filter = cols.next() orelse return error.MalformedRecord;
                const info = cols.next() orelse return error.MalformedRecord;
                const format = cols.next() orelse "";
                const samples_raw = cols.rest();

                const pos = std.fmt.parseInt(u64, pos_s, 10) catch return error.InvalidNumber;
                const qual = try parseOptF64(qual_s);
                return .{
                    .chrom = chrom,
                    .pos = pos,
                    .id = id,
                    .ref = ref,
                    .alt = alt,
                    .qual = qual,
                    .filter = filter,
                    .info = info,
                    .format = format,
                    .samples_raw = samples_raw,
                };
            }
            return null;
        }
    };

    pub fn writeRecord(w: *std.Io.Writer, rec: Record) std.Io.Writer.Error!void {
        try w.print("{s}\t{d}\t{s}\t{s}\t{s}\t", .{ rec.chrom, rec.pos, rec.id, rec.ref, rec.alt });
        if (rec.qual) |q| {
            try w.print("{d:.2}", .{q});
        } else {
            try w.writeByte('.');
        }
        try w.print("\t{s}\t{s}", .{ rec.filter, rec.info });
        if (rec.format.len > 0) {
            try w.print("\t{s}", .{rec.format});
            if (rec.samples_raw.len > 0) try w.print("\t{s}", .{rec.samples_raw});
        }
        try w.writeByte('\n');
    }
};

// ============================================================================
// BED (Browser Extensible Data, 0-based half-open [start, end))
// ============================================================================

pub const bed = struct {
    pub const Record = struct {
        chrom: []const u8,
        /// 0-based inclusive start.
        start: u64,
        /// 0-based exclusive end.
        end: u64,
        name: []const u8 = "",
        score: ?f64 = null,
        strand: u8 = '.',
        thick_start: ?u64 = null,
        thick_end: ?u64 = null,
        item_rgb: []const u8 = "",
        block_count: ?u32 = null,
        block_sizes: []const u8 = "",
        block_starts: []const u8 = "",

        pub fn length(self: Record) u64 {
            return if (self.end >= self.start) self.end - self.start else 0;
        }
    };

    pub const Iterator = struct {
        lines: std.mem.SplitIterator(u8, .scalar),

        pub fn init(source: []const u8) Iterator {
            return .{ .lines = std.mem.splitScalar(u8, source, '\n') };
        }

        pub fn next(self: *Iterator) Error!?Record {
            while (self.lines.next()) |raw| {
                const line = trimCr(raw);
                if (line.len == 0 or line[0] == '#') continue;
                if (std.mem.startsWith(u8, line, "track ") or std.mem.startsWith(u8, line, "browser ")) continue;

                var tok = std.mem.tokenizeAny(u8, line, "\t ");
                const chrom = tok.next() orelse continue;
                const s_str = tok.next() orelse return error.MalformedRecord;
                const e_str = tok.next() orelse return error.MalformedRecord;

                var rec: Record = .{
                    .chrom = chrom,
                    .start = std.fmt.parseInt(u64, s_str, 10) catch return error.InvalidNumber,
                    .end = std.fmt.parseInt(u64, e_str, 10) catch return error.InvalidNumber,
                };
                if (tok.next()) |v| rec.name = v else return rec;
                if (tok.next()) |v| rec.score = try parseOptF64(v) else return rec;
                if (tok.next()) |v| rec.strand = if (v.len > 0) v[0] else '.' else return rec;
                if (tok.next()) |v| rec.thick_start = std.fmt.parseInt(u64, v, 10) catch null else return rec;
                if (tok.next()) |v| rec.thick_end = std.fmt.parseInt(u64, v, 10) catch null else return rec;
                if (tok.next()) |v| rec.item_rgb = v else return rec;
                if (tok.next()) |v| rec.block_count = std.fmt.parseInt(u32, v, 10) catch null else return rec;
                if (tok.next()) |v| rec.block_sizes = v else return rec;
                if (tok.next()) |v| rec.block_starts = v else return rec;
                return rec;
            }
            return null;
        }
    };

    pub fn writeBed6(w: *std.Io.Writer, rec: Record) std.Io.Writer.Error!void {
        const name = if (rec.name.len > 0) rec.name else ".";
        if (rec.score) |sc| {
            try w.print("{s}\t{d}\t{d}\t{s}\t{d:.2}\t{c}\n", .{ rec.chrom, rec.start, rec.end, name, sc, rec.strand });
        } else {
            try w.print("{s}\t{d}\t{d}\t{s}\t0\t{c}\n", .{ rec.chrom, rec.start, rec.end, name, rec.strand });
        }
    }
};

// ============================================================================
// GFF3 / GTF (9-column 1-based closed [start, end] genomic feature format)
// ============================================================================

pub const gff = struct {
    pub const Record = struct {
        seqid: []const u8,
        source: []const u8,
        feature_type: []const u8,
        /// 1-based inclusive start.
        start: u64,
        /// 1-based inclusive end.
        end: u64,
        score: ?f64,
        strand: u8,
        phase: ?u8,
        attributes: []const u8,

        /// Look up an attribute in either GFF3 (`key=value;`) or GTF (`key "value";`) syntax.
        pub fn getAttr(self: Record, key: []const u8) ?[]const u8 {
            if (self.attributes.len == 0 or std.mem.eql(u8, self.attributes, ".")) return null;
            var it = std.mem.splitScalar(u8, self.attributes, ';');
            while (it.next()) |raw_part| {
                const part = std.mem.trim(u8, raw_part, " \t");
                if (part.len == 0) continue;
                // GFF3: key=value
                if (std.mem.indexOfScalar(u8, part, '=')) |eq| {
                    if (std.mem.eql(u8, std.mem.trim(u8, part[0..eq], " \t"), key)) {
                        return std.mem.trim(u8, part[eq + 1 ..], " \t");
                    }
                    continue;
                }
                // GTF: key "value" or key value
                if (std.mem.indexOfAny(u8, part, " \t")) |sp| {
                    if (std.mem.eql(u8, part[0..sp], key)) {
                        var val = std.mem.trim(u8, part[sp + 1 ..], " \t");
                        if (val.len >= 2 and val[0] == '"' and val[val.len - 1] == '"') {
                            val = val[1 .. val.len - 1];
                        }
                        return val;
                    }
                }
            }
            return null;
        }
    };

    pub const Iterator = struct {
        lines: std.mem.SplitIterator(u8, .scalar),

        pub fn init(source: []const u8) Iterator {
            return .{ .lines = std.mem.splitScalar(u8, source, '\n') };
        }

        pub fn next(self: *Iterator) Error!?Record {
            while (self.lines.next()) |raw| {
                const line = trimCr(raw);
                if (line.len == 0) continue;
                if (std.mem.eql(u8, line, "##FASTA")) return null; // embedded FASTA section
                if (line[0] == '#') continue;

                var cols = std.mem.splitScalar(u8, line, '\t');
                const seqid = cols.next() orelse return error.MalformedRecord;
                const src = cols.next() orelse return error.MalformedRecord;
                const ftype = cols.next() orelse return error.MalformedRecord;
                const s_str = cols.next() orelse return error.MalformedRecord;
                const e_str = cols.next() orelse return error.MalformedRecord;
                const score_s = cols.next() orelse return error.MalformedRecord;
                const strand_s = cols.next() orelse return error.MalformedRecord;
                const phase_s = cols.next() orelse return error.MalformedRecord;
                const attrs = cols.next() orelse "";

                const phase: ?u8 = if (phase_s.len == 1 and phase_s[0] >= '0' and phase_s[0] <= '2')
                    phase_s[0] - '0'
                else
                    null;

                return .{
                    .seqid = seqid,
                    .source = src,
                    .feature_type = ftype,
                    .start = std.fmt.parseInt(u64, s_str, 10) catch return error.InvalidNumber,
                    .end = std.fmt.parseInt(u64, e_str, 10) catch return error.InvalidNumber,
                    .score = try parseOptF64(score_s),
                    .strand = if (strand_s.len > 0) strand_s[0] else '.',
                    .phase = phase,
                    .attributes = attrs,
                };
            }
            return null;
        }
    };

    pub fn writeRecord(w: *std.Io.Writer, rec: Record) std.Io.Writer.Error!void {
        try w.print("{s}\t{s}\t{s}\t{d}\t{d}\t", .{ rec.seqid, rec.source, rec.feature_type, rec.start, rec.end });
        if (rec.score) |sc| try w.print("{d:.2}", .{sc}) else try w.writeByte('.');
        try w.print("\t{c}\t", .{rec.strand});
        if (rec.phase) |ph| try w.print("{d}", .{ph}) else try w.writeByte('.');
        try w.print("\t{s}\n", .{if (rec.attributes.len > 0) rec.attributes else "."});
    }
};

test "VCF, BED, and GFF3/GTF iterators and attribute lookup" {
    const vcf_src =
        "##fileformat=VCFv4.2\n" ++
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" ++
        "chr1\t10177\trs367896724\tA\tAC\t100.5\tPASS\tAC=1;AF=0.425;DB\tGT\t0/1\n";
    var vit = vcf.Iterator.init(vcf_src);
    const vr = (try vit.next()).?;
    try std.testing.expectEqualStrings("chr1", vr.chrom);
    try std.testing.expectEqual(@as(u64, 10177), vr.pos);
    try std.testing.expectEqualStrings("0.425", vr.getInfo("AF").?);
    try std.testing.expect(vr.hasFlag("DB"));
    try std.testing.expectEqualStrings("0/1", vr.samples_raw);

    const bed_src =
        "track name=peaks\n" ++
        "chr1\t100\t250\tpeak1\t950\t+\n" ++
        "chr2\t500\t600\n";
    var bit = bed.Iterator.init(bed_src);
    const b1 = (try bit.next()).?;
    try std.testing.expectEqual(@as(u64, 150), b1.length());
    try std.testing.expectEqual(@as(u8, '+'), b1.strand);
    const b2 = (try bit.next()).?;
    try std.testing.expectEqual(@as(u64, 100), b2.length());

    const gff_src =
        "##gff-version 3\n" ++
        "chr1\tHAVANA\tgene\t11869\t14409\t.\t+\t.\tID=ENSG00000223972;gene_name=DDX11L1\n" ++
        "chr1\tHAVANA\texon\t11869\t12227\t.\t+\t0\tgene_id \"ENSG00000223972\"; gene_name \"DDX11L1\";\n" ++
        "##FASTA\n" ++
        ">chr1\n" ++
        "ACGT\n";
    var git = gff.Iterator.init(gff_src);
    const g1 = (try git.next()).?;
    try std.testing.expectEqualStrings("DDX11L1", g1.getAttr("gene_name").?);
    const g2 = (try git.next()).?;
    try std.testing.expectEqual(@as(?u8, 0), g2.phase);
    try std.testing.expectEqualStrings("ENSG00000223972", g2.getAttr("gene_id").?);
    try std.testing.expectEqual(@as(?gff.Record, null), try git.next());
}
