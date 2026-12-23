//! Biological sequence & MSA I/O: FASTA, FASTQ, A3M, and Stockholm.
//!
//! Zero external dependencies, WASM-safe.

const std = @import("std");
const Allocator = std.mem.Allocator;

pub const Error = error{
    MalformedFasta,
    MalformedFastq,
    MalformedStockholm,
    QualityLengthMismatch,
} || Allocator.Error;

fn trimCr(line: []const u8) []const u8 {
    return std.mem.trimEnd(u8, line, "\r");
}

fn splitHeader(hdr: []const u8) struct { id: []const u8, description: []const u8 } {
    const t = std.mem.trim(u8, hdr, " \t");
    if (std.mem.indexOfAny(u8, t, " \t")) |sp| {
        return .{
            .id = t[0..sp],
            .description = std.mem.trimStart(u8, t[sp + 1 ..], " \t"),
        };
    }
    return .{ .id = t, .description = "" };
}

// ============================================================================
// FASTA
// ============================================================================

pub const fasta = struct {
    pub const Record = struct {
        id: []const u8,
        description: []const u8,
        /// Owned concatenated sequence bytes (whitespace stripped).
        seq: []u8,

        pub fn deinit(self: *Record, allocator: Allocator) void {
            allocator.free(self.seq);
            self.* = undefined;
        }
    };

    pub const Iterator = struct {
        source: []const u8,
        pos: usize = 0,

        pub fn init(source: []const u8) Iterator {
            return .{ .source = source, .pos = 0 };
        }

        pub fn next(self: *Iterator, allocator: Allocator) Error!?Record {
            // Find next `>` header line.
            while (self.pos < self.source.len) {
                const nl = std.mem.indexOfScalarPos(u8, self.source, self.pos, '\n') orelse self.source.len;
                const line = trimCr(self.source[self.pos..nl]);
                self.pos = if (nl < self.source.len) nl + 1 else self.source.len;

                const trimmed = std.mem.trim(u8, line, " \t");
                if (trimmed.len == 0 or trimmed[0] == ';') continue;
                if (trimmed[0] != '>') return error.MalformedFasta;

                const hdr = splitHeader(trimmed[1..]);
                var seq: std.ArrayList(u8) = .empty;
                errdefer seq.deinit(allocator);

                while (self.pos < self.source.len) {
                    const line_start = self.pos;
                    const next_nl = std.mem.indexOfScalarPos(u8, self.source, self.pos, '\n') orelse self.source.len;
                    const sline = trimCr(self.source[line_start..next_nl]);
                    const strim = std.mem.trim(u8, sline, " \t");
                    if (strim.len > 0 and strim[0] == '>') {
                        // Leave next header for the next iteration.
                        break;
                    }
                    self.pos = if (next_nl < self.source.len) next_nl + 1 else self.source.len;
                    if (strim.len == 0 or strim[0] == ';') continue;
                    for (strim) |c| {
                        if (c != ' ' and c != '\t') try seq.append(allocator, c);
                    }
                }

                return .{
                    .id = hdr.id,
                    .description = hdr.description,
                    .seq = try seq.toOwnedSlice(allocator),
                };
            }
            return null;
        }
    };

    /// Write a FASTA record, wrapping sequence lines at `wrap_width` (0 = no wrap).
    pub fn writeRecord(
        w: *std.Io.Writer,
        id: []const u8,
        description: []const u8,
        seq: []const u8,
        wrap_width: usize,
    ) std.Io.Writer.Error!void {
        try w.writeByte('>');
        try w.writeAll(id);
        if (description.len > 0) {
            try w.writeByte(' ');
            try w.writeAll(description);
        }
        try w.writeByte('\n');
        if (wrap_width == 0 or seq.len == 0) {
            try w.writeAll(seq);
            try w.writeByte('\n');
            return;
        }
        var off: usize = 0;
        while (off < seq.len) {
            const n = @min(wrap_width, seq.len - off);
            try w.writeAll(seq[off .. off + n]);
            try w.writeByte('\n');
            off += n;
        }
    }
};

// ============================================================================
// FASTQ
// ============================================================================

pub const fastq = struct {
    /// Zero-copy FASTQ record borrowing from the input buffer.
    pub const Record = struct {
        id: []const u8,
        description: []const u8,
        seq: []const u8,
        qual: []const u8,

        /// Mean Phred quality score using ASCII offset (33 for Sanger/Illumina 1.8+, 64 for legacy).
        pub fn meanPhred(self: Record, offset: u8) f64 {
            if (self.qual.len == 0) return 0.0;
            var sum: u64 = 0;
            for (self.qual) |q| {
                sum += if (q >= offset) q - offset else 0;
            }
            return @as(f64, @floatFromInt(sum)) / @as(f64, @floatFromInt(self.qual.len));
        }
    };

    pub const Iterator = struct {
        lines: std.mem.SplitIterator(u8, .scalar),

        pub fn init(source: []const u8) Iterator {
            return .{ .lines = std.mem.splitScalar(u8, source, '\n') };
        }

        pub fn next(self: *Iterator) Error!?Record {
            while (self.lines.next()) |raw_h| {
                const h = trimCr(raw_h);
                if (h.len == 0) continue;
                if (h[0] != '@') return error.MalformedFastq;
                const hdr = splitHeader(h[1..]);
                const seq = trimCr(self.lines.next() orelse return error.MalformedFastq);
                const plus = trimCr(self.lines.next() orelse return error.MalformedFastq);
                if (plus.len == 0 or plus[0] != '+') return error.MalformedFastq;
                const qual = trimCr(self.lines.next() orelse return error.MalformedFastq);
                if (seq.len != qual.len) return error.QualityLengthMismatch;
                return .{
                    .id = hdr.id,
                    .description = hdr.description,
                    .seq = seq,
                    .qual = qual,
                };
            }
            return null;
        }
    };

    pub fn writeRecord(w: *std.Io.Writer, rec: Record) std.Io.Writer.Error!void {
        try w.writeByte('@');
        try w.writeAll(rec.id);
        if (rec.description.len > 0) {
            try w.writeByte(' ');
            try w.writeAll(rec.description);
        }
        try w.print("\n{s}\n+\n{s}\n", .{ rec.seq, rec.qual });
    }
};

// ============================================================================
// A3M (HH-suite / AlphaFold / ColabFold MSA format)
// ============================================================================

pub const a3m = struct {
    /// Strip lowercase insertion characters (and `.` gap placeholders) from an A3M
    /// sequence, yielding the match/deletion columns aligned to the query.
    pub fn stripInserts(allocator: Allocator, raw_seq: []const u8) Allocator.Error![]u8 {
        var out: std.ArrayList(u8) = .empty;
        errdefer out.deinit(allocator);
        try out.ensureTotalCapacity(allocator, raw_seq.len);
        for (raw_seq) |c| {
            if (std.ascii.isLower(c) or c == '.') continue;
            try out.append(allocator, c);
        }
        return out.toOwnedSlice(allocator);
    }

    pub const Msa = struct {
        arena: std.heap.ArenaAllocator,
        ids: [][]const u8,
        /// Full A3M sequences (with lowercase insertions).
        raw_seqs: [][]u8,
        /// Aligned match/delete columns (lowercase insertions removed).
        aligned_seqs: [][]u8,

        pub fn deinit(self: *Msa) void {
            self.arena.deinit();
            self.* = undefined;
        }
    };

    pub fn parse(allocator: Allocator, source: []const u8) Error!Msa {
        var arena = std.heap.ArenaAllocator.init(allocator);
        errdefer arena.deinit();
        const aa = arena.allocator();

        var ids: std.ArrayList([]const u8) = .empty;
        var raws: std.ArrayList([]u8) = .empty;
        var aligned: std.ArrayList([]u8) = .empty;

        var it = fasta.Iterator.init(source);
        while (try it.next(aa)) |rec| {
            try ids.append(aa, rec.id);
            try raws.append(aa, rec.seq);
            try aligned.append(aa, try stripInserts(aa, rec.seq));
        }

        return .{
            .arena = arena,
            .ids = ids.items,
            .raw_seqs = raws.items,
            .aligned_seqs = aligned.items,
        };
    }
};

// ============================================================================
// Stockholm (.sto / .stk, HMMER / Pfam / Rfam)
// ============================================================================

pub const stockholm = struct {
    pub const Annotation = struct {
        tag: []const u8,
        value: []const u8,
    };

    pub const AlignedSeq = struct {
        name: []const u8,
        seq: []u8,
    };

    pub const Alignment = struct {
        arena: std.heap.ArenaAllocator,
        gf: []Annotation,
        gc: []Annotation,
        sequences: []AlignedSeq,

        pub fn deinit(self: *Alignment) void {
            self.arena.deinit();
            self.* = undefined;
        }

        pub fn getGf(self: *const Alignment, tag: []const u8) ?[]const u8 {
            for (self.gf) |a| if (std.mem.eql(u8, a.tag, tag)) return a.value;
            return null;
        }
    };

    /// Parse the first `# STOCKHOLM 1.0` alignment block (interleaved blocks are concatenated).
    pub fn parseFirst(allocator: Allocator, source: []const u8) Error!Alignment {
        var arena = std.heap.ArenaAllocator.init(allocator);
        errdefer arena.deinit();
        const aa = arena.allocator();

        var gf: std.ArrayList(Annotation) = .empty;
        var gc_map: std.StringHashMapUnmanaged(std.ArrayList(u8)) = .empty;
        var gc_order: std.ArrayList([]const u8) = .empty;

        var seq_map: std.StringHashMapUnmanaged(usize) = .empty;
        var seq_names: std.ArrayList([]const u8) = .empty;
        var seq_bufs: std.ArrayList(std.ArrayList(u8)) = .empty;

        var lines = std.mem.splitScalar(u8, source, '\n');
        var saw_header = false;

        while (lines.next()) |raw| {
            const line = std.mem.trim(u8, trimCr(raw), " \t");
            if (line.len == 0) continue;
            if (std.mem.eql(u8, line, "//")) break;
            if (std.mem.startsWith(u8, line, "# STOCKHOLM")) {
                saw_header = true;
                continue;
            }
            if (std.mem.startsWith(u8, line, "#=GF ")) {
                const rest = std.mem.trimStart(u8, line[5..], " \t");
                const sp = std.mem.indexOfAny(u8, rest, " \t") orelse continue;
                try gf.append(aa, .{
                    .tag = rest[0..sp],
                    .value = std.mem.trimStart(u8, rest[sp + 1 ..], " \t"),
                });
                continue;
            }
            if (std.mem.startsWith(u8, line, "#=GC ")) {
                const rest = std.mem.trimStart(u8, line[5..], " \t");
                const sp = std.mem.indexOfAny(u8, rest, " \t") orelse continue;
                const tag = rest[0..sp];
                const val = std.mem.trimStart(u8, rest[sp + 1 ..], " \t");
                const gop = try gc_map.getOrPut(aa, tag);
                if (!gop.found_existing) {
                    gop.value_ptr.* = .empty;
                    try gc_order.append(aa, tag);
                }
                try gop.value_ptr.appendSlice(aa, val);
                continue;
            }
            if (line[0] == '#') continue; // comments, #=GS, #=GR

            const sp = std.mem.indexOfAny(u8, line, " \t") orelse return error.MalformedStockholm;
            const name = line[0..sp];
            const chunk = std.mem.trimStart(u8, line[sp + 1 ..], " \t");
            const gop = try seq_map.getOrPut(aa, name);
            if (!gop.found_existing) {
                gop.value_ptr.* = seq_names.items.len;
                try seq_names.append(aa, name);
                try seq_bufs.append(aa, .empty);
            }
            try seq_bufs.items[gop.value_ptr.*].appendSlice(aa, chunk);
        }

        if (!saw_header) return error.MalformedStockholm;

        const out_gc = try aa.alloc(Annotation, gc_order.items.len);
        for (gc_order.items, 0..) |tag, i| {
            out_gc[i] = .{ .tag = tag, .value = gc_map.get(tag).?.items };
        }
        const out_seqs = try aa.alloc(AlignedSeq, seq_names.items.len);
        for (seq_names.items, seq_bufs.items, 0..) |name, buf, i| {
            out_seqs[i] = .{ .name = name, .seq = buf.items };
        }

        return .{
            .arena = arena,
            .gf = gf.items,
            .gc = out_gc,
            .sequences = out_seqs,
        };
    }
};

test "FASTA, FASTQ, A3M, and interleaved Stockholm parsing" {
    const alloc = std.testing.allocator;

    // FASTA
    const fa = ">1CRN_A crambin\nTTCCPSIVAR\nSNFNVCRLP\n>2\nACGT\n";
    var fit = fasta.Iterator.init(fa);
    var r1 = (try fit.next(alloc)).?;
    defer r1.deinit(alloc);
    try std.testing.expectEqualStrings("1CRN_A", r1.id);
    try std.testing.expectEqualStrings("crambin", r1.description);
    try std.testing.expectEqualStrings("TTCCPSIVARSNFNVCRLP", r1.seq);
    var r2 = (try fit.next(alloc)).?;
    defer r2.deinit(alloc);
    try std.testing.expectEqualStrings("ACGT", r2.seq);
    try std.testing.expectEqual(@as(?fasta.Record, null), try fit.next(alloc));

    // FASTQ
    const fq = "@read1 desc\nACGT\n+\nIIII\n";
    var qit = fastq.Iterator.init(fq);
    const qr = (try qit.next()).?;
    try std.testing.expectEqualStrings("read1", qr.id);
    try std.testing.expectApproxEqAbs(@as(f64, 40.0), qr.meanPhred(33), 1e-6);

    // A3M
    const a3m_src = ">query\nMKTLL\n>hit1\nMKabT-L\n";
    var msa = try a3m.parse(alloc, a3m_src);
    defer msa.deinit();
    try std.testing.expectEqualStrings("MKT-L", msa.aligned_seqs[1]);

    // Stockholm (interleaved)
    const sto =
        \\# STOCKHOLM 1.0
        \\#=GF ID   TEST_FAM
        \\seq1   ACGT
        \\seq2   AC-T
        \\#=GC RF xxxx
        \\
        \\seq1   GGAA
        \\seq2   GGTA
        \\#=GC RF xxxx
        \\//
        \\
    ;
    var aln = try stockholm.parseFirst(alloc, sto);
    defer aln.deinit();
    try std.testing.expectEqualStrings("TEST_FAM", aln.getGf("ID").?);
    try std.testing.expectEqualStrings("ACGTGGAA", aln.sequences[0].seq);
    try std.testing.expectEqualStrings("AC-TGGTA", aln.sequences[1].seq);
    try std.testing.expectEqualStrings("xxxxxxxx", aln.gc[0].value);
}
