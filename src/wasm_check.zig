//! Compile-time verification that WASM-safe modules build cleanly on wasm32-freestanding.

const cif = @import("io/cif.zig");
const cif_stream = @import("io/cif_stream.zig");
const cif_parser = @import("io/cif_parser.zig");
const fast_parse = @import("io/fast_parse.zig");
const bcif = @import("io/bcif.zig");
const pdb = @import("io/pdb.zig");
const sdf = @import("io/sdf.zig");
const seq = @import("io/seq.zig");
const bio_table = @import("io/bio_table.zig");
const csv = @import("io/csv.zig");
const jsonl = @import("io/jsonl.zig");
const toml = @import("io/toml.zig");
const snappy = @import("io/snappy.zig");
const lz4 = @import("io/lz4.zig");
const parquet = @import("io/parquet.zig");
const arrow_ipc = @import("io/arrow_ipc.zig");
const ml = @import("io/ml.zig");
const tar = @import("io/tar.zig");
const grid = @import("io/grid.zig");
const format = @import("io/format.zig");
const gzip = @import("io/gzip.zig");
const zstd = @import("io/zstd.zig");
const compress = @import("io/compress.zig");
const traj = @import("io/traj.zig");
const simd = @import("simd.zig");
const geom = @import("geom.zig");
const spatial = @import("spatial.zig");
const core = @import("core.zig");
const prep = @import("prep_root.zig");

export fn check_cif(ptr: [*]const u8, len: usize) usize {
    var tok = cif.Tokenizer.init(ptr[0..len]);
    var count: usize = 0;
    while (true) {
        switch (tok.next()) {
            .eof, .err => break,
            else => count += 1,
        }
    }
    return count;
}

export fn check_simd(x: f64) f64 {
    const d = simd.distanceSquaredBatch4(.{ .x = x, .y = 0, .z = 0 }, .{
        .{ .x = 1, .y = 0, .z = 0 },
        .{ .x = 0, .y = 1, .z = 0 },
        .{ .x = 0, .y = 0, .z = 1 },
        .{ .x = 1, .y = 1, .z = 1 },
    });
    return d[0] + simd.fastAcos(0.5) + simd.fastAtan2(1.0, 2.0);
}

export fn check_core(z: u8) f64 {
    const el = core.element.fromAtomicNumber(z);
    const fs = core.FixedString(4).fromSlice(el.symbol());
    return el.mass() + @as(f64, @floatFromInt(fs.len));
}

export fn check_compress_sniff(ptr: [*]const u8, len: usize) u8 {
    return @backingInt(compress.detectMagic(ptr[0..len]));
}

export fn check_spatial_inv(reach: f64) f64 {
    return spatial.invCell(reach);
}

export fn check_bcif_sniff(ptr: [*]const u8, len: usize) u8 {
    return @intFromBool(bcif.looksLike(ptr[0..len]));
}

export fn check_format_sniff(ptr: [*]const u8, len: usize) u8 {
    return @backingInt(format.fromMagic(ptr[0..len]));
}

comptime {
    _ = cif_stream.Tokenizer;
    _ = cif_parser.CategoryScanner.open;
    _ = cif_parser.parseAtomSites;
    _ = cif_parser.Document.parse;
    _ = cif_parser.Writer;
    _ = fast_parse.parseFloatEsd;
    _ = fast_parse.parseInt;
    _ = bcif.encode;
    _ = bcif.parse;
    _ = bcif.column.Container.open;
    _ = pdb.parseAtoms;
    _ = pdb.RecordIterator;
    _ = pdb.hybrid36.encode;
    _ = pdb.writeAtomRecord;
    _ = sdf.parseRecord;
    _ = sdf.SdfIterator;
    _ = sdf.writeSdfV2000;
    _ = sdf.mol2.parseAll;
    _ = sdf.xyz.parseAll;
    _ = seq.fasta.Iterator;
    _ = seq.fastq.Iterator;
    _ = seq.a3m.parse;
    _ = seq.stockholm.parseFirst;
    _ = bio_table.vcf.Iterator;
    _ = bio_table.bed.Iterator;
    _ = bio_table.gff.Iterator;
    _ = csv.RowIterator;
    _ = csv.Table.parse;
    _ = csv.Writer;
    _ = jsonl.LineIterator;
    _ = jsonl.JsonWriter;
    _ = toml.parse;
    _ = snappy.decompressSlice;
    _ = snappy.compressSlice;
    _ = lz4.decompressBlock;
    _ = lz4.compressBlock;
    _ = lz4.decompressFrame;
    _ = lz4.compressFrame;
    _ = parquet.ParquetFile.openSlice;
    _ = parquet.ParquetFile.readColumn;
    _ = parquet.writeTable;
    _ = arrow_ipc.ArrowFile.openSlice;
    _ = arrow_ipc.ArrowFile.readColumn;
    _ = ml.safetensors.openSlice;
    _ = ml.safetensors.write;
    _ = ml.npy.parse;
    _ = ml.npy.writeTyped;
    _ = ml.zip.open;
    _ = ml.zip.writeArchive;
    _ = tar.Iterator;
    _ = tar.Writer;
    _ = grid.mrc.parseAsF32;
    _ = grid.mrc.writeF32;
    _ = grid.dx.parse;
    _ = grid.dx.write;
    _ = format.fromPath;
    _ = gzip.decompressSlice;
    _ = gzip.compressSlice;
    _ = gzip.GzipReader;
    _ = zstd.decompressSlice;
    _ = compress.decompressMaybeSlice;
    _ = traj.xtc.XtcReader.fromBytes;
    _ = traj.trr.TrrReader.fromBytes;
    _ = traj.dcd.DcdReader.fromBytes;
    _ = traj.nc.NcReader.fromBytes;
    _ = traj.gro.parse;
    _ = traj.prmtop.parseTopology;
    _ = spatial.Grid;
    _ = spatial.SparseGrid;
    _ = spatial.AutoGrid;
    _ = geom.kabsch;
    _ = geom.dihedral;
    _ = geom.pbc.minImageTriclinic;
    _ = core.altloc.resolve;
    _ = prep.prepareMmcif;
    _ = prep.prepareMmcifEnsemble;
    _ = prep.listAssemblies;
    _ = prep.writeMmcif;
    _ = prep.writeEnsembleMmcif;
    _ = prep.writeSummaryJson;
    _ = prep.writeEnsembleSummaryJson;
}
