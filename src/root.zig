//! zbiokit-commons — shared Zig 0.17 infrastructure for ZBioKit tools.

pub const io = struct {
    pub const cif = @import("io/cif.zig");
    pub const cif_stream = @import("io/cif_stream.zig");
    pub const cif_parser = @import("io/cif_parser.zig");
    pub const fast_parse = @import("io/fast_parse.zig");
    pub const bcif = @import("io/bcif.zig");
    pub const pdb = @import("io/pdb.zig");
    pub const sdf = @import("io/sdf.zig");
    pub const seq = @import("io/seq.zig");
    pub const bio_table = @import("io/bio_table.zig");
    pub const csv = @import("io/csv.zig");
    pub const jsonl = @import("io/jsonl.zig");
    pub const toml = @import("io/toml.zig");
    pub const snappy = @import("io/snappy.zig");
    pub const lz4 = @import("io/lz4.zig");
    pub const parquet = @import("io/parquet.zig");
    pub const arrow_ipc = @import("io/arrow_ipc.zig");
    pub const ml = @import("io/ml.zig");
    pub const tar = @import("io/tar.zig");
    pub const grid = @import("io/grid.zig");
    pub const format = @import("io/format.zig");
    pub const gzip = @import("io/gzip.zig");
    pub const zstd = @import("io/zstd.zig");
    pub const compress = @import("io/compress.zig");
    pub const file = @import("io/file.zig");
    pub const traj = @import("io/traj.zig");
};

pub const thread = @import("thread.zig");
pub const simd = @import("simd.zig");
pub const geom = @import("geom.zig");
pub const spatial = @import("spatial.zig");
pub const core = @import("core.zig");
pub const prep = @import("prep_root.zig");

test {
    _ = io.cif;
    _ = io.cif_stream;
    _ = io.cif_parser;
    _ = io.fast_parse;
    _ = io.bcif;
    _ = io.pdb;
    _ = io.sdf;
    _ = io.seq;
    _ = io.bio_table;
    _ = io.csv;
    _ = io.jsonl;
    _ = io.toml;
    _ = io.snappy;
    _ = io.lz4;
    _ = io.parquet;
    _ = io.arrow_ipc;
    _ = io.ml;
    _ = io.tar;
    _ = io.grid;
    _ = io.format;
    _ = io.gzip;
    _ = io.zstd;
    _ = io.compress;
    _ = io.file;
    _ = io.traj;
    _ = thread;
    _ = simd;
    _ = geom;
    _ = spatial;
    _ = core;
    _ = prep;
}
