//! zbiokit-commons — shared Zig 0.17 infrastructure for ZBioKit tools.

pub const io = struct {
    pub const cif = @import("io/cif.zig");
    pub const cif_stream = @import("io/cif_stream.zig");
    pub const cif_parser = @import("io/cif_parser.zig");
    pub const bcif = @import("io/bcif.zig");
    pub const pdb = @import("io/pdb.zig");
    pub const sdf = @import("io/sdf.zig");
    pub const seq = @import("io/seq.zig");
    pub const csv = @import("io/csv.zig");
    pub const snappy = @import("io/snappy.zig");
    pub const parquet = @import("io/parquet.zig");
    pub const ml = @import("io/ml.zig");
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
pub const spatial = @import("spatial.zig");
pub const core = @import("core.zig");

test {
    _ = io.cif;
    _ = io.cif_stream;
    _ = io.cif_parser;
    _ = io.bcif;
    _ = io.pdb;
    _ = io.sdf;
    _ = io.seq;
    _ = io.csv;
    _ = io.snappy;
    _ = io.parquet;
    _ = io.ml;
    _ = io.grid;
    _ = io.format;
    _ = io.gzip;
    _ = io.zstd;
    _ = io.compress;
    _ = io.file;
    _ = io.traj;
    _ = thread;
    _ = simd;
    _ = spatial;
    _ = core;
}
