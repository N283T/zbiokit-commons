//! File format auto-detection by extension and magic bytes (stripping `.gz` / `.zst` wrappers).
//!
//! Zero external dependencies, WASM-safe.

const std = @import("std");
const compress = @import("compress.zig");
const bcif = @import("bcif.zig");

pub const FileFormat = enum {
    pdb,
    pqr,
    mmcif,
    bcif,
    sdf,
    mol2,
    xyz,
    gro,
    xtc,
    trr,
    dcd,
    nc,
    prmtop,
    fasta,
    fastq,
    a3m,
    stockholm,
    parquet,
    arrow,
    csv,
    tsv,
    jsonl,
    toml,
    vcf,
    bed,
    gff,
    safetensors,
    npy,
    npz,
    zip,
    tar,
    mrc,
    dx,
    unknown,
};

pub const Detection = struct {
    format: FileFormat,
    compression: compress.Format,
};

/// Detect file format from a filename / path (case-insensitive, stripping `.gz` / `.zst`).
pub fn fromPath(path: []const u8) Detection {
    const comp = compress.detectExtension(path);
    const base = compress.stripExtension(path);

    const ext_dot = std.mem.lastIndexOfScalar(u8, base, '.') orelse {
        return .{ .format = .unknown, .compression = comp };
    };
    const ext = base[ext_dot + 1 ..];

    const fmt: FileFormat = if (eqi(ext, "pdb") or eqi(ext, "ent"))
        .pdb
    else if (eqi(ext, "pqr"))
        .pqr
    else if (eqi(ext, "cif") or eqi(ext, "mmcif"))
        .mmcif
    else if (eqi(ext, "bcif"))
        .bcif
    else if (eqi(ext, "sdf") or eqi(ext, "mol"))
        .sdf
    else if (eqi(ext, "mol2"))
        .mol2
    else if (eqi(ext, "xyz") or eqi(ext, "extxyz"))
        .xyz
    else if (eqi(ext, "gro"))
        .gro
    else if (eqi(ext, "xtc"))
        .xtc
    else if (eqi(ext, "trr"))
        .trr
    else if (eqi(ext, "dcd"))
        .dcd
    else if (eqi(ext, "nc") or eqi(ext, "ncdf") or eqi(ext, "netcdf"))
        .nc
    else if (eqi(ext, "prmtop") or eqi(ext, "parm7"))
        .prmtop
    else if (eqi(ext, "fa") or eqi(ext, "faa") or eqi(ext, "fna") or eqi(ext, "fasta"))
        .fasta
    else if (eqi(ext, "fq") or eqi(ext, "fastq"))
        .fastq
    else if (eqi(ext, "a3m"))
        .a3m
    else if (eqi(ext, "sto") or eqi(ext, "stk") or eqi(ext, "stockholm"))
        .stockholm
    else if (eqi(ext, "parquet") or eqi(ext, "pq"))
        .parquet
    else if (eqi(ext, "arrow") or eqi(ext, "feather") or eqi(ext, "ipc"))
        .arrow
    else if (eqi(ext, "csv"))
        .csv
    else if (eqi(ext, "tsv") or eqi(ext, "tab"))
        .tsv
    else if (eqi(ext, "jsonl") or eqi(ext, "ndjson"))
        .jsonl
    else if (eqi(ext, "toml"))
        .toml
    else if (eqi(ext, "vcf"))
        .vcf
    else if (eqi(ext, "bed"))
        .bed
    else if (eqi(ext, "gff") or eqi(ext, "gff3") or eqi(ext, "gtf"))
        .gff
    else if (eqi(ext, "safetensors"))
        .safetensors
    else if (eqi(ext, "npy"))
        .npy
    else if (eqi(ext, "npz"))
        .npz
    else if (eqi(ext, "zip"))
        .zip
    else if (eqi(ext, "tar"))
        .tar
    else if (eqi(ext, "mrc") or eqi(ext, "map") or eqi(ext, "ccp4"))
        .mrc
    else if (eqi(ext, "dx"))
        .dx
    else
        .unknown;

    return .{ .format = fmt, .compression = comp };
}

/// Sniff file format from leading (uncompressed) magic bytes or text headers.
pub fn fromMagic(bytes: []const u8) FileFormat {
    if (bytes.len >= 4) {
        if (std.mem.eql(u8, bytes[0..4], "PAR1")) return .parquet;
        if (bytes.len >= 6 and std.mem.eql(u8, bytes[0..6], "ARROW1")) return .arrow;
        if (std.mem.eql(u8, bytes[0..4], "PK\x03\x04") or std.mem.eql(u8, bytes[0..4], "PK\x05\x06")) return .zip;
        if (bytes.len >= 262 and std.mem.eql(u8, bytes[257..262], "ustar")) return .tar;
        if (bytes.len >= 6 and std.mem.eql(u8, bytes[0..6], "\x93NUMPY")) return .npy;
        // XTC magic 1995 (big-endian)
        const be32 = std.mem.readInt(u32, bytes[0..4], .big);
        if (be32 == 1995 or be32 == 2023) return .xtc;
        if (be32 == 1993) return .trr;
        // DCD magic "CORD" at offset 4
        if (bytes.len >= 8 and std.mem.eql(u8, bytes[4..8], "CORD")) return .dcd;
        // NetCDF CDF\x01 / CDF\x02
        if (std.mem.eql(u8, bytes[0..3], "CDF") and (bytes[3] == 1 or bytes[3] == 2)) return .nc;
        // MRC2014 "MAP " at byte offset 208
        if (bytes.len >= 212 and std.mem.eql(u8, bytes[208..212], "MAP ")) return .mrc;
        // BinaryCIF MessagePack map header
        if (bcif.looksLike(bytes)) return .bcif;
    }

    const trimmed = std.mem.trimStart(u8, bytes, " \t\r\n");
    if (std.mem.startsWith(u8, trimmed, "##fileformat=VCF")) return .vcf;
    if (std.mem.startsWith(u8, trimmed, "##gff-version")) return .gff;
    if (std.mem.startsWith(u8, trimmed, "data_") or std.mem.startsWith(u8, trimmed, "_atom_site.")) return .mmcif;
    if (std.mem.startsWith(u8, trimmed, "# STOCKHOLM")) return .stockholm;
    if (std.mem.startsWith(u8, trimmed, "@<TRIPOS>")) return .mol2;
    if (std.mem.startsWith(u8, trimmed, "HEADER") or
        std.mem.startsWith(u8, trimmed, "ATOM  ") or
        std.mem.startsWith(u8, trimmed, "HETATM") or
        std.mem.startsWith(u8, trimmed, "MODEL ") or
        std.mem.startsWith(u8, trimmed, "CRYST1"))
    {
        return .pdb;
    }
    if (std.mem.startsWith(u8, trimmed, "object 1 class gridpositions")) return .dx;
    if (trimmed.len > 0 and trimmed[0] == '>') return .fasta;
    if (trimmed.len > 0 and trimmed[0] == '@') return .fastq;
    return .unknown;
}

fn eqi(a: []const u8, b: []const u8) bool {
    return std.ascii.eqlIgnoreCase(a, b);
}

test "format detection by path and magic" {
    const d1 = fromPath("1ubq.cif.gz");
    try std.testing.expectEqual(FileFormat.mmcif, d1.format);
    try std.testing.expectEqual(compress.Format.gzip, d1.compression);

    const d2 = fromPath("compounds.parquet");
    try std.testing.expectEqual(FileFormat.parquet, d2.format);

    const d3 = fromPath("density.mrc.zst");
    try std.testing.expectEqual(FileFormat.mrc, d3.format);
    try std.testing.expectEqual(compress.Format.zstd, d3.compression);

    try std.testing.expectEqual(FileFormat.parquet, fromMagic("PAR1xxxx"));
    try std.testing.expectEqual(FileFormat.npy, fromMagic("\x93NUMPY\x01\x00"));
    try std.testing.expectEqual(FileFormat.mmcif, fromMagic("data_1CRN\n_entry.id 1CRN\n"));
    try std.testing.expectEqual(FileFormat.stockholm, fromMagic("# STOCKHOLM 1.0\n"));
    try std.testing.expectEqual(FileFormat.mol2, fromMagic("@<TRIPOS>MOLECULE\n"));
}
