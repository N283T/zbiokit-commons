# zbiokit-commons

Shared Zig 0.17 starter & reference infrastructure for ZBioKit tools: biomolecular and small-molecule I/O (mmCIF, BinaryCIF, PDB/PQR, SDF/MOL2/XYZ, FASTA/FASTQ/A3M/Stockholm, MD trajectories, MRC/OpenDX maps), columnar/tabular and ML binary I/O (Apache Parquet, CSV/TSV, Safetensors, NumPy `.npy`/`.npz`/ZIP), verified compression (gzip/zstd/Snappy), cross-platform file mapping, thread pools, SIMD helpers, Lean 4–proven dense/sparse spatial hashing, and small molecular core types.

## Modules

Every module has zero external dependencies (`minimum_zig_version = "0.17.1"`). Tools may import the umbrella module `zbiokit_commons`, import individual fine-grained modules, or copy single files as a starting point for tool-specific specialization via `scripts/sync.py`.

### Structure & Sequence I/O

| Module | Path | WASM | Summary |
| --- | --- | :---: | --- |
| `cif` | `src/io/cif.zig` | Yes | Zero-copy 64B SIMD CIF 1.1 tokenizer (`Value.quoted`, word-boundary keywords, `Spanned`) |
| `cif_stream` | `src/io/cif_stream.zig` | Yes | Byte-streaming `*std.Io.Reader` CIF 1.1 tokenizer |
| `cif_parser` | `src/io/cif_parser.zig` | Yes | Two reference mmCIF parsers (`parseAtomSites` fast SIMD coordinate scan vs. `Document.parse` full metadata/multi-category loader) + CIF 1.1 auto-quoting `Writer` |
| `bcif` | `src/io/bcif.zig` | Yes | BinaryCIF 0.3.x MessagePack codec, schema-free `Document` encoder/decoder (`Limits` + `python-ihm` compat), and lazy compact `column` reader (`looksLike`, UTF-16 safe) |
| `pdb` | `src/io/pdb.zig` | Yes | Zero-copy PDB `ATOM`/`HETATM` fast parser, full metadata `RecordIterator` (`HEADER`/`CRYST1`/`SSBOND`/`CONECT`/`SEQRES`/`MODEL`), CCTBX `hybrid36`, and PDB/PQR writers |
| `sdf` | `src/io/sdf.zig` | Yes | MDL MOL/SDF (V2000 & V3000) streaming iterator + V2000 writer, Tripos MOL2 parser, and XYZ / Extended XYZ multi-frame parser & writer |
| `seq` | `src/io/seq.zig` | Yes | Biological sequence & MSA I/O: FASTA, FASTQ (with Phred stats), A3M (insert stripping), and interleaved Stockholm |
| `traj` | `src/io/traj.zig` | `fromBytes` / text | XTC, TRR, DCD, NetCDF, GRO, PRMTOP readers/writers + `Frame` / `Topology` |
| `grid` | `src/io/grid.zig` | Yes | 3D volumetric & density maps: MRC2014/CCP4 (`mrc`, modes 0/1/2/6/12, endian detection) and OpenDX (`.dx`) scalar grids |

### Tabular, Columnar & Scientific Binary I/O

| Module | Path | WASM | Summary |
| --- | --- | :---: | --- |
| `parquet` | `src/io/parquet.zig` | Slice | Pure-Zig Apache Parquet reader: Thrift Compact metadata, column projection, `UNCOMPRESSED`/`SNAPPY`/`GZIP`/`ZSTD`, DataPage v1 & v2, `PLAIN`/`RLE_DICTIONARY`/`RLE`/`DELTA_BINARY_PACKED`/`DELTA_LENGTH_BYTE_ARRAY`/`DELTA_BYTE_ARRAY`/`BYTE_STREAM_SPLIT`, nullable flat columns |
| `csv` | `src/io/csv.zig` | Yes | RFC 4180 CSV/TSV streaming `RowIterator`, header-indexed `Table`, and auto-quoting `Writer` |
| `ml` | `src/io/ml.zig` | Yes | HuggingFace `safetensors` zero-copy reader & writer, NumPy `.npy` (v1/v2/v3) reader & writer, and ZIP64 archive reader/writer (`STORE` + `DEFLATE`, `.npz`) |
| `snappy` | `src/io/snappy.zig` | Yes | Pure-Zig Snappy raw block decompressor (pre-allocation `max_size` bound) and compressor |
| `compress` | `src/io/compress.zig` | Slice/Reader | Multi-member/BGZF gzip with CRC32+ISIZE check, pure-Zig zstd, Snappy, magic-byte sniffing, `GzipReader`, `GzipWriter` |
| `file` | `src/io/file.zig` | Native | `MappedFile` (POSIX `mmap` / Windows fallback), `readFileOnce`, `InputIoMode` |
| `format` | `src/io/format.zig` | Yes | Auto-detection of structure, sequence, tabular, and binary formats by extension (stripping `.gz`/`.zst`) and magic bytes |

### Compute, Spatial & Core Primitives

| Module | Path | WASM | Summary |
| --- | --- | :---: | --- |
| `thread` | `src/thread.zig` | Native | `BatchPool` / `parallelFor`, `ArenaPool` / `LineChunks`, persistent `Team` |
| `simd` | `src/simd.zig` | Yes | `cpu_features`, `optimal_vector_width`, cross-backend `boolMaskToInt`, batch distances, `fastAcos`/`fastAtan2` |
| `spatial` | `src/spatial.zig` | Yes | Dense `Grid`, hash-backed `SparseGrid`, and outlier-resilient `AutoGrid` with Lean 4–proven IEEE 754 rounding rule |
| `core` | `src/core.zig` | Yes | `Element` (0..118, `fromSymbolExact`, VdW radii, IUPAC 2021 mass), `FixedString(N)`, generic `altloc.resolve` |

## Usage

### As a Zig package dependency

```zig
// build.zig
const commons = b.dependency("zbiokit_commons", .{
    .target = target,
    .optimize = optimize,
});
exe.root_module.addImport("parquet", commons.module("parquet"));
exe.root_module.addImport("sdf", commons.module("sdf"));
exe.root_module.addImport("cif_parser", commons.module("cif_parser"));
```

### Copy with provenance header

For standalone tools that prefer copying and specializing individual files:

```bash
python3 scripts/sync.py copy src/io/gzip.zig ../mytool/src/gzip.zig
python3 scripts/sync.py copy src/io/cif_parser.zig ../mytool/src/cif_parser.zig --forked
python3 scripts/sync.py update ../mytool
python3 scripts/sync.py audit ..
```

Copied files start with:

```zig
// zbiokit-commons: src/io/gzip.zig @ <short-commit> (mode: synced)
```

## Checks

```bash
zig fmt --check src/ build.zig
zig build test
zig build wasm-check
zig build cross-check
```
