# zbiokit-commons

Shared Zig 0.17 starter & reference infrastructure for ZBioKit tools: biomolecular, genomics, and small-molecule I/O (mmCIF, BinaryCIF, PDB/PQR, SDF/MOL2/XYZ, FASTA/FASTQ/A3M/Stockholm, VCF/BED/GFF3-GTF, MD trajectories, MRC/OpenDX maps), columnar/tabular/config and ML binary I/O (Apache Parquet reader & writer, Apache Arrow IPC / Feather v2, CSV/TSV, JSONL, TOML, Safetensors, NumPy `.npy`/`.npz`/ZIP, TAR), verified compression (gzip/zstd/Snappy/LZ4), cross-platform file mapping, thread pools, SIMD helpers, Lean 4–proven dense/sparse spatial hashing, and small molecular core types.

## Modules

Every module has zero external dependencies (`minimum_zig_version = "0.17.1"`). Tools may import the umbrella module `zbiokit_commons`, import individual fine-grained modules, or copy single files as a starting point for tool-specific specialization via `scripts/sync.py`.

### Structure, Sequence & Genomics I/O

| Module | Path | WASM | Summary |
| --- | --- | :---: | --- |
| `cif` | `src/io/cif.zig` | Yes | Zero-copy 64B SIMD CIF 1.1 tokenizer (`Value.quoted`, word-boundary keywords, `Spanned`) |
| `cif_stream` | `src/io/cif_stream.zig` | Yes | Byte-streaming `*std.Io.Reader` CIF 1.1 tokenizer |
| `cif_parser` | `src/io/cif_parser.zig` | Yes | Generic SIMD `CategoryScanner` (any category, `loop_` or single-record pairs, 1.6 GB/s on 238k-atom ribosome), `parseAtomSites` fast coordinate loader, SIMD-batched `Document.parse` full metadata loader, and CIF 1.1 auto-quoting `Writer` |
| `fast_parse` | `src/io/fast_parse.zig` | Yes | Bit-exact fast decimal (`parsePlainDecimal`, ESD `1.234(5)`) and base-10 integer parsers (`zsasa` fast path generalized for all text I/O) |
| `bcif` | `src/io/bcif.zig` | Yes | BinaryCIF 0.3.x MessagePack codec, schema-free `Document` encoder/decoder (`Limits` + `python-ihm` compat), and lazy compact `column` reader (`looksLike`, UTF-16 safe) |
| `pdb` | `src/io/pdb.zig` | Yes | Zero-copy PDB `ATOM`/`HETATM` fast parser, full metadata `RecordIterator` (`HEADER`/`CRYST1`/`SSBOND`/`CONECT`/`SEQRES`/`MODEL`), CCTBX `hybrid36`, and PDB/PQR writers |
| `sdf` | `src/io/sdf.zig` | Yes | MDL MOL/SDF (V2000 & V3000) streaming iterator + V2000 writer, Tripos MOL2 parser, and XYZ / Extended XYZ multi-frame parser & writer |
| `seq` | `src/io/seq.zig` | Yes | Biological sequence & MSA I/O: FASTA, FASTQ (with Phred stats), A3M (insert stripping), and interleaved Stockholm |
| `bio_table` | `src/io/bio_table.zig` | Yes | Zero-copy bioinformatics annotation iterators & writers: VCF 4.x (`INFO` lookup), BED (BED3–BED12), and GFF3 / GTF (both attribute syntaxes) |
| `traj` | `src/io/traj.zig` | `fromBytes` / text | XTC, TRR, DCD, NetCDF, GRO, PRMTOP readers/writers + `Frame` / `Topology` |
| `grid` | `src/io/grid.zig` | Yes | 3D volumetric & density maps: MRC2014/CCP4 (`mrc`, modes 0/1/2/6/12, endian detection) and OpenDX (`.dx`) scalar grids |

### Tabular, Columnar, Config & Archive I/O

| Module | Path | WASM | Summary |
| --- | --- | :---: | --- |
| `parquet` | `src/io/parquet.zig` | Slice | Pure-Zig Apache Parquet reader & writer (`writeTable`): Thrift Compact metadata, column projection, `UNCOMPRESSED`/`SNAPPY`/`GZIP`/`ZSTD`/`LZ4_RAW`, DataPage v1 & v2, 7 encodings, nullable & repeated list columns (`listRowOffsets`) |
| `arrow_ipc` | `src/io/arrow_ipc.zig` | Slice | Pure-Zig Apache Arrow IPC / Feather v2 reader: Flatbuffers footer/schema/batches, column projection, `UNCOMPRESSED`/`LZ4_FRAME`/`ZSTD` buffer compression, primitive + string + binary + nullable columns |
| `csv` | `src/io/csv.zig` | Yes | RFC 4180 CSV/TSV streaming `RowIterator`, header-indexed `Table`, and auto-quoting `Writer` |
| `jsonl` | `src/io/jsonl.zig` | Yes | JSON Lines / NDJSON `LineIterator` (`nextTyped`, `nextValue`) and low-level streaming `JsonWriter` (NaN/Inf -> `null` sanitization) |
| `toml` | `src/io/toml.zig` | Yes | Lightweight TOML 1.0 parser (`[section]`, `[[array]]`, dotted keys, inline tables, arrays, basic/literal/multiline strings) |
| `ml` | `src/io/ml.zig` | Yes | HuggingFace `safetensors` zero-copy reader & writer, NumPy `.npy` (v1/v2/v3) reader & writer, and ZIP64 archive reader/writer (`STORE` + `DEFLATE`, `.npz`) |
| `tar` | `src/io/tar.zig` | Yes | Zero-copy POSIX USTAR / PAX TAR archive `Iterator` and `Writer` (pair with `compress` for `.tar.gz`/`.tar.zst`/`.tar.lz4`) |
| `snappy` | `src/io/snappy.zig` | Yes | Pure-Zig Snappy raw block decompressor (pre-allocation `max_size` bound) and compressor |
| `lz4` | `src/io/lz4.zig` | Yes | Pure-Zig LZ4 raw block & LZ4 Frame (`0x184D2204`, xxHash32 verification) compressor and decompressor |
| `compress` | `src/io/compress.zig` | Slice/Reader | Multi-member/BGZF gzip with CRC32+ISIZE check, pure-Zig zstd, Snappy, LZ4 Frame, magic-byte sniffing, `GzipReader`, `GzipWriter` |
| `file` | `src/io/file.zig` | Native | `MappedFile` (POSIX `mmap` / Windows fallback), `readFileOnce`, `InputIoMode` |
| `format` | `src/io/format.zig` | Yes | Auto-detection of all supported structure, sequence, genomics, tabular, config, and binary formats by extension (stripping `.gz`/`.zst`/`.lz4`) and magic bytes |

### Compute, Spatial & Core Primitives

| Module | Path | WASM | Summary |
| --- | --- | :---: | --- |
| `thread` | `src/thread.zig` | Native | Full concurrency toolkit: caller-participating `parallelForRange`/`parallelMap`/bit-deterministic `parallelReduce`, LPT `runBatch`/`OrderedEmitter`/`SyncWriter`, `BoundedChannel(T)`, `CachePadded(T)`, `BatchPool`, `ArenaPool`/`LineChunks`, persistent `Team` |
| `simd` | `src/simd.zig` | Yes | `cpu_features`, `optimal_vector_width`, cross-backend `boolMaskToInt`, batch distances, `fastAcos`/`fastAtan2` |
| `geom` | `src/geom.zig` | Yes | 3D geometry primitives: `Vec3`, bond angles, IUPAC/PyMOL-signed dihedrals, proper-rotation Kabsch/Horn superposition (`det(R) = +1`), RMSD, radius of gyration, and orthorhombic/triclinic PBC |
| `spatial` | `src/spatial.zig` | Yes | Dense `Grid`, hash-backed `SparseGrid`, and outlier-resilient `AutoGrid` with Lean 4–proven IEEE 754 rounding rule |
| `prep` | `src/prep_root.zig` | Yes | Biological assembly expansion (`first`/`canonical`/`by_id`, `oper_expression` ranges/lists/Cartesian `(A)(B)`, `max_atoms`/`max_subunits` guards), NMR multi-model & altloc conformer enumeration (`single`/`by_id`/`cartesian` + `spatial.AutoGrid` clash pruning), spatial hetero-overlap grouping, microheterogeneity & `_pdbx_struct_mod_residue` normalization, zero-occ/quality flags (`is_ca_only`/`unk_residue_count`), symmetry-axis ligand & water dedup, neutron H/D isotope dedup, cyclic/BIRD (`_pdbx_molecule`) annotation, covalent unit unification, `_entity_poly_seq` missing-residue mapping, and single/multi-model mmCIF & JSONL export |
| `core` | `src/core.zig` | Yes | `Element` (0..118, `fromSymbolExact`, VdW radii, IUPAC 2021 mass), `FixedString(N)`, generic `altloc.resolve` |

## Usage

### As a Zig package dependency

```zig
// build.zig
const commons = b.dependency("zbiokit_commons", .{
    .target = target,
    .optimize = optimize,
});

// Option A: import a single fine-grained module (narrowest dependency):
exe.root_module.addImport("parquet", commons.module("parquet"));

// Option B: when using two or more modules (e.g. prep + compress + thread),
// import the single umbrella module so Zig never sees duplicate file ownership:
exe.root_module.addImport("zbiokit_commons", commons.module("zbiokit_commons"));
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
