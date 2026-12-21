# zbiokit-commons

Shared Zig 0.17 infrastructure for [ZBioKit](../zbiokit-projects) tools: CIF 1.1 tokenization, BinaryCIF codec, verified gzip/zstd I/O, trajectory I/O, cross-platform file mapping, thread pools, SIMD helpers, Lean 4–proven dense/sparse spatial hashing, and small molecular core types.

Design rationale and cross-repository audit live in [`zbiokit-projects/docs/zbiokit-commons.md`](../zbiokit-projects/docs/zbiokit-commons.md).

## Modules

Every module has zero external dependencies (`minimum_zig_version = "0.17.1"`). Tools may import the umbrella module `zbiokit_commons`, import individual fine-grained modules, or copy single files with provenance headers via `scripts/sync.py`.

| Module | Path | WASM | Provenance | Summary |
| --- | --- | :---: | --- | --- |
| `cif` | `src/io/cif.zig` | Yes | `zsasa` + `ztopo`/`zdepict`/`zmine` | Zero-copy 64B SIMD CIF 1.1 tokenizer (`Value.quoted`, word-boundary keywords, `Spanned`) |
| `cif_stream` | `src/io/cif_stream.zig` | Yes | `zmine` | Byte-streaming `*std.Io.Reader` CIF 1.1 tokenizer |
| `bcif` | `src/io/bcif.zig` | Yes | `zbcif` + `zdepict` | BinaryCIF 0.3.x MessagePack codec, schema-free `Document` encoder/decoder (`Limits` + `python-ihm` compat), and lazy compact `column` reader (`looksLike`, UTF-16 safe) |
| `compress` | `src/io/compress.zig` | Slice/Reader | `zsasa` + `zdssp` + `zhyd` + `zbcif` + `zmine` | Multi-member/BGZF gzip with CRC32+ISIZE check, pure-Zig zstd, magic-byte sniffing, `GzipReader`, `GzipWriter` |
| `file` | `src/io/file.zig` | Native | `zsasa` | `MappedFile` (POSIX `mmap` / Windows fallback), `readFileOnce`, `InputIoMode` |
| `traj` | `src/io/traj.zig` | `fromBytes` / text | `ztraj` (`ztraj-io`) | XTC, TRR, DCD, NetCDF, GRO, PRMTOP readers/writers + `Frame` / `Topology` |
| `thread` | `src/thread.zig` | Native | `zsasa`, `zchem`, `zprop` | `BatchPool` / `parallelFor`, `ArenaPool` / `LineChunks`, persistent `Team` |
| `simd` | `src/simd.zig` | Yes | `zsasa` | `cpu_features`, `optimal_vector_width`, cross-backend `boolMaskToInt`, batch distances, `fastAcos`/`fastAtan2` |
| `spatial` | `src/spatial.zig` | Yes | `zpocket` + `zsasa` | Dense `Grid`, hash-backed `SparseGrid`, and outlier-resilient `AutoGrid` with Lean 4–proven IEEE 754 rounding rule |
| `core` | `src/core.zig` | Yes | `zsasa`, `ztraj`, `zhyd` | `Element` (0..118, `fromSymbolExact`, VdW radii, IUPAC 2021 mass), `FixedString(N)`, generic `altloc.resolve` |

## Usage

### As a Zig package dependency

```zig
// build.zig
const commons = b.dependency("zbiokit_commons", .{
    .target = target,
    .optimize = optimize,
});
exe.root_module.addImport("cif", commons.module("cif"));
exe.root_module.addImport("compress", commons.module("compress"));
```

### Copy with provenance header

For standalone tools that prefer copying and specializing individual files:

```bash
python3 scripts/sync.py copy src/io/gzip.zig ../mytool/src/gzip.zig
python3 scripts/sync.py copy src/io/cif.zig ../mytool/src/cif.zig --forked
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
