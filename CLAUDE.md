# zbiokit-commons — shared Zig 0.17 modules for ZBioKit tools

## Checks

All four commands must pass before merging:

```bash
zig fmt --check src/ build.zig
zig build test
zig build wasm-check
zig build cross-check
```

## Invariants

- Zero external package dependencies (`build.zig.zon` `.dependencies = .{}`).
- WASM-safe modules (`cif`, `cif_stream`, `cif_parser`, `fast_parse`, `bcif`, `pdb`, `sdf`, `seq`, `bio_table`, `csv`, `jsonl`, `toml`, `snappy`, `lz4`, `parquet` slice API, `arrow_ipc` slice API, `ml`, `tar`, `grid`, `format`, `compress` slice/reader APIs, `simd`, `geom`, `spatial`, `prep`, `core`) must compile on `wasm32-freestanding` (`zig build wasm-check`).
- `io/gzip.zig` must always verify per-member CRC32 and ISIZE, support concatenated members / BGZF, enforce `max_size` before allocation, and reject trailing non-gzip bytes.
- `io/cif.zig` must treat quoted `'.'` and `'?'` as literal values (never null), require word boundaries on `loop_`/`stop_`/`global_`, and reject unescaped newlines inside quoted strings.
- `simd.boolMaskToInt` (not raw `@bitCast` on `@Vector(N, bool)`) must be used for every vector-mask-to-integer conversion so LLVM and self-hosted x86_64 backends agree.
- `spatial.zig` preserves the Lean 4–proven cell rule `inv_cell = (1 - 2^-16) / reach` from `zpocket`.

## Gotchas

- Zig 0.17.1 `std.compress.flate.Decompress` reads gzip CRC32/ISIZE into `container_metadata.gzip` without verifying them; verification stays our responsibility.
- Zig 0.17.1 `std.compress.flate.Compress.init` asserts `output.buffer.len > 8`, so callers passing `std.Io.Writer.Allocating` must call `ensureUnusedCapacity` first.
- Do not use `std.Io.Threaded.global_single_threaded` inside file I/O helpers; take `io: std.Io` explicitly so callers can invoke them safely from worker threads.
