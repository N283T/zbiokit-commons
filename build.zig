const std = @import("std");

pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});

    // Fine-grained standalone modules (narrow dependencies).
    const cif_mod = b.addModule("cif", .{
        .root_source_file = b.path("src/io/cif.zig"),
        .target = target,
        .optimize = optimize,
    });
    const cif_stream_mod = b.addModule("cif_stream", .{
        .root_source_file = b.path("src/io/cif_stream.zig"),
        .target = target,
        .optimize = optimize,
    });
    const cif_parser_mod = b.addModule("cif_parser", .{
        .root_source_file = b.path("src/io/cif_parser.zig"),
        .target = target,
        .optimize = optimize,
    });
    const fast_parse_mod = b.addModule("fast_parse", .{
        .root_source_file = b.path("src/io/fast_parse.zig"),
        .target = target,
        .optimize = optimize,
    });
    const bcif_mod = b.addModule("bcif", .{
        .root_source_file = b.path("src/io/bcif.zig"),
        .target = target,
        .optimize = optimize,
    });
    const pdb_mod = b.addModule("pdb", .{
        .root_source_file = b.path("src/io/pdb.zig"),
        .target = target,
        .optimize = optimize,
    });
    const sdf_mod = b.addModule("sdf", .{
        .root_source_file = b.path("src/io/sdf.zig"),
        .target = target,
        .optimize = optimize,
    });
    const seq_mod = b.addModule("seq", .{
        .root_source_file = b.path("src/io/seq.zig"),
        .target = target,
        .optimize = optimize,
    });
    const bio_table_mod = b.addModule("bio_table", .{
        .root_source_file = b.path("src/io/bio_table.zig"),
        .target = target,
        .optimize = optimize,
    });
    const csv_mod = b.addModule("csv", .{
        .root_source_file = b.path("src/io/csv.zig"),
        .target = target,
        .optimize = optimize,
    });
    const jsonl_mod = b.addModule("jsonl", .{
        .root_source_file = b.path("src/io/jsonl.zig"),
        .target = target,
        .optimize = optimize,
    });
    const toml_mod = b.addModule("toml", .{
        .root_source_file = b.path("src/io/toml.zig"),
        .target = target,
        .optimize = optimize,
    });
    const snappy_mod = b.addModule("snappy", .{
        .root_source_file = b.path("src/io/snappy.zig"),
        .target = target,
        .optimize = optimize,
    });
    const lz4_mod = b.addModule("lz4", .{
        .root_source_file = b.path("src/io/lz4.zig"),
        .target = target,
        .optimize = optimize,
    });
    const parquet_mod = b.addModule("parquet", .{
        .root_source_file = b.path("src/io/parquet.zig"),
        .target = target,
        .optimize = optimize,
    });
    const arrow_ipc_mod = b.addModule("arrow_ipc", .{
        .root_source_file = b.path("src/io/arrow_ipc.zig"),
        .target = target,
        .optimize = optimize,
    });
    const ml_mod = b.addModule("ml", .{
        .root_source_file = b.path("src/io/ml.zig"),
        .target = target,
        .optimize = optimize,
    });
    const tar_mod = b.addModule("tar", .{
        .root_source_file = b.path("src/io/tar.zig"),
        .target = target,
        .optimize = optimize,
    });
    const grid_mod = b.addModule("grid", .{
        .root_source_file = b.path("src/io/grid.zig"),
        .target = target,
        .optimize = optimize,
    });
    const format_mod = b.addModule("format", .{
        .root_source_file = b.path("src/io/format.zig"),
        .target = target,
        .optimize = optimize,
    });
    const compress_mod = b.addModule("compress", .{
        .root_source_file = b.path("src/io/compress.zig"),
        .target = target,
        .optimize = optimize,
    });
    const file_mod = b.addModule("file", .{
        .root_source_file = b.path("src/io/file.zig"),
        .target = target,
        .optimize = optimize,
    });
    const traj_mod = b.addModule("traj", .{
        .root_source_file = b.path("src/traj_root.zig"),
        .target = target,
        .optimize = optimize,
    });
    const thread_mod = b.addModule("thread", .{
        .root_source_file = b.path("src/thread.zig"),
        .target = target,
        .optimize = optimize,
    });
    const simd_mod = b.addModule("simd", .{
        .root_source_file = b.path("src/simd.zig"),
        .target = target,
        .optimize = optimize,
    });
    const geom_mod = b.addModule("geom", .{
        .root_source_file = b.path("src/geom.zig"),
        .target = target,
        .optimize = optimize,
    });
    const spatial_mod = b.addModule("spatial", .{
        .root_source_file = b.path("src/spatial.zig"),
        .target = target,
        .optimize = optimize,
    });
    const core_mod = b.addModule("core", .{
        .root_source_file = b.path("src/core.zig"),
        .target = target,
        .optimize = optimize,
    });
    const prep_mod = b.addModule("prep", .{
        .root_source_file = b.path("src/prep_root.zig"),
        .target = target,
        .optimize = optimize,
    });

    // Umbrella module re-exporting all submodules.
    const root_mod = b.addModule("zbiokit_commons", .{
        .root_source_file = b.path("src/root.zig"),
        .target = target,
        .optimize = optimize,
    });

    // Unit tests (plus compile-check every standalone module on its own root so
    // an out-of-module-path @import can never slip past CI).
    const test_step = b.step("test", "Run all unit tests");
    const root_tests = b.addTest(.{ .root_module = root_mod });
    test_step.dependOn(&b.addRunArtifact(root_tests).step);
    for ([_]*std.Build.Module{
        cif_mod,
        cif_stream_mod,
        cif_parser_mod,
        fast_parse_mod,
        bcif_mod,
        pdb_mod,
        sdf_mod,
        seq_mod,
        bio_table_mod,
        csv_mod,
        jsonl_mod,
        toml_mod,
        snappy_mod,
        lz4_mod,
        parquet_mod,
        arrow_ipc_mod,
        ml_mod,
        tar_mod,
        grid_mod,
        format_mod,
        compress_mod,
        file_mod,
        traj_mod,
        thread_mod,
        simd_mod,
        geom_mod,
        spatial_mod,
        core_mod,
        prep_mod,
    }) |standalone_mod| {
        const check = b.addTest(.{ .root_module = standalone_mod });
        test_step.dependOn(&check.step);
    }

    // Compile-check WASM-safe modules for wasm32-freestanding.
    const wasm_step = b.step("wasm-check", "Compile-check WASM-safe modules on wasm32-freestanding");
    const wasm_target = b.resolveTargetQuery(.{
        .cpu_arch = .wasm32,
        .os_tag = .freestanding,
    });
    const wasm_check_mod = b.createModule(.{
        .root_source_file = b.path("src/wasm_check.zig"),
        .target = wasm_target,
        .optimize = .ReleaseSmall,
    });
    const wasm_obj = b.addObject(.{
        .name = "zbiokit_commons_wasm_check",
        .root_module = wasm_check_mod,
    });
    wasm_step.dependOn(&wasm_obj.step);

    // Cross-compile check for Linux & Windows (compiles test binaries without running).
    const cross_step = b.step("cross-check", "Cross-compile check for Linux x86_64 and Windows x86_64");
    for ([_]std.Target.Query{
        .{ .cpu_arch = .x86_64, .os_tag = .linux },
        .{ .cpu_arch = .x86_64, .os_tag = .windows },
    }) |query| {
        const cross_mod = b.createModule(.{
            .root_source_file = b.path("src/root.zig"),
            .target = b.resolveTargetQuery(query),
            .optimize = optimize,
        });
        const cross_tests = b.addTest(.{ .root_module = cross_mod });
        cross_step.dependOn(&cross_tests.step);
    }

    // Autodoc step.
    const docs_lib = b.addLibrary(.{
        .linkage = .static,
        .name = "zbiokit_commons",
        .root_module = root_mod,
    });
    const install_docs = b.addInstallDirectory(.{
        .source_dir = docs_lib.getEmittedDocs(),
        .install_dir = .prefix,
        .install_subdir = "docs",
    });
    const docs_step = b.step("docs", "Emit autodoc to zig-out/docs");
    docs_step.dependOn(&install_docs.step);

    _ = .{
        cif_mod,
        cif_stream_mod,
        cif_parser_mod,
        fast_parse_mod,
        bcif_mod,
        pdb_mod,
        sdf_mod,
        seq_mod,
        bio_table_mod,
        csv_mod,
        jsonl_mod,
        toml_mod,
        snappy_mod,
        lz4_mod,
        parquet_mod,
        arrow_ipc_mod,
        ml_mod,
        tar_mod,
        grid_mod,
        format_mod,
        compress_mod,
        file_mod,
        traj_mod,
        thread_mod,
        simd_mod,
        geom_mod,
        spatial_mod,
        core_mod,
        prep_mod,
    };
}
