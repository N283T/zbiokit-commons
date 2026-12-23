//! Unified transparent compression detection and decompression (gzip + zstd).
//!
//! Provenance:
//! - Merged from `zsasa/src/compressed.zig @ 5802283` and `zdssp/src/gzip.zig @ c732b92`.

const std = @import("std");
pub const gzip = @import("gzip.zig");
pub const zstd = @import("zstd.zig");
pub const snappy = @import("snappy.zig");
pub const lz4 = @import("lz4.zig");

pub const Format = enum(u8) {
    none,
    gzip,
    zstd,
    lz4,
};

pub const Error = gzip.Error || zstd.Error || lz4.Error;

pub fn detectMagic(data: []const u8) Format {
    if (gzip.isMagic(data)) return .gzip;
    if (zstd.isMagic(data)) return .zstd;
    if (lz4.isFrameMagic(data)) return .lz4;
    return .none;
}

pub fn detectExtension(path: []const u8) Format {
    if (gzip.hasExtension(path)) return .gzip;
    if (zstd.hasExtension(path)) return .zstd;
    if (lz4.hasExtension(path)) return .lz4;
    return .none;
}

pub fn isCompressedPath(path: []const u8) bool {
    return detectExtension(path) != .none;
}

pub fn stripExtension(path: []const u8) []const u8 {
    return switch (detectExtension(path)) {
        .gzip => path[0 .. path.len - 3],
        .zstd, .lz4 => path[0 .. path.len - 4],
        .none => path,
    };
}

/// Decompress `data` if it begins with gzip, zstd, or lz4 frame magic bytes; otherwise
/// return an owned duplicate of `data` (or `error.FileTooLarge` if `data.len > max_size`).
/// WASM-safe.
pub fn decompressMaybeSlice(
    allocator: std.mem.Allocator,
    data: []const u8,
    max_size: usize,
) Error![]u8 {
    return switch (detectMagic(data)) {
        .gzip => gzip.decompressSlice(allocator, data, max_size),
        .zstd => zstd.decompressSlice(allocator, data, max_size),
        .lz4 => lz4.decompressFrame(allocator, data, max_size),
        .none => {
            if (data.len > max_size) return error.FileTooLarge;
            return allocator.dupe(u8, data);
        },
    };
}

/// Read a file from disk, transparently decompressing gzip or zstd detected by
/// magic bytes (so extensionless compressed files work too).
pub fn readFileMaybeCompressed(
    allocator: std.mem.Allocator,
    io: std.Io,
    path: []const u8,
    max_size: usize,
) Error![]u8 {
    const file = std.Io.Dir.cwd().openFile(io, path, .{}) catch return error.OpenFailed;
    defer file.close(io);

    var magic_buf: [4]u8 = undefined;
    const sniffed = file.readPositionalAll(io, &magic_buf, 0) catch return error.ReadFailed;
    const fmt = detectMagic(magic_buf[0..sniffed]);

    var file_buf: [64 * 1024]u8 = undefined;
    var file_reader = file.reader(io, &file_buf);
    return switch (fmt) {
        .gzip => gzip.decompressReader(allocator, &file_reader.interface, max_size),
        .zstd => zstd.decompressReader(allocator, &file_reader.interface, max_size),
        .lz4 => blk: {
            var raw: std.Io.Writer.Allocating = .init(allocator);
            defer raw.deinit();
            var limited = file_reader.interface.limited(.limited(max_size + 1), &.{});
            const n = limited.interface.streamRemaining(&raw.writer) catch |err| switch (err) {
                error.WriteFailed => return error.OutOfMemory,
                error.ReadFailed => return error.ReadFailed,
            };
            if (n > max_size) return error.FileTooLarge;
            break :blk lz4.decompressFrame(allocator, raw.written(), max_size);
        },
        .none => blk: {
            var out: std.Io.Writer.Allocating = .init(allocator);
            errdefer out.deinit();
            var limited = file_reader.interface.limited(.limited(max_size + 1), &.{});
            const n = limited.interface.streamRemaining(&out.writer) catch |err| switch (err) {
                error.WriteFailed => return error.OutOfMemory,
                error.ReadFailed => return error.ReadFailed,
            };
            if (n > max_size) return error.FileTooLarge;
            break :blk out.toOwnedSlice();
        },
    };
}

test "detectMagic, detectExtension, stripExtension, and readFileMaybeCompressed" {
    try std.testing.expectEqual(Format.gzip, detectExtension("1ubq.cif.gz"));
    try std.testing.expectEqual(Format.zstd, detectExtension("1ubq.cif.ZST"));
    try std.testing.expectEqual(Format.none, detectExtension("1ubq.cif"));
    try std.testing.expectEqualStrings("1ubq.cif", stripExtension("1ubq.cif.gz"));
    try std.testing.expectEqualStrings("1ubq.cif", stripExtension("1ubq.cif.zst"));

    const alloc = std.testing.allocator;
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    const gz = try gzip.compressSlice(alloc, "extensionless payload\n", .default);
    defer alloc.free(gz);
    try tmp.dir.writeFile(std.testing.io, .{ .sub_path = "noext", .data = gz });
    const path = try tmp.dir.realPathFileAlloc(std.testing.io, "noext", alloc);
    defer alloc.free(path);

    const out = try readFileMaybeCompressed(alloc, std.testing.io, path, 1024);
    defer alloc.free(out);
    try std.testing.expectEqualStrings("extensionless payload\n", out);
}
