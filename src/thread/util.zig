//! Small threading helpers: cache-line padding, thread-count resolution, and LPT scheduling.

const std = @import("std");
const Allocator = std.mem.Allocator;

/// Conservative cache-line size (64B on x86_64/ARM64; avoids false sharing on per-worker counters).
pub const cache_line_bytes: usize = 64;

/// Wrapper that aligns `T` to a cache-line boundary to prevent false sharing
/// when storing per-worker counters or accumulators in a contiguous array.
pub fn CachePadded(comptime T: type) type {
    return struct {
        value: T align(cache_line_bytes),

        pub fn init(v: T) @This() {
            return .{ .value = v };
        }
    };
}

/// Resolve the effective worker count for `work_items`:
/// - `requested == 0` queries `std.Thread.getCpuCount() catch 1`.
/// - Avoids spawning more threads than `ceil(work_items / min_items_per_thread)`.
/// - Always returns at least `1`.
pub fn resolveThreadCount(requested: usize, work_items: usize, min_items_per_thread: usize) usize {
    if (work_items <= 1) return 1;
    const base = if (requested == 0) (std.Thread.getCpuCount() catch 1) else requested;
    if (base <= 1) return 1;
    const min_per = @max(@as(usize, 1), min_items_per_thread);
    const max_useful = (work_items + min_per - 1) / min_per;
    return @max(@as(usize, 1), @min(base, max_useful));
}

/// Longest Processing Time first (LPT) scheduling order: returns a permutation of
/// `0..weights.len` sorted by descending `weights[i]` (ties broken by ascending index
/// for determinism). Dispatching large structures/files first minimizes tail latency.
pub fn lptOrder(allocator: Allocator, weights: []const u64) Allocator.Error![]usize {
    const order = try allocator.alloc(usize, weights.len);
    for (order, 0..) |*slot, i| slot.* = i;

    const Ctx = struct {
        w: []const u64,
        fn lessThan(ctx: @This(), a: usize, b: usize) bool {
            if (ctx.w[a] != ctx.w[b]) return ctx.w[a] > ctx.w[b];
            return a < b;
        }
    };
    std.mem.sort(usize, order, Ctx{ .w = weights }, Ctx.lessThan);
    return order;
}

test "CachePadded alignment, resolveThreadCount, and LPT ordering" {
    const alloc = std.testing.allocator;
    try std.testing.expect(@alignOf(CachePadded(std.atomic.Value(u64))) >= 64);

    try std.testing.expectEqual(@as(usize, 1), resolveThreadCount(8, 0, 1));
    try std.testing.expectEqual(@as(usize, 1), resolveThreadCount(8, 1, 1));
    try std.testing.expectEqual(@as(usize, 2), resolveThreadCount(8, 100, 64));
    try std.testing.expectEqual(@as(usize, 4), resolveThreadCount(4, 1000, 10));

    const weights = [_]u64{ 10, 500, 50, 500, 2 };
    const order = try lptOrder(alloc, &weights);
    defer alloc.free(order);
    // Descending weight, ties broken by ascending original index.
    try std.testing.expectEqualSlices(usize, &.{ 1, 3, 2, 0, 4 }, order);
}
