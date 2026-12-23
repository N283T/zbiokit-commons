//! Caller-participating parallel loops, ordered map, and bit-deterministic reduction.
//!
//! Design highlights (distilled from `zsasa`, `zsurf`, and `zfixer`):
//! - Spawns at most `n_threads - 1` helper threads and runs the calling thread as
//!   a worker too (saves 1 thread spawn and degrades gracefully to single-threaded
//!   completion even if every `std.Thread.spawn` fails).
//! - Always joins every spawned thread via `defer` so mid-loop spawn failures or
//!   worker errors can never cause use-after-free.
//! - `parallelReduce` combines per-chunk partials strictly in chunk order `0..n_chunks`
//!   after joining, guaranteeing **bit-identical** floating-point results regardless
//!   of thread count (`--threads 1` == `--threads 16`).

const std = @import("std");
const Allocator = std.mem.Allocator;
const util = @import("util.zig");

pub const Options = struct {
    /// Requested total threads (including caller). `0` = auto (`getCpuCount`).
    n_threads: usize = 0,
    /// Items per atomic work-stealing chunk. `0` = automatic balanced chunk size.
    chunk_size: usize = 0,
    /// Minimum items per thread before spawning extra threads.
    min_items_per_thread: usize = 1,
};

fn chooseChunkSize(total: usize, n_threads: usize, requested_chunk: usize) usize {
    if (requested_chunk > 0) return requested_chunk;
    if (total == 0) return 1;
    // Target ~4 chunks per worker for dynamic load balance with low atomic overhead.
    const target_chunks = @max(@as(usize, 1), n_threads * 4);
    return @max(@as(usize, 1), (total + target_chunks - 1) / target_chunks);
}

/// Run `func(ctx, start, end)` across all ranges covering `0..total` using dynamic
/// atomic chunk stealing with caller participation. Requires no `std.Io`.
pub fn parallelForRange(
    allocator: Allocator,
    total: usize,
    opts: Options,
    ctx: anytype,
    comptime func: fn (@TypeOf(ctx), usize, usize) void,
) Allocator.Error!void {
    if (total == 0) return;
    const n_threads = util.resolveThreadCount(opts.n_threads, total, opts.min_items_per_thread);
    if (n_threads <= 1) {
        func(ctx, 0, total);
        return;
    }

    const chunk = chooseChunkSize(total, n_threads, opts.chunk_size);
    const n_chunks = (total + chunk - 1) / chunk;
    const actual_threads = @min(n_threads, n_chunks);
    if (actual_threads <= 1) {
        func(ctx, 0, total);
        return;
    }

    const State = struct {
        next_chunk: std.atomic.Value(usize),
        n_chunks: usize,
        chunk: usize,
        total: usize,
        ctx: @TypeOf(ctx),

        fn run(s: *@This()) void {
            while (true) {
                const ci = s.next_chunk.fetchAdd(1, .monotonic);
                if (ci >= s.n_chunks) break;
                const start = ci * s.chunk;
                const end = @min(start + s.chunk, s.total);
                func(s.ctx, start, end);
            }
        }
    };

    var state: State = .{
        .next_chunk = .init(0),
        .n_chunks = n_chunks,
        .chunk = chunk,
        .total = total,
        .ctx = ctx,
    };

    const helpers = try allocator.alloc(std.Thread, actual_threads - 1);
    defer allocator.free(helpers);
    var spawned: usize = 0;
    defer {
        for (helpers[0..spawned]) |t| t.join();
    }

    for (helpers) |*slot| {
        slot.* = std.Thread.spawn(.{}, State.run, .{&state}) catch break;
        spawned += 1;
    }

    // Calling thread participates as a worker until all chunks are done.
    State.run(&state);
}

/// Parallel ordered map: applies `mapFn(ctx, index, item)` to every element of `items`
/// and returns a newly allocated slice of length `items.len` in exact input order.
pub fn parallelMap(
    comptime T: type,
    comptime R: type,
    allocator: Allocator,
    items: []const T,
    opts: Options,
    ctx: anytype,
    comptime mapFn: fn (@TypeOf(ctx), usize, T) R,
) Allocator.Error![]R {
    const out = try allocator.alloc(R, items.len);
    errdefer allocator.free(out);
    if (items.len == 0) return out;

    const Wrap = struct {
        user_ctx: @TypeOf(ctx),
        items: []const T,
        out: []R,

        fn work(w: @This(), start: usize, end: usize) void {
            for (start..end) |i| {
                w.out[i] = mapFn(w.user_ctx, i, w.items[i]);
            }
        }
    };

    try parallelForRange(
        allocator,
        items.len,
        opts,
        Wrap{ .user_ctx = ctx, .items = items, .out = out },
        Wrap.work,
    );
    return out;
}

/// Bit-deterministic parallel reduction over `0..total`:
/// - Divides `0..total` into fixed chunks of size `chunk_size` (default 256 if `0`).
/// - Workers compute `chunkReduceFn(ctx, start, end) -> R` into `partials[chunk_idx]`.
/// - After joining, the caller folds `partials[0..n_chunks]` in strict ascending order
///   with `combineFn(acc, partial)`.
///
/// Because chunk boundaries depend ONLY on `total` and `chunk_size` (never on thread
/// count or scheduling), the result is bit-identical across `--threads 1` and `--threads N`
/// even for non-associative floating-point sums.
pub fn parallelReduce(
    comptime R: type,
    allocator: Allocator,
    total: usize,
    opts: Options,
    ctx: anytype,
    identity: R,
    comptime chunkReduceFn: fn (@TypeOf(ctx), usize, usize) R,
    comptime combineFn: fn (R, R) R,
) Allocator.Error!R {
    if (total == 0) return identity;
    // Fixed chunk size independent of n_threads so chunk boundaries never shift with thread count.
    const chunk = if (opts.chunk_size > 0) opts.chunk_size else 256;
    const n_chunks = (total + chunk - 1) / chunk;

    const partials = try allocator.alloc(R, n_chunks);
    defer allocator.free(partials);

    const Wrap = struct {
        user_ctx: @TypeOf(ctx),
        partials: []R,
        chunk: usize,
        total: usize,

        fn work(w: @This(), c_start: usize, c_end: usize) void {
            for (c_start..c_end) |ci| {
                const start = ci * w.chunk;
                const end = @min(start + w.chunk, w.total);
                w.partials[ci] = chunkReduceFn(w.user_ctx, start, end);
            }
        }
    };

    try parallelForRange(
        allocator,
        n_chunks,
        .{
            .n_threads = opts.n_threads,
            .chunk_size = 1,
            .min_items_per_thread = 1,
        },
        Wrap{ .user_ctx = ctx, .partials = partials, .chunk = chunk, .total = total },
        Wrap.work,
    );

    var acc = identity;
    for (partials) |p| acc = combineFn(acc, p);
    return acc;
}

test "parallelMap preserves exact input order across thread counts" {
    const alloc = std.testing.allocator;
    var input: [500]u32 = undefined;
    for (&input, 0..) |*v, i| v.* = @intCast(i);

    const res = try parallelMap(
        u32,
        u64,
        alloc,
        &input,
        .{ .n_threads = 4, .chunk_size = 17 },
        @as(u64, 3),
        struct {
            fn f(mul: u64, idx: usize, v: u32) u64 {
                return @as(u64, v) * mul + idx;
            }
        }.f,
    );
    defer alloc.free(res);

    for (res, 0..) |v, i| {
        try std.testing.expectEqual(@as(u64, i) * 4, v);
    }
}

test "parallelReduce is bit-identical for f64 across 1, 2, and 4 threads" {
    const alloc = std.testing.allocator;
    var vals: [4096]f64 = undefined;
    for (&vals, 0..) |*v, i| {
        v.* = @sin(@as(f64, @floatFromInt(i)) * 0.137) * 1e-3 + 0.01;
    }

    const reduceChunk = struct {
        fn f(data: []const f64, start: usize, end: usize) f64 {
            var s: f64 = 0.0;
            for (data[start..end]) |x| s += x;
            return s;
        }
    }.f;
    const combine = struct {
        fn f(a: f64, b: f64) f64 {
            return a + b;
        }
    }.f;

    const r1 = try parallelReduce(f64, alloc, vals.len, .{ .n_threads = 1, .chunk_size = 128 }, @as([]const f64, &vals), 0.0, reduceChunk, combine);
    const r2 = try parallelReduce(f64, alloc, vals.len, .{ .n_threads = 2, .chunk_size = 128 }, @as([]const f64, &vals), 0.0, reduceChunk, combine);
    const r4 = try parallelReduce(f64, alloc, vals.len, .{ .n_threads = 4, .chunk_size = 128 }, @as([]const f64, &vals), 0.0, reduceChunk, combine);

    // Exact bitwise equality, not just approximate!
    try std.testing.expectEqual(@as(u64, @bitCast(r1)), @as(u64, @bitCast(r2)));
    try std.testing.expectEqual(@as(u64, @bitCast(r1)), @as(u64, @bitCast(r4)));
}
