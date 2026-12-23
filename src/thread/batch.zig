//! Parallel batch execution driver, ordered streaming emitter, and thread-safe writer.
//!
//! Distills the recurring batch-processing architecture from `zsasa/src/batch.zig`,
//! `zfixer/src/batch.zig`, `zhyd/src/batch.zig`, and `zpocket/src/batch.zig`:
//! - Optional LPT (Longest Processing Time first) scheduling by item weight (e.g. file size)
//!   so large PDB/mmCIF files start immediately instead of creating a straggler tail.
//! - Deterministic outputs & failure logs ordered strictly by original input index,
//!   independent of worker completion order or thread count.
//! - Live atomic `Progress` counters and external/fail-fast cancellation (`abort`).
//! - `OrderedEmitter`: lets workers finish out of order while emitting formatted bytes
//!   to an output stream strictly in input order `0, 1, 2, ...` with bounded memory.
//! - `SyncWriter`: lightweight `std.Io.Mutex` guard for unordered thread-safe streaming.

const std = @import("std");
const Allocator = std.mem.Allocator;
const util = @import("util.zig");

/// Shared atomic progress & cancellation handle for batch runs.
pub const Progress = struct {
    completed: std.atomic.Value(usize) = .init(0),
    succeeded: std.atomic.Value(usize) = .init(0),
    failed: std.atomic.Value(usize) = .init(0),
    abort: std.atomic.Value(bool) = .init(false),

    pub fn requestCancel(self: *Progress) void {
        self.abort.store(true, .release);
    }

    pub fn isCanceled(self: *const Progress) bool {
        return self.abort.load(.acquire);
    }
};

pub const BatchOptions = struct {
    /// Total threads (including calling thread). `0` = auto (`getCpuCount`).
    n_threads: usize = 0,
    /// Stop starting new items once the first failure occurs.
    fail_fast: bool = false,
    /// Optional external progress/cancellation monitor.
    progress: ?*Progress = null,
};

pub fn BatchOutcome(comptime R: type) type {
    return struct {
        allocator: Allocator,
        /// Per-item results in original input order (`null` for failed or skipped items).
        results: []?R,
        /// Per-item error in original input order (`null` for succeeded or skipped items).
        errors: []?anyerror,
        succeeded: usize,
        failed: usize,
        skipped: usize,

        pub fn deinit(self: *@This()) void {
            self.allocator.free(self.results);
            self.allocator.free(self.errors);
            self.* = undefined;
        }
    };
}

/// Run `workerFn(ctx, original_index, item) anyerror!R` across `items` in parallel.
///
/// - When `weights` is provided (same length as `items`, e.g., file sizes in bytes),
///   items are dispatched in LPT descending weight order for optimal load balance.
/// - Regardless of dispatch order, `results` and `errors` are indexed by each item's
///   original position `0..items.len`.
/// - Calling thread participates as a worker; spawned threads are always joined safely.
pub fn runBatch(
    comptime T: type,
    comptime R: type,
    allocator: Allocator,
    items: []const T,
    weights: ?[]const u64,
    opts: BatchOptions,
    ctx: anytype,
    comptime workerFn: fn (@TypeOf(ctx), usize, T) anyerror!R,
) Allocator.Error!BatchOutcome(R) {
    const results = try allocator.alloc(?R, items.len);
    errdefer allocator.free(results);
    @memset(results, null);

    const errors = try allocator.alloc(?anyerror, items.len);
    errdefer allocator.free(errors);
    @memset(errors, null);

    if (items.len == 0) {
        return .{
            .allocator = allocator,
            .results = results,
            .errors = errors,
            .succeeded = 0,
            .failed = 0,
            .skipped = 0,
        };
    }

    const order: ?[]usize = if (weights) |w| blk: {
        std.debug.assert(w.len == items.len);
        break :blk try util.lptOrder(allocator, w);
    } else null;
    defer if (order) |o| allocator.free(o);

    var local_progress: Progress = .{};
    const prog = opts.progress orelse &local_progress;

    const State = struct {
        next_pos: std.atomic.Value(usize),
        items: []const T,
        order: ?[]const usize,
        results: []?R,
        errors: []?anyerror,
        fail_fast: bool,
        prog: *Progress,
        user_ctx: @TypeOf(ctx),

        fn run(s: *@This()) void {
            while (true) {
                if (s.prog.abort.load(.acquire)) break;
                const pos = s.next_pos.fetchAdd(1, .monotonic);
                if (pos >= s.items.len) break;
                const idx = if (s.order) |ord| ord[pos] else pos;

                if (workerFn(s.user_ctx, idx, s.items[idx])) |val| {
                    s.results[idx] = val;
                    _ = s.prog.succeeded.fetchAdd(1, .monotonic);
                } else |err| {
                    s.errors[idx] = err;
                    _ = s.prog.failed.fetchAdd(1, .monotonic);
                    if (s.fail_fast) s.prog.abort.store(true, .release);
                }
                _ = s.prog.completed.fetchAdd(1, .monotonic);
            }
        }
    };

    var state: State = .{
        .next_pos = .init(0),
        .items = items,
        .order = order,
        .results = results,
        .errors = errors,
        .fail_fast = opts.fail_fast,
        .prog = prog,
        .user_ctx = ctx,
    };

    const n_threads = util.resolveThreadCount(opts.n_threads, items.len, 1);
    if (n_threads <= 1) {
        State.run(&state);
    } else {
        const helpers = try allocator.alloc(std.Thread, n_threads - 1);
        defer allocator.free(helpers);
        var spawned: usize = 0;
        defer {
            for (helpers[0..spawned]) |t| t.join();
        }
        for (helpers) |*slot| {
            slot.* = std.Thread.spawn(.{}, State.run, .{&state}) catch break;
            spawned += 1;
        }
        State.run(&state);
    }

    var succeeded: usize = 0;
    var failed: usize = 0;
    for (results, errors) |r, e| {
        if (r != null) succeeded += 1 else if (e != null) failed += 1;
    }

    return .{
        .allocator = allocator,
        .results = results,
        .errors = errors,
        .succeeded = succeeded,
        .failed = failed,
        .skipped = items.len - succeeded - failed,
    };
}

// ============================================================================
// SyncWriter & OrderedEmitter (thread-safe streaming output)
// ============================================================================

/// Lightweight `std.Io.Mutex`-protected wrapper around `*std.Io.Writer` for
/// unordered thread-safe line/record emission (e.g. JSONL logs).
pub const SyncWriter = struct {
    io: std.Io,
    out: *std.Io.Writer,
    mutex: std.Io.Mutex = .init,
    had_error: std.atomic.Value(bool) = .init(false),

    pub fn init(io: std.Io, out: *std.Io.Writer) SyncWriter {
        return .{ .io = io, .out = out };
    }

    pub fn writeAll(self: *SyncWriter, bytes: []const u8) std.Io.Writer.Error!void {
        self.mutex.lockUncancelable(self.io);
        defer self.mutex.unlock(self.io);
        self.out.writeAll(bytes) catch |err| {
            self.had_error.store(true, .release);
            return err;
        };
    }
};

/// Thread-safe ordered stream emitter: workers submit formatted records `(index, bytes)`
/// in any completion order, and `OrderedEmitter` writes them to `out` strictly in
/// ascending order `0, 1, 2, ...`, releasing buffered records as soon as gaps close.
///
/// Ideal for streaming JSONL/TSV/CSV outputs from parallel batch jobs with deterministic
/// byte-for-byte output order independent of thread count.
pub const OrderedEmitter = struct {
    allocator: Allocator,
    io: std.Io,
    out: *std.Io.Writer,
    mutex: std.Io.Mutex = .init,
    next_index: usize = 0,
    pending: std.AutoHashMapUnmanaged(usize, []u8) = .empty,

    pub fn init(allocator: Allocator, io: std.Io, out: *std.Io.Writer) OrderedEmitter {
        return .{
            .allocator = allocator,
            .io = io,
            .out = out,
        };
    }

    pub fn deinit(self: *OrderedEmitter) void {
        var it = self.pending.valueIterator();
        while (it.next()) |buf| self.allocator.free(buf.*);
        self.pending.deinit(self.allocator);
        self.* = undefined;
    }

    /// Submit record for `index`. Copies `bytes` only if `index > next_index` (out-of-order).
    /// When `index == next_index`, writes directly and drains any contiguous buffered records.
    pub fn emit(self: *OrderedEmitter, index: usize, bytes: []const u8) (Allocator.Error || std.Io.Writer.Error)!void {
        self.mutex.lockUncancelable(self.io);
        defer self.mutex.unlock(self.io);

        if (index == self.next_index) {
            try self.out.writeAll(bytes);
            self.next_index += 1;
            while (self.pending.fetchRemove(self.next_index)) |kv| {
                defer self.allocator.free(kv.value);
                try self.out.writeAll(kv.value);
                self.next_index += 1;
            }
        } else {
            const copy = try self.allocator.dupe(u8, bytes);
            errdefer self.allocator.free(copy);
            try self.pending.put(self.allocator, index, copy);
        }
    }

    pub fn pendingCount(self: *OrderedEmitter) usize {
        self.mutex.lockUncancelable(self.io);
        defer self.mutex.unlock(self.io);
        return self.pending.count();
    }
};

test "runBatch LPT scheduling preserves original index order and deterministic failure logs" {
    const alloc = std.testing.allocator;
    const items = [_]u32{ 10, 20, 0, 40, 50, 0, 70 };
    const weights = [_]u64{ 5, 100, 1, 500, 20, 2, 300 };

    const worker = struct {
        fn run(_: void, _: usize, v: u32) anyerror!u32 {
            if (v == 0) return error.ZeroItem;
            return v * 2;
        }
    }.run;

    var outcome = try runBatch(u32, u32, alloc, &items, &weights, .{ .n_threads = 4 }, {}, worker);
    defer outcome.deinit();

    try std.testing.expectEqual(@as(usize, 5), outcome.succeeded);
    try std.testing.expectEqual(@as(usize, 2), outcome.failed);
    try std.testing.expectEqual(@as(usize, 0), outcome.skipped);
    try std.testing.expectEqual(@as(?u32, 20), outcome.results[0]);
    try std.testing.expectEqual(@as(?anyerror, error.ZeroItem), outcome.errors[2]);
    try std.testing.expectEqual(@as(?anyerror, error.ZeroItem), outcome.errors[5]);
    try std.testing.expectEqual(@as(?u32, 140), outcome.results[6]);
}

test "OrderedEmitter flushes out-of-order parallel submissions in exact input order" {
    const alloc = std.testing.allocator;
    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();

    var emitter = OrderedEmitter.init(alloc, std.testing.io, &aw.writer);
    defer emitter.deinit();

    const parallel_ops = @import("parallel_ops.zig");
    try parallel_ops.parallelForRange(alloc, 64, .{ .n_threads = 4, .chunk_size = 1 }, &emitter, struct {
        fn work(em: *OrderedEmitter, start: usize, end: usize) void {
            var buf: [32]u8 = undefined;
            for (start..end) |i| {
                // Deliberately submit in reversed chunk order to stress pending map.
                const idx = 63 - i;
                const line = std.fmt.bufPrint(&buf, "row:{d}\n", .{idx}) catch unreachable;
                em.emit(idx, line) catch unreachable;
            }
        }
    }.work);

    try std.testing.expectEqual(@as(usize, 0), emitter.pendingCount());
    var expected: std.Io.Writer.Allocating = .init(alloc);
    defer expected.deinit();
    for (0..64) |i| try expected.writer.print("row:{d}\n", .{i});
    try std.testing.expectEqualStrings(expected.written(), aw.written());
}
