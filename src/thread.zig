//! Parallel execution primitives and practical concurrency patterns for ZBioKit tools.
//!
//! ## Which one should I pick?
//!
//! | Workload | Recommended primitive | Notes |
//! | --- | --- | --- |
//! | Simple parallel loop / map / deterministic sum | `parallelForRange`, `parallelMap`, `parallelReduce` (`parallel_ops`) | Caller participates (`n-1` spawns); `parallelReduce` is **bit-identical** across thread counts; no `std.Io` needed |
//! | Batch CLI over many files / structures | `runBatch`, `OrderedEmitter`, `SyncWriter` (`batch`) | LPT weight-descending scheduling, deterministic index-ordered results/errors, `fail_fast` + live `Progress` |
//! | Streaming records from `.tar.gz`/`.sdf`/`.parquet` | `BoundedChannel(T)` (`channel`) or `ArenaPool` / `LineChunks` (`arena_pool`) | Backpressure MPMC queue or Zig 0.17 `std.Io.Group` with per-worker `arena` + `scratch_arena` |
//! | C FFI / Python batch pool with fault-injection tests | `BatchPool`, `parallelFor` (`batch_pool`, from `zsasa`) | Graceful degradation on spawn failure; requires no `std.Io` |
//! | Microsecond-scale repeated barriers (GEMM / MD / ML) | `Team` (`team`, from `zprop`) | Persistent spin+futex workers; amortizes thread-spawn overhead to ~0 |
//! | Per-worker counters / scheduling helpers | `CachePadded(T)`, `resolveThreadCount`, `lptOrder` (`util`) | 64B cache-line alignment & smart thread-count capping |

pub const util = @import("thread/util.zig");
pub const parallel_ops = @import("thread/parallel_ops.zig");
pub const batch = @import("thread/batch.zig");
pub const channel = @import("thread/channel.zig");
pub const batch_pool = @import("thread/batch_pool.zig");
pub const arena_pool = @import("thread/arena_pool.zig");
pub const team = @import("thread/team.zig");

pub const CachePadded = util.CachePadded;
pub const resolveThreadCount = util.resolveThreadCount;
pub const lptOrder = util.lptOrder;

pub const ParallelOptions = parallel_ops.Options;
pub const parallelForRange = parallel_ops.parallelForRange;
pub const parallelMap = parallel_ops.parallelMap;
pub const parallelReduce = parallel_ops.parallelReduce;

pub const Progress = batch.Progress;
pub const BatchOptions = batch.BatchOptions;
pub const BatchOutcome = batch.BatchOutcome;
pub const runBatch = batch.runBatch;
pub const SyncWriter = batch.SyncWriter;
pub const OrderedEmitter = batch.OrderedEmitter;

pub const BoundedChannel = channel.BoundedChannel;

pub const BatchPool = batch_pool.ThreadPool;
pub const parallelFor = batch_pool.parallelFor;
pub const chunkCount = batch_pool.chunkCount;

pub const ArenaPool = arena_pool.Pool;
pub const Worker = arena_pool.Worker;
pub const Result = arena_pool.Result;
pub const LineChunks = arena_pool.LineChunks;
pub const streamLines = arena_pool.streamLines;

pub const Team = team.Team;

test {
    _ = util;
    _ = parallel_ops;
    _ = batch;
    _ = channel;
    _ = batch_pool;
    _ = arena_pool;
    _ = team;
}
