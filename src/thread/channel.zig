//! Bounded MPMC producer-consumer channel backed by a ring buffer and Zig 0.17
//! `std.Io.Mutex` / `std.Io.Condition`.
//!
//! Ideal for streaming pipelines where one (or more) I/O threads read records from
//! a large `.tar.gz`, `.sdf`, or `.parquet` file while N worker threads compute in
//! parallel with automatic backpressure (bounded memory).

const std = @import("std");
const Allocator = std.mem.Allocator;

pub fn BoundedChannel(comptime T: type) type {
    return struct {
        const Self = @This();

        allocator: Allocator,
        buf: []T,
        head: usize = 0,
        tail: usize = 0,
        count: usize = 0,
        closed: bool = false,
        mutex: std.Io.Mutex = .init,
        not_empty: std.Io.Condition = .init,
        not_full: std.Io.Condition = .init,

        pub fn init(allocator: Allocator, capacity: usize) Allocator.Error!Self {
            std.debug.assert(capacity > 0);
            return .{
                .allocator = allocator,
                .buf = try allocator.alloc(T, capacity),
            };
        }

        pub fn deinit(self: *Self) void {
            self.allocator.free(self.buf);
            self.* = undefined;
        }

        /// Send `item`, blocking while the channel is full. Returns `false` if the
        /// channel has been closed before `item` could be enqueued.
        pub fn send(self: *Self, io: std.Io, item: T) bool {
            self.mutex.lockUncancelable(io);
            defer self.mutex.unlock(io);

            while (self.count == self.buf.len and !self.closed) {
                self.not_full.waitUncancelable(io, &self.mutex);
            }
            if (self.closed) return false;

            self.buf[self.tail] = item;
            self.tail = (self.tail + 1) % self.buf.len;
            self.count += 1;
            self.not_empty.signal(io);
            return true;
        }

        /// Non-blocking send. Returns `true` if enqueued, `false` if full or closed.
        pub fn trySend(self: *Self, io: std.Io, item: T) bool {
            self.mutex.lockUncancelable(io);
            defer self.mutex.unlock(io);

            if (self.closed or self.count == self.buf.len) return false;
            self.buf[self.tail] = item;
            self.tail = (self.tail + 1) % self.buf.len;
            self.count += 1;
            self.not_empty.signal(io);
            return true;
        }

        /// Receive the next item, blocking while empty. Returns `null` once the
        /// channel is closed AND all buffered items have been drained.
        pub fn recv(self: *Self, io: std.Io) ?T {
            self.mutex.lockUncancelable(io);
            defer self.mutex.unlock(io);

            while (self.count == 0 and !self.closed) {
                self.not_empty.waitUncancelable(io, &self.mutex);
            }
            if (self.count == 0) return null;

            const item = self.buf[self.head];
            self.head = (self.head + 1) % self.buf.len;
            self.count -= 1;
            self.not_full.signal(io);
            return item;
        }

        /// Close the channel and wake all blocked senders and receivers.
        /// Consumers will still drain any remaining buffered items before receiving `null`.
        pub fn close(self: *Self, io: std.Io) void {
            self.mutex.lockUncancelable(io);
            defer self.mutex.unlock(io);
            self.closed = true;
            self.not_empty.broadcast(io);
            self.not_full.broadcast(io);
        }
    };
}

test "BoundedChannel MPMC backpressure and graceful drain" {
    const alloc = std.testing.allocator;
    const io = std.testing.io;

    var ch = try BoundedChannel(u64).init(alloc, 8);
    defer ch.deinit();

    var sum: std.atomic.Value(u64) = .init(0);
    const total_items: u64 = 1000;

    const Consumer = struct {
        ch: *BoundedChannel(u64),
        io: std.Io,
        sum: *std.atomic.Value(u64),

        fn run(c: @This()) void {
            var local: u64 = 0;
            while (c.ch.recv(c.io)) |v| local += v;
            _ = c.sum.fetchAdd(local, .monotonic);
        }
    };

    var consumers: [4]std.Thread = undefined;
    for (&consumers) |*t| {
        t.* = try std.Thread.spawn(.{}, Consumer.run, .{Consumer{ .ch = &ch, .io = io, .sum = &sum }});
    }

    for (1..total_items + 1) |i| {
        try std.testing.expect(ch.send(io, i));
    }
    ch.close(io);
    try std.testing.expect(!ch.send(io, 999));

    for (consumers) |t| t.join();
    try std.testing.expectEqual(total_items * (total_items + 1) / 2, sum.load(.monotonic));
}
