//! 3D volumetric & density map I/O: MRC2014 / CCP4 electron density maps and OpenDX (`.dx`) scalar grids.
//!
//! Zero external dependencies, WASM-safe.

const std = @import("std");
const Allocator = std.mem.Allocator;
const fast_parse = @import("fast_parse.zig");

// ============================================================================
// MRC2014 / CCP4 Density Map (.mrc, .map, .ccp4)
// ============================================================================

pub const mrc = struct {
    pub const Error = error{
        InvalidMrc,
        UnsupportedMode,
        TruncatedData,
    } || Allocator.Error;

    pub const Mode = enum(i32) {
        int8 = 0,
        int16 = 1,
        float32 = 2,
        uint16 = 6,
        float16 = 12,
        _,
    };

    pub const Header = struct {
        nx: u32,
        ny: u32,
        nz: u32,
        mode: Mode,
        nxstart: i32,
        nystart: i32,
        nzstart: i32,
        mx: i32,
        my: i32,
        mz: i32,
        cella: [3]f32,
        cellb: [3]f32,
        mapc: i32,
        mapr: i32,
        maps: i32,
        dmin: f32,
        dmax: f32,
        dmean: f32,
        ispg: i32,
        nsymbt: u32,
        origin: [3]f32,
        rms: f32,
        endian: std.builtin.Endian,

        pub fn voxelCount(self: Header) usize {
            return @as(usize, self.nx) * @as(usize, self.ny) * @as(usize, self.nz);
        }

        /// Voxel spacing along crystallographic axes (cella / m).
        pub fn voxelSize(self: Header) [3]f32 {
            return .{
                if (self.mx > 0) self.cella[0] / @as(f32, @floatFromInt(self.mx)) else 1.0,
                if (self.my > 0) self.cella[1] / @as(f32, @floatFromInt(self.my)) else 1.0,
                if (self.mz > 0) self.cella[2] / @as(f32, @floatFromInt(self.mz)) else 1.0,
            };
        }
    };

    pub const Map = struct {
        allocator: Allocator,
        header: Header,
        /// Voxels converted to `f32` in file order `(z * ny + y) * nx + x`.
        voxels: []f32,

        pub fn deinit(self: *Map) void {
            self.allocator.free(self.voxels);
            self.* = undefined;
        }

        pub fn at(self: *const Map, x: usize, y: usize, z: usize) f32 {
            return self.voxels[(z * self.header.ny + y) * self.header.nx + x];
        }
    };

    fn readI32(b: []const u8, off: usize, e: std.builtin.Endian) i32 {
        return std.mem.readInt(i32, b[off..][0..4], e);
    }

    fn readF32(b: []const u8, off: usize, e: std.builtin.Endian) f32 {
        return @bitCast(std.mem.readInt(u32, b[off..][0..4], e));
    }

    pub fn parseHeader(bytes: []const u8) Error!Header {
        if (bytes.len < 1024) return error.InvalidMrc;
        // Detect endianness from machine stamp (bytes 212..216) or mode sanity.
        const mach0 = bytes[212];
        const endian: std.builtin.Endian = if (mach0 == 0x11)
            .big
        else if (mach0 == 0x44 or mach0 == 0x41)
            .little
        else blk: {
            const le_mode = std.mem.readInt(i32, bytes[12..16], .little);
            break :blk if (le_mode >= 0 and le_mode <= 16) .little else .big;
        };

        const nx_i = readI32(bytes, 0, endian);
        const ny_i = readI32(bytes, 4, endian);
        const nz_i = readI32(bytes, 8, endian);
        const nsymbt_i = readI32(bytes, 92, endian);
        if (nx_i <= 0 or ny_i <= 0 or nz_i <= 0 or nsymbt_i < 0) return error.InvalidMrc;

        return .{
            .nx = @intCast(nx_i),
            .ny = @intCast(ny_i),
            .nz = @intCast(nz_i),
            .mode = @fromBackingInt(@intCast(readI32(bytes, 12, endian))),
            .nxstart = readI32(bytes, 16, endian),
            .nystart = readI32(bytes, 20, endian),
            .nzstart = readI32(bytes, 24, endian),
            .mx = readI32(bytes, 28, endian),
            .my = readI32(bytes, 32, endian),
            .mz = readI32(bytes, 36, endian),
            .cella = .{ readF32(bytes, 40, endian), readF32(bytes, 44, endian), readF32(bytes, 48, endian) },
            .cellb = .{ readF32(bytes, 52, endian), readF32(bytes, 56, endian), readF32(bytes, 60, endian) },
            .mapc = readI32(bytes, 64, endian),
            .mapr = readI32(bytes, 68, endian),
            .maps = readI32(bytes, 72, endian),
            .dmin = readF32(bytes, 76, endian),
            .dmax = readF32(bytes, 80, endian),
            .dmean = readF32(bytes, 84, endian),
            .ispg = readI32(bytes, 88, endian),
            .nsymbt = @intCast(nsymbt_i),
            .origin = .{ readF32(bytes, 196, endian), readF32(bytes, 200, endian), readF32(bytes, 204, endian) },
            .rms = readF32(bytes, 216, endian),
            .endian = endian,
        };
    }

    /// Parse an MRC2014/CCP4 buffer and convert voxel data to `f32`.
    pub fn parseAsF32(allocator: Allocator, bytes: []const u8) Error!Map {
        const hdr = try parseHeader(bytes);
        const data_off = std.math.add(usize, 1024, hdr.nsymbt) catch return error.InvalidMrc;
        if (data_off > bytes.len) return error.TruncatedData;

        const n = std.math.mul(usize, std.math.mul(usize, hdr.nx, hdr.ny) catch return error.InvalidMrc, hdr.nz) catch return error.InvalidMrc;
        const payload = bytes[data_off..];
        const bpe: usize = switch (hdr.mode) {
            .int8 => 1,
            .int16, .uint16, .float16 => 2,
            .float32 => 4,
            else => return error.UnsupportedMode,
        };
        const needed = std.math.mul(usize, n, bpe) catch return error.InvalidMrc;
        if (payload.len < needed) return error.TruncatedData;

        const voxels = try allocator.alloc(f32, n);
        errdefer allocator.free(voxels);

        switch (hdr.mode) {
            .int8 => {
                for (0..n) |i| voxels[i] = @floatFromInt(@as(i8, @bitCast(payload[i])));
            },
            .int16 => {
                for (0..n) |i| voxels[i] = @floatFromInt(std.mem.readInt(i16, payload[i * 2 ..][0..2], hdr.endian));
            },
            .uint16 => {
                for (0..n) |i| voxels[i] = @floatFromInt(std.mem.readInt(u16, payload[i * 2 ..][0..2], hdr.endian));
            },
            .float16 => {
                for (0..n) |i| {
                    const bits = std.mem.readInt(u16, payload[i * 2 ..][0..2], hdr.endian);
                    voxels[i] = @floatCast(@as(f16, @bitCast(bits)));
                }
            },
            .float32 => {
                for (0..n) |i| {
                    voxels[i] = @bitCast(std.mem.readInt(u32, payload[i * 4 ..][0..4], hdr.endian));
                }
            },
            else => unreachable,
        }

        return .{
            .allocator = allocator,
            .header = hdr,
            .voxels = voxels,
        };
    }

    /// Write an MRC2014 little-endian mode-2 (`f32`) density map.
    pub fn writeF32(
        w: *std.Io.Writer,
        nx: u32,
        ny: u32,
        nz: u32,
        voxel_size: [3]f32,
        origin: [3]f32,
        voxels: []const f32,
    ) std.Io.Writer.Error!void {
        std.debug.assert(voxels.len == @as(usize, nx) * ny * nz);
        var dmin: f32 = if (voxels.len > 0) voxels[0] else 0;
        var dmax: f32 = dmin;
        var sum: f64 = 0;
        for (voxels) |v| {
            if (v < dmin) dmin = v;
            if (v > dmax) dmax = v;
            sum += v;
        }
        const mean: f64 = if (voxels.len > 0) sum / @as(f64, @floatFromInt(voxels.len)) else 0;
        var var_sum: f64 = 0;
        for (voxels) |v| {
            const d = @as(f64, v) - mean;
            var_sum += d * d;
        }
        const rms: f32 = if (voxels.len > 0) @floatCast(@sqrt(var_sum / @as(f64, @floatFromInt(voxels.len)))) else 0;

        var hdr: [1024]u8 = @splat(0);
        const putI32 = struct {
            fn f(buf: *[1024]u8, off: usize, v: i32) void {
                std.mem.writeInt(i32, buf[off..][0..4], v, .little);
            }
        }.f;
        const putF32 = struct {
            fn f(buf: *[1024]u8, off: usize, v: f32) void {
                std.mem.writeInt(u32, buf[off..][0..4], @bitCast(v), .little);
            }
        }.f;

        putI32(&hdr, 0, @intCast(nx));
        putI32(&hdr, 4, @intCast(ny));
        putI32(&hdr, 8, @intCast(nz));
        putI32(&hdr, 12, 2); // mode 2 = float32
        putI32(&hdr, 28, @intCast(nx));
        putI32(&hdr, 32, @intCast(ny));
        putI32(&hdr, 36, @intCast(nz));
        putF32(&hdr, 40, voxel_size[0] * @as(f32, @floatFromInt(nx)));
        putF32(&hdr, 44, voxel_size[1] * @as(f32, @floatFromInt(ny)));
        putF32(&hdr, 48, voxel_size[2] * @as(f32, @floatFromInt(nz)));
        putF32(&hdr, 52, 90.0);
        putF32(&hdr, 56, 90.0);
        putF32(&hdr, 60, 90.0);
        putI32(&hdr, 64, 1); // mapc = X
        putI32(&hdr, 68, 2); // mapr = Y
        putI32(&hdr, 72, 3); // maps = Z
        putF32(&hdr, 76, dmin);
        putF32(&hdr, 80, dmax);
        putF32(&hdr, 84, @floatCast(mean));
        putI32(&hdr, 88, 1); // P1
        putF32(&hdr, 196, origin[0]);
        putF32(&hdr, 200, origin[1]);
        putF32(&hdr, 204, origin[2]);
        @memcpy(hdr[208..212], "MAP ");
        hdr[212] = 0x44; // little-endian IEEE 754 machine stamp
        hdr[213] = 0x41;
        putF32(&hdr, 216, rms);

        try w.writeAll(&hdr);
        for (voxels) |v| {
            try w.writeAll(&std.mem.toBytes(std.mem.nativeToLittle(u32, @bitCast(v))));
        }
    }
};

// ============================================================================
// OpenDX (.dx) Regular 3D Scalar Grid (APBS, pocket density)
// ============================================================================

pub const dx = struct {
    pub const Error = error{
        MalformedDx,
        InvalidNumber,
        ValueCountMismatch,
    } || Allocator.Error;

    pub const Grid = struct {
        allocator: Allocator,
        counts: [3]usize,
        origin: [3]f64,
        delta: [3][3]f64,
        /// Scalar grid values in OpenDX C-order `(x * ny + y) * nz + z`.
        values: []f64,

        pub fn deinit(self: *Grid) void {
            self.allocator.free(self.values);
            self.* = undefined;
        }

        pub fn at(self: *const Grid, x: usize, y: usize, z: usize) f64 {
            return self.values[(x * self.counts[1] + y) * self.counts[2] + z];
        }
    };

    pub fn parse(allocator: Allocator, source: []const u8) Error!Grid {
        var counts: ?[3]usize = null;
        var origin: [3]f64 = .{ 0, 0, 0 };
        var delta: [3][3]f64 = .{ .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 } };
        var delta_row: usize = 0;
        var expected_items: ?usize = null;
        var in_data = false;

        var values: std.ArrayList(f64) = .empty;
        errdefer values.deinit(allocator);

        var lines = std.mem.splitScalar(u8, source, '\n');
        while (lines.next()) |raw| {
            const line = std.mem.trim(u8, std.mem.trimEnd(u8, raw, "\r"), " \t");
            if (line.len == 0 or line[0] == '#') continue;

            if (in_data) {
                if (std.mem.startsWith(u8, line, "attribute ") or std.mem.startsWith(u8, line, "object ")) {
                    in_data = false;
                    continue;
                }
                var tok = std.mem.tokenizeAny(u8, line, " \t");
                while (tok.next()) |s| {
                    const v = fast_parse.parseFloat(s) catch return error.InvalidNumber;
                    try values.append(allocator, v);
                }
                continue;
            }

            if (std.mem.indexOf(u8, line, "counts ")) |idx| {
                var tok = std.mem.tokenizeAny(u8, line[idx + 7 ..], " \t");
                const nx = std.fmt.parseInt(usize, tok.next() orelse return error.MalformedDx, 10) catch return error.InvalidNumber;
                const ny = std.fmt.parseInt(usize, tok.next() orelse return error.MalformedDx, 10) catch return error.InvalidNumber;
                const nz = std.fmt.parseInt(usize, tok.next() orelse return error.MalformedDx, 10) catch return error.InvalidNumber;
                counts = .{ nx, ny, nz };
            } else if (std.mem.startsWith(u8, line, "origin ")) {
                var tok = std.mem.tokenizeAny(u8, line[7..], " \t");
                for (0..3) |i| {
                    origin[i] = std.fmt.parseFloat(f64, tok.next() orelse return error.MalformedDx) catch return error.InvalidNumber;
                }
            } else if (std.mem.startsWith(u8, line, "delta ")) {
                if (delta_row < 3) {
                    var tok = std.mem.tokenizeAny(u8, line[6..], " \t");
                    for (0..3) |i| {
                        delta[delta_row][i] = std.fmt.parseFloat(f64, tok.next() orelse return error.MalformedDx) catch return error.InvalidNumber;
                    }
                    delta_row += 1;
                }
            } else if (std.mem.indexOf(u8, line, "data follows") != null) {
                if (std.mem.indexOf(u8, line, "items ")) |idx| {
                    var tok = std.mem.tokenizeAny(u8, line[idx + 6 ..], " \t");
                    if (tok.next()) |s| {
                        expected_items = std.fmt.parseInt(usize, s, 10) catch null;
                    }
                }
                if (expected_items) |n| try values.ensureTotalCapacity(allocator, n);
                in_data = true;
            }
        }

        const c = counts orelse return error.MalformedDx;
        const total = c[0] * c[1] * c[2];
        if (values.items.len != total) return error.ValueCountMismatch;
        if (expected_items) |ei| if (ei != total) return error.ValueCountMismatch;

        return .{
            .allocator = allocator,
            .counts = c,
            .origin = origin,
            .delta = delta,
            .values = try values.toOwnedSlice(allocator),
        };
    }

    pub fn write(w: *std.Io.Writer, grid: *const Grid) std.Io.Writer.Error!void {
        const total = grid.counts[0] * grid.counts[1] * grid.counts[2];
        try w.print(
            \\object 1 class gridpositions counts {d} {d} {d}
            \\origin {d:.6} {d:.6} {d:.6}
            \\delta {d:.6} {d:.6} {d:.6}
            \\delta {d:.6} {d:.6} {d:.6}
            \\delta {d:.6} {d:.6} {d:.6}
            \\object 2 class gridconnections counts {d} {d} {d}
            \\object 3 class array type double rank 0 items {d} data follows
            \\
        , .{
            grid.counts[0],   grid.counts[1],   grid.counts[2],
            grid.origin[0],   grid.origin[1],   grid.origin[2],
            grid.delta[0][0], grid.delta[0][1], grid.delta[0][2],
            grid.delta[1][0], grid.delta[1][1], grid.delta[1][2],
            grid.delta[2][0], grid.delta[2][1], grid.delta[2][2],
            grid.counts[0],   grid.counts[1],   grid.counts[2],
            total,
        });
        for (grid.values, 0..) |v, i| {
            try w.print("{d:.6}", .{v});
            if ((i + 1) % 3 == 0 or i + 1 == grid.values.len) {
                try w.writeByte('\n');
            } else {
                try w.writeByte(' ');
            }
        }
        try w.writeAll(
            \\attribute "dep" string "positions"
            \\object "regular positions regular connections" class field
            \\component "positions" value 1
            \\component "connections" value 2
            \\component "data" value 3
            \\
        );
    }
};

test "MRC2014 writeF32 and parseAsF32 round-trip" {
    const alloc = std.testing.allocator;
    const voxels = [_]f32{ 0.0, 1.5, -2.0, 3.5, 4.0, 5.0, 6.0, 7.25 };
    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();
    try mrc.writeF32(&aw.writer, 2, 2, 2, .{ 1.5, 1.5, 1.5 }, .{ -10.0, 5.0, 2.5 }, &voxels);

    var m = try mrc.parseAsF32(alloc, aw.written());
    defer m.deinit();
    try std.testing.expectEqual(@as(u32, 2), m.header.nx);
    try std.testing.expectApproxEqAbs(@as(f32, 1.5), m.header.voxelSize()[0], 1e-5);
    try std.testing.expectApproxEqAbs(@as(f32, -10.0), m.header.origin[0], 1e-5);
    try std.testing.expectApproxEqAbs(@as(f32, 7.25), m.at(1, 1, 1), 1e-6);
}

test "OpenDX write and parse round-trip" {
    const alloc = std.testing.allocator;
    const vals = try alloc.dupe(f64, &.{ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0 });
    var g: dx.Grid = .{
        .allocator = alloc,
        .counts = .{ 2, 2, 2 },
        .origin = .{ -1.0, 0.0, 1.0 },
        .delta = .{ .{ 0.5, 0, 0 }, .{ 0, 0.5, 0 }, .{ 0, 0, 0.5 } },
        .values = vals,
    };
    defer g.deinit();

    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();
    try dx.write(&aw.writer, &g);

    var g2 = try dx.parse(alloc, aw.written());
    defer g2.deinit();
    try std.testing.expectEqual([3]usize{ 2, 2, 2 }, g2.counts);
    try std.testing.expectApproxEqAbs(@as(f64, 8.0), g2.at(1, 1, 1), 1e-5);
}
