//! Bit-exact fast decimal & integer parsers for scientific text I/O (mmCIF, PDB, SDF, CSV, OpenDX).
//!
//! Provenance:
//! - Fast-path decimal/integer algorithms adapted from `zsasa/src/mmcif_parser.zig`
//!   (`parsePlainDecimal`, `parsePlainInt`), generalized for arbitrary text parsers.
//!
//! Key invariant:
//! - For plain decimals with at most 15 significant digits (`-12.345`, `0.50`, `100.000`, ...),
//!   both the integer mantissa and `10^n_fraction` are represented *exactly* in IEEE 754 `f64`,
//!   so a single division produces the exact same bit pattern as `std.fmt.parseFloat(f64, s)`.
//! - Any scientific notation, >15 digits, `+` prefix, `inf`/`nan`, or crystallographic
//!   parenthetical uncertainty (`1.234(5)`) falls back cleanly to `std.fmt.parseFloat`.
//!
//! Zero external dependencies, WASM-safe.

const std = @import("std");

pub const Error = error{
    InvalidNumber,
};

/// Fast bit-exact `f64` parser for plain decimals with <= 15 digits (`-12.345`, `0.5`, `42`).
/// Returns `null` for scientific notation, >15 digits, leading `+`, whitespace, or non-numeric input.
pub inline fn parsePlainDecimal(s: []const u8) ?f64 {
    const powers = [_]f64{
        1e0, 1e1, 1e2,  1e3,  1e4,  1e5,  1e6,  1e7,
        1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15,
    };
    const negative = s.len > 0 and s[0] == '-';
    var digits: u64 = 0;
    var n_digits: usize = 0;
    var n_fraction: usize = 0;
    var seen_point = false;
    for (s[@intFromBool(negative)..]) |c| {
        if (c >= '0' and c <= '9') {
            digits = digits * 10 + (c - '0');
            n_digits += 1;
            n_fraction += @intFromBool(seen_point);
            if (n_digits > 15) return null;
        } else if (c == '.' and !seen_point) {
            seen_point = true;
        } else {
            return null;
        }
    }
    if (n_digits == 0) return null;
    const magnitude = @as(f64, @floatFromInt(digits)) / powers[n_fraction];
    return if (negative) -magnitude else magnitude;
}

/// Fast `f64` parser with full `std.fmt.parseFloat` fallback.
pub inline fn parseFloat(s: []const u8) Error!f64 {
    if (parsePlainDecimal(s)) |v| return v;
    return parseFloatSlow(s);
}

/// Fast `f64` parser that also strips crystallographic parenthetical uncertainty
/// notation (e.g. `"1.234(5)"` -> `1.234`) on the fallback path.
pub inline fn parseFloatEsd(s: []const u8) Error!f64 {
    if (parsePlainDecimal(s)) |v| return v;
    return parseFloatEsdSlow(s);
}

fn parseFloatSlow(s: []const u8) Error!f64 {
    if (s.len == 0) return error.InvalidNumber;
    return std.fmt.parseFloat(f64, s) catch return error.InvalidNumber;
}

fn parseFloatEsdSlow(s: []const u8) Error!f64 {
    if (s.len == 0) return error.InvalidNumber;
    const end = std.mem.indexOfScalar(u8, s, '(') orelse s.len;
    if (end == 0) return error.InvalidNumber;
    return std.fmt.parseFloat(f64, s[0..end]) catch return error.InvalidNumber;
}

/// Fast base-10 integer parser for an optional `-` sign and 1..9 ASCII digits.
/// Returns `null` for leading `+`, >9 digits, underscores, or invalid syntax.
pub inline fn parsePlainInt(comptime Int: type, s: []const u8) ?Int {
    const negative = s.len > 0 and s[0] == '-';
    if (negative and @typeInfo(Int).int.signedness == .unsigned) return null;
    const digits = s[@intFromBool(negative)..];
    if (digits.len == 0 or digits.len > 9) return null;
    var magnitude: u32 = 0;
    for (digits) |c| {
        if (c < '0' or c > '9') return null;
        magnitude = magnitude * 10 + (c - '0');
    }
    const value: i64 = if (negative) -@as(i64, magnitude) else magnitude;
    return std.math.cast(Int, value);
}

/// Fast base-10 integer parser with full `std.fmt.parseInt` fallback.
pub inline fn parseInt(comptime Int: type, s: []const u8) Error!Int {
    if (parsePlainInt(Int, s)) |v| return v;
    if (s.len == 0) return error.InvalidNumber;
    return std.fmt.parseInt(Int, s, 10) catch return error.InvalidNumber;
}

test "parsePlainDecimal bit-identical to std.fmt.parseFloat across 50,000 cases" {
    for ([_][]const u8{
        "1.00",             "-21.198",         "0.50",    "-0.0",    "0", "-0", "1", ".5", "5.", "-.5",
        "0.12345678901234", "123456789012345", "-17.062", "100.000",
    }) |text| {
        const expected = try std.fmt.parseFloat(f64, text);
        const actual = parsePlainDecimal(text).?;
        try std.testing.expectEqual(@as(u64, @bitCast(expected)), @as(u64, @bitCast(actual)));
    }
    for ([_][]const u8{ "", "-", ".", "-.", "+1.5", "1e-1", "0.1234567890123456", "inf", "nan", "1.2.3", "--1", "1-", " 1" }) |text| {
        try std.testing.expectEqual(@as(?f64, null), parsePlainDecimal(text));
    }

    var prng = std.Random.DefaultPrng.init(7);
    var buffer: [24]u8 = undefined;
    for (0..50000) |_| {
        const whole = prng.random().uintLessThan(u32, 100000);
        const fraction = prng.random().uintLessThan(u32, 1000);
        const sign = if (prng.random().boolean()) "-" else "";
        const text = try std.fmt.bufPrint(&buffer, "{s}{d}.{d:0>3}", .{ sign, whole, fraction });
        const expected = try std.fmt.parseFloat(f64, text);
        try std.testing.expectEqual(@as(u64, @bitCast(expected)), @as(u64, @bitCast(parsePlainDecimal(text).?)));
    }

    // ESD notation fallback
    try std.testing.expectApproxEqAbs(@as(f64, 12.345), try parseFloatEsd("12.345(6)"), 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, -1.5e-3), try parseFloatEsd("-1.5e-3"), 1e-12);
}

test "parsePlainInt agrees with std.fmt.parseInt" {
    for ([_][]const u8{ "0", "1", "-1", "-0", "42", "999999999", "-999999999", "007", "1234" }) |text| {
        try std.testing.expectEqual(try std.fmt.parseInt(i32, text, 10), parsePlainInt(i32, text).?);
    }
    for ([_][]const u8{ "0", "1", "42", "999999999", "007" }) |text| {
        try std.testing.expectEqual(try std.fmt.parseInt(u32, text, 10), parsePlainInt(u32, text).?);
    }
    for ([_][]const u8{ "", "-", "+1", "1_000", "1234567890", "12a", " 1", "1 ", "0x10", "--1" }) |text| {
        try std.testing.expectEqual(@as(?i32, null), parsePlainInt(i32, text));
    }
    try std.testing.expectEqual(@as(i64, 1234567890123), try parseInt(i64, "1234567890123"));
}
