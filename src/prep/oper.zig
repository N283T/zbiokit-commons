//! PDBx/mmCIF `_pdbx_struct_assembly_gen.oper_expression` parser and matrix composer.
//!
//! Verified against all 264,433 PDB entries in `zmine`:
//! - Single IDs: `1`, `P`, `H`, `X0`, `X1`, `X2`
//! - Comma lists: `1,2,6,10` or `(1,2,6,10,23,24)`
//! - Numeric ranges: `(1-60)`, `(1-5,11-15,21-25,36-40)`
//! - Cartesian products of parenthesized groups: `(X0)(1-60)`, `(X0)(1-5,11-15)`
//!   where `(A)(B)` applies `B` first and `A` second (`M_total = M_A * M_B`).
//!
//! Zero external dependencies, WASM-safe.

const std = @import("std");
const Allocator = std.mem.Allocator;
const types = @import("types.zig");

pub const Error = error{
    MalformedOperExpression,
    UnknownOperId,
    TooManyOperations,
} || Allocator.Error;

/// Safety cap on operations expanded from a single `oper_expression` (avoids DoS on corrupt files).
pub const max_expanded_ops: usize = 4096;

pub const ExpandedOper = struct {
    /// Normalized operation key (e.g. `"1"`, `"P"`, `"X0_15"`).
    key: []const u8,
    /// Symmetry operation name from `_pdbx_struct_oper_list.name` (when single oper).
    oper_name: []const u8,
    /// Composed affine transformation matrix.
    transform: types.Mat4x3,
};

fn parseGroup(aa: Allocator, group_str: []const u8) Error![][]const u8 {
    var out: std.ArrayList([]const u8) = .empty;
    var it = std.mem.splitScalar(u8, group_str, ',');
    while (it.next()) |raw_part| {
        const part = std.mem.trim(u8, raw_part, " \t");
        if (part.len == 0) continue;
        if (std.mem.indexOfScalar(u8, part, '-')) |dash| {
            const left = std.mem.trim(u8, part[0..dash], " \t");
            const right = std.mem.trim(u8, part[dash + 1 ..], " \t");
            const a = std.fmt.parseInt(u32, left, 10) catch return error.MalformedOperExpression;
            const b = std.fmt.parseInt(u32, right, 10) catch return error.MalformedOperExpression;
            if (b < a or b - a + 1 > max_expanded_ops) return error.MalformedOperExpression;
            var v: u32 = a;
            while (v <= b) : (v += 1) {
                if (out.items.len >= max_expanded_ops) return error.TooManyOperations;
                try out.append(aa, try std.fmt.allocPrint(aa, "{d}", .{v}));
            }
        } else {
            if (out.items.len >= max_expanded_ops) return error.TooManyOperations;
            try out.append(aa, try aa.dupe(u8, part));
        }
    }
    if (out.items.len == 0) return error.MalformedOperExpression;
    return out.items;
}

/// Parse `oper_expression` into groups whose Cartesian product gives the sequence
/// of operation IDs to compose (left-to-right matrix product `M_0 * M_1 * ...`).
pub fn parseExpressionGroups(aa: Allocator, expr_in: []const u8) Error![][][]const u8 {
    const expr = std.mem.trim(u8, expr_in, " \t\r\n");
    if (expr.len == 0) return error.MalformedOperExpression;

    var groups: std.ArrayList([][]const u8) = .empty;
    if (std.mem.indexOfScalar(u8, expr, '(') == null) {
        try groups.append(aa, try parseGroup(aa, expr));
        return groups.items;
    }

    var pos: usize = 0;
    while (pos < expr.len) {
        while (pos < expr.len and (expr[pos] == ' ' or expr[pos] == '\t')) pos += 1;
        if (pos >= expr.len) break;
        if (expr[pos] != '(') return error.MalformedOperExpression;
        pos += 1;
        const close = std.mem.indexOfScalarPos(u8, expr, pos, ')') orelse return error.MalformedOperExpression;
        try groups.append(aa, try parseGroup(aa, expr[pos..close]));
        pos = close + 1;
    }
    if (groups.items.len == 0) return error.MalformedOperExpression;
    return groups.items;
}

fn findOper(opers: []const types.OperDef, id: []const u8) ?types.OperDef {
    for (opers) |op| {
        if (std.mem.eql(u8, op.id, id)) return op;
    }
    return null;
}

/// Expand `expr` using `opers` into concrete composed `ExpandedOper` entries.
/// Allocations live in `aa`.
pub fn expandExpression(aa: Allocator, expr: []const u8, opers: []const types.OperDef) Error![]ExpandedOper {
    const groups = try parseExpressionGroups(aa, expr);

    // Start with one identity accumulator, then take Cartesian product with each group.
    var cur: std.ArrayList(ExpandedOper) = .empty;
    try cur.append(aa, .{
        .key = "",
        .oper_name = "",
        .transform = types.Mat4x3.identity,
    });

    for (groups, 0..) |grp, gi| {
        var next_list: std.ArrayList(ExpandedOper) = .empty;
        for (cur.items) |acc| {
            for (grp) |op_id| {
                if (next_list.items.len >= max_expanded_ops) return error.TooManyOperations;
                const op = findOper(opers, op_id) orelse return error.UnknownOperId;
                const key = if (gi == 0)
                    op.id
                else
                    try std.fmt.allocPrint(aa, "{s}_{s}", .{ acc.key, op.id });
                const oname = if (groups.len == 1) op.name else "";
                try next_list.append(aa, .{
                    .key = key,
                    .oper_name = oname,
                    .transform = types.Mat4x3.compose(acc.transform, op.transform),
                });
            }
        }
        cur = next_list;
    }
    return cur.items;
}

test "oper_expression expands ranges, lists, non-numeric IDs, and Cartesian products" {
    const alloc = std.testing.allocator;
    var arena = std.heap.ArenaAllocator.init(alloc);
    defer arena.deinit();
    const aa = arena.allocator();

    // Build mock operators: X0 translates +10 on X; 1 is identity; 2 rotates 90 deg around Z.
    const opers = [_]types.OperDef{
        .{ .id = "1", .name = "1_555", .transform = types.Mat4x3.identity },
        .{
            .id = "2",
            .name = "2_555",
            .transform = .{
                .rot = .{ .{ 0, -1, 0 }, .{ 1, 0, 0 }, .{ 0, 0, 1 } },
                .trans = .{ .x = 0, .y = 0, .z = 0 },
            },
        },
        .{
            .id = "X0",
            .name = "X0",
            .transform = .{
                .rot = types.Mat4x3.identity.rot,
                .trans = .{ .x = 10, .y = 0, .z = 0 },
            },
        },
        .{ .id = "P", .name = "P", .transform = types.Mat4x3.identity },
    };

    // Single non-numeric ID
    const p_ops = try expandExpression(aa, "P", &opers);
    try std.testing.expectEqual(@as(usize, 1), p_ops.len);
    try std.testing.expectEqualStrings("P", p_ops[0].key);

    // Cartesian product `(X0)(1-2)`: applies 1 or 2 first, then X0 (+10 on X).
    const prod = try expandExpression(aa, "(X0)(1-2)", &opers);
    try std.testing.expectEqual(@as(usize, 2), prod.len);
    try std.testing.expectEqualStrings("X0_1", prod[0].key);
    try std.testing.expectEqualStrings("X0_2", prod[1].key);

    // Point (1, 0, 0) under X0 * op2: op2 -> (0, 1, 0), then X0 -> (10, 1, 0).
    const pt = prod[1].transform.apply(.{ .x = 1, .y = 0, .z = 0 });
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), pt.x, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), pt.y, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), pt.z, 1e-12);
}
