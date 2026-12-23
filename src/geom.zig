//! 3D biomolecular geometry primitives: `Vec3`, bond angles, IUPAC dihedrals,
//! proper-rotation Kabsch/Horn optimal superposition, RMSD, radius of gyration,
//! and periodic boundary condition (PBC) minimum-image conventions.
//!
//! Superposition uses Horn's 4x4 symmetric quaternion key matrix solved via
//! Jacobi eigendecomposition, guaranteeing a proper rotation (`det(R) = +1`,
//! never an improper reflection) even for planar or collinear point sets.
//!
//! Zero external dependencies, WASM-safe.

const std = @import("std");

pub const Error = error{
    LengthMismatch,
    EmptyInput,
};

pub const Vec3 = struct {
    x: f64,
    y: f64,
    z: f64,

    pub const zero: Vec3 = .{ .x = 0, .y = 0, .z = 0 };

    pub inline fn init(x: f64, y: f64, z: f64) Vec3 {
        return .{ .x = x, .y = y, .z = z };
    }

    pub inline fn add(a: Vec3, b: Vec3) Vec3 {
        return .{ .x = a.x + b.x, .y = a.y + b.y, .z = a.z + b.z };
    }

    pub inline fn sub(a: Vec3, b: Vec3) Vec3 {
        return .{ .x = a.x - b.x, .y = a.y - b.y, .z = a.z - b.z };
    }

    pub inline fn scale(v: Vec3, s: f64) Vec3 {
        return .{ .x = v.x * s, .y = v.y * s, .z = v.z * s };
    }

    pub inline fn dot(a: Vec3, b: Vec3) f64 {
        return a.x * b.x + a.y * b.y + a.z * b.z;
    }

    pub inline fn cross(a: Vec3, b: Vec3) Vec3 {
        return .{
            .x = a.y * b.z - a.z * b.y,
            .y = a.z * b.x - a.x * b.z,
            .z = a.x * b.y - a.y * b.x,
        };
    }

    pub inline fn normSq(v: Vec3) f64 {
        return v.x * v.x + v.y * v.y + v.z * v.z;
    }

    pub inline fn norm(v: Vec3) f64 {
        return @sqrt(v.normSq());
    }

    pub inline fn normalize(v: Vec3) Vec3 {
        const n = v.norm();
        if (n == 0.0) return zero;
        return v.scale(1.0 / n);
    }

    pub inline fn distSq(a: Vec3, b: Vec3) f64 {
        return a.sub(b).normSq();
    }

    pub inline fn dist(a: Vec3, b: Vec3) f64 {
        return @sqrt(a.distSq(b));
    }
};

pub const Mat3 = [3][3]f64;

pub fn mat3MulVec(m: Mat3, v: Vec3) Vec3 {
    return .{
        .x = m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
        .y = m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
        .z = m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z,
    };
}

pub fn mat3Det(m: Mat3) f64 {
    return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
        m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
        m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
}

/// Bond angle `A-B-C` in radians (`[0, pi]`), computed via numerically stable `atan2(|u x v|, u . v)`.
pub fn angle(a: Vec3, b: Vec3, c: Vec3) f64 {
    const u = a.sub(b);
    const v = c.sub(b);
    return std.math.atan2(u.cross(v).norm(), u.dot(v));
}

/// Signed dihedral / torsion angle `A-B-C-D` in radians (`[-pi, pi]`), IUPAC convention.
/// Returns `0.0` for degenerate collinear configurations.
pub fn dihedral(a: Vec3, b: Vec3, c: Vec3, d: Vec3) f64 {
    const b1 = b.sub(a);
    const b2 = c.sub(b);
    const b3 = d.sub(c);
    const n1 = b1.cross(b2);
    const n2 = b2.cross(b3);
    const b2_len = b2.norm();
    if (b2_len == 0.0) return 0.0;
    const b2n = b2.scale(1.0 / b2_len);
    const m = b2n.cross(n1);
    return std.math.atan2(m.dot(n2), n1.dot(n2));
}

pub inline fn radToDeg(rad: f64) f64 {
    return rad * (180.0 / std.math.pi);
}

pub inline fn degToRad(deg: f64) f64 {
    return deg * (std.math.pi / 180.0);
}

pub fn centroid(points: []const Vec3) Vec3 {
    if (points.len == 0) return Vec3.zero;
    var sum = Vec3.zero;
    for (points) |p| sum = sum.add(p);
    return sum.scale(1.0 / @as(f64, @floatFromInt(points.len)));
}

/// Unweighted radius of gyration of `points`.
pub fn radiusOfGyration(points: []const Vec3) f64 {
    if (points.len == 0) return 0.0;
    const c = centroid(points);
    var sum: f64 = 0.0;
    for (points) |p| sum += p.distSq(c);
    return @sqrt(sum / @as(f64, @floatFromInt(points.len)));
}

/// Coordinate RMSD without superposition.
pub fn rmsd(a: []const Vec3, b: []const Vec3) Error!f64 {
    if (a.len != b.len) return error.LengthMismatch;
    if (a.len == 0) return error.EmptyInput;
    var sum: f64 = 0.0;
    for (a, b) |pa, pb| sum += pa.distSq(pb);
    return @sqrt(sum / @as(f64, @floatFromInt(a.len)));
}

// ============================================================================
// Rigid Superposition (Horn's 4x4 Quaternion Method / Proper Kabsch Rotation)
// ============================================================================

pub const RigidTransform = struct {
    /// Proper 3x3 rotation matrix (`det(rotation) == +1`).
    rotation: Mat3,
    /// Translation applied after rotation: `p' = rotation * p + translation`.
    translation: Vec3,
    /// Minimum RMSD achieved after applying this transform to `mobile`.
    rmsd: f64,

    pub inline fn apply(self: RigidTransform, p: Vec3) Vec3 {
        return mat3MulVec(self.rotation, p).add(self.translation);
    }

    pub fn applyInPlace(self: RigidTransform, points: []Vec3) void {
        for (points) |*p| p.* = self.apply(p.*);
    }
};

/// Compute the optimal proper rigid transformation (`det(R) = +1`) that aligns
/// `mobile` onto `target`, minimizing `sum_i ||R * mobile[i] + t - target[i]||^2`.
pub fn kabsch(mobile: []const Vec3, target: []const Vec3) Error!RigidTransform {
    if (mobile.len != target.len) return error.LengthMismatch;
    if (mobile.len == 0) return error.EmptyInput;

    const cm = centroid(mobile);
    const ct = centroid(target);

    // Cross-covariance matrix S = sum_i (m_i - cm) * (t_i - ct)^T
    var sxx: f64 = 0;
    var sxy: f64 = 0;
    var sxz: f64 = 0;
    var syx: f64 = 0;
    var syy: f64 = 0;
    var syz: f64 = 0;
    var szx: f64 = 0;
    var szy: f64 = 0;
    var szz: f64 = 0;

    for (mobile, target) |pm, pt| {
        const m = pm.sub(cm);
        const t = pt.sub(ct);
        sxx += m.x * t.x;
        sxy += m.x * t.y;
        sxz += m.x * t.z;
        syx += m.y * t.x;
        syy += m.y * t.y;
        syz += m.y * t.z;
        szx += m.z * t.x;
        szy += m.z * t.y;
        szz += m.z * t.z;
    }

    // Horn's 4x4 symmetric matrix N whose largest eigenvector is the optimal unit quaternion (w, x, y, z).
    var n_mat: [4][4]f64 = .{
        .{ sxx + syy + szz, syz - szy, szx - sxz, sxy - syx },
        .{ syz - szy, sxx - syy - szz, sxy + syx, szx + sxz },
        .{ szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy },
        .{ sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz },
    };

    const eig = jacobi4x4(&n_mat);
    var best: usize = 0;
    for (1..4) |i| {
        if (eig.values[i] > eig.values[best]) best = i;
    }

    const qw = eig.vectors[0][best];
    const qx = eig.vectors[1][best];
    const qy = eig.vectors[2][best];
    const qz = eig.vectors[3][best];

    // Quaternion -> proper 3x3 rotation matrix mapping `m` -> `t`.
    const rot: Mat3 = .{
        .{ 1.0 - 2.0 * (qy * qy + qz * qz), 2.0 * (qx * qy - qw * qz), 2.0 * (qx * qz + qw * qy) },
        .{ 2.0 * (qx * qy + qw * qz), 1.0 - 2.0 * (qx * qx + qz * qz), 2.0 * (qy * qz - qw * qx) },
        .{ 2.0 * (qx * qz - qw * qy), 2.0 * (qy * qz + qw * qx), 1.0 - 2.0 * (qx * qx + qy * qy) },
    };

    const trans = ct.sub(mat3MulVec(rot, cm));

    var sum_sq: f64 = 0.0;
    for (mobile, target) |pm, pt| {
        const aligned = mat3MulVec(rot, pm).add(trans);
        sum_sq += aligned.distSq(pt);
    }

    return .{
        .rotation = rot,
        .translation = trans,
        .rmsd = @sqrt(sum_sq / @as(f64, @floatFromInt(mobile.len))),
    };
}

/// Jacobi eigensolver for a 4x4 real symmetric matrix (mutates `a` in place).
fn jacobi4x4(a: *[4][4]f64) struct { values: [4]f64, vectors: [4][4]f64 } {
    var v: [4][4]f64 = .{
        .{ 1, 0, 0, 0 },
        .{ 0, 1, 0, 0 },
        .{ 0, 0, 1, 0 },
        .{ 0, 0, 0, 1 },
    };

    for (0..50) |_| {
        var max_val: f64 = 0.0;
        var p: usize = 0;
        var q: usize = 1;
        for (0..4) |i| {
            for (i + 1..4) |j| {
                const av = @abs(a[i][j]);
                if (av > max_val) {
                    max_val = av;
                    p = i;
                    q = j;
                }
            }
        }
        if (max_val < 1e-15) break;

        const app = a[p][p];
        const aqq = a[q][q];
        const apq = a[p][q];
        const tau = (aqq - app) / (2.0 * apq);
        const t = if (tau >= 0.0)
            1.0 / (tau + @sqrt(1.0 + tau * tau))
        else
            -1.0 / (-tau + @sqrt(1.0 + tau * tau));
        const c = 1.0 / @sqrt(1.0 + t * t);
        const s = t * c;

        a[p][p] = app - t * apq;
        a[q][q] = aqq + t * apq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;

        for (0..4) |r| {
            if (r != p and r != q) {
                const arp = a[r][p];
                const arq = a[r][q];
                a[r][p] = c * arp - s * arq;
                a[p][r] = a[r][p];
                a[r][q] = s * arp + c * arq;
                a[q][r] = a[r][q];
            }
            const vrp = v[r][p];
            const vrq = v[r][q];
            v[r][p] = c * vrp - s * vrq;
            v[r][q] = s * vrp + c * vrq;
        }
    }

    return .{
        .values = .{ a[0][0], a[1][1], a[2][2], a[3][3] },
        .vectors = v,
    };
}

// ============================================================================
// Periodic Boundary Conditions (Minimum Image Convention)
// ============================================================================

pub const pbc = struct {
    /// Minimum-image displacement for an orthorhombic box `(lx, ly, lz)`.
    pub inline fn minImageOrtho(dr: Vec3, box: Vec3) Vec3 {
        return .{
            .x = if (box.x > 0.0) dr.x - box.x * @round(dr.x / box.x) else dr.x,
            .y = if (box.y > 0.0) dr.y - box.y * @round(dr.y / box.y) else dr.y,
            .z = if (box.z > 0.0) dr.z - box.z * @round(dr.z / box.z) else dr.z,
        };
    }

    /// Minimum-image displacement for a lower-triangular triclinic box (`a = (ax,0,0)`,
    /// `b = (bx,by,0)`, `c = (cx,cy,cz)` — GROMACS / Amber convention).
    pub inline fn minImageTriclinic(dr_in: Vec3, a: Vec3, b: Vec3, c: Vec3) Vec3 {
        var dr = dr_in;
        if (c.z > 0.0) {
            const nz = @round(dr.z / c.z);
            dr = dr.sub(c.scale(nz));
        }
        if (b.y > 0.0) {
            const ny = @round(dr.y / b.y);
            dr = dr.sub(b.scale(ny));
        }
        if (a.x > 0.0) {
            const nx = @round(dr.x / a.x);
            dr = dr.sub(a.scale(nx));
        }
        return dr;
    }
};

test "angle, dihedral, radiusOfGyration, and PBC" {
    const a = Vec3.init(1, 0, 0);
    const b = Vec3.init(0, 0, 0);
    const c = Vec3.init(0, 1, 0);
    try std.testing.expectApproxEqAbs(std.math.pi / 2.0, angle(a, b, c), 1e-12);

    // IUPAC clockwise (+90 deg) and counter-clockwise (-90 deg) dihedrals (matches PyMOL / zgeom)
    try std.testing.expectApproxEqAbs(
        std.math.pi / 2.0,
        dihedral(Vec3.init(0, 1, 0), Vec3.init(0, 0, 0), Vec3.init(1, 0, 0), Vec3.init(1, 0, 1)),
        1e-12,
    );
    try std.testing.expectApproxEqAbs(
        -std.math.pi / 2.0,
        dihedral(Vec3.init(1, 0, 0), Vec3.init(0, 0, 0), Vec3.init(0, 1, 0), Vec3.init(0, 1, 1)),
        1e-12,
    );

    const pts = [_]Vec3{ Vec3.init(-1, 0, 0), Vec3.init(1, 0, 0) };
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), radiusOfGyration(&pts), 1e-12);

    const mi = pbc.minImageOrtho(Vec3.init(9.2, -8.5, 0.3), Vec3.init(10.0, 10.0, 10.0));
    try std.testing.expectApproxEqAbs(@as(f64, -0.8), mi.x, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 1.5), mi.y, 1e-12);
}

test "kabsch recovers exact rigid transform and forbids reflections" {
    const target = [_]Vec3{
        Vec3.init(1.0, 2.0, 3.0),
        Vec3.init(4.0, 1.5, -2.0),
        Vec3.init(-1.5, 5.0, 0.5),
        Vec3.init(2.5, -3.0, 4.0),
        Vec3.init(0.0, 0.5, -1.5),
    };

    // Apply known 90-degree rotation around Z + translation (10, -5, 2).
    const true_r: Mat3 = .{
        .{ 0, -1, 0 },
        .{ 1, 0, 0 },
        .{ 0, 0, 1 },
    };
    const true_t = Vec3.init(10.0, -5.0, 2.0);
    var mobile: [target.len]Vec3 = undefined;
    for (target, 0..) |p, i| {
        // mobile = R^T * (p - t)
        const q = p.sub(true_t);
        mobile[i] = Vec3.init(
            true_r[0][0] * q.x + true_r[1][0] * q.y + true_r[2][0] * q.z,
            true_r[0][1] * q.x + true_r[1][1] * q.y + true_r[2][1] * q.z,
            true_r[0][2] * q.x + true_r[1][2] * q.y + true_r[2][2] * q.z,
        );
    }

    const fit = try kabsch(&mobile, &target);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), fit.rmsd, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), mat3Det(fit.rotation), 1e-12);

    for (mobile, target) |m, t| {
        const aligned = fit.apply(m);
        try std.testing.expectApproxEqAbs(t.x, aligned.x, 1e-11);
        try std.testing.expectApproxEqAbs(t.y, aligned.y, 1e-11);
        try std.testing.expectApproxEqAbs(t.z, aligned.z, 1e-11);
    }

    // Mirror image must still produce a proper rotation (det == +1), never -1.
    var mirrored: [target.len]Vec3 = undefined;
    for (target, 0..) |p, i| mirrored[i] = Vec3.init(-p.x, p.y, p.z);
    const mfit = try kabsch(&mirrored, &target);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), mat3Det(mfit.rotation), 1e-12);
    try std.testing.expect(mfit.rmsd > 0.5);
}
