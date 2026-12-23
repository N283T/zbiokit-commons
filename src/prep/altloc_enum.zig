//! AltLoc conformer enumeration for mmCIF structure preparation.
//!
//! Supports three selectable strategies:
//! - `single`: standard single-conformer resolution via `core.altloc`.
//! - `by_id`: one conformer per unique non-blank altloc ID (`A`, `B`, `C`, ...),
//!   falling back to `auto` or `highest_occupancy` at positions that lack that ID
//!   (never silently dropping residues).
//! - `cartesian`: exact best-first K-best enumeration over residue-site altloc
//!   combinations, ordered by descending joint occupancy (`prod_i occ_i`),
//!   using a duplicate-free 3-child priority queue (`O(K log K + N)`) that is
//!   completely immune to combinatorial explosion on high-resolution structures.

const std = @import("std");
const Allocator = std.mem.Allocator;
const altloc = @import("../core/altloc.zig");

pub const ExpandMode = enum(u8) {
    /// Standard single-structure resolution via `PrepOptions.altloc_mode`.
    single,
    /// One conformer per unique altloc ID (`A`, `B`, ...) with per-position fallback.
    by_id,
    /// Residue-site Cartesian product ordered by joint occupancy, capped at `max_conformers`.
    cartesian,
};

pub const EnumOptions = struct {
    mode: ExpandMode = .single,
    /// Used when `mode == .single` (and as fallback preference for `.by_id`:
    /// `.highest_occupancy` falls back by highest occupancy; everything else falls back via `.auto`).
    altloc_mode: altloc.AltLocMode = .auto,
    altloc_id: u8 = 'A',
    /// Maximum number of conformers to emit (`0` = no limit for `by_id`; for `cartesian`, `0` defaults to 64).
    max_conformers: usize = 64,
};

pub const ConformerMask = struct {
    /// Human-readable label: `"default"`, `"A"`, `"B"`, `"conf1"`, `"conf2"`, ...
    label: []u8,
    /// Statistical weight (joint occupancy product for `cartesian`, mean site occupancy for `by_id`, `1.0` for `single`).
    weight: f64,
    /// Per-record keep mask (same length as input records), or `null` if all records are kept.
    keep: ?[]bool,
};

pub const EnumerationResult = struct {
    allocator: Allocator,
    conformers: []ConformerMask,
    /// Number of residue positions with >= 2 distinct altloc choices.
    altloc_site_count: usize,
    /// Exact saturated theoretical combination count `prod_i |choices_i|` (`>= 1`).
    total_combinations: u64,
    /// True if the enumeration was capped by `max_conformers`.
    truncated: bool,

    pub fn deinit(self: *EnumerationResult) void {
        for (self.conformers) |c| {
            self.allocator.free(c.label);
            if (c.keep) |k| self.allocator.free(k);
        }
        self.allocator.free(self.conformers);
        self.* = undefined;
    }
};

const PosKey = struct {
    model_num: ?u32,
    chain_id: []const u8,
    seq: i32,
    seq_is_auth: bool,
    ins_code: []const u8,

    const Context = struct {
        pub fn hash(_: Context, k: PosKey) u64 {
            var h = std.hash.Wyhash.init(0);
            const m: u64 = if (k.model_num) |v| @as(u64, v) + 1 else 0;
            h.update(std.mem.asBytes(&m));
            h.update(k.chain_id);
            h.update(&.{0});
            h.update(std.mem.asBytes(&k.seq));
            h.update(&.{@intFromBool(k.seq_is_auth)});
            h.update(k.ins_code);
            return h.final();
        }

        pub fn eql(_: Context, a: PosKey, b: PosKey) bool {
            return a.model_num == b.model_num and
                a.seq == b.seq and
                a.seq_is_auth == b.seq_is_auth and
                std.mem.eql(u8, a.chain_id, b.chain_id) and
                std.mem.eql(u8, a.ins_code, b.ins_code);
        }
    };
};

const ChoiceInfo = struct {
    alt_id: u8,
    comp_id: []const u8,
    occ_sum: f64,
    atom_count: usize,
    first_order: usize,

    fn meanOcc(self: ChoiceInfo) f64 {
        if (self.atom_count == 0) return 0.0;
        return self.occ_sum / @as(f64, @floatFromInt(self.atom_count));
    }

    fn clampedOcc(self: ChoiceInfo) f64 {
        return std.math.clamp(self.meanOcc(), 1e-6, 1.0);
    }
};

const SiteGroup = struct {
    choices: std.ArrayListUnmanaged(ChoiceInfo) = .empty,
    /// Penalty relative to choice 0: `-ln(occ_c) - (-ln(occ_0)) >= 0`.
    penalties: []f64 = &.{},

    fn deinit(self: *SiteGroup, allocator: Allocator) void {
        self.choices.deinit(allocator);
        if (self.penalties.len > 0) allocator.free(self.penalties);
    }
};

/// Enumerate conformer keep-masks for `records` (each having `pub fn altLocSite(self) altloc.Site`).
pub fn enumerate(
    comptime Record: type,
    allocator: Allocator,
    records: []const Record,
    opts: EnumOptions,
) (Allocator.Error || error{UnexpectedAltLoc})!EnumerationResult {
    // Scan for non-blank altlocs and group variable residue positions.
    var pos_map: std.HashMapUnmanaged(PosKey, u32, PosKey.Context, std.hash_map.default_max_load_percentage) = .empty;
    defer pos_map.deinit(allocator);

    var sites: std.ArrayListUnmanaged(SiteGroup) = .empty;
    defer {
        for (sites.items) |*s| s.deinit(allocator);
        sites.deinit(allocator);
    }

    // Per-record `(site_idx, choice_idx)` for records with `alt_loc != ' '`.
    const rec_site = try allocator.alloc(u32, records.len);
    defer allocator.free(rec_site);
    const rec_choice = try allocator.alloc(u32, records.len);
    defer allocator.free(rec_choice);
    const sentinel = std.math.maxInt(u32);
    @memset(rec_site, sentinel);
    @memset(rec_choice, sentinel);

    var has_altloc = false;
    var seen_ids: [256]bool = @splat(false);

    for (records, 0..) |rec, idx| {
        const st = rec.altLocSite();
        if (st.alt_loc == ' ') continue;
        has_altloc = true;
        seen_ids[st.alt_loc] = true;

        const key: PosKey = .{
            .model_num = st.model_num,
            .chain_id = st.chain_id,
            .seq = st.seq,
            .seq_is_auth = st.seq_is_auth,
            .ins_code = st.insertion_code,
        };
        const gop = try pos_map.getOrPut(allocator, key);
        const s_idx: u32 = if (gop.found_existing) gop.value_ptr.* else blk: {
            const id: u32 = @intCast(sites.items.len);
            try sites.append(allocator, .{});
            gop.value_ptr.* = id;
            break :blk id;
        };

        var sg = &sites.items[s_idx];
        var found_c: ?u32 = null;
        for (sg.choices.items, 0..) |*ch, ci| {
            if (ch.alt_id == st.alt_loc and std.mem.eql(u8, ch.comp_id, st.residue)) {
                ch.occ_sum += st.occupancy;
                ch.atom_count += 1;
                found_c = @intCast(ci);
                break;
            }
        }
        const c_idx: u32 = found_c orelse blk: {
            const ci: u32 = @intCast(sg.choices.items.len);
            try sg.choices.append(allocator, .{
                .alt_id = st.alt_loc,
                .comp_id = st.residue,
                .occ_sum = st.occupancy,
                .atom_count = 1,
                .first_order = idx,
            });
            break :blk ci;
        };

        rec_site[idx] = s_idx;
        rec_choice[idx] = c_idx;
    }

    // Compute exact saturated combination count & variable site count.
    var altloc_site_count: usize = 0;
    var total_combinations: u64 = 1;
    for (sites.items) |sg| {
        const k = sg.choices.items.len;
        if (k >= 2) {
            altloc_site_count += 1;
            total_combinations = total_combinations *| @as(u64, @intCast(k));
        }
    }

    if (opts.mode == .single) {
        if (opts.altloc_mode == .none and has_altloc) return error.UnexpectedAltLoc;
        const keep_mask: ?[]bool = if (has_altloc and opts.altloc_mode != .all)
            try altloc.resolve(Record, allocator, records, .{
                .mode = opts.altloc_mode,
                .id = opts.altloc_id,
            })
        else
            null;
        errdefer if (keep_mask) |k| allocator.free(k);

        const label = try allocator.dupe(u8, "default");
        errdefer allocator.free(label);
        const list = try allocator.alloc(ConformerMask, 1);
        list[0] = .{
            .label = label,
            .weight = 1.0,
            .keep = keep_mask,
        };
        return .{
            .allocator = allocator,
            .conformers = list,
            .altloc_site_count = altloc_site_count,
            .total_combinations = total_combinations,
            .truncated = false,
        };
    }

    // No altlocs present -> single default conformer in all expansion modes.
    if (!has_altloc) {
        const label = try allocator.dupe(u8, "default");
        errdefer allocator.free(label);
        const list = try allocator.alloc(ConformerMask, 1);
        list[0] = .{
            .label = label,
            .weight = 1.0,
            .keep = null,
        };
        return .{
            .allocator = allocator,
            .conformers = list,
            .altloc_site_count = 0,
            .total_combinations = 1,
            .truncated = false,
        };
    }

    switch (opts.mode) {
        .single => unreachable,
        .by_id => {
            var unique_ids: std.ArrayListUnmanaged(u8) = .empty;
            defer unique_ids.deinit(allocator);
            for (0..256) |b| {
                if (seen_ids[b]) try unique_ids.append(allocator, @intCast(b));
            }

            const cap = if (opts.max_conformers == 0) unique_ids.items.len else @min(opts.max_conformers, unique_ids.items.len);
            const truncated = unique_ids.items.len > cap;
            const use_highest_fallback = (opts.altloc_mode == .highest_occupancy);

            const chosen_per_site = try allocator.alloc(u32, sites.items.len);
            defer allocator.free(chosen_per_site);

            var out: std.ArrayListUnmanaged(ConformerMask) = .empty;
            errdefer {
                for (out.items) |c| {
                    allocator.free(c.label);
                    if (c.keep) |k| allocator.free(k);
                }
                out.deinit(allocator);
            }
            try out.ensureTotalCapacity(allocator, cap);

            for (unique_ids.items[0..cap]) |target_id| {
                var occ_acc: f64 = 0.0;
                var occ_cnt: usize = 0;

                for (sites.items, 0..) |sg, s_idx| {
                    const chosen = pickChoiceForId(sg.choices.items, target_id, use_highest_fallback);
                    chosen_per_site[s_idx] = chosen;
                    if (sg.choices.items.len >= 2) {
                        occ_acc += sg.choices.items[chosen].meanOcc();
                        occ_cnt += 1;
                    }
                }

                const keep = try buildKeepMask(allocator, records.len, rec_site, rec_choice, chosen_per_site);
                errdefer allocator.free(keep);
                const lbl = try allocator.dupe(u8, &.{target_id});
                errdefer allocator.free(lbl);

                const weight = if (occ_cnt > 0) occ_acc / @as(f64, @floatFromInt(occ_cnt)) else 1.0;
                out.appendAssumeCapacity(.{
                    .label = lbl,
                    .weight = weight,
                    .keep = keep,
                });
            }

            return .{
                .allocator = allocator,
                .conformers = try out.toOwnedSlice(allocator),
                .altloc_site_count = altloc_site_count,
                .total_combinations = total_combinations,
                .truncated = truncated,
            };
        },
        .cartesian => {
            const cap: usize = if (opts.max_conformers == 0) 64 else opts.max_conformers;
            return enumerateCartesian(
                allocator,
                records.len,
                sites.items,
                rec_site,
                rec_choice,
                altloc_site_count,
                total_combinations,
                cap,
            );
        },
    }
}

fn pickChoiceForId(choices: []const ChoiceInfo, target_id: u8, highest_fallback: bool) u32 {
    // 1. Exact altloc ID match (if multiple microheterogeneity residues share the ID, pick highest occupancy then first).
    var best_exact: ?u32 = null;
    for (choices, 0..) |ch, i| {
        if (ch.alt_id == target_id) {
            if (best_exact == null or isBetterOcc(ch, choices[best_exact.?])) {
                best_exact = @intCast(i);
            }
        }
    }
    if (best_exact) |idx| return idx;

    // 2. Fallback when `target_id` is absent at this residue position.
    if (!highest_fallback) {
        // `.auto` fallback: prefer 'A' if present, else highest occupancy.
        var best_a: ?u32 = null;
        for (choices, 0..) |ch, i| {
            if (ch.alt_id == 'A') {
                if (best_a == null or isBetterOcc(ch, choices[best_a.?])) {
                    best_a = @intCast(i);
                }
            }
        }
        if (best_a) |idx| return idx;
    }

    var best_any: u32 = 0;
    for (choices[1..], 1..) |ch, i| {
        if (isBetterOcc(ch, choices[best_any])) best_any = @intCast(i);
    }
    return best_any;
}

fn isBetterOcc(a: ChoiceInfo, b: ChoiceInfo) bool {
    const oa = a.meanOcc();
    const ob = b.meanOcc();
    if (oa > ob) return true;
    if (oa < ob) return false;
    return a.first_order < b.first_order;
}

fn buildKeepMask(
    allocator: Allocator,
    n_records: usize,
    rec_site: []const u32,
    rec_choice: []const u32,
    chosen_per_site: []const u32,
) Allocator.Error![]bool {
    const sentinel = std.math.maxInt(u32);
    const keep = try allocator.alloc(bool, n_records);
    for (0..n_records) |i| {
        const s = rec_site[i];
        if (s == sentinel) {
            keep[i] = true;
        } else {
            keep[i] = (rec_choice[i] == chosen_per_site[s]);
        }
    }
    return keep;
}

/// Exact duplicate-free 3-child best-first K-best Cartesian product enumeration.
/// Runs in `O(K log K + N_sites)` even when `total_combinations` exceeds `2^64`.
fn enumerateCartesian(
    allocator: Allocator,
    n_records: usize,
    sites: []SiteGroup,
    rec_site: []const u32,
    rec_choice: []const u32,
    altloc_site_count: usize,
    total_combinations: u64,
    max_conformers: usize,
) Allocator.Error!EnumerationResult {
    // For each site, build sorted rank order `rank -> orig_choice_idx` by descending occupancy
    // (tie-break: alt_id ascending, then first_order).
    const SiteRank = struct {
        site_idx: u32,
        /// Original choice indices sorted best-first (`rank 0` is highest occupancy).
        order: []u32,
        /// Non-decreasing incremental penalties `delta[r] = -ln(occ[r]) - (-ln(occ[0])) >= 0`.
        delta: []f64,
        /// Raw clamped occupancies in rank order.
        occs: []f64,
    };

    var var_sites: std.ArrayListUnmanaged(SiteRank) = .empty;
    defer {
        for (var_sites.items) |vs| {
            allocator.free(vs.order);
            allocator.free(vs.delta);
            allocator.free(vs.occs);
        }
        var_sites.deinit(allocator);
    }

    const base_choice_per_site = try allocator.alloc(u32, sites.len);
    defer allocator.free(base_choice_per_site);
    @memset(base_choice_per_site, 0);

    for (sites, 0..) |sg, s_idx| {
        const k = sg.choices.items.len;
        if (k == 0) continue;
        if (k == 1) {
            base_choice_per_site[s_idx] = 0;
            continue;
        }

        const order = try allocator.alloc(u32, k);
        errdefer allocator.free(order);
        for (0..k) |ci| order[ci] = @intCast(ci);

        const SortCtx = struct {
            choices: []const ChoiceInfo,
            fn lessThan(ctx: @This(), a: u32, b: u32) bool {
                const ca = ctx.choices[a];
                const cb = ctx.choices[b];
                const oa = ca.meanOcc();
                const ob = cb.meanOcc();
                if (oa != ob) return oa > ob;
                if (ca.alt_id != cb.alt_id) return ca.alt_id < cb.alt_id;
                return ca.first_order < cb.first_order;
            }
        };
        std.mem.sort(u32, order, SortCtx{ .choices = sg.choices.items }, SortCtx.lessThan);
        base_choice_per_site[s_idx] = order[0];

        const occs = try allocator.alloc(f64, k);
        errdefer allocator.free(occs);
        const delta = try allocator.alloc(f64, k);
        errdefer allocator.free(delta);

        const best_neg_log = -@log(sg.choices.items[order[0]].clampedOcc());
        for (0..k) |r| {
            const oc = sg.choices.items[order[r]].clampedOcc();
            occs[r] = oc;
            const nl = -@log(oc);
            delta[r] = @max(0.0, nl - best_neg_log);
        }

        try var_sites.append(allocator, .{
            .site_idx = @intCast(s_idx),
            .order = order,
            .delta = delta,
            .occs = occs,
        });
    }

    // Sort variable sites by ascending first-step penalty `delta[1]` so the 3-child
    // best-first branching tree is monotonically non-decreasing in cost.
    std.mem.sort(SiteRank, var_sites.items, {}, struct {
        fn lessThan(_: void, a: SiteRank, b: SiteRank) bool {
            if (a.delta[1] != b.delta[1]) return a.delta[1] < b.delta[1];
            return a.site_idx < b.site_idx;
        }
    }.lessThan);

    const m = var_sites.items.len;
    const cap: usize = @intCast(@min(@as(u64, max_conformers), total_combinations));
    const truncated = total_combinations > @as(u64, cap);

    var out: std.ArrayListUnmanaged(ConformerMask) = .empty;
    errdefer {
        for (out.items) |c| {
            allocator.free(c.label);
            if (c.keep) |k| allocator.free(k);
        }
        out.deinit(allocator);
    }
    try out.ensureTotalCapacity(allocator, cap);

    if (m == 0) {
        const keep = try buildKeepMask(allocator, n_records, rec_site, rec_choice, base_choice_per_site);
        errdefer allocator.free(keep);
        const lbl = try allocator.dupe(u8, "conf1");
        errdefer allocator.free(lbl);
        out.appendAssumeCapacity(.{ .label = lbl, .weight = 1.0, .keep = keep });
        return .{
            .allocator = allocator,
            .conformers = try out.toOwnedSlice(allocator),
            .altloc_site_count = altloc_site_count,
            .total_combinations = total_combinations,
            .truncated = false,
        };
    }

    const Node = struct {
        cost: f64,
        /// Last modified variable-site index (`m` for the initial all-zero root).
        last_idx: usize,
        /// Choice rank per variable site (`0..k_i-1`).
        ranks: []u32,
        /// Monotonic tie-breaker for deterministic ordering on equal costs.
        seq_order: u64,
    };

    const NodeCmp = struct {
        fn compare(_: void, a: Node, b: Node) std.math.Order {
            if (a.cost < b.cost) return .lt;
            if (a.cost > b.cost) return .gt;
            return std.math.order(a.seq_order, b.seq_order);
        }
    };

    var heap: std.PriorityQueue(Node, void, NodeCmp.compare) = .empty;
    defer {
        while (heap.pop()) |n| allocator.free(n.ranks);
        heap.deinit(allocator);
    }

    var next_seq: u64 = 0;
    const root_ranks = try allocator.alloc(u32, m);
    @memset(root_ranks, 0);
    try heap.push(allocator, .{ .cost = 0.0, .last_idx = m, .ranks = root_ranks, .seq_order = next_seq });
    next_seq += 1;

    const chosen_per_site = try allocator.alloc(u32, sites.len);
    defer allocator.free(chosen_per_site);

    while (out.items.len < cap) {
        const cur = heap.pop() orelse break;
        defer allocator.free(cur.ranks);

        // Emit this conformer.
        @memcpy(chosen_per_site, base_choice_per_site);
        var joint_occ: f64 = 1.0;
        for (var_sites.items, 0..) |vs, vi| {
            const r = cur.ranks[vi];
            chosen_per_site[vs.site_idx] = vs.order[r];
            joint_occ *= vs.occs[r];
        }

        const keep = try buildKeepMask(allocator, n_records, rec_site, rec_choice, chosen_per_site);
        errdefer allocator.free(keep);
        const lbl = try std.fmt.allocPrint(allocator, "conf{d}", .{out.items.len + 1});
        errdefer allocator.free(lbl);

        out.appendAssumeCapacity(.{
            .label = lbl,
            .weight = joint_occ,
            .keep = keep,
        });

        if (out.items.len >= cap) break;

        // Generate up to 3 monotonic, duplicate-free successor states.
        if (cur.last_idx == m) {
            // Root (0, ..., 0): single child advancing site 0 from 0 -> 1.
            const nr = try allocator.dupe(u32, cur.ranks);
            nr[0] = 1;
            const nc = cur.cost + var_sites.items[0].delta[1];
            try heap.push(allocator, .{ .cost = nc, .last_idx = 0, .ranks = nr, .seq_order = next_seq });
            next_seq += 1;
        } else {
            const i = cur.last_idx;
            const r_i = cur.ranks[i];
            const vs_i = var_sites.items[i];

            // Child 1: advance same site `i` from `r_i` to `r_i + 1`.
            if (r_i + 1 < vs_i.order.len) {
                const nr = try allocator.dupe(u32, cur.ranks);
                nr[i] = r_i + 1;
                const nc = cur.cost + (vs_i.delta[r_i + 1] - vs_i.delta[r_i]);
                try heap.push(allocator, .{ .cost = nc, .last_idx = i, .ranks = nr, .seq_order = next_seq });
                next_seq += 1;
            }
            // Child 2: start next site `i + 1` from `0` to `1`.
            if (i + 1 < m) {
                const nr = try allocator.dupe(u32, cur.ranks);
                nr[i + 1] = 1;
                const nc = cur.cost + var_sites.items[i + 1].delta[1];
                try heap.push(allocator, .{ .cost = nc, .last_idx = i + 1, .ranks = nr, .seq_order = next_seq });
                next_seq += 1;

                // Child 3: replace `ranks[i] == 1` with `ranks[i+1] == 1` (monotonic since delta_i[1] <= delta_{i+1}[1]).
                if (r_i == 1) {
                    const nr2 = try allocator.dupe(u32, cur.ranks);
                    nr2[i] = 0;
                    nr2[i + 1] = 1;
                    const nc2 = cur.cost - vs_i.delta[1] + var_sites.items[i + 1].delta[1];
                    try heap.push(allocator, .{ .cost = nc2, .last_idx = i + 1, .ranks = nr2, .seq_order = next_seq });
                    next_seq += 1;
                }
            }
        }
    }

    return .{
        .allocator = allocator,
        .conformers = try out.toOwnedSlice(allocator),
        .altloc_site_count = altloc_site_count,
        .total_combinations = total_combinations,
        .truncated = truncated,
    };
}

// ============================================================================
// Unit tests
// ============================================================================

const DummyAtom = struct {
    chain: []const u8 = "A",
    seq: i32,
    comp: []const u8 = "SER",
    name: []const u8,
    alt: u8,
    occ: f64,

    pub fn altLocSite(self: DummyAtom) altloc.Site {
        return .{
            .model_num = 1,
            .chain_id = self.chain,
            .seq = self.seq,
            .seq_is_auth = false,
            .insertion_code = "",
            .residue = self.comp,
            .atom_name = self.name,
            .alt_loc = self.alt,
            .occupancy = self.occ,
        };
    }
};

test "by_id enumerates all altloc IDs and falls back when a residue lacks that ID" {
    const alloc = std.testing.allocator;
    // Res 1 has A (0.6) and B (0.4); Res 2 has A (0.7) and C (0.3) (no B!).
    const atoms = [_]DummyAtom{
        .{ .seq = 1, .name = "CA", .alt = ' ', .occ = 1.0 },
        .{ .seq = 1, .name = "OG", .alt = 'A', .occ = 0.6 },
        .{ .seq = 1, .name = "OG", .alt = 'B', .occ = 0.4 },
        .{ .seq = 2, .name = "CA", .alt = ' ', .occ = 1.0 },
        .{ .seq = 2, .name = "OG", .alt = 'A', .occ = 0.7 },
        .{ .seq = 2, .name = "OG", .alt = 'C', .occ = 0.3 },
    };

    var res = try enumerate(DummyAtom, alloc, &atoms, .{ .mode = .by_id });
    defer res.deinit();

    try std.testing.expectEqual(@as(usize, 3), res.conformers.len); // A, B, C
    try std.testing.expectEqual(@as(usize, 2), res.altloc_site_count);
    try std.testing.expectEqual(@as(u64, 4), res.total_combinations);
    try std.testing.expect(!res.truncated);

    // Conformer A: Res1=A, Res2=A
    try std.testing.expectEqualStrings("A", res.conformers[0].label);
    try std.testing.expect(res.conformers[0].keep.?[1] and !res.conformers[0].keep.?[2]);
    try std.testing.expect(res.conformers[0].keep.?[4] and !res.conformers[0].keep.?[5]);

    // Conformer B: Res1=B, Res2 falls back to A (does NOT drop Res2 OG!)
    try std.testing.expectEqualStrings("B", res.conformers[1].label);
    try std.testing.expect(!res.conformers[1].keep.?[1] and res.conformers[1].keep.?[2]);
    try std.testing.expect(res.conformers[1].keep.?[4] and !res.conformers[1].keep.?[5]);

    // Conformer C: Res1 falls back to A, Res2=C
    try std.testing.expectEqualStrings("C", res.conformers[2].label);
    try std.testing.expect(res.conformers[2].keep.?[1] and !res.conformers[2].keep.?[2]);
    try std.testing.expect(!res.conformers[2].keep.?[4] and res.conformers[2].keep.?[5]);
}

test "cartesian enumerates exact 3x2=6 combinations in descending joint occupancy order" {
    const alloc = std.testing.allocator;
    // Res 1: A=0.5, B=0.3, C=0.2; Res 2: A=0.8, B=0.2
    // Expected joint occupancies: 0.40, 0.24, 0.16, 0.10, 0.06, 0.04
    const atoms = [_]DummyAtom{
        .{ .seq = 1, .name = "OG", .alt = 'A', .occ = 0.5 },
        .{ .seq = 1, .name = "OG", .alt = 'B', .occ = 0.3 },
        .{ .seq = 1, .name = "OG", .alt = 'C', .occ = 0.2 },
        .{ .seq = 2, .name = "OG", .alt = 'A', .occ = 0.8 },
        .{ .seq = 2, .name = "OG", .alt = 'B', .occ = 0.2 },
    };

    var res = try enumerate(DummyAtom, alloc, &atoms, .{ .mode = .cartesian, .max_conformers = 16 });
    defer res.deinit();

    try std.testing.expectEqual(@as(usize, 6), res.conformers.len);
    try std.testing.expectEqual(@as(u64, 6), res.total_combinations);
    try std.testing.expect(!res.truncated);

    const expected = [_]f64{ 0.40, 0.24, 0.16, 0.10, 0.06, 0.04 };
    for (expected, 0..) |ew, i| {
        try std.testing.expectApproxEqAbs(ew, res.conformers[i].weight, 1e-9);
    }
    // Verify all 6 masks are unique
    for (0..6) |i| {
        for (i + 1..6) |j| {
            try std.testing.expect(!std.mem.eql(bool, res.conformers[i].keep.?, res.conformers[j].keep.?));
        }
    }
}

test "cartesian handles 80-site combinatorial explosion (2^80) cleanly with top-K cap" {
    const alloc = std.testing.allocator;
    var atoms: std.ArrayListUnmanaged(DummyAtom) = .empty;
    defer atoms.deinit(alloc);
    for (1..81) |s| {
        try atoms.append(alloc, .{ .seq = @intCast(s), .name = "OG", .alt = 'A', .occ = 0.7 });
        try atoms.append(alloc, .{ .seq = @intCast(s), .name = "OG", .alt = 'B', .occ = 0.3 });
    }

    var res = try enumerate(DummyAtom, alloc, atoms.items, .{ .mode = .cartesian, .max_conformers = 10 });
    defer res.deinit();

    try std.testing.expectEqual(@as(usize, 10), res.conformers.len);
    try std.testing.expectEqual(@as(usize, 80), res.altloc_site_count);
    try std.testing.expectEqual(std.math.maxInt(u64), res.total_combinations); // saturated u64
    try std.testing.expect(res.truncated);
    // Monotonically non-increasing weights
    for (1..res.conformers.len) |i| {
        try std.testing.expect(res.conformers[i - 1].weight >= res.conformers[i].weight - 1e-30);
    }
}
