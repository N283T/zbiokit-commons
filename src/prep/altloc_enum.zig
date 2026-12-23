//! AltLoc conformer enumeration, spatial hetero-overlap resolution,
//! microheterogeneity normalization, and steric clash pruning for mmCIF preparation.
//!
//! Supports three selectable conformer expansion strategies:
//! - `single`: standard single-conformer resolution (with optional hetero-overlap & clash resolution).
//! - `by_id`: one conformer per unique non-blank altloc ID (`A`, `B`, `C`, ...),
//!   falling back cleanly at positions that lack that ID (never silently dropping residues).
//! - `cartesian`: exact best-first K-best enumeration over variable site combinations,
//!   ordered by descending joint occupancy (`prod_i occ_i`), using a duplicate-free
//!   3-child priority queue (`O(K log K + N)`) with optional `spatial.AutoGrid` steric
//!   clash pruning (`prune_clashes`).
//!
//! Zero external dependencies, WASM-safe.

const std = @import("std");
const Allocator = std.mem.Allocator;
const altloc = @import("../core/altloc.zig");
const spatial = @import("../spatial.zig");

pub const ExpandMode = enum(u8) {
    /// Standard single-structure resolution via `PrepOptions.altloc_mode`.
    single,
    /// One conformer per unique altloc ID (`A`, `B`, ...) with per-position fallback.
    by_id,
    /// Residue/cluster Cartesian product ordered by joint occupancy, capped at `max_conformers`.
    cartesian,
};

pub const EnumAtom = struct {
    site: altloc.Site,
    x: f64,
    y: f64,
    z: f64,
    is_heavy: bool,
    /// True for `non_polymer` or `branched` (non-water) residues eligible for spatial hetero-overlap grouping.
    is_non_polymer_like: bool,
    is_water: bool,
};

pub const CovalentPair = struct {
    asym1: []const u8,
    asym2: []const u8,
};

pub const EnumOptions = struct {
    mode: ExpandMode = .single,
    /// Used when `mode == .single` (and as fallback preference for `.by_id`:
    /// `.highest_occupancy` falls back by highest occupancy; everything else falls back via `.auto`).
    altloc_mode: altloc.AltLocMode = .auto,
    altloc_id: u8 = 'A',
    /// Maximum number of conformers to emit (`0` = no limit for `by_id`; for `cartesian`, `0` defaults to 64).
    max_conformers: usize = 64,
    /// Detect distinct non-polymer/branched molecules occupying the same 3D space
    /// (e.g., competing partial-occupancy ligands in different `label_asym_id`s) and
    /// treat each overlapping cluster as one mutually-exclusive variable site.
    resolve_hetero_overlaps: bool = true,
    /// Heavy-atom distance cutoff (Angstrom) for spatial hetero-overlap grouping.
    hetero_overlap_cutoff: f64 = 1.5,
    /// When a polymer position has microheterogeneity (multiple `comp_id`s at the same
    /// residue position, e.g. PRO/SER), normalize shared blank-altloc backbone atoms
    /// to the selected conformer's `comp_id`.
    normalize_microheterogeneity: bool = true,
    /// Prune sterically clashing altloc/hetero combinations using `spatial.AutoGrid`.
    /// Also adds a synthetic `absent` state to partial-occupancy single-altloc groups
    /// (e.g. partial covalent modifications) that clash with another site's altloc.
    prune_clashes: bool = false,
    /// Heavy-atom distance cutoff (Angstrom) below which non-covalent variable choices clash.
    altloc_clash_cutoff: f64 = 1.6,
    /// When true, compute site/combination counts only without materializing conformer masks.
    count_only: bool = false,
};

pub const ConformerMask = struct {
    /// Human-readable label: `"default"`, `"A"`, `"B"`, `"conf1"`, `"conf2"`, ...
    label: []u8,
    /// Statistical weight (joint occupancy product for `cartesian`, mean site occupancy for `by_id`, `1.0` for `single`).
    weight: f64,
    /// Per-record keep mask (same length as input records), or `null` if all records are kept.
    keep: ?[]bool,
    /// Optional per-record `comp_id` override for shared blank-altloc atoms at microheterogeneity sites.
    comp_overrides: ?[]?[]const u8 = null,
};

pub const EnumerationResult = struct {
    allocator: Allocator,
    conformers: []ConformerMask,
    /// Number of variable sites (residue positions or hetero-overlap clusters with >= 2 choices).
    altloc_site_count: usize,
    /// Number of microheterogeneity residue positions detected (multiple `comp_id`s at one position).
    microheterogeneity_sites: usize,
    /// Number of spatially overlapping distinct non-polymer/branched molecule clusters grouped.
    hetero_overlap_groups: usize,
    /// Number of clashing conformer combinations pruned during enumeration.
    pruned_clashes: usize,
    /// Exact saturated theoretical combination count `prod_i |choices_i|` (`>= 1`).
    total_combinations: u64,
    /// True if the enumeration was capped by `max_conformers`.
    truncated: bool,

    pub fn deinit(self: *EnumerationResult) void {
        for (self.conformers) |c| {
            self.allocator.free(c.label);
            if (c.keep) |k| self.allocator.free(k);
            if (c.comp_overrides) |co| self.allocator.free(co);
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
    /// Altloc ID (`' '` for unlabelled molecule in a hetero-overlap cluster; `0` for synthetic absent state).
    alt_id: u8,
    comp_id: []const u8,
    /// Distinguishes distinct molecules merged into a spatial hetero-overlap cluster (`0` for normal sites).
    mol_id: u32 = 0,
    /// True for a synthetic "absent" state (omitting partial-occupancy altloc atoms that clash with another state).
    is_absent: bool = false,
    occ_sum: f64,
    atom_count: usize,
    first_order: usize,

    fn meanOcc(self: ChoiceInfo) f64 {
        if (self.is_absent) return self.occ_sum;
        if (self.atom_count == 0) return 0.0;
        return self.occ_sum / @as(f64, @floatFromInt(self.atom_count));
    }

    fn clampedOcc(self: ChoiceInfo) f64 {
        return std.math.clamp(self.meanOcc(), 1e-6, 1.0);
    }
};

const SiteGroup = struct {
    choices: std.ArrayListUnmanaged(ChoiceInfo) = .empty,
    is_hetero_cluster: bool = false,
    is_microheterogeneity: bool = false,

    fn deinit(self: *SiteGroup, allocator: Allocator) void {
        self.choices.deinit(allocator);
    }
};

const ConflictTarget = struct {
    other_site: u32,
    other_choice: u32,
};

const ConflictGraph = struct {
    allocator: Allocator,
    /// Flat base offset into `edges` for `(site_idx, choice_idx)` via `choice_offset[site_idx] + choice_idx`.
    choice_offset: []usize,
    edges: []std.ArrayListUnmanaged(ConflictTarget),
    site_has_conflict: []bool,
    total_edges: usize,

    fn deinit(self: *ConflictGraph) void {
        for (self.edges) |*list| list.deinit(self.allocator);
        self.allocator.free(self.edges);
        self.allocator.free(self.choice_offset);
        self.allocator.free(self.site_has_conflict);
        self.* = undefined;
    }

    fn addConflict(self: *ConflictGraph, s1: u32, c1: u32, s2: u32, c2: u32) Allocator.Error!void {
        const idx1 = self.choice_offset[s1] + c1;
        for (self.edges[idx1].items) |e| {
            if (e.other_site == s2 and e.other_choice == c2) return;
        }
        try self.edges[idx1].append(self.allocator, .{ .other_site = s2, .other_choice = c2 });
        const idx2 = self.choice_offset[s2] + c2;
        try self.edges[idx2].append(self.allocator, .{ .other_site = s1, .other_choice = c1 });
        self.site_has_conflict[s1] = true;
        self.site_has_conflict[s2] = true;
        self.total_edges += 1;
    }

    fn choicesClash(self: *const ConflictGraph, s1: u32, c1: u32, s2: u32, c2: u32) bool {
        if (!self.site_has_conflict[s1] or !self.site_has_conflict[s2]) return false;
        const idx1 = self.choice_offset[s1] + c1;
        for (self.edges[idx1].items) |e| {
            if (e.other_site == s2 and e.other_choice == c2) return true;
        }
        return false;
    }

    fn hasAnyConflict(self: *const ConflictGraph, chosen_per_site: []const u32) bool {
        if (self.total_edges == 0) return false;
        for (chosen_per_site, 0..) |c1, s1| {
            if (!self.site_has_conflict[s1]) continue;
            const idx1 = self.choice_offset[s1] + c1;
            for (self.edges[idx1].items) |e| {
                if (e.other_site > s1 and chosen_per_site[e.other_site] == e.other_choice) {
                    return true;
                }
            }
        }
        return false;
    }
};

const DisjointSet = struct {
    parent: []u32,

    fn init(allocator: Allocator, n: usize) Allocator.Error!DisjointSet {
        const p = try allocator.alloc(u32, n);
        for (0..n) |i| p[i] = @intCast(i);
        return .{ .parent = p };
    }

    fn deinit(self: *DisjointSet, allocator: Allocator) void {
        allocator.free(self.parent);
    }

    fn find(self: *DisjointSet, x: u32) u32 {
        var r = x;
        while (self.parent[r] != r) r = self.parent[r];
        var c = x;
        while (c != r) {
            const nxt = self.parent[c];
            self.parent[c] = r;
            c = nxt;
        }
        return r;
    }

    fn unite(self: *DisjointSet, a: u32, b: u32) void {
        const ra = self.find(a);
        const rb = self.find(b);
        if (ra == rb) return;
        if (ra < rb) self.parent[rb] = ra else self.parent[ra] = rb;
    }
};

fn areCovalentlyLinked(covalent_pairs: []const CovalentPair, a1: []const u8, a2: []const u8) bool {
    for (covalent_pairs) |cp| {
        if ((std.mem.eql(u8, cp.asym1, a1) and std.mem.eql(u8, cp.asym2, a2)) or
            (std.mem.eql(u8, cp.asym1, a2) and std.mem.eql(u8, cp.asym2, a1)))
        {
            return true;
        }
    }
    return false;
}

fn isSequentialBackboneBond(a: EnumAtom, b: EnumAtom) bool {
    if (a.site.model_num != b.site.model_num) return false;
    if (a.site.seq_is_auth or b.site.seq_is_auth) return false;
    if (!std.mem.eql(u8, a.site.chain_id, b.site.chain_id)) return false;
    const diff: i64 = @as(i64, a.site.seq) - @as(i64, b.site.seq);
    if (diff != 1 and diff != -1) return false;
    // Peptide C-N bond (~1.33 A) or nucleic acid O3'-P bond (~1.60 A).
    if ((std.mem.eql(u8, a.site.atom_name, "C") and std.mem.eql(u8, b.site.atom_name, "N")) or
        (std.mem.eql(u8, a.site.atom_name, "N") and std.mem.eql(u8, b.site.atom_name, "C")) or
        (std.mem.eql(u8, a.site.atom_name, "O3'") and std.mem.eql(u8, b.site.atom_name, "P")) or
        (std.mem.eql(u8, a.site.atom_name, "P") and std.mem.eql(u8, b.site.atom_name, "O3'")))
    {
        return true;
    }
    return false;
}

/// Enumerate conformer keep-masks for `records` (each having `pub fn altLocEnumAtom(self) EnumAtom`).
pub fn enumerate(
    comptime Record: type,
    allocator: Allocator,
    records: []const Record,
    covalent_pairs: []const CovalentPair,
    opts: EnumOptions,
) (Allocator.Error || error{UnexpectedAltLoc})!EnumerationResult {
    const sentinel = std.math.maxInt(u32);

    // Pre-extract lightweight `EnumAtom` views for fast repeated spatial / site queries.
    const atoms = try allocator.alloc(EnumAtom, records.len);
    defer allocator.free(atoms);
    var has_altloc = false;
    var seen_ids: [256]bool = @splat(false);
    for (records, atoms) |rec, *dst| {
        dst.* = rec.altLocEnumAtom();
        if (dst.site.alt_loc != ' ') {
            has_altloc = true;
            seen_ids[dst.site.alt_loc] = true;
        }
    }

    if (opts.mode == .single and opts.altloc_mode == .none and has_altloc) {
        return error.UnexpectedAltLoc;
    }

    var sites: std.ArrayListUnmanaged(SiteGroup) = .empty;
    defer {
        for (sites.items) |*s| s.deinit(allocator);
        sites.deinit(allocator);
    }

    const rec_site = try allocator.alloc(u32, records.len);
    defer allocator.free(rec_site);
    const rec_choice = try allocator.alloc(u32, records.len);
    defer allocator.free(rec_choice);
    @memset(rec_site, sentinel);
    @memset(rec_choice, sentinel);

    var pos_map: std.HashMapUnmanaged(PosKey, u32, PosKey.Context, std.hash_map.default_max_load_percentage) = .empty;
    defer pos_map.deinit(allocator);

    // ========================================================================
    // Stage A: Detect spatially overlapping distinct non-polymer/branched molecules
    // ========================================================================
    var hetero_overlap_groups: usize = 0;
    if (opts.resolve_hetero_overlaps and opts.altloc_mode != .all and opts.hetero_overlap_cutoff > 0.0) {
        hetero_overlap_groups = try groupSpatialHeteroOverlaps(
            allocator,
            atoms,
            covalent_pairs,
            opts.hetero_overlap_cutoff,
            &sites,
            rec_site,
            rec_choice,
        );
    }

    // ========================================================================
    // Stage B: Group remaining non-blank altloc records by residue PosKey
    // ========================================================================
    for (atoms, 0..) |at, idx| {
        if (rec_site[idx] != sentinel) continue; // Already part of a spatial hetero-overlap cluster.
        const st = at.site;
        if (st.alt_loc == ' ') continue;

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

    // ========================================================================
    // Stage C: Detect microheterogeneity positions & map blank backbone atoms
    // ========================================================================
    const blank_owner_site = try allocator.alloc(u32, records.len);
    defer allocator.free(blank_owner_site);
    @memset(blank_owner_site, sentinel);

    for (atoms, 0..) |at, idx| {
        if (rec_site[idx] != sentinel) continue;
        const st = at.site;
        const key: PosKey = .{
            .model_num = st.model_num,
            .chain_id = st.chain_id,
            .seq = st.seq,
            .seq_is_auth = st.seq_is_auth,
            .ins_code = st.insertion_code,
        };
        if (pos_map.get(key)) |s_idx| {
            blank_owner_site[idx] = s_idx;
            const sg = &sites.items[s_idx];
            if (!sg.is_hetero_cluster and !sg.is_microheterogeneity) {
                for (sg.choices.items) |ch| {
                    if (!std.mem.eql(u8, ch.comp_id, st.residue)) {
                        sg.is_microheterogeneity = true;
                        break;
                    }
                }
            }
        }
    }

    var microheterogeneity_sites: usize = 0;
    for (sites.items) |*sg| {
        if (sg.is_hetero_cluster) continue;
        if (!sg.is_microheterogeneity and sg.choices.items.len >= 2) {
            const first_comp = sg.choices.items[0].comp_id;
            for (sg.choices.items[1..]) |ch| {
                if (!std.mem.eql(u8, ch.comp_id, first_comp)) {
                    sg.is_microheterogeneity = true;
                    break;
                }
            }
        }
        if (sg.is_microheterogeneity) microheterogeneity_sites += 1;
    }

    // ========================================================================
    // Stage D: Spatial steric-clash graph & synthetic `absent` states
    // ========================================================================
    var conflicts: ?ConflictGraph = null;
    defer if (conflicts) |*cg| cg.deinit();

    if (opts.prune_clashes and opts.altloc_mode != .all and opts.altloc_clash_cutoff > 0.0 and sites.items.len >= 2) {
        conflicts = try buildConflictGraph(
            allocator,
            atoms,
            covalent_pairs,
            sites.items,
            rec_site,
            rec_choice,
            opts.altloc_clash_cutoff,
        );
    }

    // Compute variable site count & exact saturated combination count after Stage D
    // (since Stage D may add a synthetic `absent` choice to clashing partial-occupancy groups).
    var altloc_site_count: usize = 0;
    var total_combinations: u64 = 1;
    for (sites.items) |sg| {
        const k = sg.choices.items.len;
        if (k >= 2) {
            altloc_site_count += 1;
            total_combinations = total_combinations *| @as(u64, @intCast(k));
        }
    }

    if (opts.count_only) {
        const empty_confs = try allocator.alloc(ConformerMask, 0);
        return .{
            .allocator = allocator,
            .conformers = empty_confs,
            .altloc_site_count = altloc_site_count,
            .microheterogeneity_sites = microheterogeneity_sites,
            .hetero_overlap_groups = hetero_overlap_groups,
            .pruned_clashes = 0,
            .total_combinations = total_combinations,
            .truncated = true,
        };
    }

    const need_microhet_norm = opts.normalize_microheterogeneity and microheterogeneity_sites > 0;

    // Fast path when `single` mode has no hetero-overlap groups, no clash pruning, and no microhet norm needed:
    if (opts.mode == .single and hetero_overlap_groups == 0 and !opts.prune_clashes and !need_microhet_norm) {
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
            .comp_overrides = null,
        };
        return .{
            .allocator = allocator,
            .conformers = list,
            .altloc_site_count = altloc_site_count,
            .microheterogeneity_sites = microheterogeneity_sites,
            .hetero_overlap_groups = hetero_overlap_groups,
            .pruned_clashes = 0,
            .total_combinations = total_combinations,
            .truncated = false,
        };
    }

    // Nothing variable at all -> single default conformer.
    if (sites.items.len == 0 or (opts.mode == .single and opts.altloc_mode == .all)) {
        const label = try allocator.dupe(u8, "default");
        errdefer allocator.free(label);
        const list = try allocator.alloc(ConformerMask, 1);
        list[0] = .{
            .label = label,
            .weight = 1.0,
            .keep = null,
            .comp_overrides = null,
        };
        return .{
            .allocator = allocator,
            .conformers = list,
            .altloc_site_count = altloc_site_count,
            .microheterogeneity_sites = microheterogeneity_sites,
            .hetero_overlap_groups = hetero_overlap_groups,
            .pruned_clashes = 0,
            .total_combinations = total_combinations,
            .truncated = false,
        };
    }

    // ========================================================================
    // Stage E: Dispatch by expansion mode (`single`, `by_id`, `cartesian`)
    // ========================================================================
    switch (opts.mode) {
        .single => {
            const chosen = try allocator.alloc(u32, sites.items.len);
            defer allocator.free(chosen);
            const use_highest = (opts.altloc_mode == .highest_occupancy);

            for (sites.items, 0..) |sg, s_idx| {
                if (opts.altloc_mode == .selected) {
                    chosen[s_idx] = pickChoiceSelectedStrict(sg.choices.items, opts.altloc_id) orelse sentinel;
                } else if (sg.is_hetero_cluster) {
                    // For overlapping distinct molecules, pick highest occupancy.
                    chosen[s_idx] = pickHighestOcc(sg.choices.items);
                } else {
                    chosen[s_idx] = pickChoiceFallback(sg.choices.items, use_highest);
                }
            }

            var pruned: usize = 0;
            if (conflicts) |*cg| {
                pruned = resolveGreedyClashes(sites.items, chosen, cg);
            }

            const keep = try buildKeepMask(allocator, records.len, rec_site, rec_choice, chosen);
            errdefer allocator.free(keep);
            const co = if (need_microhet_norm)
                try buildCompOverrides(allocator, records.len, sites.items, blank_owner_site, chosen)
            else
                null;
            errdefer if (co) |c| allocator.free(c);
            const label = try allocator.dupe(u8, "default");
            errdefer allocator.free(label);

            const list = try allocator.alloc(ConformerMask, 1);
            list[0] = .{
                .label = label,
                .weight = 1.0,
                .keep = keep,
                .comp_overrides = co,
            };
            return .{
                .allocator = allocator,
                .conformers = list,
                .altloc_site_count = altloc_site_count,
                .microheterogeneity_sites = microheterogeneity_sites,
                .hetero_overlap_groups = hetero_overlap_groups,
                .pruned_clashes = pruned,
                .total_combinations = total_combinations,
                .truncated = false,
            };
        },
        .by_id => {
            var unique_ids: std.ArrayListUnmanaged(u8) = .empty;
            defer unique_ids.deinit(allocator);
            for (0..256) |b| {
                if (seen_ids[b]) try unique_ids.append(allocator, @intCast(b));
            }
            // If only unlabelled overlapping hetero molecules exist (no non-blank alt_id),
            // emit up to max choices across hetero clusters as `conf1`, `conf2`, ...
            if (unique_ids.items.len == 0) {
                const cap: usize = if (opts.max_conformers == 0) 64 else opts.max_conformers;
                return enumerateCartesian(
                    allocator,
                    records.len,
                    sites.items,
                    rec_site,
                    rec_choice,
                    blank_owner_site,
                    need_microhet_norm,
                    if (conflicts) |*cg| cg else null,
                    altloc_site_count,
                    microheterogeneity_sites,
                    hetero_overlap_groups,
                    total_combinations,
                    cap,
                );
            }

            const cap = if (opts.max_conformers == 0) unique_ids.items.len else @min(opts.max_conformers, unique_ids.items.len);
            const truncated = unique_ids.items.len > cap;
            const use_highest_fallback = (opts.altloc_mode == .highest_occupancy);

            const chosen_per_site = try allocator.alloc(u32, sites.items.len);
            defer allocator.free(chosen_per_site);
            const is_exact_match = try allocator.alloc(bool, sites.items.len);
            defer allocator.free(is_exact_match);

            var out: std.ArrayListUnmanaged(ConformerMask) = .empty;
            errdefer {
                for (out.items) |c| {
                    allocator.free(c.label);
                    if (c.keep) |k| allocator.free(k);
                    if (c.comp_overrides) |co| allocator.free(co);
                }
                out.deinit(allocator);
            }
            try out.ensureTotalCapacity(allocator, cap);

            var total_pruned: usize = 0;

            for (unique_ids.items[0..cap]) |target_id| {
                // Pass 1: assign exact matches and initial fallback choices.
                for (sites.items, 0..) |sg, s_idx| {
                    if (pickChoiceSelectedStrict(sg.choices.items, target_id)) |exact_c| {
                        chosen_per_site[s_idx] = exact_c;
                        is_exact_match[s_idx] = true;
                    } else {
                        chosen_per_site[s_idx] = if (sg.is_hetero_cluster)
                            pickHighestOcc(sg.choices.items)
                        else
                            pickChoiceFallback(sg.choices.items, use_highest_fallback);
                        is_exact_match[s_idx] = false;
                    }
                }

                // Pass 2: if clash pruning is enabled, repair fallback sites that clash with exact-ID sites
                // (e.g. `2HHJ`: in conformer A, `NEP B` has no A -> flips to `absent` instead of clashing with `DG2 A`).
                if (conflicts) |*cg| {
                    total_pruned += resolveByIdClashes(sites.items, chosen_per_site, is_exact_match, cg);
                }

                var occ_acc: f64 = 0.0;
                var occ_cnt: usize = 0;
                for (sites.items, 0..) |sg, s_idx| {
                    if (sg.choices.items.len >= 2 and chosen_per_site[s_idx] != sentinel) {
                        occ_acc += sg.choices.items[chosen_per_site[s_idx]].meanOcc();
                        occ_cnt += 1;
                    }
                }

                const keep = try buildKeepMask(allocator, records.len, rec_site, rec_choice, chosen_per_site);
                errdefer allocator.free(keep);
                const co = if (need_microhet_norm)
                    try buildCompOverrides(allocator, records.len, sites.items, blank_owner_site, chosen_per_site)
                else
                    null;
                errdefer if (co) |c| allocator.free(c);
                const lbl = try allocator.dupe(u8, &.{target_id});
                errdefer allocator.free(lbl);

                const weight = if (occ_cnt > 0) occ_acc / @as(f64, @floatFromInt(occ_cnt)) else 1.0;
                out.appendAssumeCapacity(.{
                    .label = lbl,
                    .weight = weight,
                    .keep = keep,
                    .comp_overrides = co,
                });
            }

            return .{
                .allocator = allocator,
                .conformers = try out.toOwnedSlice(allocator),
                .altloc_site_count = altloc_site_count,
                .microheterogeneity_sites = microheterogeneity_sites,
                .hetero_overlap_groups = hetero_overlap_groups,
                .pruned_clashes = total_pruned,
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
                blank_owner_site,
                need_microhet_norm,
                if (conflicts) |*cg| cg else null,
                altloc_site_count,
                microheterogeneity_sites,
                hetero_overlap_groups,
                total_combinations,
                cap,
            );
        },
    }
}

/// Detect distinct non-polymer / branched molecules that spatially overlap (`< cutoff`)
/// without being covalently bonded, and merge each connected cluster into a single
/// mutually-exclusive `SiteGroup`.
fn groupSpatialHeteroOverlaps(
    allocator: Allocator,
    atoms: []const EnumAtom,
    covalent_pairs: []const CovalentPair,
    cutoff: f64,
    sites: *std.ArrayListUnmanaged(SiteGroup),
    rec_site: []u32,
    rec_choice: []u32,
) Allocator.Error!usize {
    const MolMeta = struct {
        asym_id: []const u8,
        has_partial_or_alt: bool = false,
    };

    var mol_map: std.HashMapUnmanaged(PosKey, u32, PosKey.Context, std.hash_map.default_max_load_percentage) = .empty;
    defer mol_map.deinit(allocator);
    var mols: std.ArrayListUnmanaged(MolMeta) = .empty;
    defer mols.deinit(allocator);

    const sentinel = std.math.maxInt(u32);
    const rec_mol = try allocator.alloc(u32, atoms.len);
    defer allocator.free(rec_mol);
    @memset(rec_mol, sentinel);

    var heavy_pts: std.ArrayListUnmanaged([3]f64) = .empty;
    defer heavy_pts.deinit(allocator);
    var heavy_rec_idx: std.ArrayListUnmanaged(usize) = .empty;
    defer heavy_rec_idx.deinit(allocator);

    for (atoms, 0..) |at, idx| {
        if (!at.is_non_polymer_like) continue;
        const st = at.site;
        const key: PosKey = .{
            .model_num = st.model_num,
            .chain_id = st.chain_id,
            .seq = st.seq,
            .seq_is_auth = st.seq_is_auth,
            .ins_code = st.insertion_code,
        };
        const gop = try mol_map.getOrPut(allocator, key);
        const m_idx: u32 = if (gop.found_existing) gop.value_ptr.* else blk: {
            const id: u32 = @intCast(mols.items.len);
            try mols.append(allocator, .{ .asym_id = st.chain_id });
            gop.value_ptr.* = id;
            break :blk id;
        };
        rec_mol[idx] = m_idx;
        if (st.alt_loc != ' ' or st.occupancy < 0.999) {
            mols.items[m_idx].has_partial_or_alt = true;
        }
        if (at.is_heavy) {
            try heavy_pts.append(allocator, .{ at.x, at.y, at.z });
            try heavy_rec_idx.append(allocator, idx);
        }
    }

    if (mols.items.len < 2 or heavy_pts.items.len < 2) return 0;

    var uf = try DisjointSet.init(allocator, mols.items.len);
    defer uf.deinit(allocator);

    const cutoff_sq = cutoff * cutoff;
    const severe_sq = 0.8 * 0.8;

    var maybe_grid = try spatial.AutoGrid.init(allocator, heavy_pts.items, cutoff);
    defer if (maybe_grid) |*g| g.deinit(allocator);

    for (heavy_pts.items, 0..) |p1, hi| {
        const r1 = heavy_rec_idx.items[hi];
        const m1 = rec_mol[r1];
        if (maybe_grid) |*g| {
            var it = g.neighbors(p1) orelse continue;
            while (it.next()) |hj| {
                if (hj <= hi) continue;
                const r2 = heavy_rec_idx.items[hj];
                const m2 = rec_mol[r2];
                if (m1 == m2) continue;
                if (areCovalentlyLinked(covalent_pairs, mols.items[m1].asym_id, mols.items[m2].asym_id)) continue;
                const p2 = heavy_pts.items[hj];
                const dx = p1[0] - p2[0];
                const dy = p1[1] - p2[1];
                const dz = p1[2] - p2[2];
                const d2 = dx * dx + dy * dy + dz * dz;
                if (d2 <= cutoff_sq and (mols.items[m1].has_partial_or_alt or mols.items[m2].has_partial_or_alt or d2 <= severe_sq)) {
                    uf.unite(m1, m2);
                }
            }
        } else {
            for (hi + 1..heavy_pts.items.len) |hj| {
                const r2 = heavy_rec_idx.items[hj];
                const m2 = rec_mol[r2];
                if (m1 == m2) continue;
                if (areCovalentlyLinked(covalent_pairs, mols.items[m1].asym_id, mols.items[m2].asym_id)) continue;
                const p2 = heavy_pts.items[hj];
                const dx = p1[0] - p2[0];
                const dy = p1[1] - p2[1];
                const dz = p1[2] - p2[2];
                const d2 = dx * dx + dy * dy + dz * dz;
                if (d2 <= cutoff_sq and (mols.items[m1].has_partial_or_alt or mols.items[m2].has_partial_or_alt or d2 <= severe_sq)) {
                    uf.unite(m1, m2);
                }
            }
        }
    }

    // Count molecule cluster sizes; only clusters with >= 2 distinct molecules are conflict groups.
    const comp_counts = try allocator.alloc(u32, mols.items.len);
    defer allocator.free(comp_counts);
    @memset(comp_counts, 0);
    for (0..mols.items.len) |m| {
        comp_counts[uf.find(@intCast(m))] += 1;
    }

    const root_to_site = try allocator.alloc(u32, mols.items.len);
    defer allocator.free(root_to_site);
    @memset(root_to_site, sentinel);

    var overlap_groups: usize = 0;
    for (0..mols.items.len) |m| {
        const r = uf.find(@intCast(m));
        if (comp_counts[r] >= 2 and root_to_site[r] == sentinel) {
            const s_idx: u32 = @intCast(sites.items.len);
            try sites.append(allocator, .{ .is_hetero_cluster = true });
            root_to_site[r] = s_idx;
            overlap_groups += 1;
        }
    }
    if (overlap_groups == 0) return 0;

    // Assign every atom belonging to a clustered molecule to its unified SiteGroup.
    for (atoms, 0..) |at, idx| {
        const m = rec_mol[idx];
        if (m == sentinel) continue;
        const r = uf.find(m);
        const s_idx = root_to_site[r];
        if (s_idx == sentinel) continue;

        const st = at.site;
        var sg = &sites.items[s_idx];
        var found_c: ?u32 = null;
        for (sg.choices.items, 0..) |*ch, ci| {
            if (ch.mol_id == m and ch.alt_id == st.alt_loc and std.mem.eql(u8, ch.comp_id, st.residue)) {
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
                .mol_id = m,
                .occ_sum = st.occupancy,
                .atom_count = 1,
                .first_order = idx,
            });
            break :blk ci;
        };
        rec_site[idx] = s_idx;
        rec_choice[idx] = c_idx;
    }

    return overlap_groups;
}

/// Build the pairwise choice-to-choice spatial clash graph across distinct `SiteGroup`s
/// using `spatial.AutoGrid`. Also appends a synthetic `absent` choice to any single-choice
/// partial-occupancy site (`meanOcc() < 0.999`) that physically clashes with another site.
fn buildConflictGraph(
    allocator: Allocator,
    atoms: []const EnumAtom,
    covalent_pairs: []const CovalentPair,
    sites: []SiteGroup,
    rec_site: []const u32,
    rec_choice: []const u32,
    clash_cutoff: f64,
) Allocator.Error!ConflictGraph {
    const sentinel = std.math.maxInt(u32);

    var heavy_pts: std.ArrayListUnmanaged([3]f64) = .empty;
    defer heavy_pts.deinit(allocator);
    var heavy_rec_idx: std.ArrayListUnmanaged(usize) = .empty;
    defer heavy_rec_idx.deinit(allocator);

    for (atoms, 0..) |at, idx| {
        const s = rec_site[idx];
        if (s == sentinel or !at.is_heavy) continue;
        const sg = sites[s];
        // Include multi-choice sites AND single-choice partial-occupancy sites (which may clash & gain `absent`).
        if (sg.choices.items.len >= 2 or (sg.choices.items.len == 1 and sg.choices.items[0].meanOcc() < 0.999)) {
            try heavy_pts.append(allocator, .{ at.x, at.y, at.z });
            try heavy_rec_idx.append(allocator, idx);
        }
    }

    const RawEdge = struct { s1: u32, c1: u32, s2: u32, c2: u32 };
    var raw_edges: std.ArrayListUnmanaged(RawEdge) = .empty;
    defer raw_edges.deinit(allocator);

    const needs_absent = try allocator.alloc(bool, sites.len);
    defer allocator.free(needs_absent);
    @memset(needs_absent, false);

    if (heavy_pts.items.len >= 2) {
        const cutoff_sq = clash_cutoff * clash_cutoff;
        var maybe_grid = try spatial.AutoGrid.init(allocator, heavy_pts.items, clash_cutoff);
        defer if (maybe_grid) |*g| g.deinit(allocator);

        for (heavy_pts.items, 0..) |p1, hi| {
            const r1 = heavy_rec_idx.items[hi];
            const s1 = rec_site[r1];
            const c1 = rec_choice[r1];
            const a1 = atoms[r1];

            if (maybe_grid) |*g| {
                var it = g.neighbors(p1) orelse continue;
                while (it.next()) |hj| {
                    if (hj <= hi) continue;
                    const r2 = heavy_rec_idx.items[hj];
                    const s2 = rec_site[r2];
                    if (s1 == s2) continue;
                    const a2 = atoms[r2];
                    if (isSequentialBackboneBond(a1, a2)) continue;
                    if (!std.mem.eql(u8, a1.site.chain_id, a2.site.chain_id) and
                        areCovalentlyLinked(covalent_pairs, a1.site.chain_id, a2.site.chain_id)) continue;
                    const p2 = heavy_pts.items[hj];
                    const dx = p1[0] - p2[0];
                    const dy = p1[1] - p2[1];
                    const dz = p1[2] - p2[2];
                    if (dx * dx + dy * dy + dz * dz < cutoff_sq) {
                        const c2 = rec_choice[r2];
                        try raw_edges.append(allocator, .{ .s1 = s1, .c1 = c1, .s2 = s2, .c2 = c2 });
                        if (sites[s1].choices.items.len == 1) needs_absent[s1] = true;
                        if (sites[s2].choices.items.len == 1) needs_absent[s2] = true;
                    }
                }
            } else {
                for (hi + 1..heavy_pts.items.len) |hj| {
                    const r2 = heavy_rec_idx.items[hj];
                    const s2 = rec_site[r2];
                    if (s1 == s2) continue;
                    const a2 = atoms[r2];
                    if (isSequentialBackboneBond(a1, a2)) continue;
                    if (!std.mem.eql(u8, a1.site.chain_id, a2.site.chain_id) and
                        areCovalentlyLinked(covalent_pairs, a1.site.chain_id, a2.site.chain_id)) continue;
                    const p2 = heavy_pts.items[hj];
                    const dx = p1[0] - p2[0];
                    const dy = p1[1] - p2[1];
                    const dz = p1[2] - p2[2];
                    if (dx * dx + dy * dy + dz * dz < cutoff_sq) {
                        const c2 = rec_choice[r2];
                        try raw_edges.append(allocator, .{ .s1 = s1, .c1 = c1, .s2 = s2, .c2 = c2 });
                        if (sites[s1].choices.items.len == 1) needs_absent[s1] = true;
                        if (sites[s2].choices.items.len == 1) needs_absent[s2] = true;
                    }
                }
            }
        }
    }

    // Add synthetic `absent` choice to any single-choice partial-occupancy site that clashes.
    for (sites, 0..) |*sg, s_idx| {
        if (needs_absent[s_idx] and sg.choices.items.len == 1) {
            const occ_present = std.math.clamp(sg.choices.items[0].meanOcc(), 1e-6, 1.0 - 1e-6);
            try sg.choices.append(allocator, .{
                .alt_id = 0,
                .comp_id = sg.choices.items[0].comp_id,
                .is_absent = true,
                .occ_sum = 1.0 - occ_present,
                .atom_count = 0,
                .first_order = std.math.maxInt(usize),
            });
        }
    }

    // Build compact indexed ConflictGraph.
    const choice_offset = try allocator.alloc(usize, sites.len);
    errdefer allocator.free(choice_offset);
    var total_choices: usize = 0;
    for (sites, 0..) |sg, si| {
        choice_offset[si] = total_choices;
        total_choices += sg.choices.items.len;
    }

    const edges = try allocator.alloc(std.ArrayListUnmanaged(ConflictTarget), total_choices);
    errdefer allocator.free(edges);
    for (edges) |*e| e.* = .empty;

    const site_has_conflict = try allocator.alloc(bool, sites.len);
    errdefer allocator.free(site_has_conflict);
    @memset(site_has_conflict, false);

    var cg: ConflictGraph = .{
        .allocator = allocator,
        .choice_offset = choice_offset,
        .edges = edges,
        .site_has_conflict = site_has_conflict,
        .total_edges = 0,
    };
    errdefer cg.deinit();

    for (raw_edges.items) |re| {
        try cg.addConflict(re.s1, re.c1, re.s2, re.c2);
    }
    return cg;
}

/// Resolve clashes in `single` mode greedily: higher-occupancy choice wins; the lower-occupancy
/// clashing site switches to its highest-occupancy non-clashing alternative.
fn resolveGreedyClashes(sites: []const SiteGroup, chosen: []u32, cg: *const ConflictGraph) usize {
    const sentinel = std.math.maxInt(u32);
    if (cg.total_edges == 0) return 0;
    var fixes: usize = 0;
    var round: usize = 0;
    while (round < sites.len) : (round += 1) {
        var changed = false;
        for (chosen, 0..) |c1, s1| {
            if (c1 == sentinel or !cg.site_has_conflict[s1]) continue;
            const idx1 = cg.choice_offset[s1] + c1;
            for (cg.edges[idx1].items) |e| {
                const s2 = e.other_site;
                if (s2 <= s1 or chosen[s2] != e.other_choice) continue;
                // Decide which site to flip: keep the strictly higher occupancy choice (prefer non-absent on ties).
                const occ1 = sites[s1].choices.items[c1].meanOcc();
                const occ2 = sites[s2].choices.items[chosen[s2]].meanOcc();
                const flip_site: u32 = if (occ1 < occ2) @intCast(s1) else s2;
                if (findBestNonClashingChoice(sites, chosen, flip_site, cg)) |alt_c| {
                    chosen[flip_site] = alt_c;
                    fixes += 1;
                    changed = true;
                    break;
                }
            }
            if (changed) break;
        }
        if (!changed) break;
    }
    return fixes;
}

/// Resolve clashes in `by_id` mode: keep exact-ID matches fixed and switch clashing fallback sites
/// to their best non-clashing alternative (e.g. `absent` for a partial modification clashing with `A`).
fn resolveByIdClashes(
    sites: []const SiteGroup,
    chosen: []u32,
    is_exact: []const bool,
    cg: *const ConflictGraph,
) usize {
    const sentinel = std.math.maxInt(u32);
    if (cg.total_edges == 0) return 0;
    var fixes: usize = 0;
    for (chosen, 0..) |c1, s1| {
        if (c1 == sentinel or is_exact[s1] or !cg.site_has_conflict[s1]) continue;
        var clashes = false;
        const idx1 = cg.choice_offset[s1] + c1;
        for (cg.edges[idx1].items) |e| {
            if (chosen[e.other_site] == e.other_choice) {
                clashes = true;
                break;
            }
        }
        if (clashes) {
            if (findBestNonClashingChoice(sites, chosen, @intCast(s1), cg)) |alt_c| {
                chosen[s1] = alt_c;
                fixes += 1;
            }
        }
    }
    return fixes;
}

fn findBestNonClashingChoice(
    sites: []const SiteGroup,
    chosen: []const u32,
    site_idx: u32,
    cg: *const ConflictGraph,
) ?u32 {
    const choices = sites[site_idx].choices.items;
    var best: ?u32 = null;
    for (choices, 0..) |ch, ci| {
        const idx = cg.choice_offset[site_idx] + ci;
        var clashes = false;
        for (cg.edges[idx].items) |e| {
            if (chosen[e.other_site] == e.other_choice) {
                clashes = true;
                break;
            }
        }
        if (!clashes) {
            if (best == null or isBetterOcc(ch, choices[best.?])) {
                best = @intCast(ci);
            }
        }
    }
    return best;
}

fn pickChoiceSelectedStrict(choices: []const ChoiceInfo, target_id: u8) ?u32 {
    var best: ?u32 = null;
    for (choices, 0..) |ch, i| {
        if (!ch.is_absent and ch.alt_id == target_id) {
            if (best == null or isBetterOcc(ch, choices[best.?])) {
                best = @intCast(i);
            }
        }
    }
    return best;
}

fn pickHighestOcc(choices: []const ChoiceInfo) u32 {
    var best: u32 = 0;
    for (choices[1..], 1..) |ch, i| {
        if (isBetterOcc(ch, choices[best])) best = @intCast(i);
    }
    return best;
}

fn pickChoiceFallback(choices: []const ChoiceInfo, highest_fallback: bool) u32 {
    if (!highest_fallback) {
        if (pickChoiceSelectedStrict(choices, 'A')) |idx| return idx;
    }
    return pickHighestOcc(choices);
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
            keep[i] = (chosen_per_site[s] != sentinel and rec_choice[i] == chosen_per_site[s]);
        }
    }
    return keep;
}

fn buildCompOverrides(
    allocator: Allocator,
    n_records: usize,
    sites: []const SiteGroup,
    blank_owner_site: []const u32,
    chosen_per_site: []const u32,
) Allocator.Error![]?[]const u8 {
    const sentinel = std.math.maxInt(u32);
    const overrides = try allocator.alloc(?[]const u8, n_records);
    @memset(overrides, null);
    for (0..n_records) |i| {
        const s = blank_owner_site[i];
        if (s == sentinel) continue;
        const sg = sites[s];
        if (!sg.is_microheterogeneity) continue;
        const ch_idx = chosen_per_site[s];
        if (ch_idx != sentinel and !sg.choices.items[ch_idx].is_absent) {
            overrides[i] = sg.choices.items[ch_idx].comp_id;
        }
    }
    return overrides;
}

/// Exact duplicate-free 3-child best-first K-best Cartesian product enumeration
/// with optional steric clash pruning (`conflicts`).
fn enumerateCartesian(
    allocator: Allocator,
    n_records: usize,
    sites: []SiteGroup,
    rec_site: []const u32,
    rec_choice: []const u32,
    blank_owner_site: []const u32,
    need_microhet_norm: bool,
    conflicts: ?*const ConflictGraph,
    altloc_site_count: usize,
    microheterogeneity_sites: usize,
    hetero_overlap_groups: usize,
    total_combinations: u64,
    max_conformers: usize,
) Allocator.Error!EnumerationResult {
    const SiteRank = struct {
        site_idx: u32,
        order: []u32,
        delta: []f64,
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

    std.mem.sort(SiteRank, var_sites.items, {}, struct {
        fn lessThan(_: void, a: SiteRank, b: SiteRank) bool {
            if (a.delta[1] != b.delta[1]) return a.delta[1] < b.delta[1];
            return a.site_idx < b.site_idx;
        }
    }.lessThan);

    const m = var_sites.items.len;
    const cap: usize = @intCast(@min(@as(u64, max_conformers), total_combinations));

    var out: std.ArrayListUnmanaged(ConformerMask) = .empty;
    errdefer {
        for (out.items) |c| {
            allocator.free(c.label);
            if (c.keep) |k| allocator.free(k);
            if (c.comp_overrides) |co| allocator.free(co);
        }
        out.deinit(allocator);
    }
    try out.ensureTotalCapacity(allocator, cap);

    if (m == 0) {
        const keep = try buildKeepMask(allocator, n_records, rec_site, rec_choice, base_choice_per_site);
        errdefer allocator.free(keep);
        const co = if (need_microhet_norm)
            try buildCompOverrides(allocator, n_records, sites, blank_owner_site, base_choice_per_site)
        else
            null;
        errdefer if (co) |c| allocator.free(c);
        const lbl = try allocator.dupe(u8, "conf1");
        errdefer allocator.free(lbl);
        out.appendAssumeCapacity(.{ .label = lbl, .weight = 1.0, .keep = keep, .comp_overrides = co });
        return .{
            .allocator = allocator,
            .conformers = try out.toOwnedSlice(allocator),
            .altloc_site_count = altloc_site_count,
            .microheterogeneity_sites = microheterogeneity_sites,
            .hetero_overlap_groups = hetero_overlap_groups,
            .pruned_clashes = 0,
            .total_combinations = total_combinations,
            .truncated = false,
        };
    }

    const Node = struct {
        cost: f64,
        last_idx: usize,
        ranks: []u32,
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

    var pruned_clashes: usize = 0;
    var pops: usize = 0;
    const pop_budget: usize = @max(cap * 64, 4096);
    var exhausted = false;

    while (out.items.len < cap and pops < pop_budget) {
        const cur = heap.pop() orelse {
            exhausted = true;
            break;
        };
        defer allocator.free(cur.ranks);
        pops += 1;

        @memcpy(chosen_per_site, base_choice_per_site);
        var joint_occ: f64 = 1.0;
        for (var_sites.items, 0..) |vs, vi| {
            const r = cur.ranks[vi];
            chosen_per_site[vs.site_idx] = vs.order[r];
            joint_occ *= vs.occs[r];
        }

        const is_clashing = if (conflicts) |cg| cg.hasAnyConflict(chosen_per_site) else false;
        if (is_clashing) {
            pruned_clashes += 1;
        } else {
            const keep = try buildKeepMask(allocator, n_records, rec_site, rec_choice, chosen_per_site);
            errdefer allocator.free(keep);
            const co = if (need_microhet_norm)
                try buildCompOverrides(allocator, n_records, sites, blank_owner_site, chosen_per_site)
            else
                null;
            errdefer if (co) |c| allocator.free(c);
            const lbl = try std.fmt.allocPrint(allocator, "conf{d}", .{out.items.len + 1});
            errdefer allocator.free(lbl);

            out.appendAssumeCapacity(.{
                .label = lbl,
                .weight = joint_occ,
                .keep = keep,
                .comp_overrides = co,
            });
            if (out.items.len >= cap) break;
        }

        // Expand up to 3 monotonic, duplicate-free successor states (even if `cur` clashed,
        // because flipping a clashing site in a child can resolve the clash).
        if (cur.last_idx == m) {
            const nr = try allocator.dupe(u32, cur.ranks);
            nr[0] = 1;
            const nc = cur.cost + var_sites.items[0].delta[1];
            try heap.push(allocator, .{ .cost = nc, .last_idx = 0, .ranks = nr, .seq_order = next_seq });
            next_seq += 1;
        } else {
            const i = cur.last_idx;
            const r_i = cur.ranks[i];
            const vs_i = var_sites.items[i];

            if (r_i + 1 < vs_i.order.len) {
                const nr = try allocator.dupe(u32, cur.ranks);
                nr[i] = r_i + 1;
                const nc = cur.cost + (vs_i.delta[r_i + 1] - vs_i.delta[r_i]);
                try heap.push(allocator, .{ .cost = nc, .last_idx = i, .ranks = nr, .seq_order = next_seq });
                next_seq += 1;
            }
            if (i + 1 < m) {
                const nr = try allocator.dupe(u32, cur.ranks);
                nr[i + 1] = 1;
                const nc = cur.cost + var_sites.items[i + 1].delta[1];
                try heap.push(allocator, .{ .cost = nc, .last_idx = i + 1, .ranks = nr, .seq_order = next_seq });
                next_seq += 1;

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

    const truncated = !exhausted and (heap.items.len > 0 or total_combinations > @as(u64, out.items.len + pruned_clashes));

    return .{
        .allocator = allocator,
        .conformers = try out.toOwnedSlice(allocator),
        .altloc_site_count = altloc_site_count,
        .microheterogeneity_sites = microheterogeneity_sites,
        .hetero_overlap_groups = hetero_overlap_groups,
        .pruned_clashes = pruned_clashes,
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
    seq_is_auth: bool = false,
    comp: []const u8 = "SER",
    name: []const u8,
    alt: u8,
    occ: f64,
    x: f64 = 0.0,
    y: f64 = 0.0,
    z: f64 = 0.0,
    non_poly: bool = false,

    pub fn altLocSite(self: DummyAtom) altloc.Site {
        return .{
            .model_num = 1,
            .chain_id = self.chain,
            .seq = self.seq,
            .seq_is_auth = self.seq_is_auth,
            .insertion_code = "",
            .residue = self.comp,
            .atom_name = self.name,
            .alt_loc = self.alt,
            .occupancy = self.occ,
        };
    }

    pub fn altLocEnumAtom(self: DummyAtom) EnumAtom {
        return .{
            .site = self.altLocSite(),
            .x = self.x,
            .y = self.y,
            .z = self.z,
            .is_heavy = true,
            .is_non_polymer_like = self.non_poly,
            .is_water = false,
        };
    }
};

test "by_id enumerates all altloc IDs and falls back when a residue lacks that ID" {
    const alloc = std.testing.allocator;
    const atoms = [_]DummyAtom{
        .{ .seq = 1, .name = "CA", .alt = ' ', .occ = 1.0, .x = 0 },
        .{ .seq = 1, .name = "OG", .alt = 'A', .occ = 0.6, .x = 1 },
        .{ .seq = 1, .name = "OG", .alt = 'B', .occ = 0.4, .x = 2 },
        .{ .seq = 2, .name = "CA", .alt = ' ', .occ = 1.0, .x = 10 },
        .{ .seq = 2, .name = "OG", .alt = 'A', .occ = 0.7, .x = 11 },
        .{ .seq = 2, .name = "OG", .alt = 'C', .occ = 0.3, .x = 12 },
    };

    var res = try enumerate(DummyAtom, alloc, &atoms, &.{}, .{ .mode = .by_id });
    defer res.deinit();

    try std.testing.expectEqual(@as(usize, 3), res.conformers.len);
    try std.testing.expectEqual(@as(usize, 2), res.altloc_site_count);
    try std.testing.expectEqual(@as(u64, 4), res.total_combinations);
    try std.testing.expect(!res.truncated);

    // Conformer B: Res1=B, Res2 falls back to A (does NOT drop Res2 OG!)
    try std.testing.expectEqualStrings("B", res.conformers[1].label);
    try std.testing.expect(!res.conformers[1].keep.?[1] and res.conformers[1].keep.?[2]);
    try std.testing.expect(res.conformers[1].keep.?[4] and !res.conformers[1].keep.?[5]);
}

test "cartesian enumerates exact 3x2=6 combinations and prunes clashing pairs" {
    const alloc = std.testing.allocator;
    // Site 1: A (0.5) at (0,0,0), B (0.3) at (5,0,0), C (0.2) at (6,0,0)
    // Site 2: A (0.8) at (0.3,0,0) [CLASHES with Site 1 A!], B (0.2) at (10,0,0)
    const atoms = [_]DummyAtom{
        .{ .seq = 1, .name = "OG", .alt = 'A', .occ = 0.5, .x = 0.0 },
        .{ .seq = 1, .name = "OG", .alt = 'B', .occ = 0.3, .x = 5.0 },
        .{ .seq = 1, .name = "OG", .alt = 'C', .occ = 0.2, .x = 6.0 },
        .{ .seq = 2, .name = "OG", .alt = 'A', .occ = 0.8, .x = 0.3 },
        .{ .seq = 2, .name = "OG", .alt = 'B', .occ = 0.2, .x = 10.0 },
    };

    // Without clash pruning: all 6 combinations (0.40, 0.24, 0.16, 0.10, 0.06, 0.04)
    var unpruned = try enumerate(DummyAtom, alloc, &atoms, &.{}, .{ .mode = .cartesian, .max_conformers = 16, .prune_clashes = false });
    defer unpruned.deinit();
    try std.testing.expectEqual(@as(usize, 6), unpruned.conformers.len);
    try std.testing.expectApproxEqAbs(@as(f64, 0.40), unpruned.conformers[0].weight, 1e-9);

    // With clash pruning: (1A, 2A) [0.40] is pruned -> top valid is (1B, 2A) [0.24], 5 valid conformers total!
    var pruned = try enumerate(DummyAtom, alloc, &atoms, &.{}, .{ .mode = .cartesian, .max_conformers = 16, .prune_clashes = true, .altloc_clash_cutoff = 1.6 });
    defer pruned.deinit();
    try std.testing.expectEqual(@as(usize, 5), pruned.conformers.len);
    try std.testing.expectEqual(@as(usize, 1), pruned.pruned_clashes);
    try std.testing.expectApproxEqAbs(@as(f64, 0.24), pruned.conformers[0].weight, 1e-9);
    try std.testing.expectApproxEqAbs(@as(f64, 0.04), pruned.conformers[4].weight, 1e-9);
}

test "spatial hetero-overlap groups distinct overlapping ligands and handles clashing partial modification (2HHJ pattern)" {
    const alloc = std.testing.allocator;
    // Mirrors 2HHJ active site A geometry:
    // - Polymer NEP A:11 has blank ring + partial-occ alt B phosphate (0.40) at x = 0.0
    // - Ligand D:DG2 alt A (0.60) spans x = 0.15 (clashes with NEP P!) to x = 2.70 (overlaps 3PG!)
    // - Ligand E:3PG alt B (0.40) sits at x = 2.75 (overlaps DG2, 2.75 A from NEP P -> no clash with NEP P!)
    const atoms = [_]DummyAtom{
        .{ .chain = "A", .seq = 11, .comp = "NEP", .name = "CA", .alt = ' ', .occ = 1.0, .x = -5.0 },
        .{ .chain = "A", .seq = 11, .comp = "NEP", .name = "P", .alt = 'B', .occ = 0.4, .x = 0.0 },
        .{ .chain = "D", .seq = 301, .seq_is_auth = true, .comp = "DG2", .name = "O9", .alt = 'A', .occ = 0.6, .x = 0.15, .non_poly = true },
        .{ .chain = "D", .seq = 301, .seq_is_auth = true, .comp = "DG2", .name = "C7", .alt = 'A', .occ = 0.6, .x = 2.70, .non_poly = true },
        .{ .chain = "E", .seq = 302, .seq_is_auth = true, .comp = "3PG", .name = "C1", .alt = 'B', .occ = 0.4, .x = 2.75, .non_poly = true },
    };

    // 1. by_id + prune_clashes:
    //    Conformer A -> NEP CA + DG2 (NO NEP P, NO 3PG!)
    //    Conformer B -> NEP CA + NEP P + 3PG (NO DG2!)
    var by_id = try enumerate(DummyAtom, alloc, &atoms, &.{}, .{
        .mode = .by_id,
        .resolve_hetero_overlaps = true,
        .prune_clashes = true,
    });
    defer by_id.deinit();
    try std.testing.expectEqual(@as(usize, 1), by_id.hetero_overlap_groups);
    try std.testing.expectEqual(@as(usize, 2), by_id.conformers.len);

    // Conformer A: keep CA(0) & DG2(2,3); drop NEP P(1) & 3PG(4)
    try std.testing.expectEqualStrings("A", by_id.conformers[0].label);
    try std.testing.expect(by_id.conformers[0].keep.?[0]);
    try std.testing.expect(!by_id.conformers[0].keep.?[1]);
    try std.testing.expect(by_id.conformers[0].keep.?[2] and by_id.conformers[0].keep.?[3]);
    try std.testing.expect(!by_id.conformers[0].keep.?[4]);

    // Conformer B: keep CA(0), NEP P(1), 3PG(4); drop DG2(2,3)
    try std.testing.expectEqualStrings("B", by_id.conformers[1].label);
    try std.testing.expect(by_id.conformers[1].keep.?[0]);
    try std.testing.expect(by_id.conformers[1].keep.?[1]);
    try std.testing.expect(!by_id.conformers[1].keep.?[2] and !by_id.conformers[1].keep.?[3]);
    try std.testing.expect(by_id.conformers[1].keep.?[4]);

    // 2. single + prune_clashes: picks highest occ DG2 (0.6) + NEP P absent (0.6), dropping clashing 3PG & NEP P!
    var single = try enumerate(DummyAtom, alloc, &atoms, &.{}, .{
        .mode = .single,
        .resolve_hetero_overlaps = true,
        .prune_clashes = true,
    });
    defer single.deinit();
    try std.testing.expect(single.conformers[0].keep.?[2] and single.conformers[0].keep.?[3]); // DG2 kept
    try std.testing.expect(!single.conformers[0].keep.?[1]); // NEP P dropped (clashes with DG2)
    try std.testing.expect(!single.conformers[0].keep.?[4]); // 3PG dropped (overlaps DG2)
}

test "microheterogeneity normalizes shared blank backbone atom comp_id" {
    const alloc = std.testing.allocator;
    // Mirrors 1EJG residue 22: blank N labeled PRO, alt A PRO (0.6), alt B SER (0.4)
    const atoms = [_]DummyAtom{
        .{ .seq = 22, .comp = "PRO", .name = "N", .alt = ' ', .occ = 1.0, .x = 0.0 },
        .{ .seq = 22, .comp = "PRO", .name = "CA", .alt = 'A', .occ = 0.6, .x = 1.4 },
        .{ .seq = 22, .comp = "SER", .name = "CA", .alt = 'B', .occ = 0.4, .x = 1.5 },
    };

    var res = try enumerate(DummyAtom, alloc, &atoms, &.{}, .{
        .mode = .by_id,
        .normalize_microheterogeneity = true,
    });
    defer res.deinit();
    try std.testing.expectEqual(@as(usize, 1), res.microheterogeneity_sites);
    try std.testing.expectEqualStrings("PRO", res.conformers[0].comp_overrides.?[0].?);
    try std.testing.expectEqualStrings("SER", res.conformers[1].comp_overrides.?[0].?);
}

test "cartesian handles 80-site combinatorial explosion (2^80) cleanly with top-K cap" {
    const alloc = std.testing.allocator;
    var atoms: std.ArrayListUnmanaged(DummyAtom) = .empty;
    defer atoms.deinit(alloc);
    for (1..81) |s| {
        const fx: f64 = @floatFromInt(s * 10);
        try atoms.append(alloc, .{ .seq = @intCast(s), .name = "OG", .alt = 'A', .occ = 0.7, .x = fx });
        try atoms.append(alloc, .{ .seq = @intCast(s), .name = "OG", .alt = 'B', .occ = 0.3, .x = fx + 1.0 });
    }

    var res = try enumerate(DummyAtom, alloc, atoms.items, &.{}, .{ .mode = .cartesian, .max_conformers = 10 });
    defer res.deinit();

    try std.testing.expectEqual(@as(usize, 10), res.conformers.len);
    try std.testing.expectEqual(@as(usize, 80), res.altloc_site_count);
    try std.testing.expectEqual(std.math.maxInt(u64), res.total_combinations);
    try std.testing.expect(res.truncated);
    for (1..res.conformers.len) |i| {
        try std.testing.expect(res.conformers[i - 1].weight >= res.conformers[i].weight - 1e-30);
    }
}
