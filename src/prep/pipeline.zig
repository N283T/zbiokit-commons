//! Core biological assembly expansion, cleaning, covalent unit unification,
//! and sequence/missing-residue mapping pipeline for mmCIF files.
//!
//! Zero external dependencies, WASM-safe.

const std = @import("std");
const Allocator = std.mem.Allocator;

const cif_parser = @import("../io/cif_parser.zig");
const fast_parse = @import("../io/fast_parse.zig");
const element_mod = @import("../core/element.zig");
const altloc = @import("../core/altloc.zig");
const geom = @import("../geom.zig");
const spatial = @import("../spatial.zig");
const types = @import("types.zig");
const oper = @import("oper.zig");
const altloc_enum = @import("altloc_enum.zig");
const std_atoms = @import("std_atoms.zig");

pub const ExpandMode = altloc_enum.ExpandMode;

pub const Error = error{
    AssemblyNotFound,
    AssemblyTooLarge,
    NoAtoms,
    UnexpectedAltLoc,
} || cif_parser.Error || oper.Error || Allocator.Error;

pub const AssemblySelection = union(enum) {
    /// Do not expand symmetry operations; return the asymmetric unit as-is.
    asymmetric_unit,
    /// Build the first biological assembly listed in `_pdbx_struct_assembly_gen`
    /// (falls back to asymmetric unit if absent).
    first,
    /// Select the highest-priority canonical assembly by `_pdbx_struct_assembly.details`
    /// (`author_and_software_defined_assembly` > `author_defined_assembly` >
    /// `software_defined_assembly` > `complete icosahedral/point` > first).
    canonical,
    /// Build the specific assembly ID (e.g. `"1"`, `"2"`, `"6"`).
    by_id: []const u8,
};

pub const PrepOptions = struct {
    assembly: AssemblySelection = .first,
    /// AltLoc resolution policy (`core.altloc`).
    altloc_mode: altloc.AltLocMode = .auto,
    altloc_id: u8 = 'A',
    /// AltLoc conformer expansion policy for `prepareMmcifEnsemble`:
    /// `.single` (1 conformer), `.by_id` (1 per unique altloc ID with fallback),
    /// or `.cartesian` (best-first K-best residue-site product by joint occupancy).
    altloc_expand: altloc_enum.ExpandMode = .single,
    /// Maximum number of conformers emitted by `prepareMmcifEnsemble` (default 64).
    max_conformers: usize = 64,
    /// Detect spatially overlapping distinct non-polymer/branched molecules (e.g. competing
    /// partial-occupancy ligands in different `label_asym_id`s) and resolve them as one site.
    resolve_hetero_overlaps: bool = true,
    /// Heavy-atom distance cutoff (Angstrom) for grouping overlapping non-polymer molecules.
    hetero_overlap_cutoff: f64 = 1.5,
    /// Normalize shared blank-altloc backbone atoms at microheterogeneity positions
    /// (e.g. PRO/SER at the same residue number) to the selected conformer's `comp_id`.
    normalize_microheterogeneity: bool = true,
    /// Prune sterically clashing altloc/hetero combinations using `spatial.AutoGrid`.
    prune_clashes: bool = false,
    /// Heavy-atom distance cutoff (Angstrom) below which non-covalent variable choices clash.
    altloc_clash_cutoff: f64 = 1.6,
    /// Filter to a specific `pdbx_PDB_model_num` (`null` with `first_model_only = true` keeps model 1).
    model_num: ?i32 = null,
    first_model_only: bool = true,
    /// When true in `prepareMmcifEnsemble`, expand each distinct `pdbx_PDB_model_num` (e.g. NMR
    /// models 1..20) into separate `PreparedAssembly` entries in the returned ensemble.
    expand_models: bool = false,
    /// Remove water entities/residues (`HOH`, `DOD`, `WAT`).
    remove_waters: bool = false,
    /// Remove hydrogen and deuterium atoms.
    remove_hydrogens: bool = false,
    /// Remove atoms with `occupancy <= 0.0` (unobserved coordinates in X-ray structures).
    remove_zero_occupancy: bool = false,
    /// Remove common crystallization buffer/cryoprotectant molecules (retains catalytic metals).
    remove_crystallization_aids: bool = false,
    /// Convert selenomethionine (`MSE`) residue names to `MET` and `SE` atoms to `S`/`SD`.
    mse_to_met: bool = false,
    /// Normalize modified polymer residues listed in `_pdbx_struct_mod_residue` back to their
    /// standard `parent_comp_id` (stripping non-canonical modification atoms such as SEP phosphate).
    normalize_mod_residues: bool = false,
    /// Include disulfide bonds (`disulf`) when merging subunits into `covalent_unit_id`
    /// and `same_type_unit_id`. Default `false` keeps disulfide-linked chains distinct
    /// (e.g. antibody H/L chains) while still recording the disulfide in `bonds`.
    merge_disulfides: bool = false,
    /// Detect and drop duplicate symmetry-center copies of non-polymer ligands that
    /// spatially overlap another copy of the same `asym_id` within `symmetry_clash_cutoff` A.
    dedup_symmetry_ligands: bool = true,
    /// Detect and drop duplicate water molecules sitting on crystallographic symmetry axes
    /// within `symmetry_clash_cutoff` A of an already-placed water oxygen.
    dedup_symmetry_waters: bool = true,
    symmetry_clash_cutoff: f64 = 0.75,
    /// Deduplicate overlapping H/D isotope pairs within 0.3 A in the same residue
    /// (common in neutron diffraction structures when hydrogens are retained).
    dedup_deuterium: bool = true,
    /// Count non-covalent inter-subunit heavy-atom clashes (`< altloc_clash_cutoff`) in the
    /// final expanded biological assembly using `spatial.AutoGrid`.
    check_assembly_clashes: bool = false,
    /// Safety cap on expanded assembly atom count (`0` = unlimited; returns `error.AssemblyTooLarge`).
    max_atoms: usize = 0,
    /// Safety cap on expanded assembly subunit count (`0` = unlimited; returns `error.AssemblyTooLarge`).
    max_subunits: usize = 0,
};

/// Common crystallographic buffer / cryoprotectant CCD codes (never removes catalytic
/// metals like ZN, MG, CA, FE, MN, CU, CO, NI).
pub fn isCrystallizationAid(comp_id: []const u8) bool {
    const aids = [_][]const u8{
        "SO4", "PO4", "GOL", "EDO", "PEG", "PGE", "PG4", "1PE", "P6G", "MPD",
        "DMS", "ACT", "FMT", "CIT", "TRS", "EPE", "MES", "IPA", "EOH", "MOH",
        "BME", "DTT", "NO3", "ACY", "TAR", "MLA", "FLC", "UNX", "UNL",
    };
    for (aids) |a| {
        if (std.ascii.eqlIgnoreCase(comp_id, a)) return true;
    }
    return false;
}

pub fn isWaterComp(comp_id: []const u8) bool {
    return std.ascii.eqlIgnoreCase(comp_id, "HOH") or
        std.ascii.eqlIgnoreCase(comp_id, "DOD") or
        std.ascii.eqlIgnoreCase(comp_id, "WAT");
}

// ============================================================================
// Internal raw mmCIF metadata containers
// ============================================================================

const GenRow = struct {
    assembly_id: []const u8,
    oper_expression: []const u8,
    asym_id_list: []const u8,
};

const RawConn = struct {
    conn_type: types.ConnType,
    asym1: []const u8,
    comp1: []const u8,
    seq1: i32,
    atom1: []const u8,
    sym1: []const u8,
    asym2: []const u8,
    comp2: []const u8,
    seq2: i32,
    atom2: []const u8,
    sym2: []const u8,
};

const RawModRes = struct {
    asym_id: []const u8,
    seq_id: i32,
    comp_id: []const u8,
    parent_comp_id: []const u8,
    details: []const u8,
};

const ModResKey = struct {
    asym_id: []const u8,
    seq_id: i32,

    const Context = struct {
        pub fn hash(_: Context, k: ModResKey) u64 {
            var h = std.hash.Wyhash.init(0);
            h.update(k.asym_id);
            h.update(&.{0});
            h.update(std.mem.asBytes(&k.seq_id));
            return h.final();
        }
        pub fn eql(_: Context, a: ModResKey, b: ModResKey) bool {
            return a.seq_id == b.seq_id and std.mem.eql(u8, a.asym_id, b.asym_id);
        }
    };
};

const ModResMap = std.HashMapUnmanaged(ModResKey, RawModRes, ModResKey.Context, std.hash_map.default_max_load_percentage);

const AsymAtom = struct {
    base: cif_parser.AtomSite,
    elem: element_mod.Element,
    is_heavy: bool,
    is_non_polymer_like: bool,
    is_water: bool,
    alt_loc_char: u8,
    ins_code_slice: [1]u8,
    ins_code_len: u8,

    pub fn altLocSite(self: AsymAtom) altloc.Site {
        const is_auth = (self.base.seq_id == 0);
        return .{
            .model_num = if (self.base.model_num >= 0) @intCast(self.base.model_num) else null,
            .chain_id = self.base.chain_id,
            .seq = if (!is_auth) self.base.seq_id else self.base.auth_seq_id,
            .seq_is_auth = is_auth,
            .insertion_code = self.ins_code_slice[0..self.ins_code_len],
            .residue = self.base.comp_id,
            .atom_name = self.base.atom_name,
            .alt_loc = self.alt_loc_char,
            .occupancy = self.base.occupancy,
        };
    }

    pub fn altLocEnumAtom(self: AsymAtom) altloc_enum.EnumAtom {
        return .{
            .site = self.altLocSite(),
            .x = self.base.x,
            .y = self.base.y,
            .z = self.base.z,
            .is_heavy = self.is_heavy,
            .is_non_polymer_like = self.is_non_polymer_like,
            .is_water = self.is_water,
        };
    }
};

/// List available biological assembly definitions in an mmCIF buffer without building coordinates.
pub fn listAssemblies(allocator: Allocator, source: []const u8) Error![]types.AssemblyInfo {
    var out: std.ArrayList(types.AssemblyInfo) = .empty;
    errdefer out.deinit(allocator);

    if (try cif_parser.CategoryScanner.open(allocator, source, "pdbx_struct_assembly")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        const c_id = sc.colIndex("id") orelse return out.toOwnedSlice(allocator);
        const c_det = sc.colIndex("details");
        const c_olig = sc.colIndex("oligomeric_details");
        const c_cnt = sc.colIndex("oligomeric_count");
        while (try sc.nextRow()) |r| {
            const id = r.get(c_id) orelse continue;
            try out.append(allocator, .{
                .id = id,
                .details = if (c_det) |c| r.get(c) orelse "" else "",
                .oligomeric_details = if (c_olig) |c| r.get(c) orelse "" else "",
                .oligomeric_count = if (c_cnt) |c|
                    if (r.get(c)) |s| fast_parse.parseInt(u32, s) catch null else null
                else
                    null,
            });
        }
    }
    return out.toOwnedSlice(allocator);
}

/// Prepare a single biological assembly (or asymmetric unit) from an mmCIF text buffer.
/// All returned slices are owned by the returned `PreparedAssembly`'s arena (independent
/// of `source` once returned, so callers can safely free `source`).
pub fn prepareMmcif(allocator: Allocator, source: []const u8, opts: PrepOptions) Error!types.PreparedAssembly {
    var single_opts = opts;
    single_opts.altloc_expand = .single;
    single_opts.expand_models = false;
    const ens = try prepareMmcifEnsemble(allocator, source, single_opts);
    // Transfer ownership of conformers[0] and free only the 1-element wrapper slice.
    const out = ens.conformers[0];
    allocator.free(ens.conformers);
    return out;
}

/// Prepare an ensemble of conformers (and/or NMR models) for a biological assembly.
/// Parses the mmCIF file once, enumerates conformers via `opts.altloc_expand` (`.single`,
/// `.by_id`, or `.cartesian`) and optional `opts.expand_models`, and expands each into a
/// self-contained `PreparedAssembly`.
pub fn prepareMmcifEnsemble(allocator: Allocator, source: []const u8, opts: PrepOptions) Error!types.PreparedEnsemble {
    var meta_arena = std.heap.ArenaAllocator.init(allocator);
    defer meta_arena.deinit();
    const ma = meta_arena.allocator();

    // 1. Entry ID & assembly metadata (parsed once across all conformers/models)
    const entry_id = try parseEntryId(allocator, ma, source);
    const exp_method = try parseExpMethod(allocator, ma, source);
    const resolution = try parseResolution(allocator, source);
    const entities = try parseEntities(allocator, ma, source);
    const asym_to_entity = try parseAsymToEntity(allocator, ma, source, entities);
    const opers = try parseOpers(allocator, ma, source);
    const gen_rows = try parseAssemblyGen(allocator, ma, source);
    const asm_infos = try listAssemblies(allocator, source);
    defer allocator.free(asm_infos);
    const raw_conns = try parseStructConn(allocator, ma, source);
    const raw_mods = try parseModResidues(allocator, ma, source);
    const bird_map = try parseBirdMolecules(allocator, ma, source);

    var mod_map: ModResMap = .empty;
    defer mod_map.deinit(allocator);
    for (raw_mods) |rm| {
        try mod_map.put(allocator, .{ .asym_id = rm.asym_id, .seq_id = rm.seq_id }, rm);
    }

    // 2. Parse `_atom_site` via SIMD fast parser.
    const parse_all_models = opts.expand_models or (opts.model_num == null and !opts.first_model_only);
    var raw_atoms = try cif_parser.parseAtomSites(allocator, source, .{
        .model_num = if (opts.expand_models) null else opts.model_num,
        .first_model_only = !parse_all_models and opts.model_num == null and opts.first_model_only,
        .include_hetatm = true,
        .prefer_auth = false,
    });
    defer raw_atoms.deinit();

    // 3. Resolve target assembly ID before expanding conformers/models.
    const target_asm_id: []const u8 = switch (opts.assembly) {
        .asymmetric_unit => "asymmetric_unit",
        .first => if (gen_rows.len > 0) gen_rows[0].assembly_id else "asymmetric_unit",
        .canonical => selectCanonicalAssembly(gen_rows, asm_infos),
        .by_id => |want| blk: {
            var found = false;
            for (gen_rows) |gr| {
                if (std.mem.eql(u8, gr.assembly_id, want)) {
                    found = true;
                    break;
                }
            }
            if (!found) return error.AssemblyNotFound;
            break :blk want;
        },
    };

    var asm_details: []const u8 = "";
    for (asm_infos) |info| {
        if (std.mem.eql(u8, info.id, target_asm_id)) {
            asm_details = info.details;
            break;
        }
    }

    // Build covalent asym_id pair list from `_struct_conn` (`covale`/`disulf`) so
    // spatial hetero-overlap & clash pruning never treat real covalent bonds as clashes.
    var cov_pairs: std.ArrayList(altloc_enum.CovalentPair) = .empty;
    defer cov_pairs.deinit(allocator);
    for (raw_conns) |rc| {
        if (rc.conn_type == .covale or rc.conn_type == .disulf) {
            if (!std.mem.eql(u8, rc.asym1, rc.asym2)) {
                try cov_pairs.append(allocator, .{ .asym1 = rc.asym1, .asym2 = rc.asym2 });
            }
        }
    }

    // Discover distinct model numbers when `expand_models` is enabled.
    var model_nums: std.ArrayList(i32) = .empty;
    defer model_nums.deinit(allocator);
    if (opts.expand_models) {
        for (raw_atoms.atoms) |a| {
            var seen = false;
            for (model_nums.items) |m| {
                if (m == a.model_num) {
                    seen = true;
                    break;
                }
            }
            if (!seen) try model_nums.append(allocator, a.model_num);
        }
        if (model_nums.items.len == 0) return error.NoAtoms;
    } else {
        try model_nums.append(allocator, -1); // sentinel: keep all parsed atoms together
    }

    const multi_model_input = opts.expand_models and model_nums.items.len > 1;
    const max_total_confs: usize = if (opts.max_conformers == 0)
        (if (opts.altloc_expand == .cartesian) 64 else std.math.maxInt(usize))
    else
        opts.max_conformers;

    var conformers: std.ArrayList(types.PreparedAssembly) = .empty;
    errdefer {
        for (conformers.items) |*c| c.deinit();
        conformers.deinit(allocator);
    }

    var total_altloc_sites: usize = 0;
    var total_microhet_sites: usize = 0;
    var total_hetero_groups: usize = 0;
    var total_pruned_clashes: usize = 0;
    var total_combinations: u64 = 0;
    var any_truncated = false;

    for (model_nums.items) |m_filter| {
        const budget_exhausted = multi_model_input and conformers.items.len >= max_total_confs;

        var asym_atoms: std.ArrayList(AsymAtom) = .empty;
        defer asym_atoms.deinit(allocator);
        var removed_zero_occ: usize = 0;

        for (raw_atoms.atoms) |a_in| {
            if (m_filter >= 0 and a_in.model_num != m_filter) continue;
            var a = a_in;
            const elem = if (a.type_symbol.len > 0) element_mod.fromSymbol(a.type_symbol) else element_mod.Element.X;
            if (opts.remove_hydrogens and (elem == .H or isDeuterium(a.type_symbol))) continue;
            if (opts.remove_zero_occupancy and a.occupancy <= 0.0) {
                removed_zero_occ += 1;
                continue;
            }
            if (opts.remove_waters and isWaterComp(a.comp_id)) continue;
            if (opts.remove_crystallization_aids and isCrystallizationAid(a.comp_id)) continue;

            var final_elem = elem;
            if ((opts.mse_to_met or opts.normalize_mod_residues) and std.ascii.eqlIgnoreCase(a.comp_id, "MSE")) {
                a.comp_id = "MET";
                a.is_hetatm = false;
                if (final_elem == .Se or std.ascii.eqlIgnoreCase(a.atom_name, "SE")) {
                    final_elem = .S;
                    a.type_symbol = "S";
                    a.atom_name = "SD";
                }
            } else if (opts.normalize_mod_residues and a.seq_id != 0) {
                if (mod_map.get(.{ .asym_id = a.chain_id, .seq_id = a.seq_id })) |rm| {
                    if (rm.parent_comp_id.len > 0 and
                        !std.ascii.eqlIgnoreCase(rm.parent_comp_id, a.comp_id) and
                        std_atoms.isStandardParent(rm.parent_comp_id))
                    {
                        const is_h_atom = (final_elem == .H or isDeuterium(a.type_symbol));
                        if (!is_h_atom and !std_atoms.isCanonicalHeavyAtom(rm.parent_comp_id, a.atom_name)) {
                            continue;
                        }
                        a.comp_id = rm.parent_comp_id;
                        a.is_hetatm = false;
                    }
                }
            }

            const is_h = (final_elem == .H or isDeuterium(a.type_symbol));
            const ent_type: types.EntityType = if (asym_to_entity.get(a.chain_id)) |ei|
                entities[ei].entity_type
            else if (isWaterComp(a.comp_id))
                .water
            else if (a.is_hetatm)
                .non_polymer
            else
                .polymer;
            const is_wat = (ent_type == .water or isWaterComp(a.comp_id));
            const is_non_poly = (ent_type == .non_polymer or ent_type == .branched) and !is_wat;

            const alt_ch: u8 = if (a.alt_id == 0) ' ' else a.alt_id;
            var ic_arr = [1]u8{0};
            var ic_len: u8 = 0;
            if (a.ins_code != 0) {
                ic_arr[0] = a.ins_code;
                ic_len = 1;
            }
            try asym_atoms.append(allocator, .{
                .base = a,
                .elem = final_elem,
                .is_heavy = !is_h,
                .is_non_polymer_like = is_non_poly,
                .is_water = is_wat,
                .alt_loc_char = alt_ch,
                .ins_code_slice = ic_arr,
                .ins_code_len = ic_len,
            });
        }

        if (asym_atoms.items.len == 0) continue;

        const remaining_budget: usize = if (budget_exhausted)
            0
        else if (multi_model_input)
            (if (max_total_confs == std.math.maxInt(usize)) 0 else max_total_confs - conformers.items.len)
        else
            opts.max_conformers;

        var enum_res = try altloc_enum.enumerate(AsymAtom, allocator, asym_atoms.items, cov_pairs.items, .{
            .mode = opts.altloc_expand,
            .altloc_mode = opts.altloc_mode,
            .altloc_id = opts.altloc_id,
            .max_conformers = remaining_budget,
            .resolve_hetero_overlaps = opts.resolve_hetero_overlaps,
            .hetero_overlap_cutoff = opts.hetero_overlap_cutoff,
            .normalize_microheterogeneity = opts.normalize_microheterogeneity,
            .prune_clashes = opts.prune_clashes,
            .altloc_clash_cutoff = opts.altloc_clash_cutoff,
            .count_only = budget_exhausted,
        });
        defer enum_res.deinit();

        total_altloc_sites = @max(total_altloc_sites, enum_res.altloc_site_count);
        total_microhet_sites = @max(total_microhet_sites, enum_res.microheterogeneity_sites);
        total_hetero_groups = @max(total_hetero_groups, enum_res.hetero_overlap_groups);
        total_pruned_clashes += enum_res.pruned_clashes;
        total_combinations = total_combinations +| enum_res.total_combinations;
        if (enum_res.truncated or budget_exhausted) any_truncated = true;

        for (enum_res.conformers) |cm| {
            var lbl_buf: [64]u8 = undefined;
            const conf_lbl: []const u8 = if (multi_model_input) blk: {
                if (opts.altloc_expand == .single or std.mem.eql(u8, cm.label, "default")) {
                    break :blk std.fmt.bufPrint(&lbl_buf, "model{d}", .{m_filter}) catch cm.label;
                }
                break :blk std.fmt.bufPrint(&lbl_buf, "m{d}_{s}", .{ m_filter, cm.label }) catch cm.label;
            } else cm.label;

            const built = try buildConformerAssembly(
                allocator,
                entry_id,
                exp_method,
                resolution,
                target_asm_id,
                asm_details,
                entities,
                &asym_to_entity,
                opers,
                gen_rows,
                raw_conns,
                raw_mods,
                &mod_map,
                &bird_map,
                asym_atoms.items,
                cm.keep,
                cm.comp_overrides,
                conf_lbl,
                cm.weight,
                @intCast(conformers.items.len + 1),
                removed_zero_occ,
                opts,
            );
            try conformers.append(allocator, built);
        }
    }

    if (conformers.items.len == 0) return error.NoAtoms;

    return .{
        .allocator = allocator,
        .conformers = try conformers.toOwnedSlice(allocator),
        .altloc_site_count = total_altloc_sites,
        .microheterogeneity_sites = total_microhet_sites,
        .hetero_overlap_groups = total_hetero_groups,
        .pruned_clashes = total_pruned_clashes,
        .total_combinations = if (total_combinations == 0) 1 else total_combinations,
        .truncated = any_truncated,
    };
}

fn selectCanonicalAssembly(gen_rows: []const GenRow, asm_infos: []const types.AssemblyInfo) []const u8 {
    if (gen_rows.len == 0) return "asymmetric_unit";
    var best_id: []const u8 = gen_rows[0].assembly_id;
    var best_score: i32 = -1;

    for (asm_infos) |info| {
        // Verify this assembly ID actually has rows in `_pdbx_struct_assembly_gen`.
        var has_gen = false;
        for (gen_rows) |gr| {
            if (std.mem.eql(u8, gr.assembly_id, info.id)) {
                has_gen = true;
                break;
            }
        }
        if (!has_gen) continue;

        const score: i32 = if (std.ascii.eqlIgnoreCase(info.details, "author_and_software_defined_assembly"))
            4
        else if (std.ascii.eqlIgnoreCase(info.details, "author_defined_assembly"))
            3
        else if (std.ascii.eqlIgnoreCase(info.details, "software_defined_assembly"))
            2
        else if (std.ascii.startsWithIgnoreCase(info.details, "complete "))
            1
        else
            0;

        if (score > best_score) {
            best_score = score;
            best_id = info.id;
        }
    }
    return best_id;
}

fn cloneEntities(aa: Allocator, src: []const types.Entity) Allocator.Error![]types.Entity {
    const out = try aa.alloc(types.Entity, src.len);
    for (src, out) |e, *dst| {
        const seq_copy = try aa.alloc(types.SeqMonomer, e.sequence.len);
        for (e.sequence, seq_copy) |m, *md| {
            md.* = .{
                .num = m.num,
                .comp_id = try aa.dupe(u8, m.comp_id),
                .hetero = m.hetero,
            };
        }
        dst.* = .{
            .id = try aa.dupe(u8, e.id),
            .entity_type = e.entity_type,
            .polymer_type = e.polymer_type,
            .description = try aa.dupe(u8, e.description),
            .sequence = seq_copy,
        };
    }
    return out;
}

fn buildConformerAssembly(
    allocator: Allocator,
    entry_id: []const u8,
    exp_method: []const u8,
    resolution: ?f64,
    target_asm_id: []const u8,
    asm_details: []const u8,
    meta_entities: []const types.Entity,
    asym_to_entity: *const std.StringHashMapUnmanaged(u32),
    opers: []const types.OperDef,
    gen_rows: []const GenRow,
    raw_conns: []const RawConn,
    raw_mods: []const RawModRes,
    mod_map: *const ModResMap,
    bird_map: *const std.StringHashMapUnmanaged([]const u8),
    asym_atoms: []const AsymAtom,
    keep_alt: ?[]const bool,
    comp_overrides: ?[]const ?[]const u8,
    conformer_label: []const u8,
    conformer_weight: f64,
    model_num: u32,
    removed_zero_occ_atoms: usize,
    opts: PrepOptions,
) Error!types.PreparedAssembly {
    var arena = std.heap.ArenaAllocator.init(allocator);
    errdefer arena.deinit();
    const aa = arena.allocator();

    const entities = try cloneEntities(aa, meta_entities);

    // Group surviving asymmetric-unit atoms by `label_asym_id` preserving appearance order.
    var asym_order: std.ArrayList([]const u8) = .empty;
    defer asym_order.deinit(allocator);
    var asym_groups: std.StringHashMapUnmanaged(std.ArrayList(AsymAtom)) = .empty;
    defer {
        var it = asym_groups.valueIterator();
        while (it.next()) |lst| lst.deinit(allocator);
        asym_groups.deinit(allocator);
    }

    for (asym_atoms, 0..) |at_in, i| {
        if (keep_alt) |k| if (!k[i]) continue;
        var at = at_in;
        if (comp_overrides) |co| {
            if (co[i]) |new_comp| at.base.comp_id = new_comp;
        }
        const gop = try asym_groups.getOrPut(allocator, at.base.chain_id);
        if (!gop.found_existing) {
            gop.value_ptr.* = .empty;
            try asym_order.append(allocator, at.base.chain_id);
        }
        try gop.value_ptr.append(allocator, at);
    }

    // Deduplicate overlapping H/D isotope pairs (0.3 A) in neutron diffraction structures.
    var removed_hd_duplicates: usize = 0;
    if (!opts.remove_hydrogens and opts.dedup_deuterium) {
        var it = asym_groups.valueIterator();
        while (it.next()) |lst| {
            removed_hd_duplicates += try dedupDeuteriumInGroup(allocator, lst);
        }
    }

    const InstanceSpec = struct {
        asym_id: []const u8,
        oper_key: []const u8,
        oper_name: []const u8,
        transform: types.Mat4x3,
    };
    var instances: std.ArrayList(InstanceSpec) = .empty;
    defer instances.deinit(allocator);

    if (std.mem.eql(u8, target_asm_id, "asymmetric_unit")) {
        for (asym_order.items) |aid| {
            try instances.append(allocator, .{
                .asym_id = aid,
                .oper_key = "1",
                .oper_name = "1_555",
                .transform = types.Mat4x3.identity,
            });
        }
    } else {
        for (gen_rows) |gr| {
            if (!std.mem.eql(u8, gr.assembly_id, target_asm_id)) continue;
            const expanded = try oper.expandExpression(aa, gr.oper_expression, opers);
            var asym_it = std.mem.splitScalar(u8, gr.asym_id_list, ',');
            while (asym_it.next()) |raw_aid| {
                const aid = std.mem.trim(u8, raw_aid, " \t");
                if (aid.len == 0) continue;
                if (!asym_groups.contains(aid)) continue;
                for (expanded) |eop| {
                    try instances.append(allocator, .{
                        .asym_id = aid,
                        .oper_key = eop.key,
                        .oper_name = eop.oper_name,
                        .transform = eop.transform,
                    });
                }
            }
        }
    }

    // Giant-assembly safety guards BEFORE allocating expanded coordinates.
    if (opts.max_subunits > 0 and instances.items.len > opts.max_subunits) {
        return error.AssemblyTooLarge;
    }
    if (opts.max_atoms > 0) {
        var est_atoms: usize = 0;
        for (instances.items) |inst| {
            if (asym_groups.get(inst.asym_id)) |lst| est_atoms += lst.items.len;
            if (est_atoms > opts.max_atoms) return error.AssemblyTooLarge;
        }
    }

    // Expand coordinates into Subunits & PreparedAtoms (with symmetry-center ligand & water dedup).
    var subunits: std.ArrayList(types.Subunit) = .empty;
    var atoms_out: std.ArrayList(types.PreparedAtom) = .empty;
    var asym_copy_counts: std.StringHashMapUnmanaged(u32) = .empty;
    defer asym_copy_counts.deinit(allocator);

    var placed_water_oxygens: std.ArrayList([3]f64) = .empty;
    defer placed_water_oxygens.deinit(allocator);

    var removed_sym_clashes: usize = 0;
    var removed_sym_waters: usize = 0;

    for (instances.items) |inst| {
        const src_atoms = asym_groups.get(inst.asym_id) orelse continue;
        if (src_atoms.items.len == 0) continue;

        const ent_idx: ?u32 = asym_to_entity.get(inst.asym_id);
        const ent_type: types.EntityType = if (ent_idx) |ei|
            entities[ei].entity_type
        else if (isWaterComp(src_atoms.items[0].base.comp_id))
            .water
        else if (src_atoms.items[0].base.is_hetatm)
            .non_polymer
        else
            .polymer;
        const poly_type: types.PolymerType = if (ent_idx) |ei| entities[ei].polymer_type else .none;

        if (opts.dedup_symmetry_ligands and (ent_type == .non_polymer or ent_type == .branched)) {
            if (overlapsPreviousCopy(subunits.items, atoms_out.items, inst.asym_id, src_atoms.items, inst.transform, opts.symmetry_clash_cutoff)) {
                removed_sym_clashes += 1;
                continue;
            }
        }

        const gop = try asym_copy_counts.getOrPut(allocator, inst.asym_id);
        const copy_num: u32 = if (gop.found_existing) blk: {
            gop.value_ptr.* += 1;
            break :blk gop.value_ptr.*;
        } else blk: {
            gop.value_ptr.* = 1;
            break :blk 1;
        };

        const sub_id: u32 = @intCast(subunits.items.len);
        const label = if (copy_num == 1)
            try aa.dupe(u8, inst.asym_id)
        else
            try std.fmt.allocPrint(aa, "{s}_{d}", .{ inst.asym_id, copy_num });

        const atom_start = atoms_out.items.len;
        const auth_asym = try aa.dupe(u8, src_atoms.items[0].base.auth_chain_id);

        if (ent_type == .water and opts.dedup_symmetry_waters and placed_water_oxygens.items.len > 0) {
            // Per-water-residue symmetry-axis deduplication via `spatial.AutoGrid`.
            const cutoff_sq = opts.symmetry_clash_cutoff * opts.symmetry_clash_cutoff;
            var maybe_grid = try spatial.AutoGrid.init(allocator, placed_water_oxygens.items, opts.symmetry_clash_cutoff);
            defer if (maybe_grid) |*g| g.deinit(allocator);

            var wi: usize = 0;
            while (wi < src_atoms.items.len) {
                const res_auth = src_atoms.items[wi].base.auth_seq_id;
                const w_start = wi;
                while (wi < src_atoms.items.len and src_atoms.items[wi].base.auth_seq_id == res_auth) : (wi += 1) {}
                const group = src_atoms.items[w_start..wi];

                // Locate representative heavy atom (oxygen) for this water molecule.
                var rep = group[0];
                for (group) |ga| {
                    if (ga.is_heavy) {
                        rep = ga;
                        break;
                    }
                }
                const wp = inst.transform.apply(.{ .x = rep.base.x, .y = rep.base.y, .z = rep.base.z });
                const pt = [3]f64{ wp.x, wp.y, wp.z };

                var dup = false;
                if (maybe_grid) |*g| {
                    if (g.neighbors(pt)) |*it_val| {
                        var it = it_val.*;
                        while (it.next()) |pi| {
                            const prev = placed_water_oxygens.items[pi];
                            const dx = pt[0] - prev[0];
                            const dy = pt[1] - prev[1];
                            const dz = pt[2] - prev[2];
                            if (dx * dx + dy * dy + dz * dz <= cutoff_sq) {
                                dup = true;
                                break;
                            }
                        }
                    }
                } else {
                    for (placed_water_oxygens.items) |prev| {
                        const dx = pt[0] - prev[0];
                        const dy = pt[1] - prev[1];
                        const dz = pt[2] - prev[2];
                        if (dx * dx + dy * dy + dz * dz <= cutoff_sq) {
                            dup = true;
                            break;
                        }
                    }
                }
                if (dup) {
                    removed_sym_waters += 1;
                    continue;
                }

                try placed_water_oxygens.append(allocator, pt);
                try atoms_out.ensureUnusedCapacity(aa, group.len);
                for (group) |sa| {
                    const p = inst.transform.apply(.{ .x = sa.base.x, .y = sa.base.y, .z = sa.base.z });
                    atoms_out.appendAssumeCapacity(.{
                        .x = p.x,
                        .y = p.y,
                        .z = p.z,
                        .occupancy = sa.base.occupancy,
                        .b_factor = sa.base.b_factor,
                        .serial = @intCast(atoms_out.items.len + 1),
                        .is_hetatm = sa.base.is_hetatm,
                        .element = sa.elem,
                        .type_symbol = try aa.dupe(u8, sa.base.type_symbol),
                        .atom_name = try aa.dupe(u8, sa.base.atom_name),
                        .comp_id = try aa.dupe(u8, sa.base.comp_id),
                        .seq_id = sa.base.seq_id,
                        .auth_seq_id = sa.base.auth_seq_id,
                        .ins_code = sa.base.ins_code,
                        .alt_id = sa.base.alt_id,
                        .subunit_id = sub_id,
                        .same_type_unit_id = sub_id,
                        .covalent_unit_id = sub_id,
                    });
                }
            }
            if (atoms_out.items.len == atom_start) continue;
        } else {
            try atoms_out.ensureUnusedCapacity(aa, src_atoms.items.len);
            for (src_atoms.items) |sa| {
                const p = inst.transform.apply(.{ .x = sa.base.x, .y = sa.base.y, .z = sa.base.z });
                if (ent_type == .water and opts.dedup_symmetry_waters and sa.is_heavy) {
                    try placed_water_oxygens.append(allocator, .{ p.x, p.y, p.z });
                }
                atoms_out.appendAssumeCapacity(.{
                    .x = p.x,
                    .y = p.y,
                    .z = p.z,
                    .occupancy = sa.base.occupancy,
                    .b_factor = sa.base.b_factor,
                    .serial = @intCast(atoms_out.items.len + 1),
                    .is_hetatm = sa.base.is_hetatm,
                    .element = sa.elem,
                    .type_symbol = try aa.dupe(u8, sa.base.type_symbol),
                    .atom_name = try aa.dupe(u8, sa.base.atom_name),
                    .comp_id = try aa.dupe(u8, sa.base.comp_id),
                    .seq_id = sa.base.seq_id,
                    .auth_seq_id = sa.base.auth_seq_id,
                    .ins_code = sa.base.ins_code,
                    .alt_id = sa.base.alt_id,
                    .subunit_id = sub_id,
                    .same_type_unit_id = sub_id,
                    .covalent_unit_id = sub_id,
                });
            }
        }

        const prd = if (bird_map.get(inst.asym_id)) |pid| try aa.dupe(u8, pid) else "";

        try subunits.append(aa, .{
            .id = sub_id,
            .label = label,
            .asym_id = try aa.dupe(u8, inst.asym_id),
            .auth_asym_id = auth_asym,
            .entity_idx = ent_idx,
            .entity_type = ent_type,
            .polymer_type = poly_type,
            .oper_key = try aa.dupe(u8, inst.oper_key),
            .oper_name = try aa.dupe(u8, inst.oper_name),
            .transform = inst.transform,
            .atom_start = atom_start,
            .atom_len = atoms_out.items.len - atom_start,
            .prd_id = prd,
        });
    }

    if (atoms_out.items.len == 0) return error.NoAtoms;

    // Map `_struct_conn` bonds into expanded assembly subunits (same-oper + cross-symmetry).
    const bonds = try buildAssemblyBonds(allocator, aa, subunits.items, atoms_out.items, raw_conns);

    // Annotate cyclic / macrocyclic intra-chain covalent bonds per subunit
    // (require |seq_a - seq_b| > 1 so linear modified-residue peptide linkages
    // like `SEP 19 - ALA 20` in `_struct_conn` are not falsely flagged as cyclic).
    for (bonds) |b| {
        if (b.subunit_a == b.subunit_b and b.conn_type == .covale and b.seq_a != 0 and b.seq_b != 0) {
            const diff = @abs(@as(i64, b.seq_a) - @as(i64, b.seq_b));
            if (diff > 1) {
                subunits.items[b.subunit_a].intrachain_covale_count += 1;
                subunits.items[b.subunit_a].is_cyclic = true;
            }
        }
    }

    // Compute Union-Find connected components: `same_type_unit_id` and `covalent_unit_id`.
    const comp_counts = try assignCovalentUnits(allocator, subunits.items, atoms_out.items, bonds, opts.merge_disulfides);

    // Map `_pdbx_struct_mod_residue` onto expanded subunits.
    var mod_list: std.ArrayList(types.ModResidue) = .empty;
    for (subunits.items) |sub| {
        for (raw_mods) |rm| {
            if (!std.mem.eql(u8, sub.asym_id, rm.asym_id)) continue;
            try mod_list.append(aa, .{
                .subunit_id = sub.id,
                .asym_id = sub.label,
                .seq_id = rm.seq_id,
                .comp_id = try aa.dupe(u8, rm.comp_id),
                .parent_comp_id = try aa.dupe(u8, rm.parent_comp_id),
                .details = try aa.dupe(u8, rm.details),
            });
        }
    }

    // Build per-polymer `SequenceMap` (resolved slots + explicit `MissingSpan` gaps + parent_comp_id).
    const seq_maps = try buildSequenceMaps(allocator, aa, entities, subunits.items, atoms_out.items, mod_map);

    // Compute structure quality metrics (zero-occ, CA-only trace, UNK/UNL residue count).
    var zero_occ_atoms: usize = 0;
    var poly_heavy_total: usize = 0;
    var poly_non_trace_heavy: usize = 0;
    var unk_residue_count: usize = 0;
    for (subunits.items) |sub| {
        const sub_atoms = atoms_out.items[sub.atom_start .. sub.atom_start + sub.atom_len];
        var last_unk_seq: ?i32 = null;
        var last_unk_auth: ?i32 = null;
        for (sub_atoms) |at| {
            if (at.occupancy <= 0.0) zero_occ_atoms += 1;
            const is_heavy = at.element != .H and !isDeuterium(at.type_symbol);
            if (sub.entity_type == .polymer and is_heavy) {
                poly_heavy_total += 1;
                if (!std.ascii.eqlIgnoreCase(at.atom_name, "CA") and !std.ascii.eqlIgnoreCase(at.atom_name, "P")) {
                    poly_non_trace_heavy += 1;
                }
            }
            if (std.ascii.eqlIgnoreCase(at.comp_id, "UNK") or std.ascii.eqlIgnoreCase(at.comp_id, "UNL")) {
                if (last_unk_seq != at.seq_id or last_unk_auth != at.auth_seq_id) {
                    unk_residue_count += 1;
                    last_unk_seq = at.seq_id;
                    last_unk_auth = at.auth_seq_id;
                }
            }
        }
    }
    const is_ca_only = (poly_heavy_total > 0 and poly_non_trace_heavy == 0);

    const assembly_clash_count: usize = if (opts.check_assembly_clashes)
        try countAssemblyClashes(allocator, subunits.items, atoms_out.items, opts.altloc_clash_cutoff)
    else
        0;

    // Allocate all remaining arena strings BEFORE moving `arena` by value into the return struct
    // (evaluating `aa.dupe` after `.arena = arena` in a struct literal would grow a new arena
    // buffer on the local `arena` that the copied `.arena` would never free!).
    const out_entry_id = try aa.dupe(u8, entry_id);
    const out_exp_method = try aa.dupe(u8, exp_method);
    const out_assembly_id = try aa.dupe(u8, target_asm_id);
    const out_assembly_details = try aa.dupe(u8, asm_details);
    const out_conformer_label = try aa.dupe(u8, conformer_label);

    return .{
        .arena = arena,
        .entry_id = out_entry_id,
        .exp_method = out_exp_method,
        .resolution = resolution,
        .assembly_id = out_assembly_id,
        .assembly_details = out_assembly_details,
        .conformer_label = out_conformer_label,
        .conformer_weight = conformer_weight,
        .model_num = model_num,
        .entities = entities,
        .subunits = subunits.items,
        .atoms = atoms_out.items,
        .bonds = bonds,
        .mod_residues = mod_list.items,
        .sequence_maps = seq_maps,
        .same_type_unit_count = comp_counts.same_type,
        .covalent_unit_count = comp_counts.covalent,
        .removed_symmetry_clashes = removed_sym_clashes,
        .removed_symmetry_waters = removed_sym_waters,
        .removed_zero_occ_atoms = removed_zero_occ_atoms,
        .removed_hd_duplicates = removed_hd_duplicates,
        .zero_occ_atoms = zero_occ_atoms,
        .assembly_clash_count = assembly_clash_count,
        .is_ca_only = is_ca_only,
        .unk_residue_count = unk_residue_count,
    };
}

// ============================================================================
// Helper: Symmetry-center ligand overlap check
// ============================================================================

fn overlapsPreviousCopy(
    existing_subunits: []const types.Subunit,
    existing_atoms: []const types.PreparedAtom,
    asym_id: []const u8,
    cand_atoms: []const AsymAtom,
    cand_tf: types.Mat4x3,
    cutoff: f64,
) bool {
    const cutoff_sq = cutoff * cutoff;
    for (existing_subunits) |sub| {
        if (!std.mem.eql(u8, sub.asym_id, asym_id)) continue;
        const prev = existing_atoms[sub.atom_start .. sub.atom_start + sub.atom_len];
        if (prev.len == 0) continue;

        // Fast centroid check first: if centroids are well separated, check atom overlap only if close.
        var matches: usize = 0;
        for (cand_atoms) |ca| {
            const p = cand_tf.apply(.{ .x = ca.base.x, .y = ca.base.y, .z = ca.base.z });
            for (prev) |pa| {
                const dx = p.x - pa.x;
                const dy = p.y - pa.y;
                const dz = p.z - pa.z;
                if (dx * dx + dy * dy + dz * dz <= cutoff_sq) {
                    matches += 1;
                    break;
                }
            }
        }
        if (matches * 2 >= cand_atoms.len) return true;
    }
    return false;
}

// ============================================================================
// Helper: Map `_struct_conn` bonds onto expanded assembly subunits
// ============================================================================

fn findAtomInSubunit(
    atoms: []const types.PreparedAtom,
    sub: types.Subunit,
    comp_id: []const u8,
    seq_id: i32,
    atom_name: []const u8,
) ?usize {
    const slice = atoms[sub.atom_start .. sub.atom_start + sub.atom_len];
    for (slice, 0..) |a, i| {
        if (a.seq_id == seq_id and
            std.ascii.eqlIgnoreCase(a.atom_name, atom_name) and
            (comp_id.len == 0 or std.ascii.eqlIgnoreCase(a.comp_id, comp_id)))
        {
            return sub.atom_start + i;
        }
    }
    // Fallback when modified residue normalization renamed `comp_id` (e.g. SEP -> SER / MSE -> MET)
    // while `_struct_conn` still references the original modified residue name.
    if (seq_id != 0) {
        for (slice, 0..) |a, i| {
            if (a.seq_id == seq_id and std.ascii.eqlIgnoreCase(a.atom_name, atom_name)) {
                return sub.atom_start + i;
            }
        }
    }
    // Fallback for non-polymers whose `label_seq_id` is `.` (0) and `auth_seq_id` varies.
    if (seq_id == 0) {
        for (slice, 0..) |a, i| {
            if (std.ascii.eqlIgnoreCase(a.atom_name, atom_name) and
                (comp_id.len == 0 or std.ascii.eqlIgnoreCase(a.comp_id, comp_id)))
            {
                return sub.atom_start + i;
            }
        }
    }
    return null;
}

fn buildAssemblyBonds(
    scratch: Allocator,
    aa: Allocator,
    subunits: []const types.Subunit,
    atoms: []const types.PreparedAtom,
    raw_conns: []const RawConn,
) Allocator.Error![]types.AssemblyBond {
    var out: std.ArrayList(types.AssemblyBond) = .empty;
    if (raw_conns.len == 0 or subunits.len == 0) return out.items;

    // Index subunits by `asym_id` for fast lookup.
    var by_asym: std.StringHashMapUnmanaged(std.ArrayList(u32)) = .empty;
    defer {
        var it = by_asym.valueIterator();
        while (it.next()) |l| l.deinit(scratch);
        by_asym.deinit(scratch);
    }
    for (subunits) |sub| {
        const gop = try by_asym.getOrPut(scratch, sub.asym_id);
        if (!gop.found_existing) gop.value_ptr.* = .empty;
        try gop.value_ptr.append(scratch, sub.id);
    }

    for (raw_conns) |rc| {
        const list1 = by_asym.get(rc.asym1) orelse continue;
        const list2 = by_asym.get(rc.asym2) orelse continue;

        const same_sym = std.mem.eql(u8, rc.sym1, rc.sym2);

        if (same_sym) {
            // Link pairs sharing the same symmetry operation key.
            for (list1.items) |sid1| {
                const sub1 = subunits[sid1];
                for (list2.items) |sid2| {
                    const sub2 = subunits[sid2];
                    if (!std.mem.eql(u8, sub1.oper_key, sub2.oper_key)) continue;
                    const idx_a = findAtomInSubunit(atoms, sub1, rc.comp1, rc.seq1, rc.atom1);
                    const idx_b = findAtomInSubunit(atoms, sub2, rc.comp2, rc.seq2, rc.atom2);
                    try out.append(aa, .{
                        .conn_type = rc.conn_type,
                        .subunit_a = sid1,
                        .atom_a = idx_a,
                        .comp_a = try aa.dupe(u8, rc.comp1),
                        .seq_a = rc.seq1,
                        .atom_name_a = try aa.dupe(u8, rc.atom1),
                        .subunit_b = sid2,
                        .atom_b = idx_b,
                        .comp_b = try aa.dupe(u8, rc.comp2),
                        .seq_b = rc.seq2,
                        .atom_name_b = try aa.dupe(u8, rc.atom2),
                        .cross_symmetry = false,
                    });
                }
            }
        } else {
            // Cross-symmetry bond (e.g. ptnr1_symmetry="1_555", ptnr2_symmetry="4_555").
            // Match across distinct symmetry copies whose bond distance is physically plausible (<= 3.8 A).
            const max_dist_sq: f64 = 3.8 * 3.8;
            for (list1.items) |sid1| {
                const sub1 = subunits[sid1];
                const idx_a = findAtomInSubunit(atoms, sub1, rc.comp1, rc.seq1, rc.atom1) orelse continue;
                const pa = atoms[idx_a];
                for (list2.items) |sid2| {
                    if (sid1 == sid2) continue;
                    const sub2 = subunits[sid2];
                    const idx_b = findAtomInSubunit(atoms, sub2, rc.comp2, rc.seq2, rc.atom2) orelse continue;
                    const pb = atoms[idx_b];
                    const dx = pa.x - pb.x;
                    const dy = pa.y - pb.y;
                    const dz = pa.z - pb.z;
                    if (dx * dx + dy * dy + dz * dz <= max_dist_sq) {
                        // Avoid duplicate reverse edges when asym1 == asym2.
                        if (std.mem.eql(u8, rc.asym1, rc.asym2) and sid1 > sid2) continue;
                        try out.append(aa, .{
                            .conn_type = rc.conn_type,
                            .subunit_a = sid1,
                            .atom_a = idx_a,
                            .comp_a = try aa.dupe(u8, rc.comp1),
                            .seq_a = rc.seq1,
                            .atom_name_a = try aa.dupe(u8, rc.atom1),
                            .subunit_b = sid2,
                            .atom_b = idx_b,
                            .comp_b = try aa.dupe(u8, rc.comp2),
                            .seq_b = rc.seq2,
                            .atom_name_b = try aa.dupe(u8, rc.atom2),
                            .cross_symmetry = true,
                        });
                    }
                }
            }
        }
    }

    return out.items;
}

// ============================================================================
// Helper: Union-Find covalent unit unification
// ============================================================================

const DisjointSet = struct {
    parent: []u32,

    fn init(allocator: Allocator, n: usize) Allocator.Error!DisjointSet {
        const p = try allocator.alloc(u32, n);
        for (p, 0..) |*slot, i| slot.* = @intCast(i);
        return .{ .parent = p };
    }

    fn deinit(self: *DisjointSet, allocator: Allocator) void {
        allocator.free(self.parent);
    }

    fn find(self: *DisjointSet, x_in: u32) u32 {
        var x = x_in;
        while (self.parent[x] != x) {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        return x;
    }

    fn unite(self: *DisjointSet, a: u32, b: u32) void {
        const ra = self.find(a);
        const rb = self.find(b);
        if (ra == rb) return;
        // Deterministic canonical root: always keep smaller subunit index as root.
        if (ra < rb) self.parent[rb] = ra else self.parent[ra] = rb;
    }
};

fn assignCovalentUnits(
    scratch: Allocator,
    subunits: []types.Subunit,
    atoms: []types.PreparedAtom,
    bonds: []const types.AssemblyBond,
    merge_disulfides: bool,
) Allocator.Error!struct { same_type: u32, covalent: u32 } {
    const n = subunits.len;
    var uf_same = try DisjointSet.init(scratch, n);
    defer uf_same.deinit(scratch);
    var uf_all = try DisjointSet.init(scratch, n);
    defer uf_all.deinit(scratch);

    for (bonds) |b| {
        const is_covalent = b.conn_type == .covale or (merge_disulfides and b.conn_type == .disulf);
        if (!is_covalent) continue;
        uf_all.unite(b.subunit_a, b.subunit_b);
        if (subunits[b.subunit_a].entity_type == subunits[b.subunit_b].entity_type) {
            uf_same.unite(b.subunit_a, b.subunit_b);
        }
    }

    // Relabel roots densely 0..K-1 in deterministic subunit appearance order.
    const same_remap = try scratch.alloc(?u32, n);
    defer scratch.free(same_remap);
    @memset(same_remap, null);
    const all_remap = try scratch.alloc(?u32, n);
    defer scratch.free(all_remap);
    @memset(all_remap, null);

    var next_same: u32 = 0;
    var next_all: u32 = 0;

    for (subunits, 0..) |*sub, i| {
        const rs = uf_same.find(@intCast(i));
        const sid = same_remap[rs] orelse blk: {
            const v = next_same;
            next_same += 1;
            same_remap[rs] = v;
            break :blk v;
        };
        const ra = uf_all.find(@intCast(i));
        const aid = all_remap[ra] orelse blk: {
            const v = next_all;
            next_all += 1;
            all_remap[ra] = v;
            break :blk v;
        };
        sub.same_type_unit_id = sid;
        sub.covalent_unit_id = aid;
        for (atoms[sub.atom_start .. sub.atom_start + sub.atom_len]) |*at| {
            at.same_type_unit_id = sid;
            at.covalent_unit_id = aid;
        }
    }

    return .{ .same_type = next_same, .covalent = next_all };
}

// ============================================================================
// Helper: Per-polymer SequenceMap & MissingSpan extraction
// ============================================================================

fn buildSequenceMaps(
    scratch: Allocator,
    aa: Allocator,
    entities: []const types.Entity,
    subunits: []const types.Subunit,
    atoms: []const types.PreparedAtom,
    mod_map: *const ModResMap,
) Allocator.Error![]types.SequenceMap {
    var maps: std.ArrayList(types.SequenceMap) = .empty;

    for (subunits) |sub| {
        const ei = sub.entity_idx orelse continue;
        const ent = entities[ei];
        if (ent.entity_type != .polymer or ent.sequence.len == 0) continue;

        // Index observed residues in this subunit by `seq_id` -> (atom_start, atom_len).
        const AtomRange = struct { start: usize, len: usize };
        var obs: std.AutoHashMapUnmanaged(i32, AtomRange) = .empty;
        defer obs.deinit(scratch);

        const sub_atoms = atoms[sub.atom_start .. sub.atom_start + sub.atom_len];
        var i: usize = 0;
        while (i < sub_atoms.len) {
            const seq_id = sub_atoms[i].seq_id;
            const start = i;
            while (i < sub_atoms.len and sub_atoms[i].seq_id == seq_id) : (i += 1) {}
            const gop = try obs.getOrPut(scratch, seq_id);
            if (!gop.found_existing) {
                gop.value_ptr.* = .{ .start = sub.atom_start + start, .len = i - start };
            }
        }

        // Deduplicate microheterogeneity entries sharing the same `num` in `_entity_poly_seq`.
        var slots: std.ArrayList(types.ResidueSlot) = .empty;
        var resolved_count: usize = 0;
        var missing_count: usize = 0;

        for (ent.sequence) |mon| {
            if (slots.items.len > 0 and slots.items[slots.items.len - 1].seq_num == mon.num) {
                slots.items[slots.items.len - 1].hetero = true;
                continue;
            }
            const parent_comp: ?[]const u8 = if (mod_map.get(.{ .asym_id = sub.asym_id, .seq_id = mon.num })) |rm|
                if (rm.parent_comp_id.len > 0) try aa.dupe(u8, rm.parent_comp_id) else null
            else
                null;
            if (obs.get(mon.num)) |rng| {
                resolved_count += 1;
                const resolved_comp = if (mon.hetero and rng.len > 0) atoms[rng.start].comp_id else mon.comp_id;
                try slots.append(aa, .{
                    .seq_num = mon.num,
                    .comp_id = resolved_comp,
                    .parent_comp_id = parent_comp,
                    .hetero = mon.hetero,
                    .status = .resolved,
                    .atom_start = rng.start,
                    .atom_len = rng.len,
                });
            } else {
                missing_count += 1;
                try slots.append(aa, .{
                    .seq_num = mon.num,
                    .comp_id = mon.comp_id,
                    .parent_comp_id = parent_comp,
                    .hetero = mon.hetero,
                    .status = .missing,
                });
            }
        }

        // Collapse contiguous missing slots into explicit `MissingSpan` records.
        var spans: std.ArrayList(types.MissingSpan) = .empty;
        var si: usize = 0;
        while (si < slots.items.len) {
            if (slots.items[si].status != .missing) {
                si += 1;
                continue;
            }
            const span_start = si;
            while (si < slots.items.len and slots.items[si].status == .missing) : (si += 1) {}
            try spans.append(aa, .{
                .seq_start = slots.items[span_start].seq_num,
                .seq_end = slots.items[si - 1].seq_num,
                .length = si - span_start,
                .is_nterm = span_start == 0,
                .is_cterm = si == slots.items.len,
            });
        }

        try maps.append(aa, .{
            .subunit_id = sub.id,
            .entity_idx = ei,
            .slots = slots.items,
            .missing_spans = spans.items,
            .resolved_count = resolved_count,
            .missing_count = missing_count,
        });
    }

    return maps.items;
}

// ============================================================================
// mmCIF metadata category extractors (via SIMD CategoryScanner)
// ============================================================================

fn parseEntryId(scratch: Allocator, aa: Allocator, source: []const u8) Error![]const u8 {
    if (try cif_parser.CategoryScanner.open(scratch, source, "entry")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        if (sc.colIndex("id")) |ci| {
            if (try sc.nextRow()) |r| {
                if (r.get(ci)) |v| return aa.dupe(u8, v);
            }
        }
    }
    return aa.dupe(u8, "UNKNOWN");
}

fn parseEntities(scratch: Allocator, aa: Allocator, source: []const u8) Error![]types.Entity {
    var list: std.ArrayList(types.Entity) = .empty;
    var id_to_idx: std.StringHashMapUnmanaged(usize) = .empty;
    defer id_to_idx.deinit(scratch);

    if (try cif_parser.CategoryScanner.open(scratch, source, "entity")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        const c_id = sc.colIndex("id");
        const c_type = sc.colIndex("type");
        const c_desc = sc.colIndex("pdbx_description");
        if (c_id) |ci| {
            while (try sc.nextRow()) |r| {
                const eid = r.get(ci) orelse continue;
                const eid_owned = try aa.dupe(u8, eid);
                const idx = list.items.len;
                try list.append(aa, .{
                    .id = eid_owned,
                    .entity_type = if (c_type) |ct| types.EntityType.parse(r.get(ct) orelse "") else .unknown,
                    .description = if (c_desc) |cd| try aa.dupe(u8, r.get(cd) orelse "") else "",
                });
                try id_to_idx.put(scratch, eid_owned, idx);
            }
        }
    }

    // Polymer subtype from `_entity_poly`
    if (try cif_parser.CategoryScanner.open(scratch, source, "entity_poly")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        const c_eid = sc.colIndex("entity_id");
        const c_type = sc.colIndex("type");
        if (c_eid != null and c_type != null) {
            while (try sc.nextRow()) |r| {
                const eid = r.get(c_eid.?) orelse continue;
                const idx = id_to_idx.get(eid) orelse continue;
                list.items[idx].polymer_type = types.PolymerType.parse(r.get(c_type.?) orelse "");
            }
        }
    }

    // Full sequences from `_entity_poly_seq`
    var seq_builders = try scratch.alloc(std.ArrayList(types.SeqMonomer), list.items.len);
    defer {
        for (seq_builders) |*sb| sb.deinit(scratch);
        scratch.free(seq_builders);
    }
    for (seq_builders) |*sb| sb.* = .empty;

    if (try cif_parser.CategoryScanner.open(scratch, source, "entity_poly_seq")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        const c_eid = sc.colIndex("entity_id");
        const c_num = sc.colIndex("num");
        const c_mon = sc.colIndex("mon_id");
        const c_het = sc.colIndex("hetero");
        if (c_eid != null and c_num != null and c_mon != null) {
            while (try sc.nextRow()) |r| {
                const eid = r.get(c_eid.?) orelse continue;
                const idx = id_to_idx.get(eid) orelse continue;
                const num_s = r.get(c_num.?) orelse continue;
                const num = fast_parse.parseInt(i32, num_s) catch continue;
                const mon = r.get(c_mon.?) orelse continue;
                const het_s = if (c_het) |ch| r.get(ch) orelse "" else "";
                try seq_builders[idx].append(scratch, .{
                    .num = num,
                    .comp_id = try aa.dupe(u8, mon),
                    .hetero = std.ascii.eqlIgnoreCase(het_s, "y") or std.ascii.eqlIgnoreCase(het_s, "yes"),
                });
            }
        }
    }

    for (list.items, seq_builders) |*ent, sb| {
        if (sb.items.len > 0) {
            ent.sequence = try aa.dupe(types.SeqMonomer, sb.items);
        }
    }
    return list.items;
}

fn parseAsymToEntity(
    scratch: Allocator,
    aa: Allocator,
    source: []const u8,
    entities: []const types.Entity,
) Error!std.StringHashMapUnmanaged(u32) {
    var map: std.StringHashMapUnmanaged(u32) = .empty;
    if (try cif_parser.CategoryScanner.open(scratch, source, "struct_asym")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        const c_id = sc.colIndex("id");
        const c_eid = sc.colIndex("entity_id");
        if (c_id != null and c_eid != null) {
            while (try sc.nextRow()) |r| {
                const aid = r.get(c_id.?) orelse continue;
                const eid = r.get(c_eid.?) orelse continue;
                for (entities, 0..) |ent, idx| {
                    if (std.mem.eql(u8, ent.id, eid)) {
                        try map.put(aa, try aa.dupe(u8, aid), @intCast(idx));
                        break;
                    }
                }
            }
        }
    }
    return map;
}

fn parseOpers(scratch: Allocator, aa: Allocator, source: []const u8) Error![]types.OperDef {
    var list: std.ArrayList(types.OperDef) = .empty;
    if (try cif_parser.CategoryScanner.open(scratch, source, "pdbx_struct_oper_list")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        const c_id = sc.colIndex("id") orelse return list.items;
        const c_name = sc.colIndex("name");
        const c_type = sc.colIndex("type");
        const m_names = [3][3][]const u8{
            .{ "matrix[1][1]", "matrix[1][2]", "matrix[1][3]" },
            .{ "matrix[2][1]", "matrix[2][2]", "matrix[2][3]" },
            .{ "matrix[3][1]", "matrix[3][2]", "matrix[3][3]" },
        };
        const v_names = [3][]const u8{ "vector[1]", "vector[2]", "vector[3]" };
        var mc: [3][3]?usize = undefined;
        var vc: [3]?usize = undefined;
        for (0..3) |i| {
            vc[i] = sc.colIndex(v_names[i]);
            for (0..3) |j| mc[i][j] = sc.colIndex(m_names[i][j]);
        }

        while (try sc.nextRow()) |r| {
            const id = r.get(c_id) orelse continue;
            var tf = types.Mat4x3.identity;
            for (0..3) |i| {
                for (0..3) |j| {
                    if (mc[i][j]) |ci| {
                        if (r.get(ci)) |s| tf.rot[i][j] = fast_parse.parseFloatEsd(s) catch tf.rot[i][j];
                    }
                }
            }
            if (vc[0]) |ci| if (r.get(ci)) |s| {
                tf.trans.x = fast_parse.parseFloatEsd(s) catch 0.0;
            };
            if (vc[1]) |ci| if (r.get(ci)) |s| {
                tf.trans.y = fast_parse.parseFloatEsd(s) catch 0.0;
            };
            if (vc[2]) |ci| if (r.get(ci)) |s| {
                tf.trans.z = fast_parse.parseFloatEsd(s) catch 0.0;
            };

            try list.append(aa, .{
                .id = try aa.dupe(u8, id),
                .name = if (c_name) |c| try aa.dupe(u8, r.get(c) orelse "") else "",
                .oper_type = if (c_type) |c| try aa.dupe(u8, r.get(c) orelse "") else "",
                .transform = tf,
            });
        }
    }
    return list.items;
}

fn parseAssemblyGen(scratch: Allocator, aa: Allocator, source: []const u8) Error![]GenRow {
    var list: std.ArrayList(GenRow) = .empty;
    if (try cif_parser.CategoryScanner.open(scratch, source, "pdbx_struct_assembly_gen")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        const c_aid = sc.colIndex("assembly_id") orelse return list.items;
        const c_op = sc.colIndex("oper_expression") orelse return list.items;
        const c_as = sc.colIndex("asym_id_list") orelse return list.items;
        while (try sc.nextRow()) |r| {
            const aid = r.get(c_aid) orelse continue;
            const op = r.get(c_op) orelse continue;
            const as = r.get(c_as) orelse continue;
            try list.append(aa, .{
                .assembly_id = try aa.dupe(u8, aid),
                .oper_expression = try aa.dupe(u8, op),
                .asym_id_list = try aa.dupe(u8, as),
            });
        }
    }
    return list.items;
}

fn parseStructConn(scratch: Allocator, aa: Allocator, source: []const u8) Error![]RawConn {
    var list: std.ArrayList(RawConn) = .empty;
    if (try cif_parser.CategoryScanner.open(scratch, source, "struct_conn")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        const c_type = sc.colIndex("conn_type_id") orelse return list.items;
        const c_a1 = sc.colIndex("ptnr1_label_asym_id") orelse return list.items;
        const c_c1 = sc.colIndex("ptnr1_label_comp_id");
        const c_s1 = sc.colIndex("ptnr1_label_seq_id");
        const c_at1 = sc.colIndex("ptnr1_label_atom_id");
        const c_sym1 = sc.colIndex("ptnr1_symmetry");
        const c_a2 = sc.colIndex("ptnr2_label_asym_id") orelse return list.items;
        const c_c2 = sc.colIndex("ptnr2_label_comp_id");
        const c_s2 = sc.colIndex("ptnr2_label_seq_id");
        const c_at2 = sc.colIndex("ptnr2_label_atom_id");
        const c_sym2 = sc.colIndex("ptnr2_symmetry");

        while (try sc.nextRow()) |r| {
            const ct = types.ConnType.parse(r.get(c_type) orelse "");
            const a1 = r.get(c_a1) orelse continue;
            const a2 = r.get(c_a2) orelse continue;
            const seq1 = if (c_s1) |c| if (r.get(c)) |s| fast_parse.parseInt(i32, s) catch 0 else 0 else 0;
            const seq2 = if (c_s2) |c| if (r.get(c)) |s| fast_parse.parseInt(i32, s) catch 0 else 0 else 0;
            try list.append(aa, .{
                .conn_type = ct,
                .asym1 = try aa.dupe(u8, a1),
                .comp1 = if (c_c1) |c| try aa.dupe(u8, r.get(c) orelse "") else "",
                .seq1 = seq1,
                .atom1 = if (c_at1) |c| try aa.dupe(u8, r.get(c) orelse "") else "",
                .sym1 = if (c_sym1) |c| try aa.dupe(u8, r.get(c) orelse "1_555") else "1_555",
                .asym2 = try aa.dupe(u8, a2),
                .comp2 = if (c_c2) |c| try aa.dupe(u8, r.get(c) orelse "") else "",
                .seq2 = seq2,
                .atom2 = if (c_at2) |c| try aa.dupe(u8, r.get(c) orelse "") else "",
                .sym2 = if (c_sym2) |c| try aa.dupe(u8, r.get(c) orelse "1_555") else "1_555",
            });
        }
    }
    return list.items;
}

fn isDeuterium(sym: []const u8) bool {
    return sym.len == 1 and (sym[0] == 'D' or sym[0] == 'd');
}

/// Remove overlapping H/D isotope duplicates within 0.3 A in the same residue
/// (neutron diffraction structures where exchangeable H and D sit at the exact same position).
/// Keeps the higher-occupancy atom (ties prefer D).
fn dedupDeuteriumInGroup(allocator: Allocator, list: *std.ArrayList(AsymAtom)) Allocator.Error!usize {
    const n = list.items.len;
    if (n < 2) return 0;
    var has_d = false;
    var has_h = false;
    for (list.items) |at| {
        if (isDeuterium(at.base.type_symbol)) has_d = true else if (at.elem == .H) has_h = true;
    }
    if (!has_d or !has_h) return 0;

    const drop = try allocator.alloc(bool, n);
    defer allocator.free(drop);
    @memset(drop, false);

    const tol_sq: f64 = 0.3 * 0.3;
    var removed: usize = 0;

    // Group contiguous residue ranges inside this chain (fast O(atoms_per_res^2)).
    var start: usize = 0;
    while (start < n) {
        const s_seq = list.items[start].base.seq_id;
        const s_auth = list.items[start].base.auth_seq_id;
        const s_ic = list.items[start].base.ins_code;
        var end = start + 1;
        while (end < n and
            list.items[end].base.seq_id == s_seq and
            list.items[end].base.auth_seq_id == s_auth and
            list.items[end].base.ins_code == s_ic) : (end += 1)
        {}

        for (start..end) |i| {
            if (drop[i] or !isDeuterium(list.items[i].base.type_symbol)) continue;
            const di = list.items[i];
            for (start..end) |j| {
                if (i == j or drop[j] or list.items[j].elem != .H or isDeuterium(list.items[j].base.type_symbol)) continue;
                const hj = list.items[j];
                const dx = di.base.x - hj.base.x;
                const dy = di.base.y - hj.base.y;
                const dz = di.base.z - hj.base.z;
                if (dx * dx + dy * dy + dz * dz <= tol_sq) {
                    if (hj.base.occupancy > di.base.occupancy) {
                        drop[i] = true;
                    } else {
                        drop[j] = true;
                    }
                    removed += 1;
                    break;
                }
            }
        }
        start = end;
    }

    if (removed > 0) {
        var w: usize = 0;
        for (list.items, 0..) |at, i| {
            if (!drop[i]) {
                list.items[w] = at;
                w += 1;
            }
        }
        list.items.len = w;
    }
    return removed;
}

/// Count non-covalent inter-subunit heavy-atom clashes (`< cutoff`) across the expanded assembly.
fn countAssemblyClashes(
    allocator: Allocator,
    subunits: []const types.Subunit,
    atoms: []const types.PreparedAtom,
    cutoff: f64,
) Allocator.Error!usize {
    if (subunits.len < 2 or atoms.len < 2 or cutoff <= 0.0) return 0;

    var pts: std.ArrayList([3]f64) = .empty;
    defer pts.deinit(allocator);
    var idxs: std.ArrayList(usize) = .empty;
    defer idxs.deinit(allocator);

    for (atoms, 0..) |at, i| {
        if (at.element == .H or isDeuterium(at.type_symbol)) continue;
        try pts.append(allocator, .{ at.x, at.y, at.z });
        try idxs.append(allocator, i);
    }
    if (pts.items.len < 2) return 0;

    var maybe_grid = try spatial.AutoGrid.init(allocator, pts.items, cutoff);
    defer if (maybe_grid) |*g| g.deinit(allocator);

    const cutoff_sq = cutoff * cutoff;
    var clashes: usize = 0;
    for (pts.items, 0..) |p1, hi| {
        const a1 = atoms[idxs.items[hi]];
        if (maybe_grid) |*g| {
            var it = g.neighbors(p1) orelse continue;
            while (it.next()) |hj| {
                if (hj <= hi) continue;
                const a2 = atoms[idxs.items[hj]];
                if (a1.subunit_id == a2.subunit_id) continue;
                if (a1.covalent_unit_id == a2.covalent_unit_id) continue;
                const p2 = pts.items[hj];
                const dx = p1[0] - p2[0];
                const dy = p1[1] - p2[1];
                const dz = p1[2] - p2[2];
                if (dx * dx + dy * dy + dz * dz < cutoff_sq) clashes += 1;
            }
        } else {
            for (hi + 1..pts.items.len) |hj| {
                const a2 = atoms[idxs.items[hj]];
                if (a1.subunit_id == a2.subunit_id) continue;
                if (a1.covalent_unit_id == a2.covalent_unit_id) continue;
                const p2 = pts.items[hj];
                const dx = p1[0] - p2[0];
                const dy = p1[1] - p2[1];
                const dz = p1[2] - p2[2];
                if (dx * dx + dy * dy + dz * dz < cutoff_sq) clashes += 1;
            }
        }
    }
    return clashes;
}

fn parseExpMethod(scratch: Allocator, aa: Allocator, source: []const u8) Error![]const u8 {
    if (try cif_parser.CategoryScanner.open(scratch, source, "exptl")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        if (sc.colIndex("method")) |ci| {
            if (try sc.nextRow()) |r| {
                if (r.get(ci)) |v| return aa.dupe(u8, v);
            }
        }
    }
    return aa.dupe(u8, "");
}

fn parseResolution(scratch: Allocator, source: []const u8) Error!?f64 {
    if (try cif_parser.CategoryScanner.open(scratch, source, "refine")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        if (sc.colIndex("ls_d_res_high")) |ci| {
            if (try sc.nextRow()) |r| {
                if (r.get(ci)) |v| {
                    if (fast_parse.parseFloatEsd(v)) |f| return f else |_| {}
                }
            }
        }
    }
    if (try cif_parser.CategoryScanner.open(scratch, source, "em_3d_reconstruction")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        if (sc.colIndex("resolution")) |ci| {
            if (try sc.nextRow()) |r| {
                if (r.get(ci)) |v| {
                    if (fast_parse.parseFloatEsd(v)) |f| return f else |_| {}
                }
            }
        }
    }
    return null;
}

fn parseModResidues(scratch: Allocator, aa: Allocator, source: []const u8) Error![]RawModRes {
    var list: std.ArrayList(RawModRes) = .empty;
    if (try cif_parser.CategoryScanner.open(scratch, source, "pdbx_struct_mod_residue")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        const c_asym = sc.colIndex("label_asym_id") orelse return list.items;
        const c_seq = sc.colIndex("label_seq_id") orelse return list.items;
        const c_comp = sc.colIndex("label_comp_id");
        const c_parent = sc.colIndex("parent_comp_id");
        const c_det = sc.colIndex("details");

        while (try sc.nextRow()) |r| {
            const asym = r.get(c_asym) orelse continue;
            const seq_s = r.get(c_seq) orelse continue;
            const seq = fast_parse.parseInt(i32, seq_s) catch continue;
            try list.append(aa, .{
                .asym_id = try aa.dupe(u8, asym),
                .seq_id = seq,
                .comp_id = if (c_comp) |c| try aa.dupe(u8, r.get(c) orelse "") else "",
                .parent_comp_id = if (c_parent) |c| try aa.dupe(u8, r.get(c) orelse "") else "",
                .details = if (c_det) |c| try aa.dupe(u8, r.get(c) orelse "") else "",
            });
        }
    }
    return list.items;
}

fn parseBirdMolecules(scratch: Allocator, aa: Allocator, source: []const u8) Error!std.StringHashMapUnmanaged([]const u8) {
    var map: std.StringHashMapUnmanaged([]const u8) = .empty;
    if (try cif_parser.CategoryScanner.open(scratch, source, "pdbx_molecule")) |*sc_val| {
        var sc = sc_val.*;
        defer sc.deinit();
        const c_asym = sc.colIndex("asym_id") orelse return map;
        const c_prd = sc.colIndex("prd_id") orelse return map;
        while (try sc.nextRow()) |r| {
            const asym = r.get(c_asym) orelse continue;
            const prd = r.get(c_prd) orelse continue;
            if (prd.len == 0) continue;
            try map.put(aa, try aa.dupe(u8, asym), try aa.dupe(u8, prd));
        }
    }
    return map;
}
