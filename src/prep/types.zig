//! Data structures for ZBioKit biological assembly expansion and structure preparation.
//!
//! Unlike Biotite/AtomWorks' string-heavy flat annotation columns, ZBioKit `prep`
//! organizes a prepared assembly into four clean, orthogonal integer-indexed layers:
//! 1. `Entity` — chemical entity & full polymer sequence (`_entity`, `_entity_poly_seq`)
//! 2. `Subunit` — concrete `(asym_id, oper)` 3D instance with rigid transform
//! 3. Covalent component IDs (`same_type_unit_id`, `covalent_unit_id`) — Union-Find
//!    connected components over `_struct_conn` (`covale` + optional `disulf`), keeping
//!    `metalc` coordination and `hydrog` as distinct typed edges
//! 4. `SequenceMap` — first-class 1-to-1 mapping of full entity sequence slots to
//!    observed residues and explicit `MissingSpan` loop/terminal gaps (without
//!    polluting coordinate arrays with NaN dummy atoms).

const std = @import("std");
const Allocator = std.mem.Allocator;
const element_mod = @import("../core/element.zig");
const geom = @import("../geom.zig");

pub const EntityType = enum(u8) {
    polymer,
    non_polymer,
    branched,
    water,
    unknown,

    pub fn parse(s: []const u8) EntityType {
        if (std.ascii.eqlIgnoreCase(s, "polymer")) return .polymer;
        if (std.ascii.eqlIgnoreCase(s, "non-polymer")) return .non_polymer;
        if (std.ascii.eqlIgnoreCase(s, "branched")) return .branched;
        if (std.ascii.eqlIgnoreCase(s, "water")) return .water;
        return .unknown;
    }

    pub fn name(self: EntityType) []const u8 {
        return switch (self) {
            .polymer => "polymer",
            .non_polymer => "non-polymer",
            .branched => "branched",
            .water => "water",
            .unknown => "unknown",
        };
    }
};

pub const PolymerType = enum(u8) {
    none,
    polypeptide_l,
    polypeptide_d,
    dna,
    rna,
    dna_rna_hybrid,
    pna,
    other,

    pub fn parse(s: []const u8) PolymerType {
        if (std.ascii.eqlIgnoreCase(s, "polypeptide(L)")) return .polypeptide_l;
        if (std.ascii.eqlIgnoreCase(s, "polypeptide(D)")) return .polypeptide_d;
        if (std.ascii.eqlIgnoreCase(s, "polydeoxyribonucleotide")) return .dna;
        if (std.ascii.eqlIgnoreCase(s, "polyribonucleotide")) return .rna;
        if (std.ascii.eqlIgnoreCase(s, "polydeoxyribonucleotide/polyribonucleotide hybrid")) return .dna_rna_hybrid;
        if (std.ascii.eqlIgnoreCase(s, "peptide nucleic acid")) return .pna;
        if (s.len > 0) return .other;
        return .none;
    }

    pub fn name(self: PolymerType) []const u8 {
        return switch (self) {
            .none => "none",
            .polypeptide_l => "polypeptide(L)",
            .polypeptide_d => "polypeptide(D)",
            .dna => "polydeoxyribonucleotide",
            .rna => "polyribonucleotide",
            .dna_rna_hybrid => "polydeoxyribonucleotide/polyribonucleotide hybrid",
            .pna => "peptide nucleic acid",
            .other => "other",
        };
    }
};

pub const ConnType = enum(u8) {
    covale,
    disulf,
    metalc,
    hydrog,
    other,

    pub fn parse(s: []const u8) ConnType {
        if (std.ascii.eqlIgnoreCase(s, "covale")) return .covale;
        if (std.ascii.eqlIgnoreCase(s, "disulf")) return .disulf;
        if (std.ascii.eqlIgnoreCase(s, "metalc")) return .metalc;
        if (std.ascii.eqlIgnoreCase(s, "hydrog")) return .hydrog;
        return .other;
    }

    pub fn name(self: ConnType) []const u8 {
        return switch (self) {
            .covale => "covale",
            .disulf => "disulf",
            .metalc => "metalc",
            .hydrog => "hydrog",
            .other => "other",
        };
    }
};

/// Rigid 3x4 affine transformation `x' = rot * x + trans`.
pub const Mat4x3 = struct {
    rot: geom.Mat3 = .{
        .{ 1, 0, 0 },
        .{ 0, 1, 0 },
        .{ 0, 0, 1 },
    },
    trans: geom.Vec3 = geom.Vec3.zero,

    pub const identity: Mat4x3 = .{};

    pub inline fn apply(self: Mat4x3, p: geom.Vec3) geom.Vec3 {
        return geom.mat3MulVec(self.rot, p).add(self.trans);
    }

    /// Compose `left * right`, applying `right` first and `left` second
    /// (matches PDBx/mmCIF `(A)(B)` operation product semantics).
    pub fn compose(left: Mat4x3, right: Mat4x3) Mat4x3 {
        var r: geom.Mat3 = undefined;
        for (0..3) |i| {
            for (0..3) |j| {
                r[i][j] = left.rot[i][0] * right.rot[0][j] +
                    left.rot[i][1] * right.rot[1][j] +
                    left.rot[i][2] * right.rot[2][j];
            }
        }
        const t = geom.mat3MulVec(left.rot, right.trans).add(left.trans);
        return .{ .rot = r, .trans = t };
    }

    pub fn isIdentity(self: Mat4x3) bool {
        const eps = 1e-6;
        for (0..3) |i| {
            for (0..3) |j| {
                const want: f64 = if (i == j) 1.0 else 0.0;
                if (@abs(self.rot[i][j] - want) > eps) return false;
            }
        }
        return @abs(self.trans.x) <= eps and @abs(self.trans.y) <= eps and @abs(self.trans.z) <= eps;
    }
};

pub const SeqMonomer = struct {
    num: i32,
    comp_id: []const u8,
    /// True if `_entity_poly_seq.hetero` is `'y'` (microheterogeneity at this sequence position).
    hetero: bool = false,
};

pub const Entity = struct {
    id: []const u8,
    entity_type: EntityType = .unknown,
    polymer_type: PolymerType = .none,
    description: []const u8 = "",
    sequence: []const SeqMonomer = &.{},
};

pub const OperDef = struct {
    id: []const u8,
    name: []const u8 = "",
    oper_type: []const u8 = "",
    transform: Mat4x3 = Mat4x3.identity,
};

pub const AssemblyInfo = struct {
    id: []const u8,
    details: []const u8 = "",
    oligomeric_details: []const u8 = "",
    oligomeric_count: ?u32 = null,
};

pub const Subunit = struct {
    /// Dense 0-based subunit index inside this `PreparedAssembly`.
    id: u32,
    /// Unique chain label within the prepared assembly (e.g. `"A"`, `"A_2"`, ...).
    label: []const u8,
    /// Original asymmetric-unit `label_asym_id`.
    asym_id: []const u8,
    /// Original asymmetric-unit `auth_asym_id`.
    auth_asym_id: []const u8,
    /// Index into `PreparedAssembly.entities`, if known.
    entity_idx: ?u32,
    entity_type: EntityType,
    polymer_type: PolymerType,
    /// Composite operation key applied to produce this subunit (e.g. `"1"`, `"2"`, `"X0_15"`).
    oper_key: []const u8,
    /// Symmetry operation name from `_pdbx_struct_oper_list.name` (e.g. `"1_555"`, `"4_555"`).
    oper_name: []const u8,
    transform: Mat4x3,
    /// Contiguous slice range in `PreparedAssembly.atoms`.
    atom_start: usize,
    atom_len: usize,
    /// Connected-component ID merging covalently linked subunits of the *same* `EntityType`
    /// (e.g., multi-asym oligosaccharides / branched glycans).
    same_type_unit_id: u32 = 0,
    /// Connected-component ID merging *all* covalently linked subunits across entity types
    /// (e.g., glycosylated protein or covalent inhibitor complex; excludes `metalc` and `hydrog`).
    covalent_unit_id: u32 = 0,
    /// BIRD/PRD identifier from `_pdbx_molecule.prd_id` (empty if absent).
    prd_id: []const u8 = "",
    /// True if an intra-chain covalent bond links distinct residues within this subunit
    /// (e.g. head-to-tail cyclic peptide, isopeptide, or thioether macrocycle).
    is_cyclic: bool = false,
    /// Number of intra-chain `covale` bonds linking distinct residues within this subunit.
    intrachain_covale_count: usize = 0,
};

pub const ModResidue = struct {
    subunit_id: u32,
    asym_id: []const u8,
    seq_id: i32,
    comp_id: []const u8,
    parent_comp_id: []const u8,
    details: []const u8,
};

pub const PreparedAtom = struct {
    x: f64,
    y: f64,
    z: f64,
    occupancy: f64,
    b_factor: f64,
    serial: i32,
    is_hetatm: bool,
    element: element_mod.Element,
    type_symbol: []const u8,
    atom_name: []const u8,
    comp_id: []const u8,
    seq_id: i32,
    auth_seq_id: i32,
    ins_code: u8,
    alt_id: u8,
    subunit_id: u32,
    same_type_unit_id: u32,
    covalent_unit_id: u32,
};

pub const AssemblyBond = struct {
    conn_type: ConnType,
    subunit_a: u32,
    atom_a: ?usize,
    comp_a: []const u8,
    seq_a: i32,
    atom_name_a: []const u8,
    subunit_b: u32,
    atom_b: ?usize,
    comp_b: []const u8,
    seq_b: i32,
    atom_name_b: []const u8,
    /// True if this bond links two different symmetry copies (non-identity symmetry mate).
    cross_symmetry: bool = false,
};

pub const SlotStatus = enum(u8) {
    resolved,
    missing,
};

pub const ResidueSlot = struct {
    seq_num: i32,
    comp_id: []const u8,
    /// Standard parent residue from `_pdbx_struct_mod_residue.parent_comp_id`, if modified.
    parent_comp_id: ?[]const u8 = null,
    hetero: bool,
    status: SlotStatus,
    /// Range in `PreparedAssembly.atoms` when `status == .resolved` (0..0 when missing).
    atom_start: usize = 0,
    atom_len: usize = 0,
};

pub const MissingSpan = struct {
    seq_start: i32,
    seq_end: i32,
    length: usize,
    is_nterm: bool,
    is_cterm: bool,
};

/// 1-to-1 alignment between a polymer subunit's full `_entity_poly_seq` sequence
/// and its observed residues in the structure.
pub const SequenceMap = struct {
    subunit_id: u32,
    entity_idx: u32,
    slots: []const ResidueSlot,
    missing_spans: []const MissingSpan,
    resolved_count: usize,
    missing_count: usize,

    pub fn coverage(self: SequenceMap) f64 {
        const total = self.resolved_count + self.missing_count;
        if (total == 0) return 1.0;
        return @as(f64, @floatFromInt(self.resolved_count)) / @as(f64, @floatFromInt(total));
    }
};

/// Complete prepared biological assembly (or asymmetric unit) with entities,
/// subunits, covalent unit IDs, bonds, and per-polymer sequence/missing maps.
pub const PreparedAssembly = struct {
    arena: std.heap.ArenaAllocator,
    entry_id: []const u8,
    assembly_id: []const u8,
    assembly_details: []const u8,
    /// Experimental method from `_exptl.method` (empty if absent).
    exp_method: []const u8 = "",
    /// High-resolution limit in Angstrom from `_refine.ls_d_res_high` or `_em_3d_reconstruction.resolution`.
    resolution: ?f64 = null,
    /// Conformer metadata (set to `"default"`, `1.0`, `1` for single-conformer output).
    conformer_label: []const u8 = "default",
    conformer_weight: f64 = 1.0,
    model_num: u32 = 1,
    entities: []const Entity,
    subunits: []const Subunit,
    atoms: []const PreparedAtom,
    bonds: []const AssemblyBond,
    mod_residues: []const ModResidue = &.{},
    sequence_maps: []const SequenceMap,
    same_type_unit_count: u32,
    covalent_unit_count: u32,
    removed_symmetry_clashes: usize,
    removed_symmetry_waters: usize = 0,
    removed_zero_occ_atoms: usize = 0,
    removed_hd_duplicates: usize = 0,
    zero_occ_atoms: usize = 0,
    assembly_clash_count: usize = 0,
    is_ca_only: bool = false,
    unk_residue_count: usize = 0,

    pub fn deinit(self: *PreparedAssembly) void {
        self.arena.deinit();
        self.* = undefined;
    }

    pub fn subunitAtoms(self: *const PreparedAssembly, sub: Subunit) []const PreparedAtom {
        return self.atoms[sub.atom_start .. sub.atom_start + sub.atom_len];
    }

    pub fn sequenceMapForSubunit(self: *const PreparedAssembly, subunit_id: u32) ?*const SequenceMap {
        for (self.sequence_maps) |*sm| {
            if (sm.subunit_id == subunit_id) return sm;
        }
        return null;
    }
};

/// Ensemble of altloc conformers prepared for one biological assembly.
pub const PreparedEnsemble = struct {
    allocator: Allocator,
    conformers: []PreparedAssembly,
    /// Number of variable sites (residue positions or hetero-overlap clusters with >= 2 choices).
    altloc_site_count: usize,
    /// Number of polymer/residue microheterogeneity positions detected (multiple `comp_id`s at one position).
    microheterogeneity_sites: usize = 0,
    /// Number of spatially overlapping distinct non-polymer/branched molecule clusters grouped.
    hetero_overlap_groups: usize = 0,
    /// Number of sterically clashing conformer states pruned or repaired during enumeration.
    pruned_clashes: usize = 0,
    /// Exact saturated theoretical combination count `prod_i |choices_i|`.
    total_combinations: u64,
    /// True when the number of emitted conformers was capped by `max_conformers`.
    truncated: bool,

    pub fn deinit(self: *PreparedEnsemble) void {
        for (self.conformers) |*c| c.deinit();
        self.allocator.free(self.conformers);
        self.* = undefined;
    }
};
