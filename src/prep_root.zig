//! Standalone entry point for the `prep` module (biological assembly expansion,
//! structure cleaning, covalent unit unification, and missing-residue sequence mapping).
//!
//! Lives directly under `src/` so relative imports into `src/prep/`, `src/io/`,
//! `src/core/`, and `src/geom.zig` stay inside the module root directory when
//! consumers import `zbiokit_commons.module("prep")` standalone.

pub const types = @import("prep/types.zig");
pub const oper = @import("prep/oper.zig");
pub const altloc_enum = @import("prep/altloc_enum.zig");
pub const std_atoms = @import("prep/std_atoms.zig");
pub const pipeline = @import("prep/pipeline.zig");
pub const @"export" = @import("prep/export.zig");

pub const PrepOptions = pipeline.PrepOptions;
pub const AssemblySelection = pipeline.AssemblySelection;
pub const ExpandMode = altloc_enum.ExpandMode;
pub const PreparedAssembly = types.PreparedAssembly;
pub const PreparedEnsemble = types.PreparedEnsemble;
pub const prepareMmcif = pipeline.prepareMmcif;
pub const prepareMmcifEnsemble = pipeline.prepareMmcifEnsemble;
pub const listAssemblies = pipeline.listAssemblies;
pub const writeMmcif = @"export".writeMmcif;
pub const writeEnsembleMmcif = @"export".writeEnsembleMmcif;
pub const writeSummaryJson = @"export".writeSummaryJson;
pub const writeEnsembleSummaryJson = @"export".writeEnsembleSummaryJson;

const std = @import("std");

test {
    _ = types;
    _ = oper;
    _ = altloc_enum;
    _ = std_atoms;
    _ = pipeline;
    _ = @"export";
}

test "prep end-to-end: symmetry expansion, covalent glycan merge, metal exclusion, missing loop, and export" {
    const alloc = std.testing.allocator;
    const sample =
        \\data_DEMO
        \\_entry.id DEMO
        \\#
        \\loop_
        \\_entity.id
        \\_entity.type
        \\1 polymer
        \\2 branched
        \\3 non-polymer
        \\4 water
        \\#
        \\loop_
        \\_entity_poly.entity_id
        \\_entity_poly.type
        \\1 'polypeptide(L)'
        \\#
        \\loop_
        \\_entity_poly_seq.entity_id
        \\_entity_poly_seq.num
        \\_entity_poly_seq.mon_id
        \\_entity_poly_seq.hetero
        \\1 1 MET n
        \\1 2 ALA n
        \\1 3 GLY n
        \\1 4 SER n
        \\1 5 ASN n
        \\#
        \\loop_
        \\_struct_asym.id
        \\_struct_asym.entity_id
        \\A 1
        \\B 2
        \\C 3
        \\D 4
        \\#
        \\loop_
        \\_pdbx_struct_assembly.id
        \\_pdbx_struct_assembly.details
        \\1 author_defined_assembly
        \\#
        \\loop_
        \\_pdbx_struct_assembly_gen.assembly_id
        \\_pdbx_struct_assembly_gen.oper_expression
        \\_pdbx_struct_assembly_gen.asym_id_list
        \\1 '(1-2)' A,B,C,D
        \\#
        \\loop_
        \\_pdbx_struct_oper_list.id
        \\_pdbx_struct_oper_list.type
        \\_pdbx_struct_oper_list.name
        \\_pdbx_struct_oper_list.matrix[1][1]
        \\_pdbx_struct_oper_list.matrix[1][2]
        \\_pdbx_struct_oper_list.matrix[1][3]
        \\_pdbx_struct_oper_list.vector[1]
        \\_pdbx_struct_oper_list.matrix[2][1]
        \\_pdbx_struct_oper_list.matrix[2][2]
        \\_pdbx_struct_oper_list.matrix[2][3]
        \\_pdbx_struct_oper_list.vector[2]
        \\_pdbx_struct_oper_list.matrix[3][1]
        \\_pdbx_struct_oper_list.matrix[3][2]
        \\_pdbx_struct_oper_list.matrix[3][3]
        \\_pdbx_struct_oper_list.vector[3]
        \\1 'identity operation' 1_555 1 0 0 0 0 1 0 0 0 0 1 0
        \\2 'point symmetry operation' 2_555 -1 0 0 0 0 -1 0 0 0 0 1 0
        \\#
        \\loop_
        \\_struct_conn.id
        \\_struct_conn.conn_type_id
        \\_struct_conn.ptnr1_label_asym_id
        \\_struct_conn.ptnr1_label_comp_id
        \\_struct_conn.ptnr1_label_seq_id
        \\_struct_conn.ptnr1_label_atom_id
        \\_struct_conn.ptnr1_symmetry
        \\_struct_conn.ptnr2_label_asym_id
        \\_struct_conn.ptnr2_label_comp_id
        \\_struct_conn.ptnr2_label_seq_id
        \\_struct_conn.ptnr2_label_atom_id
        \\_struct_conn.ptnr2_symmetry
        \\cov1 covale A ASN 5 ND2 1_555 B NAG . C1 1_555
        \\met1 metalc A ASN 5 OD1 1_555 C ZN  . ZN 1_555
        \\#
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_alt_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.occupancy
        \\_atom_site.B_iso_or_equiv
        \\_atom_site.auth_seq_id
        \\_atom_site.auth_asym_id
        \\_atom_site.pdbx_PDB_model_num
        \\ATOM   1 C  CA  . MSE A 1 10.0 0.0 0.0 1.0 10.0 1 A 1
        \\ATOM   2 SE SE  . MSE A 1 11.0 0.0 0.0 1.0 10.0 1 A 1
        \\ATOM   3 N  ND2 . ASN A 5 12.0 1.0 0.0 1.0 10.0 5 A 1
        \\ATOM   4 O  OD1 . ASN A 5 12.0 2.0 0.0 1.0 10.0 5 A 1
        \\HETATM 5 C  C1  . NAG B . 13.0 1.0 0.0 1.0 15.0 101 B 1
        \\HETATM 6 ZN ZN  . ZN  C .  0.0 0.0 0.0 1.0 12.0 201 C 1
        \\HETATM 7 O  O   . HOH D . 20.0 0.0 0.0 1.0 30.0 301 D 1
        \\#
        \\
    ;

    var res = try prepareMmcif(alloc, sample, .{
        .assembly = .first,
        .remove_waters = true,
        .mse_to_met = true,
        .dedup_symmetry_ligands = true,
    });
    defer res.deinit();

    // Waters removed; ZN at (0,0,0) lies on 2-fold rotation center so its duplicate copy is deduped!
    // Remaining subunits: A (op1), A_2 (op2), B (op1), B_2 (op2), C (op1 only).
    try std.testing.expectEqual(@as(usize, 5), res.subunits.len);
    try std.testing.expectEqual(@as(usize, 1), res.removed_symmetry_clashes);

    // MSE -> MET and SE -> S / SD normalized
    try std.testing.expectEqualStrings("MET", res.atoms[0].comp_id);
    try std.testing.expectEqualStrings("SD", res.atoms[1].atom_name);
    try std.testing.expectEqualStrings("S", res.atoms[1].type_symbol);

    // Covalent unit unification:
    // (A, B) share one covalent_unit_id; (A_2, B_2) share another; ZN (C) stays separate (metalc != covale).
    // same_type_unit_id keeps A (polymer) and B (branched) distinct!
    var sub_a: ?types.Subunit = null;
    var sub_b: ?types.Subunit = null;
    var sub_a2: ?types.Subunit = null;
    var sub_b2: ?types.Subunit = null;
    var sub_c: ?types.Subunit = null;
    for (res.subunits) |s| {
        if (std.mem.eql(u8, s.label, "A")) sub_a = s;
        if (std.mem.eql(u8, s.label, "B")) sub_b = s;
        if (std.mem.eql(u8, s.label, "A_2")) sub_a2 = s;
        if (std.mem.eql(u8, s.label, "B_2")) sub_b2 = s;
        if (std.mem.eql(u8, s.label, "C")) sub_c = s;
    }
    try std.testing.expectEqual(sub_a.?.covalent_unit_id, sub_b.?.covalent_unit_id);
    try std.testing.expectEqual(sub_a2.?.covalent_unit_id, sub_b2.?.covalent_unit_id);
    try std.testing.expect(sub_a.?.covalent_unit_id != sub_a2.?.covalent_unit_id);
    try std.testing.expect(sub_a.?.covalent_unit_id != sub_c.?.covalent_unit_id);
    try std.testing.expect(sub_a.?.same_type_unit_id != sub_b.?.same_type_unit_id);
    try std.testing.expectEqual(@as(u32, 3), res.covalent_unit_count);

    // Missing residue mapping on polymer A: residues 2, 3, 4 (ALA-GLY-SER) form 1 internal gap of length 3.
    const sm_a = res.sequenceMapForSubunit(sub_a.?.id).?;
    try std.testing.expectEqual(@as(usize, 2), sm_a.resolved_count);
    try std.testing.expectEqual(@as(usize, 3), sm_a.missing_count);
    try std.testing.expectEqual(@as(usize, 1), sm_a.missing_spans.len);
    try std.testing.expectEqual(@as(i32, 2), sm_a.missing_spans[0].seq_start);
    try std.testing.expectEqual(@as(i32, 4), sm_a.missing_spans[0].seq_end);
    try std.testing.expect(!sm_a.missing_spans[0].is_nterm and !sm_a.missing_spans[0].is_cterm);

    // Verify mmCIF & JSON export both produce valid parseable output.
    var cif_aw: std.Io.Writer.Allocating = .init(alloc);
    defer cif_aw.deinit();
    try writeMmcif(&cif_aw.writer, &res);
    try std.testing.expect(std.mem.indexOf(u8, cif_aw.written(), "_zbiokit_subunit.covalent_unit_id") != null);

    var json_aw: std.Io.Writer.Allocating = .init(alloc);
    defer json_aw.deinit();
    try writeSummaryJson(&json_aw.writer, &res);
    var parsed = try std.json.parseFromSlice(std.json.Value, alloc, json_aw.written(), .{});
    defer parsed.deinit();
    try std.testing.expectEqualStrings("DEMO", parsed.value.object.get("entry_id").?.string);
}

test "prep ensemble: by_id with fallback, cartesian top-K, and multi-model mmCIF export" {
    const alloc = std.testing.allocator;
    const sample =
        \\data_ALT
        \\_entry.id ALT
        \\#
        \\loop_
        \\_entity.id
        \\_entity.type
        \\1 polymer
        \\#
        \\loop_
        \\_struct_asym.id
        \\_struct_asym.entity_id
        \\A 1
        \\#
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_alt_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.occupancy
        \\_atom_site.B_iso_or_equiv
        \\_atom_site.auth_seq_id
        \\_atom_site.auth_asym_id
        \\_atom_site.pdbx_PDB_model_num
        \\ATOM 1 C CA . SER A 1 0.0 0.0 0.0 1.0 10.0 1 A 1
        \\ATOM 2 O OG A SER A 1 1.0 0.0 0.0 0.6 10.0 1 A 1
        \\ATOM 3 O OG B SER A 1 1.5 0.0 0.0 0.4 10.0 1 A 1
        \\ATOM 4 C CA . SER A 2 3.0 0.0 0.0 1.0 10.0 2 A 1
        \\ATOM 5 O OG A SER A 2 4.0 0.0 0.0 0.7 10.0 2 A 1
        \\ATOM 6 O OG C SER A 2 4.5 0.0 0.0 0.3 10.0 2 A 1
        \\#
        \\
    ;

    // 1. by_id: yields A, B, C; each conformer retains all 4 atoms (fallback avoids dropping Res2 in B!)
    var by_id = try prepareMmcifEnsemble(alloc, sample, .{
        .assembly = .asymmetric_unit,
        .altloc_expand = .by_id,
    });
    defer by_id.deinit();
    try std.testing.expectEqual(@as(usize, 3), by_id.conformers.len);
    for (by_id.conformers) |conf| {
        try std.testing.expectEqual(@as(usize, 4), conf.atoms.len);
    }

    // 2. cartesian: 2 x 2 = 4 exact combinations ordered by joint occupancy (0.42, 0.28, 0.18, 0.12)
    var cart = try prepareMmcifEnsemble(alloc, sample, .{
        .assembly = .asymmetric_unit,
        .altloc_expand = .cartesian,
        .max_conformers = 16,
    });
    defer cart.deinit();
    try std.testing.expectEqual(@as(usize, 4), cart.conformers.len);
    try std.testing.expectEqual(@as(u64, 4), cart.total_combinations);
    try std.testing.expectApproxEqAbs(@as(f64, 0.42), cart.conformers[0].conformer_weight, 1e-9);
    try std.testing.expectApproxEqAbs(@as(f64, 0.12), cart.conformers[3].conformer_weight, 1e-9);

    // 3. Multi-model mmCIF export + JSON summary
    var mm_aw: std.Io.Writer.Allocating = .init(alloc);
    defer mm_aw.deinit();
    try writeEnsembleMmcif(&mm_aw.writer, &cart);
    try std.testing.expect(std.mem.indexOf(u8, mm_aw.written(), "_zbiokit_conformer.model_num") != null);

    var ej_aw: std.Io.Writer.Allocating = .init(alloc);
    defer ej_aw.deinit();
    try writeEnsembleSummaryJson(&ej_aw.writer, &cart);
    var ej = try std.json.parseFromSlice(std.json.Value, alloc, ej_aw.written(), .{});
    defer ej.deinit();
    try std.testing.expectEqual(@as(i64, 4), ej.value.object.get("conformer_count").?.integer);
}

test "prep edge cases: zero-occ, mod_residue SEP->SER, cyclic/BIRD, symmetry water dedup, H/D dedup, NMR models, canonical, max_atoms" {
    const alloc = std.testing.allocator;
    const sample =
        \\data_EDGE
        \\_entry.id EDGE
        \\_exptl.method 'NEUTRON DIFFRACTION'
        \\_refine.ls_d_res_high 1.45
        \\#
        \\loop_
        \\_entity.id
        \\_entity.type
        \\1 polymer
        \\2 water
        \\#
        \\loop_
        \\_entity_poly.entity_id
        \\_entity_poly.type
        \\1 'polypeptide(L)'
        \\#
        \\loop_
        \\_entity_poly_seq.entity_id
        \\_entity_poly_seq.num
        \\_entity_poly_seq.mon_id
        \\_entity_poly_seq.hetero
        \\1 1 SEP n
        \\1 2 ALA n
        \\1 3 UNK n
        \\#
        \\loop_
        \\_struct_asym.id
        \\_struct_asym.entity_id
        \\A 1
        \\W 2
        \\#
        \\_pdbx_molecule.instance_id 1
        \\_pdbx_molecule.prd_id PRD_000001
        \\_pdbx_molecule.asym_id A
        \\#
        \\_pdbx_struct_mod_residue.id 1
        \\_pdbx_struct_mod_residue.label_asym_id A
        \\_pdbx_struct_mod_residue.label_comp_id SEP
        \\_pdbx_struct_mod_residue.label_seq_id 1
        \\_pdbx_struct_mod_residue.parent_comp_id SER
        \\_pdbx_struct_mod_residue.details 'phosphorylated'
        \\#
        \\loop_
        \\_pdbx_struct_assembly.id
        \\_pdbx_struct_assembly.details
        \\1 software_defined_assembly
        \\2 author_and_software_defined_assembly
        \\#
        \\loop_
        \\_pdbx_struct_assembly_gen.assembly_id
        \\_pdbx_struct_assembly_gen.oper_expression
        \\_pdbx_struct_assembly_gen.asym_id_list
        \\1 1 A,W
        \\2 '(1-2)' A,W
        \\#
        \\loop_
        \\_pdbx_struct_oper_list.id
        \\_pdbx_struct_oper_list.type
        \\_pdbx_struct_oper_list.name
        \\_pdbx_struct_oper_list.matrix[1][1]
        \\_pdbx_struct_oper_list.matrix[1][2]
        \\_pdbx_struct_oper_list.matrix[1][3]
        \\_pdbx_struct_oper_list.vector[1]
        \\_pdbx_struct_oper_list.matrix[2][1]
        \\_pdbx_struct_oper_list.matrix[2][2]
        \\_pdbx_struct_oper_list.matrix[2][3]
        \\_pdbx_struct_oper_list.vector[2]
        \\_pdbx_struct_oper_list.matrix[3][1]
        \\_pdbx_struct_oper_list.matrix[3][2]
        \\_pdbx_struct_oper_list.matrix[3][3]
        \\_pdbx_struct_oper_list.vector[3]
        \\1 'identity operation' 1_555 1 0 0 0 0 1 0 0 0 0 1 0
        \\2 'point symmetry' 2_555 -1 0 0 0 0 -1 0 0 0 0 1 0
        \\#
        \\_struct_conn.id cyc1
        \\_struct_conn.conn_type_id covale
        \\_struct_conn.ptnr1_label_asym_id A
        \\_struct_conn.ptnr1_label_comp_id SEP
        \\_struct_conn.ptnr1_label_seq_id 1
        \\_struct_conn.ptnr1_label_atom_id N
        \\_struct_conn.ptnr1_symmetry 1_555
        \\_struct_conn.ptnr2_label_asym_id A
        \\_struct_conn.ptnr2_label_comp_id UNK
        \\_struct_conn.ptnr2_label_seq_id 3
        \\_struct_conn.ptnr2_label_atom_id C
        \\_struct_conn.ptnr2_symmetry 1_555
        \\#
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_alt_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.occupancy
        \\_atom_site.B_iso_or_equiv
        \\_atom_site.auth_seq_id
        \\_atom_site.auth_asym_id
        \\_atom_site.pdbx_PDB_model_num
        \\HETATM 1 N N  . SEP A 1 5.0 0.0 0.0 1.00 10.0 1 A 1
        \\HETATM 2 C CA . SEP A 1 6.0 0.0 0.0 1.00 10.0 1 A 1
        \\HETATM 3 O OG . SEP A 1 7.0 0.0 0.0 1.00 10.0 1 A 1
        \\HETATM 4 P P  . SEP A 1 8.0 0.0 0.0 1.00 10.0 1 A 1
        \\HETATM 5 D D1 . SEP A 1 5.0 1.0 0.0 0.40 10.0 1 A 1
        \\HETATM 6 H H1 . SEP A 1 5.0 1.0 0.0 0.60 10.0 1 A 1
        \\ATOM   7 C CA . ALA A 2 7.5 0.0 0.0 1.00 10.0 2 A 1
        \\ATOM   8 C CA . UNK A 3 9.0 0.0 0.0 1.00 10.0 3 A 1
        \\ATOM   9 C CB . UNK A 3 9.5 0.0 0.0 0.00 10.0 3 A 1
        \\HETATM 10 O O . HOH W . 0.0 0.0 0.0 1.00 20.0 101 W 1
        \\HETATM 11 O O . HOH W . 10.0 0.0 0.0 1.00 20.0 102 W 1
        \\#
        \\
    ;

    // Canonical selects assembly 2 (`author_and_software_defined_assembly`) over assembly 1 (`software_defined_assembly`).
    var res = try prepareMmcif(alloc, sample, .{
        .assembly = .canonical,
        .remove_zero_occupancy = true,
        .normalize_mod_residues = true,
        .dedup_symmetry_waters = true,
        .dedup_deuterium = true,
    });
    defer res.deinit();

    try std.testing.expectEqualStrings("2", res.assembly_id);
    try std.testing.expectEqualStrings("NEUTRON DIFFRACTION", res.exp_method);
    try std.testing.expectApproxEqAbs(@as(f64, 1.45), res.resolution.?, 1e-6);
    try std.testing.expectEqual(@as(usize, 1), res.removed_zero_occ_atoms);
    try std.testing.expectEqual(@as(usize, 1), res.removed_hd_duplicates);
    // Water 101 sits at (0,0,0) on the 2-fold axis so its 2nd copy is deduped, while water 102 at (10,0,0) -> (-10,0,0) is kept!
    try std.testing.expectEqual(@as(usize, 1), res.removed_symmetry_waters);
    try std.testing.expectEqual(@as(usize, 2), res.unk_residue_count); // 2 copies of A
    try std.testing.expectEqual(@as(usize, 2), res.mod_residues.len);

    // Subunit A has PRD_000001, is_cyclic = true, and SEP was normalized to SER (P stripped!).
    try std.testing.expectEqualStrings("PRD_000001", res.subunits[0].prd_id);
    try std.testing.expect(res.subunits[0].is_cyclic);
    try std.testing.expectEqualStrings("SER", res.atoms[0].comp_id);
    for (res.subunitAtoms(res.subunits[0])) |a| {
        try std.testing.expect(!std.mem.eql(u8, a.atom_name, "P"));
    }

    // max_atoms safety guard rejects oversized assembly before expansion.
    try std.testing.expectError(error.AssemblyTooLarge, prepareMmcif(alloc, sample, .{
        .assembly = .canonical,
        .max_atoms = 4,
    }));
}

test "prep NMR expand_models counts exact total_combinations across all models even when truncated by max_conformers" {
    const alloc = std.testing.allocator;
    // 3 NMR models:
    //   model 1: 1 altloc site (2 combinations)
    //   model 2: 1 altloc site (2 combinations)
    //   model 3: 2 altloc sites (4 combinations)
    // Total theoretical combinations = 2 + 2 + 4 = 8.
    const nmr_sample =
        \\data_NMR
        \\_entry.id NMR
        \\_exptl.method 'SOLUTION NMR'
        \\#
        \\loop_
        \\_entity.id
        \\_entity.type
        \\1 polymer
        \\#
        \\loop_
        \\_struct_asym.id
        \\_struct_asym.entity_id
        \\A 1
        \\#
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_alt_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.occupancy
        \\_atom_site.B_iso_or_equiv
        \\_atom_site.auth_seq_id
        \\_atom_site.auth_asym_id
        \\_atom_site.pdbx_PDB_model_num
        \\ATOM 1  C CA . SER A 1 0.0 0.0 0.0 1.0 0.0 1 A 1
        \\ATOM 2  O OG A SER A 1 1.0 0.0 0.0 0.6 0.0 1 A 1
        \\ATOM 3  O OG B SER A 1 2.0 0.0 0.0 0.4 0.0 1 A 1
        \\ATOM 4  C CA . SER A 1 0.1 0.0 0.0 1.0 0.0 1 A 2
        \\ATOM 5  O OG A SER A 1 1.1 0.0 0.0 0.7 0.0 1 A 2
        \\ATOM 6  O OG B SER A 1 2.1 0.0 0.0 0.3 0.0 1 A 2
        \\ATOM 7  C CA . SER A 1 0.2 0.0 0.0 1.0 0.0 1 A 3
        \\ATOM 8  O OG A SER A 1 1.2 0.0 0.0 0.5 0.0 1 A 3
        \\ATOM 9  O OG B SER A 1 2.2 0.0 0.0 0.5 0.0 1 A 3
        \\ATOM 10 C CA . SER A 2 5.2 0.0 0.0 1.0 0.0 2 A 3
        \\ATOM 11 O OG A SER A 2 6.2 0.0 0.0 0.5 0.0 2 A 3
        \\ATOM 12 O OG B SER A 2 7.2 0.0 0.0 0.5 0.0 2 A 3
        \\#
        \\
    ;

    // 1. expand_models + single mode truncated to max_conformers = 1:
    //    emits only model 1, but total_combinations must still sum all 3 models (2 + 2 + 4 = 8)!
    var trunc_single = try prepareMmcifEnsemble(alloc, nmr_sample, .{
        .assembly = .asymmetric_unit,
        .expand_models = true,
        .altloc_expand = .single,
        .max_conformers = 1,
    });
    defer trunc_single.deinit();
    try std.testing.expectEqual(@as(usize, 1), trunc_single.conformers.len);
    try std.testing.expectEqual(@as(u64, 8), trunc_single.total_combinations);
    try std.testing.expect(trunc_single.truncated);
    try std.testing.expectEqual(@as(usize, 2), trunc_single.altloc_site_count);

    // 2. expand_models + cartesian mode truncated to max_conformers = 3 (2 from model 1 + 1 from model 2, 0 from model 3):
    //    total_combinations must still be 8 (not 4)!
    var trunc_cart = try prepareMmcifEnsemble(alloc, nmr_sample, .{
        .assembly = .asymmetric_unit,
        .expand_models = true,
        .altloc_expand = .cartesian,
        .max_conformers = 3,
    });
    defer trunc_cart.deinit();
    try std.testing.expectEqual(@as(usize, 3), trunc_cart.conformers.len);
    try std.testing.expectEqual(@as(u64, 8), trunc_cart.total_combinations);
    try std.testing.expect(trunc_cart.truncated);
}
