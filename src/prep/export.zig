//! Export prepared assemblies to standard mmCIF (with ZBioKit unit annotations)
//! and structured JSON / JSONL summaries.

const std = @import("std");
const cif_parser = @import("../io/cif_parser.zig");
const jsonl = @import("../io/jsonl.zig");
const types = @import("types.zig");

/// Write a `PreparedAssembly` as a standard mmCIF file containing `_entry`,
/// `_entity`, `_struct_conn` (normalized to assembly subunit labels), and
/// `_atom_site` (including `zbiokit_subunit_id`, `zbiokit_same_type_unit_id`,
/// `zbiokit_covalent_unit_id`, `zbiokit_orig_asym_id`, and `zbiokit_oper_id`).
pub fn writeMmcif(w: *std.Io.Writer, asm_out: *const types.PreparedAssembly) std.Io.Writer.Error!void {
    var cw = cif_parser.Writer.init(w);
    var blk_buf: [128]u8 = undefined;
    const blk_name = std.fmt.bufPrint(&blk_buf, "{s}_asm{s}", .{ asm_out.entry_id, asm_out.assembly_id }) catch asm_out.entry_id;
    try cw.writeDataBlock(blk_name);
    try cw.writePair("_entry.id", asm_out.entry_id);
    try cw.writePair("_zbiokit_prep.assembly_id", asm_out.assembly_id);
    if (asm_out.assembly_details.len > 0) {
        try cw.writePair("_zbiokit_prep.assembly_details", asm_out.assembly_details);
    }
    try cw.writePair("_zbiokit_prep.conformer_label", asm_out.conformer_label);
    try cw.endCategory();

    // Emit subunit summary table `_zbiokit_subunit`
    if (asm_out.subunits.len > 0) {
        try cw.beginLoop(&.{
            "_zbiokit_subunit.id",
            "_zbiokit_subunit.label",
            "_zbiokit_subunit.orig_asym_id",
            "_zbiokit_subunit.oper_id",
            "_zbiokit_subunit.entity_type",
            "_zbiokit_subunit.same_type_unit_id",
            "_zbiokit_subunit.covalent_unit_id",
        });
        var id_b: [16]u8 = undefined;
        var st_b: [16]u8 = undefined;
        var cv_b: [16]u8 = undefined;
        for (asm_out.subunits) |sub| {
            const s_id = std.fmt.bufPrint(&id_b, "{d}", .{sub.id}) catch "0";
            const s_st = std.fmt.bufPrint(&st_b, "{d}", .{sub.same_type_unit_id}) catch "0";
            const s_cv = std.fmt.bufPrint(&cv_b, "{d}", .{sub.covalent_unit_id}) catch "0";
            try cw.writeLoopRow(&.{
                s_id,
                sub.label,
                sub.asym_id,
                sub.oper_key,
                sub.entity_type.name(),
                s_st,
                s_cv,
            });
        }
        try cw.endCategory();
    }

    // Emit normalized `_struct_conn`
    if (asm_out.bonds.len > 0) {
        try cw.beginLoop(&.{
            "_struct_conn.id",
            "_struct_conn.conn_type_id",
            "_struct_conn.ptnr1_label_asym_id",
            "_struct_conn.ptnr1_label_comp_id",
            "_struct_conn.ptnr1_label_seq_id",
            "_struct_conn.ptnr1_label_atom_id",
            "_struct_conn.ptnr2_label_asym_id",
            "_struct_conn.ptnr2_label_comp_id",
            "_struct_conn.ptnr2_label_seq_id",
            "_struct_conn.ptnr2_label_atom_id",
        });
        var bid_b: [24]u8 = undefined;
        var s1_b: [16]u8 = undefined;
        var s2_b: [16]u8 = undefined;
        for (asm_out.bonds, 0..) |b, bi| {
            const bid = std.fmt.bufPrint(&bid_b, "conn{d}", .{bi + 1}) catch "conn";
            const s1 = if (b.seq_a != 0) std.fmt.bufPrint(&s1_b, "{d}", .{b.seq_a}) catch "." else ".";
            const s2 = if (b.seq_b != 0) std.fmt.bufPrint(&s2_b, "{d}", .{b.seq_b}) catch "." else ".";
            try cw.writeLoopRow(&.{
                bid,
                b.conn_type.name(),
                asm_out.subunits[b.subunit_a].label,
                b.comp_a,
                if (b.seq_a != 0) s1 else null,
                b.atom_name_a,
                asm_out.subunits[b.subunit_b].label,
                b.comp_b,
                if (b.seq_b != 0) s2 else null,
                b.atom_name_b,
            });
        }
        try cw.endCategory();
    }

    // Emit `_atom_site`
    try cw.beginLoop(&.{
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_alt_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.pdbx_PDB_ins_code",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
        "_atom_site.B_iso_or_equiv",
        "_atom_site.auth_seq_id",
        "_atom_site.auth_asym_id",
        "_atom_site.pdbx_PDB_model_num",
        "_atom_site.zbiokit_subunit_id",
        "_atom_site.zbiokit_same_type_unit_id",
        "_atom_site.zbiokit_covalent_unit_id",
    });

    for (asm_out.atoms) |a| {
        const sub = asm_out.subunits[a.subunit_id];
        const grp = if (a.is_hetatm) "HETATM" else "ATOM";
        var alt_buf = [1]u8{a.alt_id};
        var ic_buf = [1]u8{a.ins_code};
        const alt_s: []const u8 = if (a.alt_id != 0) &alt_buf else ".";
        const ic_s: []const u8 = if (a.ins_code != 0) &ic_buf else "?";

        try w.print("{s} {d} {s} ", .{ grp, a.serial, a.type_symbol });
        try writeSafeToken(w, a.atom_name);
        try w.print(" {s} ", .{alt_s});
        try writeSafeToken(w, a.comp_id);
        try w.writeByte(' ');
        try writeSafeToken(w, sub.label);
        if (a.seq_id != 0) {
            try w.print(
                " {d} {s} {d:.3} {d:.3} {d:.3} {d:.2} {d:.2} {d} ",
                .{ a.seq_id, ic_s, a.x, a.y, a.z, a.occupancy, a.b_factor, a.auth_seq_id },
            );
        } else {
            try w.print(
                " . {s} {d:.3} {d:.3} {d:.3} {d:.2} {d:.2} {d} ",
                .{ ic_s, a.x, a.y, a.z, a.occupancy, a.b_factor, a.auth_seq_id },
            );
        }
        try writeSafeToken(w, sub.label);
        try w.print(" {d} {d} {d} {d}\n", .{ asm_out.model_num, a.subunit_id, a.same_type_unit_id, a.covalent_unit_id });
    }
    try cw.endCategory();
}

/// Write a `PreparedEnsemble` as a single multi-model mmCIF file (`pdbx_PDB_model_num = 1..M`)
/// with `_zbiokit_conformer` summary metadata, `_zbiokit_subunit`, `_struct_conn`, and `_atom_site`.
pub fn writeEnsembleMmcif(w: *std.Io.Writer, ens: *const types.PreparedEnsemble) std.Io.Writer.Error!void {
    if (ens.conformers.len == 0) return;
    if (ens.conformers.len == 1) {
        return writeMmcif(w, &ens.conformers[0]);
    }
    const first = &ens.conformers[0];
    var cw = cif_parser.Writer.init(w);
    var blk_buf: [128]u8 = undefined;
    const blk_name = std.fmt.bufPrint(&blk_buf, "{s}_asm{s}", .{ first.entry_id, first.assembly_id }) catch first.entry_id;
    try cw.writeDataBlock(blk_name);
    try cw.writePair("_entry.id", first.entry_id);
    try cw.writePair("_zbiokit_prep.assembly_id", first.assembly_id);
    if (first.assembly_details.len > 0) {
        try cw.writePair("_zbiokit_prep.assembly_details", first.assembly_details);
    }
    var cnt_b: [24]u8 = undefined;
    try cw.writePair("_zbiokit_prep.conformer_count", std.fmt.bufPrint(&cnt_b, "{d}", .{ens.conformers.len}) catch "1");
    var tot_b: [24]u8 = undefined;
    try cw.writePair("_zbiokit_prep.total_combinations", std.fmt.bufPrint(&tot_b, "{d}", .{ens.total_combinations}) catch "1");
    try cw.writePair("_zbiokit_prep.truncated", if (ens.truncated) "yes" else "no");
    try cw.endCategory();

    // `_zbiokit_conformer` summary table
    try cw.beginLoop(&.{
        "_zbiokit_conformer.model_num",
        "_zbiokit_conformer.label",
        "_zbiokit_conformer.weight",
        "_zbiokit_conformer.atoms",
        "_zbiokit_conformer.subunits",
        "_zbiokit_conformer.covalent_units",
    });
    for (ens.conformers) |*conf| {
        try w.print("{d} ", .{conf.model_num});
        try writeSafeToken(w, conf.conformer_label);
        try w.print(" {d:.6} {d} {d} {d}\n", .{
            conf.conformer_weight,
            conf.atoms.len,
            conf.subunits.len,
            conf.covalent_unit_count,
        });
    }
    try cw.endCategory();

    // `_zbiokit_subunit` from model 1 (subunit labels & unit IDs)
    if (first.subunits.len > 0) {
        try cw.beginLoop(&.{
            "_zbiokit_subunit.id",
            "_zbiokit_subunit.label",
            "_zbiokit_subunit.orig_asym_id",
            "_zbiokit_subunit.oper_id",
            "_zbiokit_subunit.entity_type",
            "_zbiokit_subunit.same_type_unit_id",
            "_zbiokit_subunit.covalent_unit_id",
        });
        var id_b: [16]u8 = undefined;
        var st_b: [16]u8 = undefined;
        var cv_b: [16]u8 = undefined;
        for (first.subunits) |sub| {
            const s_id = std.fmt.bufPrint(&id_b, "{d}", .{sub.id}) catch "0";
            const s_st = std.fmt.bufPrint(&st_b, "{d}", .{sub.same_type_unit_id}) catch "0";
            const s_cv = std.fmt.bufPrint(&cv_b, "{d}", .{sub.covalent_unit_id}) catch "0";
            try cw.writeLoopRow(&.{
                s_id,
                sub.label,
                sub.asym_id,
                sub.oper_key,
                sub.entity_type.name(),
                s_st,
                s_cv,
            });
        }
        try cw.endCategory();
    }

    // `_struct_conn` from model 1
    if (first.bonds.len > 0) {
        try cw.beginLoop(&.{
            "_struct_conn.id",
            "_struct_conn.conn_type_id",
            "_struct_conn.ptnr1_label_asym_id",
            "_struct_conn.ptnr1_label_comp_id",
            "_struct_conn.ptnr1_label_seq_id",
            "_struct_conn.ptnr1_label_atom_id",
            "_struct_conn.ptnr2_label_asym_id",
            "_struct_conn.ptnr2_label_comp_id",
            "_struct_conn.ptnr2_label_seq_id",
            "_struct_conn.ptnr2_label_atom_id",
        });
        var bid_b: [24]u8 = undefined;
        var s1_b: [16]u8 = undefined;
        var s2_b: [16]u8 = undefined;
        for (first.bonds, 0..) |b, bi| {
            const bid = std.fmt.bufPrint(&bid_b, "conn{d}", .{bi + 1}) catch "conn";
            const s1 = if (b.seq_a != 0) std.fmt.bufPrint(&s1_b, "{d}", .{b.seq_a}) catch "." else ".";
            const s2 = if (b.seq_b != 0) std.fmt.bufPrint(&s2_b, "{d}", .{b.seq_b}) catch "." else ".";
            try cw.writeLoopRow(&.{
                bid,
                b.conn_type.name(),
                first.subunits[b.subunit_a].label,
                b.comp_a,
                if (b.seq_a != 0) s1 else null,
                b.atom_name_a,
                first.subunits[b.subunit_b].label,
                b.comp_b,
                if (b.seq_b != 0) s2 else null,
                b.atom_name_b,
            });
        }
        try cw.endCategory();
    }

    // Multi-model `_atom_site` across all conformers
    try cw.beginLoop(&.{
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_alt_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.pdbx_PDB_ins_code",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
        "_atom_site.B_iso_or_equiv",
        "_atom_site.auth_seq_id",
        "_atom_site.auth_asym_id",
        "_atom_site.pdbx_PDB_model_num",
        "_atom_site.zbiokit_subunit_id",
        "_atom_site.zbiokit_same_type_unit_id",
        "_atom_site.zbiokit_covalent_unit_id",
    });

    var global_serial: u32 = 1;
    for (ens.conformers) |*conf| {
        for (conf.atoms) |a| {
            const sub = conf.subunits[a.subunit_id];
            const grp = if (a.is_hetatm) "HETATM" else "ATOM";
            var alt_buf = [1]u8{a.alt_id};
            var ic_buf = [1]u8{a.ins_code};
            const alt_s: []const u8 = if (a.alt_id != 0) &alt_buf else ".";
            const ic_s: []const u8 = if (a.ins_code != 0) &ic_buf else "?";

            try w.print("{s} {d} {s} ", .{ grp, global_serial, a.type_symbol });
            global_serial += 1;
            try writeSafeToken(w, a.atom_name);
            try w.print(" {s} ", .{alt_s});
            try writeSafeToken(w, a.comp_id);
            try w.writeByte(' ');
            try writeSafeToken(w, sub.label);
            if (a.seq_id != 0) {
                try w.print(
                    " {d} {s} {d:.3} {d:.3} {d:.3} {d:.2} {d:.2} {d} ",
                    .{ a.seq_id, ic_s, a.x, a.y, a.z, a.occupancy, a.b_factor, a.auth_seq_id },
                );
            } else {
                try w.print(
                    " . {s} {d:.3} {d:.3} {d:.3} {d:.2} {d:.2} {d} ",
                    .{ ic_s, a.x, a.y, a.z, a.occupancy, a.b_factor, a.auth_seq_id },
                );
            }
            try writeSafeToken(w, sub.label);
            try w.print(" {d} {d} {d} {d}\n", .{ conf.model_num, a.subunit_id, a.same_type_unit_id, a.covalent_unit_id });
        }
    }
    try cw.endCategory();
}

fn writeSafeToken(w: *std.Io.Writer, s: []const u8) std.Io.Writer.Error!void {
    if (s.len == 0) {
        try w.writeAll(".");
        return;
    }
    var quote = (s.len == 1 and (s[0] == '.' or s[0] == '?'));
    var has_sq = false;
    var has_dq = false;
    for (s) |c| {
        if (c == '\'') {
            has_sq = true;
            quote = true;
        } else if (c == '"') {
            has_dq = true;
            quote = true;
        } else if (c <= ' ' or c >= 0x7f) {
            quote = true;
        }
    }
    if (!quote) {
        switch (s[0]) {
            '_', '#', '$', ';', '[', ']' => quote = true,
            else => {},
        }
    }
    if (!quote) {
        try w.writeAll(s);
    } else if (!has_dq) {
        try w.writeByte('"');
        try w.writeAll(s);
        try w.writeByte('"');
    } else if (!has_sq) {
        try w.writeByte('\'');
        try w.writeAll(s);
        try w.writeByte('\'');
    } else {
        try w.writeAll(s);
    }
}

/// Write a compact single-line JSON (JSONL-ready) summary of the prepared assembly:
/// subunits, covalent unit IDs, bonds, and per-polymer missing-residue gaps.
pub fn writeSummaryJson(w: *std.Io.Writer, asm_out: *const types.PreparedAssembly) std.Io.Writer.Error!void {
    var jw = jsonl.JsonWriter.init(w);
    try jw.beginObject();
    try jw.fieldString("entry_id", asm_out.entry_id);
    if (asm_out.exp_method.len > 0) try jw.fieldString("exp_method", asm_out.exp_method);
    if (asm_out.resolution) |res| try jw.fieldFloat("resolution", res);
    try jw.fieldString("assembly_id", asm_out.assembly_id);
    try jw.fieldString("conformer", asm_out.conformer_label);
    try jw.fieldInt("model_num", asm_out.model_num);
    try jw.fieldFloat("weight", asm_out.conformer_weight);
    try jw.fieldInt("atoms", asm_out.atoms.len);
    try jw.fieldInt("subunits", asm_out.subunits.len);
    try jw.fieldInt("same_type_units", asm_out.same_type_unit_count);
    try jw.fieldInt("covalent_units", asm_out.covalent_unit_count);
    try jw.fieldInt("bonds", asm_out.bonds.len);
    try jw.fieldInt("mod_residues", asm_out.mod_residues.len);
    try jw.fieldInt("zero_occ_atoms", asm_out.zero_occ_atoms);
    try jw.fieldInt("removed_zero_occ_atoms", asm_out.removed_zero_occ_atoms);
    try jw.fieldInt("removed_symmetry_clashes", asm_out.removed_symmetry_clashes);
    try jw.fieldInt("removed_symmetry_waters", asm_out.removed_symmetry_waters);
    try jw.fieldInt("removed_hd_duplicates", asm_out.removed_hd_duplicates);
    try jw.fieldInt("assembly_clashes", asm_out.assembly_clash_count);
    try jw.fieldBool("is_ca_only", asm_out.is_ca_only);
    try jw.fieldInt("unk_residues", asm_out.unk_residue_count);

    try jw.fieldKey("subunit_list");
    try jw.beginArray();
    for (asm_out.subunits) |sub| {
        try jw.beginObject();
        try jw.fieldInt("id", sub.id);
        try jw.fieldString("label", sub.label);
        try jw.fieldString("asym_id", sub.asym_id);
        try jw.fieldString("oper", sub.oper_key);
        try jw.fieldString("entity_type", sub.entity_type.name());
        try jw.fieldInt("atoms", sub.atom_len);
        try jw.fieldInt("same_type_unit_id", sub.same_type_unit_id);
        try jw.fieldInt("covalent_unit_id", sub.covalent_unit_id);
        if (sub.is_cyclic) try jw.fieldBool("is_cyclic", true);
        if (sub.prd_id.len > 0) try jw.fieldString("prd_id", sub.prd_id);
        if (asm_out.sequenceMapForSubunit(sub.id)) |sm| {
            try jw.fieldInt("resolved_residues", sm.resolved_count);
            try jw.fieldInt("missing_residues", sm.missing_count);
            try jw.fieldFloat("coverage", sm.coverage());
            try jw.fieldKey("missing_spans");
            try jw.beginArray();
            for (sm.missing_spans) |sp| {
                try jw.beginObject();
                try jw.fieldInt("start", sp.seq_start);
                try jw.fieldInt("end", sp.seq_end);
                try jw.fieldInt("length", sp.length);
                try jw.fieldBool("nterm", sp.is_nterm);
                try jw.fieldBool("cterm", sp.is_cterm);
                try jw.endObject();
            }
            try jw.endArray();
        }
        try jw.endObject();
    }
    try jw.endArray();
    try jw.endObject();
}

/// Write a compact single-line JSON (JSONL-ready) summary for a `PreparedEnsemble`.
pub fn writeEnsembleSummaryJson(w: *std.Io.Writer, ens: *const types.PreparedEnsemble) std.Io.Writer.Error!void {
    if (ens.conformers.len == 0) {
        try w.writeAll("{}");
        return;
    }
    const first = &ens.conformers[0];
    var jw = jsonl.JsonWriter.init(w);
    try jw.beginObject();
    try jw.fieldString("entry_id", first.entry_id);
    if (first.exp_method.len > 0) try jw.fieldString("exp_method", first.exp_method);
    if (first.resolution) |res| try jw.fieldFloat("resolution", res);
    try jw.fieldString("assembly_id", first.assembly_id);
    try jw.fieldInt("conformer_count", ens.conformers.len);
    try jw.fieldInt("altloc_sites", ens.altloc_site_count);
    try jw.fieldInt("microheterogeneity_sites", ens.microheterogeneity_sites);
    try jw.fieldInt("hetero_overlap_groups", ens.hetero_overlap_groups);
    try jw.fieldInt("pruned_clashes", ens.pruned_clashes);
    try jw.fieldInt("mod_residues", first.mod_residues.len);
    try jw.fieldInt("removed_hd_duplicates", first.removed_hd_duplicates);
    try jw.fieldInt("removed_symmetry_waters", first.removed_symmetry_waters);
    try jw.fieldBool("is_ca_only", first.is_ca_only);
    try jw.fieldInt("unk_residues", first.unk_residue_count);
    try jw.fieldInt("total_combinations", ens.total_combinations);
    try jw.fieldBool("truncated", ens.truncated);
    try jw.fieldKey("conformers");
    try jw.beginArray();
    for (ens.conformers) |*conf| {
        try jw.beginObject();
        try jw.fieldInt("model_num", conf.model_num);
        try jw.fieldString("label", conf.conformer_label);
        try jw.fieldFloat("weight", conf.conformer_weight);
        try jw.fieldInt("atoms", conf.atoms.len);
        try jw.fieldInt("subunits", conf.subunits.len);
        try jw.fieldInt("same_type_units", conf.same_type_unit_count);
        try jw.fieldInt("covalent_units", conf.covalent_unit_count);
        try jw.fieldInt("bonds", conf.bonds.len);
        try jw.endObject();
    }
    try jw.endArray();
    try jw.endObject();
}
