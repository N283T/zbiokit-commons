//! Canonical heavy-atom name whitelists for the 20 standard L/D amino acids
//! and 8 standard DNA/RNA nucleotides, used when normalizing modified residues
//! (`_pdbx_struct_mod_residue.parent_comp_id`) back to their standard parent
//! without leaving dangling modification atoms (e.g. phosphate on SEP/TPO/PTR).
//!
//! Zero external dependencies, WASM-safe.

const std = @import("std");

const aa_backbone = [_][]const u8{ "N", "CA", "C", "O", "OXT" };
const nuc_backbone = [_][]const u8{
    "P", "OP1", "OP2", "OP3", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'",
    "O2'", // RNA only; filtered below for DNA
};

/// Returns true if `comp_id` is one of the 20 standard amino acids or 8 standard nucleotides.
pub fn isStandardParent(comp_id: []const u8) bool {
    return standardHeavyAtoms(comp_id) != null;
}

/// Returns true if `atom_name` is a valid canonical heavy atom for standard residue `parent_comp_id`.
/// For unknown/non-standard parents, returns `true` (does not drop atoms).
pub fn isCanonicalHeavyAtom(parent_comp_id: []const u8, atom_name: []const u8) bool {
    const side = standardHeavyAtoms(parent_comp_id) orelse return true;
    if (isStandardNucleotide(parent_comp_id)) {
        const is_dna = parent_comp_id.len == 2 and (parent_comp_id[0] == 'D' or parent_comp_id[0] == 'd');
        for (nuc_backbone) |bn| {
            if (is_dna and std.mem.eql(u8, bn, "O2'")) continue;
            if (std.ascii.eqlIgnoreCase(atom_name, bn)) return true;
        }
    } else {
        for (aa_backbone) |bn| {
            if (std.ascii.eqlIgnoreCase(atom_name, bn)) return true;
        }
    }
    for (side) |sn| {
        if (std.ascii.eqlIgnoreCase(atom_name, sn)) return true;
    }
    return false;
}

fn isStandardNucleotide(c: []const u8) bool {
    const nucs = [_][]const u8{ "A", "C", "G", "U", "DA", "DC", "DG", "DT" };
    for (nucs) |n| {
        if (std.ascii.eqlIgnoreCase(c, n)) return true;
    }
    return false;
}

fn standardHeavyAtoms(c: []const u8) ?[]const []const u8 {
    // Standard 20 amino acids (sidechain heavy atoms)
    if (std.ascii.eqlIgnoreCase(c, "GLY")) return &.{};
    if (std.ascii.eqlIgnoreCase(c, "ALA")) return &.{"CB"};
    if (std.ascii.eqlIgnoreCase(c, "VAL")) return &.{ "CB", "CG1", "CG2" };
    if (std.ascii.eqlIgnoreCase(c, "LEU")) return &.{ "CB", "CG", "CD1", "CD2" };
    if (std.ascii.eqlIgnoreCase(c, "ILE")) return &.{ "CB", "CG1", "CG2", "CD1" };
    if (std.ascii.eqlIgnoreCase(c, "PRO")) return &.{ "CB", "CG", "CD" };
    if (std.ascii.eqlIgnoreCase(c, "PHE")) return &.{ "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ" };
    if (std.ascii.eqlIgnoreCase(c, "TYR")) return &.{ "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH" };
    if (std.ascii.eqlIgnoreCase(c, "TRP")) return &.{ "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2" };
    if (std.ascii.eqlIgnoreCase(c, "SER")) return &.{ "CB", "OG" };
    if (std.ascii.eqlIgnoreCase(c, "THR")) return &.{ "CB", "OG1", "CG2" };
    if (std.ascii.eqlIgnoreCase(c, "CYS")) return &.{ "CB", "SG" };
    if (std.ascii.eqlIgnoreCase(c, "MET")) return &.{ "CB", "CG", "SD", "CE" };
    if (std.ascii.eqlIgnoreCase(c, "ASN")) return &.{ "CB", "CG", "OD1", "ND2" };
    if (std.ascii.eqlIgnoreCase(c, "GLN")) return &.{ "CB", "CG", "CD", "OE1", "NE2" };
    if (std.ascii.eqlIgnoreCase(c, "ASP")) return &.{ "CB", "CG", "OD1", "OD2" };
    if (std.ascii.eqlIgnoreCase(c, "GLU")) return &.{ "CB", "CG", "CD", "OE1", "OE2" };
    if (std.ascii.eqlIgnoreCase(c, "LYS")) return &.{ "CB", "CG", "CD", "CE", "NZ" };
    if (std.ascii.eqlIgnoreCase(c, "ARG")) return &.{ "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2" };
    if (std.ascii.eqlIgnoreCase(c, "HIS")) return &.{ "CB", "CG", "ND1", "CD2", "CE1", "NE2" };

    // Standard 8 DNA/RNA nucleobases
    if (std.ascii.eqlIgnoreCase(c, "A") or std.ascii.eqlIgnoreCase(c, "DA")) {
        return &.{ "N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4" };
    }
    if (std.ascii.eqlIgnoreCase(c, "G") or std.ascii.eqlIgnoreCase(c, "DG")) {
        return &.{ "N9", "C8", "N7", "C5", "C6", "O6", "N1", "C2", "N2", "N3", "C4" };
    }
    if (std.ascii.eqlIgnoreCase(c, "C") or std.ascii.eqlIgnoreCase(c, "DC")) {
        return &.{ "N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6" };
    }
    if (std.ascii.eqlIgnoreCase(c, "U")) {
        return &.{ "N1", "C2", "O2", "N3", "C4", "O4", "C5", "C6" };
    }
    if (std.ascii.eqlIgnoreCase(c, "DT")) {
        return &.{ "N1", "C2", "O2", "N3", "C4", "O4", "C5", "C7", "C6" };
    }
    return null;
}

test "canonical heavy-atom filter strips SEP phosphate and MLY methyls cleanly" {
    try std.testing.expect(isStandardParent("SER"));
    try std.testing.expect(isCanonicalHeavyAtom("SER", "OG"));
    try std.testing.expect(!isCanonicalHeavyAtom("SER", "P"));
    try std.testing.expect(!isCanonicalHeavyAtom("SER", "O1P"));
    try std.testing.expect(isCanonicalHeavyAtom("LYS", "NZ"));
    try std.testing.expect(!isCanonicalHeavyAtom("LYS", "CH1"));
    try std.testing.expect(isCanonicalHeavyAtom("U", "O2'"));
    try std.testing.expect(!isCanonicalHeavyAtom("DT", "O2'"));
    try std.testing.expect(isCanonicalHeavyAtom("DT", "C7"));
}
