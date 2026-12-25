"""Every structure of the bundle against its SMILES. Apart from `compounds.py`, whose text is part of the identity of its finished blocks."""

from __future__ import annotations

from typing import Any

import numpy as np
from rdkit import Chem

from .compounds import BY_HAND, fit, rebuild


def same_molecule(built: Chem.Mol, stored: Chem.Mol, configuration: bool = True) -> bool:
    """`built` has coordinates and `stored` comes from a SMILES: same skeleton and, if asked, the same configuration wherever the SMILES
    gives one. RDKit keeps the hydrogen of an imine whose position it sees, and names a double bond by its hydrogen when the other
    end is an R group: so the hydrogens go first, and the configuration is read again from the coordinates without them."""
    if built.GetNumAtoms() != stored.GetNumAtoms():
        built = Chem.RemoveAllHs(built)
    if (built.GetNumAtoms(), built.GetNumBonds()) != (stored.GetNumAtoms(), stored.GetNumBonds()):
        return False
    built = Chem.Mol(built)
    Chem.AssignStereochemistryFrom3D(built, replaceExistingTags=True)
    return built.HasSubstructMatch(stored, useChirality=configuration)


def compare_structures(g: Any) -> tuple[bool, str]:
    """Every structure against the SMILES of its own row in Human-GEM, and the arrays against the stored SMILES. This is what finds two
    exchanged isomers. The configuration is not asked of the structures marked as having lost it (`stereo_kept`)."""
    table, s = g.table("compound"), g.structures
    ap, bp = s["ragged/compound/atom_ptr"], s["ragged/compound/bond_ptr"]
    kept = g.num["node/compound/stereo_kept"]
    source, compared, wrong = 0, 0, []
    for i in np.flatnonzero(table["smiles"].notna()):
        if table["structure_source"][i] == "Human-GEM metSmiles":
            smiles = BY_HAND.get(table["id"][i], (table["metSmiles"][i],))[0]
            source += Chem.MolToSmiles(fit(smiles, table["formula"][i], int(g.num["node/compound/charge"][i]))[0]) != table["smiles"][i]
        a, b = slice(ap[i], ap[i + 1]), slice(bp[i], bp[i + 1])
        pos = s["ragged/compound/atom_pos"][a]
        if not np.isfinite(pos).all():
            continue
        compared += 1
        try:
            built = rebuild(s["ragged/compound/atom_feat"][a], pos, s["ragged/compound/bond_ends"][b], s["ragged/compound/bond_feat"][b])
            same = same_molecule(built, Chem.MolFromSmiles(table["smiles"][i]), bool(kept[i] == 1))
        except ValueError:
            same = False
        if not same:
            wrong.append(table["id"][i])
    note = f"{compared} rebuilt from atoms and coordinates, {len(wrong)} wrong; {source} differ from Human-GEM"
    return source == 0 and not wrong, note + (f"; wrong: {', '.join(wrong[:10])}" if wrong else "")
