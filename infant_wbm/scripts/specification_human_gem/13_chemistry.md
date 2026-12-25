## 13. Chemistry of the compounds

### 13.1 Compound and metabolite

A **metabolite** is a compound in a place: glucose in the cytosol and glucose in the blood are two metabolites, because transport between them is a reaction. A **compound** is the molecule itself. The 8,349 metabolites are forms of 4,096 compounds. Structures, fingerprints and energies belong to the compound; balances and concentrations to the metabolite.

### 13.2 Formula, mass and charge

Row k of `elements` counts the atoms of compound k in 25 columns:

{{ elements() }}

R, X and Y stand for groups that the release does not specify; 702 compounds have one (`is_generic`, which is unknown for the 7 compounds without a formula). The mass is M_k = Σ_e A_ke · m_e, partial for a generic compound. `charge` is the net charge of the form that the model uses.

{{ currency().count(',') + 1 }} compounds take part in very many reactions and link everything with everything. They are marked `is_currency`, a judgement: {{ currency() }}.

### 13.3 From SMILES to the protonation of the model

A SMILES is a line of text that describes a molecule, such as `[NH3+][C@@H](Cc1ccccc1)C(=O)[O-]` for phenylalanine. The release gives one for {{ how_many('compound', 'structure_source', 'Human-GEM metSmiles') }} of the compounds. The structure must have the atoms and the charge of the model, or the balances of the graph and its chemistry would disagree. In 27 compounds the number of protons had to change for that. In 425 others a proton only moved from an acid to an amine, which is the real form in water and leaves formula and charge as they are.

**Algorithm (A:protonate). Fit a structure to the model.**

```text
input   SMILES; formula and charge of the model
no SMILES -> "missing";  unreadable -> "unparsable".  Isotopes are removed

settle(molecule): at most 20 times, and never in a molecule with a metal:
     if a sulfonic, phosphoric or carboxylic acid with a pKa <= 7 in the table of acids and
     a guanidine, an amidine or an amine are both neutral:  take one proton, then give one proton
take one proton:  from the first group of the table of acids that is present
give one proton:  to the first group of the table of bases that is present
     several places for the same group: the first in the canonical order of RDKit

a group R in the structure                 -> "generic": settle, keep
no formula in the model, or R or X in it   -> "model formula generic": keep as it is
same atoms, same charge                    -> "identical": settle, keep
atoms other than hydrogen differ           -> "different": keep as it is
hydrogens and charge differ unequally      -> "hydrogens": keep as it is
otherwise x = charge of the model - charge of the structure is a number of protons:
     settle;  x < 0: take one proton |x| times;  x > 0: give one proton x times
     atoms and charge now agree            -> "protons": settle, keep
     else                                  -> "protons unresolved": keep as it was
```

The tables of acids and bases are in [appendix G](#appendix-g-chemical-patterns). Their order decides, not the pKa. Two SMILES were corrected by hand.

**Gaps.** A compound without a SMILES in the release can get its structure from the reactions around it:

```text
input   compound without SMILES, whose formula has no R, X or Y
near    <- the other compounds of its reactions, in reactions of at most 14 compounds,
           with a structure of class "identical" or "protons"
for each of them:
     acyls <- the compound itself if it is a carboxylic acid
              the acid cut from it if it is a CoA thioester
     for each carrier with fewer carbons than the compound without SMILES
     (coenzyme A, glycine, taurine, L-carnitine, cholesterol):
          join the acyl to the carrier (patterns of appendix G)
          fit the product to the model with (A:protonate)
          keep it if its class is "identical" or "protons"
if all that was kept is one single molecule: that is the structure
otherwise: the first SMILES of its MetaNetX entries, in alphabetical order, that fits in the same way
```

The reactions gave 37 structures and MetaNetX 9. Their class is "filled".

| Class | Compounds | Structure equals the model |
|---|---|---|
| identical | 2,875 | yes |
| filled | 46 | yes |
| protons | 27 | yes |
| generic | 403 | known part only |
| model formula generic | 6 | cannot be compared |
| different | 1 | no |
| missing | 738 | no structure |

The first three classes, 2,948 compounds, are called **whole**. 3,358 compounds have a structure.

### 13.4 Atoms and bonds

Molecule k is a small graph of its own, with atoms in the rows of `atom_ptr` and bonds in those of `bond_ptr`. Hydrogens are atoms like the others.

| Array | Columns |
|---|---|
| `atom_feat`, int16 | z, atomic number (0 for a group R); formal charge; aromatic; hybridisation (1 sp, 2 sp², 3 sp³, 4 sp²d, 5 sp³d, 6 sp³d², 0 other); chirality (1 clockwise, 2 counter-clockwise, 0 none); hydrogens on the atom; cap (1 = stands for a group R) |
| `atom_pos`, float32 | x, y, z in ångström |
| `atom_partial_charge`, float32 | partial charge of the MMFF94s force field |
| `bond_ends`, int32 | the two atoms, counted from 0 inside the molecule |
| `bond_feat`, int8 | order (1, 2, 3, 4 aromatic, 5 dative); stereo (1 Z or cis, 2 E or trans, 0 none); conjugated; in a ring |

"Aromatic" and bond order 4 follow the rules of the MMFF94 force field, because the atoms are written after it has been set up. RDKit's own rules differ in 169 of the 3,293 molecules relaxed with it. In tetrahydrobiopterin, for example, no atom is marked, while `aromatic_rings`, which follows RDKit, is 1. The partial charges are unknown in 51 structures that the force field does not cover. A single atom has its formal charge.

### 13.5 Shapes in space

**Algorithm (A:conformer). One conformer per molecule.**

```text
no conformer for molecules above 200 heavy atoms; one atom: the origin
groups R are methyl groups while the molecule is folded, then they become z = 0 again
embed with ETKDGv3, seed 42 + number of the attempt, 40 tries in each of up to five ways:
     1 standard; 2 random start coordinates; 3 the same with a new seed;
     4 also ignore failures of smoothing and drop the torsion preferences; 5 the same with a new seed
relax with the MMFF94s force field, dielectric constant 80, up to 10 × 500 steps
     UFF, without charges, if MMFF94s has no parameters for the molecule
     not relaxed if UFF has none either
check that the stereochemistry survived
```

MMFF94s was used for 3,293 molecules and UFF for 33. Another 14 are only embedded, and 13 are single atoms. 5 structures have no conformer. `converged` is 0 for 20: one relaxation did not finish, 14 were only embedded, and 5 have no conformer. Two molecules lost some stereochemistry (`stereo_kept`). A conformer is one plausible shape in water, not a measured one, and not the shape inside an enzyme.

The dielectric constant weakens the attraction of charges as water does. Without it, molecules such as ATP fold onto themselves.

### 13.6 Descriptors and fingerprint

- Mass and exact mass, polar surface (TPSA), estimated partition between octanol and water (Crippen logP) of the neutral form, hydrogen bond donors and acceptors, rotatable bonds, rings, aromatic rings, share of sp³ carbons, and stereocentres defined and undefined. All are from RDKit.
- `morgan`: the Morgan fingerprint of radius 2 with chirality, 2,048 bits packed into 256 bytes, the highest bit first. Bit b is `(morgan[b // 8] >> (7 − b % 8)) & 1`. Two molecules a and b compare by the Tanimoto similarity:

```math
\mathrm{Tanimoto}(a,b)=\frac{|a\wedge b|}{|a\vee b|}
\qquad\text{(E:tanimoto)}
```

### 13.7 The example

| | Phenylalanine | Tyrosine | Tetrahydrobiopterin | 4a-Hydroxytetrahydrobiopterin | O₂ |
|---|---|---|---|---|---|
| Compound | `MAM02724` | `MAM03101` | `MAM02978` | `MAM00965` | `MAM02630` |
| Formula | C9H11NO2 | C9H11NO3 | C9H15N5O3 | C9H15N5O4 | O2 |
| Charge | 0 | 0 | 0 | 0 | 0 |
| Atoms | 23 | 24 | 32 | 33 | 2 |
| pKa values | 9.45, 2.47 | 9.79, 9.19, 2.00 | 13.55, 11.37, 6.13 | 13.51, 10.98, 2.87 | none |
| logP, neutral form | 0.64 | 0.35 | −1.70 | −3.77 | 0.07 |
| Polar surface, Å² | 67.8 | 88.0 | 136.3 | 152.6 | 34.1 |

Tyrosine is phenylalanine with one oxygen more, on the ring. The oxygen comes from O₂; its other atom goes to the pterin.
