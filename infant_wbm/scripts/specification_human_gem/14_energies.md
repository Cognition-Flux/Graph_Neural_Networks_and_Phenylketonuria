## 14. Thermodynamics

### 14.1 What the energies are for

A reaction runs only in the direction in which its Gibbs energy falls. The graph gives an energy for the compounds and reactions where one can be estimated. These energies are attributes. No limit of a run depends on them. Only 14 of the corrections of [4.5](#45-corrections-of-the-release) rest on energies: 13 on those published with the release, and `MAR08987` on an estimate that we made before.

The method is component contribution as fitted by eQuilibrator 0.8.1. It joins measured equilibrium constants with estimates from the chemical groups of a molecule. We read its data files and compute the energies ourselves, because the reactions here cross membranes and use the compounds of Human-GEM.

### 14.2 Which entry is each compound?

**Algorithm (A:match). Find a compound in eQuilibrator.**

```text
input   formula, charge, name, identifiers, InChI, SMILES of the compound
no formula, a group in it, or an element that the method does not know -> "generic formula"
want <- the formula with its charge taken away as protons
candidates, in this order:
     1  cross-references: MetaNetX, KEGG, ChEBI, HMDB, LIPID MAPS, BiGG, SEED
     2  the same InChI
     3  the same InChIKey
     4  the same first 14 letters of the InChIKey: same atoms and bonds, other stereochemistry
     5  the same name among the synonyms
for each candidate:
     its formula, taken in the same way, is not `want`:  remember "formula differs"
     it has an energy:                                   take it and stop
     it has none:                                        remember "not decomposable"; while this is the
                                                         last thing remembered, skip kinds 4 and 5
nothing taken:  the last thing remembered, or "no match" if there was no candidate
then, except after "not decomposable", an isomer may stand in:
     among the first 400 entries with the formula `want`, with groups and an InChI,
     the one with the largest Tanimoto similarity, if this is at least 0.9
     (Morgan fingerprint, radius 2, 2,048 bits, no chirality):  "proxy"
```

| Result | Compounds |
|---|---|
| found by a cross-reference | 1,431 |
| by InChI or the skeleton of its key | 95 |
| by name | 3 |
| by an isomer (proxy) | 45 |
| **with energy** | **1,574** |
| no match | 1,083 |
| generic formula | 714 |
| formula differs | 625 |
| not decomposable | 100 |

"Generic formula" covers 702 compounds with a group, 7 without formula and 5 with an element that the method does not know.

A compound that is known but cannot be decomposed never gets the energy of an isomer. This matters for PKU: `MAM01698`, the quinonoid form of dihydrobiopterin that PAH leads to, has no energy. In the release the two forms carry each other's names: `MAM01698` is called "dihydrobiopterin", and `MAM02823`, whose structure is the 7,8 form and which has an energy, is called "quinonoid dihydrobiopterin".

### 14.3 Energy of formation

Compound c is a vector x_c of 794 numbers, one for each of the 631 compounds with measurements and the 163 chemical groups of the method. It has a single 1 if the compound was measured (354 compounds), or its numbers of groups (1,220). With the fitted energies μ, in the same order,

```math
\Delta_fG^{\circ}_c=x_c\cdot\mu
\qquad\text{(E:formation)}
```

Errors of different compounds are related, because they share measurements and groups. The covariance Γ of μ is factored once, and each compound keeps 590 numbers:

```math
\Gamma=\mathrm{MSE}_{rc}\,R_r^{\top}R_r+\mathrm{MSE}_{gc}\,R_g^{\top}R_g=L^{\top}L,\qquad
U_c=L\,x_c\in\mathbb{R}^{590},\qquad
\mathrm{sd}(\Delta_fG^{\circ}_c)=\lVert U_c\rVert
\qquad\text{(E:covariance)}
```

```math
R_r=\bigl[\,S_t^{+}P_r\ \ 0\,\bigr],\qquad
R_g=\bigl[\,(G_t^{\top}S_t)^{+}G_t^{\top}P_n\ \ (G_t^{\top}S_t)^{+}\,\bigr]
\qquad\text{(E:fit)}
```

These matrices are read from the file of the fit, `cc_params.npz`. S_t is the stoichiometric matrix of its 3,999 measured reactions over 631 compounds, and G_t gives the numbers of 213 groups in each of those compounds.

| Symbol | Name in the file | Shape |
|---|---|---|
| S_t⁺, pseudo-inverse of S_t | `inv_S` | 3,999 × 631 |
| (G_tᵀS_t)⁺ | `inv_GS`, of which the second block of R_g keeps the first 163 columns | 3,999 × 213 |
| G_t | `train_G_values` | 631 × 213 |
| P_r and P_n, projections on the part that the reactions determine and on the rest | `P_R_rc`, `P_N_rc` | 631 × 631 |
| μ | `dG0_cc`, then the first 163 of `dG0_gc` | 631 + 163 |
| MSE_rc, MSE_gc | `MSE_values`: 8.596 and 48.706 (kJ/mol)² | – |

L comes from the eigenvalues and eigenvectors of Γ; those below 10⁻⁹ of the largest are dropped, which leaves 590 rows. The vectors U_c are `ragged/compound/dGf_cov_factor`.

Part of x_c may lie outside all that was measured. With P_g the projection `P_N_gc` (213 × 213), and the 163 groups of x_c filled up with zeros to 213,

```math
r_c=P_g\bigl(G_t^{\top}x_c^{\mathrm{compounds}}+x_c^{\mathrm{groups}}\bigr)
\qquad\text{(E:unspanned)}
```

The energy of a reaction is determined only if Σ_c ν_c r_c = 0. The graph keeps the length of r_c, `dGf0_unspanned`, but not r_c itself, so this test cannot be repeated from the graph alone.

### 14.4 The conditions of a compartment

In a cell a compound is a mix of forms with more or fewer protons and magnesium ions. Form s has charge z_s, h_s protons, g_s magnesium ions and an energy δ_s, relative to the reference form and divided by RT. At a given pH and ionic strength I,

```math
a_s=-\delta_s-h_s\ln(10)\,\mathrm{pH}-g_s\Bigl(\ln(10)\,\mathrm{pMg}+\frac{455.3}{RT}\Bigr)+\frac{D(I)}{RT}\,(z_s^2-h_s-4g_s)
```

```math
\mathrm{shift}=-RT\,\ln\sum_s e^{a_s},\qquad
\pi_s=\frac{e^{a_s}}{\sum_{s'}e^{a_{s'}}},\qquad
\Delta_fG'^{\circ}=\Delta_fG^{\circ}+\mathrm{shift}
\qquad\text{(E:legendre)}
```

```math
D(I)=\frac{\alpha}{I^{-1/2}+1.6},\qquad
\alpha=9.20483\cdot10^{-3}\,T-1.284668\cdot10^{-5}\,T^2+4.95199\cdot10^{-8}\,T^3
\qquad\text{(E:debye)}
```

T = 298.15 K, RT = 8.31·10⁻³ · T = 2.478 kJ/mol, pMg = 3, and 455.3 kJ/mol is the energy of the magnesium ion with its sign changed. π_s are the shares of the forms. The means Σ π_s h_s, Σ π_s g_s and Σ π_s z_s are `mean_bound_H`, `mean_bound_Mg` and `mean_charge`.

A compound without energy can still appear in a reaction if it cancels, as the carrier of a transport does. Leaving H⁺ aside, this is so in 2,354 of the 6,975 reactions with an energy. Its shift then uses one single form, with the charge and the hydrogens of the model, δ = 0 and no magnesium.

{{ compartments() }}

### 14.5 Energy of a reaction

Let ν_i = S_ij be the coefficients of the metabolites and ν_c their sums per compound. Then

```math
\Delta_rG'^{\circ}=\sum_{c\neq H^+}\nu_c\,\Delta_fG^{\circ}_c+\sum_{i\neq H^+}\nu_i\,\mathrm{shift}_i
\;-\;RT\ln(10)\sum_i\nu_i\,\mathrm{pH}_i\,n^H_i\;+\;\mathcal{F}\sum_i\nu_i\,\varphi_i\,\chi_i
\qquad\text{(E:reaction)}
```

The last two sums apply only when the reaction touches several compartments. The first is the work of moving protons between places of different pH, with n^H the hydrogens of the formula in the model. The second is the work of moving the charge χ of the model through the potential φ, with ℱ = 96.485·10⁻³ kJ/mol/mV. `charge_moved` has the charge that the reaction brings into each compartment, Σ ν_i χ_i over the metabolites i of that compartment, and it is 0 for a reaction inside one compartment. From the energy follow

```math
\Delta_rG'^{m}=\Delta_rG'^{\circ}+RT\ln(10^{-3})\sum_i{}^{*}\nu_i,\qquad
\mathrm{sd}=\Bigl\lVert\sum_c\nu_c\,U_c\Bigr\rVert,\qquad
\log_{10}K'_{eq}=-\frac{\Delta_rG'^{\circ}}{RT\ln 10}
\qquad\text{(E:derived)}
```

```math
\begin{aligned}
\Delta G_{\min}&=\Delta_rG'^{\circ}+RT\sum_i{}^{*}\min_{c}\,(\nu_i\ln c)-1.96\,\mathrm{sd},\\
\Delta G_{\max}&=\Delta_rG'^{\circ}+RT\sum_i{}^{*}\max_{c}\,(\nu_i\ln c)+1.96\,\mathrm{sd},
\end{aligned}
\qquad c\in[10^{-6},10^{-2}]\ \mathrm{M},\qquad
\ln\gamma=\frac{2}{\sum_i^{*}|\nu_i|}\,\frac{\Delta_rG'^{m}}{RT}
\qquad\text{(E:range)}
```

Σ\* leaves out water and H⁺. `dGm_prime` is the energy with every reactant at 1 mM, `ln_gamma` the reversibility index of Noor et al.: near 0 the direction is open, far from 0 it is fixed.

**When there is none.** The first reason that applies is in `dG_skip_reason`:

| Reason | Reactions | Meaning |
|---|---|---|
| boundary | 1,654 | an exchange |
| not balanced | 153 | an atom other than hydrogen does not balance; or the hydrogens and the charge that are missing are not the same number; or the reaction crosses compartments and its hydrogens do not balance |
| compound without energy | 3,712 | a compound that changes has none |
| outside group contribution | 183 | the measurements do not determine the sum: the length of Σ ν_c r_c (E:unspanned) is above 10⁻⁶ |
| **with energy** | **6,975** | 4,117 exact (only transport, no compound changes), 1,084 from measurements, 1,774 with groups |

### 14.6 How sure they are

- `dG_flag_proxy` (283 reactions, 81 of them with an energy): an isomer stands in for a compound.
- `dG_flag_bound_cofactor` (301, 154 with an energy): FAD, FMN or ubiquinone, which work bound to a protein or in the membrane, are treated as free.
- `dGm_release` is the value published with Human-GEM; it is marked usable when its error is below 1,000 kJ/mol (3,130 of 3,583).
- `dGm_best` is our own estimate where there is one (6,975). Otherwise it is the published one if its error is below 100 kJ/mol (909). Otherwise it is unknown (4,801).

### 14.7 The example

The energies of all five compounds of PAH are known, but not that of the reaction. The energies of the two pterins have a part that no measurement fixes: r_c has the length 0.677 for tetrahydrobiopterin and 0.314 for its 4a-hydroxy form. In the reaction they do not cancel, and 0.496 is left. So the reason is "outside group contribution". The release publishes −226 ± 49,656 kJ/mol, an error that makes it unusable. The graph says "unknown", which is the honest answer, although chemists know that breaking the O–O bond makes this reaction run one way.
