## 14. Thermodynamics

### 14.1 What the energies are for

A reaction runs only in the direction in which its Gibbs energy falls. The graph gives an energy for the compounds and reactions where one can be estimated. These energies are attributes. No limit of a run depends on them; only the 14 corrections of (E:direction) use energies, and those are the ones published with the release.

The method is component contribution as fitted by eQuilibrator 0.8.1. It joins measured equilibrium constants with estimates from the chemical groups of a molecule. We read its data files and compute the energies ourselves, because the reactions here cross membranes and use the compounds of Human-GEM.

### 14.2 Which entry is each compound?

**Algorithm (A:match). Find a compound in eQuilibrator.**

```text
input   formula, charge, names, identifiers, InChI, SMILES of the compound
a group R in the formula -> "generic formula"
candidates in this order: cross-references (MetaNetX, KEGG, ChEBI, HMDB, LIPID MAPS, BiGG, SEED), InChI, InChIKey,
     its first 14 letters (same atoms and bonds, other stereochemistry), name
take the first candidate whose formula, with the charge taken away as protons, equals that of the model,
     and that has an energy
if a candidate is the right compound but the method cannot decompose it: stop, "not decomposable".
     It never gets the energy of an isomer: this is the case of quinonoid dihydrobiopterin
otherwise an isomer of the same formula with Tanimoto >= 0.9 (Morgan, radius 2) may stand in: "proxy"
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

### 14.3 Energy of formation

Compound c is a vector x_c over the compounds with measurements and the chemical groups. It has a single 1 if the compound was measured (354 compounds), or its numbers of groups (1,220). With the fitted energies μ,

```math
\Delta_fG^{\circ}_c=x_c\cdot\mu
\qquad\text{(E:formation)}
```

Errors of different compounds are related, because they share measurements and groups. The covariance of the fit, C, is factored once, and each compound keeps 590 numbers:

```math
C=\mathrm{MSE}_{rc}\,R_r^{\top}R_r+\mathrm{MSE}_{gc}\,R_g^{\top}R_g=L^{\top}L,\qquad
U_c=x_c\,L^{\top}\in\mathbb{R}^{590},\qquad
\mathrm{sd}(\Delta_fG^{\circ}_c)=\lVert U_c\rVert
\qquad\text{(E:covariance)}
```

R_r = [S⁺P_r, 0] and R_g = [(GS)⁺Gᵀ P_n, (GS)⁺] are matrices of the fit, read from its parameters. Eigenvalues of C below 10⁻⁹ of the largest are dropped. The factor is `ragged/compound/dGf_cov_factor`.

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

{{ compartments() }}

### 14.5 Energy of a reaction

Let ν_i = S_ij be the coefficients of the metabolites and ν_c their sums per compound. Then

```math
\Delta_rG'^{\circ}=\sum_{c\neq H^+}\nu_c\,\Delta_fG^{\circ}_c+\sum_{i\neq H^+}\nu_i\,\mathrm{shift}_i
\;-\;RT\ln(10)\sum_i\nu_i\,\mathrm{pH}_i\,n^H_i\;+\;\mathcal{F}\sum_i\nu_i\,\varphi_i\,q_i
\qquad\text{(E:reaction)}
```

The last two sums apply only when the reaction touches several compartments. The first is the work of moving protons between places of different pH, with n^H the hydrogens of the formula in the model. The second is the work of moving charge q through the potential φ, with 𝓕 = 96.485·10⁻³ kJ/mol/mV. From it follow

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
| not balanced | 153 | an atom other than hydrogen is missing, or hydrogen and charge do not agree |
| compound without energy | 3,712 | a compound that changes has none |
| outside group contribution | 183 | the fit cannot determine the sum: the part of the vectors outside the measured space does not cancel (above 10⁻⁶) |
| **with energy** | **6,975** | 4,117 exact (only transport, no compound changes), 1,084 from measurements, 1,774 with groups |

### 14.6 How sure they are

- `dG_flag_proxy` (283 reactions): an isomer stands in for a compound.
- `dG_flag_bound_cofactor` (301): FAD, FMN or ubiquinone, which work bound to a protein or in the membrane, are treated as free.
- `dGm_release` is the value published with Human-GEM; it is marked usable when its error is below 1,000 kJ/mol (3,130 of 3,583).
- `dGm_best` is our own estimate where there is one (6,975). Otherwise it is the published one if its error is below 100 kJ/mol (909). Otherwise it is unknown (4,801).

### 14.7 The example

The energies of all five compounds of PAH are known, but not that of the reaction: 4a-hydroxytetrahydrobiopterin has a group that no measured reaction fixes, so the reason is "outside group contribution". The release publishes −226 ± 49,656 kJ/mol, an error that makes it unusable. The graph says "unknown", which is the honest answer, although chemists know that breaking the O–O bond makes this reaction run one way.
