## 4. The network

### 4.1 Starting point

The network is Human-GEM 2.2.0, commit `142eb12c093b8c713967de3b3699e7a6d9196f13`, a genome-scale model of the metabolism of a generic human cell. It lists reactions, the metabolites that each one uses and makes, and the genes that each one needs. One sensitivity case uses the earlier release 2.1.1, commit `6812be2a5c1504a89ea9e84d770786a84f5f3ce2`.

### 4.2 The balance of mass

Let c be the amounts of the metabolites per gram of dry liver. Reactions change them at the rate S v. A resting liver keeps its small pools nearly constant for hours while the fluxes through them are fast, so the change is set to zero:

```math
\frac{dc}{dt}=S\,v\;\approx\;0
\quad\Longrightarrow\quad
\sum_{j=0}^{n-1}S_{ij}\,v_j=0\qquad\text{for every row } i
\qquad\text{(E:steady)}
```

This is assumption (H:steady). Large stores that do change overnight, glycogen and fat, are therefore modelled as exchanges or as sources, not as pools.

### 4.3 The matrices

Three networks are used:

{{ networks_table() }}

- `liver22` is release 2.2.0 with the corrections and the eight added reactions. `hepg2` is the same release with the corrections only. `liver211` is release 2.1.1 with its corrections and the added reactions.
- S is stored by columns (compressed sparse column, float64) in the frozen instance, and as two lists of edges in the graph: 26,964 entries for substrates and 27,015 for products. Another 37 entries define the totals.
- 95.4 % of the coefficients are integers. The largest, 77,243, belongs to the lipase that breaks down chylomicrons (`MAR00001`). The widest row is H⁺ in the cytosol, with 2,618 reactions.
- "Two-way" counts reactions whose limits allow both directions after the corrections (4.5). In the releases there are 5,535 (2.2.0) and 5,668 (2.1.1).
- An exchange is a column with one single metabolite. 29 of the 1,654 exchanges also have an entry in the row of a total (4.4).

### 4.4 The eight added reactions

Three reactions stand for steps that the release lacks or splits over many lipids:

| Reaction | Equation | Limits | Stands for |
|---|---|---|---|
| `LIV_PYGL` | glycogen + Pi → glucose 1-phosphate | 0 to 1,000 | glycogen phosphorylase on a generic glycogen |
| `LIV_VTAG` | 3 ATP + H₂O + 3 plasma fatty acids + sn-glycerol 3-phosphate → 3 AMP + 3 H⁺ + Pi + 3 PPi + VLDL triacylglycerol | 0 to 1,000 | triacylglycerol for VLDL from the fatty acids of plasma |
| `LIV_VSTORE` | ATP + H₂O → AMP + H⁺ + PPi + VLDL triacylglycerol, and −1 in the row of `LIV_VNET` | 0 to 1,000 | the same from the fat stored in the liver, with one fatty acid taken off and put back |

All metabolites are in the cytosol, except the plasma fatty acids (`MAM02560e`, outside the cell) and the VLDL triacylglycerol (`MAM02959r`, endoplasmic reticulum). The coefficients are those of the equations.

Five more columns are **totals**. A total T_k adds fluxes with coefficients c_kj. It gets a row of its own and a flux of its own, so that one limit can hold the sum:

```math
\sum_{j}c_{kj}\,v_j-T_k=0,\qquad 0\le T_k\le 1000
\qquad\text{(E:total)}
```

| Total | Node | Definition | Meaning |
|---|---|---|---|
| `LIV_VNET` | `CON1` | 10,385 · v(VLDL output, `MAR09049`) − v(`LIV_VSTORE`) | triacylglycerol of VLDL that did not come from the store. T ≥ 0 keeps the store from being used as fuel |
| `LIV_AA` | `CON2` | − Σ v over the 24 exchanges of amino acids | total uptake of amino acids |
| `LIV_KB` | `CON3` | v(acetoacetate, `MAR09132`) + v((R)-3-hydroxybutanoate, `MAR09134`) | total output of ketone bodies |
| `LIV_GNG` | `CON4` | v(glucose, `MAR09034`) + v(glycogen, `MAR09729`) | new glucose: output minus what glycogen gave. Glycogen use is an uptake, hence negative |
| `LIV_ATPM` | `CON5` | v(ATP hydrolysis, `MAR03964`) − 0.45 · v(ATP synthase, `MAR06916`) | T ≥ 0 makes maintenance take at least 45 % of the ATP of the synthase |

10,385 is the number of triacylglycerol molecules per VLDL particle in Human-GEM. The 24 amino acids are {{ amino_acids() }}.

### 4.5 Corrections of the release

The release allows some conversions that no cell can do, such as making ATP from nothing. `config/human_gem_corrections.csv` closes them or makes them one-way, each row with its reason and source. It has 204 rows for 202 reactions: 192 apply to release 2.2.0 and 200 to 2.1.1. `MAR04654` and `MAR08740` have one row for each release, because the releases write them differently.

| Kind | In 2.2.0 | Where it comes from |
|---|---|---|
| test | 113 | found by the tests of 4.6. For 58 of them the reason is supported by a database or an article. The other 55 are transports and copies for which the release names no gene: their only support is the release itself and our test |
| authors | 61 | the authors of Human-GEM removed or changed it on their development branch after the release |
| energy | 14 | the energy of the reaction fixes the direction: 13 by rule (E:direction) with the energies published with the release, and `MAR08987`, the entry of pyrophosphate into the mitochondrion, by our own estimate |
| judgement | 4 | our choice, not confirmed: three copies of the respiratory chain that run through vitamin E quinone, and one lumped copy of a pterin reaction |

**Algorithm (A:corrections). Apply the corrections.**

```text
input   network (S, l, u) of one release; table of corrections
for each row whose release list names this release:
    j <- column of the reaction
    stop everything if the equation in the row is not the one in the network
    new_l <- the row's lower limit, or l_j if the cell is empty; the same for new_u
    stop if (new_l, new_u) = (l_j, u_j): a row that changes nothing is an error of the table
    record (id, kind, reason, source, l_j, u_j, new_l, new_u); l_j, u_j <- new_l, new_u
```

**The energy rule.** The release publishes an energy ΔG′ᵐ (every reactant at 1 mM) and its error s for each reaction. Let ν be its coefficients without water and H⁺, and let each concentration c_i lie between 1 µM and 10 mM. With RT = 2.579 kJ/mol at 37 °C,

```math
\Delta G(c)=\Delta G'^{m}+RT\sum_i\nu_i\ln\frac{c_i}{1\,\mathrm{mM}},\qquad 10^{-3}\le \frac{c_i}{1\,\mathrm{mM}}\le 10
```

```math
\text{forward only if }\max_c\Delta G(c)+2s<0,\qquad
\text{backward only if }\min_c\Delta G(c)-2s>0
\qquad\text{(E:direction)}
```

The largest and smallest values are reached at the ends of the ranges, term by term. The rule was applied only to two-way reactions inside one compartment, with s ≤ 10 kJ/mol, and never to the reactions that the release itself lists as unreliable estimates. [Appendix B](#appendix-b-the-corrections-of-human-gem) lists every correction.

### 4.6 Tests that the network must pass

All three are linear programs. The matrix is scaled first (E:scaling), except in the test of the functions, whose limits are on the balances themselves.

**Impossible conversions.** Let d be a conversion that cannot happen by itself, for example d = (ADP −1, Pi −1, H⁺ −1, ATP +1, H₂O +1). With every exchange closed and only the signs of the limits kept,

```math
\max_{v,\,t}\ t\quad\text{subject to}\quad S\,v=t\,d,\quad 0\le t\le 1,\quad
v_j\ge 0\ \text{if}\ l_j\ge 0,\quad v_j\le 0\ \text{if}\ u_j\le 0
\qquad\text{(E:impossible)}
```

The answer is 1 if the network can do it and 0 if it cannot. Nine conversions are tested:

- NADH + NADP⁺ → NAD⁺ + NADPH, in the cytosol, the mitochondria, the endoplasmic reticulum and the peroxisome (four tests);
- NADH → NAD⁺ + H⁺, with nothing that takes the electrons;
- acetate + H⁺ → acetaldehyde + ½ O₂, in the endoplasmic reticulum;
- xylulose 5-phosphate + ADP + H⁺ → xylulose + ATP;
- tetrahydrobiopterin + NAD⁺ → quinonoid dihydrobiopterin + NADH + H⁺;
- ADP + Pi + H⁺ → ATP + H₂O. Without a compartment named, the place is the cytosol.

**Functions that must survive.** Human-GEM ships two lists of tasks, 57 essential ones and 265 in full: what may enter, what must leave. They are tested on the corrected network, without the reactions that we added for the liver. Each is a feasibility problem in which the entries and exits are limits of the balances, −enter ≤ S v ≤ leave, with the exchanges closed. A task may also ask for least amounts (229 of the 265 do) or add a reaction of its own (18 do). The task passes when the program has a solution. A task marked "should fail" (16 of the 265) passes when it has none. In the rows "H⁺ free" of the table, H⁺ may enter and leave the space outside the cell in every task that should succeed. Without that, 77 correct functions fail on protons alone.

**Inborn errors.** Removing an enzyme should cost the liver the function that patients lose. The healthy ranges [l_j, u_j] of the table of limits that are still open after the enzyme is removed, j ∈ M, are allowed to give way at a cost. Without any enzyme removed they are 84: 31 measured and 53 judged by us.

```math
\min\ \sum_{j\in M}(p_j+q_j)\quad\text{subject to}\quad S\,v=0,\quad
\frac{l_j}{w_j}\le\frac{v_j}{w_j}+p_j-q_j\le\frac{u_j}{w_j},\quad p,q\ge 0,\quad w_j=\max(|l_j|,|u_j|)
\qquad\text{(E:inborn)}
```

The fluxes in M also stay within the limits of the release, and all others keep l ≤ v ≤ u. A function counts as lost when its p_j + q_j exceeds 10⁻⁶. Three errors also close steps that other genes keep open in the model but not in patients: G6PC1 closes `MAR04521`, CPT1A also removes CPT1B and CPT1C, and SLC25A20 closes the transports between cytosol and mitochondria whose rule names it.

| Test | Network | Result | Of |
|---|---|---|---|
| Impossible conversions still possible | release 2.2.0 | {{ int(saved('acceptance')['count'].iloc[0]) }} | 9 |
| | corrected | {{ int(saved('acceptance')['count'].iloc[1]) }} | 9 |
| | corrected, with the liver reactions | {{ int(saved('acceptance')['count'].iloc[2]) }} | 9 |
| Essential functions kept, H⁺ free | corrected | {{ int(saved('acceptance')['count'].iloc[3]) }} | 57 |
| Functions of the full list kept, H⁺ free | corrected | {{ int(saved('acceptance')['count'].iloc[4]) }} | 265 |
| The same, H⁺ closed | corrected | {{ int(saved('acceptance')['count'].iloc[5]) }} | 265 |
| Inborn errors that lose a measured function | liver | {{ int((saved('inborn_errors')['loses'].astype(str) == 'True').sum()) }} | 17 |

The five errors that lose nothing are PCK1 alone (PCK2 replaces it), CPT1A, CPT2, SLC25A20 and G6PC1. For these the model is more flexible than patients are.

### 4.7 One reaction as an example

Phenylalanine hydroxylase (PAH) is the enzyme that PKU disables. It is reaction `MAR08539`, column 8,023 of S:

```math
\text{phenylalanine}+\text{tetrahydrobiopterin}+\mathrm{O_2}\ \longrightarrow\ \text{tyrosine}+4a\text{-hydroxytetrahydrobiopterin}
\qquad\text{(E:pah)}
```

| Row i of S | Metabolite | Formula | S_ij |
|---|---|---|---|
| 5,180 | `MAM02630c` O₂ | O2 | −1 |
| 5,409 | `MAM02724c` phenylalanine | C9H11NO2 | −1 |
| 6,009 | `MAM02978c` tetrahydrobiopterin | C9H15N5O3 | −1 |
| 1,750 | `MAM00965c` 4a-hydroxytetrahydrobiopterin | C9H15N5O4 | +1 |
| 6,237 | `MAM03101c` tyrosine | C9H11NO3 | +1 |

Adding the formulas shows that the atoms balance: C18 H26 N6 O7 on both sides. Sections 5, 13, 14 and 15 follow the same reaction to its gene, molecules, energy and protein.
