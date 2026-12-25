## 6. The limits of the fluxes

### 6.1 The livers that are simulated

**Healthy.** An adult of 70 kg after a night without food. The liver takes up oxygen, fatty acids, lactate, glycerol and amino acids. It releases glucose, ketone bodies, urea, plasma proteins and VLDL.

**Classic PKU.** In phenylketonuria the enzyme PAH works too little, so phenylalanine is not turned into tyrosine and builds up in the blood. More of it is then changed by transamination into phenylpyruvate, which becomes phenyllactate and other acids. The model gets less PAH, more transamination, less uptake of tyrosine, and wider ranges for the uptake of phenylalanine, the uptake of phenylacetate and the output of phenylacetylglutamine. Nothing else differs (6.8).

**Mild PKU.** Between the two. We found ranges for it but no mean, so its PAH and its uptake of phenylalanine and tyrosine are only limited by ranges. Its transamination is worked out as in the other two states.

### 6.2 From a published value to a limit

`config/liver_fasting_bounds.csv` has 127 rows. Each gives a range, and sometimes a mean and a standard deviation, in the unit of its source. The value x becomes a flux by a factor f:

```math
v = f\,x,\qquad m_{\mathrm{dry}}=1500\ \mathrm{g}\times 0.27=405\ \mathrm{g\ of\ dry\ liver}
\qquad\text{(E:units)}
```

| Unit of the source | Factor f to mmol/gDW/h | Value |
|---|---|---|
| mmol/gDW/h | 1 | 1 |
| mmol/min, whole liver | 60 / m_dry | 0.148148 |
| µmol/min, whole liver | 60 / m_dry / 1,000 | 1.48148·10⁻⁴ |
| µmol/kg/min, per kg of body | 70 · 60 / m_dry / 1,000 | 0.0103704 |
| µmol/kg/h, per kg of body | 70 / m_dry / 1,000 | 1.72840·10⁻⁴ |
| µmol/g wet liver/min | 60 / 1,000 / 0.27 | 0.222222 |
| mmol of triacylglycerol/min, as VLDL particles | 60 / m_dry / 10,385 | 1.42656·10⁻⁵ |
| g/day of a protein of molar mass M_r g/mol | 1,000 / 24 / m_dry / M_r | 0.102881 / M_r |
| plasma µM, all of the blood flow | 1.5 L/min · 60 / m_dry / 1,000 | 2.22222·10⁻⁴ |
| plasma µM, a quarter of the flow | a quarter of the above | 5.55556·10⁻⁵ |

The last two are ceilings: the liver cannot take up more of a substance than the blood brings. A flux of uptake changes sign: its range [a, b] becomes [−f b, −f a], and its mean −f x.

**Which row counts.** Every row belongs to a condition and to the version of the table that added it. A case reads its conditions in order, and for each reaction the last row wins:

| Case | Rows read, in order |
|---|---|
| healthy | all, healthy |
| mild | all, mild |
| pku | all, pku |
| altpku | all, pku, altpku |
| tyrpku | all, pku, tyrpku |

Rows of the condition `ceiling` are read only for a flux whose measurement is left out (6.9).

Within one condition the row that was added later wins (column "Since" of [Appendix A](#appendix-a-the-table-of-limits)). In instance `v2` this replaces seven older rows: `MAR08539` for pku, and `MAR10440`, `MAR11438` and `MAR11440` for healthy and for mild.

### 6.3 Building one liver

**Algorithm (A:body). Limits of a person before the measurements narrow them.**

```text
input   network (S, l, u) after the corrections; rows of the condition; person k or the average
1  every exchange:           l_j = u_j = 0        nothing enters or leaves unless the table says so
   every other reaction:     l_j, u_j clipped to [-1000, 1000]
   every row of the table:   l_j, u_j <- its range; an empty side keeps the side it had
2  every reaction with a rule that fails with the genes of the liver:  l_j = u_j = 0      (E:expressed)
3  every two-way reaction that the balances force to zero:            l_j = u_j = 0      (below)
4  targets: for each row with mean mu and sd s, the pair (mu + s * score_k, s)            (E:person)
output  l, u, targets, number of reactions closed in steps 2 and 3
```

Step 3 finds the reactions that the signs let move (E:cone), computes the null space of those columns of S modulo a prime, and closes the reactions that are zero in all of it. It changes nothing in the set of feasible fluxes. It only writes down what the balances already imply.

### 6.4 The 23 fluxes with a mean

22 of these fluxes have a published measurement. The other one, the transamination `MAR06725`, has a mean that we worked out (6.8). Each is held in a narrow window around the value nearest to its mean that the balances allow (6.6, 6.7).

In the PKU column "same" means the same window as in the healthy liver. Three means of PKU are our judgement: PAH, transamination and tyrosine uptake. Phenylalanine uptake keeps only a range there, because we found no measurement.

{{ fixed_table() }}

Negative values are uptakes. The published values are of the whole liver or body, except those of citrate synthase and pyruvate carboxylase, which are per gram of wet liver. The fourth column has them after (E:units).

Two windows do not contain the published mean. The balances do not allow all the means at once, and the nearest state puts the misfit on these two: the centre of the VLDL output is 0.90 standard deviations below its mean, and in the healthy liver the centre of the phenylalanine uptake is 0.49 below.

### 6.5 Virtual people

Person k = 0 … 19 has one score for each flux with a mean, the same in health and in PKU, so that both livers belong to the same person:

```math
\mu_{kj}=\mu_j+\sigma_j\,s_{kj},\qquad s_{kj}=\min\bigl(2,\max(-2,\xi_{kj})\bigr),\qquad \xi_{kj}\sim\mathcal{N}(0,1)
\qquad\text{(E:person)}
```

The ξ come from `numpy.random.default_rng([k, 7])`, one after another over the 23 fluxes of 6.4, in alphabetical order of their identifiers. PKU uses the same 23 numbers, although phenylalanine uptake has no mean there and does not need its own. The scores of different fluxes are independent. Real people are not like that: someone who takes up more oxygen probably also burns more fat. The 20 people show how much the published spread matters, not how people vary (H:people).

### 6.6 The nearest state that balances

Published means come from different studies and do not satisfy S v = 0 together. For each person one linear program finds the nearest set of fluxes that does, for all conditions b at once. Let M_b be the fluxes with a mean in condition b, and M_0 those whose row is shared by all conditions:

```math
\min\ \sum_{b}\ \sum_{j\in M_b}^{\text{shared once}}\frac{|v^{b}_j-\mu^{b}_j|}{\sigma^{b}_j}
\quad\text{subject to}\quad S\,v^{b}=0,\quad l^{b}\le v^{b}\le u^{b},\quad v^{b}_j=v^{b'}_j\ \ (j\in M_0)
\qquad\text{(E:nearest)}
```

Each absolute value is split into two variables between 0 and 1,000, and a shared flux counts once. The program is solved by an interior-point method (HiGHS, 300 s at most) on the scaled matrix (E:scaling).

Solving all conditions together is what makes the comparison fair. When each condition was solved alone (instance `v1`), the shared fluxes moved apart in 19 of 20 people. Then 110 reactions changed between the average livers instead of 40, counted as in [19.2](#192-which-fluxes-change).

The cases that share one search are: the two of each person; the average group with five states (healthy, mild, pku, altpku, tyrpku), whose values the cases `budget`, `wide` and `gem211` use too; and the two cases `nogenes`.

### 6.7 The windows

Around the value y_j of the nearest state, the limits close to a window of w standard deviations on each side, and never open beyond the published range:

```math
l_j\leftarrow\max(l_j,\ y_j-w\,\sigma_j),\qquad u_j\leftarrow\min(u_j,\ y_j+w\,\sigma_j),\qquad w=0.1
\qquad\text{(E:window)}
```

So a run describes one person with well-known fluxes, not the spread of a population.

The size of many fluxes depends on this choice. The cases `wide` use w = 0.5. There the fluxes below 10⁻⁴ mmol/gDW/h are 4.4 times larger in the median, and those between 10⁻⁴ and 10⁻³ about twice as large. The fluxes above 10⁻³ stay near the same size in the median (0.95 times), but about 60 % of them change by more than a tenth ([20.5](#205-how-much-depends-on-our-choices)).

### 6.8 What differs between healthy and PKU

Exactly six reactions of the average liver have other limits in classic PKU. The other 12,679 pairs of limits are identical to the last bit. The same six differ in each of the 20 people.

{{ differing_bounds() }}

| Reaction | Value used for PKU | Basis |
|---|---|---|
| PAH, `MAR08539` | 0.4 ± 0.2 µmol/kg/h; range 0.048 to 0.95 | classic PKU has 0.13 to 0.95 in the whole body (PMID 9637722). The lower end is 0.13 × 0.37, the share of the liver; the upper end is not scaled. The mean and the deviation inside that range are our choice |
| Transamination, `MAR06725` | 7.35 ± 3.675 µmol/kg/h; range 0 to 14.7 | (E:transaminase) at 1.2 mM of phenylalanine in plasma. That half of it runs in the liver is our judgement |
| Tyrosine uptake, `MAR09064` | 9.18 ± 0.83 µmol/min | the healthy uptake times 41.1 / 64, the ratio of tyrosine in plasma (PMID 10870846). Our judgement |
| Phenylalanine uptake, `MAR09043` | 4 to 29.05 µmol/min, no mean | no measurement found. The upper end is that of the healthy range, 11.9, plus the most that transamination can take, 14.7 µmol/kg/h = 17.15 µmol/min |
| Phenylacetate uptake, `MAR10439`, and phenylacetylglutamine output, `MAR09391` | ceilings × 2.6 | their ratio in plasma (PMC10343293) |

The rate of transamination follows Michaelis and Menten with the published V_max = 0.063 mmol/L/h and K_m = 1.37 mM (PMC8298439):

```math
r(c)=\frac{V_{\max}\,c}{K_m+c}
\qquad\text{(E:transaminase)}
```

With c = 0.06, 0.4 and 1.2 mM of phenylalanine in healthy, mild and classic plasma it gives 0.0026, 0.014 and 0.029 mmol/L/h. The table uses 1.3, 7.0 and 14.7 µmol per kg of body and hour, which corresponds to a volume of about 0.5 L/kg.

### 6.9 All cases

A case is a network with one pair of vectors l and u. Instance `{{ V }}` freezes 77. Its SHA-256 is `{{ instance() }}`.

| Cases | Number | Difference from the average liver | Purpose |
|---|---|---|---|
| `avg_healthy`, `avg_mild`, `avg_pku` | 3 | – | the main comparison, three seeds each |
| `p00_…` to `p19_…`, healthy and pku | 40 | means moved by (E:person) | spread, and training data |
| `hepg2_healthy`, `hepg2_pku` | 2 | another cell with its own measured rates (6.10) | a system with more data |
| `budget_healthy`, `budget_pku` | 2 | the same limits; the run adds a cap on the total flux (E:cap) | does the way of treating loops matter? |
| `nogenes_healthy`, `nogenes_pku` | 2 | step 2 of (A:body) is left out | does gene expression matter? |
| `wide_healthy`, `wide_pku` | 2 | w = 0.5 | does the width of the windows matter? |
| `altpku_pku` | 1 | PAH 1.8 ± 0.8 µmol/kg/h, from another study | does the PKU value matter? |
| `tyrpku_pku` | 1 | tyrosine uptake as in health | is it the uptake or PAH? |
| `gem211_healthy` | 1 | release 2.1.1 | does the release matter? |
| `loo_<reaction>` | 23 | healthy, with the measurement of one flux removed. An uptake keeps what the blood can bring, any other flux 0 to 1,000 | can the model predict it? |

For the 23 `loo` cases the nearest state is searched alone, because values shared with another case would reveal the flux that was left out. HepG2 is another network and has a search of its own (6.10).

### 6.10 HepG2

HepG2 is a line of liver tumour cells. A published study measured its growth and 23 exchanges with 95 % intervals (doi 10.1073/pnas.1919250117, 6 mM glucose).

**Algorithm (A:hepg2). Limits of the HepG2 cell.**

```text
1  release: open in every exchange, except hydroxide and the 18 exchanges that the corrections close
   uptake:  closed, except
              18 vitamins, lipids and other trace nutrients   at most 0.01 each
              water, phosphate, sulfate and Fe2+              at most 10 each
              O2                                              at most 0.5
   ATP for maintenance (MAR03964): at least 1.0
   the 24 measured rates: their 95 % intervals [lo, hi]
2  h = (hi - lo) / 2
   D* = least possible value of the largest |v_j - best_j| / h_j
   centres y: the fluxes with the least sum of those distances, each one <= 1.001 D* + 1e-6
3  window: y -+ 0.02 h, inside [lo, hi].  For the records, sd = h / 1.96
4  range of PAH that these rates force: its least and largest value, by two linear programs: [a, b]
5  PKU: PAH <= 0.03 (a + b) / 2
        phenylalanine goes back to its whole interval
        tyrosine: the lower limit becomes that of phenylalanine, so it may be taken up as fast;
        the upper limit goes back to that of its own whole interval.
        Without PAH the measured rate of tyrosine has no solution
6  step 3 of (A:body)
```

The measured rates force PAH to run between {{ "%.4f" % (1000 * json_options('hepg2_healthy')['pah_range'][0]) }} and {{ "%.4f" % (1000 * json_options('hepg2_healthy')['pah_range'][1]) }} µmol/gDW/h with these narrow windows. The ceiling on oxygen is an assumption.

### 6.11 What the limits leave

Each reaction of a case falls in one class, the first that applies. The table counts them for the cases of the average person and two variants:

{{ status_table() }}

In the liver, 5,999 reactions can carry flux, and the balances tie them together so that only 2,722 of them are free:

```math
12{,}685 = 5{,}999+8+159+1{,}569+421+1{,}780+2{,}749,\qquad
d=|K|-\mathrm{rank}(S_K)=5{,}999-3{,}277=2{,}722
\qquad\text{(E:count)}
```

### 6.12 Room

A case is usable only if a point stays away from all its nonzero limits at once. The room ζ is the largest common distance, as a share of w_j, half the width of the interval or the size of the limit, whichever is smaller. It is computed by (E:roomlp). Cases with ζ below 10⁻⁵ are refused. The 77 cases have ζ from {{ f"{cases['room'].min():.3f}" }} (`{{ cases['room'].idxmin() }}`) to {{ f"{cases['room'].max():.3f}" }} (`{{ cases['room'].idxmax() }}`).
