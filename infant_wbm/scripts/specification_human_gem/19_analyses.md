## 19. Analyses

`scripts/analyse_human_gem_sampling.py` makes the tables of `docs/plans/2026-12-25-human-gem-sampling/tables/` from the finished runs. In this section μ, σ and n are the mean, the standard deviation and the effective sample size of one flux in one run. Fluxes whose means are below 10⁻⁶ mmol/gDW/h in both runs are left out: 10⁻⁶ is the largest imbalance that a run may have.

### 19.1 Classic PKU against healthy, over people

For person k and flux j, with both livers of the same person,

```math
\delta_{kj}=\mu^{\,k,\mathrm{pku}}_j-\mu^{\,k,\mathrm{healthy}}_j,\qquad
\bar\delta_j=\frac1{20}\sum_k\delta_{kj},\qquad
\mathrm{effect}_j=\bar\delta_j\Big/\Bigl(\tfrac1{19}\sum_k(\delta_{kj}-\bar\delta_j)^2\Bigr)^{1/2}
\qquad\text{(E:effect)}
```

`people_up` and `people_down` count the people with δ above 10⁻⁹ or below −10⁻⁹. There are no p-values: the people are draws that we made, so their number is our choice and says nothing about patients.

### 19.2 Which fluxes change?

Flux j changes from run a to run b if the difference is large and is not noise:

```math
|\mu_b-\mu_a|\ \ge\ 0.1\,\max(|\mu_a|,|\mu_b|)
\quad\text{and}\quad
|\mu_b-\mu_a|\ >\ 5\sqrt{\frac{\sigma_a^2}{n_a}+\frac{\sigma_b^2}{n_b}}
\quad\text{and}\quad
\max(|\mu_a|,|\mu_b|)>10^{-6}
\qquad\text{(E:change)}
```

It counts as growth if |μ_b| > |μ_a| or if the flux turned round. In the average person a flux must pass with the same sign in three pairs of runs, seed 1 with 1, 2 with 2 and 3 with 3. The same count between two seeds of one condition measures the noise of the method. The six fluxes whose limits differ are counted apart.

### 19.3 Can a measured flux be predicted without its measurement?

For each of the 23 measured fluxes, a run without its window and range (case `loo_<reaction>`) is compared with the published mean m and deviation s:

```math
z=\frac{\mathrm{median}-m}{s},\qquad
\text{close}:\ |z|\le 2,\qquad
\text{covered}:\ q_{05}\le m\le q_{95}
\qquad\text{(E:leftout)}
```

### 19.4 Seeds and variants

```math
z_j=\frac{\mu_{a}-\mu_{b}}{\sqrt{\sigma_a^2/n_a+\sigma_b^2/n_b}},\qquad
\mathrm{RMS}=\Bigl(\frac1{|\mathcal J|}\sum_{j\in\mathcal J}z_j^2\Bigr)^{1/2},\qquad
\text{share}=\frac{\bigl|\{j:|\mu_a-\mu_b|>0.1\max(|\mu_a|,|\mu_b|)\}\bigr|}{|\mathcal J|}
\qquad\text{(E:seeds)}
```

𝒥 are the fluxes that both runs move. Two seeds of one case should give RMS ≈ 1; this tests the sampler and the effective sizes together. Between a variant and the average liver, the share says how much a choice of ours matters. The ratios μ_b/μ_a are also taken apart by the size of the flux in the base run: under 10⁻⁴, 10⁻⁴ to 10⁻³ and above 10⁻³ mmol/gDW/h.

### 19.5 Can a linear rule tell PKU from healthy?

100 draws of each of the 40 runs of people, z-scored on the training part and cut at ±10. The rule is a ridge classifier with labels y = ±1:

```math
(w,w_0)=\arg\min\ \sum_q\bigl(w^{\top}x^{(q)}+w_0-y^{(q)}\bigr)^2+100\,\lVert w\rVert^2,\qquad
\hat y=\mathrm{sign}(w^{\top}x+w_0)
\qquad\text{(E:ridge)}
```

It is tested in two ways: on a random half of the draws, and in five folds by person (k mod 5), so that no person is in both parts. Fluxes that simply repeat the inputs are removed step by step. The inputs X_in are the fluxes whose limits differ between conditions or people. For each person, the share of flux j that they explain is

```math
R_j^2=\underset{k}{\mathrm{median}}\ \frac{\lVert U_kU_k^{\top}\tilde x_{kj}\rVert^2}{\lVert\tilde x_{kj}\rVert^2}
\qquad\text{(E:explained)}
```

x̃_kj is the centred column of flux j over the 200 draws of person k, and U_k the orthonormal basis (singular values above 10⁻⁸ of the largest) of the centred inputs.

### 19.6 Can hidden fluxes be filled in?

Section [17.6](#176-the-network-that-fills-in-hidden-fluxes).

### 19.7 Tests of the network, without draws

**Impossible conversions.** Nine conversions, such as ADP + phosphate → ATP, must be impossible with every exchange closed. For the vector d of a conversion,

```math
t^*=\max\{\,t\le1:\ S\,v=t\,d,\ \ \mathrm{sign}(v)\ \text{allowed},\ v_{\mathrm{exchange}}=0\,\}
\qquad\text{(E:convert)}
```

t\* = 0 means impossible and t\* = 1 possible.

**Functions.** Human-GEM ships lists of what a cell must be able to do. For each, the exchanges are closed, the substances that may enter or leave get ranges [a, b] in the balances, and the task is met if a ≤ S v ≤ b has a solution. A few tasks must fail. H⁺ may move freely, because without that 77 correct functions fail on protons alone.

**Inborn errors.** Without an enzyme, a real fasting liver loses something that was measured in people. With the limits closed by the lost gene, the least relative change of the measured ranges that still allows a state is

```math
\min\ \sum_j(p_j+q_j)\quad\text{subject to}\quad S\,v=0,\quad
\frac{l_j}{s_j}\le\frac{v_j}{s_j}+p_j-q_j\le\frac{u_j}{s_j},\quad p,q\ge0,\qquad s_j=\max(|l_j|,|u_j|)
\qquad\text{(E:inborn2)}
```

If the sum is above 10⁻⁶, the fluxes with a change are the functions that are lost.

**Ranges.** Two linear programs without draws: the least and greatest PAH that the HepG2 rates allow with windows of k standard deviations, and the greatest VLDL output of the average healthy liver with windows of w.

### 19.8 What moves phenylpyruvate and phenyllactate?

The PKU liver of the average person is sampled again with the changes since an older instance taken back one group at a time: the corrections of the second pass, the VLDL output, and the fat store. These are short runs of 2,560 draws, enough for a mean but not judged by the limits of section 10.
