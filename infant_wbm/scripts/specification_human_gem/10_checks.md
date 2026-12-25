## 10. The checks of a run

A run is saved as valid only if every check passes. Otherwise it leaves a file `FAILED.json` and no draws. The checks ask three questions. Have the chains forgotten their start? Is the law the uniform one? Do the draws obey the balances and limits?

### 10.1 Have the chains forgotten their start?

Let y be one flux: 64 chains of 160 draws. The checks follow Vehtari et al. 2021 (doi 10.1214/20-BA1221), with ranks in place of values, so that heavy tails do no harm. With r the average rank of a draw among all Q = 10,240, from 1,

```math
z=\Phi^{-1}\Bigl(\frac{r-3/8}{Q+1/4}\Bigr)
\qquad\text{(E:rank)}
```

Each chain is cut in two, which gives 128 half chains of h = 80 draws. Let κ number them, 1 … 𝒦, with means z̄_κ and total mean z̄. The spread inside the half chains and the spread between them give R̂:

```math
W_{\mathrm{in}}=\frac{1}{\mathcal{K}(h-1)}\sum_{\kappa,s}(z_{\kappa s}-\bar z_\kappa)^2,\quad
B_{\mathrm{btw}}=\frac{h}{\mathcal{K}-1}\sum_\kappa(\bar z_\kappa-\bar z)^2
```

```math
\widehat{\mathrm{var}}=\frac{h-1}{h}W_{\mathrm{in}}+\frac{B_{\mathrm{btw}}}{h},\qquad
\hat R=\sqrt{\widehat{\mathrm{var}}/W_{\mathrm{in}}}
\qquad\text{(E:rhat)}
```

R̂ is 1 when all half chains agree. The larger of two values counts: that of y, and that of |y − median(y)|, which sees chains that differ in spread. The **effective sample size** says how many independent draws the 10,240 are worth. With the autocovariance γ_t at a distance of t draws,

```math
\gamma_t=\frac{1}{\mathcal{K}(h-1)}\sum_{\kappa}\sum_{s=0}^{h-t-1}\tilde z_{\kappa s}\,\tilde z_{\kappa,s+t},\qquad
\varrho_0=1,\quad \varrho_t=1-\frac{W_{\mathrm{in}}-\gamma_t}{\widehat{\mathrm{var}}}
```

```math
\tau=-1+2\sum_{i=0}^{i^*}P_i,\quad P_i=\min_{i'\le i}\bigl(\varrho_{2i'}+\varrho_{2i'+1}\bigr),\qquad
\mathrm{ESS}=\frac{\mathcal{K}h}{\max\bigl(\tau,\ 1/\log_{10}(\mathcal{K}h)\bigr)}
\qquad\text{(E:ess)}
```

z̃ = z − z̄_κ, and i\* is the last pair before the first one that is zero or negative.

Two more checks see what single fluxes hide:

- **Sums.** Thirteen sums over all d free fluxes, each scaled to mean 0 and deviation 1, need the same R̂ and ESS. For k = 1 … 6 and a the place in the list of free fluxes,

```math
\sum_{a=0}^{d-1}\cos\!\Bigl(\frac{2\pi k a}{d}\Bigr)\tilde x_a,\qquad
\sum_{a=0}^{d-1}\sin\!\Bigl(\frac{2\pi k a}{d}\Bigr)\tilde x_a,\qquad
\sum_{a=0}^{d-1}\tilde x_a^2
\qquad\text{(E:sums)}
```

- **Starts.** The 32 chains that began at the centre and the 32 that began near corners must have the same means. For each group, z = (x̄₁ − x̄₂) / √(s₁²/32 + s₂²/32), with s² the variance of the 32 means of chains. The table shows the root mean square and the largest |z| over the groups.

### 10.2 Is it the uniform law?

Along any direction, a uniform draw sits at a uniform place of its chord. For a direction D that the chains never used, let

```math
p=\frac{-t_{\mathrm{lo}}}{t_{\mathrm{hi}}-t_{\mathrm{lo}}}\in(0,1),\qquad
\mathbb{E}[p]=\tfrac12,\qquad 12\,\mathbb{E}\bigl[(p-\tfrac12)^2\bigr]=1
\qquad\text{(E:place)}
```

It is measured on the last 2,560 draws and 600 directions. Each direction is a sum of three vectors, taken at random from two fresh bases (noise 1.5 in place of 0.7). Their weights are normal numbers divided by the largest |D_g| / W_g of the vector, so that the three count alike. The random numbers come from `default_rng([seed, f, 77])`. The mean, the spread and their z values over chains must stay within the limits of the table.

Two direct comparisons complete it, both with a limit of 10⁻⁶ of the typical distance to the walls: the walls that the kernel uses against the limits of every reaction (`wall_error`), and the longest step along each direction of every basis against the balances (`step_error`).

### 10.3 Do the draws obey?

```math
\text{balance}=\max_{i,q}\bigl|(S\,v^{(q)})_i\bigr|,\qquad
\text{relative}=\max_i\frac{\max_q|(S\,v^{(q)})_i|}{\mathrm{mean}_q\sum_j|S_{ij}|\,|v^{(q)}_j|},\qquad
\text{violation}=\max_{j,q}\bigl(l_j-v^{(q)}_j,\ v^{(q)}_j-u_j\bigr)
\qquad\text{(E:obey)}
```

After loops are removed the same is measured again, and R̂ and ESS are computed for every remade flux that at least 1 % of the draws use.

### 10.4 Limits, and what the {{ len(done) }} runs gave

The two runs with a cap keep their loops, so the rows on loops cover the other {{ len(done) - 2 }}.

{{ checks_all() }}

Four more conditions are yes or no, and all hold: no value that is not a finite number, no flux that a chain never moves, all 10,240 programs of (E:noloops) solved, and both proofs of [7.6](#76-the-proof). In the runs with a cap no total goes above it by more than one part in 10⁹, which is the limit; the largest totals are 249.9999970 and 249.9999910.

If a check of convergence of the uniform draws fails, the chains go on with twice the spacing, up to three times. If only the remade fluxes fail to converge, the run starts again with a spacing of 60 and then 120. Neither happened.

### 10.5 What the draws are good for

With an effective size of n_eff, the mean of a flux with standard deviation σ has a standard error of σ/√n_eff. With the smallest value found, {{ f"{tests('ess_min').min():,.0f}" }}, that is {{ f"{100 / tests('ess_min').min() ** 0.5:.1f}" }} % of σ. The 5 % quantile is off by about 0.3 percentage points of probability.
