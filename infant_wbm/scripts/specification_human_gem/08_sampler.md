## 8. The sampler

### 8.1 What it must do

Every point of 𝒫 is a state of the liver that agrees with what we know. Without more knowledge none is preferred, so the draws must follow the uniform law (E:uniform). The sampler is a Markov chain: a point moves inside the body by random steps, and after enough steps its position no longer depends on where it started. The code is `sampling/sparse_chr.py`, with the inner loop in `sampling/_sweeps.cpp`.

### 8.2 One step

A **direction** D ∈ ℝᴳ says how the groups change together without breaking a balance. For a basis with free groups F and dependent groups E, direction a changes free group a by 1 and the dependent ones by column a of the table T:

```math
D_{F_a}=1,\qquad D_{F_{a'}}=0\ (a'\ne a),\qquad D_{E}=T_{\cdot a}
\qquad\text{(E:step)}
```

From the point x the line x + t D stays inside the body for t between two ends:

```math
t_{\mathrm{lo}}=\max\Bigl\{\max_{D_g>0}\frac{L_g-x_g}{D_g},\ \max_{D_g<0}\frac{U_g-x_g}{D_g}\Bigr\},\qquad
t_{\mathrm{hi}}=\min\Bigl\{\min_{D_g>0}\frac{U_g-x_g}{D_g},\ \min_{D_g<0}\frac{L_g-x_g}{D_g}\Bigr\}
\qquad\text{(E:chord)}
```

The step goes to a uniform point of this chord:

```math
x\leftarrow x+t\,D,\qquad t=t_{\mathrm{lo}}+(t_{\mathrm{hi}}-t_{\mathrm{lo}})\,U,\qquad U\sim\mathrm{Uniform}[0,1)
\qquad\text{(E:move)}
```

### 8.3 Why the draws are uniform

**Claim.** If x is uniform on the body and D is chosen without looking at x, the new point is uniform too.

**Proof.** Split the body into the parallel chords of direction D. Given its chord, a uniform x is uniform on it, because equal lengths of a chord carry equal volume. (E:move) replaces the place on the chord by a new uniform place on the same chord. Neither the law of the chord nor the law on the chord changes. ∎

A mixture of such steps, or one after another, keeps the uniform law as well. The d directions of one basis span all the ways in which the body can move, and the body is convex with an interior. So the chain can reach every part of it, and the uniform law is the only one that it keeps. From any start the chain approaches that law.

The argument needs one condition: the directions, their order and their number must not depend on the present point. That is why everything learned from the pilot runs is frozen before the draws begin.

The random order of the directions is a matter of speed, not of the law. A fixed order keeps the uniform law too, but sums of many fluxes then mix hundreds of times more slowly than single ones. An early version had this fault, and the check of the sums (E:sums) now guards against it.

### 8.4 Good directions

A step is short if D pushes one group hard against a near wall. In units of the typical distance to the walls, W_g, the coefficient of dependent group i in direction a is |T_ia| W_{F_a} / W_{E_i}. Exchanging a free group with a dependent one changes all of them. With p the row of the largest coefficient in column a, one exchange (a pivot) is

```math
f_i=\frac{T_{ia}}{T_{pa}},\quad
T_{ic}\leftarrow T_{ic}-f_i\,T_{pc}\ (c\ne a),\quad
T_{ia}\leftarrow f_i\ (i\ne p),\quad
T_{pc}\leftarrow-\frac{T_{pc}}{T_{pa}}\ (c\ne a),\quad
T_{pa}\leftarrow\frac{1}{T_{pa}}
\qquad\text{(E:pivot)}
```

**Algorithm (A:basis). One basis.**

```text
input   first table T with free and dependent groups; widths W; noise 0.7
W_g <- W_g exp(0.7 e_g), e_g ~ N(0, 1)                      a different basis for every noise
repeat up to 60 times:
    for each column a:
        p <- row with the largest |T_ia| W(free a) / W(dependent i)
        if that is above 2 and fewer than 20,000 exchanges were made: exchange a and p by (E:pivot),
            and set to exactly 0 each difference below 1e-11 of the larger of its two terms
    stop when a pass exchanges nothing
output  d directions (E:step), whose steps are all of a similar relative size
```

After the exchanges no coefficient is above 2 (`exchange` in the table of section 10). A direction of the healthy average liver touches 13 of the 4,037 groups in the median, 128 on average and 593 at most. Twelve bases give 12 × 2,722 = 32,664 directions. Different bases move along different combinations, which helps where one basis is slow.

### 8.5 A whole run

**Algorithm (A:run). 10,240 draws of one case.**

```text
input   prepared body (section 7), seed, fingerprint f
rng <- default_rng([seed, f])
slack(states): for each group, W_g = median of min(x_g - L_g, U_g - x_g),
               but at least a thousandth of the standard deviation of x_g

1  corners:   32 vertices of the body, each the solution of min g·x with g ~ N(0, I)
              over the scaled fluxes of K
2  centre:    steps 2 to 6 of (A:prepare) again, with the widths omega at the point
              0.9 (mean of the corners, cut to the limits) + 0.1 v°
3  pilot 1:   16 chains, all from the centre
              part 1: 30 draws, 10 sweeps apart, on the first basis
                      slack(the last 20) -> 4 bases by (A:basis)
              part 2: 40 draws more, 10 sweeps apart, on those 4;  the first 10 are dropped
              centre again as in step 2, now at the mean of the other 30 draws
4  pilot 2:   the same two parts with 64 chains;  W <- slack(its 30 × 64 = 1,920 states)
5  bases:     12 by (A:basis) with these W. From here on nothing changes any more
6  starts:    chains 0-31 at the centre
              chains 32-63 at the corners, pulled towards the centre by the first share of
              0.001, 0.003, 0.01, 0.03, 0.1, 0.3 that lies strictly inside
7  burn-in:   2,000 sweeps per chain, thrown away
8  draws:     160 per chain, one every 30 sweeps
9  checks of section 10. If a check of convergence fails, go on from the last state with twice
   the spacing, three times at most
output  x (160 × 64 × G) and v = t0 + N z
```

A **sweep** is one step along each of the d directions of one basis. A liver run takes 64 × (2,000 + 160 × 30) × 2,722 ≈ 1.18·10⁹ steps after the pilots. All 83 runs passed at the first spacing.

Draw s of chain c is row 64 s + c of the files. After each draw the dependent groups are computed again from the free ones, so rounding does not build up.

### 8.6 The inner loop

Eight chains share a thread and two registers of the processor (AVX2, four numbers each). They use the same directions in the same order and have different random numbers and positions.

**Algorithm (A:sweep). Sweeps of eight chains.**

```text
input   x (G × 8), directions stored as lists (group i, value D_i) with the positive values first,
        the sequence of bases of this block of sweeps, nine random states
order <- 0, 1, ..., d - 1
for each sweep:
    b <- the next basis of the sequence
    for i = d - 1 down to 1:  swap order[i] with order[floor(U (i + 1))]        U from the ninth state
    for a in order:
        hi <- +1e300; lo <- -1e300                                              8 chains at once
        for each (i, D_i) of direction (b, a):
            far, near <- (U_i, L_i) if D_i > 0 else (L_i, U_i)
            hi <- min(hi, (far - x_i) · (1 / D_i));   lo <- max(lo, (near - x_i) · (1 / D_i))
        t <- lo + (hi - lo) · uniform() if hi > lo, else 0
        for each (i, D_i):  x_i <- fma(t, D_i, x_i)                     one rounding: x_i + t D_i
```

A block is the burn-in or the sweeps between two stored draws, so `order` starts again from 0, 1, … after every stored draw.

### 8.7 Random numbers

NumPy's `default_rng` (PCG64) makes the numbers of the preparation. Inside the loop each chain has a small generator of its own, xorshift64\*, with a state of 64 bits:

```math
z\leftarrow z\oplus(z\gg12),\quad z\leftarrow z\oplus(z\ll25),\quad z\leftarrow z\oplus(z\gg27),\quad
U=2^{-53}\Bigl\lfloor\frac{(2685821657736338717\,z)\bmod 2^{64}}{2^{11}}\Bigr\rfloor
\qquad\text{(E:xorshift)}
```

Stage number k of a run has the entropy (seed, f, k). Stages 1 and 2 are the two parts of pilot 1, 3 and 4 those of pilot 2, 5 the draws, and 6 to 8 the continuations, if there are any. `SeedSequence` splits the entropy into independent streams, one per group of 8 chains: two in pilot 1 and eight in the others. A stream is a `default_rng` and draws, in this order:

1. nine states with `integers(1, 2**63, 9)`: eight for the chains and one for the order of the directions;
2. before each block of sweeps, its sequence of bases with `integers(0, B, sweeps)`, where B is 1, 4 or 12.

### 8.8 Same input, same bytes

- The stream of a group of chains does not depend on which thread runs it, so any number of threads gives the same file.
- The compiled kernel uses `-O3 -march=native -std=c++20 -ffp-contract=off` and explicit fused multiply-add. A second version in Numba gives the same bits, and it takes over when there is no compiler.
- The record of each run keeps the SHA-256 of its files. Repeating a run on another machine gives the same bytes only if the processor supports the same instructions and the libraries have the versions of [section 23](#23-how-to-rebuild-it). Otherwise it gives other draws of the same law.

### 8.9 A cap on the total flux

The two `budget` runs do not remove loops afterwards. They keep them small with one more limit:

```math
\sum_{j=0}^{n-1}w_j\,|v_j|\le R_{\max}=250\ \mathrm{mmol/gDW/h},\qquad
w_j=0\ \text{for exchanges and totals},\quad w_j=1\ \text{otherwise}
\qquad\text{(E:cap)}
```

The cap bounds the loops but does not stop them: the draws fill the room that it leaves. In the healthy liver the total is 249.8 on average, and 241 of it runs in the reactions that can loop. Without loops the average total is 13.6.

The body stays convex, so (E:move) stays valid with shorter chords. A group has the weight w_g = Σ w_j |α_j| over its members j. Along a direction the change of the total, f(t) = Σ_g w_g (|x_g + t D_g| − |x_g|), is convex and piecewise linear. With R = R_max minus the present total, the upper end of the chord comes from Newton steps, which reach the crossing from outside:

```math
t\leftarrow\max\Bigl(0,\ t-\frac{f(t)-R}{f'(t)}\Bigr)\quad\text{while}\quad f(t)>R+10^{-13}\sum_g w_g|x_g|+10^{-11}R
\qquad\text{(E:newton)}
```

at most 200 times, and the lower end in the same way. The sum over g in the last formula takes the groups of the direction.

Three steps of (A:run) change under a cap. Step 2 uses the point (1 − a) v_least + a v° instead, where v_least is the state with the least total and a = min(½, ½ (R_max − total of v_least) / (total of v° − total of v_least)). The widths W_g are cut to the standard deviation of x_g, because the cap stops most fluxes long before their walls. In step 6 the corners are pulled towards the centre until their total is 0.1 % under the cap. 250 is about {{ f"{250 / check('budget_healthy_s1')['total_least']:.0f}" }} times that least total.

### 8.10 A second sampler, for contrast

`sampling/billiard.py` moves draws along straight lines that reflect on the walls like light on a mirror. This also keeps the uniform law, and it shares neither directions nor kernel with the first sampler. Each path starts in a random direction in coordinates where the draws look round, and its length is random. 360 draws are moved along 4 paths each. If the draws were not uniform, their means would drift. It compares five functions of every group (value, square, size, sign, distance to the nearest wall) before and after, and it is part of the tests of the code.

### 8.11 Why this method

General samplers take dense directions, so each step touches thousands of fluxes and is stopped by the nearest wall. Here half of the directions touch 13 groups or fewer, and the bases are chosen so that the steps are long. The idea of choosing by slack, freezing and mixing bases comes from network tomography (Hazelton 2015, doi 10.1214/15-AOAS805; Hazelton et al. 2021, doi 10.1093/biomet/asaa083), and the exchange of rows and columns to keep coefficients small from linear programming (Schork and Gondzio 2020).
