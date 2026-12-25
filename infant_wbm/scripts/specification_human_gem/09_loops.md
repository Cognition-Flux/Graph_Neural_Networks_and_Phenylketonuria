## 9. Removing loops

### 9.1 The problem

Some reactions can run in a circle, A → B → C → A, and end where they began. Nothing drives such a circle, so a cell cannot keep it going. The balances allow it all the same, at any speed up to the general limit of 1,000. In a uniform draw these reactions have fluxes in the hundreds that mean nothing.

The reactions that can take part are those that can carry flux with every exchange closed. The set is found with the tools of section 7, keeping only the signs of the limits:

```math
J=\bigl\{\,j:\ \exists\,w,\ S\,w=0,\ w_j\ne 0,\ w_i=0\ (i\ \text{exchange}),\ \mathrm{sign}(w)\ \text{allowed}\,\bigr\}
\qquad\text{(E:loopset)}
```

In the liver |J| = 1,815, and loops span a space of dimension 1,248. Almost half of the 2,722 free fluxes are therefore loops.

### 9.2 The remedy

In each draw the fluxes outside J stay as they are. Those inside are replaced by the smallest ones that do the same net work:

```math
F_J=\arg\min_{w}\ \sum_{j\in J}\omega_j\,|w_j|
\quad\text{subject to}\quad S_J\,w=b,\quad l_J\le w\le u_J,\qquad
b=-S_{\bar J}\,v_{\bar J}
\qquad\text{(E:noloops)}
```

J̄ are the reactions outside J. ω_j = 1 + 0.01 U_j, with U from `default_rng(11)`, the same in all draws. These weights break ties between equal routes, so that the answer does not depend on the solver. A circle added to w only makes the sum larger, so the smallest solution has none.

**Algorithm (A:loops). Remove loops.**

```text
input   S, l, u, draws v (n × 10,240), J
b <- -S_rest v_rest, on the balances that J touches
Q <- orthonormal basis of {y : y S_J = 0};  b <- b - Q Qᵀ b          what no loop flux can balance: rounding only
     refuse the run if this moves a balance by more than 1e-10
split w = w⁺ - w⁻ with w⁺, w⁻ >= 0; solve in µmol, simplex with tolerances 1e-9
64 fixed blocks of 160 draws; inside a block each program starts from the solution of the one before
values below 1e-9 become 0; the rest is cut to the limits
```

The blocks are fixed so that the result does not depend on the number of threads.

### 9.3 What the result is

- For j outside J, F_j = v_j is a uniform draw.
- For j in J, F_j depends only on the fluxes outside J. It is the least flux that the rest of the network asks for, and not a uniform sample of the loop.
- Of the 1,815 reactions, about 550 are used in at least 1 % of the draws, and most others are zero in all of them. The largest flux falls from 1,000 to {{ f"{check('avg_healthy_s1')['loops_largest']:.2f}" }} mmol/gDW/h in the healthy average liver.
- The file keeps both: `flux` without loops, and `flux_uniform` with the uniform draws of J.
- With the minimum of (E:noloops) a reaction inside J never runs against a parallel one. If real enzymes do run such futile cycles, they are not in F.
