## 7. Preparing the polytope

The limits of a case define the polytope 𝒫 of (E:polytope) by 12,685 pairs of limits and 8,354 balances. Most reactions cannot move, many move together, and the units of the fluxes span nine powers of ten. This step turns 𝒫 into an equivalent body with 2,722 free coordinates and proves that the two are the same. The code is `sampling/polytope.py`.

### 7.1 Scaling

Linear programs need numbers of similar size. The matrix is multiplied by a positive factor e_i for each row and s_j for each column:

```math
A=\mathrm{diag}(e)\;S\;\mathrm{diag}(s),\qquad x_j=\frac{v_j}{s_j},\qquad S\,v=0\iff A\,x=0
\qquad\text{(E:scaling)}
```

Rounds 1 to 20 divide each row by the geometric mean of its nonzeros, and then each column by its own. Rounds 21 to 30 divide rows and columns at once by the square root of their largest entry, so that this entry tends to 1. The scaling changes no answer, only the accuracy.

### 7.2 Reactions that are always zero

A one-way reaction may be open and still never run, because nothing can use what it makes. Let O be the reactions with a limit at zero, σ_j = +1 if l_j = 0 and σ_j = −1 if u_j = 0. One linear program finds all of them at once:

```math
\max\ \sum_{j\in O}t_j\quad\text{subject to}\quad A\,x=0,\quad \sigma_j x_j\ge t_j,\quad 0\le t_j\le 1\ \ (j\in O)
\qquad\text{(E:cone)}
```

Other limits are left out. The feasible x form a cone: any two can be added and any one can be enlarged. So a reaction that can move at all reaches t_j = 1, and the others stay at 0. The program ends with t_j near 0 or near 1, and it is refused if any value lies between 10⁻⁶ and 0.99. The reactions with t_j ≤ 0.5 form the set Z, the others the set K.

A two-way reaction can also be held at zero by the balances alone. These show up as zero rows of the null space (7.4) and were closed when the case was built (6.3).

### 7.3 A point well inside

```math
\zeta=\max\ z\le 1\quad\text{subject to}\quad S\,v=0,\quad
\frac{v_j-l_j}{w^l_j}\ge z\ (l_j\neq 0),\quad \frac{u_j-v_j}{w^u_j}\ge z\ (u_j\neq 0),\quad
\sigma_jv_j\ge 0\ (j\in O)
\qquad\text{(E:roomlp)}
```

with w = min(half the width of the interval, the size of the limit). ζ is the room of the case, and a case with ζ < 10⁻⁵ is refused. Let v¹ be its solution and v² the solution of (E:cone). Then v° = v¹ + ε v² is strictly inside every limit, where ε is half of the largest step that keeps the nonzero limits, or 1 if none stops it.

Each program is solved with HiGHS on one thread: the simplex method with tolerances of 10⁻⁹, and if it does not finish, an interior-point method with crossover, 300 s at most.

### 7.4 The free fluxes

Gauss–Jordan elimination on the columns K splits them into dependent fluxes, one per independent balance, and free ones:

```math
v_K=t_0+N\,z,\qquad N\in\mathbb{R}^{|K|\times d},\qquad d=|K|-\mathrm{rank}(S_K)
\qquad\text{(E:nullspace)}
```

z holds the free fluxes themselves, so N has a 1 in the row of each free flux. Which fluxes become free is a matter of choice, and the choice matters for speed: a move is limited by the narrowest flux that it touches. Each flux gets a width at the current point v:

```math
\omega_j=\Bigl[(v_j-l_j)^{-2}+(u_j-v_j)^{-2}\Bigr]^{-1/2}
\qquad\text{(E:width)}
```

The elimination takes columns by decreasing ω_j / s_j, so wide fluxes become dependent and narrow ones stay free.

**Algorithm (A:prepare). From limits to a basis.**

```text
input   S, l, u. Refused: NaN; l > u; a limit with 0 < |limit| < 1e-12; an interval narrower than 1e-9 of its limits
1  scale the matrix (E:scaling); solve (E:cone) -> K, Z; solve (E:roomlp) -> room, v°
2  numeric elimination of A on the columns K, in floating point:
       columns by decreasing omega/s; in a column, the pivot is the largest entry of the rows left; none above 1e-9: free
       after each subtraction a - g, a result below 1e-11 max(|a|, |g|) is set to exactly 0
3  the same elimination, with the dependent fluxes of step 2, in whole numbers modulo the prime p = 2,147,483,629:
       coefficients as the exact decimals of the model; pivot = the row with fewest entries; inverse a^(p-2) mod p
       -> exact rank, exact pattern of zeros of N, rows of N that are proportional to one another
   refused if those fluxes depend on one another, or if an independent balance is left over
4  delete the entries of N that step 3 proves to be zero. Their largest effect is kept as `debris`; refused above 1e-6
5  t0: zero in instance v2, where no flux is fixed at a value other than zero. In general, a sparse LU solution with
   three rounds of refinement
6  groups (7.5); centre = the first mix p v° + (1 - p) v, p in {0, 0.1, 0.3, 0.6, 0.9, 1}, strictly inside all intervals
output  K, Z, N, t0, groups with their intervals, centre
```

### 7.5 Groups of proportional fluxes

In an unbranched pathway all fluxes are the same number up to a factor. Two fluxes belong to one group g when their rows of N have the same pattern and the same ratios modulo p. Within a group,

```math
v_j=\alpha_j\,x_g+\beta_j,\qquad
L_g=\max_{j\in g}\min\Bigl(\tfrac{l_j-\beta_j}{\alpha_j},\tfrac{u_j-\beta_j}{\alpha_j}\Bigr),\quad
U_g=\min_{j\in g}\max\Bigl(\tfrac{l_j-\beta_j}{\alpha_j},\tfrac{u_j-\beta_j}{\alpha_j}\Bigr)
\qquad\text{(E:group)}
```

x_g is the flux of one member, a free one if there is any. The 5,999 fluxes of the liver form 4,037 groups, 2,722 of them free. The sampler works on groups and never repeats a wall.

### 7.6 The proof

Rounding could hide an error in either list, so both are proven with fractions of whole numbers, without rounding.

**The set Z is right.** The dual solution of (E:cone) gives a vector y ∈ ℚᵐ, corrected to exact fractions, with

```math
(y^{\top}S)_j=0\ \ (j\in K),\qquad \sigma_j\,(y^{\top}S)_j>0\ \ (j\in Z)
\qquad\text{(E:certificate)}
```

For every feasible v, 0 = yᵀS v = Σ_{j∈Z} (yᵀS)_j v_j. Each term is a product of two numbers of equal sign, so it is at least 0. A sum of such terms is zero only if each one is, and therefore v_j = 0 for every j in Z. ∎

**The set K is right.** Take the free fluxes at the centre as exact fractions, solve the dependent ones exactly, and check that every balance is exactly 0 and that every flux in K is strictly between its limits. Such a point exists, so no flux of K is stuck at a limit, and around it all d free fluxes can move. ∎

**The dimension.** Columns that are independent modulo p are also independent over the fractions, so d ≤ |K| − rank_p(S_K) is a theorem. Equality could only fail if p divided certain determinants of S. In that case the free fluxes would obey one more equation, which the exact point above, with 2,722 unrelated values, would violate. It does not. So the dimension is certain for all practical purposes, though this last step is not a formal proof.

Both proofs run again in every one of the 83 runs (`proof_dual` and `proof_interior` in the record of the run).

### 7.7 Fingerprint

The first 8 bytes of the SHA-256 of S, l and u, read as a whole number, name the polytope. The fingerprint enters every random seed (8.5), so two cases never share random numbers even with the same seed.
