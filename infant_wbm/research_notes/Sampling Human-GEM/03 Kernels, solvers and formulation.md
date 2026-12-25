# Kernels, solvers and formulation

Notes of the planning session of 25 December 2026, rendered from the agents' structured answers. They record what was read and measured before the code of this project existed; where a later run differs, the report in `reports/` is right.

Measurements on this project's models: solvers, linear-algebra libraries, processor and graphics-card kernels, and the formulation of the problem.

## solvers

### Frameworks

- **HiGHS (Python package highspy)**
  - version date: 1.16.1 of 2 December 2026 on PyPI. This is the installed version.
  - licence: MIT. The project page puts the build that includes the optional HiPO code under Apache 2.0.
  - what it is: An open-source solver for linear programs, integer programs and convex quadratic programs. It contains dual and primal simplex, the interior-point code IPX, the newer interior-point code HiPO, the first-order codes cuPDLP-C and HiPDLP, branch and bound, and an active-set method for quadratic programs.
  - install here: It is already installed in both Python 3.12 environments. HiPO is missing: the installed build returns an error when the solver option is set to hipo. The project page gives the route pip install highspy[extras], which adds the package highspy-extras 1.16.1. I did not install it, so HiPO is not measured. The first-order codes run on an NVIDIA card only after a local build with CMake and the CUDA compiler, and both are missing here.
  - fit by part: P1: useful. IPX without crossover found the certified set of always-tight bounds on both models (225 and 661 bounds), and the capped slacks jumped from about 4e-14 to 1.0 with nothing in between. P2: not useful, because the analytic centre has logarithms in its objective and HiGHS accepts only linear and quadratic objectives. P3 and P4: not useful, because they contain no optimisation problem. Flux variability: useful, with primal simplex instead of the default dual simplex. Loopless limits: useful, because its integer solver proved 13 of 13 localised programs optimal. Minimum-norm quadratic programs: correct but slow (19.7 s against 0.18 s with PIQP). Whole-body size: uncertain. IPX had not converged on P1 after 140 s and 33 iterations, and the project's own register (entries D3, D8, D9 and D11) lists whole-body linear programs that HiGHS did not finish. HiPO is the untested option for that size.
  - published evidence: The HiGHS page says of its first-order codes: 'On a CPU, they are unlikely to be competitive with the HiGHS interior point or simplex solvers.' My measurements agree. The HiPO paper (https://arxiv.org/html/2508.04370) states: 'For small instances, IPX is clearly the winner; however, for larger sizes, HiPO outperforms IPX by one order of magnitude.' Mittelmann's page for finding a feasible primal-dual point (18 December 2026, https://plato.asu.edu/ftp/lpfeas.html) gives HiGHS 1.16.1 a scaled mean time of 13.5 with 53 of 65 programs solved, against 1 with 65 of 65 for COPT.
  - verdict: use_now
  - reason: It is installed, free, and the only one of the four methods I ran on both models that finished P1 correctly on both. The gains come from settings and from how it is used: primal simplex when only the objective changes, skipping programs whose answer is already known, and smaller loopless constraints. The project's HighsSession already offers primal simplex as method='primal' (infant_wbm/src/pku_wbm/lp/solvers.py, line 87). Its use_simplex() note recommends dual simplex for every small change, which is right after a bound change but slow after an objective change. Every HiGHS call in one process must ask for the same number of threads (project register, entry D10).
  - url: https://ergo-code.github.io/HiGHS/dev/solvers/
  - quote: For small LPs, IPX is often faster than HiPO. However, as problem size grows, HiPO becomes more efficient, and its advantage can be more than an order of magnitude.
- **PIQP**
  - version date: 0.8.2 of 16 December 2026 on PyPI. Version 0.8.1 of 30 November 2026 is installed here.
  - licence: BSD 2-Clause.
  - what it is: An open-source interior-point solver in C++ for dense or sparse convex quadratic programs with linear equalities, inequalities and bounds.
  - install here: Version 0.8.1 is already installed in both Python 3.12 environments. Nothing is missing.
  - fit by part: P1: only as a fast first try. It took 0.39 s on the project model and found the same 225 bounds, but on Human-GEM it stopped at its iteration limit with 9 wrong bounds. It does report that failure in its status. P2: not useful, because it has no exponential cone. P3 and P4: not useful, because they contain no optimisation problem. Flux variability: not useful, because an interior-point method cannot restart from the previous simplex basis. Loopless limits: not useful, because it has no integer variables. Minimum-norm quadratic programs at cell size: the fastest solver that I measured at a tolerance of 1e-8. Whole-body size: poor. My P1 run still had a relative gap of 0.2 after 176 s, and the project's register (entry D2) records that it stalls on the minimum-norm program of the male whole-body model on day 1.
  - published evidence: The abstract of the PIQP paper (https://arxiv.org/abs/2304.00290) says that the algorithm 'can handle ill-conditioned convex QP problems without the need for linear independence of the constraints'. The authors also claim state-of-the-art speed on the Maros-Meszaros test set. The Mittelmann pages that I read do not list PIQP, so I found no independent benchmark.
  - verdict: use_now
  - reason: Use it for cell-size minimum-norm quadratic programs. At a tolerance of 1e-8 it was about three times faster than Clarabel with the same objective. At 1e-10 the advantage fell to 1.8 times on the project model and was lost on Human-GEM. The gain is a few tenths of a second per program, so it matters only when many are solved. Accept a result only when the status is PIQP_SOLVED, and do not rely on PIQP for P1.
  - url: https://github.com/PREDICT-EPFL/piqp
  - quote: PIQP is a Proximal Interior Point Quadratic Programming solver
- **Clarabel (Clarabel.rs with its Python package)**
  - version date: 0.11.1 of 11 June 2025 on PyPI, still the newest release on 25 December 2026. This is the installed version.
  - licence: Apache 2.0.
  - what it is: An open-source interior-point solver, written in Rust and separately in Julia, for convex problems with quadratic objectives and with linear, second-order, exponential, power and semidefinite constraints.
  - install here: It is already installed in both Python 3.12 environments with two linear solvers, QDLDL and faer. The MKL and Panua linear solvers are not available in this build. The GPU version (arXiv 2412.19027) is, to my knowledge, written in Julia, and Julia is missing here.
  - fit by part: P1: correct on the project model (2.6 s, the same 225 bounds), but wrong on Human-GEM in every setting that I tried. With default settings it ended as AlmostSolved with 39 or 40 wrong bounds and no clean gap. With the fluxes divided by 1000 it reported Solved, yet its objective was 24,753 instead of 24,819 and one bound was wrong. P2: possible, with two exponential cones per flux. On the project model it took 1.2 s and ended 5.8e-6 to 7.9e-5 from the centre, so it was about half as fast as our Newton with a sparse factor, and less accurate. On Human-GEM it failed in three different scalings. P3 and P4: not useful, because they contain no optimisation problem. Flux variability: not useful, because it cannot restart from a simplex basis. Loopless limits: not useful, because it has no integer variables. Minimum-norm quadratic programs: correct, 0.4 to 0.8 s at cell size. Whole-body size: the project already uses it for the whole-body minimum-norm programs (median 156 s with six processes, from the project's records), and it was the closest to finishing the whole-body P1 when I stopped it.
  - published evidence: The authors' paper (https://arxiv.org/html/2405.12762v1) reports these scaled mean times at full accuracy on the feasible NETLIB linear programs: 1.0 for Clarabel in Rust, 1.2 for MOSEK, 1.3 for Gurobi and 1.79 for HiGHS, with 0.9 % of the programs unsolved by Clarabel. The source files in that test are at most 2.5 MB. On 39 exponential-cone programs it reports 1.45 with 2.6 % unsolved, against 1.0 and none unsolved for MOSEK, and says: 'For these problems our implementation has broadly similar performance to Mosek'. The Mittelmann pages that I read do not list Clarabel.
  - verdict: use_as_cross_check
  - reason: It is the right independent check for the quadratic programs and for P1 on the project model, but it is not reliable on Human-GEM, whose coefficients reach 77,243. P1 must never accept the status AlmostSolved. The project's solve_qp accepts it on purpose (infant_wbm/src/pku_wbm/lp/qp.py, line 153), so P1 must not reuse that rule.
  - url: https://clarabel.org/stable/
  - quote: Clarabel is an interior point numerical solver for convex optimization problems using a novel homogeneous embedding.
- **NVIDIA cuOpt**
  - version date: 26.10.1 of 12 November 2026 on PyPI.
  - licence: Apache 2.0.
  - what it is: An open-source GPU solver for linear, quadratic, second-order cone and integer programs. It has a first-order method (PDLP), a barrier method, a dual simplex and a crossover step.
  - install here: The requirements page (https://docs.nvidia.com/cuopt/user-guide/latest/system-requirements.html) asks for a card of the Volta generation or newer (compute capability 7.0 or more), CUDA 12.0 or newer, driver 525.60.13 or newer (580.65.06 or newer for CUDA 13.0), Python 3.11 to 3.14, glibc 2.28 or newer, OpenSSL 3 and 100 GB of free disk space. It recommends an H100 and states no minimum card memory. This machine meets every one of these: compute capability 8.6, driver 595.112.07, Python 3.12, glibc 2.43, OpenSSL 3.5.5 and 876 GB free. So cuOpt should run on the RTX 3060 with 12 GB, but I did not install or run it. The route is pip install cuopt-cu13 in an environment of its own, because that package requires numba below 0.65 and the project uses numba 0.68.1.
  - fit by part: P1 at cell size: not worth it. I estimate about 3.3 s on this card for the project model (45,160 first-order iterations at my measured 73 microseconds each), which is no better than HiGHS and about eight times slower than PIQP. P2: not possible directly, because the documentation lists quadratic and second-order cone problems and no exponential cone. P3 and P4: not useful, because they contain no optimisation problem. Flux variability: not useful, because the programs are small and gain from warm starts, and the documentation says 'BatchSolve is deprecated and will be removed in a future release.' Loopless limits: not useful, because the integer solver is in beta and 'Proving feasible solutions optimal remains under active development.' Minimum-norm quadratic programs: the barrier method accepts them, but crossover does not. Whole-body size: the only place where it could help, above all for linear programs that HiGHS does not finish.
  - published evidence: Accuracy: the documentation says 'PDLP solves to 1e-4 relative accuracy by default.' and 'Barrier solves to 1e-8 relative accuracy by default.' Its FAQ adds: 'For PDLP, 1e-2 relative tolerance is low accuracy, 1e-4 is regular, 1e-6 is high, and 1e-8 is very high.' Barrier with crossover exists for linear programs: 'Enable crossover to obtain a highly accurate basic solution from a barrier solution.' Crossover and the residual check per constraint are both off by default. Mittelmann's page (18 December 2026) gives cuOpt 26.10 a scaled mean of 1.37 with 62 of 65 programs solved, on a B200 card with 180 GB. For metabolic models, the gpuGEM paper (https://arxiv.org/html/2610.24106, RTX A4500 card, cuOpt 26.6.0) reports that it was 8.0 times faster than the faster HiGHS method and 1.7 times faster than Gurobi on the Harvey whole-body model, but faster than Gurobi on only three of ten models. On eight of those ten models the objective is fixed by its own bounds, so they test feasibility only. The paper warns: 'Default cuOpt settings failed to converge or exceeded the predefined feasibility criterion on several benchmark models.' Switching off the residual check per constraint 'returned 372,156 mass-balance violations'. An open issue of 18 December 2026 (https://github.com/NVIDIA/cuopt/issues/2465) reports that the barrier method of 26.10.1 diverges on a linear program that 26.8.0 solves.
  - verdict: only_for_larger_models
  - reason: This card is slow in double precision: I measured 177 billion operations per second for a matrix product, against 253 on eight processor threads. The cell-size programs already take a few seconds or less on the processor. A trial makes sense only for whole-body linear programs, with double precision, tolerances of 1e-8, the residual check per constraint switched on, and our own check of the largest |S v - b|.
  - url: https://docs.nvidia.com/cuopt/user-guide/latest/convex-features.html
  - quote: PDLP solves to 1e-4 relative accuracy by default.
- **SCS**
  - version date: 3.4.0 of 17 December 2026 on PyPI.
  - licence: MIT.
  - what it is: An open-source first-order solver, based on operator splitting, for convex problems with quadratic objectives and with linear, second-order, exponential, power and semidefinite cones.
  - install here: It is not installed. A ready wheel for Python 3.12 exists on PyPI, so pip install scs would be enough. I did not install or measure it.
  - fit by part: P1: not useful. Its default tolerance of 1e-4 is a hundred times looser than the 1e-6 threshold that separates the bounds. I measured two other first-order methods instead. On the project model they needed 45,160 and 68,800 iterations and 12 to 14 s, and one of them found no solution on Human-GEM in 55 s. P2: its exponential cones can express the analytic centre, but I expect a less accurate centre than our Newton gives in half a second (estimate, not measured). P3 and P4: not useful, because they contain no optimisation problem. Flux variability: not useful, because it can restart from an earlier solution but not with the accuracy of a simplex basis (estimate). Loopless limits: not useful, because it has no integer variables. Minimum-norm quadratic programs: possible, but PIQP and Clarabel already reach a tolerance of 1e-8 in under a second. Whole-body size: not tested.
  - published evidence: The project page states: 'At its default tolerance of 10^-4, SCS verifies 39 of the 40 largest QPs (Maros-Meszaros and QPLIB), 27 of Hans Mittelmann's 37 large LPs and, with the cuDSS GPU backend, 85 of the 89 largest LPs (Kennington and MIPLIB 2017 relaxations).' These are the authors' own results. They show strength at moderate accuracy on large problems, which is not what these parts need.
  - verdict: not_useful_here
  - reason: Every optimisation part here needs high accuracy on medium-size problems, and interior-point or simplex methods already deliver that in seconds. SCS would add a package without a part where it is likely to win.
  - url: https://www.cvxgrp.org/scs/
  - quote: SCS (Splitting Conic Solver) is a numerical optimization package for solving large-scale convex quadratic cone problems.
- **JuMP**
  - version date: 1.33.0 of 12 December 2026, from the project's release notes.
  - licence: MPL 2.0. The solvers that it calls have their own licences.
  - what it is: A language for writing optimisation models in Julia. It does not solve anything itself: it passes the model to a solver such as HiGHS, Clarabel, SCS or cuOpt.
  - install here: Julia is missing here, so Julia, JuMP and a bridge to Python would all have to be added. I did not install or measure it.
  - fit by part: P1, P2 and the minimum-norm quadratic programs: no gain, because the run time is that of the solver underneath, and we already call those solvers directly from Python. P3 and P4: not useful, because they contain no optimisation problem. Flux variability and loopless limits: no gain, because the speed-up comes from changing one cost in a live solver session, which highspy already allows. Whole-body size: no gain, for the same reason.
  - published evidence: The project page describes a modelling language and not a solver, so there is no speed benchmark to compare. It adds: 'JuMP is typically used in conjunction with solver packages and extensions which have their own licences.'
  - verdict: not_useful_here
  - reason: It would add a second language and a bridge without making any part faster. It would be a reasonable choice only for a new project written in Julia.
  - url: https://jump.dev/JuMP.jl/stable/
  - quote: JuMP is a domain-specific modeling language for mathematical optimization embedded in Julia.
- **Commercial solvers: COPT, MOSEK and Gurobi**
  - version date: COPT 9.0.1 of 5 December 2026, MOSEK 11.2.12 of 16 December 2026 and Gurobi 14.0.0 of 10 November 2026, all from PyPI.
  - licence: Proprietary. Each needs a licence. I did not check the terms for academic use.
  - what it is: Closed-source solvers for linear, quadratic, conic and integer programs.
  - install here: Gurobi 14.0.0 is installed, but only with the size-limited licence: a test with 2,500 variables returned 'Model too large for size-limited license'. COPT and MOSEK are not installed. Both have wheels for Python 3.12 on PyPI, and both need a licence.
  - fit by part: P1: not needed at cell size, because HiGHS takes 3 to 6 s. P2: MOSEK accepts exponential cones and solved every exponential-cone program in the Clarabel paper's test, but our Newton with a sparse factor already takes 0.5 to 1.3 s. P3 and P4: not useful, because they contain no optimisation problem. Flux variability and loopless limits: not needed after the changes measured below. Minimum-norm quadratic programs: not needed at cell size. Whole-body size: this is where they would help, because the project's register (entry D9) lists linear programs that HiGHS did not finish and names Gurobi as the second solver it needs.
  - published evidence: Mittelmann's page for finding a feasible primal-dual point (18 December 2026) gives scaled mean times of 1 for COPT with 65 of 65 programs solved, 3.56 for MOSEK with 56, and 13.5 for HiGHS with 53. The quoted line lists COPT, MOSEK, HiGHS, KNITRO, PDLP and XOPT on the processor, then cuOpt, cuPDLPx, COPT and HPR-LP on a GPU. His page for optimal basic solutions (18 December 2026, https://plato.asu.edu/ftp/lpopt.html) gives 1, 4.64 and 14.8 for COPT, MOSEK and HiGHS. Gurobi is not on these two pages. In the gpuGEM paper, Gurobi 13.0.2 was faster than cuOpt on seven of ten metabolic models.
  - verdict: only_for_larger_models
  - reason: They clearly win on large linear programs, but the cell-size parts do not need them. Their value here is for the whole-body programs that HiGHS does not finish, once a licence is available.
  - url: https://plato.asu.edu/ftp/lpfeas.html
  - quote: scaled 1 3.56 13.5 14.8 16.6 5.77| 1.37 3.55 1 1.34

### Measurements

- **P1 on the project model: time and accuracy of each solver**
  - settings: The program has 25,475 rows, 29,461 columns and 92,613 nonzeros, for 9,820 free fluxes. One thread. HiGHS, Clarabel and PIQP show the best of three runs; the other methods were run once. Other agents were loading the machine. HiGHS used solver=ipx, run_crossover=off and threads=1. Clarabel and PIQP used their default tolerances, and the first-order methods used 1e-7. The smallest slack is the smallest distance to a bound that is not always tight, in flux units.
  - result: HiGHS IPX without crossover: 2.99 s (3.25 and 3.31 s in the other two runs, and 2.1 to 5.6 s at other times), 46 iterations, largest |S v - b| 2.0e-12, smallest slack 0.018. Clarabel with QDLDL: 2.66 s (3.5 and 5.42 s), 103 iterations, 4.6e-13, 0.092. Clarabel with faer: 2.61 s (2.80 and 2.81 s), 99 iterations, 1.35e-9, 0.092. PIQP: 0.39 s in all three runs, 44 iterations, 1.8e-12, 0.029. HiGHS cuPDLP-C on the processor: 12.4 s, 45,160 iterations, 5.5e-10, 0.074. HiGHS HiPDLP on the processor: 13.7 s, 68,800 iterations, 5.4e-9, 0.078. HiGHS dual simplex: 28.9 s, 61,537 iterations, 8.5e-12, 0.096.
  - conclusion: HiGHS and Clarabel take about the same time on this model. PIQP is about seven times faster, but P1 is only about 1 % of the run time, so speed does not decide the choice. The newer HiGHS interior-point code HiPO could not be run, because it is missing from the installed build.
- **P1 on the project model: do the solvers find the same always-tight bounds, and is the threshold safe?**
  - settings: A bound counts as always tight when its capped slack, which lies between 0 and 1, is below the threshold. I compared the sets bound by bound, and I moved the threshold from 1e-12 to 0.99 for HiGHS IPX, PIQP and Clarabel.
  - result: Every solver found the same 225 bounds, all of them lower bounds, with 0 differences. The largest capped slack of a tight bound was 3.4e-14 with HiGHS IPX, 1.6e-14 with PIQP, 2.0e-10 with Clarabel and QDLDL, 4.0e-9 with Clarabel and faer, and 0 with the first-order methods and simplex. The smallest capped slack of any other bound was 1.0 for all of them. HiGHS IPX and PIQP gave 225 at every threshold. Clarabel gave 225 from 1e-9 upwards with QDLDL and from 1e-8 upwards with faer.
  - conclusion: Yes to both questions on this model. The threshold of 1e-6 separates the two groups cleanly for each solver. A threshold below 1e-8 would fail with Clarabel.
- **Certificate for the set of always-tight bounds**
  - settings: One extra linear program maximises the total slack of the bounds that P1 called always tight. If the maximum is zero, every one of them is truly always tight. The interior point itself proves that the other bounds are not, because it has a positive slack there.
  - result: Project model: total slack exactly 0, in 0.13 s with simplex and 0.20 s with interior point. Human-GEM: total slack -1.5e-13 in 0.66 s with simplex, and -8.8e-14 in 0.75 s with interior point.
  - conclusion: The sets of 225 and 661 bounds are proved to rounding error. This check costs less than a second per condition and should be part of the code.
- **P1 on Human-GEM**
  - settings: 33,854 rows and 38,221 columns, with coefficients up to 77,243 and bounds of plus or minus 1000. One thread. The certified set has 661 bounds.
  - result: HiGHS IPX: status Optimal, 5.58 s at best (6.4 to 11.2 s in other runs), 77 iterations, 661 bounds, capped slacks of 3.9e-14 against 1.0, largest |S v - b| 2.3e-11, smallest slack 0.001. Clarabel: status AlmostSolved after about 200 iterations and 9 to 11 s, with 621 or 622 bounds, of which 39 or 40 are wrong, and no threshold gives the right set (71 to 117 capped slacks lie between 1e-6 and 0.5). Clarabel with fluxes divided by 1000: status Solved after 37.5 s, but the objective was 24,753 instead of 24,819 and one bound was wrong. PIQP: iteration limit after 300 iterations and 6.4 s, or after 500 iterations and 13.2 s, with 9 wrong bounds. PIQP with scaled rows and slacks capped at 0.01 instead of 1: all 661 bounds right in 5.0 s, but it still reported the iteration limit. HiGHS cuPDLP-C on the processor: no solution after 149,929 iterations and 54.8 s.
  - conclusion: Only HiGHS IPX is reliable on this model. The status must be Optimal, because Clarabel and PIQP return a plausible but wrong set when they stop early. Clarabel's Solved with rescaled fluxes shows that the status alone is not enough, so the certificate is needed too.
- **P1 on a whole-body model**
  - settings: Female model of day 1 with whole-body growth fixed: 62,866 rows, 85,662 columns, 84,083 free fluxes and 159,515 finite bounds. By my calculation P1 then has about 246,000 columns. Each run was stopped by my three-minute limit.
  - result: None finished. HiGHS IPX on one thread: 33 iterations in 140 s, primal infeasibility 1.9e-4, relative gap about 2. Clarabel with faer on four threads: 58 iterations in 144 s, primal residual 1.1e-4, gap 4.8e-3. PIQP on one thread: 50 iterations in 176 s, primal residual 5e-9, relative gap 0.2.
  - conclusion: Whole-body P1 is still an open question and needs a longer run. Clarabel was the closest when stopped. HiPO and cuOpt are the two untested candidates.
- **P2 on the project model: sparse against dense Cholesky in our own Newton**
  - settings: Order 5,388 with 9,595 fluxes, and the same damped Newton in both cases. Dense: SciPy cho_factor on 8 threads. Sparse: scipy.sparse.linalg.splu of S D^-1 S^T scaled to unit diagonal, with permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.0 and options SymmetricMode=True, which runs on one thread.
  - result: Both took 18 iterations. Dense: 17.8 to 18.1 s. Sparse: 0.53 to 0.68 s. The sparse centre lies 1.2e-10 from the reference centre in the local metric, with a residual of 1.3e-13. The sparse factor has 80,049 nonzeros, against 14.5 million in the dense one.
  - conclusion: The sparse factor on one thread is about 33 times faster than the dense one on eight threads, with the same answer. I estimate that this saves about 17 s of roughly 350 s per condition. It needs no new package.
- **P2 on Human-GEM: speed and accuracy limit**
  - settings: Order 7,455 with 12,079 fluxes, best of three runs. The decrement measures the distance to the centre in the local metric. After the sparse Newton stopped, I tried either three more steps of the same kind, or three steps that solve the augmented system [[I, B^T], [B, 0]], where B is the row-scaled S D^-1/2, with one refinement.
  - result: Sparse Newton: 22 iterations in 1.24 s (1.46 and 2.77 s in the other runs), with a factor of 204,721 nonzeros. The dense version took 1.79 s per iteration on 8 threads. With the normal equations the decrement stopped falling at about 2e-3 to 5e-3 with the sparse factor in this test, and at 4e-3 to 1.4e-2 with the dense one. One augmented step, at about 1.5 s, brought it to 6.2e-7, and a second to 2.6e-9. The largest |S v - b| fell from 1.2e-7 to 2.2e-8. The whole correction changed the metric weights by at most 0.13 %.
  - conclusion: The accuracy limit comes from the normal equations and not from sparsity. The centre only sets the metric, so I judge the sparse Newton alone accurate enough for the sampler. One augmented step is an option when an exact centre is wanted.
- **P2 written as a conic program with exponential cones, solved by Clarabel**
  - settings: Two exponential cones per flux, one for each bound: maximise the sum of a_j and b_j, with exp(a_j) <= v_j - l_j and exp(b_j) <= u_j - v_j. On Human-GEM I tried three scalings: the original one, the starting slacks, and the slacks at the centre itself.
  - result: Project model: Solved in 1.17 s and 32 to 33 iterations, at a distance from the centre of 5.8e-6 with faer on 8 threads and 7.9e-5 with QDLDL. Human-GEM: all three attempts ended as InsufficientProgress, after 27, 54 and 31 iterations. Two of the three points lay outside the bounds, and the third had a scaled mass-balance residual of 0.34.
  - conclusion: The analytic centre can be given to a conic solver, and on the project model that was faster than the dense Newton. It was slower and less accurate than our Newton with a sparse factor, and it failed on Human-GEM. I do not recommend it.
- **Sparse factor at whole-body size**
  - settings: S D^-1 S^T for the 60,434 balances and 84,083 free fluxes of the female day-1 model, on one thread. The weights were random and spread over many orders of magnitude, with a regularisation of 1e-8, because no whole-body centre exists yet.
  - result: The factor has 5,077,831 nonzeros and took 4.6 s. One solve took 39 ms. By calculation, a dense factor would need 29 GB and the dense metric 57 GB.
  - conclusion: A sparse factor makes P2 affordable at whole-body size. The dense metric of P3 and P4 does not fit on the 12 GB card and would take almost half of the main memory. Real weights may behave worse than these random ones.
- **A lead for P3: the projector from the sparse factor instead of a dense QR (project model)**
  - settings: P = I - A^T (A A^T)^-1 A with A = S D^-1/2, of size 5,388 x 9,595, computed in one pass or with a second projection. Compared with SciPy's dense QR on 8 threads. Each was timed once while the machine was heavily loaded, so only the comparison is informative.
  - result: One pass: 18.7 s, largest entry of A P 5.1e-11. Two passes: 41.7 s, 9.6e-15. Dense QR alone: 33.5 s. The two diagonals agree to 3.0e-14. Both have 129 entries below 1e-14 and 132 below 1e-9.
  - conclusion: The sparse route works and was faster with one pass, but not with two. This is outside the solver question, so treat it as a lead for whoever plans P3. The three entries between 1e-14 and 1e-9 fit the threshold correction described in the task.
- **Flux variability: primal against dual simplex for each program**
  - settings: Warm-started programs in one HiGHS session on one thread, where only one cost changes between programs. Dual simplex is the default, and primal simplex is simplex_strategy=4. I ran 120 programs on the project model and 80 on Human-GEM.
  - result: Project model: 167 ms on average with dual simplex (929 iterations) and 12.9 ms with primal simplex (65 iterations); the optima agree to 3.9e-9. Human-GEM: 229 ms with dual and 44 ms with primal (median 19 ms); the optima agree to 3.4e-8. In a second test on the project model, GLPK primal simplex took 8.1 ms against 9.8 ms for HiGHS primal simplex.
  - conclusion: When only the cost changes, the previous basis stays feasible, so primal simplex needs few iterations. It was 13 times faster on the project model and 5 times faster on Human-GEM. GLPK is not enough faster to justify another solver.
- **Complete flux variability analysis with primal simplex and skipped programs**
  - settings: Project model with 9,820 free fluxes, so 19,640 programs. After each solution, every flux that reaches one of its own bounds within 1e-9 is marked as done, and its program is skipped. One thread, one run.
  - result: 80.5 s in total. Only 4,741 of the 19,640 programs had to be solved, and all of them ended as optimal. 80 programs solved again independently agree to 2.4e-11.
  - conclusion: I estimate 2,750 s for the current method (19,640 programs at 0.14 s each), so this is about 34 times faster on one thread. The skipping idea is published (Kenefake and co-workers 2022, https://link.springer.com/article/10.1186/s12859-022-05089-9). I could not open that paper and know it only from search text.
- **Loopless flux limits with integer variables (project model)**
  - settings: HiGHS integer solver on one thread. Standard form: binary variables for all reactions known to be in loops at the time of the test (1,948), with a 35 s limit. Localised form: binary variables a_i only for the reactions that share a loop block with the target j, with v_i <= u_i a_i, v_i >= l_i (1 - a_i), 0 <= K a_i + (N^T mu)_i <= K and K = 1000, and for the target a_j = 1 and (N^T mu)_j <= -1. The direction variable of an irreversible reaction must stay free. My first version fixed it, which forces a driving force on reactions with zero flux and made every program infeasible.
  - result: At least 2,221 reactions can take part in internal loops, in 45 blocks; the two largest have 1,281 and 786 reactions. Standard form: no feasible solution for any of 4 targets within 35 s. Localised form: 13 of 13 targets proved optimal in 0.4 to 10.0 s (median 3.0 s). All 13 maxima equalled the ordinary maximum of 100.
  - conclusion: The localised form makes loopless limits practical, although I tested only 13 targets. I estimate at most about 4,400 such programs, or about 3.7 hours on one thread and 30 to 40 minutes on 6 to 8 processes. Reactions outside the loop blocks need no integer program. The paper that introduced localised constraints (https://arxiv.org/abs/1711.04084) reports a time 'reduced by a factor of 10-150 compared to the original loopless constraints'.
- **Minimum-norm quadratic programs at cell size**
  - settings: Project model: minimise the sum of squared fluxes subject to S v = b and the bounds. Human-GEM: project a random point onto the same kind of set, because zero flux is the trivial minimum there. One thread; the Human-GEM times are the best of three.
  - result: Project model: PIQP 0.18 s at a tolerance of 1e-8 and 0.22 s at 1e-10; Clarabel 0.60 s and 0.40 s; HiGHS active-set method 19.7 s. All reached the objective 49,243.2945, but single fluxes differed by up to 7.5e-4. Projection of a random point on the project model: PIQP 0.10 s, Clarabel 0.37 s. Human-GEM: PIQP 0.29 s at 1e-8 and 1.13 s at 1e-10; Clarabel 0.75 to 0.76 s; same objective of 57,305,262.68. A dual Newton method of my own did not converge in 200 iterations (residual 0.15), so I dropped it.
  - conclusion: PIQP is about three times faster than Clarabel at 1e-8, but slower on Human-GEM at 1e-10. Equal objectives do not guarantee equal fluxes, so compare single fluxes only to about 1e-3.
- **Speed of the RTX 3060 in double precision**
  - settings: Torch with CUDA, compared with eight processor threads. Other processes were using the card at the same time, so its numbers may be too low.
  - result: Matrix product in float64: 177 billion operations per second on the card against 253 on the processor. Cholesky in float64: 158 against 176. In float32 the card reached 7,713 against 554 for the product and 1,989 against 331 for Cholesky. One first-order iteration on P1 in float64 took 73 microseconds on the project model and 82 on Human-GEM. HiGHS cuPDLP-C needed about 274 microseconds per iteration on one processor thread for the project model.
  - conclusion: I estimate that the project model's 45,160 iterations would take about 3.3 s on the card, no better than HiGHS IPX at 3.0 s. The card's advantage is in single precision, and I judge that too coarse for these linear programs.
- **What I did not measure**
  - settings: The task allowed no installation, so missing packages were not run. All times above were taken while other agents were using the machine.
  - result: Not run: HiPO, cuOpt, SCS, JuMP, COPT and MOSEK, and Gurobi beyond its size-limited licence. Not finished: P1 at whole-body size. Not reached: HiPDLP on Human-GEM, because the process hit its time limit.
  - conclusion: Statements about these solvers rest on their documentation and on published benchmarks. If one trial is allowed, HiPO is the cheapest: it needs one extra package and a different value of the solver option. It is aimed at the whole-body programs, not at the cell-size ones.

### Recommendation

Keep HiGHS for P1. Of the four methods I ran on both models, only its interior point without crossover finished on both with the certified set of always-tight bounds. Accept only the status Optimal, and certify the set with one extra linear program (0.1 to 0.8 s). Do not move P2 to a conic solver; replace its dense Cholesky with a sparse factorisation. That gave the same centre in 0.5 s on one thread instead of 18 s on eight, and took 1.2 s on Human-GEM. For flux variability, select primal simplex and skip programs whose bound an earlier solution already reached: 80 s on one thread, against an estimated 2,750 s. For loopless limits, constrain only the loops through the target reaction. Use PIQP for cell-size minimum-norm programs and Clarabel as the check. SCS and JuMP add nothing here. cuOpt should run on this card, but I did not run it, and the card's double precision was no faster than eight processor threads; test it only for whole-body programs, in its own environment, with per-constraint residual checks. No solver here speeds up P4, which is over 90 % of the run time.

## linear-algebra

### Frameworks

- **SuperLU through SciPy (scipy.sparse.linalg.splu), the sparse replacement I recommend for P2 and P3**
  - version date: SciPy 1.18.1, 21 August 2026. This is both the installed version and the latest one on the Python Package Index.
  - licence: BSD-style (SciPy). I did not read a separate SuperLU licence text.
  - what it is: A sparse direct solver for one machine. It runs on one thread. It uses the sparsity of the matrix, which none of the dense libraries do.
  - install here: Already installed in both environments' SciPy; nothing is missing. SciPy only solves for right-hand sides on one thread, so building G quickly needs our own blocked triangular solver. I wrote one in Numba (about 40 lines, 32 columns at a time) and tested it in memory only. It can be read in (record of the planning session) by searching for 'E2E'.
  - fit by part: P1: not needed, because HiGHS brings its own factorisation; it does replace the dense row selection that follows P1. P2: useful, the whole Newton solve takes 0.5 s for the project model and 1.2 s for Human-GEM on one thread. P3: useful, the dense QR and the dense Q disappear. P4: not useful inside a reflection, because one solve takes 0.13 ms while a whole reflection takes 0.02 to 0.04 ms; it is useful once per draw to project back onto S v = b (0.013 s for 8 chains of Human-GEM). Whole-body size: useful, one factorisation takes 3 to 5 s and the factor needs 63 MB.
  - published evidence: The SciPy documentation lists the ordering that makes the difference, MMD_AT_PLUS_A. The evidence for our matrices is my own measurement: other orderings gave 7 to 145 times more entries in the factor.
  - verdict: use_now
  - reason: S D^-1 S^T is only about 0.25 % dense and its factor holds only 0.5 to 0.7 % of the dense triangle, so the dense factorisations do almost only unnecessary work. The condition is that the projection is repeated (three passes for the project model, six for Human-GEM), because a single pass loses too much accuracy for Human-GEM.
  - url: https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.splu.html
  - quote: MMD_AT_PLUS_A : minimum degree ordering on the structure of A^T+A.
- **LAPACK with OpenBLAS (the present design)**
  - version date: LAPACK 3.12.1, 8 January 2025. OpenBLAS 0.3.34, 16 July 2026. Installed: OpenBLAS 0.3.31 (development version) inside SciPy and 0.3.34 inside NumPy.
  - licence: LAPACK: modified BSD. OpenBLAS: BSD.
  - what it is: Dense and banded linear algebra for one shared-memory machine. It does not use general sparsity.
  - install here: Already installed through SciPy and NumPy. Nothing is missing.
  - fit by part: P1: not applicable. P2: works, 0.33 s per Newton iteration on 8 threads for the project model, but the sparse version needs 0.03 s on one thread. P3: works and is accurate, 13 to 16 s for the project model. P4: not applicable. Whole-body size: not practical; by my estimate the smallest infant model needs about 4 to 6 hours of preparation and 96 GB for Q and G together, and the largest models do not fit in memory.
  - published evidence: The LAPACK page states that general sparse matrices are not handled. My timings are in the measurements.
  - verdict: use_as_cross_check
  - reason: The dense Householder QR does not square the condition number, so it is a good independent reference for the sparse version at genome scale. It should no longer be the production route.
  - url: https://www.netlib.org/lapack/
  - quote: Dense and banded matrices are handled, but not general sparse matrices.
- **Intel oneMKL, including the sparse solver PARDISO**
  - version date: 2026.3, release notes of 23 December 2026; Linux wheel uploaded on 17 December 2026. Installed: MKL 2024.2 inside PyTorch 2.12.1.
  - licence: Intel Simplified Software License (proprietary, free of charge).
  - what it is: Dense libraries for one shared-memory machine, plus PARDISO, a multithreaded sparse direct solver. The package also contains a ScaLAPACK for distributed memory.
  - install here: The dense part is already usable through PyTorch in poc/.venv. PARDISO would need a new package: pypardiso 0.4.7 (BSD) or pydiso 0.3.1 (MIT), both with wheels. Neither is installed.
  - fit by part: P1: not applicable. P2: the dense Cholesky is about a third faster than OpenBLAS (0.21 against 0.30 s on 8 threads), which is irrelevant once P2 is sparse. P3: the dense QR is about twice as fast as OpenBLAS (4.4 against 9.9 s on 8 threads, best values). P4: not tested. Whole-body size: the dense part does not help; PARDISO could shorten the 3 to 5 s factorisation by using several threads (not measured).
  - published evidence: Intel's release notes mention a faster solve phase. An Intel article on PARDISO (https://www.intel.com/content/www/us/en/developer/articles/technical/pardiso-2026-performance-breakthrough.html) claims factorisation up to 12 times faster than version 2024.0, with a geometric mean of 2.5 times, on two large server processors. I read both pages through a page-reading tool; a direct request was refused, so check the wording before citing it.
  - verdict: use_as_cross_check
  - reason: If a dense QR is kept as the reference, calling it through PyTorch halves its time without any installation. It does not change the conclusion that the dense route is the wrong one.
  - url: https://www.intel.com/content/www/us/en/developer/articles/release-notes/onemkl/2026.html
  - quote: Improved performance in the solve phase of PARDISO.
- **SuiteSparse (CHOLMOD for sparse Cholesky, SuiteSparseQR for sparse QR)**
  - version date: SuiteSparse 7.14.1, 12 September 2026, with CHOLMOD 5.3.5 and SuiteSparseQR 4.3.6.
  - licence: Separate licence for each part. CHOLMOD's Cholesky module is LGPL 2.1 or later, its Supernodal module is GPL, and SuiteSparseQR is GPL 2.0 or later.
  - what it is: Sparse direct solvers for one machine. The supernodal Cholesky and the sparse QR use several threads through the dense libraries. Both use sparsity.
  - install here: Not installed. Wheels that carry it: cvxopt 1.3.3 (module cvxopt.cholmod), cholespy 2.2.0 (BSD) and PySPQR 0.2.0 (GPL 3, sparse QR). scikit-sparse 0.5.1 is source only on the Python Package Index and needs SuiteSparse 7.4 or later from the system or from conda.
  - fit by part: P1: not applicable. P2: would do the same as SuperLU; at genome scale the factorisation already takes only 0.03 to 0.06 s. P3: SuiteSparseQR would avoid squaring the condition number and is the fallback if repeated projection ever fails to converge. P4: not applicable. Whole-body size: useful, because a multithreaded supernodal Cholesky should reduce the 3 to 5 s per factorisation (my expectation, not measured).
  - published evidence: The CHOLMOD documentation says the supernodal method reaches a large part of the speed of dense matrix products. Reference: Algorithm 887, ACM Transactions on Mathematical Software 35(3), 2008. I found no benchmark on metabolic models.
  - verdict: only_for_larger_models
  - reason: For the two genome-scale models SuperLU is already installed and fast enough. CHOLMOD becomes worthwhile when a whole-body matrix must be factorised many times, as in Newton iterations or CRHMC. The GPL parts matter only if the code is distributed.
  - url: https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/stable/CHOLMOD/README.txt
  - quote: Its supernodal Cholesky factorization relies on LAPACK and the Level-3 BLAS, and obtains a substantial fraction of the peak performance of the BLAS.
- **PETSc (named by the user)**
  - version date: 3.26.2, 29 November 2026.
  - licence: 2-clause BSD.
  - what it is: A toolkit for large, mostly sparse systems on distributed-memory machines that communicate through MPI. It can be built without MPI. For direct factorisations it calls other packages such as MUMPS, SuperLU and CHOLMOD.
  - install here: Not installed. petsc4py on the Python Package Index is a source archive without wheels, and the build needs compilers and normally MPI. MPI, a Fortran compiler, cmake and conda are all missing here. conda-forge offers a Linux binary.
  - fit by part: P1: not a linear-programming solver of the kind we need. P2: it would only pass our matrix to a sparse solver that we can call directly. P3: the same. P4: no, the hot loop needs one stored column per reflection and no distributed solve. Whole-body size: still too small; with 59,203 independent rows, PETSc's own rule of 10,000 to 20,000 unknowns per process allows only about 3 to 6 processes.
  - published evidence: The PETSc FAQ states: "We recommend an absolute minimum of about 10,000 unknowns per process, better is 20,000 or more." (https://petsc.org/release/faq/). Our systems have 5,388 and 7,455 unknowns. Its CHOLMOD interface is described as being "for sequential matrices via the external package CHOLMOD" (https://petsc.org/release/manualpages/Mat/MATSOLVERCHOLMOD/).
  - verdict: not_useful_here
  - reason: It uses sparsity, but only as a layer over solvers we can reach directly, and its strength is distributed memory, which this machine does not have. It would add an MPI build and no speed.
  - url: https://petsc.org/release/
  - quote: is for the scalable (parallel) solution of scientific applications modeled by partial differential equations (PDEs)
- **ScaLAPACK (named by the user)**
  - version date: 2.2.3, March 2026, according to the project's GitHub page. The netlib page still lists 2.2.2, January 2025.
  - licence: Modified BSD.
  - what it is: The distributed-memory version of LAPACK for dense and banded matrices. It needs MPI, BLAS and LAPACK. It does not handle general sparse matrices.
  - install here: Not installed. It needs MPI and a Fortran compiler, and both are missing. conda-forge offers version 2.2.0.
  - fit by part: P1: not applicable. P2 and P3: the same dense operations as LAPACK, with message passing added, so no gain on one processor. P4: not applicable. Whole-body size: it could make the dense factorisations possible on a cluster, but G (57 to 218 GB in float64) would then be spread over several nodes, and every reflection would have to fetch a column over the network.
  - published evidence: The users' guide warns: "Do not try to solve a small problem on too many processors." (https://netlib.org/scalapack/slug/node106.html).
  - verdict: not_useful_here
  - reason: It solves the wrong problem faster: our matrices are about 0.25 % dense, and we have one machine with shared memory.
  - url: https://netlib.org/scalapack/
  - quote: ScaLAPACK is a library of high-performance linear algebra routines for parallel distributed memory machines.
- **Math.NET Numerics (named by the user)**
  - version date: 5.0.0, 3 April 2022. A pre-release 6.0.0-beta2 is dated 2 March 2025.
  - licence: MIT.
  - what it is: A numerical library for C# and .NET on one machine. It stores sparse matrices, but its factorisations are dense. It can call Intel MKL through native packages.
  - install here: .NET is not installed, and there is no Python package. The native MKL packages I found listed are for Windows. The sampler would have to be rewritten in C# or called through a bridge.
  - fit by part: P1: has no large-scale linear-programming solver that I know of. P2 and P3: at best the same dense MKL routines that PyTorch already gives us. P4: no; a loop in C# would not beat the compiled Numba loop by itself (my judgement, not measured). Whole-body size: no, because the factorisations are dense.
  - published evidence: Its own documentation says the factorisations are optimised for dense matrices only. A separate library, CSparse.NET, offers sparse factorisations under LGPL 2.1.
  - verdict: not_useful_here
  - reason: It needs a new runtime and offers less than what is already installed: no sparse factorisation, and dense speed that comes from MKL.
  - url: https://raw.githubusercontent.com/mathnet/mathnet-numerics/master/docs/Matrix.md
  - quote: Currently these decompositions are optimized for dense matrices only, and can leverage native providers like Intel MKL if available.
- **Eigen**
  - version date: 5.0.1, 11 November 2025.
  - licence: MPL 2.0.
  - what it is: A C++ template library that consists of header files only, for one machine. It has dense factorisations, its own sparse Cholesky, LU and QR, and interfaces to CHOLMOD, SuiteSparseQR and PARDISO.
  - install here: Not installed as a Python package for our purpose. g++ 15.2 is present and the library is headers only, so it could be used from a C++ extension.
  - fit by part: P1: not applicable. P2 and P3 dense: slower than what we have, because Cholesky and Householder QR are not in its list of multithreaded algorithms. P2 and P3 sparse: comparable in purpose to SuperLU. P4: only a convenience if the hot loop is written in C++. Whole-body size: only as an interface to CHOLMOD or PARDISO.
  - published evidence: The documentation lists the multithreaded algorithms: dense matrix products, PartialPivLU, row-major sparse products and three iterative solvers. I did not measure Eigen.
  - verdict: not_useful_here
  - reason: It brings nothing that SciPy does not already offer, unless the sampler is ported to C++.
  - url: https://libeigen.gitlab.io/eigen/docs-nightly/TopicMultiThreading.html
  - quote: Currently, the following algorithms can make use of multi-threading
- **faer (Rust)**
  - version date: 0.24.4, 24 June 2026. The paper in the Journal of Open Source Software is dated 1 July 2026.
  - licence: MIT.
  - what it is: A linear algebra library in Rust for one machine, with multithreaded dense factorisations and sparse Cholesky, LU and QR, each in a simplicial and a supernodal form.
  - install here: No Python package. rustc and cargo are installed, so it could be compiled into our own extension module.
  - fit by part: P1: not applicable. P2 and P3: it offers both the dense and the sparse factorisations we need. P4: the loop itself would be our own Rust code. Whole-body size: its supernodal sparse Cholesky is suitable in principle. I measured none of this.
  - published evidence: Its benchmark pages (dated 22 September 2025) show only plots, so I have no numbers to cite.
  - verdict: not_useful_here
  - reason: Preparation is already short with SuperLU, so adding a Rust dependency for it alone gains nothing. If the hot loop is ported to Rust for other reasons, faer is the natural choice for P2 and P3 in the same program.
  - url: https://faer.veganb.tw/docs/sparse-linalg/linsolve/
  - quote: faer provides several sparse matrix decompositions for solving linear systems
- **Dense factorisations on the RTX 3060 through PyTorch (cuSOLVER or MAGMA)**
  - version date: Installed: PyTorch 2.12.1 with CUDA 13.0 and MAGMA 2.6.1. Latest MAGMA: 2.10.0, 26 February 2026. cuSOLVER documentation: 13.5.
  - licence: PyTorch and MAGMA: BSD-style. cuSOLVER: proprietary NVIDIA licence.
  - what it is: Dense linear algebra on one graphics card. It does not use sparsity.
  - install here: Already installed in poc/.venv. Nothing is missing.
  - fit by part: P1: not applicable. P2: 0.33 s per Cholesky for the project model, the same as the processor. P3: 11.5 s for the project model and 25.8 s for Human-GEM in float64, similar to the processor and 10 to 20 times slower than the sparse route. In float32 it takes 0.6 to 1.5 s but is too inaccurate. P4: not part of this task. Whole-body size: no, because G needs 28 GB even in float32 and the card has 12 GB.
  - published evidence: NVIDIA's description of this chip generation says: "The FP64 TFLOP rate is 1/64th the TFLOP rate of FP32 operations." (https://images.nvidia.com/aem-dam/en-zz/Solutions/geforce/ampere/pdf/NVIDIA-ampere-GA102-GPU-Architecture-Whitepaper-V1.pdf, page 10). NVIDIA's emulation of float64 products is described for the newer Blackwell cards, not for this one. PyTorch 2.12 prints a warning that its MAGMA backend is deprecated.
  - verdict: not_useful_here
  - reason: Float64 is slow on this card, float32 fails (Cholesky reports a matrix that is not positive definite, and the QR leaves errors of 0.07 to 4 in S G), and the sparse route is faster on the processor.
  - url: https://docs.pytorch.org/docs/2.12/backends.html
  - quote: it often uses the cuSOLVER or MAGMA libraries, and if both are available it decides which to use with a heuristic
- **NVIDIA cuDSS (sparse direct solver on the graphics card)**
  - version date: 1.0.0.35, 22 October 2026.
  - licence: Proprietary NVIDIA licence.
  - what it is: A sparse direct solver for NVIDIA graphics cards. It uses sparsity. NVIDIA marks the older sparse part of cuSOLVER as deprecated.
  - install here: Not installed. Wheels exist, and nvmath-python 1.1.0 offers a Python interface.
  - fit by part: P1: not applicable to our own code. P2 and P3 at genome scale: no, the factorisation takes 0.03 to 0.06 s on one processor thread. P4: no. Whole-body size: possible for repeated factorisations, but the factorisation already takes only 3 to 5 s on one thread. I did not measure cuDSS.
  - published evidence: Only the product page; I found no benchmark on matrices like ours.
  - verdict: not_useful_here
  - reason: It speeds up a step that is no longer a bottleneck once the sparse route is used.
  - url: https://developer.nvidia.com/cudss
  - quote: library for GPU-accelerated direct sparse solving
- **CRHMC (constrained Riemannian Hamiltonian Monte Carlo, PolytopeSamplerMatlab)**
  - version date: Paper arXiv 2202.01908, February 2022. I did not record a release version of the code.
  - licence: GPL 3.0.
  - what it is: A different sampler. It stores no n x n matrix; instead it refactors a sparse matrix at every step. It runs on one machine and uses sparsity.
  - install here: The code is for Matlab. I found neither Matlab nor Octave on this machine, so it would need a licence or a port.
  - fit by part: P1 to P3: replaced by its own preparation. P4 at genome scale: slower than the present walk. Whole-body size: the only option examined here whose memory stays small at any size, because it needs only the sparse factor.
  - published evidence: Table 1 of the paper gives 31.1 s per effective sample for Recon3 (13,543 variables) and 1,616 s for the ken_18 problem (154,699 variables), on one core of a 2.1 GHz Xeon. The present walk needs about 2.25 core-seconds per effective sample (300 s on 6 threads for 800). Processors, models and definitions of effective sample size differ, so this is only a rough comparison.
  - verdict: only_for_larger_models
  - reason: At genome scale the present walk appears about ten times cheaper. By analogy with ken_18, 400 effective samples of a whole-body model would take about one day on 8 cores (my estimate). It is the fallback when G no longer fits in memory.
  - url: https://arxiv.org/pdf/2202.01908
  - quote: The cost of each iteration of Algorithm 2 is solving O(1) Cholesky decomposition and O(K) triangular systems

### Measurements

- **(a) Time of P2, one Newton iteration with a dense Cholesky, project model (order 5,388)**
  - settings: Float64, OpenBLAS through SciPy, best of six repetitions for each thread count. Other agents kept roughly 3 to 19 of the 20 hardware threads busy during all my timings, so every time in this list is an upper bound.
  - result: 8 threads: best 0.33 s, median 0.54 s. 4 threads: best 0.69 s, median 0.74 s. All 18 iterations on 8 threads took 10.6 s, of which 8.6 s were Cholesky factorisations. The Cholesky alone on 8 threads took 0.30 s with OpenBLAS and 0.21 s with Intel MKL.
  - conclusion: A faster dense library would save at most 0.1 s per iteration. Using sparsity saves more than 0.3 s per iteration and needs only one thread.
- **(a) Time of P3 with dense QR, project model (9,595 x 5,388), and Human-GEM with Intel MKL**
  - settings: Float64, OpenBLAS through SciPy and Intel MKL 2024.2 through PyTorch, several sessions, best values. Some sessions used a random matrix of the same size, because the time of a dense factorisation does not depend on the values.
  - result: Project model, given as factor, forming Q, product Q Q^T, best total. OpenBLAS with 8 threads: 4.97, 4.89, 2.79, 13.3 s (usually 14 to 16 s). OpenBLAS with 4 threads: 5.03, 5.42, 2.31, 13.2 s (usually 15 to 30 s). MKL with 8 threads: 2.31, 2.08, 2.75, 7.1 s (usually 10 to 16 s). MKL with 4 threads: 3.00, 3.06, 4.80, 11.1 s (usually 14 to 19 s). Human-GEM, MKL with 8 threads: 4.84, 8.86, 10.96, total 24.7 s.
  - conclusion: MKL is about twice as fast as OpenBLAS for the QR on 8 threads. OpenBLAS gains almost nothing in the QR from 4 to 8 threads on this processor. If the dense QR is kept as a check, it should run through PyTorch.
- **(b) The same factorisations in float64 and float32 on the RTX 3060**
  - settings: PyTorch 2.12.1 with cuSOLVER, best of two to four repetitions. The card was shared during part of the Human-GEM run.
  - result: Project model, float64: Cholesky 0.33 s, QR factor 3.06 s, forming Q 2.88 s, Q Q^T 5.55 s, total 11.5 s, peak memory 2.2 GB, largest entry of S G 2.1e-10. Human-GEM, float64: Cholesky 1.65 s, QR factor 7.02 s, forming Q 6.60 s, Q Q^T 12.14 s, total 25.8 s, peak memory 3.8 GB, largest entry of S G 8.8e-9. Float32: total 0.55 s and 1.53 s, but the Cholesky fails and the largest entry of S G is 0.066 and 4.0. Asking PyTorch for MAGMA gave identical times and a deprecation warning, so the calls probably went to cuSOLVER and I have no measurement of MAGMA itself.
  - conclusion: Memory is not the limit at genome scale; speed in float64 is. The card is no faster than the processor with MKL and 10 to 20 times slower than the sparse route.
- **(c) Fill-in and time of a sparse factorisation of S D^-1 S^T at genome scale**
  - settings: SuperLU through SciPy, one thread, minimum-degree ordering MMD_AT_PLUS_A, symmetric mode, best of three.
  - result: Project model: the matrix has 68,844 nonzero entries (0.24 % dense); the factor L has 80,023 entries, 0.55 % of the dense triangle; factorisation 0.024 to 0.029 s; one solve 0.13 ms. Human-GEM: 148,643 entries (0.27 % dense); L has 204,050 entries, 0.73 % of the dense triangle; factorisation 0.05 to 0.08 s; one solve 0.33 to 0.66 ms. Other orderings were much worse: COLAMD gave 647,221 and 2,381,906 entries, and the natural order 11.7 and 8.7 million.
  - conclusion: The matrix is extremely sparse and stays sparse when it is factorised, provided the minimum-degree ordering is chosen explicitly. SciPy's default ordering (COLAMD) hides most of this advantage.
- **(c) P2 and P3 rebuilt completely on the sparse factor**
  - settings: In-memory prototype. P2 on one thread, best of several runs. P3 with my own blocked Numba solver, best of three (two on one thread), full n x n projector.
  - result: P2, project model: 18 iterations in 0.51 s, with the same final decrement as the dense version (6.2e-5). P2, Human-GEM: 22 iterations in 1.19 s. P3, project model with three passes: 0.62 s on 8 threads, 1.09 s on 4, 3.13 s on 1. P3, Human-GEM with six passes: 2.43 s on 8 threads, 3.18 s on 4, 11.2 s on 1. Scaling and copying to G added 0.08 s for Human-GEM.
  - conclusion: P2 becomes about 20 times faster on an eighth of the threads, and P3 about 20 times faster for the project model and 10 times for Human-GEM. I estimate a saving of about 25 s per condition for the project model and about 50 s for Human-GEM. The dense Q (0.41 and 0.72 GB) is no longer needed.
- **(c) Selection of independent rows with the sparse factor instead of a dense pivoted Cholesky**
  - settings: Rows scaled to unit length, 1e-13 added to the diagonal, rows kept when their pivot exceeds 1e-9. Run on all rows before always-tight fluxes are removed.
  - result: Same rank as the dense method: 5,576 for the project model and 8,065 for Human-GEM. Time 0.04 to 0.06 s and 0.05 to 0.14 s, against 1.2 to 4.9 s and 2.6 to 9.3 s. The largest pivot of a dropped row was 1.1e-12 and 6.7e-13; the smallest pivot of a kept row was 9.9e-5 and 1.9e-8. Dropped rows lie in the span of the kept ones to within 1e-16. The infant whole-body model has 59,203 independent rows out of 60,434.
  - conclusion: This step can also be made sparse. The gap between dropped and kept pivots is at least four orders of magnitude, but the method is a heuristic, so the code should report the gap every time and stop if it closes.
- **(c) Sparse factorisation at whole-body size, without coupling rows**
  - settings: SuperLU, one thread. D was set to the identity with rows scaled to unit length, because I did not compute the analytic centre of these models. The fill-in does not depend on D; the accuracy does.
  - result: Infant female model (84,113 reactions with free bounds, 60,434 rows): factorisation 3.1 to 4.9 s, 5.24 million entries in L, 63 MB, one solve 9.7 ms at best and 24 ms under load. Largest model with microbiome on this machine (314,104 free reactions, 280,248 rows): factorisation 14.0 s, 9.99 million entries, 120 MB, one solve 24 ms.
  - conclusion: P2 is feasible for every whole-body model we have: about 20 to 40 iterations would take a few minutes on one thread (estimate). The dense version would take hours or would not fit in memory.
- **(c) Effect of the coupling rows at whole-body size**
  - settings: Infant female model with its 109,148 coupling rows, D set to the identity, SuperLU on one thread, one run.
  - result: 31 reactions carry 111,580 of the coupling entries, with up to 10,754 entries in one column. In the plain normal equations these columns alone would add about 5.4e8 entries. If they are taken out and treated as a correction of rank 31, the factorisation takes 4.7 s with 5.77 million entries. The quasi-definite system of order 253,695, which contains D, S and the coupling rows, needs no such special treatment: 3.6 s, 4.46 million entries, one solve 9.6 ms, residual 4.5e-8.
  - conclusion: With coupling rows, S D^-1 S^T must not be formed directly, because it loses its sparsity. The quasi-definite system is the simplest safe formulation. The barrier Hessian is then no longer diagonal, so the formula G = D^-1/2 (I - Q Q^T) D^-1/2 has to be derived again if the coupling rows enter the centre and the metric.
- **(c) Time to compute the whole-body metric from the sparse factor**
  - settings: Infant female model without coupling rows, D set to the identity, 1,024 randomly chosen columns on 8 threads and 256 on 4 threads, best of two, extrapolated to all 84,113 columns.
  - result: 8 threads: 1.15 s for one pass and 3.19 s for three passes, which means about 1.6 and 4.4 minutes for all columns. 4 threads: about 2.4 and 6.2 minutes. Largest relative residual 3.0e-11 after one pass and 2.6e-16 after three. Peak memory 3.0 GB without storing G. About 10 % of the sampled fluxes were constant.
  - conclusion: Computing G is no longer the obstacle at 84,000 reactions; storing it and walking with it are. The number of passes needed with the real D is unknown and must be measured.
- **(d) Accuracy of the normal equations against QR, project model**
  - settings: Condition number of D^-1/2 S^T: 1.4e5. Errors against an extended-precision reference on about 199 columns. Order of the values: largest entry of S G; largest residual of a column relative to sqrt(G_ii); largest relative error of a column; largest relative error of G_ii.
  - result: Present QR version: 2.2e-11, 3.7e-8, 1.3e-9, 6.2e-4. Dense normal equations: 5.5e-11, 2.3e-8, 7.6e-8, 3.3e-4. Sparse factor with one pass: 7.1e-11, 1.3e-8, 2.2e-8, 4.1e-4. Sparse factor with two passes: 5.3e-13, 1.0e-14, 8.3e-11, 2.5e-14.
  - conclusion: For this model the normal equations are nearly as good as QR, and a second pass makes them better on every measure. The errors of about 1e-4 in G_ii come from computing 1 - |Q_i|^2 for nearly constant fluxes. They disappear when G_ii is computed as the squared length of the projected column.
- **(d) Accuracy of the normal equations against QR, Human-GEM**
  - settings: Condition number of D^-1/2 S^T: 1.1e8, so about 1.3e16 for S D^-1 S^T. Same four measures in the same order.
  - result: QR version: 1.3e-9, 2.3e-7, 1.8e-9, 5.0e-5. Sparse factor with one pass: 1.3e-6, 1.1e-5, 7.6e-3, 3.9e-3. Two passes: 1.9e-8, 3.4e-7, 2.0e-4, 3.8e-8. Three passes: 5.9e-10, 8.7e-9, 5.7e-6, 3.2e-11. Six passes: 8.7e-11 over the full matrix, 6.7e-14, 1.6e-10, 5.3e-14.
  - conclusion: A single pass of the normal equations is not acceptable for Human-GEM: the worst column is wrong by 0.8 %. Six passes are more accurate than QR on every measure. The code should repeat the projection until the residual stops falling instead of using a fixed number.
- **Error found: the corrected threshold dg > 1e-14 is still too high for Human-GEM**
  - settings: Relative variance G_ii D_ii computed as a squared column length. Walk of 8 chains with 25 draws each, no projection during the walk, rows of S scaled to unit length.
  - result: 587 Human-GEM fluxes have a relative variance below 1e-30 and are truly constant. Another 22 lie between 1e-16 and 1e-14: they vary, but the threshold 1e-14 freezes them. With 1e-14 the walk ends with a mass-balance error of 2.0e-4; with 1e-20 it ends with 1.0e-10. In the project model 129 fluxes are constant and the smallest varying one is at 1e-12, so 1e-14 is harmless there.
  - conclusion: Use a threshold of 1e-20 together with G_ii as a squared length. The formula 1 - |Q_i|^2 cannot separate values below about 1e-16, so changing the threshold alone is not enough. I checked mass balance and bounds only; the sampled distributions still have to be compared with the present code before it is replaced.
- **Storing G in float32 for the hot loop**
  - settings: v and w stay in float64. Time per reflection and thread, best of three. Drift measured on Human-GEM, 8 chains with 25 draws each.
  - result: Project model: 35.1 to 18.5 microseconds on 6 threads, 38.3 to 24.8 on 8, 20.7 to 17.8 on 1. Human-GEM: 27.6 to 19.9 on 6 threads, 30.6 to 29.1 on 8, 19.4 to 18.6 on 1. Without projection the mass-balance error reached 4.0e-3 after 25 draws. With one sparse projection after every draw it stayed below 1.0e-3 within a draw and was 1.7e-12 at the end; no flux left its bounds. The projection cost 0.013 s per draw for 8 chains.
  - conclusion: Memory traffic limits the loop when several threads run, so halving the size of G helps: 1.4 to 1.9 times faster on 6 threads. It should be adopted only after its distribution has been compared with the float64 walk. Computing G in float32 is not acceptable; only the stored copy may be float32.
- **Cost of one reflection at whole-body size**
  - settings: Synthetic data: 84,113 fluxes, randomly chosen columns read from main memory, best of three. The coupling test evaluates 109,148 two-entry rows at each reflection. This measures cost only, not mixing.
  - result: Bounds only, float64: 141, 148 and 325 microseconds per chain on 1, 4 and 8 threads. Bounds only, float32: 129, 161 and 263 microseconds. With coupling rows, 8 threads: 1,110 microseconds in float64 and 1,057 in float32. All chains together reach 24,600 to 30,400 reflections per second with bounds only and 7,200 to 7,600 with coupling rows.
  - conclusion: Estimate: at about 0.5 reflections per flux, as in the two smaller models, one draw needs about 42,000 reflections. Then 9,600 draws take 3.6 to 4.5 hours with bounds only and about 15 hours with coupling rows on 8 threads. The effective sample size at this size is unknown. Beyond 4 threads the bounds-only case hardly gains, because memory traffic is the limit.
- **Estimate, not a measurement: memory and operation counts of the dense design at whole-body size**
  - settings: Computed from the matrix sizes. Times use the speeds I measured here: 171 to 240 billion operations per second for Cholesky and about 90 (OpenBLAS) to 200 (MKL) for QR.
  - result: Infant model (84,113 reactions, 59,203 independent rows): S D^-1 S^T 28 GB, one Cholesky 6.9e13 operations or 5 to 7 minutes, about 2 hours for 20 iterations; Q 40 GB; QR with forming Q 9.0e14 operations or 1.3 to 2.8 hours; Q Q^T 4.2e14 to 8.4e14 operations; G 56.6 GB in float64 and 28.3 GB in float32. Lower end (80,000 x 55,000): 24 GB, 35 GB and 51 GB for the three matrices. Upper end (165,000 x 134,000): 144 GB, 177 GB and 218 GB, with 8.6e15 operations for the QR. Largest model with microbiome: 628 GB, 704 GB and 789 GB.
  - conclusion: On 123 GB of memory the dense design is barely possible for the infant model, after about 4 to 6 hours of preparation, and impossible at the upper end. Removing constant and always-tight fluxes would reduce these figures somewhat.
- **Judgement of the alternatives for whole-body models (measured parts are marked; the rest is estimate)**
  - settings: Infant female model unless stated otherwise.
  - result: Float32 storage of G: 28 GB for 84,000 reactions, which fits; 109 GB for 165,000, which leaves no room to work; 395 GB for the largest model, which does not fit. Blocks by organ: measured structure is 30 organ blocks of 1,010 to 6,463 reactions, but they are linked by 10,303 rows of shared fluids and 53 joining reactions. The blocks need only 1.8 GB, yet the linking factor needs 7 GB and one column would cost about 1.7e9 operations, 10,000 times a stored column. Sparse solve at every reflection: 9.7 to 24 ms measured per solve, 30 to 170 times slower than a stored column, so 7 to 17 minutes per draw and chain, or about 6 to 14 days for 9,600 draws on 8 chains. CRHMC: one factorisation takes 3 to 5 s (measured); by analogy with the published ken_18 result, 400 effective samples would take about one day on 8 cores.
  - conclusion: Float32 storage is the best choice while G fits in memory. Blocks by organ are not worth writing, because the sparse factorisation already uses that structure at a lower cost. A sparse solve at every reflection is too slow. CRHMC is the candidate when G does not fit. A small pilot that measures the effective sample size should come before any whole-body implementation.

### Recommendation

Replace the dense Cholesky, dense QR and dense projector by one sparse factorisation of S D^-1 S^T with SciPy's SuperLU, which is installed. Use the minimum-degree ordering, scale the rows, and repeat the projection three times for the project model and six times for Human-GEM. Measured: the centre takes 0.5 instead of 10.6 seconds and the projector 0.6 instead of 13 seconds (Human-GEM 2.4 instead of about 25), with smaller errors. This saves under 10 % of a run, so the hot loop stays the priority.

Fix the threshold: 1e-14 still freezes 22 varying Human-GEM fluxes. Compute G_ii as a squared column length and use 1e-20. Drift after 25 draws falls from 2e-4 to 1e-10.

Test float32 storage of G with one sparse projection per draw.

PETSc and ScaLAPACK target distributed memory, Math.NET needs .NET and dense matrices, and dense GPU factorisation is slower. None helps here. Keep dense QR as a cross-check.

Whole body: computing G takes minutes instead of hours (dense time estimated). Handle coupling rows with a quasi-definite system. G in float32 fits 84,000 reactions (28 GB), not 165,000 (109 GB); beyond that, test CRHMC. Mixing there is unmeasured, so run a pilot first.

## gpu-kernel

### Experiments

- **Batched billiard walk written in plain PyTorch. All chains advance together: scan, argmin, gather of one metric row per chain, update. Each chain keeps its own remaining length and starts its next draw when it finishes.**
  - settings: Project model, 9,466 varying fluxes, RTX 3060, torch 2.12.1 with CUDA 13. 16, 64, 256 and 1,024 chains, float32 and float64, ordinary execution and captured CUDA graph, best of three.
  - baseline: The processor figure given in the task: 6 threads at 31 microseconds per reflection, about 190,000 reflections per second. I did not measure the processor myself.
  - result: Measured in million reflections per second, ordinary execution / captured graph. Float32: 16 chains 0.162 / 0.283, 64 chains 0.323 / 0.375, 256 chains 0.392 / 0.410, 1,024 chains 0.428 / 0.431. Float64: 0.121 / 0.151, 0.168 / 0.180, 0.194 / 0.199, 0.205 / 0.205. GPU memory: the metric takes 342 MiB in float32 or 684 MiB in float64; the chain states take 4, 15, 58 and 231 MiB in float32 or 8, 31, 123 and 490 MiB in float64. Computed from these rates, with 250 draws of burn-in and 0.085 effective samples per draw, float32 needs at best 154 s for a minimum effective sample size of 400 (16 chains), 226 s for 800 and 716 s for 4,000 (32 chains, measured at 0.385 million per second). With 1,024 chains it needs 3,029, 3,083 and 3,521 s, because every chain pays its burn-in. The same formula gives 161, 282 and 1,257 s for 6 processor threads.
  - same distribution: Checked on a simplex and on a slice of the cube with 40 fluxes and exact moments (450,560 draws each, re-projection every 5 draws). Means, variances and marginal distributions agree in float64, and in float32 after the zero-velocity fix described below.
  - verdict: reject
- **Default back end of torch.compile for the PyTorch loop.**
  - settings: Not run, because this back end writes compiled files to disk and the rules forbid that. The captured CUDA graph was measured instead.
  - baseline: PyTorch float32 with a captured graph: 0.431 million reflections per second.
  - result: No measurement. Estimate: a fused loop that still keeps positions and velocities in GPU memory moves about five arrays of 38 kB per reflection, so the 360 GB/s of this card would cap it near 1.9 million reflections per second. That is more than four times slower than the kernel below.
  - same distribution: Not tested. The arithmetic would be the same as in the PyTorch loop.
  - verdict: untested
- **One C++ CUDA kernel in float32, compiled in memory by NVRTC and started from Python. One block of 1,024 threads is one chain. Position, velocity and range stay in registers, and only one metric row per reflection is read from GPU memory.**
  - settings: Project model, 1 to 112 chains, best of three, nothing installed. The rates by number of chains come from an earlier version that differs from the returned code only in how the reflection cap is handled and how the metric rows are prepared. The end-to-end figures come from the returned code itself.
  - baseline: PyTorch float32: 0.431 million reflections per second at best. Processor figure from the task: 0.19 million per second on 6 threads, about 300 s for a minimum effective sample size of about 800.
  - result: Measured, kernel only, in million reflections per second: 1 chain 0.54, 4 chains 2.18, 8 chains 4.28, 12 chains 6.28, 16 chains 7.85, 20 chains 8.26, 24 chains 8.27, 28 chains 8.24, 112 chains 8.25. The plateau is memory bandwidth: 8.28 million rows of 41 kB per second are 339 of the card's 360 GB/s. Measured with the returned code, random directions and corrections included: 6.67 with 16 chains, 7.05 with 20 and 7.27 with 24. A run of 20 chains x 700 draws took 9.97 s, with 5,006 reflections per draw and no rejected draw. The minimum effective sample size was 913 after 250 draws of burn-in and 1,218 after 100, the median 3,265 and 4,344, and the largest R-hat 1.027 and 1.019. GPU memory was 1.1 GB plus the stored draws.
  - same distribution: Returned code: simplex, variance 5.941e-4 against the exact 5.945e-4; slice of the cube, 3.4172e-2 against 3.4173e-2; four coupled simplices, variance ratio 0.9993. One coordinate of the cube slice had a Kolmogorov-Smirnov p-value below 0.0005, so I repeated the test with 5 new seeds and 65,536 nearly independent values per coordinate: the share of p-values below 0.05 was 0.055 (slice) and 0.030 (simplex), and no coordinate failed systematically. Earlier version: polytopes with 9,466 coordinates and exact moments passed. On the project model, float32 against a float64 state gave a mean squared z-score of 1.11 over all fluxes (about 1.04 expected) and a median difference of 0.02 standard deviations. Points were uniform along random chords (mean 0.5003, variance 0.0838; 0.5 and 0.0833 expected).
  - verdict: adopt
- **Choose the number of chains that minimises the time to a given minimum effective sample size, burn-in included.**
  - settings: Computed from the measured rates, 5,007 reflections per draw and 0.085 effective samples per draw for the slowest flux, with burn-in of 250, 100 and 50 draws per chain.
  - baseline: 6 processor threads: 161, 282 and 1,257 s for 400, 800 and 4,000 effective samples. 12 threads at an assumed 0.30 million per second: 129, 207 and 836 s.
  - result: Kernel time only, burn-in 250: the optimum is 16 chains for 400 (5.6 s) and 800 (8.6 s), and 20 chains for 4,000 (31.6 s). 1,024 chains would need 158, 161 and 184 s if the plateau rate held. With all overheads: 16 chains 6.5, 10.1 and 38.3 s; 20 chains 6.9, 10.2 and 37.0 s; 24 chains 7.4, 10.6 and 36.5 s. With a burn-in of 100, 20 chains need 4.8, 8.1 and 34.8 s. So 20 chains are within about 6 % of the best choice for all three targets.
  - same distribution: The number of chains does not change the sampled distribution, provided every chain completes its burn-in.
  - verdict: adopt
- **Shorten the burn-in to what the chains need.**
  - settings: Project model, 224 chains x 100 draws, 16.1 s. I measured the squared standardised distance between the average over chains and the stationary mean; 1 means stationary.
  - baseline: 200 to 300 draws of burn-in per chain, as stated in the task.
  - result: The distance was 464 at the start, 227 after 1 draw, 16.9 after 5, 1.96 after 11, 1.11 after 21, 1.02 after 26 and 1.00 after 50. The start is forgotten after about 25 draws, so 100 draws are a safe burn-in for the project model. The slowest flux of Human-GEM mixes about three to four times more slowly, so I would keep 250 draws there.
  - same distribution: The runs with burn-in of 50, 100 and 250 draws had largest R-hat values of 1.016, 1.019 and 1.027. The value grows because fewer draws remain, not because of the start.
  - verdict: adopt
- **Restore the mass balance after every launch: residual in float64 with the sparse matrix, minimum-norm correction with a dense float32 operator, repeated until the residual is below 1e-9. Then pull each draw towards the centre by its own largest excess over a bound.**
  - settings: Project model and Human-GEM, 1, 5, 10 and 25 draws between corrections, checked in flux units on all balances of the original matrix.
  - baseline: Float32 draws without correction: after 10 draws the largest imbalance was 0.11 flux units (project model, largest flux 100) and 0.85 (Human-GEM, largest flux 1,000).
  - result: Scaled residual before correction: 2.3e-3 after 1 draw, 4.9e-3 after 5 and 1.9e-2 after 25. The correction moves a coordinate by at most 4.7e-5, 7.7e-5 and 3.1e-4 scaled units. With 10 draws between corrections the largest movement was 2.2e-4 (project model) and 2.5e-4 (Human-GEM). Final imbalance in flux units: 2.9e-10 (project model) and 6.0e-11 (Human-GEM), with no bound exceeded. I found and fixed one error of my own: when the last triangular solve of the correction operator was done in float32, the imbalance of Human-GEM stopped improving at 4.3e-4. The solve must be in float64 and only its result rounded.
  - same distribution: The movements are at most about 3e-4 of the smallest distance between the centre and a bound. The pull changes a draw by a relative 3e-5 at most, while the statistical error at 800 effective samples is about 3.5 %. All exact-moment tests include this step.
  - verdict: adopt
- **Take the absolute value of the ratio (distance to the bound) / velocity in every float32 version of the loop.**
  - settings: PyTorch float32, simplex and cube slice with 40 fluxes, about 32 million reflections each, with and without the fix.
  - baseline: Ratio as first written, without the absolute value.
  - result: Without the fix, 39 and 30 draws left the polytope. A velocity that becomes exactly zero gives minus infinity, so the chain jumps to a wrong bound. With the fix no draw left it. The CUDA kernel uses a fused multiply-add and divides by the absolute value; no zero velocity occurred in a check of 26.5 billion coordinate updates. The same danger exists in a float32 port for the processor, above all with the fast-math option of Numba.
  - same distribution: With the fix the moments and marginal distributions are exact within error (mean squared z-scores between 0.84 and 1.11).
  - verdict: adopt
- **When a draw reaches the maximum number of reflections, reject the whole draw and leave the chain where the draw began.**
  - settings: Simplex with 40 fluxes, caps of 60,000 and of 55 reflections; the small cap rejects 72 % of the draws. 819,200 draws each. Chains started from exact uniform points were tested as well.
  - baseline: The present processor code leaves the chain at the point it had reached, and my first kernel moved it straight on. Neither rule is reversible.
  - result: With 72 % of the draws rejected, the variance was 5.947e-4 against the exact 5.945e-4 and the mean squared z-scores were 0.92, 0.93 and 0.74. In real models no draw reached the cap of 60,000.
  - same distribution: A reversed trajectory has the same number of reflections, so rejecting the whole draw keeps the uniform distribution. Exact uniform starting points stayed uniform after 10 draws in the test.
  - verdict: adopt
- **Do not freeze fluxes that vary very little. Keep them in the arrays, let them move, and never reflect on them when the diagonal of the scaled metric is below 1e-10. Leave blocked fluxes out of the diagnostics.**
  - settings: Project model with 9,595 fluxes of which 9,466 vary; Human-GEM with 12,079 of which 11,470 vary.
  - baseline: Freezing fluxes below a threshold (1e-9 at first, later 1e-14), which caused the drift in the mass balance.
  - result: No speed was lost in the project model. A coordinate with a diagonal below 1e-10 can move at most sqrt(1e-10) x (2n + 2 sqrt(2n)), about 0.24 scaled units, while every bound is at least 1 away, so it cannot reach a bound. In Human-GEM the diagonal values have a clear gap: 609 fluxes lie below 2.1e-15 and all others above 2.9e-12. The 609 blocked fluxes only carry rounding noise (at most 4.1e-8 scaled units) and show a meaningless R-hat of 1.67 and an effective sample size of 38. They must be reported as constants.
  - same distribution: No coordinate is fixed any more, so the walk moves in the full null space. The mass balance in flux units closes to 1e-10.
  - verdict: adopt
- **Human-GEM with the same kernel.**
  - settings: 24 chains x 1,000 draws, 10 draws per launch, two seeds, returned code. 12 coordinates per thread, 64 registers, no spilling to memory.
  - baseline: No processor time for Human-GEM sampling was given. The processor figure of 0.19 million reflections per second would mean about 700 s for the same 24,000 draws (estimate).
  - result: Measured: 22.6 and 22.7 s, 5.95 million reflections per second with everything included, 5,610 reflections per draw, no rejected draw. After 250 draws of burn-in the varying fluxes have a minimum effective sample size of 534, a median of 5,832 and a largest R-hat of 1.045. The slowest fluxes are MAR07762 and MAR04887. GPU memory was 2.0 GB plus the stored draws. Estimated time to a minimum effective sample size of 400, 800 and 4,000 at 0.027 effective samples per draw: 20, 34 and 145 s.
  - same distribution: The chord test passed with the earlier version (mean 0.5005, variance 0.085). Mass balance 6.0e-11, no bound exceeded.
  - verdict: adopt
- **Metric on the GPU with Cholesky-QR applied twice in float64.**
  - settings: Dense factors on the GPU, sparse products on the processor (6 threads). The time includes the polishing of the centre and the upload.
  - baseline: Dense QR on the processor: 20 to 25 s for Human-GEM on 8 threads, as stated in the task. I measured about 51 s for the project model on 8 threads while other agents were running.
  - result: 16.4 s for the project model and 38 s for Human-GEM on the shared machine. The worst relative error of a diagonal entry was 1.8e-4 for Human-GEM, which is good enough for the loop. For Human-GEM this is not faster than the processor QR stated in the task; its advantage is that the matrices are already on the GPU.
  - same distribution: The walk needs an exact projector. The code stops when a diagonal entry and its column norm differ by more than 1 %.
  - verdict: adopt
- **Cheaper metric: a single float64 Cholesky factor with sparse products, or a float32 factor with iterative refinement.**
  - settings: Project model and Human-GEM, GPU.
  - baseline: Cholesky-QR applied twice.
  - result: The single float64 factor took 3.9 s and was accurate for the project model (difference 2.4e-13 after two passes). For Human-GEM it failed: the worst diagonal error was 150 % after one pass and still 8.6e-5 after four. The walk then broke down, with 1,623 rejected draws and corrections of 38 scaled units in one run and undefined values in another. The float32 factor with refinement stopped at a residual near 1e-2 already for the project model.
  - same distribution: It is not preserved for Human-GEM, because the reflections are wrong.
  - verdict: reject
- **Newton iteration for the analytic centre on the GPU.**
  - settings: Float64 Cholesky on the GPU; or a float32 Cholesky factor as preconditioner of float64 conjugate gradients.
  - baseline: 14 to 22 iterations at about 1 s each on 8 threads, as stated in the task.
  - result: Float64 on the GPU: 6.8 s for the project model (18 iterations) and 20 to 22 s for Human-GEM (22 iterations; 41 s in one run on the loaded machine). That is hardly faster than the figure in the task for Human-GEM. The float32 preconditioner took only 2.2 to 2.5 s for the project model, but it did not converge for Human-GEM within 60 iterations, so it needs an automatic fallback to float64.
  - same distribution: The centre only sets the scaling and the starting point. It does not change the uniform target.
  - verdict: optional
- **Float pairs: about 48 bits built from two float32 numbers for position and velocity.**
  - settings: Project model, float32 metric, 14 to 28 chains.
  - baseline: The float32 kernel at 8.26 million reflections per second.
  - result: 6.92 million reflections per second with 28 chains. The largest correction was 1.5e-6 scaled units after 5 draws, about fifty times smaller than in float32. Computed kernel time for 800 effective samples: 11.9 s. Human-GEM ran at 4.10 million per second because registers spill to memory.
  - same distribution: Exact-moment tests passed. After one draw 26 of 28 chains were still on the float64 path, against 2 of 28 in float32.
  - verdict: optional
- **Float64 kernels.**
  - settings: Project model, 28 chains: everything in float64, or float64 state with a float32 scan.
  - baseline: The float32 kernel at 8.26 million reflections per second.
  - result: 0.479 million per second in full float64 and 0.927 million with the float32 scan. Computed time for 800 effective samples: 172 s and 89 s. The second variant is useful as an independent reference on the GPU, not for production.
  - same distribution: All 28 chains of the mixed variant stayed on the float64 path during one draw.
  - verdict: optional
- **Remove fluxes whose bounds are never hit, to shorten the metric rows.**
  - settings: Counted in 90 million reflections of the project model.
  - baseline: All 9,466 varying fluxes are scanned.
  - result: Only 6,215 fluxes were ever hit, and the 5,000 most frequent ones take 99.7 % of the hits. I estimate a gain of about 1.5 times. It is only correct if linear programs prove that the dropped bounds can never be reached.
  - same distribution: Not guaranteed without that proof.
  - verdict: untested
- **Use a published GPU sampler instead.**
  - settings: Documentation, benchmark tables and papers read on the web; nothing was run.
  - baseline: Our kernel on an RTX 3060: project model of dimension 4,207, minimum effective sample size 913 in 10 s.
  - result: I found no published GPU billiard walk with effective sample sizes in seven searches. (1) naja, https://github.com/quothbonney/naja/tree/publication-prep, coordinate hit-and-run, "Sampling is done in double precision throughout the kernel." On one H100, Recon3D (dimension 4,861) with 512 chains took 2,703 s, with a median pooled effective sample size of 832 and a median R-hat of 2.01; the authors write "The Rhat≤1.01 target was not reached; ESS and feasibility passed." For iJO1366 (dimension 581), 16 chains took 6.9 s with a median effective sample size of 1,015. Production runs on A100 cards state "Throughput: ~3,400 samples/sec per GPU." (2) MHAR, https://arxiv.org/pdf/2104.07097, PyTorch in float64, "MHAR experiments were run in a Colab Notebook equipped with an Nvidia P100 GPU": 16,162 hit-and-run steps per second on a hypercube of dimension 5,000, no effective sample sizes. (3) CuFluxSampler.jl, https://github.com/LCSB-BioCore/CuFluxSampler.jl, has no benchmarks and its last commit is from April 2023. (4) hopsy, https://github.com/modsim/hopsy/branches/all, has GPU branches from November and December 2026; its code says "CUDA backend of hopsy (experimental)." and "No installable GPU wheel exists yet, so the hint points to a source build." It gives no performance figures. (5) ACHR.cu, https://joss.theoj.org/papers/10.21105/joss.01363.pdf, on a Tesla K40: 2,240 s for 10,000 points of Recon2 with 1,000 steps each, no effective sample sizes.
  - same distribution: All of them target the uniform distribution, but with walks that need many more steps in these stretched polytopes. The published R-hat of 2.01 for Recon3D shows that those chains had not converged.
  - verdict: reject
- **Write the GPU kernel in Rust.**
  - settings: Judged from the project page; not run.
  - baseline: The C++ kernel through NVRTC.
  - result: The page https://github.com/Rust-GPU/rust-cuda states "The project is still in early development, however." and "Expect bugs, safety issues, and things that don't work." The C++ kernel already uses 94 % of the card's memory bandwidth, so another language cannot make it noticeably faster (estimate). A Rust program could pass the same C++ text to NVRTC if one is ever wanted (not tried).
  - same distribution: Not applicable.
  - verdict: reject
- **Use one of the frameworks named by the user (Clarabel, HiGHS, SCS, JuMP, cuOpt, PETSc, Math.NET Numerics, ScaLAPACK) for the hot loop.**
  - settings: Not run. This is my judgement from what these libraries do.
  - baseline: The C++ kernel through NVRTC.
  - result: They solve optimisation problems or linear algebra problems and have no routine for this loop. They matter for the linear program, the centre and the metric, not here.
  - same distribution: Not applicable.
  - verdict: reject

### Best design

LANGUAGE. Python with PyTorch for everything except the loop. The loop is one C++ CUDA kernel, compiled in memory by NVRTC through cuda.bindings. Both are already installed with PyTorch (cuda.bindings 13.5.0, NVRTC 13.0.88). No nvcc, cmake, CuPy or Rust is needed. The architecture option must be sm_86; the option compute_86 returned an empty binary.

INPUT. S as a scipy sparse matrix with independent rows scaled to norm 1, the right-hand side b, bounds l < u, and the analytic centre v, all float64. Always-tight fluxes are removed beforehand by the linear program.

SCALING. Dm = (1/(v-l)^2 + 1/(u-v)^2)^(-1/2). The coordinate y is the distance to the bound that is nearer to the centre, divided by Dm. Then 0 <= y <= H with H = (u-l)/Dm, and the metric becomes the orthogonal projector P = I - A'(A A')^-1 A with A = S diag(sign x Dm). Every bound is at least 1 away from the centre. This scaling keeps full relative float32 precision near the closer bound.

DATA ON THE GPU. All arrays are float32, stored by rows and padded to a multiple of 1,024 columns (10,240 for the project model, 12,288 for Human-GEM).
- Metric PS with one row per flux: row i = 2 P[i,:] / sum_j P_ji^2, and its own entry is exactly 2.
- Range H, start positions (chains x columns), directions and output (draws x chains x columns), and an int32 count of reflections per draw.
- The sparse matrix A in float64 and the dense correction operator (A A')^-1 A in float32. That operator must be computed in float64 and rounded last.

KERNEL. One block of 1,024 threads per chain, 10 to 12 coordinates per thread, with y, w and h in registers. One pass per reflection moves, reflects and computes the next hit time. A minimum over the warp and then over the block, with one barrier, gives the next bound. The hit coordinate is set exactly to its bound. The time to a bound is (distance)/|velocity|. A draw that exceeds 60,000 reflections is rejected as a whole.

SETTINGS. Travel time 4.0 per draw and 10 draws per launch, which is 0.12 to 0.2 s and stays below the time limit of the display card. Project model: 20 chains x 700 draws, burn-in 100. Human-GEM: 24 chains x 1,500 draws, burn-in 250. One processor thread is enough during sampling.

AFTER EVERY LAUNCH, in float64. Compute the sparse residual, apply the dense correction and repeat until the residual is below 1e-9. Then pull each draw towards the centre by its own largest excess over a bound.

GUARDS THAT STOP THE RUN. The metric is not a projector (more than 1 % error), the centre does not satisfy S v = b to 1e-9, a correction exceeds 1e-2 scaled units, or any draw is rejected. I tested the guards for the metric, the centre and the rejected draws.

INTERFACE.
w = GpuBilliard(S, b, l, u, v, seed=1)
D, reflections, rejected, largest_correction, largest_excess = w.run(20, 700)
V = w.flux(D[100:])
D has the shape draws x chains x fluxes, in float32 scaled coordinates. flux() repeats the correction in float64 and returns flux units. Use store="cpu" for long runs.

DIAGNOSTICS. Compute rank-normalised split R-hat and bulk effective sample size only for fluxes whose diagonal of P is above 1e-14. Report the others as constants.

PREPARATION. HiGHS on the processor for the linear program, Newton with a float64 Cholesky factor on the GPU, and the metric with Cholesky-QR applied twice in float64.

REFERENCE. Keep the Numba float64 code for machines without an NVIDIA card and for a statistical comparison of each new model.

### Expected speedup

MEASURED ON THE RTX 3060.
- Loop alone: 8.26 million reflections per second with 20 chains. That is 19 times the best PyTorch loop (0.431 million) and about 43 times the 6-thread processor figure from the task (0.19 million, which I did not measure myself).
- With random directions and corrections included: 6.67, 7.05 and 7.27 million reflections per second with 16, 20 and 24 chains, or 35 to 38 times the 6-thread figure.
- Project model, 20 chains x 700 draws: 9.97 s, minimum effective sample size 913 after 250 draws of burn-in. The task states about 300 s on 6 threads for a minimum of about 800, so the sampling is about 30 times faster.
- Whole calculation, project model: 36.4 s (linear program 2.4, independent rows 0.9, centre 6.8, metric and set-up 16.4, sampling 10.0).
- Whole calculation, Human-GEM: 89 and 105 s in two runs, of which sampling 24,000 draws took 22.7 s. The minimum effective sample size was 534 after 250 draws of burn-in.

ESTIMATED from the measured rates, with 0.085 effective samples per draw for the slowest flux.
- Project model, 20 chains, overheads included, burn-in 250: 6.9 s for a minimum effective sample size of 400, 10.2 s for 800 and 37 s for 4,000. With a burn-in of 100: 4.8, 8.1 and 34.8 s.
- 6 processor threads by the same formula with burn-in 250: 161, 282 and 1,257 s. The gain is therefore 23, 28 and 34 times.
- 12 processor threads at an assumed 0.30 million reflections per second: 129, 207 and 836 s.
- Human-GEM with 24 chains at 0.027 effective samples per draw: 20, 34 and 145 s.

### Risks

- A wrong metric breaks the walk without an error message from the GPU. With a metric from a single Cholesky factor, Human-GEM gave 1,623 rejected draws in one run and undefined values in another. The guards in the returned code must stay.
- Float32 drift depends on the scaling. In a deliberately badly scaled small test with no correction for 20 draws, the mean was biased (0.024867 instead of 0.025000) and the constraint was off by 1.3 %. Watch the largest correction. If it exceeds 1e-3 scaled units, use fewer draws per launch or float pairs.
- The RTX 3060 also drives the display and its time limit for kernels is active. Long launches would be killed and the desktop may stutter. Keep launches at 0.1 to 0.2 s.
- A float32 trajectory leaves the float64 trajectory within one draw (26 of 28 chains). Results can only be compared statistically, not path by path.
- The effective sample size of the slowest flux is itself noisy: 0.07 to 0.105 per draw for the project model and 0.02 to 0.03 for Human-GEM. Check it after every run and add draws if needed.
- A burn-in of 100 draws was verified for the project model only. Every new model or condition needs its own R-hat check.
- Models with more than 12,288 fluxes need more than 12 coordinates per thread. Registers would then probably spill to memory and slow the kernel down (estimate).
- The code needs an NVIDIA card and the low-level interface of cuda.bindings, which can change between versions. Pin the PyTorch and cuda.bindings versions. The current cuda.bindings version is 13.5.1; 13.5.0 is installed.
- Preparation is now the longest part: about 26 s of 36 s for the project model and about 66 to 83 s of 89 to 105 s for Human-GEM. A faster loop would no longer shorten the total much.
- The processor figures come from the task and I did not measure them. Other agents were using the machine (load average 4 to 27), so preparation times may be shorter on a free machine.
- Side effect to report: an empty directory, a torchinductor folder under /tmp, appeared, most probably when I listed the compile back ends of PyTorch. I left it in place. I created, changed and installed nothing else.

### Recommendation

Use the C++ kernel in the code field. PyTorch's own NVRTC library compiles it in memory, so nothing has to be installed. It performs 8.3 million reflections per second, about 43 times the 6-thread figure. With 20 chains of 700 draws, the project model reached a minimum effective sample size of 913 in 10 seconds, against about 300 seconds on 6 threads. I estimate 34 seconds for 800 effective samples on Human-GEM.

Do not use a plain PyTorch loop: it reaches 0.43 million reflections per second at best, and more chains only add burn-in, so it saves almost nothing.

Use float32 only inside the loop. Restore the mass balance in float64 after every 10 draws, and keep the guards that stop an unhealthy run. Compute the metric with Cholesky-QR applied twice, because the cheaper variant broke the walk on Human-GEM. Keep the Numba float64 code as the reference and for machines without an NVIDIA card.

Rust on the GPU and the published GPU samplers are not worth the effort. Preparation (linear program, centre, metric) now takes longer than sampling, so any further optimisation should go there.

## formulation

### Answers

- **F1: rank and constant fluxes**
  - problem: The present code calls a flux constant when the diagonal of the projector I - Q Q^T falls below a threshold. That diagonal is the square of the flux's relative width, so a relative width of 1e-8 gives 1e-16, which is the size of the rounding error. No threshold on this quantity can separate narrow fluxes from constant ones. On Human-GEM the corrected rule (1e-14) still freezes 22 fluxes that vary, and the old rule (1e-9) freezes 110.
  - fix: Decide on a quantity that is linear in the width. Take the stoichiometric matrix of the fluxes that the linear program left free, multiply each column by D^-1/2 (the width of the flux at the interior point) and divide each row by its largest entry. Then run Gauss-Jordan elimination with row exchanges, going from the widest flux to the narrowest and using the largest remaining entry of the column as the pivot. A column with no pivot above 1e-9 is a free flux. A flux is constant when its row of the resulting null-space matrix is zero. Stop with an error if the smallest accepted pivot and the largest rejected one are less than a factor of 1e4 apart. This one step gives the rank, the constant fluxes, the proportional fluxes and a sparse null-space basis. Eliminate on the original matrix, not on one with merged columns: rounding in the merge ratios raised the rank from 2,063 to 2,065 in my test.
  - keeps uniform: Yes, because it only identifies the affine hull correctly. The present rule does not keep it: freezing a flux that varies samples a slice of the polytope.
  - evidence: Measured on 8 threads. Human-GEM (7,642 x 12,079): rank 7,455 in 1.3 s, smallest accepted pivot 1.4e-6, largest rejected 2.5e-15; scaled null-space rows are at least 1e-6 for varying fluxes and at most 1e-15 for constant ones. Project model (5,514 x 9,595): rank 5,388 in 0.3 s, smallest accepted pivot 1.4e-6, largest rejected 5.7e-15. I checked three of the 22 frozen fluxes with linear programs (HiGHS, feasibility tolerance 1e-9): MAR06424 ranges from -0.0057 to 0, MAR06668 from 0 to 0.0029 and MAR09269 from -0.0057 to 0, with bounds of -1,000 and 1,000.
- **F1: scaling and factorisation**
  - problem: The range of the diagonal of R (4.5e-5 to 710) is not itself a defect. Householder QR of D^-1/2 S^T is insensitive to the scaling of the rows of S, because those rows are the columns of the factored matrix. The real problems are the constant-flux rule above and the cost: the QR step takes 8 to 25 s and the metric about 1 GB per condition.
  - fix: In production, drop the dense factorisation: the scaling and elimination above replace Newton, QR and the metric. If the metric is kept for the billiard check, two passes of Cholesky can replace QR (form the Gram matrix, factorise, solve, and repeat once on the result). One pass is not accurate enough. Column pivoting adds nothing once the elimination has fixed the rank. I did not test sparse QR.
  - keeps uniform: Yes. Any positive definite metric on the null space leaves the uniform distribution exact.
  - evidence: Measured on the project model with 6 threads: Cholesky 0.2 s, triangular solve 1.0 s and projector 1.9 s for one pass, against 8 to 11 s for QR. I tested the second pass for accuracy but did not time it. Orthogonality error after one pass: 3.8e-9 on the project model and 0.064 on Human-GEM. After two passes the rounding noise on constant fluxes is 4.6e-15, against about 2e-15 for QR. Estimate: the scaled matrix of Human-GEM has a condition number near 2e7. Source (https://ar5iv.labs.arxiv.org/html/1809.11085): "the applicability of CholeskyQR2 is still limited by the requirement that the Cholesky factorization of the Gram matrix runs to completion." The paper puts the limit near u^(-1/2), roughly 1e8, so Human-GEM is inside it, but not by much.
- **F1: accuracy of the mass balance**
  - problem: Errors in the mass balance come from two places. The present billiard on Human-GEM drifts by 2.0e-4 per 25 steps; I infer, but did not prove, that the 22 wrongly frozen fluxes cause it. My own prototype ended a long Human-GEM run with residuals of up to 7.5e-5. Replaying that run showed a one-off error from the preparation, not a drift: when changing bases, the code set entries below an absolute 1e-11 to zero, and that damaged one of the four pilot bases.
  - fix: Use three safeguards. (1) When two numbers are subtracted during a change of basis, set the result to zero only if it is below 1e-11 times the larger of the two. (2) Before using a basis, require that one typical step along each of its vectors changes the mass balance by less than 1e-9, and rebuild the basis otherwise. (3) At the end of each phase and at every stored draw, recompute the dependent fluxes from the free ones with the basis from the elimination, which is one sparse product.
  - keeps uniform: Yes, up to rounding. In a normal run the recomputation moved no flux by more than 3.5e-8, and no bound was violated afterwards.
  - evidence: Measured on Human-GEM. With the absolute threshold, the four pilot bases had errors per typical step of 5.7e-11, 1.0e-5, 8.1e-11 and 5.0e-11, and the residual after the pilot was 7.5e-5. With the relative test the errors were at most 9.2e-11 and the residual was 2.4e-9; the next bases had 11 % more entries per vector (84.4 instead of 76.2). The residual then grows to about 1e-8 to 2e-8 in 1,500 to 4,000 sweeps, and recomputing the dependent fluxes brings it back to 4.7e-10 or less.
- **F2: thin slab**
  - problem: A flux confined to a narrow range is harmless if the sampling directions follow the slab, and very slow if they do not. The billiard follows it through the metric. One-dimensional draws follow it only if narrow combinations of fluxes are themselves coordinates of the basis.
  - fix: Choose each basis by typical slack, which is the median distance of a flux to its nearest bound in a short pilot run. Exchange dependent and free fluxes until no dependent flux moves by more than twice its own typical slack when a free flux moves by its typical slack. At run time, detect trouble with R-hat, with the effective sample size of every flux, and by recomputing this ratio from the production draws.
  - keeps uniform: Yes. The basis only sets the directions, and it is frozen before production.
  - evidence: Measured. Toy needle |x - y| <= eps, effective draws per 1,000 sweeps for eps = 0.1, 0.01 and 0.001: 17.5, 0.48 and 0.054 with the raw coordinates, and 975, 997 and 998 with the chosen basis. Project model with r0399 between 99 and 100.5 (6 threads, 48 chains, 48 bases): 8,640 draws in 8.7 s, smallest effective sample size 2,154, R-hat at most 1.020. The mean of r0399 is 99.1797 +- 0.0017, against 99.1807 from the billiard.
- **F2: nearly parallel facets**
  - problem: The billiard stays exact but slows down as 1/angle, because the trajectory bounces between the two facets.
  - fix: Record the mean and the largest number of reflections per trajectory, and compare them with a reference run of the same model. The remedy is a metric or a basis that contains the direction of the wedge. One-dimensional draws have no reflections, so each draw costs the same whatever the angle, but their mixing still depends on the basis.
  - keeps uniform: Yes.
  - evidence: Measured on a toy wedge with angles 0.1, 0.01 and 0.001: 33.5, 321 and 3,208 reflections per trajectory on average, and at most 145, 1,385 and 10,675. The sample mean stayed correct (2/3). Source, paraphrased: Polyak and Gryazina (https://ar5iv.labs.arxiv.org/html/1211.3932) give at most ceil(pi/alpha) reflections in a plane angle alpha.
- **F2: corners and the limit on reflections**
  - problem: When a trajectory reaches the limit on reflections, the present code continues from the last point it hit, which is biased. The published rule that tries again with a new direction is biased too. Both break the symmetry between a trajectory and its reverse.
  - fix: If the billiard is used, return to the starting point and count it again as a draw. One-dimensional draws have no trajectories, so the problem disappears.
  - keeps uniform: Only the rule that stays and counts the point again keeps it.
  - evidence: Measured on a simplex with 11 coordinates where 5.9 % of the trajectories reached the limit. Exact values: E[sum x^2] = 0.166667 and E[min x] = 0.0082645. Present code: 0.16790 +- 0.00002 and 0.007882 +- 0.000008 (biased). New direction: 0.16569 +- 0.00004 and 0.008395 +- 0.000007 (biased). Stay and count again: 0.16668 +- 0.00005 and 0.008268 +- 0.000008 (exact within the error). With the old 1e-9 rule, 338 to 417 trajectories reached the limit on Human-GEM; in my own billiard check on Human-GEM none did. Sources: Polyak and Gryazina (https://ar5iv.labs.arxiv.org/html/1211.3932): "If a point with nonsmooth boundary is met or the number of reflections exceeds R, go to step 3." Chalkis et al. (https://ar5iv.labs.arxiv.org/html/2012.05503): "It is useful to set a bound, say ρ, on the number of reflections to avoid computationally hard cases where the trajectory may stuck in corners." Their pseudocode returns the starting point in that case.
- **F2: duplicate and proportional constraints**
  - problem: Repeated or proportional bounds could cause extra reflections or ambiguous hits.
  - fix: No special treatment is needed. Merging proportional fluxes removes most duplicates anyway and keeps the tighter bound.
  - keeps uniform: Yes.
  - evidence: Measured on a toy with duplicated and proportional facets offset by 0, 1e-15 and 1e-12: mean 0.50007 and variance 0.08316 (exact 0.5 and 0.08333), with no violation and no extra reflections.
- **F2: fixed nonzero fluxes and conditions that lower the dimension**
  - problem: A flux fixed at a nonzero value is harmless once it is moved to the right-hand side. The risk is a condition that makes other fluxes constant as well, because an interior point or a null space carried over from another condition is then wrong.
  - fix: For every condition, move fixed fluxes to the right-hand side and rerun the linear program and the elimination. Check that the indicator of the linear program is close to 0 or 1 for every flux and never in between.
  - keeps uniform: Yes, if the affine hull is recomputed for each condition. Otherwise the target is wrong.
  - evidence: Measured: reading the model and solving the linear program takes 4.3 s on the project model and 5.4 s on Human-GEM, and the elimination adds 0.3 s and 1.3 s. The indicator is clean on both models, with 225 and 661 always-tight fluxes and, on Human-GEM, no value between 1e-9 and 0.999. It is not clean yet on the infant whole-body model (see F5).
- **F2: infinite bounds**
  - problem: The uniform distribution exists only on a bounded polytope. The kernel is also compiled with fast-math flags that let the compiler assume there are no infinities, so its result with infinite bounds is not guaranteed.
  - fix: Before sampling, solve one linear program on the recession cone and stop if an unbounded direction exists. Replace every infinite bound that the other constraints imply by its true finite value.
  - keeps uniform: Yes. Replacing an implied bound by its true value does not change the polytope.
  - evidence: Measured on a unit cube with one redundant infinite bound and 20,000 trajectories: the present kernel gave mean 0.500 and variance 0.0835 (exact 0.5 and 0.0833) with no failed trajectory. I therefore found no actual error, and the risk is formal. All bounds in Human-GEM are finite and at most 1,000 in size.
- **F3: steps that keep the uniform distribution**
  - problem: Several reductions make the problem smaller, and the question is which of them are exact.
  - fix: These are exact: (1) merging proportional fluxes into one and intersecting their bounds; (2) eliminating fluxes and metabolites by substitution, as long as the bounds of each eliminated flux are kept as inequalities; (3) dropping bounds that flux variability analysis proves are never reached; (4) tightening a bound to the true range of the flux; (5) changing the basis or the metric. Do the first in the first version. The third is optional, because it saves little.
  - keeps uniform: Yes for all five. Merging and substitution are linear maps with a constant Jacobian, dropping or tightening as described does not change the set, and the basis and the metric only affect how the sampler moves.
  - evidence: Proof that all never-active bounds can be dropped together: if the polytope grew, the segment from an old point to a new point would cross a dropped bound at a point of the old polytope, where that bound would be active, which is a contradiction. Measured: merging reduces 9,466 varying fluxes to 6,322 on the project model and 11,492 to 7,317 on Human-GEM, and the reflections per draw stay the same (5,008 against 5,002). In 25.2 million chord ends, 7,093 of 12,646 bounds were hit at least once, but only 13.6 % of the null-vector entries belong to fluxes that never limited a draw, so dropping bounds can save at most about 14 %.
- **F3: steps that change the distribution**
  - problem: Some common preprocessing steps look harmless but change the target.
  - fix: Avoid these steps, or declare them as changes of the model: splitting a reversible reaction into forward and backward parts; merging parallel reactions by adding their bounds; deleting or forbidding internal loops; fixing a narrow flux at one value; dropping bounds that are sometimes active.
  - keeps uniform: No.
  - evidence: Proof for splitting: if the forward and backward fluxes are uniform on [0,1]^2, the net flux has a triangular density on [-1,1] with variance 1/6, while a uniform net flux has variance 1/3. The same argument covers parallel reactions: the total of two independent uniform fluxes is triangular, and merging them into one flux makes it uniform.
- **F4: main proposal**
  - problem: Each billiard draw needs 5,000 to 5,600 reflections, and each reflection reads and writes every flux, so one draw costs 0.1 core-seconds or more.
  - fix: Replace the billiard by exact one-dimensional uniform draws along sparse null-space vectors (coordinate hit-and-run). This raises the smallest effective sample size per core-second by about 40 to 70 times on the project model. Each vector changes one free flux and the dependent fluxes that balance it, about 70 to 80 entries on average. One sweep goes through all vectors of one basis, and each sweep picks one of 48 bases at random. Build the bases as described under 'F2: thin slab', multiplying the typical slacks by log-normal noise (standard deviation 0.7) so that the bases differ, and freeze them before production. Run eight chains side by side per thread, all using the same vector but their own random numbers.
  - keeps uniform: Yes. For any fixed direction, a uniform draw on the chord through the current point leaves the uniform distribution unchanged. The order of the directions and the choice of basis do not depend on the current point, so every sweep keeps it as well. Each basis spans the whole null space, so the whole polytope can be reached. The bases must not be adapted during production.
  - evidence: Measured in the same process on the project model, one chain at a time per thread: 6.76 effective draws per core-second for the slowest flux, against 0.59 for the billiard with merged fluxes (11 times), and 16 times at the median. Running eight chains side by side made a sweep 2.3 to 2.7 times faster in the same run; at lower machine load it takes 0.31 to 0.38 ms per chain. Converged runs on 8 threads: on the project model, 33.8 s of sampling gave a smallest effective sample size of 6,859 out of 10,240 draws and R-hat at most 1.0037; on Human-GEM, 42.8 s gave 6,405 out of 9,600 and R-hat at most 1.0040. The means agree with the billiard: the standardised differences have standard deviation 1.005 on the project model and 1.043 on Human-GEM, where 1 is expected. Source: Laddha and Vempala (https://arxiv.org/abs/2009.11338) state that "the mixing time of the Coordinate Hit-and-Run (CHAR) algorithm on K is polynomial in n and D", and also "showing that it is strictly worse than hit-and-run or the ball walk in the worst case." That is why the choice of basis and an independent check matter. A web search found no paper that uses this combination for flux models. The closest work I found switches between lattice bases for integer problems (Hazelton and others, Biometrika, DOI 10.1093/biomet/asaa083); I know it only from a search summary.
- **F4: the other ideas**
  - problem: Which of the other proposals raise the smallest effective sample size per second?
  - fix: None of them improves on the sparse draws. (1) Mixing the billiard with sparse draws loses at equal cost. (2) A random trajectory length gives no clear gain, whereas a shorter fixed length (1.5 instead of 4) makes the billiard about twice as efficient. (3) A metric from the sample covariance is about three times better per reflection than the present metric at length 4, and 1.4 to 1.9 times better than at length 1.5. I built it from 21,000 good draws, so it is useful only for the billiard check. (4) Vaidya-type weights give no gain; I did not test Lewis weights. (5) Draws along facet normals or principal directions have chords that are too short. (6) The model does not split into independent blocks.
  - keeps uniform: Yes for all of them, provided that the metric, the directions and the distribution of the length are fixed before production.
  - evidence: Measured on the project model, effective draws per million reflections for the slowest flux and the 5th percentile: length 4, 5.7 and 34.4; random length with mean 4, 11.0 and 35.0; length 1.5, 24.1 and 78.5; Vaidya-type weights, 8.5 and 32.4; covariance metric at length 3.3, 45.2 and 106.6. Mixture at equal cost: 6.99 effective draws per core-second for the slowest flux, against 13.40 for sparse draws alone. Median chord length in standard deviations: 1.52 for sparse vectors, 0.10 for facet normals and 0.065 for the first 100 principal directions, because a dense direction runs into thousands of bounds. Blocks: linking fluxes with correlations above 1e-4 puts 9,460 of 9,466 fluxes in one block. I first inferred that the covariance metric could not help, because the marginal widths already matched the present metric; the direct test proved me wrong.
- **F5: coupling constraints**
  - problem: Slack variables or extra rows in the dense metric do not fit in memory. The infant whole-body model has 60,436 balances and 109,148 coupling rows, so the Gram matrix would take 230 GB and the metric 304 GB, and this machine has 123 GB.
  - fix: First propagate the fixed fluxes through the balances. A coupling row that is left with one free flux is simply a bound on that flux. The remaining rows tie many fluxes to the biomass flux of one organ. Keep that biomass flux as a free flux in every basis and treat each row as a bound that moves with it, so that only the draw along the biomass vector has to scan all the rows of that organ. Fix the biomass fluxes where the study allows it. Explicit extra rows in the scan are also exact and simpler, but they cost more.
  - keeps uniform: Yes. The rows are ordinary linear inequalities, and every chord takes them into account. They do change the polytope, so the result differs from the uncoupled model.
  - evidence: Measured on the infant whole-body model (85,662 reactions): 106,687 of the 106,689 coupling rows with two entries contain exactly one of 31 biomass fluxes. The whole-body objective is fixed at 1.0076, and propagating the fixed fluxes fixes 6,924 more. After that, 104,630 coupling rows (95.9 %) are simple bounds, 2,116 contain no free flux and 2,402 (2.2 %) remain. Measured on the project model with 12,642 artificial rows tied to biomass (6 threads, best of five interleaved timings): 0.306 ms per sweep and chain without the rows, 0.403 ms with moving bounds (1.3 times) and 1.108 ms with explicit rows (3.6 times). The two versions agree (standardised differences of the means have standard deviation 1.032), and no row was violated. Weak point: a free biomass flux mixed slowly, with about 100 effective draws out of 5,760 and R-hat 1.42, while every other flux had at least 1,625. Not solved: on this whole-body model the interior-point linear program (HiGHS, one thread) ended with status Unknown after 140 s, and a dense elimination would need 41 GB.
- **F6: order of work**
  - problem: What belongs in the first version, in order of benefit against effort?
  - fix: First version, in this order: elimination on the original matrix; merging of proportional fluxes; sparse one-dimensional draws in 48 bases; eight chains side by side per thread; the three accuracy safeguards; a stopping rule based on R-hat and effective sample size; the billiard as an independent check. Later: whole-body models with moving bounds and a sparse elimination. Leave out: Newton, QR and the dense metric in production, random trajectory lengths, other barriers, block splitting, the mixture with the billiard, dense directions and single precision.
  - keeps uniform: Yes for everything in the first version.
  - evidence: Measured time from the model file to a converged sample on 8 threads of a busy machine, including about 20 s of diagnostics: 69 s for the project model and 100 s for Human-GEM. The present code needs about 300 s of sampling on 6 threads per condition on the project model, for a smallest effective sample size of 809. The prototype is about 145 dense lines of Python.
- **Notes on this work**
  - problem: Limits of the measurements, side effects, and where the prototype is.
  - fix: Repeat the speed figures on an idle machine before relying on them. The prototype exists only in this agent's transcript. Print it with the command in the evidence field. Then replace the line 'x=T[i,c]-f*T[p,c]; T[i,c]=x if abs(x)>1e-11 else 0.0' in the function mv by 'g=f*T[p,c]; x=T[i,c]-g; T[i,c]=x if abs(x)>1e-11*max(abs(g),abs(T[i,c])) else 0.0'.
  - keeps uniform: Not applicable.
  - evidence: Other agents used the machine throughout, with a load between 4 and 30. One timing was badly distorted: moving bounds first looked 3.3 times slower, and the interleaved repeat gave 1.3. The baseline figures of the present code come from its own earlier runs unless I say 'same process'. The converged runs used the prototype before the rounding fix, with mass-balance residuals of 6.7e-9 on the project model and 3.0e-5 on Human-GEM in the one chain checked. Several foreground commands ran for up to about 170 s, longer than the one-minute guideline. The web fetch tool saved a PDF copy of one paper by itself at (record of the planning session) I wrote no other file, and the repository is unchanged. Command (tested): python3 -I -c " import json s=None for l in open('(record of the planning session) try: c=json.loads(l).get('message',{}).get('content') except Exception: continue for b in (c if isinstance(c,list) else []): q=str(b.get('input',{}).get('command','')) if b.get('type')=='tool_use' else '' if 'fluxes with Rhat>=1.01: {' in q and 'def rref(M,order,tol)' in q and 'def last(' not in q: s=q print(s)"

### Experiments

- **Exact one-dimensional draws along sparse null-space vectors instead of the billiard**
  - settings: Project model, same process, 6 threads, 12 bases, one chain at a time per thread, 16 sweeps per draw, 4,320 draws in 73 core-seconds
  - baseline: Billiard with merged fluxes and trajectory length 4, 4,500 draws in 534 core-seconds: 0.59 / 1.45 / 3.17 effective draws per core-second (slowest flux / 5th percentile / median)
  - result: 6.76 / 20.66 / 49.56 effective draws per core-second, 11 to 16 times more. The means agree: the standardised differences have standard deviation 1.005 and the largest is 3.75.
  - verdict: adopt
- **Eight chains side by side per thread**
  - settings: Project model, 48 bases, double precision; thread scaling measured as best of three
  - baseline: One chain at a time: 1.16 to 1.30 ms per sweep and chain
  - result: 0.48 to 0.55 ms in the same run, 2.3 to 2.7 times faster. At lower machine load: 0.333 ms on 1 thread, 0.360 on 4 and 0.382 on 8, so 8 threads do 7.0 times the work of one. The billiard's time per reflection rises from 20 microseconds on one thread to 31 to 38 on 6 to 8.
  - verdict: adopt
- **Complete run to convergence with the proposed sampler**
  - settings: 8 threads, 48 bases, 64 chains, 800 sweeps of burn-in per chain. Project model: 160 draws per chain, one every 56 sweeps. Human-GEM: 150 draws per chain, one every 64 sweeps. Machine load 6 to 11.
  - baseline: Present code, earlier runs. Project model: 299 s on 6 threads, 9,600 draws, smallest effective sample size 809. Human-GEM: 71 s of preparation and 178 s on 8 threads, 5,600 draws, smallest effective sample size 71, R-hat up to 1.107.
  - result: Project model: 33.8 s of sampling, smallest effective sample size 6,859, R-hat at most 1.0037. Human-GEM: 42.8 s, smallest 6,405, R-hat at most 1.0040. No flux reaches 1.01 in either model. Slowest flux per core-second in these runs: 25 against 0.54 on the project model, and 19 against 0.064 on Human-GEM. Shorter runs gave 21 to 37 and 11 to 25; for example, 6.4 s on the project model gave a smallest effective sample size of 1,876 with R-hat up to 1.031.
  - verdict: adopt
- **Independent check of the new sampler on Human-GEM with the billiard**
  - settings: The project's own billiard kernel with the covariance metric and length 3.3, 2,580 draws, 239 core-seconds
  - baseline: Sparse draws on the same model
  - result: Standardised differences of the means have standard deviation 1.043, and the largest is 4.27. The shares of billiard draws below the 5, 50 and 95 % quantiles of the sparse draws are 0.0501, 0.5000 and 0.9501. No trajectory reached the reflection limit.
  - verdict: adopt
- **Chains started far apart**
  - settings: Project model, starts at 6 vertices, 9 to 13 standard deviations away, 5,400 draws in 132 core-seconds
  - baseline: All chains start at the interior point
  - result: R-hat at most 1.005 and smallest effective sample size 1,060, so the starting point is forgotten after burn-in.
  - verdict: adopt
- **Search for slow combinations of fluxes that the check of single fluxes would miss**
  - settings: Project model, sparse draws; the slowest combination was fitted on some chains and judged on others
  - baseline: Slowest single flux: 530 effective draws in the judging chains
  - result: The slowest fitted combination had 716 effective draws, the first 600 principal components at least 2,380, and 1,000 random combinations at least 3,660. Nothing was slower than the slowest single flux.
  - verdict: adopt
- **One null-space basis from plain row reduction, not chosen by typical slack**
  - settings: Project model, 8 threads, 64 chains, 6,400 draws, 34 to 37 sweeps per draw, 44 to 47 core-seconds
  - baseline: 48 chosen bases: 1,383 / 4,304 / 6,423 effective draws (slowest / 5th percentile / median) in 66 core-seconds, R-hat at most 1.034
  - result: It fails. With the columns in the model's order: 65 / 65 / 166 effective draws, R-hat up to 22.8, and only 22 % of the fluxes below 1.01. With a random order: 65 / 65 / 413 and R-hat up to 22.3.
  - verdict: reject
- **Number of bases, one picked at random per sweep**
  - settings: Project model, one chain at a time per thread
  - baseline: 1 basis: 2.22 / 15.4 / 41.7 effective draws per core-second (slowest / 5th percentile / median)
  - result: 4 bases: 5.42 / 32.2 / 56.3. 16 bases: 8.01 / 32.9 / 53.0. 48 bases: 11.61 / 35.7 / 54.4. More bases mainly help the slowest fluxes. 48 bases take about 320 MB.
  - verdict: adopt
- **Merging proportional fluxes**
  - settings: Both models, groups found from the null-space matrix
  - baseline: 9,466 varying fluxes on the project model and 11,492 on Human-GEM
  - result: 6,322 and 7,317 fluxes remain (33 % and 36 % fewer). The reflections per draw do not change (5,008 against 5,002), so the cost falls with the number of rows.
  - verdict: adopt
- **Elimination on the scaled original matrix instead of a threshold on the projector diagonal**
  - settings: Both models, 8 threads, tolerance 1e-9
  - baseline: The threshold 1e-14 freezes 22 varying fluxes on Human-GEM, and 1e-9 freezes 110
  - result: Accepted pivots are at least 1.4e-6 and rejected ones at most 5.7e-15, so the decision is clear. It takes 0.3 s and 1.3 s. Linear programs confirmed that three of the 22 frozen fluxes vary.
  - verdict: adopt
- **Scale-free rounding test in the change of basis**
  - settings: Human-GEM, four pilot bases, same random numbers
  - baseline: Absolute threshold 1e-11: one basis had an error of 1.0e-5 per typical step, and the mass-balance residual after the pilot was 7.5e-5
  - result: All errors are at most 9.2e-11 and the residual is 2.4e-9. The vectors of the next bases have 11 % more entries.
  - verdict: adopt
- **Rule for billiard trajectories that reach the reflection limit: return to the start and count it again**
  - settings: Toy simplex with 11 coordinates, 5.9 % of trajectories at the limit; exact E[min x] = 0.0082645
  - baseline: Present code 0.007882 +- 0.000008; new direction 0.008395 +- 0.000007; both biased
  - result: 0.008268 +- 0.000008, exact within the error
  - verdict: adopt
- **Thin-slab condition with r0399 between 99 and 100.5**
  - settings: Project model, 6 threads, 48 chains, 48 bases, 8,640 draws in 8.7 s
  - baseline: Billiard: 9,600 draws in about 300 s, smallest effective sample size 911, mean of r0399 99.1807
  - result: Smallest effective sample size 2,154, R-hat at most 1.020, mean of r0399 99.1797 +- 0.0017
  - verdict: adopt
- **Billiard metric from the sample covariance after a pilot run**
  - settings: Project model, metric from 21,000 sparse draws, trajectory length 3.3
  - baseline: Metric from the analytic centre at length 4: 5.7 / 34.4 / 79.9 effective draws per million reflections (slowest / 5th percentile / median)
  - result: 45.2 / 106.6 / 159.8. This is useful for the independent check, but the pilot needs draws that the billiard alone cannot supply cheaply.
  - verdict: optional
- **Shorter fixed trajectory, length 1.5 instead of 4**
  - settings: Project model, metric from the analytic centre
  - baseline: Length 4: 5.7 / 34.4 / 79.9 effective draws per million reflections
  - result: 24.1 / 78.5 / 157.3, about twice as efficient. Worth using if the billiard stays the main sampler.
  - verdict: optional
- **Random trajectory length (exponential with mean 4)**
  - settings: Project model, metric from the analytic centre
  - baseline: Fixed length 4: 5.7 / 34.4 / 79.9 effective draws per million reflections
  - result: 11.0 / 35.0 / 66.2. The noisy minimum rises, the 5th percentile does not change and the median falls.
  - verdict: reject
- **Vaidya-type weights for the metric**
  - settings: Project model, trajectory length 4
  - baseline: Log-barrier weights: 5.7 / 34.4 / 79.9 effective draws per million reflections
  - result: 8.5 / 32.4 / 78.1, no gain
  - verdict: reject
- **Lewis weights for the metric**
  - settings: Not run
  - baseline: Log-barrier weights
  - result: Not tested. I expect little, because Vaidya-type weights gave no gain and the dense metric is no longer needed in production.
  - verdict: untested
- **Mixture of the billiard and sparse draws**
  - settings: Project model, equal cost, 24 bases; billiard with the covariance metric at length 0.4 plus 10 sweeps
  - baseline: Sparse draws alone: 13.40 / 37.29 / 55.92 effective draws per core-second (slowest / 5th percentile / median)
  - result: 6.99 / 16.63 / 30.92, so the billiard part only costs time
  - verdict: reject
- **Exact one-dimensional draws along facet normals or principal directions**
  - settings: Project model, mean chord length over 64 states; 400 facet normals and the first 100 principal directions
  - baseline: Sparse null-space vectors: median chord of 1.52 standard deviations of the flux that moves most
  - result: 0.10 standard deviations for facet normals and 0.065 for principal directions, and each such vector changes nearly every flux
  - verdict: reject
- **Splitting the state into nearly independent blocks**
  - settings: Project model, fluxes linked when their correlation exceeds a threshold
  - baseline: One block of 9,466 fluxes
  - result: At a threshold of 1e-4 the blocks have 9,460, 3 and 3 fluxes. At 0.01 the largest block still has 9,173.
  - verdict: reject
- **Dropping bounds that are never reached**
  - settings: Project model, 25.2 million chord ends counted
  - baseline: 12,646 bounds in every scan
  - result: 7,093 bounds were hit at least once, but fluxes that never limited a draw hold only 13.6 % of the null-vector entries, so the saving is at most about 14 %.
  - verdict: optional
- **Single precision, or 16 chains side by side**
  - settings: Project model, 1 thread, best of three, values stored as offsets from a reference point
  - baseline: 8 chains in double precision: 0.333 ms per sweep and chain
  - result: 8 chains in single precision: 0.333 ms. 16 chains: 0.328 ms in double and 0.308 ms in single precision. The gain is at most 8 %.
  - verdict: reject
- **Coupling rows as moving bounds, against explicit extra rows**
  - settings: Project model with 12,642 artificial rows tied to biomass, 6 threads, 48 chains, best of five interleaved timings
  - baseline: No coupling rows: 0.306 ms per sweep and chain
  - result: Moving bounds 0.403 ms (1.3 times) and explicit rows 1.108 ms (3.6 times). Both give the same distribution, and no row was violated. Only the free biomass flux mixes slowly: about 100 effective draws of 5,760.
  - verdict: adopt
- **Dedicated compensating direction for a free biomass flux**
  - settings: Same coupled model, 8 or 32 extra draws per sweep along the direction that disturbs the typical slacks least
  - baseline: 932 sweeps, or 376 ms, per effective draw of the biomass flux
  - result: 435 and 252 sweeps per effective draw, but 308 and 585 ms, because the extra draws are expensive. Its chord is no longer than that of the sparse vectors (0.12 standard deviations).
  - verdict: reject
- **Turning coupling rows into bounds by propagating fixed fluxes**
  - settings: Infant whole-body model, 109,148 coupling rows, whole-body objective fixed
  - baseline: All rows treated as general inequalities
  - result: 104,630 rows (95.9 %) become simple bounds, 2,116 have no free flux and 2,402 (2.2 %) remain. This took about 1 s.
  - verdict: adopt
- **The present linear program for the interior point, applied to the infant whole-body model**
  - settings: HiGHS interior point without crossover, 1 thread, 210,197 rows and 233,880 columns after propagation
  - baseline: About 4 to 5 s on the project model and Human-GEM, including reading the file
  - result: It ended with status Unknown after 140 s, and 74,470 of 77,159 indicators were undecided. As it stands, this step does not work at whole-body size.
  - verdict: reject
- **Infinite bounds in a kernel compiled with fast-math flags**
  - settings: Toy unit cube with one redundant infinite bound, 20,000 trajectories, 1 thread
  - baseline: Flags without the promise that there are no infinities: mean 0.501, variance 0.0836
  - result: Present flags: mean 0.500 and variance 0.0835 (exact 0.5 and 0.0833), with no failed trajectory. Replacing infinite bounds by finite ones is only a precaution.
  - verdict: optional

### First version

- Elimination on the scaled original matrix, with a check of the gap between accepted and rejected pivots. It replaces the constant-flux rule and corrects the 22 fluxes that are wrongly frozen on Human-GEM.
- Merging of proportional fluxes with intersected bounds, which leaves about one third fewer rows.
- Exact one-dimensional draws along sparse null-space vectors, with 48 bases chosen by typical slack in a short pilot, frozen before production, and one basis picked at random per sweep.
- Eight chains side by side per thread, each with its own random numbers.
- Three accuracy safeguards: the scale-free rounding test, a mass-balance check of every basis before use, and recomputing the dependent fluxes from the free ones at every stored draw.
- A stopping rule: extend the run until every flux has R-hat below 1.01 and an effective sample size of at least 1,000. Runs of about 9,000 to 9,600 sweeps per chain met it easily on both models; I estimate that about 5,000 would be enough.
- The billiard as an independent check on a few conditions, comparing means and quantiles. Use merged fluxes, return to the start and count it again at the reflection limit, and use trajectory length 1.5, or the covariance metric with length 3.3 once a sample exists.
- For every condition, a new linear program and a new elimination, plus a test for unbounded directions.

### Later

- Whole-body models need three things first: an interior-point program that converges (better scaling, more threads or another solver), a sparse or organ-by-organ elimination, and moving bounds for the coupling rows that remain.
- A better move for a free biomass flux with many coupling rows. Until then, fix the biomass flux where the study allows it, or accept about 2.7 effective draws per core-second for it.
- A compiled kernel in Rust or C++. I estimate a small gain, because the Numba kernel already spends only about one nanosecond per matrix entry and chain; it would also save about 2 s of compilation per run.
- Dropping bounds that flux variability analysis proves are never reached, which saves at most about 14 %.
- Leave out unless new evidence appears: Newton, QR and the dense metric in production, random trajectory lengths, Vaidya or Lewis weights, block splitting, the mixture with the billiard, dense directions and single precision.

### Recommendation

Replace the billiard walk as the main sampler with exact one-dimensional uniform draws along sparse null-space vectors, using 48 bases chosen from a short pilot and then frozen. The target stays exactly uniform, and Newton, QR and the dense metric are no longer needed in production.

Measured on 8 threads of a shared machine, every flux reaches R-hat below 1.01 after 34 s of sampling on the project model and 43 s on Human-GEM, with at least 6,400 effective draws. Per core-second, the slowest flux gains about 40 to 70 times on the project model and 165 to 390 times on Human-GEM. The baselines are earlier runs of the present code, and the minimum is a noisy statistic.

Fix three defects as well: the constant-flux rule freezes 22 varying fluxes on Human-GEM, the reflection limit biases the billiard whenever it is reached, and my prototype needs a scale-free rounding test.

The choice of basis is critical, because one arbitrary basis failed completely (R-hat 22.8). Keep the billiard as an independent check.

Whole-body models are not ready. Their interior-point program did not converge in 140 s, and the elimination needs a sparse version.

## cpu-kernel

### Experiments

- **The complete new design from start to finish (the module in the field 'code').**
  - settings: One process per model, 8 chains, 8 threads pinned to the 8 fast cores, 16-bit matrix with float32 state, draws stored in float64. Project model: 8 x (1,000 + 200 burn-in) draws at load 5. Human-GEM: 8 x (700 + 200) draws at load 6.
  - baseline: About 300 seconds for 9,600 draws on 6 threads, as reported in the task. I did not repeat that complete run.
  - result: Measured. Project model: 1.7 seconds after the linear program, then 22.0 seconds for 9,600 draws (5,009 reflections per draw). For the 8,000 kept draws the rank-normalised bulk effective sample size is at least 714 (5 % quantile 1,383, median 3,011) and R-hat is at most 1.014. Human-GEM: 2.6 seconds, then 22.6 seconds for 7,200 draws (5,611 reflections per draw). For the 5,600 kept draws the effective sample size is at least 96 (5 % quantile 939, median 1,991) and R-hat is at most 1.060. The few slow fluxes of Human-GEM (MAR07762, MAR02087 to MAR02089, MAR04887) are the same with both Numba kernels compared, so this is slow mixing of the walk and not an error of the loop. Numba compiles for about 5.5 seconds in every new process.
  - same distribution: The stored draws satisfy |S v| <= 8e-12 (Human-GEM 1e-10) and violate no bound. Chord test: for a uniform distribution the position of a draw on a random line through it is uniform between the two ends. Over 960 draws and 500 directions the variance is 0.0820 and 0.0802 (0.0833 expected), and the share of p-values below 0.01 is 0.010 and 0.018. The same seed gives bit-identical draws with 8 and with 3 threads.
  - verdict: adopt
- **Idea 4 of the task: merge fully coupled reactions into one variable with one interval, after an exact elimination of every mass balance that has one or two remaining fluxes.**
  - settings: Both models. The elimination uses exact fractions. Afterwards fluxes with proportional rows of the projector (unit rows differ by less than 1e-8) form one class. The timing used synthetic matrices of both sizes on one thread at load 14.
  - baseline: The present loop on all varying fluxes: 9,466 in the project model and 11,491 in Human-GEM.
  - result: Measured. Project model: 9,595 fluxes after the linear program, 6,449 after the elimination, 6,437 of them vary, in 6,269 classes (34 % fewer than 9,466). Human-GEM: 12,079, then 7,522, 7,499 and 7,251 classes (37 % fewer than 11,491). About three quarters of the classes are single fluxes; the largest class has 28. The same loop text is about twice as fast on the smaller problem: 9.75 against 19.24 microseconds for the present loop and 3.53 against 7.56 for the fused loop, all in float64. The matrix shrinks from 0.72 GB to 0.31 GB in float64, or 0.16 GB in float32. The elimination takes 0.16 to 0.28 seconds.
  - same distribution: It cannot change. The map between merged and original fluxes is linear and one-to-one, and every class keeps the intersection of its members' intervals. Check: from 4 starts the merged float64 loop hit the same walls as the present loop for whole draws (4,094 to 5,078 reflections) and ended within 5e-10.
  - verdict: adopt
- **Idea 1 of the task: write the maximum so that LLVM can vectorise it.**
  - settings: Numba 0.68.1 (LLVM 22.1), float64, one thread, synthetic matrices with 9,472 and 6,272 variables, load 14. I also read the report of LLVM's loop vectoriser.
  - baseline: The present scan loop with fastmath=True and error_model='numpy'.
  - result: Measured. LLVM reports for the present scan: 'loop not vectorized: value that could not be identified as reduction is used outside the loop'. A five-line Numba intrinsic that adds the missing flags cures this. With this single change the present loop falls from 19.24 to 13.36 microseconds (9,472 variables) and from 9.75 to 6.59 (6,272). Without it, a fused loop gained nothing: 18.44 against 15.49 microseconds. Sources: LLVM says 'LLVM supports vectorizing floating point reductions only when at least the -fassociative-math -fno-signed-zeros -fno-trapping-math subset of -ffast-math is used on most targets.' (https://llvm.org/docs/Vectorizers.html). The open Numba issue 5139 names a function attribute for NaN values that fastmath=True does not set (https://github.com/numba/numba/issues/5139). PyTensor pull request 2850, merged on 2026-12-24, reports 5.5 to 5.6 times faster maximum and minimum loops with a similar cure (https://github.com/pymc-devs/pytensor/pull/2850).
  - same distribution: The arithmetic is unchanged. All 475 reflections (321 in the smaller problem) hit the same walls.
  - verdict: adopt
- **Idea 1 of the task: one fused pass instead of three separate loops; effect of error_model and fastmath.**
  - settings: Project model, real matrix of 6,272 padded classes, float32 matrix and float64 state, 65 alternating rounds at load 6.5, one thread and 8 pinned threads. Values are best and median microseconds per reflection and thread.
  - baseline: Three separate loops (scan, move, reflect) with the same vectorised maximum and the same rare division.
  - result: Measured. One thread: 2.78 and 3.50 for one pass against 3.84 and 4.57 for three loops. Eight threads: 4.44 and 6.04 against 5.20 and 6.79. With error_model='python' the single pass takes 2.88 and 3.52 on one thread and 4.41 and 6.03 on eight. Without fastmath it takes 2.90 and 3.50, and 4.40 and 6.18. These two options make no difference once the maximum uses the intrinsic.
  - same distribution: All variants made the same number of reflections (312 and 1,049 on two paths), and no flux differed by more than 5e-13. |S v| after 1,049 reflections is 5e-6 in all of them; it comes from the float32 matrix.
  - verdict: adopt
- **Idea 3 of the task: divide only in blocks of 64 classes that can contain an earlier hit.**
  - settings: Same rounds as the previous experiment.
  - baseline: One pass with one division for every class in every reflection.
  - result: Measured. On average only 5.2 of 98 blocks divide per reflection (5.4 of 114 in Human-GEM). One thread: 2.78 and 3.50 microseconds against 3.51 and 4.33. Eight threads: 4.44 and 6.04 against 4.48 and 6.58, because there the memory bus is the limit. By reasoning, not by a separate measurement: storing 1/w cannot save divisions, because every w changes at every reflection, so it equals the baseline.
  - same distribution: Same reflections and identical fluxes on both test paths. A block is skipped only if none of its classes would be outside a wall at the earliest hit known so far.
  - verdict: adopt
- **Idea 3 of the task: store the distances to both walls, U - p and p - L, instead of the position.**
  - settings: Same rounds as the two previous experiments.
  - baseline: The fused pass that stores the position.
  - result: Measured. One thread: 2.61 and 3.29 microseconds against 2.78 and 3.50. Eight threads: 4.32 and 6.15 against 4.44 and 6.04. The small gain on one thread disappears when all cores work, and the loop must write three arrays instead of two.
  - same distribution: Same number of reflections; no flux differed by more than 1e-12.
  - verdict: reject
- **Idea 2 of the task: matrix in float32, position and velocity in float64. This is the reference kernel, walk().**
  - settings: Project model, real matrix, Numba, 20 rounds alternating with the present loop at load 5 to 12, pinned threads. Values are best and median microseconds per reflection and thread.
  - baseline: The present loop in float64 on its full matrix of 9,466 fluxes, in the same rounds.
  - result: Measured. One fast core: 2.78 and 3.67 against 13.95 and 17.34. Six: 3.88 and 5.93 against 15.82 and 21.71. Eight: 4.54 and 6.58 against 17.30 and 24.28. By the best values this is 5.0, 4.1 and 3.8 times faster, including the merge and the fused pass. Four complete runs of 9,600 draws on 8 threads took 32.7, 32.8, 33.4 and 35.8 seconds, everything included. |S v| without any repair: 1e-4 after one draw, 2e-3 after 25, 7e-3 after 100 and 8e-2 after 1,000 draws. With the repair after every draw it stays near 1e-11. Human-GEM on eight threads in earlier runs: 5.53 and 7.00 against 23.29 and 26.31 (best values of two runs).
  - same distribution: Same walls as the present loop for about 1,000 reflections, with flux differences of at most 3e-6. Of six whole draws, three followed the same walls to the end and the others for 2,153 to 4,925 reflections. After that the paths separate, as they do for any two roundings. For 8,000 draws the smallest effective sample size was 728 to 836 and R-hat at most 1.016, and the chord test passed. No draw of the project model had crossed a wall.
  - verdict: adopt
- **Matrix in 16-bit integers with position and velocity in float32 (my extension of ideas 2 and 6). This is the fast kernel, walk16().**
  - settings: Both models. The matrix has one float32 factor for every 64 rows of a column, and the 16 largest entries of each column are kept apart in float32. The repair after every draw is in float64. 51 rounds for the project model (load 5) and 30 for Human-GEM (load 7), pinned threads.
  - baseline: The float32 matrix with float64 state, in the same rounds.
  - result: Measured, best and median microseconds. Project model: one thread 1.78 and 1.91 against 2.79 and 2.95; six threads 2.11 and 2.39 against 3.75 and 4.09; eight threads 2.81 and 3.14 against 4.92 and 5.23. Human-GEM on eight threads: 2.77 and 3.01 against 5.31 and 5.58. Four complete runs of 9,600 draws took 18.6, 19.4, 22.0 and 26.4 seconds (the last at load 10), against 32.7 for the float32 matrix in the same session. Human-GEM, 7,200 draws: 22.6 and 26.7 seconds against 30.0, 35.9 and 42.5. The matrix takes 82 MB instead of 157 MB (Human-GEM 111 instead of 213). With a 16-bit matrix but a float64 state, eight threads need 4.05 and 4.74 microseconds and one complete run took 27.6 seconds.
  - same distribution: Same number of reflections as the reference kernel on paths of about 300 and 1,000 reflections. The fluxes then differ by up to 1e-3 (Human-GEM 3e-2) and |S v| reaches 6e-3 (3e-2); the repair after every draw removes this. 1.5 to 1.7 % of the draws (Human-GEM 2.5 to 2.8 %) had crossed a wall, by at most 8e-5 (1.5e-4) of its distance from the centre. They were pulled back and then moved by one uniform step along a random chord. The means of all classes agree with the reference kernel: their differences in standard errors have a standard deviation of 1.02 (0.99), and 5.3 % (4.6 %) exceed 1.96. Smallest effective sample size 668 to 776 of 8,000 draws, R-hat at most 1.019, variance in the chord test 0.079 to 0.084.
  - verdict: adopt
- **Idea 2 of the task: everything in float32, including a float32 matrix, with a correction in float64.**
  - settings: Project model, an earlier text of the same kernels, best of 174 rounds, pinned threads. For the distribution: projection in float64 every 10 draws.
  - baseline: The float32 matrix with float64 state.
  - result: Measured. One thread 1.82 against 2.59 microseconds, six threads 3.56 against 3.65, eight threads 4.42 against 4.43. With all cores there is no gain, because the float32 matrix still fills the memory bus. A float32 state only pays together with the 16-bit matrix. |S v| without repair: 5e-3 after one draw and about 1 after 1,000 draws.
  - same distribution: With the correction the chord test passed. 0.16 % of the states were pulled back, by at most 4.2e-6. The median effective sample size per million reflections was the same (75.3 against 75.4).
  - verdict: reject
- **Only change the array types of the present loop to float32.**
  - settings: Synthetic matrix with 9,472 variables, one thread.
  - baseline: The present loop in float64.
  - result: Measured. The trajectory is wrong from the first reflection: 732 reflections instead of 475. The second loop looks for the first q[j] <= t, but t was rounded differently from q[j]. No index is then found and index 0 is used silently. The fused pass avoids this, because it remembers the index together with the minimum.
  - same distribution: It does change. This is a trap for anyone who only switches the types.
  - verdict: reject
- **Matrix in half precision.**
  - settings: C++ with the hardware conversion instruction, because Numba does not support this type on the processor. Synthetic matrix of 6,272 variables for the timing, 8 threads; real matrix for the stability.
  - baseline: The float32 matrix with float64 state in C++.
  - result: Measured. 2.04 against 4.35 microseconds, but without repair |S v| was about 1 after one draw, 20 after 25 and 50 after 100 draws, and the walk got stuck at draw 634 (more than 60,000 reflections). The 16-bit integers with block factors are about as fast (2.22 in the same table) and passed all tests.
  - same distribution: The same walls as the present loop for only 93 to 586 reflections.
  - verdict: reject
- **Idea 5 of the task: leave out bounds that can never be reached.**
  - settings: Project model, 12,898 walls after the elimination. Certificate 1: interval propagation through the mass balances. Certificate 2: one linear program per wall, on 6,998 randomly chosen walls.
  - baseline: The scan over both walls of every class.
  - result: Measured. Interval propagation takes 0.04 to 0.06 seconds and proves 138 lower and 316 upper walls unreachable; only 14 fluxes lose both walls. The linear programs find 4.6 % of the lower and 9.0 % of the upper walls unreachable, at 68.4 milliseconds each. Estimate: about 880 core-seconds for all walls. The gain would be close to zero, because both walls are tested in the same pass that must update p and w anyway.
  - same distribution: It cannot change. All strictly unreachable walls can be removed together, because a straight line that leaves the polytope crosses a reachable wall first.
  - verdict: reject
- **Skip classes that are too far from their walls to be hit soon (a certificate for a stretch of the path instead of for the model).**
  - settings: Project model. The speed in metric coordinates is constant, so the change of a class is at most time x speed. This bound is exact and cheap.
  - baseline: The scan over all classes.
  - result: Measured. 6,136 classes are within reach during a whole draw (path length 4), 5,675 within length 0.1, 1,837 within 0.01 and 978 within 0.005. The bound is therefore useless for a whole draw. Estimate: an event-driven loop built on it would still check about 670 rows per reflection. I did not write that loop.
  - same distribution: Exact in principle, because a class is skipped only while it cannot reach a wall.
  - verdict: untested
- **Idea 6 of the task: memory bandwidth, fast and slow cores, and pinning.**
  - settings: Project model, real matrix, 20 rounds at load 5 to 12. All threads work until a common deadline. Values are the best and median total rate in million reflections per second.
  - baseline: The present loop in the same rounds.
  - result: Measured. Present loop: 0.07 and 0.06 on one fast core, 0.38 and 0.28 on six, 0.46 and 0.33 on eight, 0.51 and 0.38 with the four slow cores added, 0.49 and 0.40 with 16 threads on the eight fast cores. Float32 matrix, same order: 0.36 and 0.27, 1.54 and 1.01, 1.76 and 1.22, 1.91 and 1.36, 1.95 and 1.48. 16-bit matrix with float64 state: 0.36 and 0.26, 1.89 and 1.18, 2.44 and 1.54, 2.76 and 1.84, 2.81 and 2.32. The best time per reflection with the float32 matrix grows from 2.78 microseconds on one thread to 3.88 on six, 4.54 on eight, 6.27 on twelve and 8.19 on sixteen. A slow core is 2.1 to 2.4 times slower than a fast one. The limit is the memory bus: reading random columns gives 14 to 22 GB/s on one fast core but only 36 to 40 GB/s on eight (loaded machine). The cache cannot hold the matrix, because 5,248 of about 6,270 classes were hit in 4.0 million reflections. A smaller matrix is the cure. Eight threads that are not pinned are 8 to 19 % slower per reflection. Source: Intel states a maximum memory bandwidth of '76.8 GB/s' for this processor (https://www.intel.com/content/www/us/en/products/sku/134595/).
  - same distribution: Every chain has its own random numbers and its own thread. The same seed gives bit-identical draws with 8 and with 3 threads.
  - verdict: adopt
- **Ideas 1 and 6 of the task: prefetch instructions, explicit alignment and large memory pages.**
  - settings: Prefetch 1,024 bytes ahead in C++ with 6,272 synthetic variables on 8 threads, and in Numba on Human-GEM on 8 threads. Alignment: arrays shifted by 4 bytes, one thread. Pages of 4 kB instead of 2 MB in C++ on the real matrix.
  - baseline: The same kernel without the measure.
  - result: Measured. Prefetch in C++: 4.17 against 4.35 microseconds with the float32 matrix and float64 state, 2.17 against 2.22 with the 16-bit matrix and float32 state. Prefetch in Numba: no gain (5.56 against 5.53). Shifted arrays: 3.51 against 3.86 (9,472 variables) and 2.15 against 1.96 (6,272), so no clear effect. Pages of 4 kB: 4.40 against 4.32 on eight threads and 2.52 against 2.36 on one.
  - same distribution: None of these measures touches the arithmetic.
  - verdict: reject
- **Idea 7 of the task: two or four chains per thread in one pass.**
  - settings: C++ kernels with AVX2, real matrix, best of 174 rounds, 8 pinned threads.
  - baseline: One chain per thread.
  - result: Measured, microseconds per reflection on eight threads. Float32 matrix and state: 3.82 against 4.20. 16-bit matrix with float32 state: 2.04 against 2.24, and also 2.04 with four chains. 16-bit matrix with float64 state: 2.80 against 2.69. On one thread: 1.78 against 1.70, and 1.53 against 1.57. The gain is at most 9 %, because the chains hit different walls and so need different columns.
  - same distribution: Every chain keeps its own directions and its own path, so nothing changes for a single chain.
  - verdict: reject
- **Repair every draw in float64 with a sparse projection that is repeated until only rounding is left.**
  - settings: Both models. The projection uses the sparse Cholesky factor of A A^T with rows of unit length. The time is for one state on one thread.
  - baseline: Projection with the dense orthonormal factor Q: 22.7 milliseconds for one vector on 8 threads.
  - result: Measured. 0.91 milliseconds per state (Human-GEM 1.39), which is 4 to 8 % of the time of a draw. The sparse and the dense projection differ by 1e-12. The repetition is necessary in Human-GEM, where two mass-balance rows are almost parallel in the metric. With two fixed rounds the trace of the projector was 4,624.0024 instead of 4,624, and 575 of 7,200 draws had to be pulled back by up to 2.8e-2. With the repetition, at most 1 of 7,200 draws was pulled back with the float32 matrix.
  - same distribution: My first version was wrong: it put about 25 % of the draws exactly on a wall and failed the chord test (variance 0.1256 instead of 0.0833). The final version pulls back only draws that crossed a wall and then makes one uniform step along a random chord. It passes the test in all runs.
  - verdict: adopt
- **Use the same sparse factor for the analytic centre (P2) and for the metric (P3).**
  - settings: Both models, SuperLU in symmetric mode with minimum-degree order. The projector is built by projecting the unit vectors on 8 threads; no QR is needed.
  - baseline: Figures of the task: 14 to 22 Newton steps of about 1 second with a dense Cholesky, and a dense QR of 20 to 25 seconds for Human-GEM.
  - result: Measured. Independent rows and centre: 0.39 seconds (Human-GEM 0.79), with 18 (22) Newton steps. Projector, classes and float32 matrix: 0.80 (1.18). Copy in 16 bits: 0.34 (0.42). Everything after the linear program: 1.7 (2.6) seconds. The factor has 62,476 nonzeros, 2.5 % of a dense triangle (Human-GEM 152,711). The length of a projected unit vector is accurate also for fluxes that hardly vary. The diagonal 1 - |q|^2 of the dense method lost this accuracy for the two smallest variances (about 1e-12).
  - same distribution: The centre and the metric only determine how fast the walk mixes, not the distribution. Check: the trace of the projector equals the dimension (4,207 and 4,624), and |P P - P| is 5e-15 and 5e-12.
  - verdict: adopt
- **One barrier term per merged interval instead of one per original bound when the centre is computed.**
  - settings: Project model, complete runs.
  - baseline: One term per original bound, as in the present code.
  - result: Measured. 5,665 instead of 5,006 reflections per draw. The effective sample size per million reflections falls from 19.9, 35.0 and 75.4 (minimum, 5 % quantile, median) to 14.4, 28.4 and 57.9.
  - same distribution: The target distribution is the same; only the metric differs.
  - verdict: reject
- **Recompute the dependent classes from independent ones instead of projecting.**
  - settings: Project model, independent classes chosen by a pivoted QR.
  - baseline: Orthogonal projection.
  - result: Measured. States moved by up to 7.5 units and 33 % of them had to be pulled back, because this map amplifies the rounding errors.
  - same distribution: Not safe, because so many states have to be moved.
  - verdict: reject
- **Language: C++ with AVX2 intrinsics and prefetch instead of Numba.**
  - settings: g++ 15.2 with -O3 -march=native, compiled in memory and called through ctypes. Same data and same rounds as Numba, pinned threads. Values are best and median microseconds per reflection and thread.
  - baseline: The best Numba text with the same matrix and the same state.
  - result: Measured. Float32 matrix: one thread 2.44 and 3.30 against 2.78 and 3.67, eight threads 4.37 and 5.87 against 4.54 and 6.58. 16-bit matrix with float64 state: 2.44 and 3.42 against 2.79 and 3.86, eight threads 2.83 and 4.07 against 3.28 and 5.20. 16-bit matrix with float32 state (earlier text, best values): 1.57 against 1.84 on one thread and 2.24 against 2.54 on eight. Over all runs C++ needs 4 to 22 % less time. Plain C++ loops with -ffast-math equal the intrinsics on eight threads (4.43 against 4.32). Complete runs with the 16-bit matrix and float64 state: 19.8 and 25.4 seconds in C++, 27.6 in Numba. g++ needs 0.6 to 1.0 seconds once; Numba compiles the walk in 1.8 seconds in every new process. The speed of the binding is irrelevant, because one call lasts 10 to 20 milliseconds. Sources for the packaging: nanobind says 'We will use scikit-build-core to build wheels.' (https://nanobind.readthedocs.io/en/latest/packaging.html). scikit-build-core says 'Automatically adds Ninja and/or CMake only as required' (https://scikit-build-core.readthedocs.io/en/latest/). cibuildwheel 4.4.0 'Builds manylinux, musllinux, macOS, Windows, pyemscripten, iOS, and Android wheels.' (https://pypi.org/project/cibuildwheel/).
  - same distribution: Same number of reflections as Numba on all test paths. With the float32 matrix the fluxes were identical. Two complete runs with the 16-bit matrix passed the chord test.
  - verdict: optional
- **Language: Rust with intrinsics, rayon, and PyO3 or a C interface.**
  - settings: Not run. rustc 1.101.0 is installed, but it always creates a temporary directory, and the rules forbid writing to disk.
  - baseline: The C++ kernel.
  - result: Nothing measured. Estimate: the same speed as C++, because both can use the same processor instructions and the memory bus sets the limit. Sources: the portable vector module std::simd is still 'a nightly-only experimental API' (https://doc.rust-lang.org/std/simd/index.html). The algebraic operators are stable since version 1.98.0 and 'may unlock vectorization' (https://doc.rust-lang.org/std/primitive.f32.html), but they do not include a maximum. maturin 'supports building wheels for python 3.8+ on Windows, Linux, macOS and FreeBSD' (https://www.maturin.rs/). By my judgement rayon adds nothing here, since one thread per chain is enough.
  - same distribution: Not checked.
  - verdict: untested

### Best design

LANGUAGE. Python with Numba 0.68.1, NumPy and SciPy. No compiler is needed, and no BLAS call runs while sampling. The field 'code' holds the complete module. It ran in this form on both models; afterwards I only corrected the docstrings of walk16() and eliminate() and added the usage comment at the end. Numba installs from wheels: 'You do not need to have LLVM installed to use Numba (in fact, Numba will ignore all LLVM versions installed on the system) as the required components are bundled into the llvmlite wheel.' (https://numba.readthedocs.io/en/stable/user/installing.html). In my judgement none of the solvers or linear-algebra libraries named by the user can replace this loop: it contains no optimisation problem and no linear system, and its limit is the memory bus of one machine.

INPUT. S, lb, ub, one strictly interior point v, and the mask of the constant fluxes. The last two come from the present linear program. The code assumes b = 0, which I checked in both model files. For another b, start the list rhs in eliminate() with the exact values of b.

STEPS.
(1) eliminate() uses up, in exact fractions, every mass balance with one or two remaining fluxes. It returns v = offset + slope * x[member].
(2) centre() selects independent rows and runs damped Newton steps with a sparse factor. Keep one barrier term for every original bound.
(3) prepare() scales the rows to unit length, factorises A A^T once, and builds the projector by projecting the unit vectors. It then merges fluxes with proportional rows into classes and writes the matrix C with unit diagonal.
(4) pack() makes the 16-bit copy.
(5) sample() runs the chains.
(6) fluxes() maps the draws back to all reactions.

DATA LAYOUT. The number of classes is padded to a multiple of 64 (6,272 and 7,296). Padding classes have walls -1e30 and 1e30, velocity 0 and zero matrix entries. p, w, L and U are contiguous vectors. C is float32 and column-major (157 MB; Human-GEM 213 MB). The 16-bit form has int16 entries in column-major order, one float32 factor for every 64 rows of a column, and the 16 largest entries of every column apart as float32 value and row index (82 MB; 111 MB).

LOOP. One pass does the work of the present separate loops. For class j, x = p[j] + t*w[j] finishes the last move. y = w[j] - c*C[j,i] applies the last reflection, with c = 2*w[i]. h = x + best*y is the position at the earliest hit known so far. The pass collects the largest value of h - U[j] and L[j] - h over a block of 64 classes. Only if it is positive does a short second loop divide and lower 'best'. The maximum must use the intrinsic fast_max, otherwise LLVM does not vectorise it.

PRECISION. walk() uses the float32 matrix with p, w, L and U in float64. It is the reference kernel for tests and doubtful cases. walk16() uses the 16-bit matrix with p, w, L and U in float32 and walls rounded inwards. It is the fast kernel for production. In both, the directions, the remaining path length, the repair and the stored draws are float64.

REPAIR. After every draw the state is projected back onto the mass balance. If a wall was crossed, the state is pulled back towards the centre and then moved by one uniform step along a random chord.

THREADS. One Python thread per chain, each pinned to its own fast core. run_chain() is compiled with nogil and draws its own random numbers from a PCG64 generator, so a chain calls it only twice (burn-in, then draws). Slow cores or a second thread per core raise the total rate by only 9 to 15 %. They help only if there are many more chains than threads.

BUILT-IN CHECKS. The trace of the projector must equal the dimension within 1e-6. SuperLU must return equal row and column orders and positive pivots. A path with more than 60,000 reflections raises an error. sample() returns how many draws were pulled back and the largest pull-back. My suggested rule is to use walk() if more than 5 % of the draws are pulled back or the largest pull-back exceeds 1e-3 (observed: at most 2.8 % and 1.5e-4).

TESTS FOR THE PACKAGE.
- walk() and walk16() make the same number of reflections on a path of length 0.24 (about 300 reflections).
- The same seed gives identical draws with 8 and with 3 threads.
- Stored float64 draws satisfy |S v| < 1e-9 and all bounds.
- The chord test passes.
- A speed test fails if the maximum is no longer vectorised after a Numba update.

### Expected speedup

MEASURED, time per reflection (project model, pinned threads, best and median values).
- Reference kernel (float32 matrix, float64 state), in the same rounds as the present loop: 5.0 and 4.7 times faster on one fast core, 4.1 and 3.7 on six, 3.8 and 3.7 on eight.
- Fast kernel (16-bit matrix, float32 state), in the same rounds as the reference kernel: a further factor of 1.57 and 1.54 on one thread, 1.78 and 1.71 on six, 1.75 and 1.67 on eight.
- An earlier text of the fast kernel, in the same rounds as the present loop: 7.7 times faster on one and on eight threads, 7.9 times on six (best values).

MEASURED, complete runs of 9,600 draws on 8 pinned threads, everything included.
- Reference kernel: 32.7 to 35.8 seconds in four runs.
- Fast kernel: 18.6 to 26.4 seconds in four runs.
- The task reports about 300 seconds on 6 threads for the present code. That gives roughly 8 to 9 times and 11 to 16 times. This comparison is not at equal conditions: it includes the step from 6 to 8 pinned threads, and the load of the machine differed.

MEASURED, preparation after the linear program: 1.7 seconds for the project model and 2.6 for Human-GEM. The figures of the task add up to about 40 seconds for Human-GEM (up to 22 Newton steps of about 1 second and a QR of 20 to 25 seconds).

ESTIMATED, not measured.
- On an otherwise idle machine 9,600 draws would take about 28 seconds with the reference kernel and about 15 with the fast one (best measured rates plus 1 millisecond per draw for direction and repair).
- The present loop on the same 8 pinned threads would need 104 to 146 seconds, so the gain at equal threads is about 3.8 times with the reference kernel and 6 to 8 times with the fast one.
- One condition of the project model, from the linear program to the stored draws, would take about 25 to 40 seconds instead of about 330, plus about 5.5 seconds of compilation in every new process.
- The smallest effective sample size per second is 21 to 25 with the reference kernel and 25 to 42 with the fast one, against about 2.7 for the present code (800 in 300 seconds, figures of the task).
- C++ for the fast kernel would save about 2 more seconds per condition.

### Risks

- Other jobs shared the machine during all runs (load about 2 to 13). The loop is limited by the memory bus, so its time changes by about 30 percent with the load. Ratios from the same rounds are more reliable than absolute times.
- I did not repeat the complete run of about 300 seconds with the present code. The factor for the whole phase therefore mixes different loads and thread numbers.
- I tested only one condition per model. Other bounds can give a more elongated polytope, so log for every condition the trace of the projector, the number of draws pulled back and the largest pull-back.
- The fast kernel relies on the repair after every draw. Without the repair the 16-bit rounding accumulates. Use the reference kernel if many draws are pulled back.
- In Human-GEM two mass-balance rows are almost parallel in the metric. A fixed number of projection rounds is not enough there; keep the repetition until only rounding is left, and keep the trace check.
- The thresholds for a constant flux (1e-12) and for fully coupled fluxes (1e-8) rely on gaps that I saw in these two models. Zero lengths were below 7e-16 and the smallest real one was 4.4e-8. Coupled rows differed by less than 3e-10 and the next pair by at least 1.1e-7. Log these gaps for new models.
- Human-GEM keeps a few slowly mixing fluxes (effective sample size 65 to 133 of 5,600 draws in five runs, R-hat up to 1.09). A faster loop does not cure this; it needs more draws, longer paths or a better metric.
- Two rounding variants of the same chain separate after some hundred to some thousand reflections. Tests must compare short paths or distributions, not long trajectories.
- Two processes that run this module at the same time pin their threads to the same eight cores. Run the conditions one after the other, or add an argument with the list of processors.
- Pinning works only on Linux. On other systems the code runs without it; I did not test other systems.
- The speed depends on the small Numba intrinsic for the maximum. A new Numba or LLVM version could change it without an error message, so pin the Numba version and keep a speed test.
- The Numba package page lists no wheel for Macs with Intel processors.
- I did not test the option cache=True, because it writes to disk. Without it, every new process compiles for about 5.5 seconds.
- SuperLU serves as a Cholesky factorisation. The code stops if the row and column orders differ or a pivot is not positive, but only in prepare(), not in the Newton steps of centre().
- The code assumes b = 0, which is true in both model files. I did not test infinite bounds.
- Draws stored in float32 give |S v| of 1e-4 to 8e-4 and exceeded bounds by up to 1e-6 in one run. Store float64, which is the default of the module.
- I did not run Rust, so its speed is an estimate.

### Recommendation

Write the sampling phase in Numba. It installs with pip and needs no compiler, and C++ needed only 4 to 22 percent less time with the same data. Nearly all the gain comes from the design, not from the language. Merge the fully coupled fluxes: 9,466 become 6,269 variables. Replace the separate loops by one pass with a vectorised maximum and rare divisions. Store the matrix in 16-bit integers and the state in float32, and keep the float32 matrix with float64 state as the reference kernel. Repair every draw in float64 with a sparse projection. Run one thread per chain, pinned to one fast core. On the loaded machine 9,600 draws took 19 to 26 seconds, or 33 to 36 with the reference kernel; the task reports about 300 for the present code. The same sparse factor replaces the dense Cholesky and the dense QR, so the preparation after the linear program takes 1.7 seconds, or 2.6 for Human-GEM. Reject half precision, several chains per thread, prefetching and certificates for unreachable bounds. Human-GEM still has a few slowly mixing fluxes; they need more draws or longer paths, not a faster loop.
