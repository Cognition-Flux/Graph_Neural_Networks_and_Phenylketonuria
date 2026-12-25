# Independent review (task 6.2)

A new agent received only the report, the graph of `v1` and the tests, recomputed the numbers from the draws and raised 15 objections.
The sampler and the arithmetic held: medians, ratios and counts of section 6 agree; S v = 0 and the bounds hold in the six runs it
rebuilt; its own convergence test gives a largest split R-hat of 1.0032; the draws are uniform in its own chord test. The objections
are about what the comparison of healthy and PKU shows.

| # | Severity | Objection | What was done |
|---|---|---|---|
| 1 | serious | Healthy and PKU differ in more bounds than the report says: the nearest feasible state was searched separately in each condition, so shared windows (VLDL, O2, amino acids, fatty acids) moved apart in 19 of 20 people | Confirmed. Instance `v2`: one search per person for all conditions; a test compares the frozen bounds; the report lists the differing bounds from the frozen files. All runs repeated |
| 2 | serious | "What PKU changes, beyond what we put in" restates inputs, and the tyrosine uptake, our judgement, is not named as the main cause | Confirmed. The report says which input each flux follows from and splits the fall of tyrosine breakdown; new variant `tyrpku` |
| 3 | serious | "PKU stays local" does not follow: the filter (same direction in all 20) hides changes that vary between people | Confirmed: 110 reactions change in the average person of `v1`. New analysis `reach`, with the noise between seeds and the count per person |
| 4 | moderate | The PAH flux in PKU is called measured, but its mean and SD are ours, from a published range | Status and source corrected |
| 5 | moderate | "Use the sum" of the two acids fails with the wide window (-22 %) | Said in section 8 |
| 6 | moderate | Three of the 8 close fluxes left out are tied by one balance | Said in the summary and in section 7 |
| 7 | moderate | The HepG2 range depends on a window of 0.04 SD that the report does not give | Both ranges given |
| 8 | moderate | "The published secretion of VLDL cannot be reached" is too strong | Corrected with the largest secretion for several windows |
| 9 | moderate | Mild PKU is announced and has no results | Column added, with its limit |
| 10 | moderate | The network section hides that shuffled edges do as well | The control was unfair (one seed, other hidden fluxes); repeated with three seeds and the same hidden fluxes |
| 11 | moderate | "All draws" are not in the graph | Text corrected; the runs left out are listed in the graph |
| 12 | moderate | The graph does not say how to condition on a run; `is_input` mixes liver and HepG2; "usable" covers fluxes that never move; variants unexplained | Corrected in the graph and its card |
| 13 | moderate | Effect sizes depend on giving both conditions the same place in the published spread | Said in section 6, with the size without that pairing |
| 14 | moderate | The tests support the sampler, not the report | New tests of the frozen bounds and of the analysis; `report_human_gem_sampling.py --check` compares the report with the results |
| 15 | minor | Counts that do not add up (five totals, not four; reactions that never move), groups of section 8, share NADH/NADPH open, file modes | Corrected |
