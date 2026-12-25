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

# Independent check of the full specification (task 6.5)

Two new agents received `reports/Human-GEM liver graph - full specification.md` with the code, instance `v2`, the 83 runs and the
graph, one for sections 1 to 11 and one for sections 12 to 24, each with its appendices. They rebuilt what the text says with
programs of their own (86 scripts) and compared it with the files. Every finding was checked against the code or the data
before the text was changed.

**Verified right:** every numbered equation against the code; the corrected network, rebuilt from its table; the limits of 17
cases, bit for bit; the dimension, the fluxes that must be zero and the room; one sweep of the sampler, bit for bit, and the first
128 stored draws of `avg_healthy_s1`; the loop removal of 4 draws; the convergence measures; 6,975 reaction energies; fingerprints,
hashes and sizes.

**Found:** 26 errors in sections 1 to 11 and 22 in sections 12 to 24, all in the text around the equations and none in the results.
The most important:

| # | What was wrong | What was done |
|---|---|---|
| 1 | "Two cases never share random numbers": each `budget` run shares them with the `avg` run of seed 1, so equal rows are correlated (about 0.2) | Said in section 7; compare distributions, not rows. The shares of section 20.5 hardly move with another seed |
| 2 | The steps of 23.2 did not work: two parts and one default of the build script were wrong, and instance `v0` was missing | The list was written again and its options were tried. Nobody has run it as a whole from an empty disk, and the text says so |
| 3 | Two impossible conversions of 4.6 lacked H⁺: as printed, both give 0 in the release | Written with H⁺ and compartments |
| 4 | One of the 14 corrections by energy, `MAR08987`, rests on our own estimate and not on the published energies | Said in sections 4.5 and 14 and in appendix A |
| 5 | "The answer *mean* scores near 1" in the completion of hidden fluxes: it scores 0.77 to 0.80 | Corrected here and in the report |
| 6 | "In every protein model more than 95 % of the steps between residues are right": 149 of 2,807 models have fewer | The true figures, with the reason: parts of low confidence |
| 7 | The liver expression was said not to act on the limits: it closed 421 reactions | Corrected |
| 8 | Several attributes shared one definition in the dictionary, two of them in the wrong order | `graph/schema.py` now defines each of the 506 attributes on its own; the graph was built again |

They also listed about 35 details that a stranger would need to rebuild the object (order of the random numbers, tolerances, what
counts as an acid, the matrices of the energies, the layers of the network). All are in the text now.

**Not verified by anyone:** the values taken from articles, the licences, the 61 corrections marked "authors" against the
development branch of Human-GEM, the steps of 23.2 as one run, and the same bytes on another machine.
