## 21. Assumptions

Every number of the object rests on these. "Support" says how far each one is backed: M, measured and published; C, common practice; J, a judgement of ours.

| Label | Assumption | Where it enters | What depends on it | Support |
|---|---|---|---|---|
| (H:steady) | The liver is in steady state: no metabolite builds up or runs out over hours. Stores, such as glycogen and fat, are fluxes across the border | (E:steady) | everything | C |
| (H:body) | Body of 70 kg; liver of 1,500 g with 27 % dry matter; blood flow 1.5 L/min; person after a night without food | (E:units) | every measured limit; a liver of another size scales them all | M, taken as one value |
| (H:uniform) | All states inside the limits are equally likely. It adds no knowledge of its own, but it is a choice: another law gives other means | (E:uniform) | every draw; the size of fluxes that nothing measures | C |
| (H:netflux) | The uniform law is on net fluxes. A two-way reaction is one number, and its forward and backward parts are not told apart | (E:polytope) | fluxes of two-way reactions | C |
| (H:general) | A limit of ±1,000 mmol/gDW/h stands for "no limit" | (E:polytope) | loops, before they are removed | C |
| (H:windows) | Measured fluxes are held within 0.1 standard deviations of the nearest state that balances | (E:window) | the size of small fluxes: see section 20.5 | J |
| (H:nearest) | Published means that do not fit together are moved as little as possible, counted in standard deviations | (E:nearest) | the centres; VLDL gives way most | J |
| (H:people) | Virtual people have independent, normal scores, cut at ±2 | (E:person) | the spread between people | J |
| (H:ceilings) | An uptake without measurement is at most a quarter of what the blood brings to the liver; for guanidinoacetate and NH₄⁺, all of it | (E:units) | ceilings of the exchanges | J |
| (H:expression) | A gene with less than 1 nTPM of messenger RNA in the liver makes no enzyme; above it, the enzyme sets no limit | (E:expressed) | 421 closed reactions | C |
| (H:pah) | PAH in classic PKU is 0.4 ± 0.2 µmol/kg/h in the liver, inside a published range | section 6.8 | BH₄ recycling and tyrosine breakdown in PKU | J |
| (H:transamination) | Transamination follows (E:transaminase) at the plasma level of phenylalanine, and half of it is in the liver | section 6.8 | phenylpyruvate and phenyllactate | J |
| (H:tyrosine) | In PKU the liver takes up less tyrosine, in proportion to plasma | section 6.8 | tyrosine breakdown in PKU, two thirds of its fall | J |
| (H:rest) | Everything else is equal in health and in PKU: no change of other enzymes, of diet or of size | section 6.8 | which fluxes can differ at all | J |
| (H:corrections) | 192 reactions of the release are closed or made one-way for the reasons in [appendix B](#appendix-b-the-corrections-of-human-gem) | (A:corrections) | conversions, loops, energy balance | M and J, see each row |
| (H:added) | Three added reactions and five totals describe the liver well enough for what was measured | section 4 | glycogen, VLDL, the totals | M and J |
| (H:maintenance) | At least 45 % of the ATP made by ATP synthase is used up by upkeep, given as a published share | section 4 | energy fluxes | M |
| (H:loops) | A reaction that can turn in a circle carries the least flux that the rest of the network needs | (E:noloops) | 1,815 reactions; not the others | J, tested with a cap instead |
| (H:one) | One average liver cell stands for the organ: no zones, no other cell types, compartments well mixed | section 4 | everything | C |
| (H:hepg2) | HepG2 cells may take up at most 0.5 mmol/gDW/h of oxygen, 0.01 of each of 18 trace nutrients and 10 of water, phosphate, sulfate and Fe²⁺; they need 1.0 mmol/gDW/h of ATP for upkeep; 3 % of PAH is left in the PKU cell | section 6.10 | the two HepG2 runs | J |
| (H:conditions) | 298.15 K, pMg 3, and the pH, ionic strength and potential of the table of [section 14](#14-thermodynamics); reactants at 1 mM or between 1 µM and 10 mM | (E:legendre), (E:reaction), (E:range) | energies only, no limit | C |
| (H:shape) | One conformer in water stands for a molecule, and one predicted structure without partners for a protein | sections 13 and 15 | structures only | C |
| (H:currency) | 42 compounds count as currency | section 13 | the flag, nothing else | J |

Where a run could test a judgement, one did: the windows (`wide`), the way of treating loops (`budget`), the genes (`nogenes`), PAH in PKU (`altpku`), tyrosine uptake (`tyrpku`) and the release (`gem211`). [Section 20.5](#205-how-much-depends-on-our-choices) has the results. Not tested by a run: the size of the body, the ceilings, the law of the virtual people, the way to the nearest state, the transamination in PKU, that everything else is equal in health and in PKU, the limits of the HepG2 cells, and the corrections that rest on judgement.
