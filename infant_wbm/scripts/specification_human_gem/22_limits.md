## 22. Limits

What this object cannot do, in order of importance:

1. **It does not predict a flux that nobody measured.** With a measurement left out, only {{ left_out_close() }} came back within two standard deviations, three of them tied by one balance. A flux far from every measurement shows what the limits allow, not what a liver does.
2. **The range of a draw is not an error bar.** In thousands of dimensions the uniform law concentrates. A narrow 5–95 % range says that the states with other values are few, not that the flux is known.
3. **What PKU does here follows from what we put in.** Four of the six limits that differ are fluxes of phenylalanine and tyrosine. The balances force the rest of those routes. The object cannot discover an effect of PKU on another pathway, because nothing in the limits tells it to.
4. **Small fluxes have no firm size.** Under 10⁻⁴ mmol/gDW/h, windows five times wider make them about four times larger. Compare them inside one run, or between runs with the same windows.
5. **The split of phenylpyruvate and phenyllactate is open.** Only their sum is firm.
6. **No regulation and no kinetics.** Enzyme amounts, saturation, inhibition and hormones are not in the limits, except where a measured flux already contains them. PAH is inhibited by BH₄ and activated by phenylalanine; the runs do not know it.
7. **No time.** The states are steady. The object says nothing about a meal, a blood spike or a growing child.
8. **An adult liver, not an infant and not a brain.** The damage in PKU is in the brain, which this network does not have.
9. **{{ int((~saved('inborn_errors')['loses']).sum()) }} of {{ len(saved('inborn_errors')) }} inborn errors are not reproduced**, because the network keeps a detour open that patients lack.
10. **Energies are estimates**, missing for {{ kb(12685 - int(rows_of('reaction')['dG_basis'].notna().sum())) }} reactions, and PAH is one of them. They set no limit.
11. **Texts and identifiers of other databases can be wrong or old.** `identifier_status` tells which are out of date.
