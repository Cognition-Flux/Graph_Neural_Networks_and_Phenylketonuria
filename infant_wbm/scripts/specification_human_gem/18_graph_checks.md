## 18. The checks of the graph

After the files are written, a separate program opens them as a stranger would, with public libraries, and tests them. It never uses the objects in memory that wrote them. The result is in `check.json`: {{ graph_check_count() }} checks pass.

{{ graph_checks() }}

What the numbers mean:

- **Rebuilt from the graph.** The 15 files of the release are written again from the nodes, edges and tables, and compared value by value.
- **Largest S v.** Computed from the edges and the draws alone. It is not zero because the draws are stored with 24 bits: a flux of 900 has an error of about 3·10⁻⁵. The limit is 10⁻⁶, or 10⁻⁷ of what passes through the metabolite.
- **Structures equal to the model.** The molecule is built again from its atoms and bonds, and its formula and charge are compared with those of the compound. For structures with coordinates it is also compared with the SMILES of the table, stereochemistry included.
- **Energies.** For reactions inside one compartment, the energy is added up again from those of the metabolites.
- **No leak.** An attribute computed from fluxes that had the role "input" would fail.
