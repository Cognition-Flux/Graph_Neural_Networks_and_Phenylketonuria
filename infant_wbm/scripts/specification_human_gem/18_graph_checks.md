## 18. The checks of the graph

After the files are written, the function `check()` of `graph/bundle.py` reads them back from the disk and tests them. It is code of this project, but it does not use the objects in memory from which the files were written. The result is in `check.json`, beside the folder of the graph: {{ graph_check_count() }} checks pass.

{{ graph_checks() }}

What the numbers mean:

- **Rebuilt from the graph.** 13 of the 15 files of the release are written again from the nodes, edges and tables, and compared value by value. The other two are the lists of retired identifiers, which the graph keeps as tables.
- **Unknown numbers have a mask.** This check reads `graph.safetensors`. The four attributes without a mask are in `structures.safetensors` (2.6).
- **Largest S v.** Computed from the edges and the draws alone. It is not zero because the draws are stored with 24 bits: a flux of 900 has an error of about 3·10⁻⁵. The limit is 10⁻⁶, or 10⁻⁷ of what passes through the metabolite.
- **Structures equal to the model.** The molecule is built again from its atoms and bonds, and its formula and charge are compared with those of the compound. For structures with coordinates it is also compared with the SMILES of the table, stereochemistry included.
- **Energies.** For reactions inside one compartment, the energy is added up again from those of the metabolites.
- **No leak.** An attribute computed from fluxes that had the role "input" would fail.
