# Results graph

Notes of the planning session of 25 December 2026, rendered from the agents' structured answers. They record what was read and measured before the code of this project existed; where a later run differs, the report in `reports/` is right.

How the model, its annotations, structures, energies and sampled fluxes become one graph. The fields are listed in `Data dictionary of the results graph.md`.

## formats

### Summary

Use one framework-neutral bundle: safetensors for numbers, Parquet for text, and one flux file per run. A PyG HeteroData view is built from it in milliseconds.

I tested this at real size with the real Human-GEM 2.2.0 connections and random features (the protein node was not built). HeteroConv, HGTConv and HypergraphConv ran forward and backward on CPU. One shared topology with a (draws, nodes, features) tensor gave the same HeteroConv output as PyG's Batch, so the graph need not be stored once per draw.

One change to the fixed design: store fluxes as draws x reactions. In warm memory, a random batch of 32 draws takes 0.18 ms, against 6.25 ms in the other orientation. Reading one reaction still takes 0.1 ms. My count of the planned runs is 59, about 30.7 GB. That fits Zenodo's 50 GB limit once; both orientations (61 GB) would not.

Keep text, fluxes and atom/residue arrays outside HeteroData. PyG's neighbour loaders reject text columns and would copy all 10,240 draws, and batching does not shift custom pointer arrays.

PyG is the framework to target. jraph is archived. DGL has had no commit since July 2025, and its sites did not resolve today. TF-GNN has had no release since May 2024. The current Croissant version is 1.1.

### Findings

- **Draws x reactions is the better orientation for mini-batches, and it still serves single reactions well.**
  - evidence: 12,683 x 10,240 float32 (0.519 GB), page cache warm, 2 threads. Draws x reactions: one draw 0.004 ms, one reaction 0.097 ms, 32 random draws 0.18 ms. Reactions x draws: one draw 0.182 ms, one reaction 0.003 ms, 32 random draws 6.25 ms.
  - source: measured here
  - confidence: high
- **The other orientation can be made on demand, so it need not be stored.**
  - evidence: Transposing a full run in RAM: 0.30 s with torch, 0.24 s blocked numpy, 2.4 s naive numpy. Storing both costs another 0.519 GB per run.
  - source: measured here
  - confidence: high
- **The planned fluxes fit one Zenodo record in one orientation only, uncompressed.**
  - evidence: My count of the plan is 9 + 40 + 2 + 8 = 59 runs x 0.5195 GB = 30.7 GB; both orientations = 61.3 GB. Zenodo allows 50 GB and 100 files per record; higher quotas are granted case by case.
  - source: https://help.zenodo.org/docs/deposit/manage-files/ and https://about.zenodo.org/policies/ ; sizes calculated here
  - confidence: high
- **File formats compared at full size with random numbers as stand-in (warm memory, not disk).**
  - evidence: One draw / one reaction / full read. safetensors 0.004 / 0.097 / 93 ms. npy 0.004 / 0.092 / 85 ms. torch .pt with mmap 0.009 / 0.182 / 349 ms. HDF5 contiguous 0.02 / 30.5 / 175 ms. HDF5 chunks 256x1024 0.04 / 12.9 / 285 ms. HDF5 shuffle+gzip1 28 / 75 / 1,176 ms. Parquet with one column per reaction 331 / 0.31 / 1,173 ms. Parquet with one list per draw 9.3 ms per draw; one reaction needs a full read. HDF5 and Parquet used in-memory byte buffers, the others memory-mapped memfd files.
  - source: measured here
  - confidence: high
- **Real fluxes compress to about 22-42 % of raw size, but compression loses direct memory mapping.**
  - evidence: Average person, healthy, 2,560 draws. zstd ratio 0.346 (draws x reactions) and 0.222 (reactions x draws, byte-shuffled); HDF5 shuffle+gzip1 0.418. 7,459 of 12,683 reactions were zero in every draw of this run.
  - source: measured here (lab sampler, one run)
  - confidence: high
- **float32 is enough for the fluxes; float16 is not.**
  - evidence: Largest mass-balance residual on the 8,349 metabolite rows: 5.2e-11 in float64, 4.4e-7 in float32, 3.3e-3 in float16; the largest flux was 1.31 in model units. No non-zero value was lost in float32.
  - source: measured here
  - confidence: high
- **Static batching (one topology, x of shape draws x nodes x features) works in HeteroConv with GraphConv and equals disjoint batching.**
  - evidence: Output identical to Batch.from_data_list for 8 draws, on real and on random endpoints. HeteroConv, 2 layers, 16 relation types, 8 draws: forward plus backward 1.26 s static and 1.11 s as Batch on 2 CPU threads.
  - source: measured here
  - confidence: high
- **PyG documents static-graph support per layer, not for the whole library.**
  - evidence: The cheatsheet column 'static' means x of shape [batch_size, num_nodes, in_channels] is accepted. HGTConv failed on that shape here (view size error), so it needs disjoint copies; the tile() helper gives the same edges as Batch.
  - source: https://pytorch-geometric.readthedocs.io/en/latest/cheatsheet/gnn_cheatsheet.html ; measured here
  - confidence: high
- **HGTConv works, but its backward pass becomes slow with many relation types.**
  - evidence: One layer, 110,000 edges in total, CPU: backward 0.10 s with 2 relation types, 0.23 s with 4, 1.20 s with 8, 4.21 s with 16. Two layers on the full schema with 8 draws: about 4.3 s forward and 32-34 s backward, on a loaded machine. Not measured on GPU.
  - source: measured here
  - confidence: high
- **HypergraphConv runs on the reaction hypergraph, with the flux size as hyperedge weight.**
  - evidence: 53,961 incidences, 8,349 nodes, 12,683 hyperedges; forward plus backward 0.039 s for one draw; attention mode and 8 draws by offsets also ran. The layer has no input for the substrate/product sign, so the sign must be given separately or two channels used.
  - source: measured here
  - confidence: high
- **Text attributes break PyG neighbour loading.**
  - evidence: The function the loaders use to filter nodes raises ValueError on a list of strings of node length and TypeError on numpy strings. Batch turns string lists into a list of lists. ToUndirected and to_homogeneous ran with a string list present.
  - source: measured here (torch_geometric 2.8.1)
  - confidence: high
- **A 12,683 x 10,240 node attribute works in PyG but is wasteful.**
  - evidence: Filtering 2,000 reactions copies 81.9 MB of flux (18.7 ms). By PyG's source code, to_homogeneous() without node_attrs would fill the other node types with NaN, about 1.4 GB (calculated); node_attrs=['x'] avoids it (3 ms).
  - source: measured here; PyG source read
  - confidence: high
- **Ragged structure arrays must stay outside HeteroData.**
  - evidence: Batching two graphs concatenated a compound atom_ptr without offsets ([4095, 4096, 0, 1, 2]). Node attributes with 'batch' in the name were shifted. In edge stores 'index' in a name changes the concatenation axis and adds offsets.
  - source: measured here; https://pytorch-geometric.readthedocs.io/en/latest/advanced/batching.html
  - confidence: high
- **NeighborLoader and HGTLoader cannot run in the current environment, and this graph does not need them.**
  - evidence: Both raise ImportError: NeighborLoader asks for pyg-lib or torch-sparse, HGTLoader asks for torch-sparse. Wheels exist for torch 2.12 + cu130 (pyg_lib 0.10.0, torch_sparse 0.6.18). The whole graph has about 34,000 nodes and trained in full on CPU.
  - source: measured here; https://data.pyg.org/whl/torch-2.12.0+cu130.html
  - confidence: high
- **A Dataset or OnDiskDataset with one stored graph per draw is the wrong tool here.**
  - evidence: edge_index alone is 1.84 MB, so repeating it for 59 x 10,240 draws would take about 1.1 TB (calculated). OnDiskDataset uses sqlite and, without a schema, Python pickling. A plain torch Dataset over the flux file gave about 117,000 draws/s in batches of 8; PyG's DataLoader with shared topology gave 541 graphs/s.
  - source: measured here; https://pytorch-geometric.readthedocs.io/en/latest/generated/torch_geometric.data.OnDiskDataset.html
  - confidence: high
- **PyTorch Geometric is active and is the right first target.**
  - evidence: 2.8.0 on 2026-06-05, 2.8.1 on GitHub 2026-10-06 (PyPI 2026-10-12), last commit 2026-12-18. The unreleased changelog drops torch.jit.script support and Python 3.10.
  - source: https://github.com/pyg-team/pytorch_geometric/blob/master/CHANGELOG.md ; https://pypi.org/project/torch-geometric/
  - confidence: high
- **DGL and GraphBolt look abandoned; do not target them.**
  - evidence: Last GitHub release v2.4.0 on 2024-09-03, last PyPI version 2.2.1 on 2024-05-13, last commit 2025-07-31; repository not archived. NVIDIA ended its DGL containers after 25.08 and recommends PyG. data.dgl.ai, docs.dgl.ai and www.dgl.ai did not resolve from this machine today. I found no official end-of-life statement. Input: dgl.heterograph({(src, rel, dst): (u, v)}).
  - source: https://github.com/dmlc/dgl ; https://docs.nvidia.com/deeplearning/frameworks/dgl-release-notes/rel-25-08.html ; https://docs.nvidia.com/physicsnemo/latest/resources/dgl_to_pyg_migration.html
  - confidence: medium
- **cuGraph-DGL is gone; cuGraph-PyG is alive.**
  - evidence: cugraph-gnn v26.12.00 on 2026-12-10; its README says cuGraph-DGL was removed in 25.08. It takes PyG GraphStore / FeatureStore objects, so the PyG view should feed it. cugraph-pyg is not on PyPI.
  - source: https://github.com/rapidsai/cugraph-gnn
  - confidence: high
- **jraph is dead; JAX users can use the raw arrays.**
  - evidence: Repository archived, last release 0.0.6.dev0 on 2022-08-12. JAX itself is active (0.12.2 on 2026-12-21). GraphsTuple holds nodes, edges, senders, receivers; plain jax.ops.segment_sum on edge_index is enough.
  - source: https://github.com/google-deepmind/jraph ; https://pypi.org/project/jax/
  - confidence: high
- **TF-GNN has stopped releasing, although its repository still gets commits.**
  - evidence: Last release 1.0.3 on 2024-05-13; last commit 2026-12-15. Needs Keras 2 (tf-keras). Input: tfgnn.GraphTensor.
  - source: https://github.com/tensorflow/gnn ; https://pypi.org/project/tensorflow-gnn/
  - confidence: high
- **The topological libraries are active in code, but TopoModelX's PyPI package is old.**
  - evidence: TopoNetX 0.4.0 on 2026-01-21, commit 2026-12-18. TopoModelX PyPI 0.0.1 on 2024-10-20 (needs numpy<2 and pyg-nightly), commit 2026-12-21. TopoBench: not found on PyPI as 'topobench', no GitHub release, commit 2026-11-09. TopoModelX takes sparse incidence matrices; TopoNetX takes lists of cells.
  - source: https://github.com/pyt-team/TopoNetX ; https://github.com/pyt-team/TopoModelX ; https://github.com/geometric-intelligence/TopoBench
  - confidence: high
- **The hypergraph libraries are active.**
  - evidence: XGI 1.1 on 2026-11-13. HyperNetX 2.4.3 (PyPI 2026-07-23, GitHub 2026-04-14). DeepHypergraph 0.9.7 on 2026-08-02; its README still says torch < 2.0, but the PyPI metadata only asks torch>=1.12.1. All take hyperedges as lists or an incidence table.
  - source: https://github.com/xgi-org/xgi ; https://github.com/pnnl/HyperNetX ; https://github.com/iMoonLab/DeepHypergraph
  - confidence: high
- **The 3D libraries are active and need atomic numbers, positions and neighbour edges per molecule.**
  - evidence: e3nn 0.6.0 on 2026-02-13; e3nn-jax 0.21.0 on 2026-04-01; MACE 0.3.17 on 2026-10-27 (pins e3nn==0.4.4, reads extended XYZ through ASE); SchNetPack 2.3.0 on 2026-11-06; NequIP 0.19.2 on 2026-11-16; TorchMD-Net 3.1.1 on 2026-12-18; fairchem-core 2.27.0 on 2026-12-17; cuEquivariance 0.14.1 on 2026-12-17.
  - source: https://pypi.org/project/e3nn/ ; https://github.com/ACEsuit/mace ; PyPI pages of each package
  - confidence: high
- **PyTorch Frame is quiet but not archived; RelBench is active.**
  - evidence: pytorch-frame 0.3.0 on 2025-11-02, repository pushed 2026-12-07. relbench 3.1.0 on 2026-10-28. PyG 2.8 added from_relbench. Both build on tables, so the Parquet files are the natural input.
  - source: https://pypi.org/project/pytorch-frame/ ; https://pypi.org/project/relbench/ ; PyG changelog
  - confidence: high
- **safetensors is a good container for the numbers.**
  - evidence: Layout: 8-byte little-endian header length, JSON header, raw row-major tensors, no holes, string-only metadata, header limit 100 MB, no code execution. My small reader and writer returned identical arrays. Latest stable 0.8.0 on 2026-06-09. It has no chunking or compression.
  - source: https://github.com/safetensors/safetensors ; measured here
  - confidence: high
- **Zarr v3 is active but was not measured.**
  - evidence: zarr 3.5.0 on 2026-12-23, Python >= 3.12. It supports sharding (many chunks in one file). It suits cloud storage with compression; for local memory mapping it brings nothing here (judgement).
  - source: https://zarr.readthedocs.io/en/stable/user-guide/performance/ ; https://pypi.org/project/zarr/
  - confidence: medium
- **Croissant 1.1 is the current version, and it can only fully describe the tables.**
  - evidence: Specification 1.1 published 2026-01-29, with array fields (isArray, arrayShape) and provenance; mlcroissant 1.1.1 on 2026-10-05. Its format list has Parquet, CSV, TSV and JSON but not safetensors. Safetensors files can still be listed as FileObjects with a URL as format and a sha256.
  - source: https://docs.mlcommons.org/croissant/docs/croissant-spec-1.1.html ; https://github.com/mlcommons/croissant
  - confidence: high
- **Hugging Face asks for a README.md with a YAML header and generates its own Croissant metadata.**
  - evidence: YAML fields such as license, language, pretty_name, tags and data file configuration. Recommended: files under 200 GB, fewer than 100,000 files per repository; public storage for free accounts is best-effort.
  - source: https://huggingface.co/docs/hub/datasets-cards ; https://huggingface.co/docs/hub/storage-limits ; https://huggingface.co/docs/dataset-viewer/croissant
  - confidence: high
- **The numeric topology is tiny and loads almost at once.**
  - evidence: 7 edge types with float64 coefficients: 2.23 MB; open plus HeteroData with reverse edges 3.3 ms; validate() true with 14 edge types. Measured counts: catalyses 22,112, part_of 6,783, belongs_to 12,677 over 146 subsystems.
  - source: measured here on Human-GEM 2.2.0
  - confidence: high

### Downloads

- **Human-GEM model/Human-GEM.yml**
  - url: https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/142eb12c093b8c713967de3b3699e7a6d9196f13/model/Human-GEM.yml
  - version: 2.2.0 (pinned commit)
  - size: 7.5 MB
  - licence: not checked in this task
  - needed: yes
- **safetensors (Python package)**
  - url: https://pypi.org/project/safetensors/
  - version: 0.8.0
  - size: not measured
  - licence: not stated in the PyPI field I read
  - needed: optional
- **pyg-lib wheel**
  - url: https://data.pyg.org/whl/torch-2.12.0+cu130.html
  - version: 0.10.0+pt212cu130
  - size: not measured
  - licence: not checked
  - needed: optional
- **torch-sparse wheel (only for HGTLoader)**
  - url: https://data.pyg.org/whl/torch-2.12.0+cu130.html
  - version: 0.6.18+pt212cu130
  - size: not measured
  - licence: not checked
  - needed: no
- **mlcroissant (to validate croissant.json)**
  - url: https://pypi.org/project/mlcroissant/
  - version: 1.1.1
  - size: not measured
  - licence: not stated in the PyPI field I read
  - needed: optional

### Recommendation

Ship one folder, humangem-liver-pku-graph-v1/:
- README.md (data card with YAML header), croissant.json (1.1), schema.json (every attribute: dtype, unit, source, licence, coverage), checksums.sha256
- graph.safetensors: num_nodes, edges, numeric attributes with masks, flux summaries per run
- structures.safetensors: ragged atoms, bonds, residues
- tables/<node type>.parquet, tables/xref.parquet, tables/runs.parquet
- fluxes/run_000.safetensors ...: float32, draws x reactions, key "flux"
- pyg/hetero_data.pt: torch.save(data.to_dict()), a convenience copy
- load_bundle.py

Change the fixed flux array to draws x reactions. Store one orientation only.

PyG view: HeteroData holds topology and numeric features. Always set num_nodes. Never put text, ragged arrays or all draws in it. Avoid "index", "batch" and "ptr" in attribute names. Train with a plain DataLoader over FluxDraws and static (draws, nodes, features) tensors. Use HeteroConv with GraphConv as the default. For HGTConv use tile() and few relation types, or test it on GPU first.

Other frameworks, from the same arrays (these lines are untested):
- JAX: jax.ops.segment_sum(x[ei[0]], ei[1], n)
- TopoModelX: sparse incidence matrix from hyperedges()
- XGI, HyperNetX, DeepHypergraph: metabolite list per reaction
- e3nn, SchNetPack: ragged() gives z and pos; MACE: write extended XYZ through ASE
- cuGraph-PyG: edge_index into its GraphStore
- RelBench, PyTorch Frame: Parquet tables

Do not write adapters for DGL, jraph or TF-GNN.

Publish on Zenodo (about 31 GB, under 100 files), with a Hugging Face mirror if wanted. Validate with the official safetensors and mlcroissant packages before release.

### Not checked

- Cold-disk reads: all timings are in memory with a warm cache. On disk, reading across the stored orientation will be slower.
- The official safetensors package, Zarr, DGL, JAX, TF-GNN, the topological, hypergraph and 3D libraries and mlcroissant are not installed, so none was run. Their one-line uses are from documentation or judgement. My safetensors files were read back only by my own reader.
- NeighborLoader and HGTLoader could not run (missing pyg-lib / torch-sparse). I tested only the internal filter function they use.
- GPU speed was not measured. One profiler call in my tests touched CUDA (it logged cudaDeviceSynchronize) although the GPU was reserved for another agent; no tensors were placed there, and later scripts hid the GPU.
- In the delivered code, the line in to_pyg() that turns float64 into float32 was tested alone, not in the full run. Everything else ran together on real data.
- The protein node, the gene-encodes-protein edges and the edges of the 6 added liver reactions are not built by this code.
- Compression and the zero-flux count come from one run (healthy, average person, 2,560 draws).
- DGL's sites failing to resolve was seen from this machine only.
- The run count of 59 reads "HepG2 x 2" as two runs.
- Timings are noisy because other agents shared the machine.
- Licences of Human-GEM, AlphaFold DB and the structure sources were not checked here. Zarr, safetensors, Croissant and RelBench repository status was not confirmed on GitHub (rate limit); their dates are from PyPI.

## core

### Summary

The lossless core graph works. core() builds 8 node types and 8 edge types from 15 release files in about 3 to 6 s. From its tables alone I regenerated the three annotation TSV files byte for byte, all 278,632 YAML lines (ignoring quotation marks), and every cell of nine thermodynamics and quality-control tables. There were no differences. The MATLAB file also agrees.

GPR rules agree over 3.8 million knock-out states. But random knock-outs are weak evidence: they caught only 3 of 20 planted wrong subunits. I added an exact comparison of minimal gene sets, which caught all 60 planted errors.

Four traps would corrupt a simple loader:
- The TSV rows are not in model order.
- PyYAML turns nitric oxide "NO" into False.
- 4.6 % of coefficients change in float32.
- 453 of the 3,583 reaction energies have unusably large errors.

The liver layer also rebuilds exactly (matrix and all bounds) for healthy, mild and PKU. It keeps original and corrected bounds, with a reason for every change. The four totals should be their own node type, not metabolites.

The SBML adds only SBO terms, which core() derives without error. The 68 curation tables fit in one history table. Metabolic tasks map to metabolites almost completely, but are not yet written into the graph.

### Findings

- **The rebuild from the tables alone has no differences from the release.**
  - evidence: 0 differences in: 278,632 YAML lines (compared after removing quotation marks, so not byte-identical YAML); metabolites.tsv 2,490,565 bytes, reactions.tsv 948,087 bytes, genes.tsv 1,091,508 bytes, all byte-identical; reactionDeltaG 17,915 cells; gene-essential 45,744 cells; MACAW 10,320 cells; six smaller tables. S, bounds, objective, names, formulas and charges also equal the .mat file.
  - source: measured here, lossless()
  - confidence: high
- **All GPR rules survive, by an exact test and by random knock-outs.**
  - evidence: 1,877 distinct rules covering 7,512 reactions; 6,029 minimal gene sets, 0 differences; 3,804,092 truth values (2,000 random states per rule plus every combination for rules up to 11 genes), 0 differences for both the enzyme nodes and the stored tree.
  - source: measured here, lossless()
  - confidence: high
- **2,000 random knock-outs per rule are not enough to prove a GPR; the exact minimal-set comparison is needed.**
  - evidence: 20 planted errors of each kind. Subunit replaced: exact 20/20, random 3/20. Subunit removed: 20/20 vs 16/20. Isozyme removed: 20/20 vs 20/20. The gap was found because an earlier version of the test missed a planted error.
  - source: measured here
  - confidence: high
- **The annotation TSV files are not in the order of the model; joining by row position would give wrong annotations without any error.**
  - evidence: Same identifiers, but only 45 of 8,349 metabolites, 398 of 12,677 reactions and 32 of 2,859 genes sit at the same position. YAML and MAT are sorted by identifier. core() joins by identifier, asserts equal sets and keeps annotation_row.
  - source: measured here
  - confidence: high
- **Standard PyYAML loading turns nitric oxide into the boolean False.**
  - evidence: Name and formula 'NO' of MAM02609c and MAM02609e load as False with CSafeLoader. GemLoader in the code removes that rule. The lab's model, read from the .mat, is not affected.
  - source: measured here
  - confidence: high
- **Stoichiometric coefficients must be stored as float64.**
  - evidence: 4.6 % of the 53,961 coefficients are not exact in float32; range 0.0001 to 77,243; 2,481 are not integers.
  - source: measured here
  - confidence: high
- **453 of the 3,583 reaction energies are unusable and need a mask.**
  - evidence: Standard deviation: 3,102 up to 10 kJ/mol, 28 between 10 and 100, none between 100 and 1,000, 453 at 31,404 or more (218 of them exactly 100,000). Usable: 3,130 reactions, 24.7 %.
  - source: measured here from data/thermodynamics/reactionDeltaG.tsv
  - confidence: high
- **The energies exclude transports and hold for given conditions.**
  - evidence: Script header: 1 mM reactants, pH of the compartment, ionic strength 0.25 M, pMg 3. Reactions with a compound or H+ in two compartments are skipped. pH: c, n, r 7.2; m 8.0; x 7.0; g 6.6; l 5.0; e 7.4; none given for i.
  - source: https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/142eb12c093b8c713967de3b3699e7a6d9196f13/code/qc/estimateReactionDeltaG.py
  - confidence: high
- **Name and charge are constant across compartments, but formula and SMILES each differ for one compound, so chemistry must also be stored per metabolite.**
  - evidence: MAM01657 dehydrodolichol-diphosphate: C100H161O7P2 in c, C40H65O7P2 in r. MAM02643 octanoyl-[ACP]: SMILES in c, none in m. Flags formula_conflict and smiles_conflict mark them. The columns metEHMNID, metHepatoNET1ID, metRecon3DID, metHMR2ID, metRetired and metFrom also vary and stay on the metabolite.
  - source: measured here
  - confidence: high
- **The SBML adds only the SBO terms, and core() derives them.**
  - evidence: S, bounds, names, formulas and charges: 0 differences; the 146 groups equal the subsystems in order of first appearance. SBO: 6,413 biochemical, 4,609 transport, 1,654 exchange, 1 biomass; derived sbo column has 0 differences. In identifiers it only splits KEGG ids into compound, glycan and drug (155 metabolites) and merges the directional and master Rhea ids. The 50 MB file is not needed.
  - source: measured here
  - confidence: high
- **Compartment order differs between files.**
  - evidence: YAML: c e g i l m n r x. MAT and SBML: c e l r m x n g i. The graph uses the YAML order; metComps of the .mat must be mapped by letter.
  - source: measured here
  - confidence: high
- **Most quality-control files of the release are empty.**
  - evidence: 13 qc_*.csv files hold only a header line. Files with rows: MACAW 1,720, reversibility 80, charge balance 87, split compartments 26, structure consistency 48, gene essentiality 2,859.
  - source: measured here
  - confidence: high
- **Mass and charge imbalances are few and mostly in pool reactions.**
  - evidence: Without exchanges, 66 reactions lack a closed mass balance (including those with an unknown formula) and 113 have a charge residual. All 87 of the release's charge list are among the 113. Its mass_imbalance column is empty in all 87 rows, although 13 non-pool reactions with full formulas do not balance, e.g. MAR07160-MAR07164 (DNA, RNA) and MAR13078 (protein).
  - source: measured here
  - confidence: high
- **The 68 curation tables fit one long history table.**
  - evidence: 7,912 rows, all 32,263 cells kept. 7,461 rows point to current model ids (5,224 distinct), 434 to deprecated ids, 17 to others such as synonym names.
  - source: measured here, history()
  - confidence: high
- **Metabolic tasks can be linked to metabolite nodes by name[compartment].**
  - evidence: name[compartment] is unique for all 8,349 metabolites. Mapped: Essential 119/120 (57 tasks), Full 274/274 (265), VerifyModel 66/67 (21), CellFie 330/330 (193). The only unmapped token is the keyword ALLMETSIN[e].
  - source: measured here
  - confidence: high
- **The liver instance is rebuilt exactly from the graph plus one change table.**
  - evidence: S 8,353 x 12,683 and all lower and upper bounds: 0 differences for healthy, mild and PKU. The table has 11,487 rows, each with a reason; the 127 refinement changes touch 127 different reactions (60 removed on develop, 32 by energy, 30 defect test, 3 vitamin E bypass, 2 others).
  - source: measured here, liver() and rebuild()
  - confidence: high
- **Status of the 12,683 columns in the average person, the same counts in all three conditions.**
  - evidence: 8,918 usable; closed: 8 in the release, 76 by the refinement, 1,569 by the liver setting, 421 by gene expression, 1,691 blocked by mass balance. 1,838 usable reactions can run in loops (loop space of dimension 1,255). Solution space dimension 2,751.
  - source: measured here with the lab code
  - confidence: high
- **Healthy and PKU differ in the bounds of only 10 reactions for the average person.**
  - evidence: PAH (MAR08539): 0.000434-0.000455 healthy, 0.000066-0.000073 PKU, mmol/gDW/h.
  - source: measured here
  - confidence: high
- **The four totals are linear constraints, not molecules.**
  - evidence: 30 coefficients on model reactions plus one own column each: LIV_AA 24, LIV_KB 2, LIV_GNG 2, LIV_ATPM 2. As metabolite nodes they would have no compound, formula or compartment.
  - source: measured here; the choice of a separate node type is my judgement
  - confidence: high
- **The numeric graph is small and loads safely in PyG.**
  - evidence: HeteroData with 8 node and 8 edge types passes validate(); 6.9 MB with torch.save(to_dict()); reload with weights_only=True gives equal tensors. Node tables as zstd Parquet take 2.6 MB and read back equal.
  - source: measured here, to_pyg()
  - confidence: high
- **Human-GEM and the Human Protein Atlas are both CC BY 4.0.**
  - evidence: LICENSE.md: 'Attribution 4.0 International'. Protein Atlas page: 'licensed under the Creative Commons Attribution 4.0 International License for all copyrightable parts', with a caution about third-party data.
  - source: Human-GEM LICENSE.md at the pinned commit; https://www.proteinatlas.org/about/licence
  - confidence: high

### Downloads

- **human-gem-core**
  - url: https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/142eb12c093b8c713967de3b3699e7a6d9196f13/
  - version: 2.2.0, commit 142eb12c (15 files listed in FILES)
  - size: about 13 MB
  - licence: CC BY 4.0
  - needed: yes
- **human-gem-curation-history**
  - url: https://github.com/SysBioChalmers/Human-GEM/tree/142eb12c093b8c713967de3b3699e7a6d9196f13/data/modelCuration
  - version: 2.2.0, 68 TSV files
  - size: about 1.3 MB
  - licence: CC BY 4.0
  - needed: yes
- **human-gem-tasks**
  - url: https://github.com/SysBioChalmers/Human-GEM/tree/142eb12c093b8c713967de3b3699e7a6d9196f13/data/metabolicTasks
  - version: 2.2.0, 4 files
  - size: 0.12 MB
  - licence: CC BY 4.0
  - needed: optional
- **human-gem-mat**
  - url: https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/142eb12c093b8c713967de3b3699e7a6d9196f13/model/Human-GEM.mat
  - version: 2.2.0
  - size: 0.83 MB
  - licence: CC BY 4.0
  - needed: yes
- **human-gem-sbml**
  - url: https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/142eb12c093b8c713967de3b3699e7a6d9196f13/model/Human-GEM.xml
  - version: 2.2.0
  - size: 50.6 MB
  - licence: CC BY 4.0
  - needed: no
- **hpa-v26-consensus**
  - url: https://www.proteinatlas.org/about/download
  - version: v26, rna_tissue_consensus.tsv.zip, already on this machine
  - size: not measured
  - licence: CC BY 4.0
  - needed: yes

### Recommendation

1. Adopt core() as the base of the graph. Make lossless() a build gate: any difference stops the build.
2. Keep the exact GPR test. Random knock-outs stay as a second check only.
3. Join annotation tables by identifier. Load the YAML with GemLoader. Keep coefficients and bounds in float64; fluxes can stay float32.
4. Mask energies with dGm_usable, and add masks to every column with gaps. n_carbon, n_heavy and the element counts need has_formula as their mask, because an unknown formula gives zeros.
5. Take balance chemistry from the metabolite node and 3D structures from the compound node. Flag the two conflicting compounds.
6. Change the design in one place: add node type "total" (4 rows) with edge (reaction, counted_in, total). Keep all 12,683 flux columns as reaction rows.
7. Store three bound layers: release, refined, and per run. Add the status code, the loop flag and one bound_change table with reasons. For the 40 virtual-person runs store only the bound arrays.
8. Write numbers to the tensor file, text to Parquet, and the curation history as one table. Also archive the original source files with their SHA-256.
9. Do not download the SBML in the build. Use the .mat as an independent cross-check.
10. Add tasks as a table with metabolite indices, not as nodes.
11. Cite Human-GEM and the Human Protein Atlas (both CC BY 4.0).

### Not checked

- The code returned is the tested text assembled from three pieces (main block, two later corrections, and history/to_pyg). I ran the pieces together, but did not run the final pasted copy as one file.
- liver() and rebuild() were tested before the exact GPR test was added; that change does not touch them. They were tested for the average person in three conditions, not for the 40 virtual people, HepG2 or the sensitivity variants. HepG2 uses other lab functions, so its reasons need their own rows.
- The YAML is equal line by line after removing quotation marks, not byte-identical.
- Human-GEM.txt and Human-GEM.xlsx were not opened. gene-essential-diff.csv (a pull-request comparison), the Hart 2015 datasets and the MEMOTE summaries were seen or listed but are not in the graph.
- Metabolic tasks were only mapped, not converted to a final table. The 13 header-only quality files are not stored.
- Whether SMILES match the model's charge state was not tested; the release lists 48 metabolites with a mismatch.
- The currency list, the "pool" name rule and the limit of 1,000 kJ/mol for usable energies are my judgement. No value lies between 100 and 1,000, so that limit is not sensitive.
- Sizes in downloads are sums from the repository file list. The exact Protein Atlas file address was not opened.
- No flux samples were drawn for this task.

## thermo

### Summary

eQuilibrator works here without writing to disk: I open its bundled 62 MB database read-only. My numpy version reproduced its tested values exactly, including the membrane term.

- **Own estimates:** 6,975 of 12,677 reactions (55 %). That is 2,357 chemical, all 4,117 pure transports, 484 coupled transports and 17 others.
- **With the release's valid rows added:** 7,884 reactions (62 %, or 71.5 % without boundary reactions).
- **Compounds:** 1,574 of 4,096 have a formation energy; 1,375 have pKa values.
- **Agreement:** on 2,221 shared reactions, 97.3 % match the release within rounding.

Three warnings for the plan:

1. 453 of the 3,583 release rows have an uncertainty above 1,000 kJ/mol, so they carry no information. PAH and both QDPR reactions are among them.
2. The liver instance fixed 32 directions from energies. Five are on the release's own list of unreliable estimates, and three of those five run against known chemistry.
3. At generic concentrations (1 µM to 10 mM), 14 of the 32 directions are not decided.

Flux check, healthy average person: energy decides the sign of 1,012 open reactions. Bounds allow the wrong direction in 46. Samples use it in 18 (over 5 % of draws), and 17 of those are transports, mostly anions entering mitochondria without a counter-ion.

Open concentration data for human liver are thin.

### Findings

- **Meaning of reactionDeltaG.tsv: dGm is the transformed Gibbs energy with every reactant at 1 mM, for the reaction as written (negative = forward is downhill); sd is one standard error. Conditions: ionic strength 0.25 M, pMg 3, 298.15 K, pH by compartment (c, n, r 7.2; m 8.0; x 7.0; g 6.6; l 5.0; e 7.4; i not listed, so it falls back to 7.2).**
  - evidence: Script docstring and constants PH, IONIC_STRENGTH, P_MG; water has activity 1 and H+ is set by pH.
  - source: https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/142eb12c093b8c713967de3b3699e7a6d9196f13/code/qc/estimateReactionDeltaG.py
  - confidence: high
- **The release uses no membrane potential and has no transport energies. It skips transports, H+ in two compartments, FAD/FMN/ubiquinone couples and unbalanced reactions. Type 'multi' uses the pH of the first compartment only; '+proxy' means an isomer with similarity of at least 0.9 was used.**
  - evidence: estimate() returns 'transport', 'proton-coupled across a membrane', 'bound redox couple' or 'not balanced in the model'. Measured types: 3,304 single, 264 single+proxy, 15 multi.
  - source: Same script, and measured here
  - confidence: high
- **The hash covers only the stoichiometry (first 10 hex digits of SHA-1 over sorted 'metabolite:coefficient'), so it marks an estimate as outdated when the reaction changes. It does not cover formula, charge, cross-references, pH or database version.**
  - evidence: All 3,583 hashes recomputed and equal.
  - source: measured here
  - confidence: high
- **453 of the 3,583 release rows are meaningless and must be masked: their sd is above 1,000 kJ/mol. No row has an sd between 100 and 1,000. The valid rows number 3,130.**
  - evidence: PAH MAR08539: -225.6 +/- 49,656.1; QDPR MAR04523: 49.6 +/- 100,000 and MAR03925: 46.0 +/- 100,000; tyrosine hydroxylase MAR06728: 15.2 +/- 100,000. The valid rows have a median sd of 2.2 and a 95th percentile of 6.4.
  - source: measured here on data/thermodynamics/reactionDeltaG.tsv
  - confidence: high
- **eQuilibrator runs without disk writes if CompoundCache is opened on the bundled sqlite with mode=ro&immutable=1. The default tiered cache must be avoided, because it downloads 1.3 GB to ~/.cache/equilibrator when an identifier is missing.**
  - evidence: Read tiered_cache.py and zenodo.py; the read-only connection worked.
  - source: .venv/lib/python3.12/site-packages/equilibrator_cache/tiered_cache.py, and measured here
  - confidence: high
- **The numpy re-implementation equals eQuilibrator, including the electrochemical term.**
  - evidence: Eight compounds at pH 5 and 8 agree to 0.001 kJ/mol. ATP hydrolysis -28.205 +/- 0.304 against -28.21 +/- 0.30. ATP synthase (3 H+, -155 mV, pH 7.2 to 8.0) -26.26 in both.
  - source: measured here
  - confidence: high
- **Coverage by type (own; union with valid release rows): chemical 2,357 of 6,385 (36.9 %; 51.2 %), pure transport 4,117 of 4,117, coupled transport 484 of 492 (98.4 %), multi-compartment 17 of 29, boundary 0 of 1,654. Total 6,975 (55.0 %) and 7,884 (62.2 %).**
  - evidence: Pure transport needs no formation energy, because the molecule cancels. For molecules without a match, one microspecies (the model's formula and charge) is assumed.
  - source: measured here
  - confidence: high
- **Where both exist, own and release values agree.**
  - evidence: 2,221 reactions: 97.3 % within 0.06 kJ/mol (rounding), RMSE 0.99, 25 differ by more than 5, largest difference 17.5 (MAR04841), 4 sign flips; sd agrees within 0.06 in 98 %.
  - source: measured here
  - confidence: high
- **The remaining differences come from which database entry is chosen for a molecule, not from the method.**
  - evidence: Groups with one constant shift: fructose-6-phosphate reactions 6.9, creatine phosphate 6.7, 13-cis-retinal 10.7, ribose 17.5 kJ/mol. The shift pattern was measured; the cause is inferred.
  - source: measured here
  - confidence: medium
- **909 valid release reactions are missing from the bundled database (41,003 compounds; its README says about 694,000 in the full one). The full 1.34 GB database was not tested.**
  - evidence: All 909 are 'unmatched' here. Zenodo delivered roughly 0.3-0.4 MB/s, so I stopped the in-memory download.
  - source: measured here; https://zenodo.org/records/4128543
  - confidence: high
- **The release script silently loses three identifier types: ChEBI (the database stores 'CHEBI:15378', the script asks for '15378'), 7-digit HMDB (the database stores 5 digits) and SEED (the registry is 'seed', the script asks 'seed.compound'). My matcher fixes all three.**
  - evidence: Direct lookups on the bundled database: '15378' and 'HMDB0001487' return nothing; 'CHEBI:15378' and 'HMDB01487' are found. In my matching ChEBI gave 55, HMDB 18 and SEED 13 compounds. Not checked on the full database.
  - source: measured here, with the script text
  - confidence: medium
- **Do not replace a compound by an isomer when its own entry exists but cannot be decomposed. My first version did this for dihydrobiopterin and got the wrong sign for QDPR; the returned code blocks it.**
  - evidence: KEGG C00268 (quinonoid form) has no group vector; the name fallback picked 7,8-dihydrobiopterin and gave -19 kJ/mol for QDPR.
  - source: measured here
  - confidence: high
- **The energy of the PAH cycle is known as a sum even though PAH and QDPR are not known separately: Phe + O2 + NADH + H+ -> Tyr + NAD+ + H2O, because the pterins cancel.**
  - evidence: dG'0 = -398.9 +/- 5.1 kJ/mol at pH 7.2, with no component outside the data.
  - source: measured here
  - confidence: high
- **Potentials relative to the cytosol with a published source: extracellular +30 mV, mitochondria -155 mV (pH 7.2 / 7.4 / 8.0, ionic strength 0.15 M), used for a mammalian cell line.**
  - evidence: 'for iBMK cells, compartment=[c; e; m], pH=[7.2; 7.4; 8.0], ionic strength (M)=[0.15;0.15;0.15], electric potential relative to cytosol (mV)=[0; 30; -155]'
  - source: https://pmc.ncbi.nlm.nih.gov/articles/PMC4912430/ (Park et al. 2016)
  - confidence: high
- **The covariance between all estimated reactions can be stored cheaply as one factor per compound: cov(dG) = (S U)(S U)^T.**
  - evidence: U is 4,096 x 590 float32, 9.7 MB, numerical rank 385.
  - source: measured here
  - confidence: high
- **Five of the 32 directions the liver instance took from the energy table are on the release's own exception list. For MAR01367, MAR03942 and MAR03943 the release says the estimate contradicts known chemistry (glutathione conjugation is favourable), yet the instance only allows the backward direction. The other two are MAR01807 and MAR03774.**
  - evidence: h.log shows bounds (-1000, 0) for the three; reversibilityExceptions.tsv gives the reasons. directions() in the lab code does not read that file.
  - source: measured here; data/thermodynamics/reversibilityExceptions.tsv
  - confidence: high
- **14 of those 32 directions are not decided with the generic range of 1 uM to 10 mM, so they depend on the unsourced working ranges.**
  - evidence: MAR01132, 01134, 03036, 03217, 03386, 03821, 03933, 04333, 06575, 06652, 06674, 06676, 06836, 08709
  - source: measured here
  - confidence: high
- **Flux check, healthy average person, 2,560 draws, 1 uM-10 mM, 1.96 sd: 6,200 open reactions have an estimate and 1,012 have a decided sign. Bounds allow the wrong direction in 46 (42 transport, 4 chemical), in 12 as the only direction. Samples run against the sign in more than 5 % of draws in 18, and in more than half of draws in 10.**
  - evidence: With 0.1 uM-100 mM: 570 decided, 27 allowed, 10 sampled. At exactly 1 mM: 598 sampled against the sign, which shows that dGm alone must not set directions.
  - source: measured here (union22, person22, sample2 with ST=40, completeall)
  - confidence: high
- **The wrong-way fluxes are mostly charged molecules entering mitochondria without a counter-ion; the largest is pyrophosphate. The only chemical one is MAR04665 (5,10-methenyl-THF + H2O -> 5-formyl-THF).**
  - evidence: MAR08987: range +18 to +63 kJ/mol, mean flux 0.096 model units, all draws; THF MAR03952 0.0087; MAR02377 0.0043. MAR04665: +7 to +82, sd 7.5.
  - source: measured here
  - confidence: high
- **Best open source for liver concentrations: Koenig et al. 2012, human hepatic glucose model (CC BY), with SBML and a concentration spreadsheet. The values come from human and rat liver.**
  - evidence: 52 species in cytosol, mitochondria and blood; 51 map to Human-GEM by KEGG identifier (36 compounds). The annotations contain mistakes (mitochondrial H+ carries the CO2 code, mitochondrial water the H+ code). The .xls was not read.
  - source: https://doi.org/10.1371/journal.pcbi.1002577 (PMC3383054)
  - confidence: high
- **The COBRA Toolbox has two usable tables: 21 cofactor ranges for human cells and 475 normal blood ranges parsed from HMDB in January 2015.**
  - evidence: All 21 cofactor rows map; the blood table covers 465 of 1,654 extracellular compounds (28 %), but only 281 rows have a minimum above 0. Phe 37.1-172 uM. The cytosolic pyrophosphate range of 2.1-7.6 mM looks far too high; Koenig uses 0.008 mM.
  - source: https://github.com/opencobra/cobratoolbox/tree/master/src/analysis/thermo/experimentalData/metaboliteConcentrations and .../wholeBody/PSCMToolbox/setConstraints/inputData
  - confidence: high
- **CYTOCON DB is not a source for metabolite ranges, although a 2026 paper on another human model plans to use it for that; it holds cell and cytokine concentrations.**
  - evidence: 'manually curated online database of human baseline concentrations of cytokines and cells'
  - source: https://cytocon.insysbio.com/
  - confidence: high

### Downloads

- **equilibrator_cache_data (mini_compounds.sqlite)**
  - url: https://gitlab.com/equilibrator/equilibrator-cache-data/
  - version: 0.1.0, already installed in .venv
  - size: 62 MB
  - licence: MIT (package); the source database is CC BY 4.0
  - needed: yes
- **cc_params.npz (component contribution parameters)**
  - url: https://zenodo.org/records/19557433
  - version: 2026-04-13; already bundled with component-contribution 0.8.0
  - size: 50 MB bundled (68.6 MB on Zenodo)
  - licence: CC BY 4.0
  - needed: yes
- **eQuilibrator full compound database (compounds.sqlite)**
  - url: https://zenodo.org/records/4128543
  - version: 10.5281/zenodo.4128543, md5 9b66b85a886926d09755a66a3b452b6b
  - size: 1.34 GB; Zenodo delivered roughly 0.3-0.4 MB/s
  - licence: CC BY 4.0
  - needed: optional
- **Human-GEM data/thermodynamics tables**
  - url: https://github.com/SysBioChalmers/Human-GEM/tree/142eb12c093b8c713967de3b3699e7a6d9196f13/data/thermodynamics
  - version: 2.2.0
  - size: 0.15 MB
  - licence: Human-GEM licence, not checked here
  - needed: yes
- **Koenig 2012 Dataset S1 (concentrations) and S2 (SBML)**
  - url: https://doi.org/10.1371/journal.pcbi.1002577
  - version: 2012
  - size: 0.21 MB zip and 0.11 MB xml
  - licence: CC BY
  - needed: yes
- **COBRA Toolbox human cofactor and HMDB blood concentration tables**
  - url: https://github.com/opencobra/cobratoolbox/tree/master/src/analysis
  - version: master (pin a commit); HMDB extract of January 2015
  - size: about 25 kB
  - licence: Not confirmed; the blood values derive from HMDB, whose terms also need checking
  - needed: optional
- **HEPATOKIN1 Supplementary Data 1 (measured against calculated liver concentrations)**
  - url: https://doi.org/10.1038/s41467-018-04720-9
  - version: 2018
  - size: not measured (server did not answer)
  - licence: CC BY
  - needed: optional

### Recommendation

1. Compute energies with `thermo()` from the installed 62 MB database. Fill gaps with release rows whose sd is below 100 (909 more reactions) and record the source. Treat the 1.34 GB database as optional: it should recover about those same 909.

2. Mask the 453 release rows with sd above 1,000. Store PAH and QDPR as missing, never as numbers. Add one graph note with the cycle total: -398.9 +/- 5.1 kJ/mol.

3. Store the parts, not only the result: microspecies, pKa values, compartment conditions, proton and electrical terms, and the covariance factor (9.7 MB). Users can then recompute at another pH or potential.

4. Fix the liver instance before the final runs:
   - Make `directions()` skip reactions in reversibilityExceptions.tsv. MAR01367, MAR03942 and MAR03943 are now forced the wrong way; reopen MAR01807 and MAR03774.
   - Re-decide the 14 directions that depend on unsourced ranges, using sourced ranges, or leave them reversible.

5. Review the 12 reactions whose only allowed direction is uphill, and the mitochondrial transports of charged molecules without a counter-ion, starting with pyrophosphate MAR08987. Report them as a quality flag per reaction. Do not close them automatically.

6. Concentrations: use Koenig 2012 for liver and the blood table for extracellular nodes. Replace zero minima with a floor, reject the pyrophosphate row, and mark all other nodes as default range.

7. Never set a direction from dGm alone.

8. Keep standard energies at 298.15 K; say so in the data dictionary.

### Not checked

- **Full eQuilibrator database:** not tested. The coverage it would add is inferred from the release's 909 extra reactions. The identifier mistakes in the release script were seen on the bundled database only.
- **Lysosome potential (+19 mV):** I recalled this value and found no source. Golgi, ER, peroxisome, nucleus and the 'i' compartment are set to 0 mV without a source. The e and m potentials come from a mouse cell line paper, not from human liver.
- **Ionic strength:** 0.25 M follows the release; the paper above uses 0.15 M. The effect was not measured.
- **Temperature:** body temperature (310 K) was not applied, because eQuilibrator gives no reaction enthalpies.
- **Concentrations:** none of the sourced ranges was used in the flux check, which used generic ranges. The Koenig .xls was not read (no reader installed), only its SBML. The HEPATOKIN1 table could not be downloaded, HMDB refused automated access (403), and the concentration tables of Park 2016 and the HeLa mitochondria paper are PDF only.
- **Licences:** COBRA Toolbox, HMDB and Human-GEM terms were not confirmed here.
- **Flux check:** one condition (healthy average), one seed, 2,560 draws. PKU, virtual people and variants were not checked. The two added reactions and four totals have no energy.
- **Unmatched molecules in pure transport:** protonation is assumed equal on both sides, which can be wrong by a few kJ/mol where the pH differs.
- **Cytochrome c, thioredoxin and other proteins:** no energy, so complexes III and IV are missing.
- **Method note:** I started a download of the public database into memory and stopped it; no file was written.

## proteins

### Summary

All four parts measured. UniProt release 2026_04 served 2,851 of the 2,852 accessions in genes.tsv (Q3LFD5 was deleted from Swiss-Prot); 2,848 reviewed, 3 TrEMBL. 30 batched calls took 34 s, 31 MB on the wire, 181 MB of JSON. The 2,859-gene / 2,850-accession gap is explained: 9 genes share an accession with another gene and 4 genes carry several accessions. AlphaFold v6: 2,817 accessions have a cross reference; 34 lack one (20 longer than 2,700 aa, 12 selenoproteins, 2 TrEMBL), and 5 more long ones resolve only to isoform models. 60 sampled CIF files parsed with a 25-line mmCIF reader in 0.47 s; all 1.67 M residues would be 45 MB as int16 backbone+CB, 9 MB as CA only; single files (337 MB) beat the 4.8 GB bulk tar. ProtT5 per-protein (49.7 MB, CC BY 4.0) covers 2,846 accessions; the 23.3 GB per-residue file is readable remotely over HTTP Range (3.4 GB for our subset). HPA v26 covers 2,857 of 2,859 genes. proteins() and protein_graph(i) work and are tested.

### Findings

- **UniProt release is 2026_04 (04-November-2026); the batch endpoint returns it in the X-UniProt-Release header, so the plan can pin it without a separate call**
  - evidence: {'X-UniProt-Release': '2026_04', 'X-UniProt-Release-Date': '04-November-2026'}
  - source: measured here, https://rest.uniprot.org/uniprotkb/search
  - confidence: high
- **genes.tsv holds 2,859 genes and 2,850 distinct UniProt strings; splitting the 4 multi-valued cells gives 2,852 distinct accessions. The gap is 9 genes that share an accession with another gene plus the extra accessions of the multi-valued cells**
  - evidence: duplicated accessions: P12532 (CKMT1A, CKMT1B), Q0WX57 (7 genes USP17L24-L30), Q9Y6F7 (CDY2A, CDY2B), Q9Y6F8 (CDY1, CDY1B) = 13 rows, 4 accessions; multi-valued: MOCS2 O96033;O96007, AMY1B P0DUB6;P0DTE7, POLR1D P0DPB6;P0DPB5, AMY1C P04746;P0DUB6;P0DTE8
  - source: measured here, model/genes.tsv at 142eb12c
  - confidence: high
- **2,851 of the 2,852 accessions are served. Q3LFD5 (UBP41_HUMAN) was deleted from Swiss-Prot and returns entryType Inactive with no sequence, so it needs a mask rather than a row**
  - evidence: {"entryType":"Inactive","primaryAccession":"Q3LFD5","inactiveReason":{"inactiveReasonType":"DELETED","deletedReason":"Deleted from Swiss-Prot"}}
  - source: measured here, https://rest.uniprot.org/uniprotkb/Q3LFD5.json
  - confidence: high
- **The whole annotation set downloads in 34 s: 30 batch calls of 100 accessions with 3 workers, 31.1 MB on the wire with gzip, 167 MB decoded, 181 MB as one JSON (31.8 MB gzipped)**
  - evidence: time 33.7 s, wire MB 31.14, entries 2851
  - source: measured here, https://rest.uniprot.org/uniprotkb/accessions
  - confidence: high
- **2,848 of the 2,851 entries are reviewed Swiss-Prot; only A0A087WZU1 (PTPRQ), A0A087X009 and A0A6Q8PGB0 (POLR2A) are TrEMBL. 2,831 have evidence at protein level**
  - evidence: Counter({'UniProtKB reviewed (Swiss-Prot)': 2848, 'UniProtKB unreviewed (TrEMBL)': 3}); PE Counter({'1: Evidence at protein level': 2831, '3: Inferred from homology': 10, '2: ...': 8, '5: Uncertain': 2})
  - source: measured here
  - confidence: high
- **Annotation coverage of the 2,851 entries: FUNCTION 2,796 (98.1 %), SUBCELLULAR LOCATION 2,604, CATALYTIC ACTIVITY 2,442, SUBUNIT 1,981, TISSUE SPECIFICITY 1,835, DISEASE 1,243, kinetic parameters (BIOPHYSICOCHEMICAL PROPERTIES) 1,048, ACTIVITY REGULATION 905, COFACTOR 823, keywords 2,851**
  - evidence: CC [('FUNCTION', 2796), ('SUBCELLULAR LOCATION', 2604), ('SIMILARITY', 2600), ('CATALYTIC ACTIVITY', 2442), ('SUBUNIT', 1981), ('INTERACTION', 1922), ('TISSUE SPECIFICITY', 1835), ('DISEASE', 1243), ('BIOPHYSICOCHEMICAL PROPERTIES', 1048), ('COFACTOR', 823)]
  - source: measured here
  - confidence: high
- **Positional features are rich enough to be residue-level labels: Binding site on 1,600 proteins, Active site 1,012, Domain 958, Natural variant 2,238, Modified residue 1,632, Transmembrane 1,053, Glycosylation 769, Disulfide bond 440, and secondary structure (Helix 1,660, Beta strand 1,604) from experimental structures**
  - evidence: FT [('Chain', 2849), ('Natural variant', 2238), ('Helix', 1660), ('Modified residue', 1632), ('Beta strand', 1604), ('Binding site', 1600), ('Active site', 1012), ('Domain', 958), ('Transmembrane', 1053)]
  - source: measured here
  - confidence: high
- **Rhea and EC give a direct bridge from protein to reaction chemistry: 2,138 proteins carry at least one Rhea id (5,341 distinct ids), 2,154 carry an EC number (1,270 distinct). Human-GEM reactions.tsv already has Rhea on 12 % (22 % master), so the two can be joined**
  - evidence: rhea prot 2138, distinct rhea ids 5341, ec prot 2154, distinct 1270
  - source: measured here
  - confidence: high
- **823 proteins have a COFACTOR with a ChEBI id, which links the protein node to the compound nodes: Mg2+ 277, Mn2+ 148, Zn2+ 136, Ca2+ 98, FAD 68, heme 55, pyridoxal 5'-phosphate 46. PAH's cofactor is given as Fe(2+) CHEBI:29033 (BH4 appears only in the inhibitory-regulation text, not as a cofactor)**
  - evidence: [(('Mg(2+)', 'CHEBI:18420'), 277), (('Mn(2+)', 'CHEBI:29035'), 148), (('Zn(2+)', 'CHEBI:29105'), 136)...]; P00439 COFACTOR Fe(2+) CHEBI:29033
  - source: measured here
  - confidence: high
- **Cross-reference coverage for the fields the plan wants: InterPro 2,850, GO 2,849, PANTHER 2,847, Pfam 2,836, AlphaFoldDB 2,817, MIM 2,782, Reactome 2,570, PROSITE 1,855, PDB 1,736, BRENDA 1,658, Orphanet 1,085, SABIO-RK 714, EMDB 689**
  - evidence: XR [('HGNC', 2851), ('InterPro', 2850), ('GO', 2849), ('PANTHER', 2847), ('Pfam', 2836), ('AlphaFoldDB', 2817), ('MIM', 2782), ('Reactome', 2570), ('PDB', 1736), ('BRENDA', 1658), ('SABIO-RK', 714)]
  - source: measured here
  - confidence: high
- **The 2,851 proteins hold 1,668,987 residues (mean 585, median 475, max 5,537 for KMT2D); 300 are longer than 1,022 aa and 58 longer than 2,046, which matters for any transformer with a fixed window**
  - evidence: len mean 585.40, median 475, max 5537, sum 1668987, >1022: 300, >2046: 58, >2700: 25
  - source: measured here
  - confidence: high
- **13 proteins contain selenocysteine (U): GPX1, GPX2, GPX3, GPX4, GPX6, TXNRD1-3, DIO2, DIO3, SEPHS2, SELENOI, P49895. Any one-hot of 20 amino acids must be extended, and 12 of them have no AlphaFold model**
  - evidence: noncanon [('Q9C0D9', {'U'}), ('P36969', {'U'}), ('P18283', {'U'}), ('Q99611', {'U'}), ('Q9NNW7', {'U'}), ('P55073', {'U'}), ('Q86VQ6', {'U'}), ('Q16881', {'U'}), ('P59796', {'U'}), ('P22352', {'U'}), ('Q92813', {'U'}), ('P49895', {'U'}), ('P07203', {'U'})]
  - source: measured here
  - confidence: high
- **AlphaFold DB is at version 6 and 2,817 of 2,851 accessions have a cross reference. The 34 without one are 20 proteins longer than 2,700 aa (RYR1-3, KMT2A-D, APOB, LRP2, HERC1/2, MYCBP2 ...), 12 selenoproteins and 2 TrEMBL entries**
  - evidence: noAF 34, listed with lengths: O75592 MYCBP2 4678, O14686 KMT2D 5537, P21817 RYR1 5038, ... plus GPX1-4/6, TXNRD1-3, DIO2/3, SEPHS2, SELENOI, A0A087WZU1, A0A6Q8PGB0
  - source: measured here, UniProt cross references + https://alphafold.ebi.ac.uk/api/prediction/
  - confidence: high
- **A cross reference does not guarantee a canonical full-length model. Of the 25 proteins over 2,700 aa, 5 have an AlphaFoldDB xref but the API returns only isoform models: UBR4 gives AF-Q5T4S7-6-F1 (212 aa) and -5 (2,456 aa), MGAM gives AF-O43451-1-F1 (1,857 aa of 2,753), ITPR1 gives AF-Q14643-4-F1 (2,695 of 2,758). Expect about 2,812 canonical models, not 2,817**
  - evidence: Q5T4S7 [('AF-Q5T4S7-6-F1','Q5T4S7-6',1,212,85.25), ('AF-Q5T4S7-5-F1','Q5T4S7-5',1,2456,73.75)]; O43451 [('AF-O43451-1-F1','O43451-1',1,1857,93.12)]
  - source: measured here
  - confidence: high
- **Downloading single CIF files is far cheaper than the bulk tar: 60 files took 24.1 s with 4 threads and 7.2 MB on the wire, so all ~2,812 would be about 337 MB and 18 minutes, against 4.8 GB for UP000005640_9606_HUMAN_v6.tar (whole proteome, PDB and CIF) or 37 GB for swissprot_cif_v6.tar**
  - evidence: download s 24.1, ok 60, wire MB 7.199, raw MB 33.73; latest/ listing: UP000005640_9606_HUMAN_v6.tar 4.8G, swissprot_cif_v6.tar 37G
  - source: measured here, https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/
  - confidence: high
- **A 25-line mmCIF reader is enough and is fast: 60 files (36,223 residues, 284,846 atoms) parsed in 0.47 s, so all 1.67 M residues take about 22 s. No gemmi or biotite needed (neither is installed)**
  - evidence: parse s 0.473, residues 36223, atoms 284846, atoms/res 7.86
  - source: measured here
  - confidence: high
- **Coordinate storage for all 1,668,987 residues: CA only 20.0 MB raw float32, 16.0 MB gzipped, 9.1 MB as int16 hundredths of an angstrom; N/CA/C/O/CB 100.1 / 78.0 / 44.7 MB; all atoms 157.5 / 123.1 / 70.7 MB**
  - evidence: CA MB all: raw 20.03 gz 15.96 int 0.01A gz 9.08; backbone5 100.14 / 78.05 / 44.74; all 157.49 / 123.12 / 70.66
  - source: measured here (measured on 36,223 residues and scaled by residue count)
  - confidence: high
- **pLDDT must be carried as a per-residue mask: 16.6 % of sampled residues are below 50 and 21.3 % below 70, while 57.8 % are at or above 90. Per-protein means run from 66.4 (5th percentile) to 95.9 (95th), median 87.1; PAH is 88.68, matching the API**
  - evidence: residue <50 0.166, <70 0.213, >=90 0.578; per-protein percentiles [66.40, 78.36, 87.06, 92.16, 95.88]; PAH 88.6775
  - source: measured here
  - confidence: high
- **CB is absent for 6.8-7.8 % of residues (glycine); N, CA, C and O are never missing in the sampled models, so only CB needs a mask**
  - evidence: CB nan share 0.0676 (60-protein sample), 0.0784 (20-protein sample); other nan 0
  - source: measured here
  - confidence: high
- **A 10 angstrom CA graph gives 15.4-15.7 directed edges per residue, so the whole protein layer is about 26 M edges - comparable to the metabolic layer and affordable**
  - evidence: edges/res 15.75 (60 proteins), mean deg 15.43 (20 proteins); extrapolated edges 26.3 M; PAH 452 nodes, 7,726 edges, 902 of them sequence neighbours
  - source: measured here
  - confidence: high
- **1,736 of the 2,851 proteins have at least one experimental PDB entry: 25,215 links over 22,708 distinct entries, median 5 per protein. PDBe SIFTS best_structures ranks candidates by coverage then resolution and is one GET per accession**
  - evidence: with pdb 1736, links 25215, median among having 5.0, distinct pdb 22708; https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P00439 returns 32 ranked chains
  - source: measured here
  - confidence: high
- **SIFTS coverage is about the UniProt range, not the observed residues, so the top hit can be misleading. For PAH the best_structures top hit is 6hpo (1.67 A, coverage 1.0) but PDBe polymer_coverage shows only residues 117-426 observed and the assembly is a monomer**
  - evidence: best_structures: {'pdb_id':'6hpo','resolution':1.67,'unp_start':1,'unp_end':452,'coverage':1.0}; observed A [(117, 426)]; asm 1 monomeric, 'Monomer', C1
  - source: measured here, https://www.ebi.ac.uk/pdbe/api/pdb/entry/polymer_coverage/6hpo
  - confidence: high
- **For the PAH tetramer take 6N1K (resting state, 3.057 A, Fe bound, D2 homo-4-mer, asymmetric unit already the full tetramer) and 6HYC (BH4-bound inhibited state, 3.18 A, D2 homo-4-mer, 68 H4B atoms)**
  - evidence: 6n1k 'Full-length human phenylalanine hydroxylase (PAH) in the resting state', assemblies 1, Homo 4-mer D2, ligands ['FE'], observed A (20-445); 6hyc '... in complex with the cofactor and negative regulator tetrahydrobiopterin', Homo 4-mer D2, het {'H4B': 68}
  - source: measured here, https://data.rcsb.org/rest/v1/core/entry/
  - confidence: high
- **For 6HYC the deposited asymmetric unit is NOT a tetramer: chains A+C and B+D are two halves of two different tetramers (A-B contacts are 0). The assembly file 6HYC-assembly1.cif must be used, which gives A, C, A-2, C-2. 6N1K's asymmetric unit, in contrast, is a complete tetramer**
  - evidence: 6hyc asym interchain CA pairs <10A: (A,B) 0, (A,C) 274, (A,D) 0, (C,D) 103; 6hyc-assembly1: (A,C) 274, (A-2,C-2) 274, (A,A-2) 72, (C,C-2) 98; 6n1k: (A,B) 293, (C,D) 286, (A,C) 74, (A,D) 0
  - source: measured here, https://files.rcsb.org/download/
  - confidence: high
- **The AlphaFold PAH model is reliable for the catalytic domain and loose for the regulatory domain, which is exactly the part that moves on activation: CA RMSD against 6N1K chains is 0.39-0.48 A over residues 143-410 but 1.70-1.94 A over the ACT domain 33-111, and 1.5-1.9 A over the whole chain**
  - evidence: 6n1k chain A: RMSD AF all 1.66, catalytic 0.48, regulatory 1.81; chain C 1.94 / 0.42 / 1.94; 6hyc chains 1.35-1.44 / 0.51-0.60 / 1.65-1.82
  - source: measured here (Kabsch superposition written for this test)
  - confidence: high
- **UniProt's own binding-site annotation for PAH points at the iron: residues 285, 290 and 330 (His285, His290, Glu330 in 6N1K numbering, which I verified against the deposited residue names). These are the natural residue-level labels for the PKU defect**
  - evidence: [('Domain',36,114,'ACT'), ('Binding site',285,285,'Fe cation'), ('Binding site',290,290,'Fe cation'), ('Binding site',330,330,'Fe cation')]; check numbering 285,290,330: HIS HIS GLU
  - source: measured here
  - confidence: high
- **The ProtT5 per-protein embeddings for the human proteome are 49.7 MB, 20,649 datasets of 1024 float16, released with UniProt 2026_04, CC BY 4.0, and cover 2,846 of our 2,852 accessions. The 6 missing are the 3 TrEMBL entries, the deleted Q3LFD5, O96033 and P0DPB5**
  - evidence: MB 49.689, s 50; 20649 datasets, shape (1024,), float16; covered 2846 of 2852; missing ['A0A087WZU1','Q3LFD5','O96033','A0A087X009','A0A6Q8PGB0','P0DPB5']; README: 'Creative Commons Attribution 4.0 International (CC BY 4.0)'
  - source: measured here, https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/embeddings/
  - confidence: high
- **The per-protein vector is exactly the mean of the per-residue vectors, so it costs nothing to recompute from per-residue data and the two are consistent**
  - evidence: max|mean(residues) - per_protein| = 6.04e-05 for P00439, against a maximum absolute component of 0.157
  - source: measured here
  - confidence: high
- **Per-residue ProtT5 is NOT under knowledgebase/embeddings (404) but at ftp.ebi.ac.uk/pub/contrib/UniProt/embeddings/current_release/UP000005640_9606/per-residue.h5, 23,339,871,760 bytes (23.3 GB, dated 2026-10-01). It can be read remotely without downloading it: the datasets are contiguous and uncompressed, so h5py over HTTP Range requests pulled P00439 (452, 1024) float16 in 16 requests and 12.9 s**
  - evidence: per-residue bytes 23339871760; P00439 (452, 1024) float16, chunks None, compression None, storage 925696, requests 16, 12.9 s; P09417 (244,1024), 24 requests
  - source: measured here (RangeFile class written for this test)
  - confidence: high
- **Per-residue embeddings for our proteins alone would be 3.42 GB (1,668,987 residues x 1024 x 2 bytes), 15 % of the 23.3 GB file**
  - evidence: 1668987 * 1024 * 2 = 3.418e9 bytes; file 2.334e10 bytes
  - source: measured here (arithmetic on measured counts)
  - confidence: high
- **HPA v26 consensus covers almost all of Human-GEM: of the 2,859 genes only ENSG00000161133 (USP41P) and ENSG00000180389 (ATP5F1EP2) are absent and 6 more are partly missing (0.11 % of cells). The full 2,859 x 51 float32 matrix is 583 KB and all three tables load from the local zips in 1.8 s**
  - evidence: rna_tissue_consensus (1026292, 4), 20162 genes, 51 tissues; absent genes 2; partial nan 6; nan cells 0.00111; 583236 bytes; 1.79 s
  - source: measured here, ~/data/pku_infant_wbm/raw/HPA_v26/rna_tissue_consensus.tsv.zip
  - confidence: high
- **In liver 2,353 of the 2,859 genes reach nTPM >= 1 and 226 are exactly zero, so HPA can gate the liver instance. PAH's liver nTPM is 1,316.7, its highest tissue by a factor of 2.8 over kidney**
  - evidence: liver>=1 2353, zero 226, max 198523.8; ENSG00000171759: {'liver': 1316.7, 'kidney': 463.6, 'gallbladder': 74.5, 'pancreas': 8.2}
  - source: measured here
  - confidence: high
- **Turnover numbers are not worth a download now. The free, already-fetched source is UniProt's own kinetics comment: 1,048 of 2,851 proteins (36.8 %) carry structured Km / Vmax / kcat entries with PubMed evidence, under CC BY 4.0. BRENDA is CC BY 4.0 (release 2026.1, 71.6 MB text or 79.4 MB JSON) and 1,658 proteins have a BRENDA xref, but the values are per EC and per organism, not per human isoenzyme**
  - evidence: BIOPHYSICOCHEMICAL PROPERTIES 1048; BRENDA xref 1658, SABIO-RK xref 714; brenda-enzymes.org/download.php: 'All copyrightable parts of BRENDA are licensed under Creative Commons Attribution License 4.0 (CC BY 4.0)', 'Release 2026.1 (March 2026)'; PAH kinetics: Vmax 3500 nmol/min/mg towards L-phenylalanine with PubMed 18460651
  - source: measured here, https://www.brenda-enzymes.org/download.php
  - confidence: high
- **ecHumanGEM exists in SysBioChalmers/ecModels (directories model/ and scripts/) and the repository is CC BY 4.0, but I could not list or fetch its model files: the GitHub API hit its rate limit and the guessed raw path 404s**
  - evidence: tree listing shows only '"path":"ecHumanGEM/model"' and '"path":"ecHumanGEM/scripts"'; LICENSE.md begins 'creative commons / Attribution 4.0 International'; raw .../ecHumanGEM/model/ecHumanGEM.yml -> HTTP 404; api.github.com -> 'rate limit exceeded'
  - source: measured here, https://github.com/SysBioChalmers/ecModels
  - confidence: medium
- **DLKcat has no licence file in its repository, so its predicted kcats cannot be redistributed with a clear licence**
  - evidence: https://raw.githubusercontent.com/SysBioChalmers/DLKcat/master/LICENSE -> HTTP Error 404: Not Found (README fetched fine from the same branch)
  - source: measured here
  - confidence: medium
- **The protein table is small enough to keep entirely in Parquet: 20 rows with all 48 columns including full sequences and the feature JSON came to 111,547 bytes, about 15.9 MB for all 2,851**
  - evidence: parquet bytes 111547 for 20 rows -> all 2851: 15.9 MB
  - source: measured here
  - confidence: medium
- **proteins() and protein_graph(i) work: 20 proteins (3 named plus 17 random) took 55.3 s including the embedding file, produced a 20 x 48 table and 11,191 residues, and 19 graphs batched correctly through torch_geometric DataLoader. The ragged arrays survive torch.save / torch.load with weights_only=True**
  - evidence: proteins() s 55.3; (20, 48); res_xyz (11191, 5, 3); emb (20, 1024) float16, 20 covered; PAH graph Data(edge_index=[2, 7726], pos=[452, 3], ...); DataBatch num_graphs 4; torch round trip {'res_xyz': (11191, 5, 3), 'res_ptr': (21,)}
  - source: measured here
  - confidence: high
- **edge_index from a distance cutoff is not symmetric in the eyes of PyG's is_undirected() because NaN handling and float ties make cdist comparisons asymmetric at the boundary; the graphs report undirected False and must be symmetrised explicitly (to_undirected) if the model assumes it**
  - evidence: undirected False for PAH and for all 19 sample graphs, although the construction is a symmetric distance test
  - source: measured here
  - confidence: medium

### Downloads

- **uniprot_entries_2851**
  - url: https://rest.uniprot.org/uniprotkb/accessions?accessions=<100 per call>&format=json
  - version: release 2026_04 (04-November-2026)
  - size: 31.1 MB on the wire with gzip, 181 MB of JSON, 31.8 MB if stored gzipped; 34 s with 3 workers
  - licence: CC BY 4.0
  - needed: yes
- **alphafold_cif_v6**
  - url: https://alphafold.ebi.ac.uk/files/AF-<ACC>-F1-model_v6.cif
  - version: AlphaFold DB v6 (2025-08-24 files, UniProt 2025_03)
  - size: about 2812 files, 337 MB on the wire, 1.6 GB raw; 18 min with 4 threads
  - licence: CC BY 4.0 (stated in _pdbx_data_usage of every file)
  - needed: yes
- **alphafold_bulk_human**
  - url: https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/UP000005640_9606_HUMAN_v6.tar
  - version: v6
  - size: 4.8 GB
  - licence: CC BY 4.0
  - needed: no
- **prott5_per_protein_human**
  - url: https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/embeddings/UP000005640_9606/per-protein.h5
  - version: UniProt 2026_04 (file dated 2026-11-04)
  - size: 49,688,080 bytes; 50 s
  - licence: CC BY 4.0
  - needed: optional
- **prott5_per_residue_human**
  - url: https://ftp.ebi.ac.uk/pub/contrib/UniProt/embeddings/current_release/UP000005640_9606/per-residue.h5
  - version: file dated 2026-10-01
  - size: 23,339,871,760 bytes whole; 3.42 GB for our 2,852 accessions if read by range
  - licence: CC BY 4.0
  - needed: no
- **pdbe_best_structures**
  - url: https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/<ACC> and /pdbe/api/pdb/entry/polymer_coverage/<PDB>
  - version: live API (SIFTS)
  - size: 1,736 small JSON calls; about 10 kB each
  - licence: EMBL-EBI terms of use, CC0 for PDB data
  - needed: optional
- **pah_reference_structures**
  - url: https://files.rcsb.org/download/6N1K.cif and https://files.rcsb.org/download/6HYC-ASSEMBLY1.cif
  - version: PDB entries released 2019-05-22 and 2019-06-05
  - size: 27,125 and 13,920 atom rows; under 4 MB together
  - licence: CC0 (PDB)
  - needed: yes
- **brenda_download**
  - url: https://www.brenda-enzymes.org/download.php
  - version: release 2026.1 (March 2026)
  - size: 71.59 MB text, 79.35 MB JSON (gzipped tar)
  - licence: CC BY 4.0, acceptance checkbox required
  - needed: no
- **echumangem**
  - url: https://github.com/SysBioChalmers/ecModels (ecHumanGEM/model)
  - version: not determined; the API was rate-limited
  - size: unknown
  - licence: CC BY 4.0 (repository LICENSE.md)
  - needed: no
- **hpa_v26_consensus**
  - url: already local at ~/data/pku_infant_wbm/raw/HPA_v26/rna_tissue_consensus.tsv.zip
  - version: HPA v26, file dated 2026-11-10
  - size: 5,293,680 bytes; loads in 1.8 s
  - licence: CC BY-SA 3.0 (stated by HPA; not re-verified this session)
  - needed: yes

### Recommendation

Make the protein node table 2,852 rows, not 2,850: split geneUniProtID on ';' and order by first appearance. Keep the row for the deleted Q3LFD5 with a `served` flag of false and no attributes, so indices stay stable. (gene, encodes, protein) becomes 2,864 edges and is many-to-many; flag the 13 genes that share 4 accessions.

Fetch everything through two pinned calls: 30 UniProt batch requests (34 s, 31 MB) and ~2,812 AlphaFold v6 CIF files (18 min, 337 MB). Do not take the 4.8 GB bulk tar. Record the release in the graph: uniprot 2026_04, alphafold v6, human_gem 142eb12c.

Store text and ids in one Parquet table (~16 MB) and numbers as tensors: res_xyz as int16 hundredths of an angstrom with N/CA/C/O/CB (45 MB gzipped), res_plddt float32, res_aa uint8, all indexed by a CSR res_ptr. Always carry the CB mask (glycine) and the pLDDT array; 21 % of residues are below 70 and must not be trusted as geometry.

Take ProtT5 per-protein (49.7 MB, CC BY 4.0, 2,846 of 2,852 covered) as the protein feature. Skip per-residue embeddings for now: the code to read them by HTTP range works and is in the library, so they can be added later for 3.42 GB.

Kinetics: ship only UniProt's own structured kinetics (1,048 proteins, CC BY 4.0) plus BRENDA and SABIO-RK ids as pointers. No kcat numbers and no DLKcat in this pass.

Expression comes from the local HPA v26 zip (2,857 of 2,859 genes, 583 kB).

For PAH add two reference structures as a named extra: 6N1K (resting tetramer) and 6HYC-ASSEMBLY1 (BH4-bound). Use the assembly file for 6HYC; its asymmetric unit is two half-tetramers.

### Not checked

The ESM-2 and ESM C licences were not verified this session; treat them as unknown until read. The ecHumanGEM model files could not be listed (GitHub API rate limit; the guessed raw path 404s), so its kcat coverage is unmeasured. SABIO-RK's terms-of-use page returned empty HTML (JavaScript only), so its licence is unverified. DLKcat has no LICENSE file, which I take as unclear rather than permissive. The HPA CC BY-SA 3.0 licence is from the project's own statement, not re-read today.

The AlphaFold download extrapolation (337 MB, 18 min) comes from 60 files measured at 4 threads; the full run may differ with rate limiting, which I did not probe. I checked only 9 of the long or unusual accessions against the prediction API, so the count of canonical models (about 2,812) may be off by a few; the plan should count them at fetch time. I did not verify whether the AlphaFoldDB cross reference ever points at a multi-fragment (F2, F3) model for our set.

The per-residue HDF5 range reader segfaulted at interpreter exit after printing correct results, which I believe is h5py closing a custom Python file object; the reads themselves were correct. It needs a context-manager fix before unattended use.

The protein graphs report is_undirected() false despite a symmetric cutoff; I did not isolate the cause (likely float ties at the boundary). I measured 20- and 60-protein samples only; no full-set structure pass was run.

## flux

### Summary

The flux graph works in PyTorch Geometric. I sampled 12 real runs (6 virtual people, healthy and PKU, 2,560 draws each) and removed the loops. From the graph's edge lists, S v = 0 holds to 5e-11 in float64 and 4e-7 in float32.

The agreed design needs one addition: a "constraint" node type with 4 nodes. Four rows of the refined matrix are totals, not molecules.

Both views work. The draw view gives about 24,000 to 32,000 graphs per second, because every draw shares one topology.

Healthy against PKU is trivial. The PAH flux alone gives 100 % accuracy. Without inputs and strongly coupled reactions, accuracy is 95 % when draws are split at random but only 62 % on unseen people. The dataset must therefore ship with a split by person.

A small network learned to fill in hidden fluxes on people it had not seen, reaching 63 to 81 % skill over the training mean. With shuffled edges its skill was zero, so it does use the graph. It did not beat least squares with S v = 0. Network plus balance only ties with that baseline.

All 59 planned runs need 12.8 GB if only the 5,307 reactions that ever carry flux are stored, against 30.7 GB for all rows.

### Findings

- **The graph needs a node type 'constraint' (4 nodes) and an edge type (reaction, enters, constraint)**
  - evidence: The refined S is 8,353 x 12,683. Rows 8349-8352 are total amino acid uptake, total ketone output, gluconeogenesis and maintenance ATP. They have 34 coefficients: 30 on existing reactions and 4 on the added LIV_AA, LIV_KB, LIV_GNG and LIV_ATPM columns. They are not molecules and have no compartment or formula.
  - source: measured here
  - confidence: high
- **The 6 added reactions must stay in the graph, otherwise the fluxes do not balance**
  - evidence: Dropping the 6 columns leaves a residual of 0.038 mmol/gDW/h. LIV_PYGL (glycogen phosphorylase) and LIV_VTAG (VLDL triacylglycerol) touch real metabolites.
  - source: measured here
  - confidence: high
- **Reaction columns match model.rxns exactly, but the TSV annotation files are in another order**
  - evidence: The first 12,677 ids and all metabolite names equal those of Human-GEM.mat, and no coefficient differs. reactions.tsv starts MAR01371, MAR03905 while the model starts MAR00001, MAR00002. metabolites.tsv also has a different order. The sets of ids are equal, so join by id, never by position.
  - source: measured here on commit 142eb12c
  - confidence: high
- **All 12 loop-free runs balance from the edge lists**
  - evidence: max |S v| 3.2e-11 to 5.0e-11 in float64; worst 4.0e-7 in float32 on active rows (max gross turnover about 10). Bound violation at most 1.2e-11. Loop removal succeeded for 100 % of draws.
  - source: measured here
  - confidence: high
- **float16 is not acceptable as the stored flux**
  - evidence: max |S v| about 3e-3 in float16, about 10^4 times worse than float32; 0.8 to 3 % of non-zero values become 0. float16 of asinh-scaled values is no better (2.4e-3 to 2.9e-3).
  - source: measured here
  - confidence: high
- **Fewer than half of the reactions ever carry flux**
  - evidence: 5,173 to 5,222 rows are non-zero per run and 5,307 in the union of 12 runs. About 4,960 reactions per run have sd above 1e-9, and about 260 change direction (3 runs inspected). The 1,838 loop reactions are the same set in all 12 runs.
  - source: measured here
  - confidence: high
- **The active set must be computed from every draw of every run**
  - evidence: A mask built from every second draw missed a row that carries flux only in skipped draws, and the residual rose from 3e-11 to 7.6e-6. With all draws the problem disappears.
  - source: measured here
  - confidence: high
- **Draws before loop removal only differ in the 1,838 loop reactions**
  - evidence: All other rows are unchanged. Before removal the loop reactions reach 1,000 and the gross flux is about 42,000 to 49,000 times larger (3 runs).
  - source: measured here
  - confidence: high
- **Storage of 59 planned runs of 10,240 draws**
  - evidence: All rows: 30.7 GB float32, 15.3 GB float16. Active rows: 0.217 GB per run, 12.8 GB float32, 6.4 GB float16. Byte shuffle + zstd: 9.7 GB as draws x reactions, 6.2 GB as reactions x draws. The loop rows of the uniform draws add 4.4 GB (0.075 GB per run).
  - source: measured on 2,560 draws and scaled by 4 x 59 runs (9 + 40 + 2 + 8)
  - confidence: high
- **Store draws x reactions, uncompressed, one file per run**
  - evidence: Reading one draw takes 7 us as draws x reactions and 250 us as reactions x draws. A 217 MB torch file opens in 1 ms with mmap and weights_only=True and gives 131,000 draws/s; a random batch of 64 takes 0.3 ms. A compressed block of 64 draws costs 2.1 ms per random draw. All of this was read from memory, not from a cold disk.
  - source: measured here
  - confidence: high
- **The draw view is fast because the topology is shared**
  - evidence: 24,000 to 32,000 items/s, 5,600 items/s with flux on edges. Ordinary PyG batching: 9, 16 and 32 ms for 16, 32 and 64 draws. Cached batch in the final code: 0.3, 0.5 and 0.9 ms. Batch of 64 holds 97 MB as a disjoint union and 4.5 MB as one topology plus fluxes.
  - source: measured here, 2 threads
  - confidence: high
- **On the GPU the shared topology saves time but hardly any training memory**
  - evidence: 4 layers, 32 channels, forward and backward on the full graph. B 16 / 32 / 64: static 54 / 107 / 212 ms and 0.70 / 1.39 / 2.75 GB; disjoint union 66 / 131 / 261 ms and 0.73 / 1.44 / 2.86 GB.
  - source: measured on an RTX 3060
  - confidence: high
- **Nine reactions have windows that depend on the condition in all 20 virtual people**
  - evidence: MAR08539 (PAH), MAR06725 (Phe transamination), MAR09043 (Phe exchange), MAR09064 (Tyr exchange), MAR09391, MAR10439, MAR10440, MAR11438, MAR11440 (phenylacetylglutamine, phenylacetate, phenyllactate, phenylpyruvate, 2-hydroxyphenylacetate exchange). PAH, transamination and Tyr exchange windows do not overlap within any of the 19 people checked.
  - source: measured here (person22 bounds)
  - confidence: high
- **Six more windows shift in some people through reconciliation, and 28 reactions are inputs in total**
  - evidence: MAR09033, MAR09034, MAR09048, MAR09049, LIV_AA and LIV_GNG differ between conditions in 1 to 9 of 19 people. Counting windows that differ between people gives 28 input reactions. For the average person 10 reactions differ across healthy, mild and PKU, all inside the 28.
  - source: measured here
  - confidence: high
- **16 further reactions are almost fully determined by the nine inputs**
  - evidence: R2 of at least 0.9 on the nine inputs in both the 200-draw and the final run: Phe and Tyr transport, HPD, HGD, GSTZ1, FAH steps, 4a-hydroxytetrahydrobiopterin dehydratase, phenylpyruvate, phenyllactate and phenylacetate routes. At R2 0.5 the count was 29 or 34 depending on the draws, so 0.9 is the stable threshold.
  - source: measured here
  - confidence: medium
- **Healthy against PKU is trivial with inputs and still leaks without them**
  - evidence: Ridge classifier, accuracy by draw / by person. All reactions 1.000 / 1.000; PAH alone 1.000 / 1.000; without the nine 1.000 / 0.992; without all 28 inputs 1.000 / 0.993; also without coupled R2>=0.9 0.995 / 0.735; R2>=0.5 0.953 / 0.616; R2>=0.1 0.735 / 0.547.
  - source: measured here, 6 people, 200 draws per run, leave one person out
  - confidence: high
- **A split by draw also lets a model recognise the person**
  - evidence: Which of the 6 people a draw comes from is predicted with accuracy 1.000 (chance 0.167) for every feature set except PAH alone (0.155).
  - source: measured here
  - confidence: high
- **asinh with a scale per reaction is the best of the scalings tested**
  - evidence: Share of variance held by the top 10 reactions: raw 0.70, one asinh scale of 1e-3 0.17, asinh per reaction 0.02. Spread of per-reaction sd (p99/p1): 4e5, 3e4 and 28. Inverse error 4e-16.
  - source: measured here, fitted on 5 people, applied to the sixth
  - confidence: high
- **The scaler needs an sd floor and clipping**
  - evidence: Some loop reactions, such as MAR05934 and MAR05330, are always zero in the sampled training draws and active in a held-out person. The largest scaled value was about 8,400 with an sd floor of 1e-3 and 165 to 170 with 0.05. 41 to 62 reactions exceed 10, but at most 0.06 % of entries.
  - source: measured here
  - confidence: high
- **A small heterogeneous network learns on the graph, but does not clearly beat least squares**
  - evidence: 50 % of fluxes hidden, 45 s training, about 248,000 parameters, about 0.8 GB in training. Mean squared error on held-out person 6: training mean 1.259, least squares from the mean 0.183, network 0.471, network + balance 0.174. Person 4: 0.775, 0.040, 0.145, 0.035. Person 2 (seed 1): 1.036, 0.132, 0.291, 0.132.
  - source: measured here
  - confidence: high
- **The network uses the topology**
  - evidence: Same network with shuffled edges, held-out person 6: MSE 1.266 against 1.264 for the training mean (skill -0.001), compared with skill 0.626 with the real edges. One seed.
  - source: measured here
  - confidence: medium
- **Mass balance alone solves most of the 50 % task, so a harder task is needed**
  - evidence: With 50 % hidden, 70 % of hidden fluxes are fixed by S v = 0. With 90 % hidden, 25 % are fixed, and skill over the mean is 0.166 for the network, 0.283 for least squares and 0.282 for network + balance.
  - source: measured here, held-out person 6
  - confidence: high

### Recommendation

1. Add node type `constraint` (4) with edge (reaction, enters, constraint). Keep the 6 added reactions. Join every annotation by id.

2. Store fluxes raw, float32, in mmol/gDW/h, as draws x active reactions, uncompressed, one torch file per run (0.22 GB; 12.8 GB for 59 runs). One file per variant would only make partial loading and re-running harder. This changes the agreed layout (reactions x draws); the distribution view transposes on load. Compute the active set from all draws of all runs.

3. Keep the uniform draws only for the 1,838 loop reactions, in optional files (4.4 GB).

4. Publish a light version too: summaries per run (1.8 MB with topology) and about 1,000 draws per run (about 1.3 GB by arithmetic).

5. Ship both views, the EdgeFlux transform and the fast loaders. Do not store edge fluxes or scaled fluxes. Store the scale vectors, fitted on training people only, with an sd floor of 0.05, and clip at 10.

6. Ship a fixed split by person, for example 14/3/3 of the 20 people, with all runs of a person on one side and the average person only in training. Also provide leave-one-person-out folds. State that draws are not independent people: n is 20.

7. Ship `is_input`, `input_condition_share` and `coupled_r2`. Do not offer healthy against PKU as a benchmark without this warning.

8. Suggested benchmark: fill in fluxes with 90 % hidden, always reported next to least squares with S v = 0 and a shuffled-edge control.

9. Release tests: S v from the edge lists below 1e-6 in float32, reload with weights_only=True, no person in two splits.

### Not checked

- Only 6 of the 20 virtual people were sampled, with 2,560 draws instead of 10,240. The average person, the mild condition, HepG2 and the sensitivity variants were not sampled. The active set (5,307) and the sizes will grow a little with more runs.
- A few reactions had R-hat slightly above 1.01 (maximum 1.015 in the four runs whose log I read) at this short length.
- The leakage figures rest on 6 people and one linear classifier. A stronger model could find more signal.
- `coupled_r2` is a linear statistic from draws, not a structural proof of coupling. The count at 0.5 moved between 29 and 34.
- The network was not tuned and ran for 45 s, mostly with one seed. The shuffled-edge control and the 90 % task were run once each, on person 6. The network used learned embeddings and flux only, with none of the chemical, protein or 3D attributes, and it left out compound, gene, protein and enzyme nodes.
- In the smoke test, hidden reactions could include inputs. This does not affect the comparison between methods.
- Reading speeds come from memory, not from a cold disk. safetensors, zarr and DGL were not tested because they are not installed.
- The final AsinhScale (sd floor 0.05) was tested separately from the rest of the final code.
- The Human-GEM licence was not checked here.
- For some minutes my two samplers and one analysis ran together, one process above the limit of two. All my processes are stopped and I wrote no project files.

## descriptions

### Summary

I tested describe() on the full release. It returns text tables for compounds, reactions, genes, GO terms and diseases.

Real prose comes from ChEBI (definitions for 1,892 of 4,096 compounds), ENZYME (comments for 4,646 of 12,677 reactions), NCBI Gene (summaries for 2,856 of 2,859 genes), GO, Orphadata and Reactome (196 reactions only). Rhea, MetaNetX, PubChem titles and ClinGen give only names, equations or labels. 4,485 reactions have no text or enzyme name from these sources.

The identifiers are in good shape. All ChEBI ids resolve (11 of 2,148 are secondary), all PubChem ids exist, and 1 Rhea id, 1 EC number and 12 Reactome ids are missing. 193 of 3,538 MetaNetX chemical ids are replaced. Cross references add 492 ChEBI and 266 MetaNetX ids, each checked against the formula.

About half of the ChEBI ids describe a molecule with a different charge from the model's. Charge must therefore come from Human-GEM, never from ChEBI.

Most sources are CC BY 4.0 or CC0 and can enter a public bundle with attribution. HMDB, KEGG, BiGG, Recon3D/VMH, TCDB and OMIM should appear only as identifiers. HMDB and OMIM refused automated access, so I did not read their own terms.

### Findings

- **ChEBI gives real definitions and roles. With filled identifiers, 1,892 of 4,096 compounds have a definition and 1,627 have roles.**
  - evidence: Using only the release's ids: 2,200 compounds with an id, 1,546 definitions (median 119 characters), 1,343 with roles, 357 distinct roles. After filling: 2,692 with an id; 1,768 definitions of the entity itself and 124 borrowed from its conjugate acid or base; 1,452 + 175 roles. All 2,692 also have parent classes.
  - source: measured here; ChEBI release 258, https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/
  - confidence: high
- **The release's ChEBI ids are valid, but about half point to another protonation state.**
  - evidence: 2,148 distinct ids: 2,137 primary, 11 secondary, 0 missing; 237 primary ids have status SUBMITTED (not yet checked). First id against the YAML: same non-hydrogen formula 1,970, different 13; same charge in only 1,056 of 1,983.
  - source: measured here
  - confidence: high
- **Cross references can fill missing ChEBI and MetaNetX ids with a formula check.**
  - evidence: ChEBI missing in 1,896 compounds; 492 filled when the non-hydrogen formula had to match (448 via MetaNetX, 22 LIPID MAPS, 15 HMDB, 7 KEGG). MetaNetX missing in 514; 266 filled (174 BiGG, 89 VMH/Recon3D, 3 others). Without the check, MetaNetX offered ChEBI candidates for 536.
  - source: measured here; https://rdf.metanetx.org/sparql
  - confidence: high
- **VMH/Recon3D names are the weakest route to MetaNetX and should be used last.**
  - evidence: Where the release already has a MetaNetX id, agreement was 1,973 of 3,478 via VMH, against 2,359 of 2,757 BiGG, 1,619 of 1,768 KEGG, 1,611 of 1,709 HMDB, 786 of 849 LIPID MAPS.
  - source: measured here
  - confidence: high
- **MetaNetX chemical ids are partly outdated; reaction ids are current.**
  - evidence: Chemicals: 3,345 of 3,538 distinct ids current, 193 replaced, 189 of them split into more than one new id. Reactions: 6,235 of 6,235 current. Non-hydrogen formula agrees with the release for 2,738 compounds and differs for 27.
  - source: measured here; https://rdf.metanetx.org/sparql (the downloadable files state MNXref 4.5, 2025/08/13)
  - confidence: high
- **All PubChem ids exist and mostly match the release's structures.**
  - evidence: 2,466 of 2,466 CIDs returned an InChIKey. Against the release's InChI, 2,435 of 2,455 agree on the skeleton and 2,218 also on stereochemistry. 2,392 have a title; I found no practical bulk route to descriptions.
  - source: measured here; https://pubchem.ncbi.nlm.nih.gov/rest/pug
  - confidence: high
- **MetaNetX could also fill KEGG, HMDB and LIPID MAPS ids, with few unambiguous HMDB cases.**
  - evidence: KEGG: 57 of 2,230 missing filled (55 with one candidate). HMDB: 225 of 2,373 (20 with one candidate). LIPID MAPS: 100 of 3,185 (94 with one candidate). No formula check was applied to these three.
  - source: measured here
  - confidence: medium
- **Rhea ids are current. Rhea gives curated equations, not descriptions.**
  - evidence: 2,992 of 2,993 distinct ids Approved; RHEA:21904 not found. 2,801 of 2,802 rows with a master id get an equation.
  - source: measured here; https://sparql.rhea-db.org/sparql
  - confidence: high
- **ENZYME gives a name to nearly every reaction with an EC number and a real comment to most.**
  - evidence: 5,448 reactions, 1,119 distinct EC strings (50 partial). 5,444 reactions get a name and 4,646 a comment. The only unmatched string is 2.5.1.M22. No EC of the release is obsolete.
  - source: measured here; https://ftp.uniprot.org/pub/databases/uniprot/current_release/rdf/enzyme.rdf.xz
  - confidence: high
- **Reactome gives excellent prose but covers very few reactions.**
  - evidence: 203 distinct ids: 191 found, 12 missing (11 in the range R-HSA-193709 to 193787, plus R-HSA-196086). 196 reactions get a summation. One id carries a version suffix (R-HSA-2161692.2) that must be removed. Reactome version 99.
  - source: measured here; https://reactome.org/ContentService
  - confidence: high
- **Many reactions have no text of their own.**
  - evidence: Prose of their own: 4,941 of 12,677. With the summary of a catalysing gene: 7,772. With enzyme names or Rhea equations as well: 8,192. Nothing: 4,485.
  - source: measured here
  - confidence: high
- **NCBI Gene gives real gene descriptions for almost all genes, but part of the text comes from OMIM.**
  - evidence: 2,856 of 2,859 genes, median 457 characters. RefSeq 2,230, Alliance of Genome Resources 463, OMIM 163. 2,693 remain after dropping OMIM.
  - source: measured here; https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_summary.gz
  - confidence: high
- **Gene Ontology covers nearly every gene, with definitions for all terms used.**
  - evidence: 51,457 gene-term pairs, 2,856 genes, 9,102 terms, all with name and definition; 2,763 genes have at least one term with experimental evidence. Annotations dated 2026-05-21.
  - source: measured here; https://current.geneontology.org/annotations/goa_human.gaf.gz
  - confidence: high
- **Orphadata and ClinGen together link 1,201 genes to a disease.**
  - evidence: Orphadata: 1,915 rows, 1,102 genes, 1,412 disorders; 1,059 genes with a 'Disease-causing' relation (this count includes 45 rows of somatic mutations). ClinGen: 988 rows, 834 genes, 698 at Moderate or above. Union of causing and Moderate+: 1,100 genes. Orphadata definitions reach 1,598 rows.
  - source: measured here; https://www.orphadata.com/data/xml/en_product6.xml and en_product1.xml; https://search.clinicalgenome.org/kb/gene-validity/download
  - confidence: high
- **Disease links need filtering: ClinGen includes negative results, and Orphadata alone does not link PAH to plain phenylketonuria.**
  - evidence: 50 ClinGen rows are Refuted, Disputed or No Known Disease Relationship. For PAH, Orphadata lists maternal, BH4-responsive and BH4-unresponsive forms; the plain PKU link (MONDO:0009861, Definitive) comes from ClinGen.
  - source: measured here
  - confidence: high
- **Human-GEM: CC BY 4.0. Local yes, public yes. Attribution: 'Human-GEM 2.2.0, SysBioChalmers, commit 142eb12c, CC BY 4.0'.**
  - evidence: LICENSE.md: 'creative commons # Attribution 4.0 International'
  - source: https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/142eb12c093b8c713967de3b3699e7a6d9196f13/LICENSE.md
  - confidence: high
- **BiGG: non-commercial. Local yes for research; public bundle: identifiers only, as they appear in Human-GEM.**
  - evidence: 'Permission to use, copy, modify and distribute any part of BiGG Models for educational, research and non-profit purposes, without fee ... Those desiring to incorporate BiGG Models into commercial products ... should contact the Technology Transfer'
  - source: http://bigg.ucsd.edu/license
  - confidence: high
- **Recon3D/VMH: no licence statement found on the VMH site. Treat as identifiers only.**
  - evidence: MetaNetX lists 'ReconX metabolites and reactions ... LICENSE: GPL-3.0 License (https://github.com/opencobra/ctf/blob/main/LICENSE)'. The VMH front page carries no licence text.
  - source: https://www.metanetx.org/cgi-bin/mnxget/mnxref/chem_depr.tsv (header); https://www.vmh.life/
  - confidence: medium
- **ChEBI: CC BY 4.0. Local yes, public yes. Attribution must give the URL and the release.**
  - evidence: 'CC Attribution 4.0 International License ... The required attribution should contain the url of the ChEBI resource, and also the release version, e.g.: ChEBI data is from http://www.ebi.ac.uk/chebi - the version of ChEBI is 258.'
  - source: https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/README
  - confidence: high
- **PubChem: NCBI sets no restriction, but depositors may hold rights. Local yes; public: CIDs and computed fields only, no depositor text (my judgement).**
  - evidence: 'NCBI itself places no restrictions on the use or distribution of the data contained therein ... some submitters of the original data ... may claim patent, copyright, or other intellectual property rights'
  - source: https://www.ncbi.nlm.nih.gov~/policies/
  - confidence: medium
- **HMDB: commercial reuse needs permission. Identifiers only; do not download the text (the site also refuses automated access).**
  - evidence: 'Use and re-distribution of the data, in whole or in part, for commercial purposes requires explicit permission of the authors and explicit acknowledgment of the source material (HMDB)'. Quoted by MetaNetX; hmdb.ca answered 403.
  - source: https://www.metanetx.org/cgi-bin/mnxget/mnxref/chem_depr.tsv (header, citing hmdb.ca/about)
  - confidence: medium
- **KEGG: identifiers only, locally and in public.**
  - evidence: 'KEGG is not a public database, nor is it a publicly funded database. Non-academic use of KEGG requires a commercial license.'
  - source: https://www.kegg.jp/kegg/legal.html
  - confidence: high
- **LIPID MAPS: CC BY 4.0. Local yes, public yes.**
  - evidence: 'All LIPID MAPS databases are licensed under a Creative Commons Attribution 4.0 International License.'
  - source: https://www.lipidmaps.org/terms-of-use
  - confidence: high
- **MetaNetX: CC BY 4.0, but third-party terms still apply to imported content. Local yes; public: its own ids and mappings, not names or structures that come only from restricted sources.**
  - evidence: 'Except where otherwise noted, the data available from this site are licensed under a Creative Commons Attribution 4.0 International License ... The licensing agreements of those resources are specified in each of the downloadable files'
  - source: https://www.metanetx.org/mnxdoc/mnxref.html
  - confidence: high
- **Rhea: CC BY 4.0. Local yes, public yes.**
  - evidence: 'you are free to copy, distribute, display and make commercial use of the database in all legislations, provided you credit Rhea'
  - source: https://www.rhea-db.org/help/license-disclaimer
  - confidence: high
- **Reactome: CC0 for annotation files, CC BY 4.0 for database dumps and illustrations. Local yes, public yes; credit it as CC BY 4.0 to be safe.**
  - evidence: 'Public Domain (CC0) License apply to all Reactome annotation files ... Attribution 4.0 International (CC BY 4.0) License apply to all software and code ... SQL and Graph Database data dumps, and Pathway I[llustrations]'. The live page needs JavaScript, so this is a 2024 archived copy.
  - source: https://web.archive.org/web/2024id_/https://reactome.org/license
  - confidence: medium
- **ENZYME: CC BY 4.0. Local yes, public yes. Cite Bairoch A., Nucleic Acids Res. 28:304-305 (2000).**
  - evidence: 'Copyrighted by the SIB Swiss Institute of Bioinformatics and distributed under the Creative Commons Attribution (CC BY 4.0) License'. Archived copy; the UniProt RDF folder that supplies the file is also CC BY 4.0.
  - source: https://web.archive.org/web/2025id_/https://enzyme.expasy.org/enzuser.txt; https://ftp.uniprot.org/pub/databases/uniprot/current_release/rdf/README
  - confidence: high
- **UniProt: CC BY 4.0. Local yes, public yes.**
  - evidence: 'We have chosen to apply the Creative Commons Attribution 4.0 International (CC BY 4.0) License to all copyrightable parts of our databases.'
  - source: https://rest.uniprot.org/help/license
  - confidence: high
- **AlphaFold DB: CC BY 4.0, except the AlphaFold Kinome set, which is non-commercial. Local yes; public yes if the Kinome data are left out.**
  - evidence: 'AlphaFold data are available under ... CC BY 4.0, except AlphaFold Kinome data, which are available under the Creative Commons Attribution-NonCommercial 4.0 International license'
  - source: https://alphafold.ebi.ac.uk/
  - confidence: high
- **PDB: CC0. Local yes, public yes; crediting the structure authors is encouraged.**
  - evidence: 'data files contained in the PDB archive are available under the CC0 1.0 Universal (CC0 1.0) Public Domain Dedication'
  - source: https://www.rcsb.org/pages/usage-policy
  - confidence: high
- **Human Protein Atlas: CC BY 4.0 for its own content. Local yes; public yes, after checking external data sets it includes.**
  - evidence: 'licensed under the Creative Commons Attribution 4.0 International License for all copyrightable parts of our database. Data subject to third-party constraints may also be included'
  - source: https://www.proteinatlas.org/about/licence
  - confidence: high
- **eQuilibrator: MIT code, CC BY 4.0 compound database. Computed energies may be stored and published.**
  - evidence: Installed packages equilibrator-api 0.8.1, equilibrator-cache 0.8.1 and equilibrator-cache-data 0.1.0 all state 'License-Expression: MIT'. Zenodo 'Compound Database for eQuilibrator' states cc-by-4.0.
  - source: package metadata in .venv, measured here; https://zenodo.org/api/records/4128543
  - confidence: high
- **Gene Ontology: CC BY 4.0. Local yes, public yes; give the release date.**
  - evidence: 'Gene Ontology Consortium data and data products are licensed under the Creative Commons Attribution 4.0 Unported License'
  - source: https://geneontology.org/docs/go-citation-policy/
  - confidence: high
- **Orphanet (Orphadata Science files): CC BY 4.0. Local yes, public yes; state changes. Other Orphanet content needs written consent. The page also has a section on AI-related use, which I saw only in part.**
  - evidence: 'you are free to copy, distribute, display and make commercial use of this data in all legislations, provided you ... cite the provenance'. The XML files state CC-BY-4.0.
  - source: https://www.orphadata.com/legal-notice/
  - confidence: high
- **ClinGen: CC0. Local yes, public yes; attribution with access date is requested.**
  - evidence: 'available free of restriction under the CC0 1.0 Universal (CC0 1.0) Public Domain Dedication'
  - source: https://clinicalgenome.org/docs/terms-of-use/
  - confidence: high
- **MONDO: CC BY 4.0. Local yes, public yes.**
  - evidence: 'License CC-BY 4.0'
  - source: https://mondo.monarchinitiative.org/
  - confidence: high
- **OMIM: copyrighted under its own agreement. MIM numbers only; no OMIM text, including OMIM summaries passed on by NCBI.**
  - evidence: 'Copyright (c) 1966-2026 Johns Hopkins University. Use of this file adheres to the terms specified at https://omim.org/help/agreement'. The agreement page answered 403, so its terms were not read.
  - source: https://www.omim.org/static/omim/data/mim2gene.txt
  - confidence: medium
- **BRENDA: CC BY 4.0. Local yes, public yes.**
  - evidence: 'The usage of the BRENDA data is licensed under Creative Commons Attribution License CC BY 4.0.'
  - source: https://www.brenda-enzymes.org/copy.php
  - confidence: high
- **ProtT5: use UniProt's ready-made human embeddings (CC BY 4.0). The model itself is under the Academic Free License 3.0.**
  - evidence: UniProt embeddings README applies CC BY 4.0; the human per-protein.h5 is 47 MB. ProtTrans: 'pretrained models are released under the under terms of the Academic Free License v3.0 License'.
  - source: https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/embeddings/README; https://raw.githubusercontent.com/agemagician/ProtTrans/master/README.md
  - confidence: high
- **ESM-2: MIT. Embeddings computed with it may be stored and published.**
  - evidence: Model card 'license: mit'; repository LICENSE 'MIT License Copyright (c) Meta Platforms, Inc.'
  - source: https://huggingface.co/facebook/esm2_t33_650M_UR50D/raw/main/README.md; https://raw.githubusercontent.com/facebookresearch/esm/main/LICENSE
  - confidence: high
- **TCDB: share-alike. Keep transporter class numbers only.**
  - evidence: 'The text of this website is available for modification and reuse under the terms of the Creative Commons Attribution-Sharealike 3.0 Unported License'
  - source: https://www.tcdb.org/
  - confidence: high
- **Croissant 1.1 and Hugging Face fields are known, and the CARD text in the code covers both.**
  - evidence: Croissant requires @context, @type, dct:conformsTo, description, license, name, url, creator, datePublished and distribution. Hugging Face reads YAML with language, license, license_name, license_link, pretty_name, tags, size_categories, source_datasets, task_categories and configs.
  - source: https://docs.mlcommons.org/croissant/docs/croissant-spec-1.1.html; https://raw.githubusercontent.com/huggingface/hub-docs/main/datasetcard.md
  - confidence: high

### Downloads

- **chebi-flat-files**
  - url: https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/ (compounds, secondary_ids, relation, chemical_data, database_accession .tsv.gz)
  - version: ChEBI 258 (2026-12-17)
  - size: about 17 MB
  - licence: CC BY 4.0
  - needed: yes
- **enzyme-rdf**
  - url: https://ftp.uniprot.org/pub/databases/uniprot/current_release/rdf/enzyme.rdf.xz
  - version: UniProt file dated 2026-11-04
  - size: 1.2 MB
  - licence: CC BY 4.0
  - needed: yes
- **go-owl**
  - url: https://ftp.uniprot.org/pub/databases/uniprot/current_release/rdf/go.owl.xz
  - version: UniProt file dated 2026-11-04
  - size: 2.7 MB
  - licence: CC BY 4.0
  - needed: yes
- **goa-human**
  - url: https://current.geneontology.org/annotations/goa_human.gaf.gz
  - version: generated 2026-05-21
  - size: 15.0 MB
  - licence: CC BY 4.0
  - needed: yes
- **ncbi-gene-summary**
  - url: https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_summary.gz
  - version: 2026-12-25 (changes daily)
  - size: 24.3 MB
  - licence: NCBI places no restriction; drop rows with source OMIM for the public version
  - needed: yes
- **orphadata-genes**
  - url: https://www.orphadata.com/data/xml/en_product6.xml
  - version: 1.15 [2026-12-13]
  - size: 36.3 MB (sent compressed)
  - licence: CC BY 4.0
  - needed: yes
- **orphadata-definitions**
  - url: https://www.orphadata.com/data/xml/en_product1.xml
  - version: 1.15 [2026-12-13]
  - size: 74.3 MB (sent compressed)
  - licence: CC BY 4.0
  - needed: yes
- **clingen-validity**
  - url: https://search.clinicalgenome.org/kb/gene-validity/download
  - version: 2026-12-25 (generated on request)
  - size: 1.2 MB
  - licence: CC0 1.0
  - needed: yes
- **rhea-sparql**
  - url: https://sparql.rhea-db.org/sparql
  - version: release not recorded; save the responses
  - size: small (2,993 ids)
  - licence: CC BY 4.0
  - needed: yes
- **metanetx-sparql**
  - url: https://rdf.metanetx.org/sparql
  - version: release of the endpoint not recorded; the downloadable files are MNXref 4.5 (2025/08/13)
  - size: small (batched queries)
  - licence: CC BY 4.0 with third-party terms
  - needed: yes
- **reactome-contentservice**
  - url: https://reactome.org/ContentService/data/query/ids
  - version: Reactome 99
  - size: small (203 ids)
  - licence: CC0 / CC BY 4.0
  - needed: yes
- **mondo**
  - url: https://github.com/monarch-initiative/mondo/releases/latest/download/mondo.obo
  - version: 2026-12-01
  - size: 53.4 MB
  - licence: CC BY 4.0
  - needed: optional
- **prott5-human**
  - url: https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/embeddings/UP000005640_9606/per-protein.h5
  - version: UniProt file dated 2026-11-04
  - size: 47 MB
  - licence: CC BY 4.0
  - needed: optional
- **hmdb**
  - url: https://hmdb.ca/system/downloads/current/hmdb_metabolites.zip
  - version: 5.0 according to MetaNetX
  - size: not measured (403)
  - licence: commercial reuse needs permission
  - needed: no

### Recommendation

1. Add a step that runs describe() and stores its seven tables as Parquet, joined by metsNoComp, rxns and genes. They take under 4 MB in total.

2. Freeze every input. Most URLs always serve the latest version, so save the files and the SPARQL and API answers with date, version and sha256 through scripts/fetch_inputs.py.

3. Keep the release's identifiers unchanged. Put corrected and filled ones in separate columns, with the route used. Accept a filled id only when the non-hydrogen formula matches.

4. Take charge and formula only from Human-GEM. Check any structure obtained through a ChEBI id against the model's charge before use.

5. Build disease labels from Orphadata germline disease-causing links plus ClinGen Moderate or higher. Exclude the 50 negative ClinGen rows.

6. Leave text empty when it is missing, with a mask. For reactions, offer the catalysing genes' summaries as a separate, marked field.

7. Produce two versions from one build, controlled by a per-field licence flag:
- **Local:** everything above, including the 163 OMIM-sourced summaries.
- **Public (CC BY 4.0 plus a LICENSES file):** Human-GEM, ChEBI, Rhea, ENZYME, UniProt, GO, Reactome, LIPID MAPS, MetaNetX ids, Orphadata, ClinGen, PDB, AlphaFold DB without Kinome data, Human Protein Atlas, eQuilibrator results, and ProtT5 or ESM-2 embeddings.
- **Identifier only in both:** KEGG, HMDB, BiGG, Recon3D/VMH, TCDB. OMIM numbers only in the public version.

8. Before publishing, have a person confirm the licence table, especially Recon3D/VMH, PubChem and OMIM.

### Not checked

- **HMDB and OMIM terms:** both sites answered 403 and I did not work around it. The HMDB quote is second-hand, from the MetaNetX file header. The OMIM agreement was not read.
- **Archived licence pages:** the Reactome licence and the ENZYME manual were read as Web Archive copies. The Reactome page itself needs JavaScript.
- **Recon3D/VMH:** I found no licence statement from the owners. GPL-3.0 is what MetaNetX reports for its source repository.
- **PubChem:** its own licence page did not load, so the entry rests on the general NCBI policy.
- **Alliance of Genome Resources:** its licence page did not load. 463 gene summaries come from there; treating them as publishable is my assumption.
- **Orphanet:** the legal notice has a section on AI-related use that I saw only in part. Read it before release.
- **Identifiers as facts:** that identifiers from restricted databases may be published because Human-GEM already does so is my judgement, not legal advice.
- **Not validated against bulk files:** KEGG, HMDB, BiGG, LIPID MAPS, Recon3D, SEED and TCDB ids. MONDO was not measured beyond its use in ClinGen.
- **Release numbers:** I did not record which releases the Rhea and MetaNetX SPARQL endpoints serve. ftp.expasy.org timed out.
- **Filled identifiers:** the formula check cannot separate isomers, so some filled ids may name the wrong isomer. I looked at only eight by eye.
- **Code:** the compound, reaction and gene parts all ran on the full release, but not in one single call. After the compound part ran, only the Orphadata field names changed. The text above is a retyped copy with small tidying, so run it once before relying on it. CARD is a draft and was not validated by the Croissant or Hugging Face tools; its size and task tags are my choice.

## compounds

### Summary

Human-GEM's structures are better than its README suggests. Of 4,096 compounds, 3,312 have a SMILES and all of them parse. Of these, 2,873 match the model formula and charge exactly, 403 are generic (they contain R groups), 28 differ only by protons, 6 have a generic model formula, and 2 differ in other atoms. The tested code repairs 27 of the 28 proton cases and both remaining oddities except one compound. It also moves a proton in 377 molecules, mostly peptides, that were drawn un-ionised.

784 compounds have no structure. Most are glycans, proteins, pools, carrier-bound lipids or drug metabolites. Database identifiers gave usable structures for only about 10. Rebuilding esters from the model's own reactions gave 37, for 46 filled in total.

3D coordinates were computed for 3,353 compounds (81.9 %) in 12.7 minutes with 2 processes. These are computed conformers, not measured structures. 14 of them (metal complexes, iron-sulfur clusters, selenophosphate) are unreliable, and 5 more compounds have a structure but no 3D.

compounds() and compound_graph(i) work, and SchNet runs on a CPU batch. Its default radius graph needs pyg-lib, which is not installed, so I supply a small replacement. All arrays together take about 10 MB.

### Findings

- **The SMILES mostly already carry the model's protonation state**
  - evidence: 3,312 of 4,096 compounds have SMILES, all parsable: 2,873 identical in formula and charge, 403 generic (*), 28 protons only, 6 full structure for an R/X model formula, 2 different. InChI (2,909): 2,872 identical, 29 protons only, 6 R/X, 2 different; no InChI for the 403 generic ones
  - source: measured here
  - confidence: high
- **The protonation fixer (ordered acid and base sites, formula and charge verified) works**
  - evidence: Neutralise and re-ionise test: 2,014 of 2,039 charged reference structures reproduced exactly (98.8 %); references were first passed through the same zwitterion step. After small additions, 27 of the 28 proton-only compounds end with exact formula and charge; malondialdehyde and lepidimoide are fixed by hand
  - source: measured here
  - confidence: high
- **377 structures with correct formula and net charge still show a neutral acid beside a neutral amine**
  - evidence: Mostly di- and tripeptides, for example L-Alanyl-L-Leucine. The code moves the proton; formula and net charge do not change. 48 generic structures are treated the same way. ChEBI gives phenylalanine at pH 7.3 as the zwitterion (CHEBI:58095)
  - source: measured here; https://www.ebi.ac.uk/chebi/backend/api/public/compounds/
  - confidence: high
- **One compound stays unresolved**
  - evidence: MAM03800 oxypurinol-7-riboside: SMILES gives C10H11N4O6+, model says C10H12N4O7 charge 0
  - source: measured here
  - confidence: high
- **What the 784 compounds without SMILES are**
  - evidence: 309 have an R/X/Y or empty formula, 475 a full formula. Name rules give: glycosaminoglycans 236, drug metabolites 130, N-/O-glycans and glycolipids 112, bile acids and steroids 39, cholesterol esters 33, ACP-bound acyls 29, acyl-CoA 27, proteins 23, pools 22, lipoproteins/membranes 17, fibre complexes 14, dolichol-linked 13, glycogen 9, GPI 6, other small molecules 46, other 28. Regex on names, so approximate
  - source: measured here
  - confidence: medium
- **Filling by identifier yields very little**
  - evidence: MetaNetX: 430 ids asked, 33 with SMILES, 9 usable. PubChem: 12 asked, 12 returned, 1 usable. LIPID MAPS: 3 ids, 1 usable. ChEBI: batch of 5 at a time, partly timed out; most answers were dolichols with a repeat unit or fragments. In all, 10 distinct compounds usable. Most MetaNetX ids checked have a name but no structure
  - source: measured here; https://rdf.metanetx.org/sparql
  - confidence: high
- **The model's own reactions fill more than the databases**
  - evidence: 37 compounds rebuilt as acyl group + cholesterol (26), CoA (6), carnitine (4), taurine (1), each unique and matching formula and charge. With MetaNetX (9 more) 46 are filled and 738 stay without structure
  - source: measured here
  - confidence: high
- **3D success on all structures**
  - evidence: 3,358 compounds with structure (3,235 distinct): 3,293 ETKDGv3+MMFF94s, 33 UFF, 14 embedding only, 13 single atoms, 5 none. 99.3 % converged. Specified stereochemistry kept in 3,338, lost in 2 (LTD4, 6-trans-LTB4), not assessed in 18
  - source: measured here
  - confidence: high
- **Cost of the full 3D run**
  - evidence: 764 s wall time with 2 processes on a shared machine, 1,464 CPU s. Per molecule: median 0.04 s, 95 % under 1.23 s, 99 % under 3.53 s, maximum 119 s
  - source: measured here
  - confidence: high
- **3D failures are metal complexes and one protein**
  - evidence: No coordinates: cob(I)alamin, cob(II)alamin, ferri- and ferrocytochrome b5, insulin (405 heavy atoms). Embedding only: other cobalamins, heme, heme o, cytochrome c entries, iron-sulfur clusters, selenophosphate
  - source: measured here
  - confidence: high
- **One conformer is enough as the main geometry; flexible molecules have no single shape**
  - evidence: 40 molecules, 10 conformers each: median RMSD to the best conformer 0.43 A (0-2 rotatable bonds), 1.66 A (6-10), 2.96 A (11-20), 4.64 A (over 20, n=3)
  - source: measured here
  - confidence: medium
- **Gas-phase electrostatics fold charged molecules; dielectric constant 80 reduces this**
  - evidence: 7 molecules with 4 or more charged atoms: radius of gyration of the lowest-energy conformer 4.66 A in gas phase against 5.23 A with dielectric 80. Small sample
  - source: measured here
  - confidence: medium
- **PubChem 3D cannot cover the model**
  - evidence: Published limits: at most 50 non-hydrogen atoms, at most 15 rotatable bonds, only H C N O F Si P S Cl Br I, one covalent unit, fewer than six undefined stereocentres. 995 of our 3,312 structures exceed the size or flexibility limit. Sample of 400 compounds with CID: 74 % have 3D, 0 % beyond the limits, 97 % within them
  - source: https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3269824/fullTextXML and measured here
  - confidence: high
- **Our conformers agree reasonably with PubChem 3D for small molecules**
  - evidence: 40 molecules (median 14, maximum 34 heavy atoms): median heavy-atom RMSD 1.12 A for the first conformer and 0.62 A for the best of 10; maximum 3.72 and 3.41 A. Both are computed, so this is not a check against experiment
  - source: measured here
  - confidence: medium
- **Many structures have undefined stereocentres, so their 3D shows one arbitrary isomer**
  - evidence: 698 of 3,312 structures have an undefined centre that is not phosphorus. RDKit also flags phosphorus in 738, mostly diphosphate esters such as CoA; the final code excludes phosphorus
  - source: measured here
  - confidence: high
- **Structures agree with the model carbon count and the given InChI**
  - evidence: Carbon count: 0 mismatches in 2,949 compounds with full formula. InChIKey: 2,880 of 2,909 equal to the key of metInChI, 2,905 equal ignoring the protonation letter
  - source: measured here
  - confidence: high
- **Some compounds share one structure**
  - evidence: 22 groups (44 compounds) share an InChIKey; 175 groups share the first block, that is, the same skeleton
  - source: measured here
  - confidence: high
- **The arrays are small and load safely**
  - evidence: 214,219 atoms with explicit H, 216,730 bonds, 10.1 MB as tensors, read back with weights_only=True; table 0.98 MB as Parquet
  - source: measured here
  - confidence: high
- **PyG use works on CPU**
  - evidence: All 3,353 graphs with 3D pass (finite positions, valid edges). SchNet on 32 molecules (1,994 atoms): output 32x1, finite, change under rotation and shift 3e-5; backward pass ran. Default SchNet raises ImportError: 'radius_graph' requires 'pyg-lib>=0.6.0'
  - source: measured here
  - confidence: high
- **Reference coordinates for metal cofactors exist**
  - evidence: PDB Chemical Component files HEM, HEC, B12, CNC, COB, B1Z, FES, SF4 (_ideal.sdf) all answer 200, 0.4 to 14.7 kB; PDB archive data are CC0
  - source: https://files.rcsb.org/ligands/download/HEM_ideal.sdf ; https://www.wwpdb.org/about/usage-policies
  - confidence: high

### Downloads

- **Human-GEM metabolites.tsv and Human-GEM.yml**
  - url: https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/142eb12c093b8c713967de3b3699e7a6d9196f13/model/metabolites.tsv
  - version: 2.2.0, commit 142eb12
  - size: 2.5 MB and 7.5 MB
  - licence: CC BY 4.0
  - needed: yes
- **MetaNetX structures by SPARQL (430 ids; adds 9 compounds)**
  - url: https://rdf.metanetx.org/sparql
  - version: MNXref files dated 2025-09-11
  - size: not measured, small; the full chem_prop.tsv is 810 MB and is not needed
  - licence: CC BY 4.0
  - needed: optional
- **PDB Chemical Component Dictionary, ideal coordinates: HEM, HEC, B12, CNC, COB, B1Z, FES, SF4**
  - url: https://files.rcsb.org/ligands/download/HEM_ideal.sdf
  - version: not versioned; record date and checksum
  - size: 0.4 to 14.7 kB each
  - licence: CC0 1.0
  - needed: optional
- **ChEBI SDF**
  - url: https://ftp.ebi.ac.uk/pub/databases/chebi/SDF/chebi_lite.sdf.gz
  - version: release 258, 2026-12-17
  - size: 65 MB
  - licence: CC BY 4.0
  - needed: no
- **LIPID MAPS LMSD SDF**
  - url: https://www.lipidmaps.org/databases/lmsd/download
  - version: not checked
  - size: 21.23 MB
  - licence: CC BY 4.0
  - needed: no
- **PubChem 3D conformers (comparison only)**
  - url: https://pubchem.ncbi.nlm.nih.gov/rest/pug
  - version: live service
  - size: not measured
  - licence: NCBI places no restrictions; submitters may claim rights
  - needed: no

### Recommendation

1. Use compounds() to build the compound table and ragged arrays. Run it once, pin the RDKit version and seed 42, and save the results.
2. Take structures from Human-GEM metSmiles. Correct protonation only when formula and charge then match exactly, and keep structure_class, structure_action and structure_source for every row.
3. Fill gaps from the model's own reactions first, then MetaNetX by SPARQL. Skip the bulk ChEBI, HMDB and LIPID MAPS downloads. Leave the other 738 compounds without structure, with a mask and a readable class (pool, glycan, protein and so on). Never invent an R group.
4. Store one conformer per compound, labelled "computed conformer, not a measured structure". Offer 10 conformers as an optional second file for molecules with more than 5 rotatable bonds. Keep dielectric 80.
5. For generic structures, compute with a methyl cap, store the cap as z = 0 with is_cap, and mask mass and logP.
6. Store single ions as one atom at the origin. Water and O2 are ordinary small molecules.
7. For heme, cobalamins and iron-sulfur clusters, replace the geometry with PDB Chemical Component ideal coordinates (CC0) after an atom-mapping test. Until then treat geometry code 4 as unreliable and exclude it by default. Skip insulin here; treat it as a protein.
8. Ship DenseRadius with the loader, or add pyg-lib, because default SchNet fails without it.
9. Add tests: carbon count, formula, charge, specified stereochemistry, finite positions, and a SchNet rotation check.

### Not checked

- The full 12.7-minute run used the code just before one last change (phosphorus excluded from the stereocentre counts). The changed code was rerun on 75 compounds only. The small check() helper at the end repeats a test I ran inline and was not itself run in that form.
- The pasted code was retyped from the tested text, so run the quick test line first.
- Protonation follows ordered chemical rules, not a pKa calculation. The "28 of 28" is not claimed: 27 are solved by rule, and malondialdehyde and lepidimoide by hand.
- 3D conformers were compared only with PubChem's computed conformers, not with crystal structures. The conformer test covers 40 molecules and the dielectric effect only 7.
- PDB component files were checked to exist, but not mapped onto the model's heme, cobalamin or cluster SMILES.
- HMDB refuses automated access (403), so its 11 identifiers were not tried. ChEBI timed out on part of its batches. VMH, which could help with the 130 drug metabolites, was planned but gave no result before the time limit. PubChem lookup by name was not tried.
- In the full run, ambiguous reaction-based fills are dropped but were not counted.
- 6 compounds have a bond longer than 2.5 A; I did not inspect them.
- The classes of missing compounds come from name patterns and are approximate.
- zarr, safetensors, DGL and GPU use were not tested.

## assemble-attack

### Summary

I built the whole results graph in memory from real pieces, wrote it, read it back and attacked it. The design works. The investigators' pieces do not fit together without the corrected code below.

The bundle holds:
- the full Human-GEM core
- all text tables and thermodynamics
- 645 compounds, of which 521 have a structure
- 123 AlphaFold proteins, including PAH
- one virtual person, healthy and PKU, 2,560 draws each

All nine acceptance tests pass from the files alone. S v = 0 holds to 4e-7, and all 7,512 GPR rules match the source.

PyTorch Geometric 2.8.1 validates the graph, trains on it, batches it and converts it. Compounds and proteins run in a 3D network.

The worst defects, all fixed in the code:
- **Row order:** every source table has another order than the model. Joining by position mislabels 92 to 99 % of rows.
- **Lost text:** the UniProt disease text was empty for every protein. 1,243 proteins have one.
- **Carbon counts:** psyllium has 9.6 million carbons, so ordinary scaling flattens this feature for all other compounds.
- **Signs:** two pieces stored unsigned coefficients, which breaks S v = 0.

The main gaps against the user's list are real data gaps: 3D structures for 82 % of compounds, and usable reaction energies for 62 % of reactions. PAH itself has no usable energy.

### Findings

- **The assembled bundle passes nine acceptance tests that use only the written files.**
  - evidence: All nine True in 4.3 s: ids, masks, edges, S v with bounds and run order, GPR, atoms and charge, residues, energies, PAH anchor. Total 183 MB with two short runs: graph 19.8 MB, structures 5.5 MB (sample), detail 10.2 MB, tables 8.8 MB, PyG copy 31.1 MB, 53.6 MB per 2,560-draw run.
  - source: measured here
  - confidence: high
- **Joining the pieces by position would mislabel almost everything; all joins must use identifiers.**
  - evidence: Rows at the right place by position: compounds() 341 of 4,096; genes.tsv 32 of 2,859; reactions.tsv 398 of 12,677; proteins() 32 of 2,852. The PAH row would show the expression of COQ2. Thermodynamics is already in model order.
  - source: measured here
  - confidence: high
- **S v = 0 holds from the stored edges for all draws of both runs.**
  - evidence: Largest residual 3.7e-7 (healthy) and 3.3e-7 (PKU) with float32 fluxes, 3.9e-11 with float64. Bounds are exceeded by at most 1.7e-9. Float32 coefficients with float64 fluxes give 1.5e-8, so the float32 PyG view is safe.
  - source: measured here
  - confidence: high
- **The coefficient must be stored with its sign. The formats and core pieces store it unsigned, the flux piece signed.**
  - evidence: With unsigned substrate and constraint coefficients the largest |S v| is 9.76 instead of 4e-7.
  - source: measured here
  - confidence: high
- **The GPR rules read from the enzyme and gene edges equal the source.**
  - evidence: 7,512 rules, 1,877 distinct, 0 differences in minimal gene sets against Human-GEM.yml; no reaction without a rule has an enzyme edge.
  - source: measured here
  - confidence: high
- **The tests catch planted errors, and one test had to be strengthened.**
  - evidence: Eight of nine planted errors failed the right test at once. Swapping the atoms of phenylalanine and tyrosine passed, because both have 9 C and 11 H. Counting H, C, N, O, P and S catches it.
  - source: measured here
  - confidence: high
- **Bug in the proteins piece: disease_text is empty for every protein, and 18 other UniProt comment types are dropped.**
  - evidence: 0 of 2,851 with the old code, 1,243 after reading the text under note. Dropped types include tissue specificity (1,835 proteins), PTM (922) and similarity (2,600). The new protein_comment table has 19,251 rows.
  - source: measured here
  - confidence: high
- **Bug in the descriptions piece: the Orphadata status is never filled.**
  - evidence: 0 of 1,915 Orphadata rows have a status, 988 of 988 ClinGen rows do. The part of the XML I read has no status element, only SourceOfValidation with PubMed ids.
  - source: https://www.orphadata.com/data/xml/en_product6.xml
  - confidence: medium
- **Raw atom counts ruin training unless a logarithm is used.**
  - evidence: Psyllium has 9,642,006 C and 18,309,420 heavy atoms, beyond exact float32 integers. The z-score of n_carbon has a spread of 0.00007 over the 98 % of compounds with fewer than 200 C; with log1p it is 0.71.
  - source: measured here
  - confidence: high
- **The thermodynamics field ln_reversibility_index would be silently corrupted in PyG batches of homogeneous graphs.**
  - evidence: Batching two graphs turned 0.1, 0.2, 0.3 into 3.1, 3.2, 3.3 in the second copy, because PyG shifts names that contain 'index'. Renamed ln_gamma; the writer now refuses such names.
  - source: measured here
  - confidence: high
- **The cause of the asymmetric protein graphs is found and fixed.**
  - evidence: The default torch.cdist uses a matrix shortcut that is asymmetric by up to 1.5e-5. With compute_mode='donot_use_mm_for_euclid_dist' all 30 tested proteins are undirected; PAH keeps 452 residues, 7,726 edges and mean pLDDT 88.68.
  - source: measured here
  - confidence: high
- **Missing values would have become zeros or NaN in several places; the corrected code marks them.**
  - evidence: 7 compounds without formula had 0 carbons in core and -1 in compounds(). 54 generic formulas have no C. 12,628 of 12,677 confidence scores are 0, which I read as not evaluated. In the sample 4,565 of 62,735 residues lack CB and 179 atoms lack coordinates. After the fix no float in the PyG view is non-finite.
  - source: measured here
  - confidence: high
- **The graph works in PyG 2.8.1 on CPU.**
  - evidence: validate() True; torch.load(weights_only=True, mmap=True) gives 201 equal tensors; a two-layer heterogeneous network trained 12 steps (loss 0.48 to 0.15, finite gradients); DataLoader, Batch of 3 draws, HGTConv, HypergraphConv, to_homogeneous (33,911 nodes, 230,282 edges) and SchNet on 48 compounds and 4 proteins all ran.
  - source: measured here
  - confidence: high
- **Two limits for users: neighbour sampling needs an extra package, and shallow networks ignore proteins.**
  - evidence: NeighborLoader stops with ImportError without pyg-lib or torch-sparse. With 2 layers the protein features do not reach the reactions; with 3 they do.
  - source: measured here
  - confidence: high
- **Reaction energies can be rebuilt from the stored compound energies, which proves the alignment of compounds, metabolites and reactions.**
  - evidence: 2,357 one-compartment reactions, largest difference 0.0019 kJ/mol. The compound uncertainty is also rebuilt from the covariance factor to 3e-6.
  - source: measured here
  - confidence: high
- **The liver layer rebuilds exactly for a virtual person too, which the core investigator had not tested.**
  - evidence: Person 1, healthy and PKU: 0 differences in S, lower and upper bounds.
  - source: measured here
  - confidence: high
- **Several fields had two definitions; each now has one name.**
  - evidence: Four totals: 'total' (30 unsigned edges) or 'constraint' (34 signed edges): use constraint. chebi differs from the release in 503 rows (492 added), metanetx in 492, ec in 1, rhea in 1: corrected values end in _current. Model charge and thermodynamic mean charge differ by more than 0.5 in 402 of 3,757 metabolites. The thermodynamics piece calls 3 reactions balanced although a formula is missing.
  - source: measured here
  - confidence: high
- **The Human Protein Atlas is CC BY 4.0, not CC BY-SA 3.0 as the proteins piece said, so it can enter a CC BY 4.0 bundle.**
  - evidence: 'The Human Protein Atlas is licensed under the Creative Commons Attribution 4.0 International License for all copyrightable parts of our database.' The page adds that third-party data (for example GTEx) can carry other terms.
  - source: https://www.proteinatlas.org/about/licence
  - confidence: high
- **User's list, sampled fluxes: complete in design.**
  - evidence: All draws are stored as draws x active reactions; the other reactions are exactly 0. 59 runs x 10,240 draws x 5,307 reactions = 12.8 GB. Opening one full run on the nodes needs about 0.52 GB of memory. The draws before loop removal are not in the bundle (4.4 GB, optional).
  - source: measured here; run count and active set from the flux piece
  - confidence: high
- **User's list, GPR, genes, names, formulas and charges: complete or nearly so.**
  - evidence: GPR 7,512 of 7,512; 2,859 genes; names 100 %; charge 100 %; formula 4,089 of 4,096 compounds. Carbon number 98.5 % of compounds and 99.0 % of metabolites; for 648 generic compounds it is only a lower bound.
  - source: measured here
  - confidence: high
- **User's list, descriptions: the largest text gap is in reactions.**
  - evidence: ChEBI definitions for 1,892 of 4,096 compounds; gene summaries for 2,856 of 2,859. 6,298 of 12,677 model reactions have no enzyme name, comment, Rhea equation, Reactome text or note; 1,839 of them have genes whose summaries can help. The descriptions piece reported 4,485; I could not reproduce that number.
  - source: measured here
  - confidence: high
- **User's list, thermodynamics: partial, and missing for the key enzyme.**
  - evidence: dGm_best covers 62.2 % of reactions (55.0 % own, the rest from the release). PAH and both QDPR reactions are masked. Formation energies exist for 1,574 of 4,096 compounds.
  - source: measured here
  - confidence: high
- **User's list, protein information and 3D structures: nearly complete for proteins, partial for compounds.**
  - evidence: 2,851 of 2,852 proteins served. Expected full build: about 2,812 AlphaFold models and 3,353 of 4,096 compound conformers (81.9 %). The conformers are computed, not measured. The sample here had 123 proteins and 521 compounds.
  - source: measured here for the sample; full counts from the proteins and compounds pieces
  - confidence: medium
- **Everything else in Human-GEM: tasks and curation history also fit as tables.**
  - evidence: The four metabolic task files became 4,316 rows; 4,234 of 4,239 metabolite entries resolve to a model id, the rest are the placeholder ALLMETSIN[e]. History: 7,912 rows x 11. Not included: gene-essential-diff.csv, the 3 files in data/datasets, MEMOTE and QC summaries, header-only QC files. Human-GEM.txt and .xlsx were not opened.
  - source: measured here
  - confidence: high
- **The static PyG view contains the answers, so careless feature lists leak them.**
  - evidence: flux_mean, flux_sd, flux_quantiles, p_forward, p_reverse, lb_run, ub_run, is_active and in_loop are reaction attributes computed from the runs.
  - source: measured here
  - confidence: high
- **There are no repeated ids or edges, but some nodes describe the same thing.**
  - evidence: 182 compounds in 61 groups share a SMILES, 4 share a name, and 2 pairs of reactions have the same stoichiometry (MAR06873/MAR06884, MAR11815/MAR11964). Do not merge them. One gene alias arrives garbled in the source (FRα).
  - source: measured here
  - confidence: high
- **The safetensors and Parquet files are reproducible byte for byte; the PyG .pt copy is not.**
  - evidence: A second write gave the same SHA-256 for every file except pyg/hetero_data.pt. Its content is checked by comparing tensors instead.
  - source: measured here
  - confidence: high
- **Users of other frameworks need only a few lines on the same arrays.**
  - evidence: JAX: h = jax.ops.segment_sum(x[ei[0]], ei[1], 12683) (the same sum in numpy equals PyTorch exactly; JAX itself is not installed). Hypergraph: torch.cat([ei_substrate, ei_product.flip(0)], 1), tested with HypergraphConv; its signed incidence matrix gives S v = 1e-10. igraph and NetworkX read edge_index directly. e3nn-style 3D libraries can take z and pos from compound_graph().
  - source: measured here; JAX and e3nn lines are untested
  - confidence: medium

### Downloads

- **Human-GEM source files**
  - url: https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/142eb12c093b8c713967de3b3699e7a6d9196f13/
  - version: 2.2.0, commit 142eb12c
  - size: about 13 MB for the 15 core files, plus 1.2 MB curation and 0.1 MB tasks
  - licence: CC BY 4.0
  - needed: yes
- **UniProtKB entries (30 batched calls)**
  - url: https://rest.uniprot.org/uniprotkb/accessions
  - version: 2026_04
  - size: 31 MB compressed (proteins piece)
  - licence: CC BY 4.0
  - needed: yes
- **AlphaFold DB models**
  - url: https://alphafold.ebi.ac.uk/files/AF-P00439-F1-model_v6.cif
  - version: v6
  - size: about 337 MB for about 2,812 files (extrapolated by the proteins piece)
  - licence: CC BY 4.0
  - needed: yes
- **ProtT5 per-protein embeddings**
  - url: https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/embeddings/UP000005640_9606/per-protein.h5
  - version: 2026_04
  - size: 49.7 MB
  - licence: CC BY 4.0
  - needed: yes
- **ChEBI flat files**
  - url: https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/
  - version: 258
  - size: not measured
  - licence: CC BY 4.0
  - needed: yes
- **ENZYME and GO as RDF**
  - url: https://ftp.uniprot.org/pub/databases/uniprot/current_release/rdf/
  - version: 2026_04
  - size: not measured
  - licence: CC BY 4.0
  - needed: yes
- **GO annotations, human**
  - url: https://current.geneontology.org/annotations/goa_human.gaf.gz
  - version: 2026-05-21 (descriptions piece)
  - size: not measured
  - licence: CC BY 4.0
  - needed: yes
- **NCBI Gene summaries**
  - url: https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_summary.gz
  - version: latest, freeze with SHA-256
  - size: not measured
  - licence: public domain except OMIM-sourced rows
  - needed: yes
- **Orphadata products 1 and 6**
  - url: https://www.orphadata.com/data/xml/en_product6.xml
  - version: 2026-12
  - size: not measured
  - licence: CC BY 4.0 (descriptions piece)
  - needed: yes
- **ClinGen gene-disease validity**
  - url: https://search.clinicalgenome.org/kb/gene-validity/download
  - version: 2026-12-25
  - size: not measured
  - licence: see descriptions piece
  - needed: yes
- **Rhea and MetaNetX SPARQL answers, Reactome API answers**
  - url: https://sparql.rhea-db.org/sparql
  - version: live; save the answers with date and SHA-256
  - size: not measured
  - licence: CC BY 4.0; Reactome CC0
  - needed: yes
- **eQuilibrator database and parameters**
  - url: https://pypi.org/project/equilibrator-cache-data/
  - version: 0.1.0 (already installed)
  - size: 62 MB
  - licence: MIT
  - needed: no
- **Human Protein Atlas consensus expression**
  - url: https://www.proteinatlas.org/about/download
  - version: 26 (already local)
  - size: 583 kB
  - licence: CC BY 4.0
  - needed: no
- **pyg-lib**
  - url: https://github.com/pyg-team/pyg-lib
  - version: build that matches torch 2.12.1
  - size: not measured
  - licence: MIT
  - needed: optional

### Recommendation

**Layout** (humangem-liver-pku-graph-v1/):
- README.md, LICENSES.md, croissant.json, schema.json, checksums.sha256, load_bundle.py
- graph.safetensors: nodes, edges, masks, run summaries
- structures.safetensors: atoms, bonds, residues
- detail.safetensors: pKa, microspecies, covariance, GPR tree, PubMed ids
- tables/*.parquet, including metabolic_task, history and protein_comment
- fluxes/<run_id>.safetensors: draws x active reactions
- pyg/hetero_data.pt: convenience copy
- source/: original Human-GEM files with SHA-256

**Rules**
1. Keep the builders; replace their readers and to_pyg with this code. `therm` is (C, XC, O, U, COND). Write `spec` from the data dictionary.
2. Use node type `constraint`, signed `stoich`, 2,852 proteins.
3. Join by identifier only.
4. Mark flux summaries, run bounds, is_active and in_loop as targets, never features.
5. Use log1p for counts and masses, and at least 3 layers.
6. Take charge from Human-GEM only.
7. Remove the 166 non-public gene summaries from the public copy.
8. Store SourceOfValidation for Orphadata.
9. Add pyg-lib only if neighbour sampling is wanted.

**Acceptance tests**
- lossless() reports 0 differences.
- check() is all True on the finished folder.
- The .pt loads with weights_only=True and equals the arrays.
- No non-finite float in the PyG view.
- One training step has finite gradients; SchNet runs on compounds and on PAH.
- No person is in two splits.
- A second write gives the same checksums, except the .pt.
- Planted errors (swapped compounds, unsigned coefficients, shifted residues) fail.
- The official safetensors and mlcroissant packages open the bundle.

### Not checked

- **Full size:** structures were built for 645 compounds and 123 proteins, and fluxes for one virtual person with 2,560 draws. The full coverages come from the other investigators. The whole build with 59 runs was not run; HepG2, the mild condition and the sensitivity variants were not assembled.
- **Pasted code:** the exact text ran and passed check(), but the version here is retyped from it. Run check() before relying on it. An earlier version with the same view functions passed the PyG tests; the final version was only partly retested there.
- **Not in the code:** the metabolic task reader (tested here), the hypergraph helper (one line, in the findings), the unit and licence rules, the README, the Croissant file, the feature/target marks and the split by person. The fluxes before loop removal are not saved either.
- **Not installed, so not tested:** official safetensors, mlcroissant, JAX, e3nn, pyg-lib, DGL. My files were read by two readers written here, one of which checks the safetensors layout rules.
- **Speed:** all timings are from memory, on CPU. No GPU or cold-disk test.
- **Licences:** I read only the Human Protein Atlas, Human-GEM and eQuilibrator licences. The others come from the descriptions piece. The terms of the ChemAxon pKa predictions inside eQuilibrator are unknown.
- **Open contradiction:** 6,298 reactions without text here, 4,485 in the descriptions piece.
- **Judgement:** confidence score 0 read as not evaluated; carbon number masked for 54 generic compounds.
- **Process limit:** short analysis scripts ran beside my two background jobs, so for a few minutes three processes were active. All my processes are stopped and no project file changed.
