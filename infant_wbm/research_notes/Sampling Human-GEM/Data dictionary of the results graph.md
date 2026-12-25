# Data dictionary of the results graph

Planned fields, from the planning session of 25 December 2026. The first table is the assembled graph and wins where the two differ; the others are the fuller lists of each part. The delivered graph carries its own `schema.json`.

## Assembled graph

| where | name | dtype | unit | meaning | source | licence | coverage |
|---|---|---|---|---|---|---|---|
| all node types | num_nodes | int64 [1] | nodes | metabolite 8,349; compound 4,096; reaction 12,683; gene 2,859; protein 2,852; enzyme 2,913; compartment 9; subsystem 146; constraint 4 | Human-GEM 2.2.0; this study | CC BY 4.0 | 100 % |
| all node types | id | text [N], Parquet |  | stable identifier; row i of the table is node i | Human-GEM 2.2.0 | CC BY 4.0 | 100 % |
| any numeric attribute with gaps | <name>_mask | bool [N] or the shape of the attribute |  | True = known. On disk an unknown value is NaN; in the PyG view it is 0 with this mask | derived | CC BY 4.0 | 100 % |
| edge metabolite-substrate_of-reaction | edge_index, stoich, position | int64 [2, 26962], float64, int16 | stoich per reaction | stoich is the signed entry of S (negative); position is the order in the source | Human-GEM 2.2.0 plus 2 added reactions | CC BY 4.0 | 100 % |
| edge reaction-produces-metabolite | edge_index, stoich, position | int64 [2, 27011], float64, int16 | stoich per reaction | stoich is positive | Human-GEM 2.2.0 plus 2 added reactions | CC BY 4.0 | 100 % |
| edge reaction-enters-constraint | edge_index, stoich | int64 [2, 34], float64 | per reaction | the four totals of the refined liver model, signed; replaces 'total/counted_in' | this study | CC BY 4.0 | 100 % |
| edge metabolite-form_of-compound; metabolite-located_in-compartment | edge_index | int64 [2, 8349] each |  |  | Human-GEM 2.2.0 | CC BY 4.0 | 100 % |
| edge enzyme-catalyses-reaction; gene-part_of-enzyme | edge_index | int64 [2, 22112]; int64 [2, 6783] |  | an enzyme is a set of genes that act together | Human-GEM 2.2.0 GPR rules | CC BY 4.0 | 100 % of 7,512 rules |
| edge gene-encodes-protein | edge_index, shared_accession | int64 [2, 2864], bool |  | many-to-many; the flag marks accessions shared by several genes | Human-GEM 2.2.0 genes.tsv | CC BY 4.0 | 100 % |
| edge reaction-belongs_to-subsystem | edge_index | int64 [2, 12677] |  |  | Human-GEM 2.2.0 | CC BY 4.0 | 100 % of model reactions, none for the 6 added |
| metabolite | charge | float32 [8349] | elementary charge | net charge used in the reaction balances | Human-GEM 2.2.0 | CC BY 4.0 | 100 % |
| metabolite | n_carbon | float32 [8349] | atoms | lower bound when the compound is generic | Human-GEM 2.2.0 formula | CC BY 4.0 | 99.0 % |
| metabolite | elements | float64 [8349, 25] | atoms | count of H, C, N, O, P, S ... and the generic R, X, Y | Human-GEM 2.2.0 formula | CC BY 4.0 | 99.9 % |
| metabolite | degree | int64 [8349] | reactions |  | Human-GEM 2.2.0 | CC BY 4.0 | 100 % |
| metabolite | dGf_prime | float32 [8349] | kJ/mol | formation energy at the pH and ionic strength of the compartment, 298.15 K | eQuilibrator 0.8.1 | MIT | 45.0 % |
| metabolite | mean_bound_H, mean_bound_Mg, mean_charge | float32 [8349] each |  | averages over protonation states; not the model charge | eQuilibrator 0.8.1 | MIT | 45.0 % |
| metabolite | name, compartment, formula, metFrom, annotation_row | text; annotation_row Int64 |  |  | Human-GEM 2.2.0 | CC BY 4.0 | 100; 100; 99.9; 97.2; 100 % |
| metabolite | metBiGGID, metKEGGID, metHMDBID, metChEBIID, metPubChemID, metLipidMapsID, metEHMNID, metHepatoNET1ID, metRecon3DID, metMetaNetXID, metSeedID, metHMR2ID, metRetired | text |  |  | Human-GEM 2.2.0 metabolites.tsv | CC BY 4.0 (identifiers only) | 82.2; 50.1; 49.1; 59.8; 66.2; 27.1; 17.0; 24.9; 96.9; 87.6; 48.6; 65.1; 98.1 % |
| metabolite | metSmiles, metInChI, qc_structure_* (7) | text |  |  | Human-GEM 2.2.0 | CC BY 4.0 | 84.0; 76.0; 0.6 % |
| compound | charge, charge_sign | float32, int8 [4096] | elementary charge | sign: 2,240 negative, 1,585 neutral, 271 positive | Human-GEM 2.2.0 | CC BY 4.0 | 100 % |
| compound | n_carbon | float32 [4096] | atoms | masked for 7 compounds without formula and 54 generic ones without C; use log1p | Human-GEM 2.2.0 formula | CC BY 4.0 | 98.5 % |
| compound | elements, n_heavy_formula, mw_formula | float64 [4096, 25], float64, float64 | atoms; atoms; Da | from the model formula; use log1p | Human-GEM 2.2.0 formula | CC BY 4.0 | 99.8 % |
| compound | has_formula, is_generic, formula_conflict, smiles_conflict, is_currency, n_compartments, n_reactions | bool or float32 with mask; int64; int32 |  |  | Human-GEM 2.2.0; the currency list is a judgement | CC BY 4.0 | 100 %; is_generic 99.8 % |
| compound | geometry, converged, stereo_kept | float32 [4096] |  | geometry 0 none, 1 single atom, 2 MMFF94s, 3 UFF, 4 embedding only (unreliable) | RDKit 2026.09.3 | CC BY 4.0 | 82.0; about 81.9; about 81.5 % expected (full run of the compounds piece); 12.7 % in this sample |
| compound | mw_structure, exact_mass, n_carbon_structure, n_heavy_structure, structure_charge | float32 [4096] each | Da; Da; atoms; atoms; elementary charge |  | RDKit on the corrected SMILES | CC BY 4.0 | 82.0 % expected; 12.7 % in this sample |
| compound | logp_neutral, tpsa, hbd, hba, rotatable, rings, aromatic_rings, fsp3, stereo_centres, stereo_undefined | float32 [4096] each | tpsa in angstrom^2, the rest without unit |  | RDKit | CC BY 4.0 | 82.0 % expected; 12.7 % in this sample |
| compound | morgan | uint8 [4096, 256] on disk, 2,048 bits in PyG |  | packed Morgan fingerprint, radius 2, with chirality; unknown rows are 0 with a mask | RDKit | CC BY 4.0 | 82.0 % expected; 12.7 % in this sample |
| compound | dGf0, dGf0_sd, dGf0_unspanned, z_major_pH7, eq_similarity | float32 [4096] each | kJ/mol for the first three |  | eQuilibrator 0.8.1 | MIT | 38.4 % |
| compound (ragged) | dGf_cov_factor | float32 [4096, 590] | kJ/mol | covariance of reaction energies = (S U)(S U)^T | eQuilibrator 0.8.1 | MIT | 38.4 % (rows without energy are 0; use dGf0_mask) |
| compound (ragged) | pka_ptr, pka; microspecies_ptr, microspecies | int64 [4097], float32 [4779]; int64 [4097], float32 [7150, 5] |  | microspecies: charge, H, Mg, ddG/RT, is_major | eQuilibrator 0.8.1 database (ChemAxon predictions) | MIT for the package; terms of the predictions not checked | 33.6 %; 38.4 % |
| compound | name, formula, metBiGGID, metKEGGID, metHMDBID, metChEBIID, metPubChemID, metLipidMapsID, metMetaNetXID, metSeedID, metInChI, metSmiles | text |  |  | Human-GEM 2.2.0 | CC BY 4.0 (identifiers only) | 100; 99.8; 74.2; 45.6; 42.1; 53.7; 60.4; 22.2; 87.5; 44.1; 71.0; 80.9 % |
| compound | smiles, inchikey, structure_class, structure_action, structure_source | text |  |  | RDKit; compounds() | CC BY 4.0 | 82.0; 72.1; 100; not measured; 82.0 % (full run of the compounds piece) |
| compound | eq_id, eq_match, thermo_basis | Int64, text, text |  |  | eQuilibrator 0.8.1 | MIT | 38.4; 100; 38.4 % |
| compound | chebi_current, chebi_from, chebi_name, chebi_stars, chebi_parents, definition, definition_from, roles, roles_from | text |  | about half of these entries describe another charge state | ChEBI 258 | CC BY 4.0 | 65.7 % for the first five; definition 46.2; roles 39.7 % |
| compound | metanetx_current, metanetx_from | text |  |  | MetaNetX | CC BY 4.0 | 93.9 % |
| atom | atom_ptr, atom_feat | int64 [4097], int16 [214219, 7] |  | z, formal charge, aromatic, hybridisation, chirality, hydrogens, cap (z = 0 marks an R group) | RDKit | CC BY 4.0 | 82.0 % of compounds expected; 32,507 atoms in this sample |
| atom | atom_pos, atom_partial_charge | float32 [214219, 3], float32 [214219] | angstrom; elementary charge | computed conformer, not a measured structure; NaN when missing | RDKit ETKDGv3 and MMFF94s | CC BY 4.0 | 81.9 % of compounds; 98.7 % of atoms (compounds piece) |
| compound bond (ragged) | bond_ptr, bond_ends, bond_feat | int64 [4097], int32 [216730, 2], int8 [216730, 4] |  | ends are numbered inside each compound; features: order, stereo, conjugated, ring | RDKit | CC BY 4.0 | 82.0 % of compounds expected |
| reaction | lb, ub | float64 [12683] | mmol/gDW/h | bounds of the release | Human-GEM 2.2.0 | CC BY 4.0 | 100 % |
| reaction | lb_refined, ub_refined; lb_run, ub_run | float64 [12683]; float64 [12683, runs] | mmol/gDW/h | bounds after the refinement, and those given to the sampler in each run; the run bounds are targets, not features | this study | CC BY 4.0 | 100 % |
| reaction | objective, spontaneous, reversible, n_substrates, n_products, n_compartments, n_isozymes | float32 [12683] each |  |  | Human-GEM 2.2.0 | CC BY 4.0 | 99.95 % (unknown for the 6 added reactions) |
| reaction | confidence_score | float32 [12683] |  | 0 in the source is read as not evaluated and masked | Human-GEM 2.2.0 | CC BY 4.0 | 0.4 % (49 reactions) |
| reaction | gpr_id | float32 [12683] |  | row in the ragged GPR tree | Human-GEM 2.2.0 | CC BY 4.0 | 59.2 % |
| reaction | is_added, type_code, sbo_code | bool, int64, int64 |  |  | this study; Human-GEM 2.2.0 | CC BY 4.0 | 100 % (code 0 = unknown) |
| reaction | compartment_flags | float32 [12683, 9] |  | order c e g i l m n r x | Human-GEM 2.2.0 | CC BY 4.0 | 99.95 % |
| reaction | mass_known, mass_balanced, mass_residual_da, element_residual, charge_residual | float32 [12683]; element_residual [12683, 25] | Da; atoms; elementary charge, per reaction |  | Human-GEM 2.2.0 | CC BY 4.0 | 99.95; 99.95; 99.87; 99.87; 99.95 % |
| reaction | dG0_prime, dGm_prime, dG_sd, dG_min, dG_max, dG_proton_term, dG_electric_term, log10_Keq, ln_gamma | float32 [12683] each | kJ/mol; the last two without unit | own estimate; dGm at 1 mM, range at 1 uM to 10 mM; ln_gamma replaces ln_reversibility_index | eQuilibrator 0.8.1 | MIT | 55.0 % (ln_gamma 54.9 %) |
| reaction | dGm_release, dGm_release_sd, dGm_release_usable | float32 [12683] each | kJ/mol |  | Human-GEM 2.2.0 reactionDeltaG.tsv | CC BY 4.0 | 28.3 %; 3,130 rows usable, 453 with sd above 1,000 |
| reaction | dGm_best, dGm_best_sd, dGm_best_source | float32, float32, int64 [12683] | kJ/mol | own estimate, otherwise a release value with sd below 100; PAH and QDPR are unknown | eQuilibrator 0.8.1; Human-GEM 2.2.0 | CC BY 4.0 and MIT | 62.2 % |
| reaction | charge_moved | float32 [12683, 9] | elementary charge per reaction | charge that appears in each compartment | Human-GEM 2.2.0 | CC BY 4.0 | 55.0 % |
| reaction | dG_flag_bound_cofactor, dG_flag_proxy, dG_basis, dG_skip_reason | float32 x2, text x2 |  |  | eQuilibrator 0.8.1 | MIT | 99.95; 55.0; 55.0; 45.0 % |
| reaction | flux_mean, flux_sd, flux_quantiles, p_forward, p_reverse | float32 [12683, runs]; quantiles [12683, runs, 5] | mmol/gDW/h; shares | summary of each run; quantiles 5, 25, 50, 75, 95 %; targets, not features | this study | CC BY 4.0 | 100 % |
| reaction | is_active, in_loop | bool [12683] |  |  | this study | CC BY 4.0 | 100 %; 5,227 active in 2 runs, 5,307 in 12 runs; 1,838 in loops |
| reaction | name, subsystem, gpr, ec, references, notes, rxnFrom, equation, equation_ids, type, sbo | text |  |  | Human-GEM 2.2.0 | CC BY 4.0 | 100; 100; 59.2; 43.0; 45.5; 2.4; 100; 100; 100; 100; 100 % |
| reaction | rxnKEGGID, rxnBiGGID, rxnEHMNID, rxnHepatoNET1ID, rxnREACTOMEID, rxnRecon3DID, rxnMetaNetXID, rxnSeedID, rxnHMR2ID, rxnRatconID, rxnTCDBID, rxnRheaID, rxnRheaMasterID, rxnRetired | text |  |  | Human-GEM 2.2.0 reactions.tsv | CC BY 4.0 (identifiers only) | 19.6; 75.2; 14.6; 17.9; 1.6; 96.2; 64.0; 22.2; 61.8; 62.2; 7.9; 12.4; 22.1; 98.2 % |
| reaction | macaw_* (6), qc_rev_* (8), qc_bal_* (3), qc_split_* (3), loop_exception_reason, reversibility_exception_reason, dG_compartments, dG_type | text |  |  | Human-GEM 2.2.0 data folder | CC BY 4.0 | 13.6; 0.6; 0.7; 0.2; 0.1; 0.1; 28.3; 28.3 % |
| reaction | ec_current, enzyme_name, enzyme_comment, rhea_current, rhea_equation, reactome_current, reactome_name, reactome_summation | text |  |  | ENZYME; Rhea; Reactome 99 | CC BY 4.0; CC BY 4.0; CC0 | 43.0; 42.9; 36.6; 22.1; 22.1; 1.5; 1.5; 1.5 % |
| reaction (ragged) | pmid_ptr, pmid; gpr/tree_ptr, gpr/tree | int64 [12684], int64 [14039]; int64 [1878], int32 [7732, 3] |  | tree rows: kind (gene, and, or), gene, parent | Human-GEM 2.2.0 | CC BY 4.0 | PubMed ids not measured per reaction; all 1,877 rules |
| gene | hpa_ntpm, liver_ntpm | float32 [2859, 51], float32 [2859] | nTPM |  | Human Protein Atlas v26 | CC BY 4.0; third-party parts may differ | 99.9 % |
| gene | name, geneENSTID, geneENSPID, geneUniProtID, geneSymbols, geneEntrezID, geneNames, geneAliases, compartments, compDataSource, essential_* (16) | text |  |  | Human-GEM 2.2.0 | CC BY 4.0 | 100 % except aliases 84.1, compartments 98.6 and essential_*_tasks about 50 % |
| gene | summary, summary_source, summary_public | text, text, Int64 |  |  | NCBI Gene | public only where summary_public = 1 | 99.9 %; 166 rows are not marked public |
| graph (tables gene_go, go_term) | genes, uniprot, go, aspect, evidence, experimental; go_name, go_definition | text and bool, 51,457 and 9,102 rows |  |  | Gene Ontology | CC BY 4.0 | 2,856 of 2,859 genes |
| graph (table gene_disease) | genes, disease, disease_name, relation, status, disease_definition, source | text, 2,903 rows |  |  | Orphadata; ClinGen | CC BY 4.0; ClinGen terms as reported by the descriptions piece | 1,201 of 2,859 genes; status only on the 988 ClinGen rows |
| protein | served, n_genes | bool, int64 [2852] |  | served is False for the deleted accession Q3LFD5 | Human-GEM 2.2.0; UniProt 2026_04 | CC BY 4.0 | 100 % |
| protein | reviewed, length, mass_da, n_pdb, annotation_score | float32 [2852] each | length in residues, mass in Da |  | UniProt 2026_04 | CC BY 4.0 | 99.96 % |
| protein | has_structure, plddt_mean | float32 [2852] each | pLDDT 0 to 100 |  | AlphaFold DB v6 | CC BY 4.0 | 99.96 %; about 98.6 % expected (123 proteins in this sample) |
| protein | emb_prott5 | float16 [2852, 1024] |  |  | UniProt ProtT5 per protein | CC BY 4.0 | 99.8 % |
| protein | uniprot_id, protein_existence, secondary_accessions, protein_name, alt_names, gene_symbol, sequence, seq_crc64, seq_md5, ec, function, catalytic_activity, rhea, cofactor_chebi, cofactor_name, subunit, subcellular_location, pathway, activity_regulation, kinetics (JSON), disease, keywords, features (JSON) | text |  |  | UniProt 2026_04 | CC BY 4.0 | names and sequence 99.96; ec 75.5; function 98.0; catalytic_activity 85.6; rhea 75.0; cofactors 28.9; subunit 69.5; location 91.3; pathway 34.4; regulation 31.7; kinetics 36.7; disease 42.2 % |
| protein | go, pfam, interpro, panther, prosite, pdb, alphafold, reactome, mim, hgnc, brenda, sabio_rk, biocyc, chembl, drugbank, emdb | text |  |  | UniProt 2026_04 cross references | CC BY 4.0 (identifiers only) | 99.9; 99.4; 99.9; 99.8; 65.0; 60.9; 98.8; 90.1; 97.5; 100; 58.1; 25.0; 36.4; 59.6; 47.2; 24.2 % |
| graph (table protein_comment) | protein, type, text | text, 19,251 rows |  |  | UniProt 2026_04 | CC BY 4.0 | 21 comment types; replaces disease_text (1,243 proteins with a disease comment) |
| residue | residue_ptr, residue_aa, residue_plddt | int64 [2853], uint8 [R], float32 [R] | pLDDT 0 to 100 |  | AlphaFold DB v6 | CC BY 4.0 | about 98.6 % of proteins expected, R up to 1,668,987; 62,735 residues in this sample |
| residue | residue_xyz | float32 [R, 5, 3] | angstrom | N, CA, C, O, CB; predicted models, not measured structures | AlphaFold DB v6 | CC BY 4.0 | 92.7 % of residues in this sample have all five atoms (glycine has no CB) |
| enzyme | n_subunits, n_reactions, genes | int64, int64, text [2913] |  |  | Human-GEM 2.2.0 GPR rules | CC BY 4.0 | 100 % |
| compartment | conditions, name | float32 [9, 3], text | pH; M; mV relative to cytosol |  | Human-GEM 2.2.0 script; Park 2016 | CC BY 4.0 | 100 %; the lysosome potential and the values of compartment i have no checked source |
| constraint | name | text [4] |  |  | this study | CC BY 4.0 | 100 % |
| run (file fluxes/<run_id>.safetensors) | flux, active_rows, num_reactions | float32 [draws, active reactions], int64, int64 | mmol/gDW/h | loops removed; positive = left to right; reactions outside active_rows are exactly 0; draw i belongs to chain i % 64, step i // 64 | this study | CC BY 4.0 | 100 % |
| run (table run) | run_id, person, condition, seed, variant, split, draws, file | text and int64 |  |  | this study | CC BY 4.0 | 100 % |
| graph (table bound_change) | reaction, condition, stage, lb_old, ub_old, lb_new, ub_new, reason | text and float64, 7,702 rows for 2 runs | mmol/gDW/h |  | this study | CC BY 4.0 | 100 % have a reason |
| graph (table metabolic_task) | file, line, task, description, should_fail, role, item, metabolite, lb, ub, comment, reference, explanation | text and int64, 4,316 rows |  |  | Human-GEM 2.2.0 data/metabolicTasks | CC BY 4.0 | 4,234 of 4,239 metabolite entries resolved |
| graph (table history) | file, row, entity, field, before, after, group, note, ... | text, 7,912 x 11 |  |  | Human-GEM 2.2.0 data/modelCuration | CC BY 4.0 | 100 % of the 68 curation tables |
| graph (tables) | deprecatedReactions, deprecatedMetabolites, identifier_status, vocab | text; 645, 2,456, 16,236 and 143 rows |  | vocab lists the label of every code and column | Human-GEM 2.2.0; ChEBI, MetaNetX, Rhea, ENZYME, Reactome; this study | CC BY 4.0; CC0 | 100 % of rows |

## Part: core

| where | name | dtype | unit | meaning | source | licence | coverage |
|---|---|---|---|---|---|---|---|
| metabolite | id, name, compartment | string (8349) |  | MAM identifier, name, compartment letter | Human-GEM.yml | CC BY 4.0 | 100 % |
| metabolite | charge | float32 (8349) | elementary charge | net charge at pH 7.3 as used in the balances | Human-GEM.yml | CC BY 4.0 | 100 % |
| metabolite | formula | string (8349) |  | formula in this compartment | Human-GEM.yml | CC BY 4.0 | 99.92 % |
| metabolite | elements | int32 (8349, 25) | atoms | counts of 22 elements plus placeholders R, X, Y; zero row where the formula is unknown | derived from formula | CC BY 4.0 | 99.92 % |
| metabolite | metFrom | string (8349) |  | source database of the entry | Human-GEM.yml | CC BY 4.0 | 97.25 % |
| metabolite | metsNoComp, metBiGGID, metKEGGID, metHMDBID, metChEBIID, metPubChemID, metLipidMapsID, metEHMNID, metHepatoNET1ID, metRecon3DID, metMetaNetXID, metSmiles, metInChI, metSeedID, metHMR2ID, metRetired | string (8349), null when empty |  | cross-references, structures and earlier identifiers, verbatim | metabolites.tsv | CC BY 4.0 | 100; 82.3; 50.1; 49.1; 59.8; 66.2; 27.1; 17.0; 24.9; 96.9; 87.6; 84.0; 76.0; 48.6; 65.1; 98.1 % |
| metabolite | annotation_row | int64 (8349) |  | row in metabolites.tsv, needed to rebuild that file | metabolites.tsv | CC BY 4.0 | 100 % |
| metabolite | qc_structure_* (7 columns) | string |  | structure and model formula or charge disagree | qc_structure_consistency.csv | CC BY 4.0 | 0.57 % (48 rows) |
| metabolite | degree | int64 | reactions | number of reactions using it | derived | CC BY 4.0 | 100 % |
| compound | id, name, charge, charge_sign | string, string, float32, int8 (4096) |  | molecule without compartment; sign is -1, 0 or 1 | metabolites.tsv and Human-GEM.yml | CC BY 4.0 | 100 % |
| compound | formula, has_formula, formula_conflict | string, bool, bool |  | formula of the first compartment; conflict = compartments differ (1 compound) | Human-GEM.yml | CC BY 4.0 | 99.83 % |
| compound | metSmiles, metInChI, smiles_conflict | string, string, bool |  | structure; may be the neutral parent | metabolites.tsv | CC BY 4.0 | 80.9 %; 71.0 %; 100 % |
| compound | metBiGGID, metKEGGID, metHMDBID, metChEBIID, metPubChemID, metLipidMapsID, metMetaNetXID, metSeedID | string |  | cross-references that are equal in all compartments | metabolites.tsv | CC BY 4.0 | 74.2; 45.6; 42.1; 53.7; 60.4; 22.2; 87.5; 44.1 % |
| compound | elements, n_carbon, n_heavy | int32 (4096, 25), int32, int64 | atoms | composition; lipoprotein particles reach 9.6 million carbons, so use log1p as a model input | derived from formula | CC BY 4.0 | 99.83 % (use has_formula as mask) |
| compound | mw | float64 | g/mol | molecular weight; a lower limit when is_generic | derived from formula | CC BY 4.0 | 99.83 % |
| compound | is_generic, is_currency, n_compartments, n_reactions | bool, bool, int64, int32 |  | formula has R, X or Y (702 compounds); on a fixed list of 42 cofactors and inorganic ions; compartments; reactions | derived; the currency list is a judgement | CC BY 4.0 | 100 % |
| reaction | id, name, subsystem, rxnFrom | string (12677) |  | MAR identifier, name, pathway, source database | Human-GEM.yml | CC BY 4.0 | 100 % |
| reaction | lb, ub | float64 (12677) | mmol/gDW/h | bounds of the release | Human-GEM.yml | CC BY 4.0 | 100 % |
| reaction | objective, reversible, spontaneous, confidence_score | float64, bool, bool, float32 |  | objective coefficient (MAR13082 = 1); both directions allowed; needs no enzyme; curation score | Human-GEM.yml, reactions.tsv | CC BY 4.0 | 100 % |
| reaction | gpr, gpr_id, n_isozymes | string, int32, int64 |  | rule text; index of the distinct rule (-1 none); alternative enzymes | Human-GEM.yml | CC BY 4.0 | 59.3 % |
| reaction | ec, references, notes | string |  | EC numbers, literature, free notes, verbatim | Human-GEM.yml | CC BY 4.0 | 43.0; 45.6; 2.4 % |
| reaction | reaction_ec, reaction_reference, reaction_pmid | ptr int64 (12678) + values: 6598 text, 14431 text, 14039 int64 |  | the same as lists; 1,120 EC numbers and 2,930 PubMed ids are distinct | derived from Human-GEM.yml | CC BY 4.0 | EC 43.0 % of reactions; the other two not measured per reaction |
| reaction | rxnKEGGID, rxnBiGGID, rxnEHMNID, rxnHepatoNET1ID, rxnREACTOMEID, rxnRecon3DID, rxnMetaNetXID, rxnSeedID, rxnHMR2ID, rxnRatconID, rxnTCDBID, rxnRheaID, rxnRheaMasterID, rxnRetired, annotation_row | string; annotation_row int64 |  | cross-references and earlier identifiers, verbatim; row in reactions.tsv | reactions.tsv | CC BY 4.0 | 19.6; 75.2; 14.6; 17.9; 1.6; 96.2; 64.1; 22.2; 61.8; 62.2; 7.9; 12.5; 22.1; 98.3; 100 % |
| reaction | equation, equation_ids | string |  | readable equation with names, and with identifiers | derived | CC BY 4.0 | 100 % |
| reaction | type, sbo | string |  | chemical 6,311; transport 4,117; exchange 1,654; transport_coupled 486; pool_or_biomass 109; demand_or_sink 0. sbo equals the SBML term | derived; sbo checked against Human-GEM.xml | CC BY 4.0 | 100 % |
| reaction | n_substrates, n_products, n_compartments, compartments | int64 x3, bool (12677, 9) |  | reactant counts and compartments touched | derived | CC BY 4.0 | 100 % |
| reaction | mass_known, mass_balanced, mass_residual_da, element_residual, charge_residual | bool, bool, float64, float32 (12677, 25), float64 | Da, atoms, elementary charge | products minus substrates; mass_known is the mask | derived | CC BY 4.0 | 99.91 % for mass, 100 % for charge |
| reaction | dGm, dGm_sd, dGm_usable | float64, float64, bool | kJ/mol | transformed Gibbs energy at 1 mM and compartment pH; usable = sd below 1,000 | reactionDeltaG.tsv (eQuilibrator) | CC BY 4.0 | 28.3 % with a value, 24.7 % usable |
| reaction | dG_compartments, dG_type, dG_hash | string |  | compartments, method (single, proxy, multi), stoichiometry hash | reactionDeltaG.tsv | CC BY 4.0 | 28.3 % |
| reaction | macaw_* (6), qc_rev_* (8), qc_bal_* (3), qc_split_* (3), loop_exception_reason, reversibility_exception_reason | string |  | quality-control findings of the release; null = no finding | data/testResults and data/thermodynamics | CC BY 4.0 | 13.6; 0.63; 0.69; 0.21; 0.09; 0.08 % |
| gene | id, name, geneENSTID, geneENSPID, geneUniProtID, geneSymbols, geneEntrezID, geneNames, geneAliases, compartments, compDataSource, annotation_row | string; annotation_row int64 (2859) |  | Ensembl gene, symbol, transcripts, proteins, UniProt, Entrez, names, subcellular location and its source | Human-GEM.yml, genes.tsv | CC BY 4.0 | 100 % except ENSP 99.97, Entrez 99.97, aliases 84.1, compartments 98.6, compDataSource 98.6 % |
| gene | essential_geneSymbol, essential_<line>_class, _tasks, _growth for DLD1, GBM, HCT116, HELA, RPE1 | string |  | predicted essentiality in five cell lines against Hart 2015; '.' = gene not in that cell model | gene-essential.csv | CC BY 4.0 | 100 % rows; about 60 % with a real growth value |
| gene | liver_nTPM (proposed, not in core()) | float32 (2859) + mask | nTPM | expression used to close 421 reactions | Human Protein Atlas v26 consensus table | CC BY 4.0 | 99.9 % (2,857 genes; 504 below 1) |
| enzyme | id, genes, n_subunits, n_reactions | string, string, int64, int64 (2913) |  | one AND group: genes that act together (393 with more than one, largest 44) | derived from GPR rules | CC BY 4.0 | 100 % |
| protein | id, n_genes | string, int64 (2852) |  | UniProt accession; 6 are shared by several genes | genes.tsv | CC BY 4.0 | 100 % |
| compartment | id, name, pH | string, string, float64 (9) | pH | pH used for the energies; none for the inner mitochondrial compartment | Human-GEM.yml; estimateReactionDeltaG.py | CC BY 4.0 | 100 %; pH 88.9 % |
| subsystem | id | string (146) |  | pathway name, order of first appearance | Human-GEM.yml | CC BY 4.0 | 100 % |
| edge metabolite-substrate_of-reaction (26,956) and reaction-produces-metabolite (27,005) | edge_index, stoich, position | int64 (2, E), float64 (E), int16 (E) | mol per mol of reaction | positive coefficient; position in the source equation | Human-GEM.yml | CC BY 4.0 | 100 % |
| edges catalyses (22,112), part_of (6,783), encodes (2,864), belongs_to (12,677), form_of (8,349), located_in (8,349) | edge_index | int64 (2, E) |  | links without further attributes | Human-GEM.yml, metabolites.tsv, genes.tsv | CC BY 4.0 | 100 % |
| graph | gpr_tree ptr, value | int64 (1878), int32 (7732, 3) |  | tree of each distinct rule: kind (gene, AND, OR), gene, parent | derived | CC BY 4.0 | 100 % of 1,877 rules |
| graph | deprecated reactions and metabolites; history (68 curation tables); metadata with SHA-256 of every source file | string tables; history 7,912 x 11 |  | earlier identifiers and before/after values of curated fields | data/deprecatedIdentifiers, data/modelCuration | CC BY 4.0 | 100 % of cells |
| run | lb, ub | float64 (runs, 12683) | mmol/gDW/h | bounds actually sampled in each run | person22 of the lab | project | 100 % |
| run | status, loop_capable | int8, bool (runs, 12683) |  | 0 usable; closed: 1 release, 2 refinement, 3 liver setting, 4 gene expression, 5 mass balance; can run in a loop | liver() | project | 100 % |
| reaction | lb_refined, ub_refined, kind of the 6 added columns | float64 (12683), string | mmol/gDW/h | bounds after the 127 changes; added column is a reaction (2) or a total (4) | union22 of the lab | project | 100 % |
| total (new node type, 4) and edge reaction-counted_in-total (30) | name, reaction, coefficient | string, int64, float64 |  | measured sums as linear constraints, linked to their own flux column | union22 of the lab | project | 100 % |
| graph | bound_change: reaction, condition, stage, lb_old, ub_old, lb_new, ub_new, reason | table, 11,487 rows for 3 conditions | mmol/gDW/h | every changed bound in order, with its reason and PubMed ids where they exist | liver() | project | 100 % have a reason |

## Part: compounds

| where | name | dtype | unit | meaning | source | licence | coverage |
|---|---|---|---|---|---|---|---|
| compound | smiles | string |  | Canonical isomeric SMILES in the model's protonation state; * marks an R group | Human-GEM metSmiles, corrected; 37 from reactions, 9 MetaNetX | CC BY 4.0 | 82.0 % (3,358 of 4,096) |
| compound | inchikey | string |  | InChIKey of the final structure; empty for generic structures | RDKit | derived, CC BY 4.0 | 72.1 % (2,955) |
| compound | structure_class | string |  | identical, protons, generic, model formula generic, different, filled, missing | computed here | derived | 100 % |
| compound | structure_action | string |  | What was changed: protons added or removed, zwitterion moves, manual fix, acyl joined | computed here | derived | 100 % (empty means unchanged) |
| compound | structure_source | string |  | Human-GEM metSmiles, model reactions or MetaNetX | computed here | derived | 82.0 % |
| compound | geometry | int8 [4096] | code | 0 none, 1 single atom at origin, 2 ETKDGv3+MMFF94s, 3 ETKDGv3+UFF, 4 embedding only (unreliable) | RDKit 2026.09.3, seed 42 | derived | 81.9 % above 0 |
| compound | converged | bool [4096] |  | Force field minimisation converged | RDKit | derived | 99.3 % true among compounds with structure |
| compound | stereo_kept | nullable bool [4096] |  | Specified stereochemistry is still present in the 3D structure | RDKit | derived | 81.5 % (3,340); 2 are false |
| compound | stereo_centres, stereo_undefined | float64 [4096] each (store as int16 plus mask) | count | Stereocentres and how many are undefined, phosphorus excluded | RDKit | derived | 82.0 % |
| compound | n_carbon | int64 [4096] | count | Carbons in the model formula; for R/X formulas only the explicit part; -1 without formula | Human-GEM.yml formula | CC BY 4.0 | 8,342 of 8,349 metabolites have a formula; share of compounds not measured |
| compound | formula_generic | bool [4096] |  | Formula is empty or contains R, X or Y | Human-GEM.yml | CC BY 4.0 | 100 % |
| compound | n_carbon_structure, n_heavy, structure_charge | float64 [4096] each (store as int plus mask) | count; elementary charge | Carbons, heavy atoms and net charge of the structure, for checks against the model | RDKit | derived | 82.0 % |
| compound | mol_weight, exact_mass | float64 [4096] each | g/mol; Da | Average and monoisotopic mass; R groups count as zero, so mask generic compounds | RDKit | derived | 82.0 %; 72.1 % without generic |
| compound | logp_neutral | float64 [4096] | log10 | Crippen logP of the neutral parent; an estimate, not logD at pH 7.3 | RDKit | derived | 82.0 % |
| compound | tpsa | float64 [4096] | A^2 | Topological polar surface area of the ionised form | RDKit | derived | 82.0 % |
| compound | hbd, hba, rotatable, rings, aromatic_rings, fsp3 | float64 [4096] each (store counts as int16 plus mask) | count; fsp3 is a fraction | Hydrogen bond donors and acceptors, rotatable bonds, rings, aromatic rings, share of sp3 carbons | RDKit | derived | 82.0 % |
| compound | morgan | uint8 [4096,256] | bits | Morgan fingerprint, radius 2, 2,048 bits, chirality on, packed; all zero without structure, so use the structure mask | RDKit | derived | 82.0 % |
| compound | atom_ptr, bond_ptr | int64 [4097] each |  | Atoms of compound i are atom_ptr[i]:atom_ptr[i+1]; same for bonds | computed here | derived | 100 % |
| atom | z | int16 [214219], column 0 of atom | atomic number | Atomic number; 0 for an R group | RDKit | derived | 100 % of atoms |
| atom | formal_charge, is_aromatic, hybridisation, chirality, num_h, is_cap | int16 [214219,6], columns 1 to 6 of atom | code or count | Formal charge; aromatic flag; hybridisation 1 sp, 2 sp2, 3 sp3, 4 sp2d, 5 sp3d, 6 sp3d2, 0 other; chirality 1 CW, 2 CCW, 0 none; bonded hydrogens; R-group flag | RDKit | derived | 100 % of atoms |
| atom | partial_charge | float32 [214219] | elementary charge | MMFF94 partial charge; missing for metals and selenium | RDKit | derived | 98.7 % of atoms, 80.7 % of compounds complete |
| atom | pos | float32 [214219,3] | angstrom | Computed 3D conformer, not a measured structure; explicit hydrogens; NaN when geometry is 0 | RDKit ETKDGv3, MMFF94s with dielectric 80 | derived | 81.9 % of compounds |
| bond (ragged) | bond_index | int32 [216730,2] | local atom number | Atom pair of each bond, stored once; compound_graph adds the reverse | RDKit | derived | 100 % of bonds |
| bond (ragged) | order, stereo, is_conjugated, in_ring | int8 [216730,4] | code | Order 1, 2, 3, 4 aromatic, 5 dative; stereo 1 Z, 2 E, 0 none; two flags | RDKit | derived | 100 % of bonds |

## Part: proteins

| where | name | dtype | unit | meaning | source | licence | coverage |
|---|---|---|---|---|---|---|---|
| protein | uniprot | str, [2851] | accession | primary UniProt accession, the protein node key | genes.tsv geneUniProtID, split on ';' | CC BY 4.0 (UniProt) | 2851 of 2852 accessions served (99.96 %) |
| protein | uniprot_id, protein_name, alt_names, gene_symbol | str | text | entry name and recommended / alternative protein names | UniProt 2026_04 proteinDescription | CC BY 4.0 | protein_name 2851 (100 %) |
| protein | reviewed, protein_existence, annotation_score | bool, str, float32 | - | evidence quality of the entry, useful as a confidence weight | UniProt entryType / proteinExistence / annotationScore | CC BY 4.0 | 2851 (100 %); 2848 reviewed, 2831 at protein level |
| protein | sequence, length, mass_da, seq_crc64, seq_md5 | str, int32, int32, str, str | aa, dalton | canonical sequence with its checksums for provenance | UniProt sequence | CC BY 4.0 | 2851 (100 %); 1,668,987 residues in total |
| protein | ec | str (';' separated), [2851] | EC number | enzyme classification, joins to reactions.tsv ec-code | UniProt ecNumbers of all name blocks | CC BY 4.0 | 2154 (75.6 %), 1270 distinct |
| protein | rhea | str (';' separated) | RHEA id | the reactions this protein catalyses; the bridge to Human-GEM's Rhea column | UniProt CATALYTIC ACTIVITY reactionCrossReferences | CC BY 4.0 | 2138 (75.0 %), 5341 distinct ids |
| protein | catalytic_activity | str | text | readable reaction equations as annotated | UniProt CATALYTIC ACTIVITY reaction.name | CC BY 4.0 | 2442 (85.7 %) |
| protein | cofactor_chebi, cofactor_name | str (';' separated) | ChEBI id | cofactor identity, linkable to the compound nodes | UniProt COFACTOR cofactorCrossReference | CC BY 4.0 | 823 (28.9 %) |
| protein | function, subunit, subcellular_location, pathway, activity_regulation, disease_text | str | text | free text; candidates for a language-model embedding or for keyword features | UniProt comments | CC BY 4.0 | function 2796 (98.1 %), subunit 1981 (69.5 %), location 2604 (91.3 %), pathway 980, regulation 905, disease 1243 |
| protein | disease, mim | str (';' separated) | UniProt disease id, OMIM id | inherited-disease label; PAH carries DI-02159 and MIM 261600, 612349 | UniProt DISEASE diseaseAccession, MIM cross references | CC BY 4.0 | disease 1243 (43.6 %), MIM 2782 (97.6 %) |
| protein | kinetics | str (JSON) | Km in mM, Vmax in nmol/min/mg, kcat in s-1, as annotated | structured kinetic parameters with PubMed evidence; the only licensed per-isoenzyme kinetics in hand | UniProt BIOPHYSICOCHEMICAL PROPERTIES | CC BY 4.0 | 1048 (36.8 %) |
| protein | keywords | str (';' separated) | controlled vocabulary | a ready categorical feature, e.g. 'Allosteric enzyme', 'Iron', 'Disease variant' for PAH | UniProt keywords | CC BY 4.0 | 2851 (100 %) |
| protein | go, pfam, interpro, panther, prosite | str (';' separated) | accession | family and ontology membership; good one-hot or bag features | UniProt cross references | CC BY 4.0 | GO 2849, InterPro 2850, Pfam 2836, PANTHER 2847, PROSITE 1855 |
| protein | pdb, n_pdb, emdb, alphafold | str, int16 | entry id | which experimental and predicted structures exist | UniProt cross references | CC BY 4.0 | PDB on 1736 (60.9 %), 22,708 distinct entries; AlphaFoldDB 2817 (98.8 %); EMDB 689 |
| protein | brenda, sabio_rk, biocyc, chembl, drugbank, reactome, hgnc | str (';' separated) | accession | pointers to kinetics, pathway and drug resources, kept as ids, not values | UniProt cross references | CC BY 4.0 | BRENDA 1658, SABIO-RK 714, BioCyc 1039, ChEMBL 1699, DrugBank 1346, Reactome 2570, HGNC 2851 |
| protein | features | str (JSON list of [type, start, end, ligand/description]) | residue index (1-based) | residue-level annotation; expands to per-residue label vectors | UniProt features | CC BY 4.0 | Binding site 1600, Active site 1012, Domain 958, Natural variant 2238, Modified residue 1632, Transmembrane 1053, Glycosylation 769, Disulfide 440 |
| protein | has_structure, plddt_mean | bool, float32 | -, pLDDT 0-100 | whether a canonical model exists and how good it is overall | AlphaFold DB v6 | CC BY 4.0 (AlphaFold DB) | about 2812 of 2851 expected (98.6 %); measured median per-protein pLDDT 87.1 |
| protein | emb_prott5 | float16 [2851, 1024] with a bool mask | - | mean-pooled protein language-model vector; verified to equal the mean of the per-residue vectors | UniProt ProtT5 per-protein.h5, release 2026_04 | CC BY 4.0 | 2846 of 2852 (99.8 %) |
| residue | res_ptr | int64 [P+1] | index | CSR pointer: residues of protein i are res_ptr[i]:res_ptr[i+1] | derived | - | 100 % of proteins with a model |
| residue | res_xyz | float32 [1668987, 5, 3] (N, CA, C, O, CB) | angstrom | backbone and CB coordinates; 100 MB raw, 45 MB as int16 hundredths | AlphaFold DB v6 mmCIF _atom_site | CC BY 4.0 | N/CA/C/O 100 %, CB 92.2-93.2 % (glycine has none) |
| residue | res_plddt | float32 [1668987] | pLDDT 0-100 | per-residue confidence; must gate any use of the coordinates | AlphaFold DB v6 B-factor column | CC BY 4.0 | 100 % of modelled residues; 21.3 % below 70 |
| residue | res_aa | uint8 [1668987], index into a 23-symbol vocabulary | - | amino-acid identity; the vocabulary includes SEC for the 13 selenoproteins | AlphaFold DB label_comp_id | CC BY 4.0 | 100 % of modelled residues |
| residue | emb_prott5_residue | float16 [1668987, 1024], optional | - | per-residue language-model features; 3.42 GB for our subset | ftp.ebi.ac.uk per-residue.h5 (23.3 GB file, read by range) | CC BY 4.0 | same 2846 accessions (99.8 %) |
| gene | gene, symbol, entrez, ensp, enst, name, aliases, compartments, comp_source | str | - | the gene node as Human-GEM defines it | Human-GEM 2.2.0 genes.tsv | CC BY 4.0 (Human-GEM) | 2859 rows; symbol, Entrez, name 100 %, aliases 84 %, compartments 99 % |
| gene | hpa (nTPM matrix) and hpa_mask | float32 [2859, 51] + bool mask | nTPM | consensus tissue expression; the liver column gates the liver instance (2353 genes at nTPM >= 1) | HPA v26 rna_tissue_consensus.tsv.zip (local) | CC BY-SA 3.0 (stated by HPA; not re-verified this session) | 2857 of 2859 genes (99.93 %); 0.11 % of cells missing |
| edge (gene, encodes, protein) | shared_accession | bool | - | marks the 13 genes that map onto 4 shared accessions (7 USP17L genes share Q0WX57), so message passing does not treat them as distinct proteins | derived from genes.tsv | - | 100 % |

## Part: thermo

| where | name | dtype | unit | meaning | source | licence | coverage |
|---|---|---|---|---|---|---|---|
| graph | thermo_conditions | float32 [9 compartments, 3] | pH; mol/L; mV relative to cytosol | pH, ionic strength and potential of each compartment. Values used: pH as in the release; 0.25 M; e +30, m -155, l +19, others 0 | Release script (pH, ionic strength); Park 2016 (e, m); lysosome +19 mV has no source checked | facts | 9 of 9 |
| graph | thermo_T_pMg | float32 [2] | K; -log10 M | 298.15 K and pMg 3.0 | Release script; eQuilibrator defaults | facts | 100 % |
| compound | dGf0 | float32 [4096] | kJ/mol | Standard formation energy of the major microspecies at pH 7 | Component contribution (eQuilibrator) | CC BY 4.0 (parameters, database) | 38.4 % (1,574) |
| compound | dGf0_sd | float32 [4096] | kJ/mol | Standard error of dGf0 | Component contribution | CC BY 4.0 | 38.4 % |
| compound | dGf0_unspanned | float32 [4096] | none | Size of the part not covered by any data. Above 1e-6 the value is only usable in reactions where that part cancels (379 compounds) | Component contribution | CC BY 4.0 | 38.4 % |
| compound | dGf_cov_factor | float32 [4096, 590] | kJ/mol | U, where cov(dG of reactions) = (S U)(S U)^T; 9.7 MB | Computed here from cc_params.npz | CC BY 4.0 | 38.4 % |
| compound | eq_match, eq_id, eq_similarity | category, int64, float32 | none | How the molecule was matched (cross-reference, InChI, connectivity, name, proxy, or the reason for no match) | Computed here | own | 100 % (method or reason) |
| compound | thermo_basis | int8 [4096] | none | Measured in the training data (355) or group estimate (1,219) | Component contribution | CC BY 4.0 | 38.4 % |
| compound | pka, pka_ptr | float32 [4779], int64 [4097] | none | Predicted pKa values as a ragged list, at most 8 per compound | eQuilibrator database (ChemAxon predictions) | CC BY 4.0 | 33.6 % (1,375) |
| compound | microspecies (z, nH, nMg, ddG_over_RT), ms_ptr | float32 [7150, 4], int64 [4097] | ddG in units of RT | Protonation and Mg2+ forms; allows recomputing any pH, ionic strength or pMg | eQuilibrator database | CC BY 4.0 | 38.4 % |
| metabolite | dGf_prime | float32 [8349] | kJ/mol | Transformed formation energy at the pH and ionic strength of the compartment; no electrical term | Computed here | CC BY 4.0 | 45.0 % (3,757) |
| metabolite | mean_bound_H, mean_bound_Mg, mean_charge | float32 [8349, 3] | count; count; e | Average protons, magnesium and charge at the compartment's conditions. Differs from the model charge by more than 0.5 in 10.7 % of matched nodes | Computed here | CC BY 4.0 | 45.0 % |
| metabolite | conc_min, conc_max, conc_source, conc_measured | float32 x2, category, bool | mol/L | Concentration range; default 1 uM-10 mM with conc_measured = false | Koenig 2012; COBRA Toolbox tables (HMDB 2015) | CC BY (Koenig); COBRA and HMDB terms to confirm | 465 extracellular compounds; 36 compounds in Koenig; 21 cofactor nodes; the rest default |
| reaction | dG0_prime | float32 [12683] | kJ/mol | Standard transformed energy in the written direction, including pH and electrical terms | Computed here; release for 909 more | CC BY 4.0 | 55.0 % own; 62.2 % with release |
| reaction | dG_proton_term, dG_electric_term | float32 [12683, 2] | kJ/mol | Parts of dG0_prime due to the pH difference and the membrane potential; zero inside one compartment | Computed here | own | 55.0 % |
| reaction | charge_moved | float32 [12683, 9] | e | Net charge arriving in each compartment | Human-GEM charges and stoichiometry | Human-GEM licence (not checked here) | stored for all estimated multi-compartment reactions |
| reaction | dGm_prime | float32 [12683] | kJ/mol | Energy with all reactants at 1 mM | Computed here; release | CC BY 4.0 | 62.2 % with release |
| reaction | dG_sd | float32 [12683] | kJ/mol | Standard error with covariance; zero for pure transport | Computed here; release | CC BY 4.0 | 62.2 % with release |
| reaction | dG_min, dG_max | float32 [12683, 2] | kJ/mol | Range over the concentration limits, widened by 1.96 sd | Computed here | own | 55.0 % own; 62.2 % with release |
| reaction | log10_Keq | float32 [12683] | none | log10 of the apparent equilibrium constant (includes the membrane term); store the log to avoid overflow | Computed here | own | 55.0 % own |
| reaction | ln_reversibility_index | float32 [12683] | none | 2/N x dGm/RT, with N the sum of absolute coefficients without H2O and H+ | Noor 2012 definition as used in the release's reversibilityTest.py | own | 54.9 % own |
| reaction | dG_mask, dG_source, dG_basis, dG_skip_reason | bool, category x3 | none | Whether a usable value exists; own or release; exact, measured or group; why it is missing | Computed here | own | 100 % |
| reaction | dG_flag_bound_cofactor, dG_flag_proxy, dG_flag_exception | bool x3 | none | FAD/FMN/ubiquinone couple treated as free; isomer used; listed in reversibilityExceptions.tsv. Do not set directions when any is true | Computed here and Human-GEM | Human-GEM licence (not checked here) | 100 % |
| reaction | dGm_release, sd_release | float32 [12683, 2] | kJ/mol | Original release values, masked when sd is above 100 | reactionDeltaG.tsv, Human-GEM 2.2.0 | Human-GEM licence (not checked here) | 24.7 % valid (3,130); 28.3 % listed (3,583) |

## Part: descriptions

| where | name | dtype | unit | meaning | source | licence | coverage |
|---|---|---|---|---|---|---|---|
| compound | chebi | string, ';' separated |  | Current primary ChEBI id; secondary ids already replaced | Human-GEM metabolites.tsv, ChEBI 258, MetaNetX | CC BY 4.0 | 2,692 of 4,096 (65.7 %); 2,200 from the release |
| compound | chebi_from | string |  | release, or the route that filled the id | computed | CC BY 4.0 | 2,692 of 4,096 |
| compound | chebi_name | string |  | ChEBI name | ChEBI 258 | CC BY 4.0 | 2,692 of 4,096 |
| compound | chebi_stars | string (cast to int8) | stars | ChEBI curation level | ChEBI 258 | CC BY 4.0 | 2,692 of 4,096 |
| compound | definition | string |  | ChEBI definition | ChEBI 258 | CC BY 4.0 | 1,892 of 4,096 (46.2 %) |
| compound | definition_from | string |  | itself, or the conjugate acid or base it was borrowed from | computed | CC BY 4.0 | 1,892 of 4,096 |
| compound | roles | string, '; ' separated |  | ChEBI roles, e.g. cofactor or human metabolite | ChEBI 258 | CC BY 4.0 | 1,627 of 4,096 (39.7 %) |
| compound | roles_from | string |  | itself, or conjugate acid or base | computed | CC BY 4.0 | 1,627 of 4,096 |
| compound | chebi_parents | string, '; ' separated |  | Names of the direct parent classes | ChEBI 258 | CC BY 4.0 | 2,692 of 4,096 |
| compound | metanetx | string, ';' separated |  | Current MetaNetX chemical id(s) | Human-GEM, MetaNetX | CC BY 4.0 | 3,848 of 4,096 (93.9 %); 3,582 from the release |
| compound | metanetx_from | string |  | release, or the name space that filled the id | computed | CC BY 4.0 | 3,848 of 4,096 |
| reaction | ec | string, ';' separated |  | EC numbers, obsolete ones replaced | Human-GEM YAML, ENZYME | CC BY 4.0 | 5,448 of 12,677 (43.0 %) |
| reaction | enzyme_name | string |  | Accepted enzyme name(s) | ENZYME via UniProt RDF | CC BY 4.0 | 5,444 of 12,677 (42.9 %) |
| reaction | enzyme_comment | string |  | Description of the enzyme activity | ENZYME via UniProt RDF | CC BY 4.0 | 4,646 of 12,677 (36.6 %) |
| reaction | rhea | string, ';' separated |  | Rhea master id | Human-GEM, Rhea | CC BY 4.0 | 2,801 of 12,677 (22.1 %) |
| reaction | rhea_equation | string |  | Curated balanced equation with names | Rhea | CC BY 4.0 | 2,801 of 12,677 |
| reaction | reactome | string |  | Reactome stable id without version | Human-GEM, Reactome 99 | CC0 / CC BY 4.0 | 196 of 12,677 (1.5 %) |
| reaction | reactome_name | string |  | Reactome event name | Reactome 99 | CC0 / CC BY 4.0 | 196 of 12,677 |
| reaction | reactome_summation | string |  | Paragraph describing the event | Reactome 99 | CC BY 4.0 | 196 of 12,677 |
| reaction | release_note | string |  | Curators' note in the release | Human-GEM YAML | CC BY 4.0 | 308 of 12,677 (2.4 %) |
| gene | summary | string |  | Description of the gene and its product | NCBI Gene | NCBI places no restriction; OMIM rows are copyrighted | 2,856 of 2,859 (99.9 %) |
| gene | summary_source | string |  | RefSeq, Alliance of Genome Resources or OMIM | NCBI Gene | NCBI places no restriction | 2,856 of 2,859 |
| gene | summary_public | bool |  | True when the text may enter the public version (source is not OMIM) | computed | CC BY 4.0 | true for 2,693 of 2,859 |
| gene (long table gene_go) | go, aspect, evidence, experimental | string x3, bool |  | GO term, branch, evidence code, experimental evidence flag | Gene Ontology annotations 2026-05-21 | CC BY 4.0 | 51,457 rows; 2,856 of 2,859 genes |
| graph (table go_term) | go_name, go_definition | string x2 |  | Name and definition of each term used | GO via UniProt RDF | CC BY 4.0 | 9,102 of 9,102 terms |
| gene (long table gene_disease) | disease, disease_name, relation, status, source | string x5 |  | Disease id (ORPHA or MONDO), name, type of link, ClinGen class, source | Orphadata 2026-12, ClinGen 2026-12-25 | CC BY 4.0 / CC0 | 2,903 rows; 1,201 of 2,859 genes (42.0 %) |
| gene (long table gene_disease) | disease_definition | string |  | Orphanet definition of the disorder | Orphadata product 1 | CC BY 4.0 | 1,598 of 2,903 rows |
| graph (table identifier_status) | namespace, id, status, replacement | string x4 |  | Whether each release id is current, secondary, replaced or missing | ChEBI, MetaNetX, Rhea, ENZYME, Reactome | CC BY 4.0 | 16,236 ids checked |

## Part: flux

| where | name | dtype | unit | meaning | source | licence | coverage |
|---|---|---|---|---|---|---|---|
| constraint node (new type, 4) | name | text, Parquet | none | Linear totals imposed on the liver model | refined liver instance (union22) | project | 100 % |
| edge (metabolite, substrate_of, reaction) | stoich | float64 [26962] | mol per mol of reaction | Coefficient, negative | Human-GEM 2.2.0 plus 2 added reactions | licence of Human-GEM (not checked here) | 100 % |
| edge (reaction, produces, metabolite) | stoich | float64 [27011] | mol per mol of reaction | Coefficient, positive | Human-GEM 2.2.0 plus 2 added reactions | licence of Human-GEM (not checked here) | 100 % |
| edge (reaction, enters, constraint) | stoich | float64 [34] | weight in the total | Signed weight of the reaction in the total | refined liver instance | project | 100 % |
| reaction | is_added | bool [12683] | none | One of the 6 columns that are not in Human-GEM | refined liver instance | project | 100 % |
| reaction | is_active | bool [12683] | none | Carries flux in at least one draw of any run | all draws of all runs | project | 100 %; 5,307 true in 12 runs |
| reaction | in_loop | bool [12683] | none | Can run in an internal cycle; its flux was replaced by the loop-free solution | loopset | project | 100 %; 1,838 true |
| reaction | input_condition_share | float32 [12683] | share of people | Share of people whose window depends on the condition | person22 bounds | project | 100 %; 9 at 1.0, 15 above 0 |
| reaction | is_input | bool [12683] | none | Window set from data, differing between conditions or people | person22 bounds | project | 100 %; 28 true |
| reaction | coupled_r2 | float32 [12683] | 0 to 1 | Variance explained linearly by the nine condition inputs; flag is_coupled_to_input at 0.9 | draws of the training people | project | 100 %; 16 non-input reactions at 0.9 or more |
| reaction, per split | scale_s, scale_mean, scale_sd | float64 3 x [12683] | mmol/gDW/h; none; none | x = (asinh(v/s) - mean)/sd | training people only | project | 100 % (floors 1e-6 and 0.05) |
| run | flux | float32 [draws, active reactions] | mmol per gram dry liver per hour | Loop-free sampled fluxes; uptake through an exchange is negative | sample2, then completeall | project | 100 % |
| run | active | int64 [about 5,300] | reaction row | Reaction row of every flux column; the other reactions are exactly zero | active_mask | project | 100 % |
| run | flux_uniform_loops | float32 [draws, 1838] | mmol per gram dry liver per hour | With flux it rebuilds the original uniform draw | sample2 before loop removal | project | 100 %; optional file |
| run | loop_rows | int64 [1838] | reaction row | Reaction row of the columns of flux_uniform_loops | loopset | project | 100 % |
| run | lb, ub | float64 2 x [12683] | mmol per gram dry liver per hour | Exact bounds given to the sampler | person22 | project | 100 % |
| run | run_id, person, condition, seed, variant, split | text or int, Parquet | none | Identity of the run and its side of the split | run table | project | 100 % |
| reaction, distribution view | flux_mean, flux_sd, flux_quantiles, p_forward, p_reverse, p_active | float32 [12683], quantiles [12683, 5] | mmol/gDW/h; shares 0 to 1 | Summaries of a run; a direction counts above 1e-9 | computed from flux | project | 100 % |
| the three stoichiometric edge types, computed on load | edge_flux | float32 [edges] or [edges, draws] | mmol/gDW/h | stoich x flux: negative takes the metabolite away, positive makes it | EdgeFlux transform | project | 100 % |

## Part: formats

| where | name | dtype | unit | meaning | source | licence | coverage |
|---|---|---|---|---|---|---|---|
| all node types | num_nodes | int64 (1,) | count | Always stored explicitly, so PyG never has to guess it | Human-GEM.yml plus the 6 added liver columns | as Human-GEM | 100 % of the 7 types built; protein not built here |
| metabolite-substrate_of-reaction | edge_index | int64 (2, 26956) | row numbers | Metabolite consumed by reaction in its written direction. Edges of the added liver reactions are not included in this count | Human-GEM.yml metabolites | as Human-GEM | 100 % |
| metabolite-substrate_of-reaction | stoich | float64 (26956,) on disk, float32 in PyG | stoichiometric coefficient, positive | Absolute coefficient; the relation gives the sign | Human-GEM.yml metabolites | as Human-GEM | 100 % |
| reaction-produces-metabolite | edge_index | int64 (2, 27005) | row numbers | Metabolite produced by reaction | Human-GEM.yml metabolites | as Human-GEM | 100 % |
| reaction-produces-metabolite | stoich | float64 (27005,) on disk, float32 in PyG | stoichiometric coefficient, positive | Absolute coefficient | Human-GEM.yml metabolites | as Human-GEM | 100 % |
| metabolite-form_of-compound | edge_index | int64 (2, 8349) | row numbers | Links a molecule in a compartment to the molecule itself | metabolite id without its compartment letter | as Human-GEM | 100 % |
| metabolite-located_in-compartment | edge_index | int64 (2, 8349) | row numbers | Compartment of each metabolite | Human-GEM.yml compartment | as Human-GEM | 100 % |
| enzyme-catalyses-reaction | edge_index | int64 (2, 22112) | row numbers | One edge per alternative gene set | gene_reaction_rule expanded into AND groups | as Human-GEM | 7,512 of 12,677 reactions have a rule |
| gene-part_of-enzyme | edge_index | int64 (2, 6783) | row numbers | Genes that must act together | gene_reaction_rule expanded into AND groups | as Human-GEM | 100 % of the 2,913 gene sets |
| gene-encodes-protein | edge_index | int64 (2, E) | row numbers | Gene to UniProt accession | genes.tsv UniProt column | as Human-GEM | not measured (edges not built here) |
| reaction-belongs_to-subsystem | edge_index | int64 (2, 12677) | row numbers | Subsystem membership | Human-GEM.yml subsystem | as Human-GEM | 100 % of model reactions, 146 subsystems |
| any node or edge type with gaps | <attribute>_mask | bool (N,) | none | True where the value is known; the value itself is NaN or -1 where unknown | derived | project licence | 100 % by construction |
| atom | ragged/compound/atom_ptr, atom_z, atom_pos | int64 (4097,), int64 (A,), float32 (A, 3) | positions in angstrom | Atoms of compound i are rows ptr[i] to ptr[i+1] | structure step of the project | depends on the structure source | not measured (reader tested on 2 synthetic molecules) |
| atom | ragged/compound/bond_ptr, bond_ends | int64 (4097,), int64 (B, 2) | atom numbers local to the molecule | Bonds of compound i. Named bond_ends, not *_index, to avoid PyG's automatic shifting | structure step of the project | depends on the structure source | not measured |
| residue | ragged/protein/residue_ptr, residue_type, residue_pos, residue_plddt | int64 (P+1,), int8 (R,), float32 (R, 3), float32 (R,) | angstrom; pLDDT 0-100 | C-alpha trace and confidence of each protein | AlphaFold DB version 6 | to be confirmed by the protein step | not measured |
| run | flux | float32 (10240, 12683), draws x reactions | flux unit of the liver model, to be written in the file metadata | One row per sampled flux distribution, columns in reaction order | project sampler | project licence | 100 % |
| run | run_id, person, condition, seed, variant, file, sha256 | Parquet columns (string, int64) | none | Table of runs; run_id is the row number and the file number | project sampler | project licence | 100 % by construction |
| reaction | flux_mean, flux_sd, flux_q05, flux_q50, flux_q95 | float32 (12683, runs) | flux unit of the liver model | Small summary that can live in graph.safetensors and in HeteroData | derived from the flux files | project licence | 100 % by construction |
