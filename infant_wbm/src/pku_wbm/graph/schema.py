"""What every attribute of the results graph is: meaning, unit, source, licence and role.

One meaning for each: RULES for the tensors, where the first pattern that matches the whole name wins, and _TABLES for the columns of the
tables. An attribute that neither describes stops the build. Roles:

    input      may be given to a model; the same in every run
    condition  known before the sampling and different in every run: may be given to a model that is told which run it looks at
    target     computed from the sampled fluxes: the answer, never an input
    info       identifiers, texts, bookkeeping and pointers
"""

from __future__ import annotations

import re
from dataclasses import dataclass


@dataclass(frozen=True)
class Source:
    name: str
    version: str
    licence: str
    url: str
    credit: str


SOURCES: dict[str, Source] = {
    "gem": Source("Human-GEM", "2.2.0, commit 142eb12c", "CC BY 4.0", "https://github.com/SysBioChalmers/Human-GEM",
                  "Robinson et al., Sci Signal 13:eaaz1482 (2020), and the Human-GEM community"),
    "study": Source("This study", "infant_wbm of this repository", "CC BY 4.0", "",
                    "Sampling of Human-GEM as a healthy and a PKU liver, December 2026"),
    "hpa": Source("Human Protein Atlas", "26, consensus tissue expression", "CC BY 4.0", "https://www.proteinatlas.org",
                  "Uhlen et al., Science 347:1260419 (2015); proteinatlas.org. Third-party parts may carry other terms"),
    "uniprot": Source("UniProtKB", "2026_04", "CC BY 4.0", "https://www.uniprot.org", "The UniProt Consortium"),
    "prott5": Source("UniProt ProtT5 vectors", "2026_04", "CC BY 4.0", "https://www.uniprot.org/help/embeddings",
                     "The UniProt Consortium; ProtTrans, Elnaggar et al., IEEE TPAMI (2022)"),
    "alphafold": Source("AlphaFold DB", "v6", "CC BY 4.0", "https://alphafold.ebi.ac.uk",
                        "Jumper et al., Nature 596:583 (2021); Varadi et al., Nucleic Acids Res (2024)"),
    "pdb": Source("Protein Data Bank", "6N1K, 6HYC", "CC0 1.0", "https://www.rcsb.org", "wwPDB"),
    "rdkit": Source("RDKit on the structures of Human-GEM", "see the table part", "CC BY 4.0", "https://www.rdkit.org",
                    "Computed here with RDKit from the SMILES of Human-GEM"),
    "eq": Source("eQuilibrator", "0.8.1, reduced database", "MIT", "https://equilibrator.weizmann.ac.il",
                 "Beber et al., Nucleic Acids Res 50:D603 (2022). Its pKa values are ChemAxon predictions; their terms were not checked"),
    "chebi": Source("ChEBI", "258", "CC BY 4.0", "https://www.ebi.ac.uk/chebi", "Hastings et al., Nucleic Acids Res 44:D1214 (2016)"),
    "metanetx": Source("MetaNetX", "answers of the date in the table part", "CC BY 4.0", "https://www.metanetx.org",
                       "Moretti et al., Nucleic Acids Res 49:D570 (2021)"),
    "enzyme": Source("ENZYME", "as distributed by UniProt 2026_04", "CC BY 4.0", "https://enzyme.expasy.org",
                     "Bairoch, Nucleic Acids Res 28:304 (2000)"),
    "rhea": Source("Rhea", "answers of the date in the table part", "CC BY 4.0", "https://www.rhea-db.org",
                   "Bansal et al., Nucleic Acids Res 50:D693 (2022)"),
    "reactome": Source("Reactome", "answers of the date in the table part", "CC0 1.0", "https://reactome.org", "Reactome"),
    "go": Source("Gene Ontology", "as distributed by UniProt 2026_04; human annotations", "CC BY 4.0", "https://geneontology.org",
                 "The Gene Ontology Consortium"),
    "ncbi": Source("NCBI Gene", "gene_summary of December 2026", "public domain, except the rows with summary_public = 0",
                   "https://www.ncbi.nlm.nih.gov/gene", "NCBI Gene"),
    "disease": Source("Orphadata and ClinGen", "products 1 and 6; gene validity, December 2026", "CC BY 4.0; CC0 1.0",
                      "https://www.orphadata.com", "Orphadata (Orphanet, INSERM); ClinGen"),
}

# (pattern, role, unit, source, meaning) of the tensors; "columns: runs" means one column per row of the table run
RULES: list[tuple[str, str, str, str, str]] = [
    # sizes and edges
    (r"num_nodes/.*", "info", "nodes", "study", "number of nodes of the type"),
    (r"edge/metabolite/substrate_of/reaction/stoich", "input", "molecules per reaction", "gem", "negative entry of the stoichiometric matrix S: minus the molecules used when the reaction runs once"),
    (r"edge/reaction/produces/metabolite/stoich", "input", "molecules per reaction", "gem", "positive entry of S: the molecules made when the reaction runs once"),
    (r"edge/reaction/enters/constraint/stoich", "input", "per reaction", "study", "coefficient of a flux in a linear total; the flux of the total itself has -1"),
    (r"edge/.*/position", "info", "", "gem", "place of the metabolite in the equation of the model file, from 0; 0 in the added reactions"),
    (r"edge/gene/encodes/protein/shared_accession", "input", "", "gem", "the UniProt accession belongs to several genes"),
    (r"edge/reaction/enters/constraint/edge_index", "input", "", "study", "row 0: the reaction; row 1: the total that it enters"),
    (r"edge/metabolite/substrate_of/reaction/edge_index", "input", "", "gem", "row 0: the metabolite; row 1: the reaction that uses it"),
    (r"edge/reaction/produces/metabolite/edge_index", "input", "", "gem", "row 0: the reaction; row 1: the metabolite that it makes"),
    (r"edge/reaction/belongs_to/subsystem/edge_index", "input", "", "gem", "row 0: the reaction; row 1: its pathway"),
    (r"edge/metabolite/form_of/compound/edge_index", "input", "", "gem", "row 0: the metabolite; row 1: its compound"),
    (r"edge/metabolite/located_in/compartment/edge_index", "input", "", "gem", "row 0: the metabolite; row 1: its compartment"),
    (r"edge/enzyme/catalyses/reaction/edge_index", "input", "", "gem", "row 0: the enzyme; row 1: a reaction that it alone can catalyse"),
    (r"edge/gene/part_of/enzyme/edge_index", "input", "", "gem", "row 0: the gene; row 1: an enzyme that needs it"),
    (r"edge/gene/encodes/protein/edge_index", "input", "", "gem", "row 0: the gene; row 1: its protein"),
    # reactions: what comes from the sampling or was fixed for it
    (r"node/reaction/flux_mean", "target", "mmol/gDW/h", "study", "mean of the draws of each run (columns: runs)"),
    (r"node/reaction/flux_sd", "target", "mmol/gDW/h", "study", "standard deviation of the draws of each run (columns: runs)"),
    (r"node/reaction/flux_quantiles", "target", "mmol/gDW/h", "study", "quantiles of the draws of each run (axis 1: runs; axis 2: 5, 25, 50, 75 and 95 %)"),
    (r"node/reaction/p_forward", "target", "share", "study", "share of the draws with a flux above 1e-9 (columns: runs)"),
    (r"node/reaction/p_reverse", "target", "share", "study", "share of the draws with a flux below -1e-9 (columns: runs)"),
    (r"node/reaction/flux_ess", "target", "draws", "study", "effective number of independent draws (columns: runs); unknown for a flux that never moves, for a remade loop flux that fewer than 1 % of the draws use, and for the totals of HepG2"),
    (r"node/reaction/flux_rhat", "target", "", "study", "convergence factor R-hat, 1 when the chains agree (columns: runs); unknown where flux_ess is"),
    (r"node/reaction/lb_run", "condition", "mmol/gDW/h", "study", "lower bound given to the sampler (columns: runs); with ub_run it tells healthy from PKU by itself; unknown where the network of the run lacks the reaction"),
    (r"node/reaction/ub_run", "condition", "mmol/gDW/h", "study", "upper bound given to the sampler (columns: runs); with lb_run it tells healthy from PKU by itself; unknown where the network of the run lacks the reaction"),
    (r"node/reaction/status_run", "target", "code", "study", "why the reaction can or cannot carry flux in each run (labels in vocab); code 6 is read from the draws"),
    (r"node/reaction/is_active", "target", "", "study", "carries flux in some draw of some run"),
    (r"node/reaction/in_loop", "target", "", "study", "can run in a loop in some run: its flux was set to the smallest equivalent one, except in the runs with a total_flux_cap"),
    (r"node/reaction/is_input_run", "info", "", "study", "the flux was held in a narrow window around one value in that run (columns: runs): there it is not a prediction"),
    (r"node/reaction/is_input", "info", "", "study", "held in a narrow window in some run of the liver; for HepG2, which has others, see is_input_run"),
    (r"node/reaction/lb_refined", "input", "mmol/gDW/h", "study", "lower bound after the corrections, before the liver setting"),
    (r"node/reaction/ub_refined", "input", "mmol/gDW/h", "study", "upper bound after the corrections, before the liver setting"),
    (r"node/reaction/is_added", "input", "", "study", "added by this study: not in Human-GEM"),
    # reactions: Human-GEM
    (r"node/reaction/lb", "input", "mmol/gDW/h", "gem", "lower bound of the release"),
    (r"node/reaction/ub", "input", "mmol/gDW/h", "gem", "upper bound of the release"),
    (r"node/reaction/objective", "input", "", "gem", "coefficient of the reaction in the objective of the release"),
    (r"node/reaction/reversible", "input", "", "gem", "the release allows both directions: lb < 0 < ub"),
    (r"node/reaction/spontaneous", "input", "", "gem", "needs no enzyme, according to the release"),
    (r"node/reaction/confidence_score", "input", "", "gem", "score of the curators of the release, 2 or 4; 0 in the source is read as not evaluated"),
    (r"node/reaction/gpr_id", "info", "row", "gem", "number k of the gene rule: its tree is in rows tree_ptr[k] to tree_ptr[k + 1] - 1 of ragged/gpr/tree"),
    (r"node/reaction/n_isozymes", "input", "enzymes", "gem", "enzymes that can catalyse the reaction, each on its own"),
    (r"node/reaction/n_substrates", "input", "metabolites", "gem", "metabolites with a negative coefficient"),
    (r"node/reaction/n_products", "input", "metabolites", "gem", "metabolites with a positive coefficient"),
    (r"node/reaction/n_compartments", "input", "compartments", "gem", "compartments of its metabolites"),
    (r"node/reaction/type_code", "input", "code", "gem", "kind of reaction (labels in vocab; 0 = unknown)"),
    (r"node/reaction/sbo_code", "input", "code", "gem", "term of the Systems Biology Ontology (labels in vocab; 0 = unknown)"),
    (r"node/reaction/compartment_flags", "input", "", "gem", "one column per compartment (labels in vocab): 1 if some metabolite of the reaction is there"),
    (r"node/reaction/mass_known", "input", "", "gem", "every metabolite of the reaction has a formula"),
    (r"node/reaction/mass_balanced", "input", "", "gem", "every metabolite has a formula, and each element and group balances"),
    (r"node/reaction/mass_residual_da", "input", "Da per reaction", "gem", "mass of the products minus the substrates; unknown when a formula is missing"),
    (r"node/reaction/element_residual", "input", "atoms per reaction", "gem", "atoms of the products minus the substrates (columns: elements); unknown when a formula is missing"),
    (r"node/reaction/charge_residual", "input", "elementary charge per reaction", "gem", "charge of the products minus the substrates"),
    # energies
    (r"node/reaction/dGm_release", "input", "kJ/mol", "gem", "transformed reaction energy with every reactant at 1 mM, as published with the model"),
    (r"node/reaction/dGm_release_sd", "input", "kJ/mol", "gem", "standard error of dGm_release, as published"),
    (r"node/reaction/dGm_release_usable", "input", "", "gem", "dGm_release_sd is below 1,000 kJ/mol"),
    (r"node/reaction/dGm_best", "input", "kJ/mol", "eq", "energy at 1 mM: dGm_prime where it exists, otherwise dGm_release if its error is below 100 kJ/mol"),
    (r"node/reaction/dGm_best_sd", "input", "kJ/mol", "eq", "standard error of dGm_best"),
    (r"node/reaction/dGm_best_source_code", "input", "code", "eq", "origin of dGm_best: own or release (labels in vocab; 0 = unknown)"),
    (r"node/reaction/dG0_prime", "input", "kJ/mol", "eq", "transformed reaction energy with every reactant at 1 M, at the pH, ionic strength and potential of each compartment, 298.15 K"),
    (r"node/reaction/dGm_prime", "input", "kJ/mol", "eq", "transformed reaction energy with every reactant at 1 mM, in the conditions of dG0_prime"),
    (r"node/reaction/dG_sd", "input", "kJ/mol", "eq", "standard error of the estimate"),
    (r"node/reaction/dG_min", "input", "kJ/mol", "eq", "least energy for concentrations from 1 uM to 10 mM, less 1.96 standard errors"),
    (r"node/reaction/dG_max", "input", "kJ/mol", "eq", "greatest energy for concentrations from 1 uM to 10 mM, plus 1.96 standard errors"),
    (r"node/reaction/dG_proton_term", "input", "kJ/mol", "eq", "part of dG0_prime due to protons in places of different pH; 0 inside one compartment"),
    (r"node/reaction/dG_electric_term", "input", "kJ/mol", "eq", "part of dG0_prime due to charge that crosses a potential; 0 inside one compartment"),
    (r"node/reaction/log10_Keq", "input", "", "eq", "decimal logarithm of the apparent equilibrium constant"),
    (r"node/reaction/ln_gamma", "input", "", "eq", "natural logarithm of the reversibility index at 1 mM: far from 0 the direction is fixed"),
    (r"node/reaction/charge_moved", "input", "elementary charge per reaction", "eq", "sum of charge times coefficient over the metabolites of each compartment (columns: compartment_flags); 0 inside one compartment"),
    (r"node/reaction/dG_flag_bound_cofactor", "input", "", "eq", "FAD, FMN or ubiquinone takes part: the estimate treats it as free in water. Do not fix a direction with it"),
    (r"node/reaction/dG_flag_proxy", "input", "", "eq", "an isomer stands in for a compound that changes. Do not fix a direction with it"),
    (r"node/compound/dGf0", "input", "kJ/mol", "eq", "energy of formation of the reference form, before the conditions of a compartment"),
    (r"node/compound/dGf0_sd", "input", "kJ/mol", "eq", "standard error of dGf0"),
    (r"node/compound/dGf0_unspanned", "input", "", "eq", "length of the part of the compound that no measurement determines; it must cancel in a reaction"),
    (r"node/compound/z_major_pH7", "input", "elementary charge", "eq", "charge of the main form at pH 7"),
    (r"node/compound/eq_similarity", "input", "", "eq", "1 = the same molecule; below 1 = Tanimoto similarity of the isomer used in its place"),
    (r"node/metabolite/dGf_prime", "input", "kJ/mol", "eq", "transformed energy of formation at the pH and ionic strength of the compartment"),
    (r"node/metabolite/mean_bound_H", "input", "protons per molecule", "eq", "mean number of hydrogens over the forms present in the compartment"),
    (r"node/metabolite/mean_bound_Mg", "input", "ions per molecule", "eq", "mean number of magnesium ions bound, over the forms present in the compartment"),
    (r"node/metabolite/mean_charge", "input", "elementary charge", "eq", "mean charge over the forms present in the compartment; not the charge of the model"),
    (r"ragged/compound/pka_ptr", "info", "row", "eq", "pointers per compound into pka"),
    (r"ragged/compound/pka", "input", "pKa", "eq", "acid constants of the compound"),
    (r"ragged/compound/microspecies_ptr", "info", "row", "eq", "pointers per compound into microspecies"),
    (r"ragged/compound/microspecies", "input", "see columns", "eq", "one row per form: charge, hydrogens, magnesium ions, energy relative to the reference form over RT, 1 for the main form at pH 7"),
    (r"ragged/compound/dGf_cov_factor", "input", "kJ/mol", "eq", "row U_c of each compound: the covariance of two reaction energies with coefficients a and b is (sum_c a_c U_c) . (sum_c b_c U_c); 0 where dGf0 is unknown"),
    (r"node/compartment/conditions", "input", "pH; M; mV", "eq", "pH, ionic strength and electric potential relative to the cytosol, used for the energies"),
    # molecules
    (r"node/metabolite/charge", "input", "elementary charge", "gem", "net charge in the model, used in the balances"),
    (r"node/compound/charge", "input", "elementary charge", "gem", "net charge in the model, the same in every compartment"),
    (r"node/compound/charge_sign", "input", "", "gem", "sign of the charge: -1, 0 or 1"),
    (r"node/(metabolite|compound)/n_carbon", "input", "atoms", "gem", "carbon atoms of the formula, without those of an unspecified group; unknown if only such a group could hold them. Use log1p"),
    (r"node/(metabolite|compound)/elements", "input", "atoms", "gem", "atoms of each element, and unspecified groups R, X and Y (columns: elements). Use log1p"),
    (r"node/compound/n_heavy_formula", "input", "atoms", "gem", "atoms other than hydrogen in the formula. Use log1p"),
    (r"node/compound/mw_formula", "input", "Da", "gem", "mass of the formula; without the unspecified groups when is_generic. Use log1p"),
    (r"node/compound/has_formula", "input", "", "gem", "the release gives a formula"),
    (r"node/compound/is_generic", "input", "", "gem", "the formula has an unspecified group R, X or Y"),
    (r"node/compound/formula_conflict", "input", "", "gem", "the formula is not the same in all its compartments"),
    (r"node/compound/smiles_conflict", "input", "", "gem", "the SMILES is not the same in all its compartments"),
    (r"node/compound/is_currency", "input", "", "study", "cofactor or small ion that links everything; the list is a judgement"),
    (r"node/metabolite/degree", "input", "reactions", "gem", "reactions in which the metabolite takes part"),
    (r"node/compound/n_reactions", "input", "reactions", "gem", "reactions in which the compound takes part, in any compartment"),
    (r"node/compound/n_compartments", "input", "compartments", "gem", "compartments in which the compound exists"),
    # computed structures
    (r"node/compound/geometry", "input", "code", "rdkit", "how the coordinates were made: 0 none, 1 single atom, 2 MMFF94s, 3 UFF, 4 embedding only (unreliable)"),
    (r"node/compound/converged", "input", "", "rdkit", "1 = the relaxation of the coordinates finished; 0 also for structures only embedded or without coordinates"),
    (r"node/compound/stereo_kept", "input", "", "rdkit", "the coordinates have the stereochemistry of the SMILES"),
    (r"node/compound/mw_structure", "input", "Da", "rdkit", "average mass of the structure; unknown with an R group"),
    (r"node/compound/exact_mass", "input", "Da", "rdkit", "mass of the structure with the most common isotopes; unknown with an R group"),
    (r"node/compound/n_carbon_structure", "input", "atoms", "rdkit", "carbon atoms of the structure"),
    (r"node/compound/n_heavy_structure", "input", "atoms", "rdkit", "atoms of the structure other than hydrogen"),
    (r"node/compound/structure_charge", "input", "elementary charge", "rdkit", "net charge of the structure"),
    (r"node/compound/tpsa", "input", "square angstrom", "rdkit", "topological polar surface area"),
    (r"node/compound/logp_neutral", "input", "", "rdkit", "Crippen estimate of log10 of the partition between octanol and water, for the neutral form; unknown with an R group"),
    (r"node/compound/hbd", "input", "groups", "rdkit", "hydrogen bond donors"),
    (r"node/compound/hba", "input", "groups", "rdkit", "hydrogen bond acceptors"),
    (r"node/compound/rotatable", "input", "bonds", "rdkit", "bonds that turn freely"),
    (r"node/compound/rings", "input", "rings", "rdkit", "rings of the structure"),
    (r"node/compound/aromatic_rings", "input", "rings", "rdkit", "rings that RDKit counts as aromatic"),
    (r"node/compound/fsp3", "input", "share", "rdkit", "share of the carbon atoms that are sp3"),
    (r"node/compound/stereo_centres", "input", "atoms", "rdkit", "stereocentres, phosphorus not counted"),
    (r"node/compound/stereo_undefined", "input", "atoms", "rdkit", "stereocentres whose configuration the SMILES does not give"),
    (r"node/compound/morgan", "input", "bits", "rdkit", "Morgan fingerprint, radius 2, with chirality: 2,048 bits packed in 256 bytes, the highest bit first"),
    (r"ragged/compound/atom_ptr", "info", "row", "rdkit", "pointers per compound into the arrays of atoms"),
    (r"ragged/compound/bond_ptr", "info", "row", "rdkit", "pointers per compound into the arrays of bonds"),
    (r"ragged/compound/atom_feat", "input", "see vocab", "rdkit", "atomic number (0 = an unspecified group), formal charge, aromatic, hybridisation, chirality, hydrogens, stands for a group"),
    (r"ragged/compound/atom_pos", "input", "angstrom", "rdkit", "coordinates of a computed conformer, not a measured structure; NaN, without a mask, when geometry is 0"),
    (r"ragged/compound/atom_partial_charge", "input", "elementary charge", "rdkit", "MMFF94s partial charge; NaN, without a mask, when the force field lacks an atom"),
    (r"ragged/compound/bond_ends", "input", "", "rdkit", "the two atoms of the bond, numbered from 0 inside the compound"),
    (r"ragged/compound/bond_feat", "input", "see vocab", "rdkit", "order, stereochemistry, conjugated, in a ring"),
    # genes and proteins
    (r"node/gene/hpa_ntpm", "input", "nTPM", "hpa", "messenger RNA of the gene in 51 tissues (columns: tissues in vocab)"),
    (r"node/gene/liver_ntpm", "input", "nTPM", "hpa", "messenger RNA of the gene in liver: the column that closes reactions in the liver setting"),
    (r"node/enzyme/n_subunits", "input", "genes", "gem", "different genes that the enzyme needs together"),
    (r"node/enzyme/n_reactions", "input", "reactions", "gem", "reactions that the enzyme catalyses"),
    (r"node/protein/n_genes", "input", "genes", "gem", "genes with this accession"),
    (r"node/protein/served", "input", "", "uniprot", "UniProt still has the entry"),
    (r"node/protein/reviewed", "input", "", "uniprot", "the entry was reviewed by the curators of UniProt"),
    (r"node/protein/annotation_score", "input", "1 to 5", "uniprot", "how much is known about the protein, according to UniProt"),
    (r"node/protein/length", "input", "residues", "uniprot", "length of the sequence"),
    (r"node/protein/mass_da", "input", "Da", "uniprot", "mass of the chain computed from the sequence"),
    (r"node/protein/n_pdb", "input", "entries", "uniprot", "measured structures in the Protein Data Bank"),
    (r"node/protein/has_structure", "input", "", "alphafold", "there is a predicted model with exactly the sequence of the entry"),
    (r"node/protein/plddt_mean", "input", "0 to 100", "alphafold", "mean confidence (pLDDT) over the residues of the model"),
    (r"node/protein/emb_prott5", "input", "", "prott5", "ProtT5 vector of the sequence, mean over its residues; unknown for 6 proteins"),
    (r"ragged/protein/residue_ptr", "info", "row", "alphafold", "pointers per protein into the arrays of residues"),
    (r"ragged/protein/residue_xyz", "input", "angstrom", "alphafold", "predicted coordinates of N, CA, C, O and CB of each residue; CB of glycine is NaN, without a mask"),
    (r"ragged/protein/residue_plddt", "input", "0 to 100", "alphafold", "confidence (pLDDT) of each residue"),
    (r"ragged/protein/residue_aa", "input", "code", "alphafold", "amino acid of each residue (labels in vocab)"),
    (r"ragged/experimental/residue_ptr", "info", "row", "pdb", "pointers per chain of the table experimental_structure"),
    (r"ragged/experimental/residue_xyz", "input", "angstrom", "pdb", "measured coordinates of N, CA, C, O and CB in structures of PAH; NaN, without a mask, where there is no atom"),
    (r"ragged/experimental/residue_b_factor", "input", "square angstrom", "pdb", "B factor of the residue: how blurred it is. The opposite of a confidence"),
    (r"ragged/experimental/residue_aa", "input", "code", "pdb", "amino acid of each residue (labels in vocab)"),
    (r"ragged/experimental/residue_number", "input", "", "pdb", "number of the residue in the sequence, from 1"),
    (r"ragged/gpr/tree_ptr", "info", "row", "gem", "pointers per gene rule into tree"),
    (r"ragged/gpr/tree", "input", "", "gem", "one row per element of a rule: kind (gene, and, or; labels in vocab), row of the gene or -1, row of the parent inside the rule or -1"),
    (r"ragged/reaction/pmid_ptr", "info", "row", "gem", "pointers per reaction into pmid"),
    (r"ragged/reaction/pmid", "info", "", "gem", "PubMed identifiers of the articles cited for the reaction"),
    # files of draws
    (r"fluxes/.*:flux", "target", "mmol/gDW/h", "study", "draws x active_rows, loops removed (kept in the runs with a total_flux_cap); every other reaction is exactly 0"),
    (r"fluxes/.*:flux_uniform", "target", "mmol/gDW/h", "study", "uniform draws of uniform_rows, before loops were removed; empty in the runs with a total_flux_cap"),
    (r"fluxes/.*:active_rows", "info", "row", "study", "reaction of each column of flux; the same in every run"),
    (r"fluxes/.*:uniform_rows", "info", "row", "study", "reaction of each column of flux_uniform"),
    (r"fluxes/.*:num_reactions", "info", "reactions", "study", "number of reaction nodes"),
]
_COMPILED = [(re.compile(pattern), *rest) for pattern, *rest in RULES]


# ---------------------------------------------------------------- columns of the tables

def _identifiers(**databases: str) -> dict[str, str]:
    """Of KEGG, HMDB, BiGG and Recon3D only the identifiers are included, as Human-GEM distributes them."""
    return {column: f"identifier in {name}" + ("; no other data of it are here" if name in ("KEGG", "HMDB", "BiGG", "Recon3D") else "")
            for column, name in databases.items()}


_COMPOUND = _identifiers(metBiGGID="BiGG", metKEGGID="KEGG", metHMDBID="HMDB", metChEBIID="ChEBI", metPubChemID="PubChem", metLipidMapsID="LIPID MAPS",
                         metMetaNetXID="MetaNetX", metSeedID="ModelSEED") | {
    "metSmiles": "structure in the release, as SMILES", "metInChI": "structure in the release, as InChI"}
_METABOLITE = _COMPOUND | _identifiers(metEHMNID="EHMN", metHepatoNET1ID="HepatoNET1", metRecon3DID="Recon3D", metHMR2ID="HMR 2.0") | {
    "metRetired": "earlier identifiers in Human-GEM"}
_REACTION = _identifiers(
    rxnKEGGID="KEGG", rxnBiGGID="BiGG", rxnEHMNID="EHMN", rxnHepatoNET1ID="HepatoNET1", rxnREACTOMEID="Reactome", rxnRecon3DID="Recon3D",
    rxnMetaNetXID="MetaNetX", rxnSeedID="ModelSEED", rxnHMR2ID="HMR 2.0", rxnRatconID="Ratcon") | {
    "rxnTCDBID": "class of the transporter in TCDB", "rxnRheaID": "identifier in Rhea of the reaction in its direction",
    "rxnRheaMasterID": "identifier in Rhea of the reaction without direction", "rxnRetired": "earlier identifiers in Human-GEM"}
_ESSENTIAL = {f"essential_{cell}_{column}": f"{cell.replace('HELA', 'HeLa')} cells, test of the release: {text}" for cell in ("DLD1", "GBM", "HCT116", "HELA", "RPE1") for column, text in {
    "class": "prediction of whether the cell needs the gene against the CRISPR screen of Hart 2015: TP, TN, FP, FN; P = needed, not in the screen; a->b = the class if only growth and energy count; . = not needed, not in the screen",
    "tasks": "what fails without the gene: GR growth, ER energy and redox, SU use of substrates, BS biosynthesis, IC conversions; . = the gene is not in the model of the cell",
    "growth": "growth without the gene over growth with it; . = the gene is not in the model of the cell"}.items()}
_ROW = {"annotation_row": "row in the annotation table of the release, from 0"}

# (table, role, source): {column: meaning, or (meaning, unit)}. Several values in a cell are separated by ;
_TABLES: dict[tuple[str, str, str], dict[str, str | tuple[str, str]]] = {
    ("metabolite", "info", "gem"): {
        "name": "name of the compound", "compartment": "letter of the compartment", "formula": "chemical formula, in the charge of the model",
        "metFrom": "model from which the release took it", **_METABOLITE, **_ROW,
        "qc_structure_name": "check of structures of the release, filled only where the SMILES and the formula disagree: name",
        "qc_structure_issue": "protonation = only hydrogens differ; formula_error = other atoms differ", "qc_structure_model_formula": "formula in the model",
        "qc_structure_model_charge": ("charge in the model", "elementary charge"), "qc_structure_smiles_formula": "formula of the SMILES",
        "qc_structure_smiles_charge": ("charge of the SMILES", "elementary charge"), "qc_structure_metSmiles": "the SMILES that was checked"},
    ("compound", "info", "gem"): {"name": "name", "formula": "chemical formula, in the charge of the model", **_COMPOUND},
    ("compound", "info", "rdkit"): {
        "structure_class": "how the structure compares with the formula and charge of the model: identical, protons, filled, generic, model formula generic, different or missing",
        "structure_action": "what was changed: protons added or removed, protons moved from an acid to an amine (zwitterion), acyl group joined to a carrier, or a correction by hand",
        "structure_source": "origin of the SMILES: the release, a reaction of the model, or MetaNetX", "smiles": "structure in the protonation of the model, canonical SMILES of RDKit",
        "inchikey": "InChIKey of the structure in smiles; none with an R group"},
    ("compound", "info", "eq"): {
        "eq_id": "number of the entry in the database of eQuilibrator",
        "eq_match": "how the entry was found (xref:database, inchi, inchikey, connectivity, name, proxy) or why there is none (no match, generic formula, formula differs, in database, not decomposable)",
        "thermo_basis": "measured = the compound is in measured reactions; group = its energy is the sum of its groups"},
    ("compound", "info", "chebi"): {
        "chebi_current": "entry of ChEBI, with its current number; it may describe another protonation", "chebi_from": "origin of chebi_current: the release, or the database that led to it",
        "chebi_name": "name in ChEBI", "chebi_stars": ("how far ChEBI has checked the entry, 3 the most", "1 to 3"), "definition": "what the compound is, in words",
        "definition_from": "compound of ChEBI that gives the definition: itself, or its conjugate acid or base", "roles": "biological and chemical roles",
        "roles_from": "compound of ChEBI that gives the roles: itself, or its conjugate acid or base", "chebi_parents": "classes to which the compound belongs"},
    ("compound", "info", "metanetx"): {"metanetx_current": "entry of MetaNetX that exists today", "metanetx_from": "origin of metanetx_current: the release, or the database that led to it"},
    ("reaction", "info", "gem"): {
        "name": "name", "equation": "equation with names, name[compartment]; <=> when the release allows both directions", "equation_ids": "equation with the identifiers of the metabolites instead of their names",
        "subsystem": "pathway", "gpr": "gene rule: Ensembl identifiers with and, or and parentheses", "ec": "EC numbers of the release", "references": "articles and other references of the release",
        "notes": "note of the curators", "rxnFrom": "model from which the release took it", "type": "kind of reaction, the label of type_code", "sbo": "term of the Systems Biology Ontology, the label of sbo_code",
        **_REACTION, **_ROW,
        "dG_compartments": "compartments of the published energy", "dG_type": "single = one compartment; multi = several, at the pH of the first; +proxy = an isomer stands in for a compound",
        "dG_hash": "hash of the stoichiometry for which the energy was published", "loop_exception_reason": "why the curators accept a closed cycle through the reaction",
        "reversibility_exception_reason": "why the curators keep a direction that their check of energies would reject",
        "macaw_reaction_equation": "check MACAW of the release, filled only for reactions with a finding: equation", "macaw_dead_end_test": "metabolites that can only be made or only be used, which block the reaction; ok = none",
        "macaw_duplicate_test_exact": "reactions with the same equation; ok = none", "macaw_duplicate_test_directions": "reactions equal but for the direction; ok = none",
        "macaw_duplicate_test_coefficients": "reactions with the same metabolites in other amounts; ok = none", "macaw_duplicate_test_redox": "reactions equal but for the carrier of electrons; N/A = not tested",
        "qc_rev_name": "check of directions of the release, filled only for reactions with a finding: name", "qc_rev_lower_bound": ("lower bound checked", "mmol/gDW/h"),
        "qc_rev_upper_bound": ("upper bound checked", "mmol/gDW/h"), "qc_rev_dGm_kJ_per_mol": ("energy at 1 mM used in the check", "kJ/mol"), "qc_rev_sd_kJ_per_mol": ("standard error of the energy used in the check", "kJ/mol"),
        "qc_rev_ln_gamma": "reversibility index in the check", "qc_rev_verdict": "questionable, or exception when the curators accept it", "qc_rev_note": "the finding in words",
        "qc_bal_name": "check of balances of the release, filled only for reactions with a finding: name", "qc_bal_mass_imbalance": "atoms that do not balance; empty in 2.2.0",
        "qc_bal_charge_imbalance": ("charge that does not balance", "elementary charge"), "qc_split_name": "check of the release for chemistry that spans two compartments: name",
        "qc_split_compartments": "the compartments", "qc_split_equation": "the equation"},
    ("reaction", "info", "eq"): {
        "dG_basis": "exact = only transport, no compound changes; measured = every compound that changes was measured; group = some energy is a sum of groups",
        "dG_skip_reason": "why there is no energy: boundary, not balanced, compound without energy, outside group contribution"},
    ("reaction", "info", "enzyme"): {"ec_current": "EC numbers, with the withdrawn ones replaced", "enzyme_name": "names in ENZYME of the numbers in ec_current", "enzyme_comment": "comments of ENZYME on the numbers in ec_current"},
    ("reaction", "info", "rhea"): {"rhea_current": "reactions of Rhea that exist", "rhea_equation": "equations in words of the reactions in rhea_current"},
    ("reaction", "info", "reactome"): {"reactome_current": "event of Reactome that exists", "reactome_name": "name of the event in reactome_current", "reactome_summation": "text of Reactome about the event in reactome_current"},
    ("reaction", "info", "study"): {"description": "text of the reaction: the first that exists of six sources", "description_source": "source of the text in description"},
    ("gene", "info", "gem"): {
        "name": "symbol of the gene in the model", "geneENSTID": "transcripts in Ensembl", "geneENSPID": "proteins in Ensembl", "geneUniProtID": "entries of UniProt", "geneSymbols": "symbol of the gene",
        "geneEntrezID": "identifier in NCBI Gene", "geneNames": "name of the gene", "geneAliases": "other symbols", "compartments": "places in the cell where its product is found",
        "compDataSource": "databases that give the places in compartments", **_ROW, "essential_geneSymbol": "symbol in the test of essential genes", **_ESSENTIAL},
    ("gene", "info", "ncbi"): {"summary_source": "author of the summary: RefSeq, Alliance of Genome Resources or OMIM", "summary": "what the gene does, in words",
                               "summary_public": "1 = public domain; 0 = under copyright: remove before publishing"},
    ("protein", "info", "uniprot"): {
        "uniprot_id": "name of the entry", "protein_existence": "evidence that the protein exists, from 1 (seen as protein) to 5 (uncertain)", "secondary_accessions": "earlier accessions",
        "protein_name": "recommended name", "alt_names": "other names", "gene_symbol": "symbol of the gene", "sequence": "amino acids, one letter each", "seq_crc64": "CRC-64 checksum of the sequence",
        "seq_md5": "MD5 checksum of the sequence", "ec": "EC numbers", "function": "what the protein does", "catalytic_activity": "reactions that it catalyses", "rhea": "identifiers in Rhea of the reactions in catalytic_activity",
        "cofactor_chebi": "cofactors in ChEBI", "cofactor_name": "names of the cofactors", "subunit": "number of chains and partners", "subcellular_location": "places in the cell", "pathway": "pathway",
        "activity_regulation": "what raises or lowers its activity", "kinetics": "measured constants, optimum pH and temperature, as the JSON of UniProt", "disease": "diseases linked to it",
        "keywords": "keywords", "go": "terms of the Gene Ontology", "pfam": "domains in Pfam", "interpro": "domains and families in InterPro", "panther": "families in PANTHER", "prosite": "patterns in PROSITE",
        "pdb": "measured structures in the Protein Data Bank", "emdb": "maps in EMDB", "alphafold": "model in AlphaFold DB", "reactome": "pathways in Reactome", "mim": "entries of OMIM", "hgnc": "gene in HGNC",
        "brenda": "enzyme in BRENDA", "sabio_rk": "entry in SABIO-RK", "biocyc": "entry in BioCyc", "chembl": "target in ChEMBL", "drugbank": "compounds of DrugBank that bind it",
        "features": "parts of the sequence, as JSON: [type, first residue, last residue, text]"},
    ("protein_comment", "info", "uniprot"): {"protein": "accession", "type": "kind of comment", "molecule": "isoform or chain, when it is not the whole protein", "text": "the comment", "pubmed": "articles that support it"},
    ("enzyme", "info", "gem"): {"genes": "Ensembl identifiers of its genes"},
    ("compartment", "info", "gem"): {"name": "name"},
    ("constraint", "info", "study"): {"name": "reaction that carries the total, and what the total is"},
    ("gene_go", "info", "go"): {"gene": "gene", "protein": "accession that carries the annotation", "go": "term", "aspect": "P process, F molecular function, C place in the cell", "evidence": "code of the evidence",
                                "experimental": "the evidence is an experiment"},
    ("go_term", "info", "go"): {"go": "identifier of the term", "name": "name of the term", "definition": "definition of the term"},
    ("gene_disease", "info", "disease"): {
        "gene": "gene", "disease": "identifier of the disease: ORPHA in Orphadata, MONDO in ClinGen", "name": "name of the disease", "relation": "kind of link", "status": "strength of the evidence in ClinGen",
        "inheritance": "AD dominant, AR recessive, SD semidominant, XL on the X chromosome, MT mitochondrial, UD undetermined", "definition": "what the disease is", "pubmed": "articles that support the link",
        "url": "page of the assessment in ClinGen", "source": "Orphadata or ClinGen"},
    ("identifier_status", "info", "study"): {"namespace": "database", "identifier": "identifier that the release gives", "status": "current, secondary (an older number of an entry that exists), replaced or missing",
                                             "replacement": "identifier that replaced it"},
    ("deprecated_metabolite", "info", "gem"): {"mets": "retired metabolite", "metsNoComp": "compound of the retired metabolite, without the letter of the compartment", **_METABOLITE},
    ("deprecated_reaction", "info", "gem"): {"rxns": "retired reaction", **_REACTION, "spontaneous": "1 = it needed no enzyme"},
    ("history", "info", "gem"): {
        "file": "table of curation of the release", "row": "row of the table named in file, from 0", "entity": "reaction, metabolite or name that changed", "field": "what changed", "before": "value before", "after": "value after",
        "group": "group of changes, in the tables that have one", "note": "reason given by the curators", "list": "list of retired identifiers to which the row belongs", "before_symbols": "gene rule before, with symbols",
        "after_symbols": "gene rule after, with symbols"},
    ("metabolic_task", "info", "gem"): {
        "file": "list of tasks of the release", "line": "line of the file, from 1", "task": "number of the task in its file", "description": "what the cell must do", "should_fail": "the task must be impossible",
        "role": "in = enters, out = leaves, each between lb and ub; equation = conversion that must run", "item": "metabolite[compartment], or the equation", "metabolite": "identifier in the model of the metabolite in item",
        "lb": "least amount", "ub": "greatest amount", "comment": "comment of the authors", "reference": "reference", "explanation": "explanation of the authors"},
    ("experimental_structure", "info", "pdb"): {
        "entry": "entry of the Protein Data Bank", "chain": "chain", "protein": "accession of the protein", "title": "what the structure shows", "residues": ("residues with coordinates", "residues"),
        "first": "number in the sequence of the first residue with coordinates", "last": "number in the sequence of the last residue with coordinates"},
    ("bound_change", "target", "study"): {
        "reaction": "reaction", "case": "all = the corrections; otherwise the case of the average person", "stage": "corrections, liver setting, gene expression, mass balance or measurement",
        "lb_old": ("lower bound before", "mmol/gDW/h"), "ub_old": ("upper bound before", "mmol/gDW/h"), "lb_new": ("lower bound after", "mmol/gDW/h"), "ub_new": ("upper bound after", "mmol/gDW/h"), "reason": "why it changed",
        "source": "articles, databases or files behind the change"},
    ("measured_flux", "target", "study"): {
        "case": "case", "reaction": "reaction held in a narrow window", "mean": ("published mean, or the value of the simulated person", "mmol/gDW/h"), "sd": ("standard deviation", "mmol/gDW/h"),
        "value": ("nearest value that the balances allow: the centre of the window", "mmol/gDW/h"), "z": ("(value - mean) / sd", "standard deviations"), "status": "measured, or a judgement of the study"},
    ("run", "info", "study"): {
        "run_id": "name of the run: case, then seed", "case": "case of the instance", "person": "avg, p00 to p19, or hepg2", "condition": "healthy, mild or pku", "seed": "seed of the random numbers",
        "variant": "what sets the run apart: main, budget, wide, nogenes, altpku, tyrpku or hepg2", "split": "train, val, test or none, by person", "network": "network of the run", "dimension": "free fluxes of its polytope",
        "draws": "number of draws", "file": "its file of draws", "options": "settings of the case, as JSON", "total_flux_cap": ("cap on the sum of the fluxes, in the runs that keep their loops", "mmol/gDW/h"),
        "checks": "measures of the checks of the run, as JSON", "source_sha256": "SHA-256 of the draws that the sampler saved"},
    ("excluded_run", "info", "study"): {"run_id": "run left out of the graph", "reason": "why"},
    ("part", "info", "study"): {"part": "part of the graph", "state": "present or absent", "note": "what it holds, and when the servers were asked"},
    ("source", "info", "study"): {"name": "source", "version": "version", "licence": "licence", "url": "address", "credit": "who to cite"},
    ("vocab", "info", "study"): {"attribute": "attribute whose codes or columns are named", "code": "code, or number of the column", "label": "meaning of the code, or name of the column"},
}
_COLUMNS = {f"tables/{table}.parquet:{column}": (role, *(x[::-1] if isinstance(x, tuple) else ("", x)), source)
            for (table, role, source), columns in _TABLES.items() for column, x in columns.items()}
_COLUMNS |= {f"tables/{table}.parquet:id": ("info", "", "identifier; row i is node i", "gem")
             for table in ("metabolite", "compound", "reaction", "gene", "protein", "enzyme", "compartment", "subsystem", "constraint")}


def describe(name: str) -> dict[str, str]:
    """What an attribute is. KeyError when nothing describes it: write its rule."""
    found = _COLUMNS.get(name) or next(((role, unit, meaning, source) for pattern, role, unit, source, meaning in _COMPILED if pattern.fullmatch(name)), None)
    if found is None:
        raise KeyError(f"nothing in graph/schema.py describes {name}")
    role, unit, meaning, source = found
    s = SOURCES[source]
    return dict(role=role, unit=unit, meaning=meaning, source=f"{s.name} {s.version}", licence=s.licence)
