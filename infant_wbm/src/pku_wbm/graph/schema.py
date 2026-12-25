"""What every attribute of the results graph is: meaning, unit, source, licence and role.

The first rule whose pattern matches the whole name wins, and an attribute without a rule stops the build. Roles:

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

_IDS = "identifiers of other databases, as in the release; only the identifiers of KEGG, HMDB, BiGG and Recon3D are included"

# (pattern, role, unit, source, meaning)
RULES: list[tuple[str, str, str, str, str]] = [
    # sizes, masks, edges
    (r"num_nodes/.*", "info", "nodes", "study", "number of nodes of the type"),
    (r"edge/(metabolite/substrate_of/reaction|reaction/produces/metabolite)/stoich", "input", "per reaction", "gem",
     "signed entry of the stoichiometric matrix: negative for substrates, positive for products"),
    (r"edge/reaction/enters/constraint/stoich", "input", "per reaction", "study", "signed coefficient of a linear total; the total's own flux has -1"),
    (r"edge/.*/position", "info", "", "gem", "place in the equation of the source"),
    (r"edge/gene/encodes/protein/shared_accession", "input", "", "gem", "the UniProt accession belongs to several genes"),
    (r"edge/reaction/enters/constraint/edge_index", "input", "", "study", "source node, target node"),
    (r"edge/(enzyme|gene/part_of)/.*edge_index", "input", "", "gem", "source node, target node; an enzyme is a set of genes that act together"),
    (r"edge/.*/edge_index", "input", "", "gem", "source node, target node"),
    # reactions: everything that comes from the sampling or was fixed for it
    (r"node/reaction/flux_(mean|sd|quantiles)", "target", "mmol/gDW/h", "study", "summary of the draws of each run (columns: runs; quantiles 5, 25, 50, 75, 95 %)"),
    (r"node/reaction/p_(forward|reverse)", "target", "share", "study", "share of the draws of each run with flux above 1e-9 in that direction"),
    (r"node/reaction/flux_(ess|rhat)", "target", "", "study", "effective draws and R-hat of the flux in each run; unknown where nothing moves"),
    (r"node/reaction/(lb|ub)_run", "condition", "mmol/gDW/h", "study", "bounds given to the sampler in each run (columns: runs); they tell healthy from PKU by themselves; unknown where the network of the run lacks the reaction"),
    (r"node/reaction/status_run", "target", "code", "study", "why the reaction can or cannot carry flux in each run (labels in vocab); one of the labels is read from the draws"),
    (r"node/reaction/(is_active)", "target", "", "study", "carries flux in some draw of some run"),
    (r"node/reaction/(in_loop)", "target", "", "study", "can run in a loop in some run: its flux was set to the smallest equivalent one, except in the runs with a total_flux_cap"),
    (r"node/reaction/is_input_run", "info", "", "study", "its flux was fixed beforehand in each run, to a narrow window around one value (columns: runs): there it is not a prediction"),
    (r"node/reaction/is_input", "info", "", "study", "its flux was fixed beforehand in some run of the liver, to a narrow window around one value; for HepG2, which has others, see is_input_run"),
    (r"node/reaction/(lb|ub)_refined", "input", "mmol/gDW/h", "study", "bounds after the corrections, before the liver setting"),
    (r"node/reaction/is_added", "input", "", "study", "added by this study: not in Human-GEM"),
    # reactions: Human-GEM
    (r"node/reaction/(lb|ub)", "input", "mmol/gDW/h", "gem", "bounds of the release"),
    (r"node/reaction/objective", "input", "", "gem", "objective coefficient of the release"),
    (r"node/reaction/(reversible|spontaneous)", "input", "", "gem", "both directions allowed in the release; needs no enzyme"),
    (r"node/reaction/confidence_score", "input", "", "gem", "curation score; 0 in the source is read as not evaluated"),
    (r"node/reaction/gpr_id", "info", "row", "gem", "row of the gene rule in ragged/gpr/tree"),
    (r"node/reaction/n_(isozymes|substrates|products|compartments)", "input", "count", "gem", "alternative enzymes, reactants and compartments"),
    (r"node/reaction/(type|sbo)_code", "input", "code", "gem", "kind of reaction and its SBO term (labels in vocab; 0 = unknown)"),
    (r"node/reaction/compartment_flags", "input", "", "gem", "compartments that the reaction touches (labels in vocab)"),
    (r"node/reaction/(mass_known|mass_balanced)", "input", "", "gem", "all formulas known; the atoms balance"),
    (r"node/reaction/mass_residual_da", "input", "Da per reaction", "gem", "mass of the products minus the substrates"),
    (r"node/reaction/element_residual", "input", "atoms per reaction", "gem", "atoms of the products minus the substrates (labels: elements)"),
    (r"node/reaction/charge_residual", "input", "elementary charge per reaction", "gem", "charge of the products minus the substrates"),
    # energies
    (r"node/reaction/dGm_release(_sd)?", "input", "kJ/mol", "gem", "transformed reaction energy at 1 mM published with the model, and its error"),
    (r"node/reaction/dGm_release_usable", "input", "", "gem", "published error below 1,000 kJ/mol"),
    (r"node/reaction/dGm_best(_sd)?", "input", "kJ/mol", "eq", "own estimate, otherwise the published one with an error below 100 kJ/mol; PAH and QDPR are unknown"),
    (r"node/reaction/dGm_best_source_code", "input", "code", "eq", "origin of dGm_best (labels in vocab; 0 = unknown)"),
    (r"node/reaction/dG0_prime", "input", "kJ/mol", "eq", "reaction energy at 1 M and the pH, ionic strength and potential of the compartments, 298.15 K"),
    (r"node/reaction/dGm_prime", "input", "kJ/mol", "eq", "the same at 1 mM"),
    (r"node/reaction/dG_sd", "input", "kJ/mol", "eq", "standard error of the estimate"),
    (r"node/reaction/dG_(min|max)", "input", "kJ/mol", "eq", "range for concentrations from 1 uM to 10 mM, with 1.96 standard errors"),
    (r"node/reaction/dG_(proton|electric)_term", "input", "kJ/mol", "eq", "part due to protons and to charge that cross membranes"),
    (r"node/reaction/log10_Keq", "input", "", "eq", "decimal logarithm of the apparent equilibrium constant"),
    (r"node/reaction/ln_gamma", "input", "", "eq", "logarithm of the reversibility index"),
    (r"node/reaction/charge_moved", "input", "elementary charge per reaction", "eq", "charge that appears in each compartment (labels: compartment_flags)"),
    (r"node/reaction/dG_flag_(bound_cofactor|proxy)", "input", "", "eq", "the estimate treats a protein-bound cofactor as free, or uses an isomer in place of a compound: do not fix directions with it"),
    (r"node/compound/dGf0(_sd|_unspanned)?", "input", "kJ/mol", "eq", "formation energy, its error, and the part the method cannot determine"),
    (r"node/compound/z_major_pH7", "input", "elementary charge", "eq", "charge of the main form at pH 7"),
    (r"node/compound/eq_similarity", "input", "", "eq", "1 = the same molecule; below 1 = Tanimoto similarity of the isomer used in its place"),
    (r"node/metabolite/dGf_prime", "input", "kJ/mol", "eq", "transformed formation energy in the compartment"),
    (r"node/metabolite/mean_(bound_H|bound_Mg|charge)", "input", "per molecule", "eq", "average over the protonation states in the compartment; not the charge of the model"),
    (r"ragged/compound/(pka|microspecies)(_ptr)?", "input", "", "eq", "acid constants; forms as charge, H, Mg, ddG/RT, is_major"),
    (r"ragged/compound/dGf_cov_factor", "input", "kJ/mol", "eq", "U: the covariance of the reaction energies is (S U)(S U)^T; 0 where dGf0 is unknown"),
    (r"node/compartment/conditions", "input", "pH; M; mV", "eq", "pH, ionic strength and potential relative to the cytosol used for the energies"),
    # molecules
    (r"node/(metabolite|compound)/charge(_sign)?", "input", "elementary charge", "gem", "net charge used in the balances, and its sign"),
    (r"node/(metabolite|compound)/n_carbon", "input", "atoms", "gem", "carbon atoms of the formula; only the explicit part when the compound is generic. Use log1p"),
    (r"node/(metabolite|compound)/elements", "input", "atoms", "gem", "atoms per element, and the unspecified groups R, X and Y (labels in vocab). Use log1p"),
    (r"node/compound/n_heavy_formula", "input", "atoms", "gem", "atoms other than hydrogen in the formula. Use log1p"),
    (r"node/compound/mw_formula", "input", "Da", "gem", "mass of the formula; partial when is_generic. Use log1p"),
    (r"node/compound/(has_formula|is_generic|formula_conflict|smiles_conflict)", "input", "", "gem", "has a formula; the formula has an unspecified group; formula or SMILES differ between compartments"),
    (r"node/compound/is_currency", "input", "", "study", "cofactor or small ion that links everything; the list is a judgement"),
    (r"node/(metabolite|compound|subsystem|compartment)/(degree|n_compartments|n_reactions)", "input", "count", "gem", "reactions and compartments of the node"),
    # computed structures
    (r"node/compound/geometry", "input", "code", "rdkit", "0 none, 1 single atom, 2 MMFF94s, 3 UFF, 4 embedding only (unreliable)"),
    (r"node/compound/(converged|stereo_kept)", "input", "", "rdkit", "the minimisation converged; the 3D form keeps the stereochemistry"),
    (r"node/compound/(mw_structure|exact_mass)", "input", "Da", "rdkit", "average and exact mass of the structure"),
    (r"node/compound/(n_carbon_structure|n_heavy_structure)", "input", "atoms", "rdkit", "atoms of the structure"),
    (r"node/compound/structure_charge", "input", "elementary charge", "rdkit", "charge of the structure"),
    (r"node/compound/tpsa", "input", "square angstrom", "rdkit", "topological polar surface area"),
    (r"node/compound/(logp_neutral|hbd|hba|rotatable|rings|aromatic_rings|fsp3|stereo_centres|stereo_undefined)", "input", "", "rdkit", "descriptor of the structure"),
    (r"node/compound/morgan", "input", "bits", "rdkit", "Morgan fingerprint, radius 2, with chirality, 2,048 bits packed in 256 bytes"),
    (r"ragged/compound/atom_ptr|ragged/compound/bond_ptr", "info", "", "rdkit", "pointers per compound"),
    (r"ragged/compound/atom_feat", "input", "", "rdkit", "columns in vocab; z = 0 marks an unspecified group"),
    (r"ragged/compound/atom_pos", "input", "angstrom", "rdkit", "computed conformer, not a measured structure"),
    (r"ragged/compound/atom_partial_charge", "input", "elementary charge", "rdkit", "MMFF94s partial charge"),
    (r"ragged/compound/bond_(ends|feat)", "input", "", "rdkit", "atoms of the bond, numbered inside the compound; features in vocab"),
    # genes and proteins
    (r"node/gene/(hpa_ntpm|liver_ntpm)", "input", "nTPM", "hpa", "expression in 51 tissues (labels in vocab), and in liver"),
    (r"node/enzyme/.*", "input", "count", "gem", "genes of the enzyme and reactions that it catalyses"),
    (r"node/protein/n_genes", "input", "count", "gem", "genes with this accession"),
    (r"node/protein/served", "input", "", "uniprot", "UniProt still has the entry"),
    (r"node/protein/(reviewed|length|mass_da|n_pdb|annotation_score)", "input", "residues; Da; count", "uniprot", "facts of the entry"),
    (r"node/protein/(has_structure|plddt_mean)", "input", "pLDDT 0-100", "alphafold", "there is a model; its mean confidence"),
    (r"node/protein/emb_prott5", "input", "", "prott5", "ProtT5 vector, mean over the residues"),
    (r"ragged/protein/.*", "input", "angstrom; pLDDT 0-100; code", "alphafold", "residues of the predicted model: N, CA, C, O, CB, confidence, amino acid"),
    (r"ragged/experimental/.*", "input", "angstrom; code", "pdb", "residues of measured structures of PAH: N, CA, C, O, CB, amino acid, number in the sequence"),
    (r"ragged/gpr/.*", "input", "", "gem", "tree of each distinct gene rule: kind (gene, and, or), gene, parent row"),
    (r"ragged/reaction/.*", "info", "", "gem", "PubMed identifiers of the reaction"),
    # tables
    (r"tables/(metabolite|compound|reaction|gene|protein|enzyme|compartment|subsystem|constraint)\.parquet:id", "info", "", "gem", "identifier; row i is node i"),
    (r"tables/.*:annotation_row", "info", "row", "gem", "row in the annotation table of the release"),
    (r"tables/constraint\.parquet:.*", "info", "", "study", "linear totals of measured fluxes"),
    (r"tables/reaction\.parquet:(ec_current|enzyme_name|enzyme_comment)", "info", "", "enzyme", "EC numbers with replaced ones updated, and the texts of ENZYME"),
    (r"tables/reaction\.parquet:rhea_(current|equation)", "info", "", "rhea", "Rhea identifiers that exist, and their equations"),
    (r"tables/reaction\.parquet:reactome_.*", "info", "", "reactome", "Reactome event and its text"),
    (r"tables/reaction\.parquet:(description|description_source)", "info", "", "study", "text of the reaction and where it comes from"),
    (r"tables/reaction\.parquet:(dG_basis|dG_skip_reason)", "info", "", "eq", "kind of estimate, or why there is none"),
    (r"tables/reaction\.parquet:.*", "info", "", "gem", "text of the release; " + _IDS),
    (r"tables/compound\.parquet:(smiles|inchikey|structure_.*)", "info", "", "rdkit", "structure in the protonation of the model, how it was obtained, and how it compares with the formula"),
    (r"tables/compound\.parquet:(eq_id|eq_match|thermo_basis)", "info", "", "eq", "compound of eQuilibrator and how it was found"),
    (r"tables/compound\.parquet:metanetx_.*", "info", "", "metanetx", "MetaNetX identifier that exists, and where it comes from"),
    (r"tables/compound\.parquet:(chebi_.*|definition|definition_from|roles|roles_from)", "info", "", "chebi", "ChEBI entry, definition and roles; it may describe another protonation"),
    (r"tables/(metabolite|compound|enzyme|compartment|subsystem)\.parquet:.*", "info", "", "gem", "text of the release; " + _IDS),
    (r"tables/gene\.parquet:summary.*", "info", "", "ncbi", "summary of the gene; summary_public = 0 marks the texts that are not in the public domain"),
    (r"tables/gene\.parquet:.*", "info", "", "gem", "text of the release: symbols, identifiers, location and predicted essentiality in five cell lines"),
    (r"tables/(protein|protein_comment)\.parquet:.*", "info", "", "uniprot", "text of the UniProt entry"),
    (r"tables/(gene_go|go_term)\.parquet:.*", "info", "", "go", "Gene Ontology annotations and terms"),
    (r"tables/gene_disease\.parquet:.*", "info", "", "disease", "inherited diseases of the gene"),
    (r"tables/identifier_status\.parquet:.*", "info", "", "study", "whether each outside identifier still exists, and what replaced it"),
    (r"tables/(deprecated_reaction|deprecated_metabolite|history|metabolic_task)\.parquet:.*", "info", "", "gem", "earlier identifiers, curation history and metabolic tasks of the release"),
    (r"tables/experimental_structure\.parquet:.*", "info", "", "pdb", "measured structures of PAH"),
    (r"tables/bound_change\.parquet:.*", "target", "mmol/gDW/h", "study", "every changed bound, with stage, reason and source: corrections, and the average person"),
    (r"tables/measured_flux\.parquet:.*", "target", "mmol/gDW/h", "study", "fluxes fixed to a narrow window in each case: mean, deviation, value used, its distance in deviations, and whether the mean was measured or is a judgement of the study"),
    (r"tables/(run|excluded_run)\.parquet:.*", "info", "", "study", "the runs: case, person, condition, seed, variant, split and checks; and the runs left out"),
    (r"tables/(vocab|part|source)\.parquet:.*", "info", "", "study", "labels of codes and columns; parts of the graph; sources and licences"),
    # flux files
    (r"fluxes/.*:flux", "target", "mmol/gDW/h", "study", "draws x active_rows, loops removed (kept in the runs with a total_flux_cap); every other reaction is exactly 0"),
    (r"fluxes/.*:flux_uniform", "target", "mmol/gDW/h", "study", "uniform draws of uniform_rows, before loops were removed; empty in the runs with a total_flux_cap"),
    (r"fluxes/.*", "info", "", "study", "rows of the reaction nodes; number of reactions"),
]
_COMPILED = [(re.compile(pattern), *rest) for pattern, *rest in RULES]


def describe(name: str) -> dict[str, str]:
    """The rule of an attribute. KeyError when there is none: write one."""
    for pattern, role, unit, source, meaning in _COMPILED:
        if pattern.fullmatch(name):
            s = SOURCES[source]
            return dict(role=role, unit=unit, meaning=meaning, source=f"{s.name} {s.version}", licence=s.licence)
    raise KeyError(f"no rule in graph/schema.py describes {name}")
