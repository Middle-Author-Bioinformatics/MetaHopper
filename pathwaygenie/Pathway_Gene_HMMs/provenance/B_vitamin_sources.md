# Sources and attribution

The models retain their original numerical parameters, native names/accessions and source thresholds. They are concatenated without re-training. Each download URL and original-file SHA-256 is recorded in model_manifest.tsv. Identifiers beginning SHELTON2019_ are bundle bookkeeping IDs, not official database accessions; these author files have no ACC field.

## Profile sources

1. NCBI PGAP HMM release 20.0, retrieved 21 December 2026: https://ftp.ncbi.nlm.nih.gov/hmm/20.0/ . Metadata: https://ftp.ncbi.nlm.nih.gov/hmm/20.0/hmm_PGAP.tsv . Native models: https://ftp.ncbi.nlm.nih.gov/hmm/20.0/hmm_PGAP.HMM/ . The original release/source-identifier and actual model version are recorded separately.
   - NCBI's distribution guide: https://ftp.ncbi.nlm.nih.gov/hmm/README.txt . It explains the family-type hierarchy and why Pfam models must be retrieved from EBI separately.
   - Li W, O'Neill KR et al. RefSeq: expanding the Prokaryotic Genome Annotation Pipeline reach with protein family model curation. Nucleic Acids Research (2021), 49:D1020-D1028. https://doi.org/10.1093/nar/gkaa1105 .
   - TIGRFAM profiles, originally created at TIGR/JCVI and maintained by NCBI, are CC BY-SA 4.0: https://www.ncbi.nlm.nih.gov/refseq/annotation_prok/tigrfams/ ; license https://creativecommons.org/licenses/by-sa/4.0/ . NCBIfam/PRK data are covered by the NCBI data policies: https://www.ncbi.nlm.nih.gov/home/about/policies/ .
2. Pfam profiles retrieved from the official EMBL-EBI InterPro API on 21 December 2026. URLs follow https://www.ebi.ac.uk/interpro/api/entry/pfam/PFxxxxx/?annotation=hmm . The actual ACC/version and native TC scores come from each downloaded HMM, even when the PGAP metadata refers to an earlier Pfam version. Pfam is CC0: https://pfam-docs.readthedocs.io/en/latest/pfam.html ; https://creativecommons.org/publicdomain/zero/1.0/ .
3. Shelton AN, Seth EC, Mok KC, Han AW, Jackson SN, Haft DR and Taga ME. Uneven distribution of cobamide biosynthesis and dependence in bacteria predicted by comparative genomics. The ISME Journal (2019), 13:789-804. https://doi.org/10.1038/s41396-018-0304-9 .
   - Original supplementary BzaA-F HMMs, files MOESM12-MOESM17, from the publisher. CC BY 4.0: https://creativecommons.org/licenses/by/4.0/ . Original per-file URLs are in the manifest.
   - BzaC is the authors' domain model with no embedded TC or GA. The original source is preserved; no statistical cutoff has been added. The other five author models have native TC values.

## Pathway scope and interpretation

- The user's supplied B-vitamin pathway workbook served as a baseline for B1, B2, B3, B5, B6, B7, B9 and B12.
- Rodionov DA et al. Micronutrient Requirements and Sharing Capabilities of the Human Gut Microbiome. Frontiers in Microbiology (2019), 10:1316. https://doi.org/10.3389/fmicb.2019.01316 . Used to cross-check canonical routes and nonorthologous alternatives, not as evidence that every route is detectable by these models.
- Lu X, Heal KR, Ingalls AE, Doxey AC and Neufeld JD. Metagenomic and chemical characterization of soil cobalamin production. The ISME Journal (2020), 14:53-66; published 2019. https://doi.org/10.1038/s41396-019-0502-0 . Figure 1 and curator descriptions support shared B12-family mappings: CbiL/CobI, CbiH/CobJ, CbiF/CobM, CbiET/CobL and CbiC/CobH. These are route-context-dependent mappings.
- PanG alternative ketopantoate reductase: https://pmc.ncbi.nlm.nih.gov/articles/PMC3571331/ . No suitably specific PanG model was selected.
- Biotin precursor diversity (including BioH/G/K/J/V): https://pmc.ncbi.nlm.nih.gov/articles/PMC4751477/ . BioK is an alternative esterase; BioL is a different regulator and is not a catalytic pathway requirement.
- BioZ specialized precursor synthesis: https://doi.org/10.1038/s41467-020-19251-5 . A generic FabH/KAS-III profile is insufficient for this assignment.
- BioE fatty-acyl oxidative-cleavage route and BioL regulatory context: https://doi.org/10.1073/pnas.2501226122 . No specific profile was selected for these newer entries.

Existing model data retain their individual source terms. The new mapping tables and explanatory text are supplied under CC BY-SA 4.0 to retain compatible attribution for the TIGRFAM-based compilation. No KEGG/KOfam model files or KO definition catalogue are redistributed.
