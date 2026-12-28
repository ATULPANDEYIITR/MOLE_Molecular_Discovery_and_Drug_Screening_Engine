# Architecture

MOLE is a Python command-line application backed by RDKit.

1. `mole.io` reads a bounded UTF-8 CSV and writes result files atomically.
2. `mole.engine` parses SMILES, calculates RDKit descriptors, derives Bemis-Murcko and generic scaffolds, checks PAINS/Brenk/NIH alert catalogs, applies documented structural heuristics, and assigns a QED-based ordering to valid records.
3. `mole.models` defines immutable input-configuration and molecule-result data structures.
4. `mole.engine` summarizes exact duplicate structures by RDKit canonical isomeric SMILES without merging input records; distinct stereoisomers remain separate.
5. `mole.similarity` generates chirality-aware Morgan fingerprints, computes Tanimoto scores, validates candidate datasets, and returns deterministic top-k rankings with invalid-row diagnostics.
6. `mole.cli` exposes `analyze`, `screen`, and `similarity` commands and returns stable process exit codes.

The CSV output preserves the input row order and contains a rank column for valid molecules, scaffold fields, and advisory structural-alert labels. The JSON report includes alert counts, the selected catalog names, and the ten most frequent Murcko scaffolds. Missing IDs are generated after reserving valid explicit IDs from the full input batch, preventing generated-versus-supplied collisions. Invalid structures remain in the output with an error message. CSV text cells that begin with spreadsheet formula markers or control whitespace are apostrophe-prefixed to reduce formula-injection risk. The JSON report records the RDKit version, screening criteria, counts, top ten valid records, and model limitations.

PAINS, Brenk, and NIH matches are advisory substructure flags, not toxicity verdicts or automatic rejection criteria. Catalog coverage and interpretation are context-dependent and can include false positives and false negatives. Scaffold decomposition is a structural grouping aid, not a biological activity inference.

MOLE does not perform docking, target-specific binding prediction, potency estimation, ADMET prediction, toxicity prediction, or experimental validation. QED is used only as a drug-likeness estimate for ordering, not as a measure of efficacy.


Similarity search is a separate structural workflow. It uses Morgan radius fingerprints with chirality enabled and Tanimoto similarity; it does not reuse QED ranking or interpret similarity as biological activity. The JSON report records the RDKit version, fingerprint settings, threshold, returned results, and invalid candidates.

Exact-structure duplicate reporting compares canonical isomeric SMILES values only. It does not standardize salts, tautomers, protonation states, or charges. Duplicate groups are reported as audit information; source rows are not removed or merged.
