# Architecture

MOLE is a Python command-line application backed by RDKit.

1. **mole.io** reads bounded UTF-8 CSV files and writes screening and similarity outputs atomically.
2. **mole.engine** parses SMILES, calculates descriptors, derives Bemis–Murcko and generic scaffolds, checks PAINS/Brenk/NIH alert catalogs, applies documented structural heuristics, assigns QED-based ordering, and summarizes exact canonical-structure duplicates.
3. **mole.models** defines immutable screening configuration and molecule-result data structures.
4. **mole.similarity** generates chirality-aware Morgan fingerprints, computes Tanimoto scores, validates candidate datasets, and returns deterministic top-k rankings with invalid-row diagnostics.
5. **mole.cli** exposes analyze, screen, and similarity commands and returns stable process exit codes.

## Screening workflow

The screening CSV preserves input row order and contains a rank column for valid molecules, scaffold fields, and advisory structural-alert labels. The JSON screening report includes alert counts, selected catalog names, frequent Murcko scaffolds, exact canonical-structure duplicate groups, screening criteria, RDKit version, top candidates, and scientific limitations.

Missing IDs are generated after reserving explicit IDs from the full input batch, preventing generated-versus-supplied collisions. Invalid structures remain in the output with an error message. CSV text cells that begin with spreadsheet formula markers or control whitespace are apostrophe-prefixed to reduce formula-injection risk.

## Exact-structure audit

Exact-structure duplicate reporting compares RDKit canonical isomeric SMILES values only. It does not standardize salts, tautomers, protonation states, or charges. Duplicate groups are reported as audit information; source rows are not removed or merged. Distinct stereoisomers remain separate when stereochemistry is represented in the input.

## Similarity workflow

Similarity search is a separate structural workflow. It uses Morgan radius fingerprints with chirality enabled and Tanimoto similarity; it does not reuse QED ranking or interpret similarity as biological activity. The JSON similarity report records the RDKit version, fingerprint settings, threshold, returned results, and invalid candidates.

## Scientific boundaries

PAINS, Brenk, and NIH matches are advisory substructure flags, not toxicity verdicts or automatic rejection criteria. Catalog coverage and interpretation are context-dependent and can include false positives and false negatives. Scaffold decomposition is a structural grouping aid, not a biological activity inference.

MOLE does not perform docking, target-specific binding prediction, potency estimation, ADMET prediction, toxicity prediction, or experimental validation. QED and fingerprint similarity are prioritization and structure-comparison measures only, not measures of efficacy or safety.
