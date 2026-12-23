# Architecture

MOLE is a Python command-line application backed by RDKit.

1. `mole.io` reads a bounded UTF-8 CSV and writes result files atomically.
2. `mole.engine` parses SMILES, calculates RDKit descriptors, applies documented structural heuristics, and assigns a QED-based ordering to valid records.
3. `mole.models` defines immutable input-configuration and molecule-result data structures.
4. `mole.cli` exposes `analyze` and `screen` commands and returns stable process exit codes.

The CSV output preserves the input row order and contains a rank column for valid molecules. Missing IDs are generated after reserving valid explicit IDs from the full input batch, preventing generated-versus-supplied collisions. Invalid structures remain in the output with an error message. CSV text cells that begin with spreadsheet formula markers or control whitespace are apostrophe-prefixed to reduce formula-injection risk. The JSON report records the RDKit version, screening criteria, counts, top ten valid records, and model limitations.

MOLE does not perform docking, target-specific binding prediction, potency estimation, ADMET prediction, toxicity prediction, or experimental validation. QED is used only as a drug-likeness estimate for ordering, not as a measure of efficacy.
