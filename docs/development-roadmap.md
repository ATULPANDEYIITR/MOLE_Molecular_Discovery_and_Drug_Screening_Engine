# MOLE development roadmap

This roadmap is based on the inspected repository: a Python 3.10–3.13 package built around RDKit, with CLI commands, bounded CSV input, atomic CSV/JSON exports, descriptor heuristics, advisory structural alerts, Bemis–Murcko scaffolds, and a GitHub Actions test matrix. A web frontend, database, hosted API, target dataset, docking configuration, and validated activity-prediction model are not part of the current product scope.

## P0 — Reliability and scientific integrity

1. **CI failure remediation:** keep Ruff, unit tests, package build, and CLI smoke checks as required PR validation.
2. **Input contract hardening:** expand malformed CSV, invalid Unicode, row bounds, path collision, and malformed SMILES tests.
3. **Report provenance:** retain the software and RDKit versions, method settings, input identity, and criteria in every machine-readable output.
4. **CSV export safety:** preserve atomic writes and spreadsheet-formula mitigation for all exported text.
5. **Scientific scope controls:** clearly distinguish calculated descriptors, heuristics, structural alerts, and fingerprint similarity from experimental evidence or validated predictions.

## P1 — Core cheminformatics capabilities

6. **Morgan/Tanimoto similarity search:** chirality-aware fingerprints, configurable settings, top-k ranking, and invalid-row diagnostics. Implemented on the current development branch.
7. **Exact-structure deduplication:** report canonical isomeric-SMILES duplicate groups and records while preserving stereochemistry and every source row. Implemented in the current development branch.
8. **Dataset quality audit:** report parse rates, duplicate IDs, exact duplicate structures, missing values, and descriptor outliers before screening.
9. **SMILES standardization profiles:** offer explicit, opt-in salt, charge, tautomer, and stereochemistry policies with before/after traceability.
10. **SMARTS substructure search:** allow user-supplied SMARTS queries with clear handling of invalid patterns and match limits.
11. **Scaffold series analysis:** provide scaffold grouping, series sizes, and per-series descriptor summaries.
12. **Additional input formats:** support SDF and SMILES text files with bounded parsing and source-field preservation.
13. **Configurable screening profiles:** load named descriptor thresholds from validated TOML configuration, while retaining current defaults.
14. **Descriptor distribution summaries:** provide reproducible min/median/max and quantile summaries without interpreting them as biological outcomes.

## P2 — Advanced analysis and scalability

15. **Fingerprint caching:** cache fingerprints within a run using canonical structures and explicit method settings.
16. **Memory-aware batch processing:** add streaming CSV processing where output ordering and collision-safe IDs can be preserved.
17. **Parallel screening benchmarks:** profile CPU and memory behavior before introducing multiprocessing; keep deterministic output.
18. **3D conformer generation:** provide optional RDKit conformers with explicit force-field settings, reproducibility seeds, and failure diagnostics.
19. **Conformer ensemble descriptors:** report geometry-derived values only when the conformer-generation method and convergence information are present.
20. **Similarity network analysis:** generate thresholded molecular similarity edges and connected components with a strict pair-count guard.
21. **Scaffold-aware clustering:** cluster structural fingerprints and report configuration-sensitive cluster membership.
22. **Substructure and alert explainability:** expose matched atom indices or SMARTS context for advisory catalog results where RDKit provides it.
23. **Benchmark corpus:** maintain a small, licensed, versioned reference corpus for repeatable performance and regression checks.

## P3 — Engineering, integration, and release readiness

24. **Dependency security automation:** add scheduled dependency vulnerability review and publish machine-readable audit artifacts.
25. **Static security analysis:** evaluate CodeQL and secret scanning with least-privilege workflow permissions.
26. **Cross-platform CI:** validate supported Python versions on Windows and macOS in addition to Linux.
27. **Coverage reporting:** publish test coverage as a CI artifact and establish evidence-based coverage targets.
28. **SBOM and release provenance:** generate an SBOM, build hashes, and release notes for tagged package releases.
29. **Benchmark tracking:** record runtime and memory baselines for representative datasets, with regression thresholds.
30. **Optional REST service:** only introduce a web API if a real deployment or integration requirement emerges; use request-size limits, authentication, rate limits, job isolation, and audit logging.
31. **Optional persistent storage:** only add a database when project requirements need durable multi-user projects, query history, or controlled dataset sharing.
32. **Optional visualization UI:** add scaffold, descriptor, and similarity visualizations after the core data contracts and scientific interpretations are stable.

## Prioritization principles

- Prefer reproducible, local, inspectable workflows before introducing remote dependencies.
- Add no activity, toxicity, or ADMET prediction without appropriately sourced datasets, validated methods, uncertainty reporting, and independent evaluation.
- Treat structural alerts and heuristic filters as decision-support evidence, never as safety certification.
- Benchmark before adding concurrency, caching infrastructure, databases, or services.
- Keep each milestone independently testable and separately committed.
