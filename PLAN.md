# MOLE implementation plan

## Definition of done

- [x] Replace the initialization-only scaffold with a usable molecular analysis workflow.
- [x] Parse and canonicalize SMILES with RDKit and calculate reproducible descriptors.
- [x] Implement explicit Lipinski and Veber heuristic checks with configurable API thresholds.
- [x] Preserve invalid input rows and provide clear validation messages.
- [x] Add bounded CSV input, atomic output writes, and a JSON run report.
- [x] Add CLI commands for single-molecule analysis and batch screening.
- [x] Add unit, I/O, and CLI integration tests.
- [x] Add Python packaging, dependency declarations, and a CI workflow.
- [x] Document installation, usage, configuration, architecture, limitations, and troubleshooting.
- [ ] Confirm the first GitHub Actions run on the updated default branch.
- [ ] Perform a fresh network clone and verify the README workflow in an unrestricted environment.
- [ ] Create and push the `backup-before-agent` tag when a tag-creation operation is available.

## Prioritized milestones

1. **Core engine:** RDKit SMILES parsing, descriptors, structural filters, ranking.
2. **Data workflow:** bounded CSV import, invalid-row retention, CSV/JSON output.
3. **Quality:** unit and CLI tests, linting, package build, CI matrix.
4. **Operations:** complete README, changelog, environment example, ignore rules, progress tracking.
5. **Release:** verify remote CI and fresh-clone instructions, then tag a release only after all checks pass.

## Scientific scope decision

The starter repository did not specify targets, assays, training data, or validated prediction models. MOLE therefore implements transparent descriptor analysis and rule-based prioritization only. It does not invent binding, potency, toxicity, ADMET, or clinical predictions.
