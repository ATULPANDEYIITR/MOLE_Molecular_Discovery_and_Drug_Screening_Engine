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
- [x] Confirm GitHub Actions CI passes on Python 3.10, 3.11, 3.12, and 3.13.
- [ ] Verify Bemis-Murcko scaffold extraction, generic frameworks, and advisory PAINS/Brenk/NIH structural-alert catalogs through CI on Python 3.10–3.13.
- [ ] Perform a separate manual fresh clone and follow the README in an unrestricted local environment. GitHub Actions successfully checked out the pushed commit and completed install, lint, test, package-build, and CLI checks.
- [ ] Create and push the `backup-before-agent` tag when a tag-creation operation is available. The `backup-before-agent` branch already preserves the original commit.

## Prioritized milestones

1. **Core engine:** RDKit SMILES parsing, descriptors, structural filters, ranking.
2. **Data workflow:** bounded CSV import, invalid-row retention, CSV/JSON output.
3. **Quality:** unit and CLI tests, linting, package build, CI matrix. **Complete:** all four Python versions pass.
4. **Operations:** complete README, changelog, environment example, ignore rules, progress tracking. **Complete.**
5. **Release:** complete the separately blocked manual clone verification and create backup/release tags only when tag operations are available.

## Scientific scope decision

The starter repository did not specify targets, assays, training data, or validated prediction models. MOLE therefore implements transparent descriptor analysis and rule-based prioritization only. It does not invent binding, potency, toxicity, ADMET, or clinical predictions.
