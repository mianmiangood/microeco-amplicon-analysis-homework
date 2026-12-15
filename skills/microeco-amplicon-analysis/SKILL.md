---
name: microeco-amplicon-analysis
description: Run, audit, or adapt a reproducible microeco amplicon workflow covering preprocessing, normalization, diversity, differential abundance, machine learning, and reporting. Use for the bundled official protocol or a new QIIME2/microtable amplicon project; exclude shotgun metagenome and metabolome steps unless explicitly extending it.
---

# Microeco Amplicon Analysis

Use the project-local scripts and the pinned official protocol rather than
reconstructing commands from memory.

## Locate the project

Resolve paths in this order:

1. an explicit project root supplied by the user;
2. `$MICROECO_PROJECT_ROOT`;
3. two directories above this `SKILL.md` when it is used from
   `skills/microeco-amplicon-analysis/` inside the repository.

If the skill is installed in the personal skills directory and none of these
points to the project, ask for its path or use the bundled verification script
with `--project-root`.

## Choose the mode

### Audit or reproduce the bundled run

1. Read [references/workflow.md](references/workflow.md) for the phase map and
   known limitations.
2. Run the read-only project check:

   ```powershell
   python scripts/verify_project.py --project-root <PROJECT_ROOT>
   ```

3. From the project root, run the official-output comparison:

   ```powershell
   <bundled-python> scripts/19_verify_official_reproduction.py
   ```

4. To regenerate the self-contained report, use the project renderer:

   ```powershell
   <bundled-python> scripts/render_report_html.py
   ```

5. Report the commit, package versions, output inventory, warnings, and any
   missing artifact. This is structural and statistical verification, not proof
   of bitwise identity with a publication figure.

### Analyze a new amplicon dataset

1. Read [references/workflow.md](references/workflow.md).
2. Confirm the actual design, feature table orientation, taxonomy, sample
   metadata, tree/representative sequences, and sequencing-depth distribution.
3. Adapt the phase scripts to the new paths and design. Do not overwrite the
   pinned example outputs. Use a new output directory and record a data
   dictionary before filtering.
4. Follow the phase order: import and quality control; normalization; core
   taxa; alpha diversity; beta diversity; differential abundance; optional
   prediction; reporting.

## Non-negotiable analysis safeguards

- Keep rarefied, compositional, gene-count, and relative-abundance objects
  separate and choose the scale appropriate to each analysis.
- Filter chloroplast, mitochondria, and non-target kingdoms explicitly and log
  what changed. Never hide missing taxa or samples silently.
- Use multiple differential-abundance methods with different assumptions and
  report their overlap, rather than selecting one method by its P values.
- Interpret PERMANOVA with dispersion diagnostics. Interpret environmental
  associations and feature importance as associations, not causal effects.
- Treat machine-learning results as exploratory when sample size is small;
  report split size, confidence intervals, warnings, and null-rate evidence.
- Preserve the official Step 12 recovery behavior: disabling MaAsLin3 optional
  per-feature plots is allowed for the Windows path-length workaround; changing
  formula, filtering, normalization, significance thresholds, or fitted tables
  is not.
- Do not claim that the example maize data generalize to rice-wheat or another
  user project. Re-fit every model on the new data.
- Never commit credentials, machine-specific package libraries, large runtime
  installers, temporary files, or private data.

## Evidence and packaging

For this project, the frozen source commits, phases, statistical checks, known
warnings, and deliverables are summarized in
[references/workflow.md](references/workflow.md). The project root contains
the detailed Chinese report, machine-readable verification, scripts, outputs,
and run logs.
