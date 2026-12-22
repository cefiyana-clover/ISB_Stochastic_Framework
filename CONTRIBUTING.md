# Contributing to ISB

The Bioenergetic Stability Index (ISB) welcomes contributions in computational neuroscience, applied mathematics, biophysics and scientific software engineering. The project studies synthetic systems **in silico**. Clinical use has not been validated.

## Before contributing

- Read the [README](README.md), [research roadmap](ROADMAP.md), and [software license](LICENSE).
- Check [existing issues](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/issues) before opening a new one.
- For substantial changes to equations, model assumptions, parameterization or numerical algorithms, open an issue describing the proposed mechanism and evidence before implementing it.
- Contributions that challenge the hypotheses or reproduce negative results are welcome.

## Identify the study

For [historical code](RELEASE_NOTES.md#historical-environment), include the Git tag or commit, the stage in the [tagged source directory](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/tree/v0.1.0-research-baseline/SRC) and any local path changes. For [Track B K4 P2](docs/K4_P2.md), give the manuscript revision, the relevant table, figure or test ID and the version or checksum of the evidence you inspected. Say whether you checked a saved summary, regenerated a figure or reran the solver.

When reporting numerical differences, preserve profile pairing and the exact observation rule. Give the reference calculation, tolerance, number of affected profiles and whether the difference changes event status, timing, site, recovery or only a state value. A small example with synthetic inputs is welcome.

## Report an issue

Include the affected commit, operating system, Python and dependency versions, CPU/GPU configuration, relevant script/function or manuscript equation, expected and observed behavior, and a minimal reproducible example if applicable. For scientific concerns, identify the assumptions, derivation or evidence involved and distinguish demonstrated errors from unresolved questions.

Do not post private clinical data, credentials, proprietary materials or third-party data that cannot legally be redistributed.

## Submit a contribution

1. Fork the repository and create a descriptive branch.
2. For the current study, inspect the [Track B code](K4_P2/) and state which files from [Zenodo](https://doi.org/10.5281/zenodo.25507760) you used. Follow the [CPU verification instructions](K4_P2/README.md#verify-the-saved-results) before proposing a change to an analysis. The [historical environment](RELEASE_NOTES.md#historical-environment) belongs to the original study.
3. Keep changes focused. Distinguish documentation corrections, implementation fixes, numerical methods, model assumptions and biological parameter changes.
4. Support the change with analytical derivations, dimensional checks, small-scale numerical tests, convergence studies, controls or reproducible statistical comparisons as appropriate. Record settings, seeds, input provenance and observed outputs.
5. Preserve historical outputs. Store new experimental results separately, with a clear version or commit reference. Do not overwrite archived evidence to make it agree with a revised model.
6. Open a pull request summarizing the change, scientific rationale, tests performed, known limitations and any impact on earlier claims.

## Scientific review criteria

- Equations, units, numerical schemes and implementation must be traceable.
- Biological parameter sources should identify the species, tissue, compartment, measurement context, and transformation or assumptions used.
- Synthetic outcomes must not be presented as clinical observations.
- Threshold crossing is not sufficient evidence of bifurcation or a specific stochastic escape mechanism.
- Distinguish actual evidence, inference, planned tests and unresolved limitations.
- Do not tune the model solely to recover historical plots or expected conclusions.

No comprehensive automated test suite or cross-platform qualification is claimed at present. Report which tests you ran and identify any skipped checks. Full Monte Carlo runs are not a prerequisite for proposing a localized change.

## Licensing and attribution

Code contributions are made under the repository's GNU GPL v3 license. The separately published manuscript and external datasets retain their respective licenses. Submit only material you have the right to contribute and identify third-party sources and applicable terms. See [CITATION.cff](CITATION.cff) for software citation information.

The maintainer reviews changes for scientific integrity, reproducibility, and technical compatibility. Submission does not guarantee acceptance.

Maintained by [Cefiyana](https://fiveleafclover.org).
