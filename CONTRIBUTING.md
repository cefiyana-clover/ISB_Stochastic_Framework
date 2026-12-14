# Contributing to ISB

The Bioenergetic Stability Index (ISB) welcomes contributions in computational neuroscience, applied mathematics, biophysics and scientific software engineering. This is an active **in silico research project**, not a validated clinical tool.

## Before contributing

- Read the [README](README.md), [research roadmap](ROADMAP.md), and [software license](LICENSE).
- Check [existing issues](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/issues) before opening a new one.
- For substantial changes to equations, model assumptions, parameterization or numerical algorithms, open an issue describing the proposed mechanism and evidence before implementing it.
- Contributions that challenge the hypotheses or reproduce negative results are welcome.

## Report an issue

Include the affected commit, operating system, Python and dependency versions, CPU/GPU configuration, relevant script/function or manuscript equation, expected and observed behavior, and a minimal reproducible example if applicable. For scientific concerns, identify the assumptions, derivation or evidence involved and distinguish demonstrated errors from unresolved questions.

Do not post private clinical data, credentials, proprietary materials or third-party data that cannot legally be redistributed.

## Submit a contribution

1. Fork the repository and create a descriptive branch.
2. Inspect the relevant code under `SRC/` and review the historical experiment configuration before executing it. See the README for environment and Kaggle-specific path limitations.
3. Keep changes focused. Distinguish documentation corrections, implementation fixes, numerical methods, model assumptions and biological parameter changes.
4. Provide verification appropriate to the change: analytical derivations, dimensional checks, small-scale numerical tests, convergence studies, controls or reproducible statistical comparisons. Record settings, seeds, input provenance and observed outputs.
5. Preserve historical outputs. Store new experimental results separately, with a clear version or commit reference. Do not overwrite archived evidence to make it agree with a revised model.
6. Open a pull request summarizing the change, scientific rationale, tests performed, known limitations and any impact on earlier claims.

## Scientific review criteria

- Equations, units, numerical schemes and implementation must be traceable.
- Biological parameter sources should identify the species, tissue, compartment, measurement context, and transformation or assumptions used.
- Synthetic outcomes must not be presented as clinical observations.
- Threshold crossing is not sufficient evidence of bifurcation or a specific stochastic escape mechanism.
- Distinguish actual evidence, inference, planned tests and unresolved limitations.
- Do not tune the model solely to recover historical plots or expected conclusions.

No comprehensive automated test suite or cross-platform qualification is claimed at present. Document tests actually performed; do not label an unexecuted test as passing. Full Monte Carlo runs are not a prerequisite for proposing a localized change.

## Licensing and attribution

Code contributions are made under the repository's GNU GPL v3 license. The separately published manuscript and external datasets retain their respective licenses. Submit only material you have the right to contribute and identify third-party sources and applicable terms. See [CITATION.cff](CITATION.cff) for software citation information.

The maintainer reviews changes for scientific integrity, reproducibility, and technical compatibility. Submission does not guarantee acceptance.

Maintainer: Cefiyana — https://fiveleafclover.org
