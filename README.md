# The Bioenergetic Stability Index (ISB)
## A Computational Framework for Major Depressive Disorder Research

**When does a local increase in demand leave astrocytes short of ATP, and how long does the deficit last?** ISB studies this question in a stochastic model of 148 cortical regions. It links energy supply, glutamate clearance and metabolic reserve. Major depressive disorder (MDD) motivates the research question. All profiles in the simulation are synthetic.

[Monte Carlo dataset on Zenodo](https://doi.org/10.5281/zenodo.25507760) · [Manuscript on SSRN](https://ssrn.com/abstract=6913658) · [Code and notebooks](K4_P2/) · [Research roadmap](ROADMAP.md)

## Start here

**Track B** is the completed paired simulation. The [Zenodo archive](https://doi.org/10.5281/zenodo.25507760) contains the inputs, saved results, execution notebook and analysis package. The [GitHub implementation](K4_P2/) contains the four modules, two notebooks and CPU verification scripts.

| I want to… | Start with |
| --- | --- |
| Inspect the study design, outcomes and limitations | [Study and evidence guide](docs/K4_P2.md) |
| Regenerate all seven manuscript figures | [Self-contained figures notebook](K4_P2/reproducibility/ISB_Figures_Colab_v1.1.ipynb) or [Python plotting script](K4_P2/reproducibility/make_figures.py) |
| Verify the paired results and printed values | [CPU instructions](K4_P2/README.md#verify-the-saved-results), [analysis checks](K4_P2/reproducibility/verify_results.py) and [manuscript checks](K4_P2/reproducibility/checks/verify_printed.py) |
| Review the complete simulation workflow | [Five-cell notebook](K4_P2/ISB_K4_P2_Track_B_5Cells.ipynb) and [runtime requirements](K4_P2/README.md#review-the-simulation-workflow) |
| Compare the original study, Track A and Track B | [Comparative atlas (PDF)](docs/ISB_Comparative_Atlas.pdf) · [Designs and funding priorities](ROADMAP.md#three-experimental-designs) · [Historical source](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/tree/v0.1.0-research-baseline/SRC) |

The CPU checks use saved observations. The execution notebook can submit paid jobs to Modal. The [analysis dependencies](K4_P2/reproducibility/requirements.txt) apply to the CPU checks. The top-level requirements file belongs to the original study.

## What the paired experiment found

The study ran each of **50,000 profiles** twice with matched random inputs, yielding **100,000 primary trajectories**. Regime I supplied non-depleting assistance. Regime II coupled a finite reserve to substrate availability, local capacity and regulated production. These changes were tested together.

A model event required ATP **below 0.50 mM in the same region for 21 consecutive observations** spanning two model time units. The model clock has no assigned duration in hours or days.

| Primary outcome | Regime I | Regime II | II minus I |
| --- | ---: | ---: | ---: |
| Profiles with a confirmed episode | 1,190 | 5,092 | +3,902 |
| Fraction of all 50,000 profiles | 2.380% | 10.184% | **+7.804 percentage points** |
| Mean focal ATP deficit, Q | 0.00250935 | 0.01768568 | +0.01517633 |

The descriptive 95% simulation interval for the frequency difference was **7.633 to 7.975 percentage points**. It measures sampling variability under this design. The experiment cannot estimate MDD prevalence, individual risk or the isolated effect of reserve depletion.

**Why the index alone is insufficient.** Both runs of each profile had the same baseline capacity-to-load score. Yet 4,015 profiles confirmed only in II and 113 only in I. A rule using the baseline score alone must give each pair the same answer, so it cannot reproduce both outcomes for those 4,128 pairs.

All affected profiles in the primary panel met the model recovery rule within follow-up. In a separate test near a turning point, event classifications agreed across the tested grids while terminal errors for glutamate and reserve grew. Four prespecified questions about feedback, prediction, noise sensitivity and localization remain **inconclusive**. See the [paired counts, numerical checks and interpretation](docs/K4_P2.md).

## Research priorities

The highest challenge band contained one fifth of the profiles and accounted for 3,165 of the 3,902 net additional confirmations. The [comparative atlas (PDF)](docs/ISB_Comparative_Atlas.pdf) shows the [breakdown across all 20 cells](docs/K4_P2.md#reproduce-the-atlas-breakdown). The [roadmap](ROADMAP.md#proposed-order-of-work) prioritizes independent numerical checks before a decision on the proposed million-profile Track A experiment.

## Computational implementation

| Module | Role |
| --- | --- |
| [01 · Inputs](K4_P2/ISB_Module_01.py) | Assemble the scientific inputs and experimental schedule |
| [02 · References](K4_P2/ISB_Module_02.py) | Evaluate CPU references and numerical controls |
| [03 · Simulation](K4_P2/ISB_Module_03.py) | Coordinate trajectory execution and recovery |
| [04 · Analysis](K4_P2/ISB_Module_04.py) | Compute summaries, statistical checks and reports |

These are entry points. The execution notebook combines them with the runtime from Zenodo. The [evidence crosswalk](K4_P2/reproducibility/EVIDENCE.md) maps figures and claims to the files inside the analysis package.

## Original study

The original 200,000-trajectory study used different event rules, random inputs and supply assumptions. Its [scripts](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/tree/v0.1.0-research-baseline/SRC), [regional metadata](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/tree/v0.1.0-research-baseline/ISB_Empirical_Vault), [figures](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/tree/v0.1.0-research-baseline/Manuscript_Figures) and [methods](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/blob/v0.1.0-research-baseline/README.md) remain available in the [historical release](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/releases/tag/v0.1.0-research-baseline). See the [version history](RELEASE_NOTES.md) before comparing results.

## Citation and use

- **Dataset.** Cefiyana (2026). *The Bioenergetic Stability Index (ISB): A Computational Framework for Major Depressive Disorder Research — Monte Carlo Dataset and Reproducibility Archive*. Zenodo. [10.5281/zenodo.25507760](https://doi.org/10.5281/zenodo.25507760).
- **Manuscript.** Cefiyana (2026). *The Bioenergetic Stability Index (ISB): A Computational Framework for Major Depressive Disorder Research*. [SSRN record](https://ssrn.com/abstract=6913658). Identify the revision you consulted.
- **Software.** Cite the Git commit or tag used in your analysis. See [CITATION.cff](CITATION.cff) and the [contribution guide](CONTRIBUTING.md).

The [license](LICENSE) covers the repository source code. Consult the publication records for the terms governing the dataset, manuscript and third-party materials. ISB has no clinical validation and provides no diagnostic or treatment guidance.

**Cefiyana** · Independent researcher and maintainer, Indonesia

[ORCID](https://orcid.org/0009-0008-4324-9515) · [Website](https://fiveleafclover.org) · [Email](mailto:cefiyana@fiveleafclover.org) · [Report an issue](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/issues)
