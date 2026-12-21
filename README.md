# The Bioenergetic Stability Index (ISB)
## A Computational Framework for Major Depressive Disorder Research

**When does a local increase in demand leave astrocytes short of ATP, and how long does the deficit last?** ISB studies this question in a stochastic model of 148 cortical regions. It links energy supply, glutamate clearance and metabolic reserve. Major depressive disorder (MDD) motivates the research question. All profiles in the simulation are synthetic.

[Study design and evidence](docs/K4_P2.md) · [Research roadmap](ROADMAP.md) · [Version history](RELEASE_NOTES.md) · [How to contribute](CONTRIBUTING.md) · [Citation](CITATION.cff)

> **Which version do you need?** The findings below describe **Track B v2.1, K4 P2**, reported in manuscript v1.1. The code, metadata and figures in this checkout belong to the [historical research baseline](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/releases/tag/v0.1.0-research-baseline). Reproducing K4 P2 requires separate files. This documentation update includes no new solver, dataset or manuscript release.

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

## Find the right material

| Goal | Where to start |
| --- | --- |
| Check the K4 P2 results | [Evidence guide](docs/K4_P2.md) with the paired table, observation rules, file names and CPU checks for the separate analysis package |
| Inspect the original experiment with 200,000 trajectories | [Tagged methods and results](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/blob/v0.1.0-research-baseline/README.md) and [historical Kaggle dataset](https://www.kaggle.com/datasets/cefiyana/isb-monte-carlo-200k-subject) |
| Browse the original implementation | [Source code](SRC/), [metadata](ISB_Empirical_Vault/), [seven historical figures](Manuscript_Figures/) and [environment requirements](requirements.txt) |
| Locate earlier deposits | [Zenodo collection](https://doi.org/10.5281/zenodo.18289323) and [version-specific links](RELEASE_NOTES.md) |

### Working with the historical code

The [setup guide](RELEASE_NOTES.md#historical-environment) covers dependencies, input paths and the execution order. The first three scripts use a vault relative to their location when run as files. The fourth looks for archived outputs in Kaggle input directories. Inspect paths before running any stage.

| Stage | Entry point | Purpose |
| --- | --- | --- |
| 1 | [Data ingestion](SRC/script01_data_ingestion.py) | Build the atlas-based graph and parameter arrays |
| 2 | [Spatiotemporal engine](SRC/script02_sde_pde_engine.py) | Run the parameter sweep and recovery experiments |
| 3 | [Monte Carlo](SRC/script03_multigpu_montecarlo.py) | Evaluate 100,000 historical profiles under two regimes in PyTorch |
| 4 | [Visualization](SRC/script04_master_visual_engine.py) | Render the historical figures from saved arrays and tables |

The name `ISB_Empirical_Vault` covers a mixture of atlas information, modeling assumptions and synthetic inputs. The historical regional capacity gradients are geometric approximations. They do not represent direct regional measurements of transporter density.

## Citation and use

For the computational study, identify the manuscript revision you consulted.

> Cefiyana (2026). *The Bioenergetic Stability Index (ISB): A Computational Framework for Major Depressive Disorder Research*. Manuscript v1.1, Track B v2.1, K4 P2.

Check the title and revision on the [SSRN record](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=6913658) before citing it. For software, cite the exact commit or tag using [CITATION.cff](CITATION.cff). For data, cite the specific deposit used. The earlier dataset and manuscript identifiers are listed in the [version history](RELEASE_NOTES.md#earlier-research-records).

The [GNU GPL v3](LICENSE) governs the source code. The historical manuscript carries separate CC BY-NC 4.0 terms. Dataset and third-party licenses apply separately. ISB has no clinical validation and provides no diagnostic or treatment guidance.

**Cefiyana** · Independent researcher and maintainer, Indonesia

[ORCID](https://orcid.org/0009-0008-4324-9515) · [Website](https://fiveleafclover.org) · [Email](mailto:cefiyana@fiveleafclover.org) · [Report an issue](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/issues)
