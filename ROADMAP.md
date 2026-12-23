# ISB research roadmap

**24 December 2026** · [Project overview](README.md) · [Comparative atlas (PDF)](docs/ISB_Comparative_Atlas.pdf) · [Evidence guide](docs/K4_P2.md) · [Version history](RELEASE_NOTES.md)

The project investigates when a sustained regional ATP deficit can arise in a stochastic model of astrocytic energy supply and glutamate clearance. The current evidence comes from simulations, mathematical analysis and published aggregate observations. No new animal, tissue or clinical study forms part of this work.

## Research progress

| Phase | Status | Evidence and scope |
| --- | --- | --- |
| I. Inventory of the historical study | Completed for the available materials | Linked the earlier manuscript, four computational stages, numerical outputs and figures. |
| II. Scientific audit | Completed for the historical baseline | Examined the equations, biological assumptions, numerical implementation and interpretation of the original results. |
| III. Model reconstruction and qualification | Completed for the Track B design used here | Defined the revised state, paired design, observation rules, numerical controls and criteria for evaluating the computational questions. |
| IV. Monte Carlo experiment and review | Track B completed with restricted conclusions | Evaluated 50,000 paired profiles. The [evidence guide](docs/K4_P2.md) separates descriptive findings from unresolved numerical and mechanistic questions. |
| V. Manuscript and dissemination | Public data and code available | [Zenodo dataset](https://doi.org/10.5281/zenodo.25507760), [implementation](K4_P2/) and [manuscript record](https://ssrn.com/abstract=6913658). |

## Three experimental designs

| Design | Distinct synthetic profiles | Primary paths | Status |
| --- | ---: | ---: | --- |
| [Original](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/tree/v0.1.0-research-baseline) | 100,000 | 200,000 | Completed historical experiment with a different event rule |
| Track A | 1,000,000 | 2,000,000 | Design fixed. Execution awaits funding and authorization. |
| [Track B](docs/K4_P2.md) | 50,000 | 100,000 | Completed paired experiment with restricted conclusions |

The [original detector](RELEASE_NOTES.md) allowed successive low readings at different sites. The paired designs require 21 consecutive observations at the same site and match random inputs across regimes. Frequencies from the original study and Track B cannot be pooled.

### What additional funding would support

Track A and Track B each use 20 equally weighted capacity-by-challenge cells. In Track B, the highest challenge band contributed 3,165 of the 3,902 net additional confirmations. An [analysis of the saved pairs](docs/K4_P2.md#reproduce-the-atlas-breakdown) locates this difference within the design. It does not establish a biological threshold.

| Allocation | Track A planned | Track B completed |
| --- | ---: | ---: |
| Profiles per cell | 50,000 | 2,500 |
| Profiles from scrambled Sobol blocks | 40,960 | 40,960 |
| Independent additional profiles | 959,040 | 9,040 |
| Primary trajectories, including the pilot | 2,000,000 | 100,000 |
| Additional scientific trajectories | 6,129,439 | 122,143 |
| Device checks and CPU references | 35,748 | 35,748 |
| **Total tasks** | **8,165,187** | **257,891** |

The last three task categories sum to the total. The profile counts describe the inputs. A repeated path uses the same profile. Each design includes 35,573 device checks and 175 CPU references. The Track A column reports the researcher's fixed allocation plan. The [Zenodo deposit](https://doi.org/10.5281/zenodo.25507760) documents Track B.

Both designs use 16 scrambled blocks of 128 profiles per cell. Track A would add 2,997 independent profiles per block per cell. Track B added 452 per cell in total. The larger sample mainly expands independent coverage. The focused tests still draw from 40,960 digital profiles.

Track A also specifies an intermediate comparison with finite storage under the earlier supply rule. This would help distinguish the effect of changing the stock and its calibration from subsequent changes in energy supply. The decomposition depends on the order of the changes.

## Proposed order of work

1. **Reproduce the reported endpoints.** Check paired counts, intervals and figures from the [public files](K4_P2/README.md). Record any disagreement and distinguish analysis errors from simulation differences.
2. **Resolve numerical uncertainty.** Revisit the 384 near-fold cases with independent calculations. Preserve the separation between agreement on event status and convergence of terminal concentrations.
3. **Test individual mechanisms.** Separate the effects of stock, substrate availability, regional capacity, feedback and spatial loading. Predefine contrasts and evaluate them on new held-out profiles. P06, P08, P09 and PGEN remain inconclusive in the existing study.
4. **Decide whether to expand.** Pilot each proposed panel, document its precision and cost, and scale only where additional profiles or replicas can resolve the question. A million-profile experiment remains conditional.

## Questions for subsequent studies

| Open question | Evidence that would help resolve it |
| --- | --- |
| Which changes drive the regime contrast? | Compare reserve delivery, substrate availability, local capacity and feedback under matched inputs. Vary one mechanism at a time and test interactions. |
| How reliable are paths near the fold? | Compare independent reference methods with coupled random inputs. Report terminal state errors, extreme cases and event timing separately, including region 90. |
| Can the four prespecified questions be resolved? | Establish numerical bounds over the relevant evaluation domains, repeat the required controls and retain held-out tests. Document new criteria before examining new outcomes. |
| How much localization comes from imposed weights? | Test alternative loading maps, matched spatial controls and independently constrained regional parameters. |
| Can simulated quantities be related to measurements? | Specify the compartment, observable, units and time calibration for each comparison. State in advance which measurements would contradict the model. |
| Can another group reproduce the computation? | Distribute the matching sources, environment, inputs and reference outputs. Compare restart behavior within a build and across builds separately. |

These are research priorities, with no promised completion dates or assumed outcomes. Future work should preserve the historical experiments and report adverse results as well as favorable ones.

[Contributing to ISB](CONTRIBUTING.md) · [Report a scientific or software issue](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/issues)
