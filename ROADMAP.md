# ISB research roadmap

**22 December 2026** · [Project overview](README.md) · [Evidence guide](docs/K4_P2.md) · [Version history](RELEASE_NOTES.md)

The project investigates when a sustained regional ATP deficit can arise in a stochastic model of astrocytic energy supply and glutamate clearance. The current evidence comes from simulations, mathematical analysis and published aggregate observations. No new animal, tissue or clinical study forms part of this work.

## Research progress

| Phase | Status | Evidence and scope |
| --- | --- | --- |
| I. Inventory of the historical study | Completed for the available materials | Linked the earlier manuscript, four computational stages, numerical outputs and figures. |
| II. Scientific audit | Completed for the historical baseline | Examined the equations, biological assumptions, numerical implementation and interpretation of the original results. |
| III. Model reconstruction and qualification | Completed for the Track B design used here | Defined the revised state, paired design, observation rules, numerical controls and criteria for evaluating the computational questions. |
| IV. Monte Carlo experiment and review | K4 P2 completed, conclusions restricted to the reviewed scope | Evaluated 50,000 paired profiles. The [evidence guide](docs/K4_P2.md) separates descriptive findings from unresolved numerical and mechanistic questions. |
| V. Manuscript and dissemination | Manuscript v1.1 prepared, public packaging in progress | Document the analysis, publish a versioned set of reproducible materials and link each paper revision to the data it uses. |

A completed experiment can leave scientific questions open. P06, P08, P09 and PGEN all remain inconclusive. The existing [GitHub pre-release](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/releases/tag/v0.1.0-research-baseline) preserves the earlier research software.

## Immediate priority — reproducible public materials

1. Separate the CPU analysis and plotting tools from the full simulation runtime. Identify the exact inputs required for each.
2. Review redistribution rights, remove private operational details from public copies and generate checksums for the files actually distributed.
3. Test the public copies in a clean environment. Check all 50,000 profile IDs, the paired table, reported intervals, formal decisions and seven manuscript figures.
4. Link each public archive to its matching source snapshot. Add a version-specific DOI only after verifying the deposited contents.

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
