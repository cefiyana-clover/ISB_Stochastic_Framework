# ISB Research and Development Roadmap

**Scope:** In silico scientific research and open-source software development.  
**Status snapshot:** December 14, 2026.  
**Maintainer:** Cefiyana.

The roadmap is evidence-driven. Future milestones are conditional on scientific findings, resource availability and successful verification, not promises of a particular mechanism, result, or release date.

## Fundamental objectives

| Objective | Qualification target |
| --- | --- |
| Mathematical rigor and coherence | Consistent equations, dimensions, solver correspondence, justified nonlinear dynamics and numerical convergence |
| Biological plausibility and biophysical validity | Coherent energy and material balances, physiological parameter provenance, defensible compartments and time scales |
| Empirical testability and experimental validation readiness | Measurable observables, discriminative predictions, uncertainty and explicit falsification criteria |

## Research phases

| Phase | Status | Exit evidence |
| --- | --- | --- |
| Historical baseline | Implemented; simulations completed historically | Versioned source and linked archived outputs; limitations recorded |
| I — Comprehensive scientific assimilation | Completed within available material coverage | Maintainer-directed AI-assisted inventory, architecture register and evidence triangulation; no full reproduction claimed |
| II — Independent fundamental scientific audit | Planned / next | Claim-to-evidence mapping, systemic findings, diagnostic evidence, readiness gaps and falsification plan |
| III — Fundamental falsification | Planned | Tests distinguishing proposed mechanisms from alternatives, with controls and decision criteria |
| IV — Eliminative scientific reconstruction | Conditional | Evidence-supported model and solver changes with preserved historical baseline |
| V — Comprehensive in silico validation | Conditional | Mathematical and numerical qualification, sensitivity, robustness and reproducibility evidence |
| VI — Experimental validation readiness | Development objective | Model-to-observable mapping and testable predictions for future external experimental collaboration |

## Priority research questions

- Determine continuous/discrete equation consistency and whether solver discrepancies materially affect outcomes.
- Establish whether claimed nonlinear transitions correspond to bifurcations, stochastic escape, transient dynamics or another mechanism.
- Investigate energy balance, effective glycogen capacity, physiological time scales and glutamate compartment interpretation.
- Separate regime mechanisms and regional loading effects with controlled comparisons.
- Establish biological parameter provenance and calibrate where evidence supports it.
- Map internal model states to experimentally measurable quantities without treating synthetic events as patient outcomes.

## Software engineering workstreams

| Workstream | Planned work | Acceptance evidence |
| --- | --- | --- |
| Reproducibility | Document historical and supported environments; pin qualified dependencies and input versions | Clean-environment setup and recorded execution results |
| Testing | Add small deterministic fixtures, dimension and conservation checks, convergence tests and seeded stochastic controls | Automated repeatable tests with expected tolerances |
| Portability | Separate Kaggle paths and device configuration from numerical logic | Verified CPU/small-scale and supported GPU execution paths |
| Architecture | Separate model equations, parameterization, solvers and experiment orchestration as justified by audit | Traceable interfaces and regression evidence |
| Research artifacts | Link datasets, configuration, outputs and versioned code | Manifest and provenance records; checksum verification where available |
| Community | Document contribution process, citations, issues and research releases | Public documentation and actionable evidence-based reports |

## Release policy

The existing implementation is a historical research baseline, not a production-certified or clinically validated model. A subsequent release should specify the exact commit, included files, compatible environment where tested, actual checks, known limitations, and relationships to archived experiment versions.

Do not claim independent validation or complete reproduction without evidence. Do not alter historical experimental artifacts to match a new model.

Wet-lab, animal, and clinical experiments are outside the current execution scope. Future laboratory studies would require independent collaborators, appropriate approvals and resources.

See [CONTRIBUTING.md](CONTRIBUTING.md) for participation and [README.md](README.md) for technical context.
