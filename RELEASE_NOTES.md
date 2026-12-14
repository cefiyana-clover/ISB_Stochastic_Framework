# Historical Research Baseline — Release Notes

**Proposed tag:** `v0.1.0-research-baseline`  
**Status:** Release preparation; tag and GitHub Release must be created separately.  
**Prepared:** December 14, 2026.

This baseline preserves the existing stochastic-spatiotemporal research implementation and documents its scientific scope and limitations before fundamental audit and reconstruction.

## Included scope

- Four historical computational entry points in `SRC/`: data ingestion, spatiotemporal engine, multi-GPU Monte Carlo, and visualization.
- 148-region Destrieux cortical graph and synthetic metabolic reserve parameterization.
- Historical experiment configuration: 40 parameter-sweep conditions, 100,000 paired synthetic profiles evaluated in two regimes (200,000 trajectories), 10,000 integration steps per trajectory, and seven manuscript figures.
- README, contribution guidelines, research roadmap and citation metadata.

## Source identity

The code snapshot referenced for this documentation is repository commit `84aaf503f12d396ca22ea792e5e00df2ed04b1c1` (README revision). The final release should target the subsequent documentation-complete commit, after confirming that the following source blobs remain unchanged.

| Source path | Git blob SHA |
| --- | --- |
| `SRC/script01_data_ingestion.py` | `bfd91d6f1d70e2944cb4ed1122987007f51b0b85` |
| `SRC/script02_sde_pde_engine.py` | `7b44d949cb33c2cf9616fc81ce92167268867fec` |
| `SRC/script03_multigpu_montecarlo.py` | `2fc47a0d23c0bf6a1baa02abae33721334b1ba48` |
| `SRC/script04_master_visual_engine.py` | `8c8fdc9391fe9e4c233644269b3fbb6dcd06eafe` |
| `requirements.txt` | `18889c54280940cb1c4d6cb5df32c2a0d6c4` |

These are Git blob identities, not SHA-256 checksums or proof of equivalence to notebook cells or the archived simulation environment.

## Archived research resources

- Current manuscript: https://ssrn.com/abstract=6913658
- Historical Zenodo versions: https://doi.org/10.5281/zenodo.18289323
- Zenodo V15 dataset: https://doi.org/10.5281/zenodo.20593280
- Monte Carlo experimental artifacts: https://www.kaggle.com/datasets/cefiyana/isb-monte-carlo-200k-subject

Historical archive versions are not presumed to be equivalent to the current manuscript or source snapshot.

## Verification and limitations

The maintainer-directed AI-assisted Phase I examination of original research materials reported artifact-level traceability, including recomputation of historical table summaries and comparison of seven archived figures. This release preparation does not repeat that examination, execute the repository pipeline, verify a complete locked environment, or independently reproduce the large-scale simulation.

Open questions include mathematical and dimensional consistency, solver correspondence, formal bifurcation and stochastic escape claims, biological parameter calibration, regime attribution, and empirical testability.

The software is a research baseline, not a clinical, production-certified or fully validated system.

## Before publishing

- Confirm the final target commit and the unchanged source blob identities.
- Create the proposed tag only if it does not already exist.
- Publish as a pre-release, with the scientific limitations above and links to separately archived data.
- Keep the historical baseline immutable; document subsequent research changes separately.
