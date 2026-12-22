# ISB version history

[Overview](README.md) · [K4 P2 study guide](docs/K4_P2.md) · [Roadmap](ROADMAP.md)

## 22 December 2026 — Track B software and data

The [Track B directory](K4_P2/) on the default branch contains the execution notebook, four Python entry points and the CPU analysis tools. [Zenodo](https://doi.org/10.5281/zenodo.25507760) preserves the corresponding inputs, saved simulation results, execution notebook and manuscript package. See the [file inventory and verification instructions](K4_P2/README.md).

The dataset DOI [10.5281/zenodo.25507760](https://doi.org/10.5281/zenodo.25507760) identifies this deposit. Use the [collection DOI](https://doi.org/10.5281/zenodo.18289323) to reference the project across deposits. The original tag below remains separate.

| Feature | Historical research baseline | Track B experiment |
| --- | --- | --- |
| Synthetic profiles | 100,000 | 50,000 |
| Primary trajectories | 200,000 | 100,000 |
| Random inputs between regimes | Separate seed ranges | Matched within profile |
| ATP event rule | Minimum across regions below 0.50 mM for 20 consecutive steps | Same region below 0.50 mM at 21 consecutive regular observations |
| Clock | Historical day labels, step 0.1 | Uncalibrated model time, observation interval 0.1 |
| Computation | PyTorch, double precision, historical dual T4 setup | Double-precision CUDA kernels on H200 |
| Where to find it | [Frozen Git snapshot](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/tree/v0.1.0-research-baseline) | [Current code](K4_P2/), [analysis and results](https://doi.org/10.5281/zenodo.25507760) |

The distinction in event rules matters. The historical detector increments a single counter for a profile whenever its regional minimum is low. The identity of the lowest region can change during that sequence. K4 P2 requires a continuous sequence at one site. The two experiments also use different sampling designs and supply rules. Their frequencies cannot be pooled or compared as a measure of software accuracy.

## 14 December 2026 — Historical research baseline

**Published pre-release** · [v0.1.0-research-baseline](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/releases/tag/v0.1.0-research-baseline) · [Source snapshot](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/tree/7c7daf41377c48539320073a6899abffd08cad50) · [Original methods and tables](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/blob/v0.1.0-research-baseline/README.md)

The original study used 148 Destrieux regions, 40 parameter-sweep conditions and 10,000 steps per trajectory. The tagged documentation records the original equations, rates, figures, limitations and dissemination statistics. Terms such as “bifurcation” in historical output fields label operational events. Those labels alone do not establish a physical mechanism.

### Historical environment

To inspect the original code in its own checkout, use the published tag. These commands set up a Python environment on a Unix-like system. They do not launch a simulation.

```bash
git clone --branch v0.1.0-research-baseline --single-branch https://github.com/cefiyana-clover/ISB_Stochastic_Framework.git
cd ISB_Stochastic_Framework
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

For Windows PowerShell, use `.\.venv\Scripts\Activate.ps1` to activate the environment. The historical [requirements](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/blob/v0.1.0-research-baseline/requirements.txt) set minimum versions. They cannot reconstruct the exact historical installation.

1. [Stage 1](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/blob/v0.1.0-research-baseline/SRC/script01_data_ingestion.py) fetches atlas data and generates regional arrays. When run as a file, it writes under `SRC/ISB_Empirical_Vault/`. The tracked [top-level directory](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/tree/v0.1.0-research-baseline/ISB_Empirical_Vault) contains selected JSON files only. Run in a separate working copy so generated outputs stay separate from archived material.
2. [Stage 2](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/blob/v0.1.0-research-baseline/SRC/script02_sde_pde_engine.py) reads generated arrays and performs the historical sweep and recovery experiments.
3. [Stage 3](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/blob/v0.1.0-research-baseline/SRC/script03_multigpu_montecarlo.py) runs the large historical workload. Check the device selection and compute budget first. The script can fall back to CPU when CUDA is unavailable.
4. [Stage 4](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/blob/v0.1.0-research-baseline/SRC/script04_master_visual_engine.py) reads archived NPY and CSV outputs. Review the Kaggle input paths and figure output directory before running it elsewhere.

No cross-platform execution guarantee is implied. For the current manuscript’s CPU checks, use the [separate analysis guide](docs/K4_P2.md#check-the-saved-evidence-on-a-cpu).

### Historical file identities

These Git blob IDs identify the source files in the published tag. They provide a way to check that the historical code has been preserved. Each ID covers file content only.

| Path | Git blob ID |
| --- | --- |
| `SRC/script01_data_ingestion.py` | `bfd91d6f1d70e2944cb4ed1122987007f51b0b85` |
| `SRC/script02_sde_pde_engine.py` | `7b44d949cb33c2cf9616fc81ce92167268867fec` |
| `SRC/script03_multigpu_montecarlo.py` | `2fc47a0d23c0bf6a1baa02abae33721334b1ba48` |
| `SRC/script04_master_visual_engine.py` | `8c8fdc9391fe9e4c233644269b3fbb6dcd06eafe` |
| `requirements.txt` | `18889c54280940cb1c4d6cb5df32c2a0f2a0d6c4` |

### Earlier research records

Select the deposit that matches the analysis. The collection DOI and SSRN record may show later revisions.

- [SSRN manuscript record](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=6913658)
- [Zenodo collection](https://doi.org/10.5281/zenodo.18289323)
- [14 December deposit](https://doi.org/10.5281/zenodo.25208343)
- [Earlier dataset](https://doi.org/10.5281/zenodo.20593280)
- [Deterministic manuscript](https://doi.org/10.5281/zenodo.20410094)
- [Kaggle historical Monte Carlo data](https://www.kaggle.com/datasets/cefiyana/isb-monte-carlo-200k-subject)
