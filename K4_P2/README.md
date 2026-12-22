# Track B computation and reproducibility

[Study overview](../README.md) · [Zenodo dataset](https://doi.org/10.5281/zenodo.25507760) · [Numerical evidence](../docs/K4_P2.md) · [Figure and table crosswalk](reproducibility/EVIDENCE.md)

## Choose the files for your task

The [public deposit](https://doi.org/10.5281/zenodo.25507760) contains four files. For a first check, use the analysis package alone.

| File on Zenodo | Contents and use |
| --- | --- |
| `ISB_Manuscript_K4_P2_MDD_v1.1.zip` | Paired outcomes, design, graph, study tables, Python scripts, notebook, manuscript source and figures |
| `ISB Results Simulation Monte-Carlo 50k Profil.zip` | Run records and the nested `ISB_K4_P2_Result.zip` containing the original output package |
| `ISB_K4_P2_Input.zip` | Runtime bundle and remote launcher for full execution |
| `ISB_K4_P2_Track_B_5Cells.ipynb` | The five-cell Kaggle notebook that assembles and submits the simulation |

The analysis package provides selected outputs and summaries. Complete per-step states and the full device journal are outside its scope.

## Verify the saved results

Extract the manuscript ZIP into a fresh directory and open a terminal in the directory containing `SHA256SUMS.txt`. Use Python 3.12. These commands assume a Unix-like shell and GNU `sha256sum`.

```bash
sha256sum -c SHA256SUMS.txt
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -B verify_results.py
python -B checks/verify_printed.py
python -B make_figures.py --out regenerated --png
```

The expected paired counts are 1,077 in both regimes, 113 only in I, 4,015 only in II and 44,795 in neither. The last command writes seven PDFs and seven PNGs to `regenerated/`. Rendering can vary by environment. The [paired-count example](../docs/K4_P2.md#minimal-paired-count-check) works with NumPy and a single outcome file.

The scripts in [reproducibility/](reproducibility/) mirror the analysis code. When using them separately, preserve the package layout. They read the adjacent `data/` directory, and the printed-value check needs the matching LaTeX source. For figures alone, open the [self-contained notebook](reproducibility/ISB_Figures_Colab_v1.1.ipynb) in Google Colab with a CPU runtime. Its embedded data cover the plotted quantities.

## Review the simulation workflow

The [execution notebook](ISB_K4_P2_Track_B_5Cells.ipynb) targets Kaggle as a remote client and Modal as the compute service. Cells 1–4 hold the [input](ISB_Module_01.py), [reference](ISB_Module_02.py), [execution](ISB_Module_03.py) and [analysis](ISB_Module_04.py) sources. Their dependencies are inside the matching runtime. Running the four entry points in a bare checkout will leave those dependencies unresolved.

Cell 5 expects one copy of the Zenodo input archive or its extracted members under `/kaggle/input`. It checks the inputs and prompts for an action. An empty answer stops before contacting Modal. Full execution uses Kaggle Secrets, an ISB environment in Modal and compatible NVIDIA H200 capacity. The recorded run used double precision. Review the launcher, account settings and costs before submitting paid work. Keep tokens out of the notebook and repository.

A full rerun and a check of stored data answer different questions. The latter verifies reported calculations from retained observations. It cannot establish identity across GPU builds or recover intermediate states absent from the export.
