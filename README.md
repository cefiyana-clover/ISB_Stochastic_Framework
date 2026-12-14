# The Bioenergetic Stability Index (ISB): A Multi-Scale Stochastic-Spatiotemporal Framework of Focal Phase Transitions in Major Depressive Phenotypes

![Status](https://img.shields.io/badge/Status-Active_Research_%26_Development-blue)
![Research](https://img.shields.io/badge/Research-In_Silico-purple)
![Simulation](https://img.shields.io/badge/Monte_Carlo-200K_Trajectories-darkgreen)
![Precision](https://img.shields.io/badge/Compute-PyTorch_CUDA_Float64-blue)
![Atlas](https://img.shields.io/badge/Cortical_Atlas-Destrieux_148_ROIs-orange)
![License: GPL v3](https://img.shields.io/badge/Code_License-GPLv3-blue.svg)
![License: CC BY-NC 4.0](https://img.shields.io/badge/Manuscript_License-CC_BY--NC_4.0-lightgrey.svg)

## Overview

ISB is an independently maintained, open-source computational neuroscience research framework investigating the potential emergence of focal astrocytic bioenergetic instability under chronic allostatic load. It integrates nonlinear dynamical systems, stochastic processes, astrocytic metabolism, glutamate homeostasis, slow regulatory dynamics, mitochondrial reserve, glycogen dynamics, and cortical network modeling.

Its central hypothesis is that interactions among metabolic vulnerability, cumulative stress, regulatory changes, and stochastic fluctuations may contribute to localized bioenergetic transitions relevant to major depressive phenotypes.

| Computational component | Historical configuration |
| --- | --- |
| Cortical representation | 148 Destrieux regions |
| Mathematical framework | Stochastic graph reaction-diffusion system |
| Synthetic population | 100,000 paired profiles |
| Simulation trajectories | 200,000 across two regimes |
| Integration horizon | 1,000 simulated days |
| Time step | 0.1 day |
| Steps per trajectory | 10,000 |
| Parameter sweep | 40 configurations |
| Historical GPU configuration | Dual Tesla T4, PyTorch CUDA Float64 |
| Publication figures | 7 |

**Research status:** Active in silico research and development. Mathematical coherence, numerical reliability, biological plausibility, and empirical testability remain under investigation. ISB is not a clinically validated diagnostic, prognostic, or therapeutic system.

---

**Project documentation:** [Contributing](CONTRIBUTING.md) · [Research roadmap](ROADMAP.md) · [Citation metadata](CITATION.cff) · [Baseline release notes](RELEASE_NOTES.md)

## 1. Scientific and Mathematical Architecture

The manuscript proposes coupled nonlinear Itô stochastic dynamics with graph-based spatial coupling. The historical implementation uses a Patankar-type semi-implicit Euler–Maruyama-inspired scheme with explicit lower-bound clipping ($\Delta t=0.1$ day). Formal dimensional consistency, unconditional positivity, bistability, convergence, and correspondence between the continuous equations and numerical implementation require further investigation.

### A. Cooperative Hill Kinetics and Coupled Stochastic Dynamics
Astrocytic glutamate clearance is represented phenomenologically through ATP-dependent transport capacity and substrate saturation. The historical model initializes astrocytic ATP at 3.0 mM and glutamate at 0.002 mM. The response functions represent proposed energetic dependencies rather than independently established molecular rate laws:

$$
f_{\mathrm{atp}}(A_i) = \frac{A_i^2}{K_{m,\mathrm{ATP}}^2 + A_i^2}, \quad f_{\mathrm{auto}}(A_i) = \frac{A_i^2}{K_{m,\mathrm{auto}}^2 + A_i^2}, \quad f_{\mathrm{glu}}(G_i) = \frac{G_i}{K_{m,G} + G_i}, \quad \chi_{\mathrm{crisis}}(A_i) = \frac{\theta_{\mathrm{glyc}}^4}{\theta_{\mathrm{glyc}}^4 + A_i^4}
$$

$$
J_{\mathrm{EAAT},i}(A_i, G_i, t) = V_{\max,i}^*(t) \cdot f_{\mathrm{atp}}(A_i) \cdot f_{\mathrm{glu}}(G_i)
$$

where $K_{m,\mathrm{ATP}} = 0.400\ \mathrm{mM}$, $K_{m,\mathrm{auto}} = 0.450\ \mathrm{mM}$, $K_{m,G} = 0.020\ \mathrm{mM}$ ($20.0\ \mu\mathrm{M}$), and $\theta_{\mathrm{glyc}} = 1.20\ \mathrm{mM}$. The continuous stochastic equations proposed in the manuscript for cytosolic astrocytic ATP ($A_i(t)$) and extracellular synaptic/perisynaptic glutamate ($G_i(t)$) across each cortical parcel $i \in \{1, \dots, 148\}$ are:

$$
dA_i = \left[ P_{\mathrm{glyc},i}^0 + P_{\max,i}^{(m)} f_{\mathrm{auto}}(A_i) + J_{\mathrm{glyc},i}(A_i, R_{\mathrm{rec},i}) - \sigma_{\mathrm{stoich}}\left(J_{\mathrm{EAAT},i}(A_i, G_i, t) + J_{\mathrm{stress},i}(G_i, t) f_{\mathrm{atp}}(A_i)\right) - k_{\mathrm{house},i} A_i \right] dt + \sigma_A A_i dW_{A,i}(t)
$$

$$
dG_i = \left[ J_{\mathrm{syn},i}^0 + V_{\mathrm{influx},i}(t) + J_{\mathrm{spillover},i}(A_i, t) - J_{\mathrm{EAAT},i}(A_i, G_i, t) - k_{\mathrm{spill}} G_i - D_G \sum_{j=1}^{148} L_{ij} G_j \right] dt + \sigma_G G_i dW_{G,i}(t)
$$

The historical effective energetic cost coefficient is $\sigma_{\mathrm{stoich}}=2.0$, motivated by sodium-gradient restoration and glutamine synthesis. Its compartmental and stoichiometric interpretation requires further verification. The stochastic amplitudes are $\sigma_A=0.065\ \mathrm{day}^{-1/2}$ and $\sigma_G=0.025\ \mathrm{day}^{-1/2}$.

Potential saddle-node bifurcations, critical slowing down, metastability, and Kramers-type escape are research hypotheses requiring dedicated mathematical and computational tests. The operational ATP threshold $\theta_c=0.50\ \mathrm{mM}$ defines a numerical event; crossing it alone does not establish a bifurcation or a clinical failure threshold.

### B. Callosal-Constrained Cortical Network and Bilateral Insular Anchoring
Cortical topology is parcellated into $N = 148$ bilateral gyral and sulcal regions defined by the Destrieux cortical atlas (`aparc.a2009s`).
* **Viscerosensory Insular Epicenters:** The proposed interoceptive pathway is represented by model load weights anchored bilaterally at the primary posterior interoceptive insula (`L & R G_Ins_lg_and_S_cent_ins`, node indices `16` and `90`, $w_i = 0.35$ per hemisphere) and secondary anterior visceromotor insula (`L & R G_insular_short`, node indices `17` and `91`, $w_i = 0.15$ per hemisphere).
* **Corpus Callosum Waypoint Routing:** Interhemispheric effective geometric distances $d_{\mathrm{eff}}(i, j)$ are routed through MNI152 corpus callosum waypoints — Genu $(0, +26, +6)\ \mathrm{mm}$, Body $(0, -10, +24)\ \mathrm{mm}$, and Splenium $(0, -34, +14)\ \mathrm{mm}$ — weighted by a homotopic symmetry mask to reduce artificial cross-fissure Euclidean shortcuts prior to constructing the graph Laplacian $L = D - W$.

The historical connectivity matrix is a geometric approximation, not independently measured DTI tractography. Insular load weights are model assumptions motivated by the proposed interoceptive mechanism.

### C. Slow Regulatory Dynamics of *SLC1A2*
Systemic allostatic load is represented through an effective first-order filter with a historical time constant of 45 days:

$$
\frac{d\Omega_{\mathrm{eff}}}{dt}=\frac{\Omega_{\mathrm{ext}}-\Omega_{\mathrm{eff}}}{\tau_{\mathrm{BBB}}}.
$$

The reduced chromatin-accessibility model represents hypothesized stress-associated regulation of transporter availability, with $\Delta_{\max}=0.50$, $k_{\mathrm{meth}}=0.0045\ \mathrm{day}^{-1}$ and $k_{\mathrm{demeth}}=0.0060\ \mathrm{day}^{-1}$:

$$
\frac{dE_i}{dt} = \left(k_{\mathrm{demeth}} \mathcal{B}_m\right)\left(1.0 - E_i(t)\right) - k_{\mathrm{meth}}\left(\Omega_{\mathrm{eff}}(t) - 1.0\right)\left(E_i(t) - (1.0 - \Delta_{\max})\right)
$$

$$
\frac{du_i}{dt} = \alpha_0 E_i(t) - \beta_{\mathrm{eff}} u_i(t), \qquad \frac{ds_i}{dt} = \beta_{\mathrm{eff}} u_i(t) - \gamma_{\mathrm{eff}} s_i(t), \qquad V_{\max,i}^*(t) = V_{\max,i}^0 \cdot \mathrm{clip}\left(\frac{s_i(t)}{s_0}, 0.50, 1.0\right)
$$

The historical parameterization uses maturation rate $\beta_{\mathrm{eff}} = 0.25\ \mathrm{day}^{-1}$ and functional membrane EAAT2 turnover rate $\gamma_{\mathrm{eff}} = 0.12\ \mathrm{day}^{-1}$ ($t_{1/2,\mathrm{EAAT2}} \approx 5.8\ \mathrm{days}$). These effective rates are not established universal physiological constants. Molecular glucocorticoid signaling, histone modifications, and individual CpG sites are not simulated explicitly.

### D. Dual-Regime Architecture
To investigate structural metabolic vulnerability and dynamic reserve-dependent overload, the same 100,000 synthetic profiles are evaluated under two configurations, yielding 200,000 trajectories:
1. **Regime I (Chronic Senescence-Driven Attrition):** Models emergency astrocytic glycogenolysis as a non-depleting structural buffer ($R_{\mathrm{rec},i}(t) \equiv 1.0$), representing structural vulnerability through a synthetic mitochondrial reserve score ($\mathrm{RBS}_m$) and chronological senescence ($\Delta S_{\mathrm{mito}}(\mathrm{Age}_m)$, declining at $k_{\mathrm{sen}} = 0.0045\ \mathrm{year}^{-1}$ after $\mathrm{Age}_{\mathrm{peak}} = 30.0\ \mathrm{years}$).
2. **Regime II (Dynamic Allostatic Overload and Metabolic Reserve):** Introduces an effective dynamic recovery reserve $R_{\mathrm{rec},i}(t) \in [0, 1]$ with a historical numerical capacity $C_{\mathrm{glyc}}=6.0$ and resynthesis rate $k_{\mathrm{syn}} = \gamma_{\mathrm{eff}} = 0.12\ \mathrm{day}^{-1}$:

$$
\frac{dR_{\mathrm{rec},i}}{dt} = \left(k_{\mathrm{syn}} \mathcal{B}_m\right) f_{\mathrm{auto}}(A_i(t)) \left(1.0 - R_{\mathrm{rec},i}(t)\right) - \frac{\rho_{\mathrm{glyc}} R_{\mathrm{rec},i}(t) \chi_{\mathrm{crisis}}(A_i) \left(1.0 + w_i(\Omega_{\mathrm{eff}}(t) - 1.0)\right)}{C_{\mathrm{glyc}}}
$$

---

## 2. Historical In Silico Experimental Results

The effective reserve capacity requires dimensional and biophysical qualification. Regimes differ in reserve dynamics, emergency energy support, energetic protection and stochastic realizations. Their differences cannot yet be attributed solely to glycogen depletion.

### A. Monte Carlo summary

| Synthetic Reserve Tier | Mean $\mu_{\mathrm{RBS}}$ | High-load profiles ($\Omega_{\mathrm{ext}} > 3.0$) | Regime I Event Rate | Regime I Median $t_c$ (Days) | Regime II Event Rate | Regime II Median $t_c$ (Days) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Tier IV (Low Reserve)** | `0.9457` | `8,320` | `69.75%` | `106.10` | `85.70%` | `93.10` |
| **Tier III (Moderate-Low)** | `0.9810` | `8,423` | `63.07%` | `118.40` | `81.02%` | `102.20` |
| **Tier II (Moderate-High)** | `1.0109` | `8,153` | `55.86%` | `123.30` | `75.17%` | `108.40` |
| **Tier I (High Reserve)** | `1.0462` | `8,282` | `46.64%` | `135.20` | `67.88%` | `118.90` |
| **Total Cohort (All Loads)** | `1.0000` | `100,000` | **`21.20%`** (Age `57.03`) | — | **`29.81%`** (Age `55.03`) | — |
| **Young Profiles (Age 20–35, $\Omega_{\mathrm{ext}} > 3.2$)** | — | 6,548 | **`38.36%`** | — | **`64.66%`** | — |

---

The total cohort row includes all load conditions. Reserve tiers are synthetic model parameterizations, not validated genetic risk categories. Event rates are not clinical incidence or individual disease risks.

### B. Paired outcomes, localization and recovery

A maintainer-directed examination of archived simulation outputs reported 21,204 events in Regime I and 29,814 in Regime II, or 8,610 additional events. Among profiles with events in both regimes, the median event time was 29.55 days earlier in Regime II. The profiles share synthetic inputs but not identical stochastic realizations.

Across 40 parameter-sweep configurations and 148 regions (5,920 region-configuration combinations), only posterior insular nodes 16 and 90 crossed the 0.50 mM threshold in stored daily trajectories. Whether this localization is an emergent mechanism or primarily a consequence of predefined regional loading remains open.

In two historical Regime II recovery trajectories, external load was reduced from 3.65 to 1.20 after day 550:

| Synthetic profile | Final recorded ATP | Percentage of 3.0 mM reference |
| --- | ---: | ---: |
| Age 25 | 2.948775 mM | 98.29% |
| Age 60 | 0.130391 mM | 4.35% |

These results motivate investigation of state-dependent recovery. They do not establish permanent hysteresis, clinical remission, or treatment necessity.

---

## 3. Modular Pipeline Architecture

| Stage | Source | Function |
| --- | --- | --- |
| 01 | [Data ingestion](SRC/script01_data_ingestion.py) | Destrieux atlas, geometric graph, regional parameter arrays, synthetic reserve distributions |
| 02 | [Spatiotemporal engine](SRC/script02_sde_pde_engine.py) | 40 parameter-sweep configurations and two post-stress recovery experiments |
| 03 | [Multi-GPU Monte Carlo](SRC/script03_multigpu_montecarlo.py) | 100,000 profiles per regime, 10,000 steps per trajectory, PyTorch CUDA Float64 |
| 04 | [Visualization engine](SRC/script04_master_visual_engine.py) | Reads archived NPY and CSV outputs and produces seven scientific figures |

**Parameter provenance:** The archived historical execution uses deterministic MNI-coordinate gradients for regional production capacity (6.20–8.60 mM/day) and transporter capacity (3.60–5.80 mM/day). These arrays are not direct AHBA transcriptomic or PET-derived EAAT2 measurements. External data calibration is an active development objective.

The historical directory name `ISB_Empirical_Vault` does not imply that its contents are exclusively empirical: they include geometric approximations, model parameters and synthetic outputs.

---

## 4. Installation and Reproducibility

### Environment setup

```bash
git clone https://github.com/cefiyana-clover/ISB_Stochastic_Framework.git
cd ISB_Stochastic_Framework
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

For Windows PowerShell, activate with `.\.venv\Scripts\Activate.ps1`. CUDA-compatible PyTorch and appropriate GPU resources are required for the historical GPU stage; see https://pytorch.org/get-started/locally/.

The current requirements file declares minimum versions rather than a locked historical environment and may not enumerate every runtime dependency. Local installation and cross-platform execution have not been comprehensively qualified.

### Pipeline entry points

Review Kaggle-specific paths, external inputs, GPU device settings, and output directories before execution. These are verified repository filenames, not a guarantee of out-of-the-box local execution.

```bash
python SRC/script01_data_ingestion.py
python SRC/script02_sde_pde_engine.py
python SRC/script03_multigpu_montecarlo.py
python SRC/script04_master_visual_engine.py
```

### Public research artifacts

- [Current stochastic-spatiotemporal manuscript (SSRN)](https://ssrn.com/abstract=6913658)
- [Historical Zenodo archive — all versions](https://doi.org/10.5281/zenodo.18289323)
- [Zenodo V15 — archived dataset](https://doi.org/10.5281/zenodo.20593280)
- [Zenodo V14 — earlier deterministic manuscript](https://doi.org/10.5281/zenodo.20410094)
- [Kaggle — Monte Carlo experimental dataset](https://www.kaggle.com/datasets/cefiyana/isb-monte-carlo-200k-subject)

Start with archived outputs when inspecting existing statistics and figures. Historical Zenodo versions should not be assumed identical to the current stochastic model.

### Reproducibility status

A maintainer-directed, AI-assisted Phase I examination of the manuscript, notebook and archived outputs reported coverage of 19 pages, 28 equations, four code cells, 124 archived files and 112 numerical arrays. Principal summaries in Tables 1 and 2 were recalculated, and seven archived figures were compared with the manuscript images. This supports reported artifact-level traceability, not independent reproduction of the full simulation or biological validation.

---

## 5. Research Dissemination and Open Science

Public platform statistics recorded on **December 14, 2026**:

| Platform | Metric | Count |
| --- | --- | ---: |
| Zenodo | Views across all versions | 991 |
| Zenodo | Downloads across all versions | 1,256 |
| Zenodo | Downloaded data volume | 4.7 GB |
| Zenodo V15 — Dataset | Views / downloads | 111 / 241 |
| Zenodo V14 — Earlier manuscript | Views / downloads | 113 / 56 |
| SSRN | Abstract views / manuscript downloads | 182 / 75 |

Version-specific Zenodo counts are included in the aggregate totals. These metrics indicate artifact dissemination, not verified unique software users, independent adoption, or scientific validation.

---

## 6. Active Research and Development Roadmap

ISB development is organized around three objectives:

1. **Mathematical rigor and coherence:** dimensional consistency, continuous-to-discrete correspondence, solver convergence, stability, bifurcation analysis, stochastic mechanisms, sensitivity and identifiability.
2. **Biological plausibility and biophysical validity:** energy balance, glycogen reserve, physiological time scales, biological compartments, parameter provenance and calibration, alternative mechanisms.
3. **Empirical testability and experimental validation readiness:** mapping model states to measurable observables, observation operators, discriminative quantitative predictions, uncertainty and falsification criteria.

| Research phase | Status |
| --- | --- |
| Initial computational framework | Implemented |
| Historical parameter sweeps and Monte Carlo | Completed |
| Phase I — Scientific assimilation | Completed within available material coverage |
| Phase II — Fundamental scientific audit | Next phase |
| Phase III — Systematic falsification | Planned |
| Scientific reconstruction and in silico validation | Planned, subject to findings |
| Experimental validation readiness | Development objective |
| Wet-lab and clinical validation | Not performed |

### Open-source engineering priorities

- Automated mathematical and numerical regression tests.
- Reproducible dependency environments and CPU/GPU compatibility.
- Modular numerical solvers and independent output verification.
- Data provenance, documentation, versioned releases and contribution workflows.

Development decisions will prioritize scientific evidence over preservation of historical outputs.

---

## 7. Community Contributions

Contributions are welcome in mathematical verification, numerical methods, reproducibility, biological parameter calibration, alternative models, scientific software testing, visualization and documentation.

Report defects or scientific concerns through [GitHub Issues](https://github.com/cefiyana-clover/ISB_Stochastic_Framework/issues). Include the commit, environment, relevant equation or function, expected versus observed behavior, and a minimal reproducible example or supporting evidence where applicable.

For pull requests, use a separate branch and explain the rationale and verification results. Distinguish implementation corrections from changes to numerical methods, model assumptions, biological parameters, or scientific hypotheses. Do not silently change the interpretation of historical experiments.

---

## 8. Scientific Limitations

The population is synthetic, not a patient cohort. Historical outputs establish computational behavior under the specified implementation, not biological or clinical validity. Formal bistability, saddle-node bifurcation, Kramers escape, permanent hysteresis, and complete dimensional and biophysical consistency remain open questions. No new wet-lab, animal, or human-subject experiments have been performed as part of this framework.

ISB does not provide medical advice, individual risk assessment, clinical diagnosis, or treatment recommendations.

## 9. Citation

Cefiyana (2026). *The Bioenergetic Stability Index (ISB): A Multi-Scale Stochastic-Spatiotemporal Framework of Focal Phase Transitions in Major Depressive Phenotypes.*

https://ssrn.com/abstract=6913658

For computational use, identify the repository commit and specific dataset version. Historical archive: https://doi.org/10.5281/zenodo.18289323.

## 10. Licensing

- **Computational source code:** GNU GPL-3.0, permitting use, study, modification and redistribution, including commercial use, subject to the license and copyleft requirements. See [LICENSE](LICENSE).
- **Separately published manuscript:** CC BY-NC 4.0, as specified in the publication record. This does not impose additional noncommercial restrictions on GPL-licensed code.
- **Datasets and third-party resources:** governed by their respective publication records and applicable licenses.

## 11. Author and Maintainer

**Cefiyana** — Independent Interdisciplinary Researcher, Indonesia  
Principal Researcher, Original Developer and Lead Maintainer

- Website: https://fiveleafclover.org
- Correspondence: cefiyana@fiveleafclover.org
- ORCID: https://orcid.org/0009-0008-4324-9515
- GitHub: https://github.com/cefiyana-clover
