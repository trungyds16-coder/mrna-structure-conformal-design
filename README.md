# Structural Inductive Bias Outweighs 1D Parameter Scale in mRNA Hydrolysis Prediction and Uncertainty-Aware Inverse Vaccine Design
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25280953.svg)](https://doi.org/10.5281/zenodo.25280953)

[![ORCID](https://img.shields.io/badge/ORCID-0009--0009--5780--3385-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0009-0009-5780-3385)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![ViennaRNA](https://img.shields.io/badge/ViennaRNA-2.5.x-2E8B57)](https://www.tbi.univie.ac.at/RNA/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Official code, zero-leakage split manifests, conformal calibration tables, and *in-silico* multi-antigen inverse vaccine design sequences for:

> **Structural Inductive Bias Outweighs 1D Parameter Scale in mRNA Hydrolysis Prediction and Uncertainty-Aware Inverse Vaccine Design**  
> Bao-Trung Nguyen (Independent Researcher, Pharmaceutical R&D, Ho Chi Minh City, Vietnam)  
> Correspondence: `trungyds16@gmail.com` | ORCID: [0009-0009-5780-3385](https://orcid.org/0009-0009-5780-3385)

---

## Key Contributions & Verified Results

1. **Zero-Leakage Homology-Free Benchmark (`SHA-256: 1384338c63ff3264ee5cd83bea2c56897ce9e525d7f33f5655875e0b89f9e68d`)**
   - 2,400 Stanford OpenVaccine constructs clustered at `<=80%` indel-aware sequence identity (`721` clusters; max outer-to-inner aligned identity `0.7927`).
   - Inner 5-Fold `StratifiedGroupKFold` (`1,921` sequences / `1,272` high-SNR) and locked Outer Test (`479` sequences / `317` high-SNR across `95` unseen clusters).
   - **2D Structural Inductive Bias > 1D Parameter Scale:** RibonanzaNet achieved `#1` single-model Outer Test 3-core MCRMSE (`0.22967`; 5-all: `0.22736`), outperforming BiGRU 3-seed+BPP (`0.24517`), RNA-FM FT+BPP (`0.25881`, `p_Holm = 1.68e-14`), Pure BPP Transformer (`0.27360`, `p_Holm = 2.02e-16`), 650M RiNALMo-LoRA `r=8` (`0.29369`), and DegScore (`0.33876`).
   - **Inner-CV Simplex Hybrid Ensemble:** (`49.72%` BiGRU + `48.51%` RibonanzaNet + `1.77%` RiNALMo-LoRA) reached `0.22546` 3-core MCRMSE (`0.22288` 5-all; `+0.00575` over RibonanzaNet, `p_Holm = 7.86e-6`).

2. **Distribution-Free Conformal Uncertainty Quantification (95% Nominal Target)**
   - Global Split Conformal coverage: `94.45%–95.59%`; Cluster-Exchangeable coverage: `98.09%–98.73%`.
   - **Mondrian Stratification** improved Top-10% heavy-tail degradation coverage by `+1.81%` (`reactivity`), `+2.13%` (`deg_Mg_pH10`), and `+2.51%` (`deg_Mg_50C`).

3. **External Generalization & Length-Extrapolation Crossover**
   - **Leppek et al. (2022) (`n = 51`):** RibonanzaNet zero-shot Spearman correlation with computed `DegScore_half_life` proxy `rho = -0.6172` (`p = 1.41e-6`), AUP `rho = 0.6068`, and `dG(MFE)` `rho = 0.6337`.
   - **Stanford Ribonanza 10k (`10,000` unseen transcripts, `1,004,663 nt`, `689.9 s` on Tesla T4):**
     - In-domain (`<=115 nt`, `n = 122`): RibonanzaNet `0.4368` > Ensemble `0.3723` > BiGRU+BPP `0.3083`
     - Mid-extrapolation (`116–160 nt`, `n = 124`): RibonanzaNet `0.3414` > Ensemble `0.3127` > BiGRU+BPP `0.2707`
     - Long-extrapolation (`161–206 nt`, `~2x`, `n = 9,754`): BiGRU+BPP `0.2174` > Ensemble `0.1989` > RibonanzaNet `0.1697`

4. **GPU Oracle-Guided Uncertainty-Aware Pareto Inverse Design & 5' UTR + CDS Co-Design**
   - **6/6 Sweep on Oracle 95% UCB Risk (`mu + 1.96*sigma`) vs. LinearDesign** across `SARS2_RBD_331_365`, `SARS2_RBM_438_506`, `Flu_H1N1_HA_Stem`, `RSV_F_Site0_62_101`, `MPXV_A29L_1_60`, and `VZV_gE_1_55`: mean `deg_ucb95 = 0.6461` (vs. LinearDesign `0.6986–0.7457`, `CAI_Max = 0.8431`), mean `MFE_5p39 = -6.73 kcal/mol` (`6/6 > -8.0 kcal/mol`), mean U-fraction `= 0.1699`, mean CAI `= 0.8660`.
   - **End-to-End 5' UTR + CDS (`P01_Pareto + NB06_Oracle_CDS`):** Lowest full-transcript hydrolysis risk (`full_tx_ribo_ucb95 = 0.7366` vs. `mRNA-1273 + LinearDesign = 0.7596` and `BNT162b2 + LinearDesign = 0.7935`).

---

## Repository Structure

```text
mrna-structure-conformal-design/
├── notebooks/
│   ├── NB01_Build_Shared_Data.ipynb
│   ├── NB02_Baselines_and_RNAFM_v8_1.ipynb
│   ├── NB03_RibonanzaNet_v8_1.ipynb
│   ├── NB04_RiNALMo_LoRA.ipynb
│   ├── NB_Kaggle_CPU_Ribo10k_LinearDesign_v8_1.ipynb
│   ├── NB04C_Unpack_Kaggle_v8_Results.ipynb
│   ├── NB05_Master_Eval_Conformal_LinearDesign.ipynb
│   ├── P01_Pilot_5UTR_Optimus5Prime_CoDesign.ipynb
│   └── NB06_v9_2_Turbo_Patched_Ribonanza10k_OracleCoDesign.ipynb
├── data/
│   └── splits/
│       └── manifest_v8.json
├── results/
│   ├── summary_v8_master.json
│   ├── table1_benchmark_v8.csv
│   ├── multitarget_design_vs_lineardesign_v8.csv
│   ├── multitarget_oracle_codesign_v9.csv
│   ├── nb06_end2end_utr_cds_v9.csv
│   └── summary_nb06_scaleup.json
├── figures/
│   ├── fig_mrna_v8_6panel.png
│   ├── fig_kaggle_cpu_multitarget_v8.png
│   └── fig_nb06_scaleup_4panel.png
├── .gitignore
├── CITATION.cff
├── LICENSE
├── requirements.txt
└── README.md
```

---

## Quick Start & Reproducibility

### 1. Environment Setup

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

### 2. Execution Order

Run the notebooks sequentially from `NB01` to `NB06`. All GPU experiments (`NB02`–`NB04`, `NB06`) run on a single **NVIDIA Tesla T4 (16 GB VRAM)**; `NB06` completes end-to-end in **86.22 minutes** (`3.58 GB` peak VRAM).

> **Note on Google Colab / Drive I/O:** The original execution notebooks use Google Drive API sync for Colab Free checkpointing. Before running locally or in your own Colab environment, update the data/output directory paths (or replace the Drive folder IDs in the setup cell) and download the public [Stanford OpenVaccine](https://www.kaggle.com/competitions/stanford-covid-vaccine) and [Stanford Ribonanza](https://www.kaggle.com/competitions/stanford-ribonanza-rna-folding) datasets under their respective licenses.

### 3. Deterministic Split Verification

```bash
python3 -c "import json; print(json.load(open('data/splits/manifest_v8.json'))['split_sha256'])"
# Expected: 1384338c63ff3264ee5cd83bea2c56897ce9e525d7f33f5655875e0b89f9e68d
```

---

## Citation

If you use this benchmark, conformal calibration pipeline, or *in-silico* vaccine design sequences, please cite `CITATION.cff` or use:

```bibtex
@article{nguyen2026structural,
  title   = {Structural Inductive Bias Outweighs 1D Parameter Scale in mRNA Hydrolysis Prediction and Uncertainty-Aware Inverse Vaccine Design},
  author  = {Nguyen, Bao-Trung},
  year    = {2026},
  url     = {https://github.com/trungyds16-coder/mrna-structure-conformal-design},
  note    = {Independent Research, Ho Chi Minh City, Vietnam. ORCID: 0009-0009-5780-3385}
}
```

## License

This repository is released under the [MIT License](LICENSE). Third-party datasets (OpenVaccine, Ribonanza, Leppek et al. 2022) and external binaries (LinearDesign, ViennaRNA) remain subject to their respective original licenses.
