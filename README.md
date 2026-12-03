# Smooth Flow Matching (SFM)

This repository contains fully reproducible code used in “Smooth Flow Matching for Synthesizing Functional Data” by Jianbin Tan and Anru Zhang. The paper is available on [arXiv](https://arxiv.org/abs/2508.13831?utm_source=chatgpt.com) and has been published in [*The Annals of Statistics*](https://doi.org/10.1214/26-AOS2661?utm_source=chatgpt.com).

---

## 1. Data

Our real-data analysis uses longitudinal electronic health record (EHR) data from the **MIMIC-IV database** hosted on PhysioNet. Access requires completion of the relevant training and credentialing procedures.

- Data source: MIMIC-IV on PhysioNet  
  https://physionet.org/content/mimiciv/3.0/
- Raw files used in this repository:
  - `lab_drg_870_872_Nov_iv.csv`
  - `death_drg_870_872_Nov_iv.csv`
- After downloading, place the files in `Dataset/` and run the preprocessing script:
  - `Dataset/Processing.R`

---

## 2. Code

### 2.1 Overview

The scripts in this repository implement **Smooth Flow Matching (SFM)** for generating synthetic functional samples from **irregularly and sparsely observed functional data**. We compare SFM with a set of representative baseline methods, including:

- Flow Matching: https://arxiv.org/abs/2412.06264  
- Functional Flow Matching: https://arxiv.org/abs/2305.17209  
- Denoising score matching for random functions: https://arxiv.org/abs/2302.07400  
- Gaussian Processes with covariance estimation (R package *refund*): https://cran.r-project.org/web/packages/refund/refund.pdf  
- FPCA-based generative methods (R package *fdapace*): https://cran.r-project.org/web/packages/fdapace/

### 2.2 Reproducibility

- **Simulation studies**  
  Run `Simulation.R`， `Function_DM.ipynb`, and `Function_FM.ipynb` to reproduce the simulation figures and tables.

- **MIMIC-IV EHR analysis**  
  Run `Data_analysis.R` and `FM&DSM_real_data.ipynb` to reproduce the empirical results based on the MIMIC-IV data.