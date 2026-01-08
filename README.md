# Smooth Flow Matching (SFM)

This repository provides all data sets and analysis code supporting the paper **“Smooth Flow Matching”** by Jianbin Tan and Anru R. Zhang (arXiv:2410.03619).

---

## 1. Data

All simulated and real-world data required to reproduce the results presented in the paper are included herein.

- **Longitudinal Electronic Health Records**  
  Sourced from the MIMIC-IV Database (version 3.0). See the [MIMIC-IV project](https://physionet.org/content/mimiciv/3.0/) for full details and access.

### 1.1 Data Directory

```text
Dataset/
└── lab_drg_870_872_Nov_iv.csv   Longitudinal EHR time series


### 2. Code

#### 2.1 Overview

The provided scripts implement our proposed Smooth Flow Matching (SFM) methodology for generating synthetic functional samples from **irregularly and sparsely observed functional data**. We benchmark SFM against several state-of-the-art approaches:

- [Flow Matching](https://arxiv.org/abs/2412.06264)  
- [Functional Flow Matching](https://arxiv.org/abs/2305.17209)  
- [Denoising score matching for random functions](https://arxiv.org/abs/2302.07400)  
- [Gaussian Processes with covariance function estimation](https://cran.r-project.org/web/packages/refund/refund.pdf)  
- [Functional principal component analysis (FPCA)-based Generative Method](https://cran.r-project.org/web/packages/fdapace/)

#### 2.2 Reproducibility

- **Simulation Experiments**  
  Execute `Simulation.R` to reproduce all simulation-study figures and tables.

- **EHR Analysis**  
  Run `Data_analysis.R` to regenerate the results derived from the MIMIC-IV data.

---

/
├── Dataset/
│   └── lab_drg_870_872_Nov_iv.csv
├── Simulation.R
├── Data_analysis.R
└── README.md
