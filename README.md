# Patient-Level Prediction with Missing Predictors: Sweeping Versus Imputation Approaches

![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)
![Topic](https://img.shields.io/badge/topic-clinical%20prediction-informational)
![Methods](https://img.shields.io/badge/methods-logistic%20regression%20%7C%20MICE%20%7C%20simulation-blue)
![License](https://img.shields.io/badge/license-MIT-green)

> **MSc thesis project** · Statistics and Data Science, Leiden University · Defended on 30 July 2026
> Supervised by Dr. Bart J. A. Mertens, Department of Biomedical Data Sciences, Leiden University Medical Center

Prediction models are frequently applied in clinical practice to estimate patient-specific risk, but predictor information is often unavailable when a model is applied to a new patient. This project compares two approaches for prediction with missing predictors, using a real stroke dataset (5,110 individuals) and a simulation study with eight scenarios:

| Approach | How missing predictors are handled at the prediction stage |
|---|---|
| **MI prediction** | The new individual is multiply imputed together with the calibration data; predicted probabilities are averaged across imputations. |
| **Sweeping prediction** | A reduced model for the predictors observed for the individual is derived algebraically from a pooled starting model (one-step sweep operator); no imputation at prediction time. |

---

## Key findings

1. **Real data:** MI prediction and sweeping prediction showed very similar performance, overall (Brier score 0.0424 vs 0.0424; AUC 0.8390 vs 0.8389) and across the missing-data patterns.
2. **Simulation:** the approaches performed similarly when the missing predictors contributed little predictive information. Differences became more apparent when the missing predictors had strong effects or hidden outcome-related information was present (largest in Scenario D2: AUC 0.8217 vs 0.8733).
3. **Available predictor information mattered more than the choice of approach:** neither approach was able to recover information that was unavailable to the prediction model.

---

## Skills demonstrated

| Skill | What I did in this project |
|---|---|
| **Predictive modelling** | Logistic regression prediction models for stroke; compared sweeping prediction and MI prediction for patients with missing predictors |
| **Model validation & performance evaluation** | 10-fold cross-validation; Brier score, AUC and calibration, evaluated overall and per missing-data pattern (subgroup evaluation) |
| **Missing data handling** | Analysed missing-data patterns and their associations with observed variables; multiple imputation with MICE; pooling with Rubin's rules |
| **Simulation study** | Data-based simulation (2 × 2 × 2 factorial design, 8 scenarios) with known true event probabilities, to test when the approaches differ |
| **Statistical programming in R** | Implemented the one-step sweep operator with custom R functions; `mice`, `mipred`, `pROC`, `MASS`, `dplyr`, `tidyr`, `ggplot2` |
| **Reproducible research** | Documented R scripts with fixed seeds, version-controlled with Git/GitHub |
| **Healthcare / real-world data** | Public clinical dataset of 5,110 patients with naturally occurring missing values |
| **Technical communication** | 49-page thesis in English, defended at Leiden University |

---

## Results

### Real data: stroke dataset

BMI (3.9% missing) and smoking status (30.2% missing) were the only predictors with missing values, giving four missing-data patterns:

<p align="center">
  <img src="figures/thesis/fig01_missing_data_patterns.png" width="640" alt="Missing-data patterns in the stroke dataset">
</p>

| Method | N | Brier score | AUC |
|---|---:|---:|---:|
| MI prediction | 5,110 | 0.0424 | 0.8390 |
| Sweeping prediction | 5,110 | 0.0424 | 0.8389 |

In the BMI-missing and both-missing patterns, observed event rates (15.71% and 29.51%) were substantially higher than the mean predicted probabilities of both approaches (below 9%).

### Simulation study

Eight scenarios varied the effects of BMI and smoking status on the outcome (weak / strong), whether a latent variable *W* unavailable to both approaches affected the outcome (no / yes), and whether smoking-status missingness depended on *W* (“1” / “2”).

| Scenario | BMI / smoking effects | *W* → outcome | Brier (MI) | Brier (SW) | AUC (MI) | AUC (SW) |
|---|---|---|---:|---:|---:|---:|
| A1 | weak | no | 0.0396 | 0.0396 | 0.8660 | 0.8660 |
| A2 | weak | no | 0.0396 | 0.0396 | 0.8657 | 0.8661 |
| B1 | strong | no | 0.0353 | 0.0350 | 0.8989 | 0.9063 |
| B2 | strong | no | 0.0350 | 0.0347 | 0.9010 | 0.9077 |
| C1 | weak | yes | 0.0424 | 0.0424 | 0.8184 | 0.8189 |
| C2 | weak | yes | 0.0425 | 0.0424 | 0.8188 | 0.8193 |
| D1 | strong | yes | 0.0402 | 0.0390 | 0.8289 | 0.8688 |
| D2 | strong | yes | 0.0403 | 0.0390 | 0.8217 | 0.8733 |

*MI = MI prediction; SW = sweeping prediction. Pattern-specific results: [`results/`](results/).*

<p align="center">
  <img src="figures/thesis/sim_D2_pred_vs_true.png" width="640" alt="Scenario D2: predicted versus true event probability by missing-data pattern">
</p>
<p align="center"><i>Scenario D2: predicted versus true event probability by missing-data pattern. The dashed line indicates perfect agreement.</i></p>

---

## Repository structure

```
MS_Thesis/
├── R/
│   ├── 00_Setup.R                 # installs packages, checks the data path
│   ├── 01_Data_Preparation.R      # data preprocessing and exploration
│   ├── 02_Simulation_Study.R      # simulation study
│   └── 03_Real_Data_Analysis.R    # empirical analysis (10-fold cross-validation)
├── Stroke/README.md               # where to download the Kaggle CSV
├── figures/thesis/                # figures from the thesis
└── results/                       # result tables reported in the thesis
```

## How to reproduce

1. Download `healthcare-dataset-stroke-data.csv` from [Kaggle](https://www.kaggle.com/datasets/fedesoriano/stroke-prediction-dataset) and place it at `Stroke/healthcare-dataset-stroke-data.csv`.
2. Open `sweeping-vs-imputation.Rproj` in RStudio and run the scripts in `R/` in order (`00` → `03`). In `02_Simulation_Study.R`, set `scenario_run` to one of A1–D2.

## Key references

- Marshall, G., Warner, B., MaWhinney, S., & Hammermeister, K. (2002). Prospective prediction in the presence of missing data. *Statistics in Medicine, 21*(4), 561–570. https://doi.org/10.1002/sim.966
- Mertens, B. J. A., Banzato, E., & de Wreede, L. C. (2020). Construction and assessment of prediction rules for binary outcome in the presence of missing predictor data using multiple imputation and cross-validation: Methodological approach and data-based evaluation. *Biometrical Journal, 62*(3), 724–741. https://doi.org/10.1002/bimj.201800289

## Author

**Yu-Chen Huang** — MSc Statistics and Data Science, Leiden University
[LinkedIn](https://www.linkedin.com/in/jhen-huang)
