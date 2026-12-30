# Patient-Level Prediction with Missing Predictors: Sweeping Versus Imputation Approaches

![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r&logoColor=white)
![Topic](https://img.shields.io/badge/topic-clinical%20prediction-informational)
![Methods](https://img.shields.io/badge/methods-logistic%20regression%20%7C%20MICE%20%7C%20simulation-blue)
![License](https://img.shields.io/badge/license-MIT-green)

> **MSc thesis project** · Statistics and Data Science, Leiden University · Defended on 30 July 2026
> Supervised by Dr. Bart J. A. Mertens, Department of Biomedical Data Sciences, Leiden University Medical Center

Prediction models are frequently applied in clinical practice to estimate patient-specific risk. However, predictor information is often unavailable when a prediction model is applied to a new patient. **How should prediction be performed when some predictors are missing for a single patient at the time of prediction?**

This project compares two approaches for prediction with missing predictors, using an empirical stroke dataset (5,110 individuals) and a data-based simulation study with eight scenarios:

| Approach | How missing predictors are handled at the prediction stage |
|---|---|
| **MI prediction** | The new individual is included in the multiple imputation together with the calibration data (with the individual's outcome unavailable). Predicted probabilities from the model fitted in each imputed dataset are averaged (prediction averaging). This may require repeated imputations, access to the calibration data and substantial computational effort. |
| **Sweeping prediction** | A reduced prediction model for the predictors observed for the individual is derived algebraically from a pooled starting model with the one-step sweep operator. No imputation is performed at the prediction stage, which makes the approach computationally efficient. |

---

## Key findings

1. **Empirical evaluation:** MI prediction and sweeping prediction showed very similar predictive performance, both overall (Brier score 0.0424 vs 0.0424; AUC 0.8390 vs 0.8389) and across the missing-data patterns.
2. **Simulation study:** the two approaches produced similar predictive performance when the missing predictors contributed little predictive information (Scenarios A and C). Differences became more apparent when the missing predictors had strong effects on the outcome or when hidden outcome-related information was present; the largest overall differences occurred in Scenarios D1 and D2 (AUC 0.8289 vs 0.8688 and 0.8217 vs 0.8733 for MI vs sweeping prediction).
3. **Available predictor information:** predictive performance depended primarily on the predictive importance of the missing predictors and on whether hidden outcome-related information was available to the prediction model. Neither approach was able to recover information that was unavailable to the prediction model.

<p align="center">
  <img src="figures/summary_auc_by_scenario.png" width="720" alt="Overall AUC of MI prediction and sweeping prediction across the eight simulation scenarios">
</p>

---

## Empirical data and missing-data patterns

The stroke dataset contains 5,110 individuals with a binary stroke outcome (249 events, prevalence 4.87%). BMI (3.9% missing) and smoking status (30.2% missing) were the only predictors with naturally occurring missing values, giving four missing-data patterns:

<p align="center">
  <img src="figures/thesis/fig01_missing_data_patterns.png" width="680" alt="Missing-data patterns in the stroke dataset">
</p>

| Pattern | BMI | Smoking status | N | Percentage |
|---|---|---|---:|---:|
| p00 (Complete) | Observed | Observed | 3,426 | 67.05% |
| p01 (Smoking missing) | Observed | Missing | 1,483 | 29.02% |
| p10 (BMI missing) | Missing | Observed | 140 | 2.74% |
| p11 (Both missing) | Missing | Missing | 61 | 1.19% |

Predictive performance was evaluated both overall and within each missing-data pattern, because overall performance measures may conceal pattern-specific differences.

---

## Methods

```mermaid
flowchart LR
    A[Calibration data<br/>with missing BMI / smoking status] --> B[Multiple imputation<br/>MICE]
    B --> C1[MI prediction<br/>m = 5, maxit = 5]
    B --> C2[Logistic regression in each<br/>imputed dataset, pooled with<br/>Rubin's rules<br/>m = 20, maxit = 20]
    C2 --> D[Pooled starting model:<br/>coefficients β and<br/>variance–covariance matrix V]
    D --> E[One-step sweep:<br/>reduced model per<br/>missing-data pattern]
    N[New individual] --> P{Which predictors<br/>are observed?}
    P --> E
    P --> C1
    C1 --> R1[Predicted probabilities<br/>averaged across imputations]
    E --> R2[Predicted probability from<br/>the reduced model]
```

**Sweeping prediction.** The pooled coefficient vector is partitioned into the coefficients of the predictors observed for a given patient ($\boldsymbol\beta_O$, including the intercept) and of the predictors missing for that patient ($\boldsymbol\beta_M$), and the pooled variance–covariance matrix $V$ is partitioned conformably. The reduced coefficient vector and the sweeping-based predicted probability are

$$
\boldsymbol\beta_{\text{red}} = \boldsymbol\beta_O - V_{OM}\,V_{MM}^{-1}\,\boldsymbol\beta_M,
\qquad
\hat p_i^{\,SW} = \frac{\exp(\mathbf x_{i,O}^\top \boldsymbol\beta_{\text{red}})}{1+\exp(\mathbf x_{i,O}^\top \boldsymbol\beta_{\text{red}})}
$$

The reduced coefficients are a one-step approximation to those of the corresponding refitted submodels (Marshall et al., 2002). The one-step sweep operator is implemented with custom R functions in [`R/03_Real_Data_Analysis.R`](R/03_Real_Data_Analysis.R) (`derive_reduced_model()`) and [`R/02_Simulation_Study.R`](R/02_Simulation_Study.R) (`derive_swept_coef()`).

**Implementation**

| | MI prediction | Sweeping prediction |
|---|---|---|
| Software | `mice` + `mipred` | `mice` + custom R functions |
| Imputations / MICE iterations | m = 5, maxit = 5 | m = 20, maxit = 20 |
| Imputation at prediction time | Yes | No |

For the sweeping starting model, BMI was imputed with predictive mean matching and smoking status with logistic regression.

**Evaluation**

- Empirical evaluation: 10-fold cross-validation.
- Simulation study: independently generated calibration (n = 5,110) and prediction (n = 10,000) datasets. Because the true event probability is known for every simulated individual, predictions were evaluated against both the observed outcome and the true probability.
- Performance measures: Brier score, AUC and calibration (mean predicted probabilities compared with observed event rates within missing-data patterns and within groups defined by predicted risk). In the simulation, mean prediction bias (mean predicted minus mean true probability) and the Pearson correlation between predicted and true probabilities were also calculated; the correlation was used as a diagnostic measure, not as a calibration measure.

---

## Results

### 1. Empirical evaluation (stroke data)

| Method | N | Brier score | AUC |
|---|---:|---:|---:|
| MI prediction | 5,110 | 0.0424 | 0.8390 |
| Sweeping prediction | 5,110 | 0.0424 | 0.8389 |

The two approaches produced highly similar predictive performance across all missing-data patterns. The BMI-missing (p10) and both-missing (p11) patterns showed markedly higher observed event rates than the mean predicted probabilities of either approach:

<p align="center">
  <img src="figures/summary_real_data_by_pattern.png" width="680" alt="Observed event rate versus mean predicted probability by missing-data pattern">
</p>

| Pattern | N | Events | Event rate | Brier (MI) | Brier (SW) | AUC (MI) | AUC (SW) |
|---|---:|---:|---:|---:|---:|---:|---:|
| p00 (Complete) | 3,426 | 180 | 0.0525 | 0.0457 | 0.0457 | 0.8217 | 0.8216 |
| p01 (Smoking missing) | 1,483 | 29 | 0.0196 | 0.0185 | 0.0186 | 0.8754 | 0.8741 |
| p10 (BMI missing) | 140 | 22 | 0.1571 | 0.1320 | 0.1315 | 0.7192 | 0.7200 |
| p11 (Both missing) | 61 | 18 | 0.2951 | 0.2324 | 0.2319 | 0.7429 | 0.7481 |

*MI = MI prediction; SW = sweeping prediction.*

**Interpretation.** In the pooled logistic regression model, age had the strongest association with stroke (OR 5.38 per SD), whereas BMI (OR 1.02) and smoking status (OR 1.25) showed small coefficients with confidence intervals including the null value. The similar performance of the two approaches is consistent with these weak associations and with the simulation scenarios with weak missing predictors. This similarity does not indicate that the missing predictors had no impact on prediction: in p10 and p11, both approaches produced mean predicted probabilities substantially below the observed event rates, suggesting higher-risk subgroups whose elevated risk was not fully captured by the predictors in the model.

### 2. Simulation study (2 × 2 × 2 factorial design)

| Factor | Levels |
|---|---|
| Effects of BMI and smoking status on the outcome | weak (β₄ = β₅ = 0.01, Scenarios A, C) · strong (β₄ = β₅ = 2.0, Scenarios B, D) |
| Latent variable *W* affects the outcome | no (β₆ = 0, Scenarios A, B) · yes (β₆ = 2.0, Scenarios C, D) |
| Smoking-status missingness additionally depends on *W* | no (“1” scenarios) · yes (“2” scenarios) |

*W* is a normally distributed latent variable that is unavailable to both prediction approaches. BMI missingness depends on *W* in every scenario. In Scenarios C and D, *W* represents hidden outcome-related information.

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

Differences in the A and C scenarios were negligible, small differences were observed in the B scenarios, and larger differences in the D scenarios. Pattern-specific results showed that a higher predicted probability did not uniformly correspond to better predictive performance: for example, in the both-missing pattern of Scenarios B1 and B2, sweeping prediction had a higher Brier score and a lower AUC than MI prediction.

**Diagnostic investigation of two representative scenarios**

<table>
<tr>
<td width="50%"><img src="figures/thesis/sim_B2_p01_by_true_smoking.png" alt="Scenario B2: predicted versus true probability by true smoking status within the smoking-missing pattern"></td>
<td width="50%"><img src="figures/thesis/sim_D2_pred_vs_true.png" alt="Scenario D2: predicted versus true probability by missing-data pattern"></td>
</tr>
<tr>
<td><b>Scenario B2: loss of predictive information.</b> Within the smoking-missing pattern, the mean true probability was 0.0239 among non-smokers and 0.0882 among smokers (a difference of about 0.064). Without smoking status, this difference decreased to 0.010 for MI prediction and 0.009 for sweeping prediction, so both groups received predictions closer to the overall average risk.</td>
<td><b>Scenario D2: hidden high-risk subgroups.</b> The mean true probability was 0.1669 in the both-missing pattern and 0.0280 in the complete-case pattern. In the both-missing pattern, mean predicted probabilities were 0.0437 (MI) and 0.0823 (sweeping); Brier scores 0.1256 and 0.1144; AUC 0.7999 and 0.8082. Neither approach identified the highest-risk individuals, because <i>W</i> was unavailable to both.</td>
</tr>
</table>

All pattern-specific simulation results are in [`results/thesis_simulation_by_pattern.csv`](results/thesis_simulation_by_pattern.csv); the prediction-versus-true-probability figures for all eight scenarios are in [`figures/thesis/`](figures/thesis/).

### Conclusions

- MI prediction and sweeping prediction produced similar predictive performance in the empirical evaluation and in most of the simulation scenarios.
- Differences between the two approaches became more apparent when important predictor information became unavailable or when hidden outcome-related information influenced the missing-data patterns.
- When important predictors, or relevant hidden outcome-related information, are unavailable to the prediction model at the time of prediction, a decline in predictive performance should be expected regardless of the prediction approach.
- Pattern-specific evaluation showed that similar overall performance measures may conceal different mechanisms across missing-data patterns.

---

## Skills demonstrated

| Area | In this project |
|---|---|
| Statistical modelling | Logistic regression, likelihood-ratio tests, Rubin's rules for pooled coefficients and variance–covariance matrices |
| Missing data | Logistic models for missingness indicators, multiple imputation with MICE (predictive mean matching, logistic regression), MI prediction with prediction averaging |
| Prediction and validation | 10-fold cross-validation, Brier score, AUC, calibration, pattern-specific evaluation |
| Simulation | Data-based simulation study, 2 × 2 × 2 factorial design, intercept calibration by root-finding, controlled missingness mechanisms with a latent variable, evaluation against true event probabilities |
| Algorithm implementation | One-step sweep operator implemented with custom R functions |
| R | `mice`, `mipred`, `pROC`, `MASS`, `dplyr`, `tidyr`, `ggplot2` |

---

## Repository structure

```
MS_Thesis/
├── R/
│   ├── 00_Setup.R                 # installs packages, checks the data path
│   ├── 01_Data_Preparation.R      # data preprocessing and exploration of the empirical dataset
│   ├── 02_Simulation_Study.R      # data generation, missingness, prediction methods, evaluation, diagnostics
│   └── 03_Real_Data_Analysis.R    # empirical analysis with 10-fold cross-validation
├── Stroke/
│   └── README.md                  # where to download the Kaggle CSV
├── figures/
│   ├── summary_*.png              # summary charts made from the thesis tables
│   └── thesis/                    # figures from the thesis
├── results/
│   └── thesis_*.csv               # result tables reported in the thesis
├── sweeping-vs-imputation.Rproj
└── LICENSE
```

## How to reproduce

1. Download `healthcare-dataset-stroke-data.csv` from [Kaggle](https://www.kaggle.com/datasets/fedesoriano/stroke-prediction-dataset) and place it at `Stroke/healthcare-dataset-stroke-data.csv`.
2. Open `sweeping-vs-imputation.Rproj` in RStudio, so that the working directory is the repository root.
3. Run the scripts:

```r
source("R/00_Setup.R")              # install packages, check the data path
source("R/01_Data_Preparation.R")   # empirical data
source("R/02_Simulation_Study.R")   # one simulation scenario; set scenario_run to A1–D2
source("R/03_Real_Data_Analysis.R") # empirical evaluation
```

Tables are printed to the R console. Seeds are fixed with `set.seed()`.

---

## References

- Little, R. J. A., & Rubin, D. B. (2019). *Statistical analysis with missing data* (3rd ed.). John Wiley & Sons. https://doi.org/10.1002/9781119482260
- Marshall, G., Warner, B., MaWhinney, S., & Hammermeister, K. (2002). Prospective prediction in the presence of missing data. *Statistics in Medicine, 21*(4), 561–570. https://doi.org/10.1002/sim.966
- Mertens, B. J. A., Banzato, E., & de Wreede, L. C. (2020). Construction and assessment of prediction rules for binary outcome in the presence of missing predictor data using multiple imputation and cross-validation: Methodological approach and data-based evaluation. *Biometrical Journal, 62*(3), 724–741. https://doi.org/10.1002/bimj.201800289
- Miles, A. (2016). Obtaining predictions from models fit to multiply imputed data. *Sociological Methods & Research, 45*(1), 175–185. https://doi.org/10.1177/0049124115610344
- Rubin, D. B. (1976). Inference and missing data. *Biometrika, 63*(3), 581–592. https://doi.org/10.1093/biomet/63.3.581
- Steyerberg, E. W. (2019). *Clinical prediction models: A practical approach to development, validation, and updating* (2nd ed.). Springer. https://doi.org/10.1007/978-3-030-16399-0
- van Buuren, S. (2018). *Flexible imputation of missing data* (2nd ed.). Chapman & Hall/CRC. https://doi.org/10.1201/9780429492259
- Vergouwe, Y., Royston, P., Moons, K. G. M., & Altman, D. G. (2010). Development and validation of a prediction model with missing predictor data: A practical approach. *Journal of Clinical Epidemiology, 63*(2), 205–214. https://doi.org/10.1016/j.jclinepi.2009.03.017
- Wood, A. M., Royston, P., & White, I. R. (2015). The estimation and use of predictions for the assessment of model performance using large samples with multiply imputed data. *Biometrical Journal, 57*(4), 614–632. https://doi.org/10.1002/bimj.201400089

## Author

**Yu-Chen Huang** — MSc Statistics and Data Science, Leiden University
[LinkedIn](https://www.linkedin.com/in/your-profile)
