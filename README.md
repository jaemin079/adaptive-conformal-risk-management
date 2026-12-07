# adaptive-conformal-risk-management
A Study on Adaptive Conformal Prediction for Risk Management in Heteroskedastic Financial Time Series
# A Study on Adaptive Conformal Prediction for Risk Management in Heteroskedastic Financial Time Series

**Author:** Jaemin Lee (Department of Mathematics, Hanyang University)  
**Language:** R

## Overview

Standard Conformal Prediction (CP) provides finite-sample, distribution-free coverage guarantees under the **exchangeability** assumption. However, real-world financial time series—such as equity index returns—exhibit strong non-stationarity, heteroskedasticity, and volatility clustering. Applying standard CP or fixed-decay non-exchangeable CP to such data leads to either under-coverage during sudden tail-risk events (e.g., market crashes) or overly wide, capital-inefficient prediction intervals long after volatility subsides.

This repository implements a **Volatility-Based Adaptive Conformal Prediction** framework built upon non-exchangeable weighted quantile CP (Barber et al., 2023). By dynamically adjusting exponential forgetting weights according to local market variance, the model preemptively expands prediction intervals during high-volatility regimes and rapidly contracts them once stability returns.

---

## Mathematical Framework

### 1. Volatility-Driven Exponential Decay Weights
Given past nonconformity scores $R_i = |Y_i - \hat{\mu}(X_i)|$ for $i = 1, \dots, n$, unnormalized weights are assigned via a time-varying exponential decay rate $\rho_t \in (0, 1)$ driven by local market volatility (10-day rolling variance $\sigma_t^2$):

$$w_i = \rho_t^{n+1-i}, \qquad \rho_t = \exp(-\gamma \cdot \sigma_t^2)$$

Normalized weights $\tilde{w}_i = \frac{w_i}{\sum_{j=1}^n w_j + 1}$ are then passed into the weighted quantile estimator to construct the $(1 - \alpha)$ prediction interval:

$$\hat{C}_n(X_{n+1}) = \hat{\mu}(X_{n+1}) \pm Q_{1-\alpha}\left(\sum_{i=1}^n \tilde{w}_i \delta_{R_i} + \tilde{w}_{n+1}\delta_{+\infty}\right)$$

### 2. Inverse Parameter Calibration Algorithm
To prevent arbitrary scaling issues across different asset classes, the sensitivity parameter $\gamma$ is analytically inverted from a user-defined minimum decay threshold ($\text{Target } \rho$) at the maximum observed rolling variance ($\max \sigma^2$):

$$\gamma = -\frac{\ln(\text{Target } \rho)}{\max \sigma^2}$$

This formulation guarantees $\rho_t \in [\text{Target } \rho, 1]$, preserving Effective Sample Size (ESS) during calm markets ($\sigma_t^2 \to 0 \implies \rho_t \to 1$) while accelerating adaptation during volatility spikes ($\sigma_t^2 \to \max \sigma^2 \implies \rho_t \to \text{Target } \rho$).

---

## Empirical Validation & Key Results

### Experimental Setup
* **Dataset:** S&P 500 daily adjusted close prices (Yahoo Finance API), transformed into daily log returns $r_t = \ln(P_t / P_{t-1})$.
* **Evaluation Window:** January 2018 – December 2023 (2018 used for initial calibration; **2019–2023** out-of-sample rolling backtest covering the 2020 COVID-19 crash and the 2022 rate-hike cycle).
* **Target Confidence Level:** $1 - \alpha = 0.90$ (90%).
* **Crisis Regime Definition:** Trading days falling within the top 20% of 10-day moving variance.

### Study 1: Sensitivity Analysis Across $\text{Target } \rho$
Grid search across $\text{Target } \rho \in \{0.50, 0.60, 0.70, 0.80, 0.90, 0.99\}$ demonstrates a fundamental trade-off between responsiveness and Effective Sample Size (ESS):

| Model Configuration | Overall Coverage | Overall Width | Crisis Coverage | Crisis Width |
| :--- | :---: | :---: | :---: | :---: |
| Adaptive CP (`Target = 0.50`) | 0.9215 | `Inf` | 0.8143 | `Inf` |
| Adaptive CP (`Target = 0.60`) | 0.9223 | `Inf` | 0.8059 | `Inf` |
| Adaptive CP (`Target = 0.70`) | 0.9207 | `Inf` | 0.7890 | `Inf` |
| **Adaptive CP (`Target = 0.80`)** | **0.9199** | **0.0402** | **0.7637** | **0.0571** |
| Adaptive CP (`Target = 0.90`) | 0.9175 | 0.0402 | 0.7468 | 0.0509 |
| Adaptive CP (`Target = 0.99`) | 0.9151 | 0.0409 | 0.7173 | 0.0465 |

* **ESS Collapse ($\text{Target } \rho \le 0.70$):** Aggressive forgetting concentrates weight on too few recent observations, causing the weighted quantile estimator to diverge (`Inf` width).
* **Optimal Critical Threshold ($\text{Target } \rho = 0.80$):** Achieves the tightest overall interval width (`0.0402`) while exceeding the 90% marginal coverage target (`0.9199`) and maintaining bounded crisis intervals (`0.0571`).

### Study 2: Fixed Non-Exchangeable CP vs. Adaptive CP
Comparing the baseline fixed-decay model ($\rho = 0.99$, Barber et al., 2023) against the calibrated adaptive model ($\text{Target } \rho = 0.80$):

| Model | Overall Coverage | Overall Width | Crisis Coverage | Crisis Width |
| :--- | :---: | :---: | :---: | :---: |
| Fixed CP (`Rho = 0.99`) | 0.9247 | 0.0416 | 0.8017 | 0.0596 |
| **Adaptive CP (`Target = 0.80`)** | **0.9199** | **0.0402** | **0.7637** | **0.0571** |

* **Elimination of Post-Crisis Lingering Effect:** Fixed CP retains extreme crisis residuals for too long, keeping intervals artificially wide throughout the 2021 recovery and tying up risk capital. Adaptive CP immediately tightens intervals once volatility subsides, improving capital and information efficiency.

---

## Usage (R)

1. Clone the repository:
   ```bash
   git clone [https://github.com/](https://github.com/)<your-username>/<your-repo-name>.git
   cd <your-repo-name>
<img width="3600" height="1500" alt="연구 2 결과" src="https://github.com/user-attachments/assets/6e86c010-b996-4b66-813f-8aaeb8c0ae2e" />
<img width="4200" height="2700" alt="연구 1 결과" src="https://github.com/user-attachments/assets/c80ab362-2bec-47f0-980f-f9a69b9d25e0" />

   
