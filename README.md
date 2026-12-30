# Which distribution best describes PM2.5 in Malaysia?

**Lognormal was the best of five distributions at all five stations**, beating the next best (Gamma) by 88 to 241 AIC points. It used 5,408 daily PM2.5 readings from 2018 to 2020.

![Fitted distributions](results/fitted_distributions.png)

## Why it matters

PM2.5 has many ordinary days and a few very high haze days. A Normal curve misses that long tail, so it gives a poor estimate of how often bad air days happen.

## Results

| Station | Readings | Best model | AIC | Gamma AIC (next best) | Lead |
|---|---|---|---|---|---|
| Cheras, Kuala Lumpur | 1,095 | Lognormal (MLE) | 7,876.0 | 8,059.5 | 183 |
| Klang, Selangor | 1,096 | Lognormal (MLE) | 8,176.2 | 8,328.6 | 152 |
| Taiping, Perak | 1,095 | Lognormal (MLE) | 7,739.7 | 7,827.8 | 88 |
| Tangkak, Johor | 1,026 | Lognormal (MLE) | 7,124.7 | 7,366.0 | 241 |
| Temerloh, Pahang | 1,096 | Lognormal (MLE) | 7,648.4 | 7,794.7 | 146 |

Lower AIC is better. "Next best" compares distributions fitted with MLE. All 50 fits are in [`results/all_model_scores.csv`](results/all_model_scores.csv).

**Maximum Likelihood (MLE) or Method of Moments (MoM)?** For the Lognormal, MLE scored 11 to 167 AIC points better. MLE maximises the likelihood that AIC is built on, so it can never score worse here. The useful finding is the size of the gap: small at Taiping, large at Tangkak.

![MLE gain over MoM](results/mle_vs_mom_lognormal.png)

## Method

1. Estimate the parameters of the Normal, Lognormal, Gamma, Weibull and Exponential distributions with MoM and MLE.
2. Score every fit with AIC, BIC, the Kolmogorov-Smirnov (KS) test and the Anderson-Darling (AD) test.
3. Choose the lowest AIC at each station.

## Limitations

- **Best does not mean perfect.** At the 5% level, the KS test still rejects the Lognormal at Klang and Tangkak. The AD test rejects it at Cheras too.
- The KS and AD p-values are only a guide, because the parameters were estimated from the same data. Daily readings are also related to the day before, which the tests ignore.
- Results cover five stations and three years only.

## Run it

Needs R 4.1 or newer.

```r
install.packages(c("dplyr", "tidyr", "ggplot2", "fitdistrplus", "goftest"))
```

```
Rscript pm25_distribution_fitting.R
```

This runs on the sample and saves to `output_sample/`. The numbers will differ from the table above, which used the full dataset.

## Data

Source: Department of Environment (DOE) Malaysia, provided for a university assignment. The full dataset is not included. `data/pm25_sample.csv` holds 100 random readings (20 per station), shared with my lecturer's permission.

## Credits

This began as a four-person group assignment for Inferential Statistics at Universiti Teknologi Malaysia (2025/2026). **My part was the goodness-of-fit testing, AIC/BIC comparison, model selection and the fitted distribution chart.** My groupmates did the data cleaning, MoM estimation and MLE estimation.

This version was tidied up after the course. The original script used parameters typed in by hand, and some were copied wrongly. This one calculates them from the data, so some numbers differ from the submitted report. The best model is the same at every station.
