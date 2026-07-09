# Hillstrom Email Campaign — Causal Targeting Strategy

An applied causal inference project using the Hillstrom MineThatData email marketing dataset. The goal is to recommend an evidence-based email targeting strategy that maximises expected profit under a 30% budget constraint (~19,200 emails), using a combination of OLS regression and causal forest models.

---

## Business Problem

A retailer ran a randomised controlled trial (RCT) sending three groups of ~21,000 customers either a Men's email, a Women's email, or no email. The question: given a budget allowing only 30% of customers to be contacted, which email should be sent to whom — and can individual-level targeting improve on a simple aggregate strategy?

---

## Methods

The analysis has three layers, each answering a progressively more granular question:

**1. OLS regression (primary causal estimator)**  
Because treatment was randomly assigned, OLS difference-in-means is a valid causal estimator. This gives us the Average Treatment Effect (ATE) on visit probability, conversion rate, and spend — the foundation for all profit projections.

**2. Causal Forest via `grf` (robustness and heterogeneity check)**  
Two causal forests are trained (Mens vs No Email; Womens vs No Email) to estimate Conditional Average Treatment Effects (CATEs) at the individual level. A calibration test determines whether the detected heterogeneity is statistically meaningful or just noise.

**3. Interaction model and sensitivity analysis**  
An OLS interaction term (treatment × recency) validates the recency heuristic used in the final targeting rule. A send-cost sensitivity analysis tests the recommendation across costs from $0.10 to $0.50.

---

## Key Findings

- The Men's email has a significantly higher ATE on spend ($0.77 vs $0.42 for Women's).
- Profit per send: Men's email yields **$0.47** net vs **$0.12** for Women's at a $0.30 send cost.
- The calibration test finds **no statistically significant heterogeneity** in the Men's forest (p = 0.55), so individual targeting is not supported — a recency heuristic is used instead.
- The Women's forest **does** show real heterogeneity (p < 0.001), but applying individual targeting reduces expected profit due to the lower base ATE.
- **Recommended strategy**: Men's email to the 19,200 most recent customers. This strategy's 95% CI lies entirely above zero; Women's-to-all does not.

---

## Repository Structure

```
hillstrom_email_strategy/
├── data/
│   └── hillstrom_email.csv      # place dataset here (not tracked in git)
├── output/
│   ├── targeting_decisions.csv  # customer-level targeting recommendations
│   └── plots/                   # six output charts (auto-generated)
├── hillstrom_email_strategy.R   # main analysis script
└── README.md
```

---

## How to Run

**1. Install required R packages**

```r
install.packages(c("tidyverse", "grf", "fixest", "here"))
```

**2. Get the dataset**  
Download the Hillstrom MineThatData Email Analytics dataset and place it at:
```
data/hillstrom_email.csv
```
The dataset is publicly available from Kevin Hillstrom's [MineThatData blog](https://blog.minethatdata.com/2008/03/minethatdata-e-mail-analytics-and-data.html).

**3. Run the script**

```r
source("hillstrom_email_strategy.R")
```

Outputs are written to `/output`. The causal forests take a few minutes to train (4,000 trees each, `set.seed(42)` for reproducibility).

---

## Output Charts

| File | What it shows |
|---|---|
| `q1_ate_coefficients.png` | ATE ± 95% CI for both email types across all three outcomes |
| `q2a_cate_distributions.png` | CATE distributions from both forests; calibration test results |
| `q2b_profit_per_email.png` | Net profit per send by email type at $0.30 cost |
| `q2c_targeting_plan.png` | Composition of the recommended targeting plan |
| `q2d_variable_importance.png` | Top predictors of individual response in each forest |
| `q3_strategy_comparison.png` | Net profit with 95% CI across all three strategies |

---

## Dependencies

| Package | Purpose |
|---|---|
| `tidyverse` | Data manipulation and ggplot2 visualisation |
| `grf` | Causal forest estimation and calibration testing |
| `fixest` | Fast OLS regression with robust standard errors |
| `here` | Portable relative file paths |
