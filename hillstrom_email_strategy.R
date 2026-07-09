# =============================================================================
# Hillstrom Email Campaign — Causal targeting strategy
#
# PROJECT GOAL:
#   Recommend an evidence-based email strategy that maximises expected profit
#   under a budget constraint of ~30% of the customer base (19,200 emails).
#
# THREE LAYERS OF ANALYSIS:
#   1. OLS on the RCT (MAIN method) — random assignment makes OLS a valid
#      causal estimator on visit, conversion, and spend.
#   2. Causal Forest (ROBUSTNESS check) — tests for individual heterogeneity
#      that would justify personalised targeting.
#   3. Sensitivity analysis — tests $0.30 send cost across 5 levels.
#
# HOW TO RUN:
#   1. Install required packages (see below).
#   2. Place hillstrom_email.csv in the /data folder at the project root.
#   3. Source this script. Plots and decisions CSV are written to /output.
# =============================================================================

library(tidyverse)
library(grf)
library(fixest)
library(here)

set.seed(42)

# Create output directories if they don't exist
dir.create(here("output", "plots"), recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. LOAD DATA
# -----------------------------------------------------------------------------

# Dataset source: Kevin Hillstrom's MineThatData Email Analytics challenge
# Place the CSV file at: data/hillstrom_email.csv
data_path <- here("data", "hillstrom_email.csv")

raw <- read_csv(data_path, show_col_types = FALSE)

df <- raw %>%
  mutate(
    history_segment = factor(history_segment),
    zip_code        = factor(zip_code),
    channel         = factor(channel),
    segment         = factor(segment)
  )

glimpse(df)

# Show why we use visit and not spend as the forest outcome
cat("\n--- Outcome density ---\n")
cat("Spend > 0:  ", sum(df$spend > 0), "customers of", nrow(df),
    "(", round(mean(df$spend > 0) * 100, 1), "% )\n")
cat("Visit = 1:  ", sum(df$visit  > 0), "customers of", nrow(df),
    "(", round(mean(df$visit  > 0) * 100, 1), "% )\n")
cat("-> We use visit: 15x more signal for the forest\n")

# -----------------------------------------------------------------------------
# 2. FEATURE MATRIX X (PRE-CAMPAIGN COVARIATES ONLY)
#    Including post-treatment variables would contaminate the causal effect.
# -----------------------------------------------------------------------------

X_full <- model.matrix(
  ~ recency + history + history_segment +
    mens + womens + zip_code +
    newbie + channel - 1,
  data = df
)

cat("\nX dimensions:", nrow(X_full), "rows x", ncol(X_full), "columns\n")

# Forest outcome: VISIT (probability to visit the site)
Y_full <- df$visit

# -----------------------------------------------------------------------------
# 2b. OLS — ATE ON SPEND (foundation for revenue projection)
#     Under random assignment, OLS difference-in-means IS the causal estimator.
#     These ATEs are reused in Section 7 to project expected revenue.
# -----------------------------------------------------------------------------

df_q1 <- df %>%
  mutate(
    treat_mens   = as.integer(segment == "Mens E-Mail"),
    treat_womens = as.integer(segment == "Womens E-Mail")
  )

cat("\n--- OLS: Men's Email vs Control (outcome = spend) ---\n")
ols_men <- feols(spend ~ treat_mens,
                 data = filter(df_q1, segment != "Womens E-Mail"))
summary(ols_men)

cat("\n--- OLS: Women's Email vs Control (outcome = spend) ---\n")
ols_women <- feols(spend ~ treat_womens,
                   data = filter(df_q1, segment != "Mens E-Mail"))
summary(ols_women)

# Save ATEs from spend for use in strategy comparison (Section 7)
ate_men_spend   <- coef(ols_men)["treat_mens"]
ate_women_spend <- coef(ols_women)["treat_womens"]

cat("\nATE spend — Men's Email: $", round(ate_men_spend, 4), "\n")
cat("ATE spend — Women's Email: $", round(ate_women_spend, 4), "\n")

# =============================================================================
# VALIDATING THE RECENCY HEURISTIC
#
# Question: do customers with lower recency (more recent) respond more strongly
# to the mens email in terms of SPEND than customers with high recency?
#
# Method: OLS with the interaction treat_mens x recency.
#   - If the interaction coefficient is NEGATIVE and significant -> the ATE
#     decreases with recency (recent customers respond more) -> heuristic validated.
#   - If not significant -> we can only use recency as an external heuristic.
# =============================================================================

df_check <- df %>%
  filter(segment != "Womens E-Mail") %>%
  mutate(treat_mens = as.integer(segment == "Mens E-Mail"))

# Model 1: treatment only (global ATE — same as in Section 2b)
m_global <- feols(spend ~ treat_mens, data = df_check)

# Model 2: treatment x recency interaction
m_interact <- feols(spend ~ treat_mens * recency, data = df_check)

cat("\n=== Model with interaction treat x recency ===\n")
print(summary(m_interact))

# Extract the interaction coefficient
ct <- summary(m_interact)$coeftable
interaction_est <- ct["treat_mens:recency", "Estimate"]
interaction_se  <- ct["treat_mens:recency", "Std. Error"]
interaction_p   <- ct["treat_mens:recency", "Pr(>|t|)"]

cat("\n=== treat_mens x recency coefficient ===\n")
cat("Estimate:", round(interaction_est, 5), "\n")
cat("Std.Err: ", round(interaction_se, 5), "\n")
cat("p-value: ", round(interaction_p, 4), "\n")

# Compute implied ATE at different recency levels
# ATE(recency) = beta_treat + beta_interact * recency
cat("\n=== Implied mens email ATE by recency level ===\n")
beta_treat    <- ct["treat_mens", "Estimate"]
beta_interact <- ct["treat_mens:recency", "Estimate"]

recency_levels <- c(1, 3, 5, 7, 9, 11)
ate_by_recency <- tibble(
  recency      = recency_levels,
  ate_implicit = beta_treat + beta_interact * recency_levels
)
print(ate_by_recency)

# Implied ATE for the targeted vs non-targeted groups in our recommended plan
cat("\n=== Implied ATE for the recommended plan groups ===\n")
recency_emailed     <- 1.67   # avg recency of customers we plan to email
recency_not_emailed <- 7.52   # avg recency of customers we exclude
cat("Emailed group (avg recency 1.67):       ATE = $",
    round(beta_treat + beta_interact * recency_emailed, 4), "\n")
cat("Non-emailed group (avg recency 7.52):   ATE = $",
    round(beta_treat + beta_interact * recency_not_emailed, 4), "\n")
cat("Global ATE (overall avg recency 5.7):   ATE = $",
    round(beta_treat + beta_interact * mean(df_check$recency), 4), "\n")

ate_row <- function(model, coef_name) {
  ct  <- summary(model)$coeftable
  est <- ct[coef_name, "Estimate"]
  se  <- ct[coef_name, "Std. Error"]
  pv  <- ct[coef_name, "Pr(>|t|)"]
  tibble(estimate = est, se = se,
         ci_lo = est - 1.96*se, ci_hi = est + 1.96*se, p_value = pv)
}

outcomes <- c("visit", "conversion")

q1_results <- bind_rows(
  map_dfr(outcomes, ~{
    m <- feols(as.formula(paste(.x, "~ treat_mens")),
               data = filter(df_q1, segment != "Womens E-Mail"))
    ate_row(m, "treat_mens") %>% mutate(email = "Mens E-Mail", outcome = .x)
  }),
  map_dfr(outcomes, ~{
    m <- feols(as.formula(paste(.x, "~ treat_womens")),
               data = filter(df_q1, segment != "Mens E-Mail"))
    ate_row(m, "treat_womens") %>% mutate(email = "Womens E-Mail", outcome = .x)
  })
) %>%
  select(email, outcome, estimate, ci_lo, ci_hi, p_value) %>%
  mutate(across(where(is.numeric), ~round(.x, 4)))

spend_rows <- bind_rows(
  ate_row(ols_men,   "treat_mens")   %>% mutate(email = "Mens E-Mail",   outcome = "spend"),
  ate_row(ols_women, "treat_womens") %>% mutate(email = "Womens E-Mail", outcome = "spend")
)

q1_results <- bind_rows(q1_results, spend_rows) %>%
  select(email, outcome, estimate, ci_lo, ci_hi, p_value) %>%
  mutate(across(where(is.numeric), ~round(.x, 4))) %>%
  arrange(email, outcome)

print(q1_results, n = Inf)

# -----------------------------------------------------------------------------
# 3. FOREST 1 — MENS: Mens email (W=1) vs No email (W=0)
#    Outcome Y = visit (probability of site visit).
#    We train on this subset only so treatment is unambiguous.
# -----------------------------------------------------------------------------

idx_men <- which(df$segment %in% c("Mens E-Mail", "No E-Mail"))

X_men <- X_full[idx_men, ]
Y_men <- Y_full[idx_men]
W_men <- as.integer(df$segment[idx_men] == "Mens E-Mail")

cat("\n[Forest 1 - MENS] rows:", length(idx_men),
    "| treated:", sum(W_men), "| control:", sum(W_men == 0), "\n")

forest_men <- causal_forest(
  X         = X_men,
  Y         = Y_men,
  W         = W_men,
  W.hat     = rep(0.5, length(W_men)),   # known propensity from RCT design
  num.trees = 4000,
  seed      = 42
)

# Forest ATE over visit (lift in visit probability)
ate_men_visit <- average_treatment_effect(forest_men, target.sample = "all")
cat("[Forest 1 - MENS] ATE over visit:",
    round(ate_men_visit["estimate"], 4),
    "  std.err:", round(ate_men_visit["std.err"], 4), "\n")
cat("-> Men's email increases visit probability by",
    round(ate_men_visit["estimate"] * 100, 2), "percentage points\n")

cate_men <- predict(forest_men, newdata = X_full)$predictions

cat("\n--- Calibration test: Forest 1 (Mens) ---\n")
cal_men <- test_calibration(forest_men)
print(cal_men)

# -----------------------------------------------------------------------------
# 4. FOREST 2 — WOMENS: Womens email (W=1) vs No email (W=0)
#    Outcome Y = visit
# -----------------------------------------------------------------------------

idx_women <- which(df$segment %in% c("Womens E-Mail", "No E-Mail"))

X_women <- X_full[idx_women, ]
Y_women <- Y_full[idx_women]
W_women <- as.integer(df$segment[idx_women] == "Womens E-Mail")

cat("\n[Forest 2 - WOMENS] rows:", length(idx_women),
    "| treated:", sum(W_women), "| control:", sum(W_women == 0), "\n")

forest_women <- causal_forest(
  X         = X_women,
  Y         = Y_women,
  W         = W_women,
  W.hat     = rep(0.5, length(W_women)),   # known propensity from RCT design
  num.trees = 4000,
  seed      = 42
)

ate_women_visit <- average_treatment_effect(forest_women, target.sample = "all")
cat("[Forest 2 - WOMENS] ATE on visit:",
    round(ate_women_visit["estimate"], 4),
    "  std.err:", round(ate_women_visit["std.err"], 4), "\n")
cat("-> Womens email increases visit probability by",
    round(ate_women_visit["estimate"] * 100, 2), "percentage points\n")

cate_women <- predict(forest_women, newdata = X_full)$predictions

cat("\n--- Calibration test: Forest 2 (Womens) ---\n")
cal_women <- test_calibration(forest_women)
print(cal_women)

# -----------------------------------------------------------------------------
# 5. TARGETING PLAN
#
#    Recommendation: Mens email to the top 19,200 customers, ranked by recency.
#    Justification:
#      - ATE_spend for mens ($0.77) >> ATE_spend for womens ($0.42).
#      - Profit per send: mens = $0.77 - $0.30 = $0.47 (vs $0.12 for womens).
#      - Causal forest calibration was not significant for mens (p = 0.55),
#        so there is no statistical basis for individual targeting.
#      - Recency is a standard marketing heuristic: recent customers are
#        more responsive to campaigns.
# -----------------------------------------------------------------------------

budget_cap <- round(0.30 * nrow(df))   # 19,200 customers (30% of base)

set.seed(42)
decisions <- df %>%
  mutate(
    rank = rank(recency, ties.method = "random"),       # low recency = more recent
    recommended_email = if_else(rank <= budget_cap, "Mens E-Mail", "No E-Mail")
  )

# -----------------------------------------------------------------------------
# 6. PLAN SUMMARY
# -----------------------------------------------------------------------------

cat("\n================ TARGETING PLAN =================\n")

plan_summary <- decisions %>%
  group_by(recommended_email) %>%
  summarise(
    customers   = n(),
    avg_recency = round(mean(recency), 2),
    send_cost   = if_else(first(recommended_email) == "No E-Mail",
                          0, round(0.30 * n(), 2)),
    .groups = "drop"
  )
print(plan_summary)

n_emailed     <- sum(decisions$recommended_email != "No E-Mail")
n_men_email   <- sum(decisions$recommended_email == "Mens E-Mail")
n_women_email <- sum(decisions$recommended_email == "Womens E-Mail")

cat("\nEmails sent:", n_emailed, "(budget cap:", budget_cap, ")\n")

# -----------------------------------------------------------------------------
# 7. STRATEGY COMPARISON
#
#    Revenue = ATE_spend (from OLS) x number of customers emailed.
#    This is more honest than summing individual CATEs, because the OLS ATE
#    is a single well-estimated quantity, while individual CATEs accumulate
#    estimation noise.
#
#    Three strategies compared:
#      A — Targeted plan: mens email to top 30% by recency
#      B — Do nothing
#      C — Womens email to all 64,000 customers
# -----------------------------------------------------------------------------

# Strategy A — Targeted plan
revenue_A <- (ate_men_spend   * n_men_email) +
             (ate_women_spend * n_women_email)
cost_A    <- 0.30 * n_emailed
profit_A  <- revenue_A - cost_A

# Strategy B — Do nothing
profit_B <- 0

# Strategy C — Womens email to all 64,000 customers
revenue_C <- ate_women_spend * nrow(df)
cost_C    <- 0.30 * nrow(df)
profit_C  <- revenue_C - cost_C

cat("Strategy A — Targeted plan (", n_emailed, "emails):\n")
cat("  Expected revenue lift: $", round(revenue_A, 2), "\n")
cat("  Send cost:            -$", round(cost_A, 2), "\n")
cat("  Net profit:            $", round(profit_A, 2), "\n\n")

cat("Strategy B — Do nothing:\n")
cat("  Net profit:            $0\n\n")

cat("Strategy C — Womens email to all (64k):\n")
cat("  Expected revenue lift: $", round(revenue_C, 2), "\n")
cat("  Send cost:            -$", round(cost_C, 2), "\n")
cat("  Net profit:            $", round(profit_C, 2), "\n")

# Propagate OLS standard errors to projected revenue
se_men   <- summary(ols_men)$coeftable["treat_mens",    "Std. Error"]
se_women <- summary(ols_women)$coeftable["treat_womens", "Std. Error"]

se_A <- sqrt((se_men * n_men_email)^2 + (se_women * n_women_email)^2)
se_C <- se_women * nrow(df)

ic <- function(est, se) {
  paste0("[", round(est - 1.96*se, 2), ", ", round(est + 1.96*se, 2), "]")
}

cat("\n--- Revenue and profit with 95% CI (send cost = $0.30) ---\n")
cat("Strategy A: revenue =", round(revenue_A, 2), ic(revenue_A, se_A),
    "| profit =", round(profit_A, 2), ic(profit_A, se_A), "\n")
cat("Strategy B: profit = 0 (baseline)\n")
cat("Strategy C: revenue =", round(revenue_C, 2), ic(revenue_C, se_C),
    "| profit =", round(profit_C, 2), ic(profit_C, se_C), "\n\n")

# Send cost sensitivity
cat("--- Send cost sensitivity ---\n")
sens <- map_dfr(c(0.10, 0.20, 0.30, 0.40, 0.50), ~tibble(
  cost      = .x,
  profit_A  = round(revenue_A - .x * n_emailed, 2),
  profit_C  = round(revenue_C - .x * nrow(df),  2),
  A_beats_C = (revenue_A - .x * n_emailed) > (revenue_C - .x * nrow(df))
))
print(sens)

# -----------------------------------------------------------------------------
# 8. SAVE OUTPUT
# -----------------------------------------------------------------------------

out_path <- here("output", "targeting_decisions.csv")
write_csv(decisions, out_path)
cat("\nDecisions saved to:", out_path, "\n")

# -----------------------------------------------------------------------------
# 9. PLOTS — One plot per business question
# -----------------------------------------------------------------------------

out_dir <- here("output", "plots")
theme_set(theme_minimal(base_size = 13))

email_cols <- c("Mens E-Mail"   = "#1f77b4",
                "Womens E-Mail" = "#e377c2",
                "No E-Mail"     = "#7f7f7f")

# Q1: ATEs with 95% CI for all three outcomes
#     Core evidence: 6 estimates with CI, showing mens email dominates.
q1_full <- q1_results %>%
  mutate(
    outcome = factor(outcome,
                     levels = c("visit", "conversion", "spend"),
                     labels = c("Visit (pp)", "Conversion (pp)", "Spend ($)")),
    email = factor(email, levels = c("Mens E-Mail", "Womens E-Mail"))
  )

p_q1 <- ggplot(q1_full, aes(estimate, email, colour = email)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.25) +
  geom_point(size = 3.5) +
  scale_colour_manual(values = c("Mens E-Mail" = "#1f77b4",
                                 "Womens E-Mail" = "#e377c2")) +
  facet_wrap(~outcome, scales = "free_x", ncol = 3) +
  labs(title    = "Q1: Causal effect of each email type (ATE +/- 95% CI)",
       subtitle = "OLS estimator — valid because treatment was randomly assigned",
       x = "Estimated effect", y = NULL) +
  theme(legend.position = "none", strip.text = element_text(face = "bold"))
ggsave(file.path(out_dir, "q1_ate_coefficients.png"), p_q1,
       width = 10, height = 3.5, dpi = 120)

# Q2a: CATE distributions from the two forests
#      Supports the decision to discard individual targeting:
#      Mens forest variation is noise (p=0.55); womens forest is real (p<0.001)
#      but using it would reduce profit.
cate_long <- tibble(
  cate   = c(cate_men, cate_women),
  forest = rep(c("Forest 1: Mens E-Mail (no detectable heterogeneity)",
                 "Forest 2: Womens E-Mail (heterogeneity confirmed)"),
               each = nrow(df))
)

p_q2a <- ggplot(cate_long, aes(cate, fill = forest)) +
  geom_histogram(bins = 80, alpha = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_wrap(~forest, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c(
    "Forest 1: Mens E-Mail (no detectable heterogeneity)" = "#1f77b4",
    "Forest 2: Womens E-Mail (heterogeneity confirmed)"   = "#e377c2"
  )) +
  labs(title    = "Q2: CATE distributions — only Forest 2 detects real heterogeneity",
       subtitle = "Calibration test: mens p = 0.546 (not sig.) | womens p < 0.001 (sig.)",
       x = "Individual lift in visit probability", y = "Customers") +
  theme(legend.position = "none")
ggsave(file.path(out_dir, "q2a_cate_distributions.png"), p_q2a,
       width = 9, height = 6, dpi = 120)

# Q2b: Profit per email sent — the core economic argument
#      The single most decisive chart: mens $0.47 vs womens $0.12 per send.
profit_per_email <- tibble(
  email  = c("Mens E-Mail", "Womens E-Mail"),
  profit = c(ate_men_spend - 0.30, ate_women_spend - 0.30)
)

p_q2b <- ggplot(profit_per_email, aes(reorder(email, profit), profit, fill = email)) +
  geom_col(width = 0.5) +
  geom_text(aes(label = scales::dollar(profit, accuracy = 0.01)),
            hjust = -0.2, size = 5) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  coord_flip() +
  scale_fill_manual(values = email_cols) +
  scale_y_continuous(labels = scales::dollar, expand = expansion(mult = c(0, 0.2))) +
  labs(title    = "Q2: Expected profit per email sent",
       subtitle = "ATE_spend minus $0.30 send cost | Mens email is ~4x more profitable per send",
       x = NULL, y = "Profit per email ($)") +
  theme(legend.position = "none")
ggsave(file.path(out_dir, "q2b_profit_per_email.png"), p_q2b,
       width = 8, height = 3.5, dpi = 120)

# Q2c: Composition of the recommended plan
plan <- decisions %>%
  count(recommended_email) %>%
  mutate(recommended_email = fct_reorder(recommended_email, n))

p_q2c <- ggplot(plan, aes(n, recommended_email, fill = recommended_email)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = scales::comma(n)), hjust = -0.1, size = 4.5) +
  scale_fill_manual(values = email_cols) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15)),
                     labels = scales::comma) +
  labs(title    = "Q2: Composition of the recommended targeting plan",
       subtitle = paste0("Budget cap: ", scales::comma(budget_cap),
                         " emails (30% of customer base)"),
       x = "Number of customers", y = NULL) +
  theme(legend.position = "none")
ggsave(file.path(out_dir, "q2c_targeting_plan.png"), p_q2c,
       width = 8, height = 4, dpi = 120)

# Q2d: Variable importance from both forests
#      Diagnostic showing history and recency dominate. Useful evidence of
#      the diligence done before discarding individual targeting.
vi <- bind_rows(
  tibble(feature    = colnames(X_men),
         importance = variable_importance(forest_men),
         forest     = "Mens E-Mail"),
  tibble(feature    = colnames(X_women),
         importance = variable_importance(forest_women),
         forest     = "Womens E-Mail")
)

p_q2d <- vi %>%
  group_by(forest) %>%
  slice_max(importance, n = 8) %>%
  arrange(importance, .by_group = TRUE) %>%
  mutate(feature = fct_inorder(feature)) %>%
  ungroup() %>%
  ggplot(aes(importance, feature, fill = forest)) +
  geom_col(show.legend = FALSE) +
  facet_wrap(~forest, scales = "free_y") +
  scale_fill_manual(values = c("Mens E-Mail"   = "#1f77b4",
                               "Womens E-Mail" = "#e377c2")) +
  labs(title    = "Q2: Variables that drive individual uplift in each forest",
       subtitle = "Which customer features predict response to each email",
       x = "Relative importance", y = NULL)
ggsave(file.path(out_dir, "q2d_variable_importance.png"), p_q2d,
       width = 10, height = 5, dpi = 120)

# Q3: Strategy comparison with uncertainty
#     Headline chart: Strategy A is the only one whose 95% CI doesn't cross zero.
strat_df <- tibble(
  strategy = factor(
    c("A: Targeted plan", "B: Do nothing", "C: Womens email\nto all"),
    levels = c("A: Targeted plan", "B: Do nothing", "C: Womens email\nto all")
  ),
  profit = c(profit_A, 0, profit_C),
  se     = c(se_A, NA_real_, se_C)
) %>%
  mutate(ci_lo = profit - 1.96 * se,
         ci_hi = profit + 1.96 * se)

p_q3 <- ggplot(strat_df, aes(strategy, profit, fill = strategy)) +
  geom_col(width = 0.5, alpha = 0.85) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi),
                width = 0.15, linewidth = 0.8, na.rm = TRUE) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values = c("#2ca02c", "#7f7f7f", "#d62728")) +
  scale_y_continuous(labels = scales::dollar) +
  labs(title    = "Q3: Net profit by strategy",
       subtitle = "Revenue lift minus send cost | Error bars = 95% CI",
       x = NULL, y = "Net profit ($)") +
  theme(legend.position = "none")
ggsave(file.path(out_dir, "q3_strategy_comparison.png"), p_q3,
       width = 7, height = 5, dpi = 120)

cat("\nDone. 6 plots saved to:", out_dir, "\n")
