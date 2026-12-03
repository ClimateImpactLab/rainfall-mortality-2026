#========================================================================================#
#' Step 2 context: the pooled temperature and precipitation responses from the main spec
#' (21_pooled_regression.R --spec=main; SCRATCH/step2/model_main.rds). Both controls are sums of
#' daily powers, so the curves are per day, by age group, in % change in annual deaths:
#'   temperature   f(T) - f(20) = 100 [theta1 (T - 20) + theta2 (T^2 - 400)]       (one day at T C vs 20 C)
#'   precipitation f(P) - f(0)  = 100 [phi1 P + phi2 P^2 + phi3 P^3]             (one day with P mm vs a dry day;
#'                                                                              year-t terms)
#' 95% CIs from the ADM1-clustered covariance (delta method on the linear combination).
#'
#'   step2_temp_response.pdf, step2_precip_response.pdf
#' Run on a login node: Rscript 2_analysis/index/R/23_climate_response_curves.R
#========================================================================================#

source("2_analysis/index/R/_common.R")
M <- readRDS(file.path(SCRATCH, "step2", "model_main.rds"))
AGES <- c(`1` = "0-4", `2` = "5-64", `3` = "65+")
AGE_COL <- c(`0-4` = CORAL, `5-64` = BLUE, `65+` = "grey45")

curve <- function(a, terms, X) {
  nm <- paste0("agegroup::", a, ":", terms)
  b <- M$coef[nm]; V <- M$vcov[nm, nm]
  tibble(est = 100 * as.numeric(X %*% b), se = 100 * sqrt(rowSums((X %*% V) * X)))
}

temp <- map(names(AGES), \(a) {
  T <- seq(-15, 35, by = 0.5)
  # controls were fitted divided by their SD (M$ctrl_sd)
  curve(a, c("tavg_1", "tavg_2"), sweep(cbind(T - 20, T^2 - 400), 2, M$ctrl_sd[c("tavg_1", "tavg_2")], "/")) |> mutate(x = T, age = AGES[[a]])
}) |> bind_rows() |> mutate(age = factor(age, AGES))
p <- ggplot(temp, aes(x, est, colour = age, fill = age)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~age, nrow = 1) +
  scale_colour_manual(values = AGE_COL, guide = "none") + scale_fill_manual(values = AGE_COL, guide = "none") +
  labs(x = "daily mean temperature (C)", y = "% change in annual deaths\nfrom one day at T vs one at 20 C") +
  theme_deck(10)
save_pdf(p, "step2_temp_response.pdf", w = 10, h = 3.8)

# the rain polynomial curve, when the polynomial is in the model (drought: control; precip: treatment)
has_poly <- all(paste0("agegroup::1:prcp_poly_", 1:3) %in% names(M$coef))
if (has_poly) {
prcp <- map(names(AGES), \(a) {
  P <- seq(0, 100, by = 1)
  curve(a, paste0("prcp_poly_", 1:3), sweep(cbind(P, P^2, P^3), 2, M$ctrl_sd[paste0("prcp_poly_", 1:3)], "/")) |> mutate(x = P, age = AGES[[a]])
}) |> bind_rows() |> mutate(age = factor(age, AGES))
p <- ggplot(prcp, aes(x, est, colour = age, fill = age)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~age, nrow = 1) +
  scale_colour_manual(values = AGE_COL, guide = "none") + scale_fill_manual(values = AGE_COL, guide = "none") +
  labs(x = "daily precipitation (mm)", y = "% change in annual deaths\nfrom one day with P mm vs a dry day") +
  theme_deck(10)
save_pdf(p, "step2_precip_response.pdf", w = 10, h = 3.8)
}

# numbers for the captions
print(temp |> filter(x %in% c(-10, 0, 10, 30, 35)) |> mutate(across(c(est, se), \(v) round(v, 3))), n = Inf)
if (has_poly) print(prcp |> filter(x %in% c(10, 25, 50, 100)) |> mutate(across(c(est, se), \(v) round(v, 3))), n = Inf)

# ---------------------------------------------------------------------------
# Check (Tom, 2026-12-02): 4th-order temperature polynomial (21_pooled_regression.R --spec=temp4)
#   step2_temp_response_poly4.pdf: quadratic (main) vs quartic, same axes
# ---------------------------------------------------------------------------
f4 <- file.path(SCRATCH, "step2", "model_temp4.rds")
if (file.exists(f4)) {
  M4 <- readRDS(f4)
  curve4 <- function(a) {
    T <- seq(-15, 35, by = 0.5)
    nm <- paste0("agegroup::", a, ":tavg_", 1:4)
    X <- sweep(cbind(T - 20, T^2 - 400, T^3 - 8000, T^4 - 160000), 2, M4$ctrl_sd[paste0("tavg_", 1:4)], "/")
    b <- M4$coef[nm]; V <- M4$vcov[nm, nm]
    tibble(x = T, est = 100 * as.numeric(X %*% b), se = 100 * sqrt(rowSums((X %*% V) * X)), age = AGES[[a]], form = "quartic")
  }
  both <- bind_rows(temp |> mutate(form = "quadratic (main)"), map(names(AGES), curve4) |> bind_rows()) |>
    mutate(age = factor(age, AGES), form = factor(form, c("quadratic (main)", "quartic")))
  p <- ggplot(both, aes(x, est, colour = form, fill = form)) +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_ribbon(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), alpha = 0.12, colour = NA) +
    geom_line(linewidth = 0.9) +
    facet_wrap(~age, nrow = 1) +
    scale_colour_manual(values = c(`quadratic (main)` = INK, quartic = CORAL), name = NULL) +
    scale_fill_manual(values = c(`quadratic (main)` = INK, quartic = CORAL), name = NULL) +
    labs(x = "daily mean temperature (C)", y = "% change in annual deaths\nfrom one day at T vs one at 20 C") +
    theme_deck(10) + theme(legend.position = "top")
  save_pdf(p, "step2_temp_response_poly4.pdf", w = 10, h = 4)
  print(both |> filter(x %in% c(-10, 0, 30, 35)) |> mutate(across(c(est, se), \(v) round(v, 3))) |> arrange(age, x, form), n = Inf)
}
