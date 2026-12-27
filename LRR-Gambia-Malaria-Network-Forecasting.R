# ==============================================================================
# COMPLETE END-TO-END REPRODUCIBLE PIPELINE: LRR GAMBIA MALARIA (2011-2055)
# Journal: Parasite Epidemiology and Control
# Repository: https://github.com
# Author: Ugochinyere Agatha Okafor, PhD (ORCID: 0009-0007-7788-6929)
# ==============================================================================

library(tidyverse)
library(readxl)
library(imputeTS)
library(mgcv)
library(lmtest)
library(nasapower)

set.seed(2026)
dir.create("LRR_Revision_Outputs", showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. DATA INGESTION & QUALITY CONTROL AUDIT (2011-2021; N = 132 MONTHS)
# ------------------------------------------------------------------------------
raw_xl <- read_excel("LRR_MALARIA_CLIMATE_DATA.xlsx")

clean_num <- function(x) {
  x_chr <- as.character(x)
  x_chr[x_chr %in% c("N/A", "NA", "-9999", "-999", "")] <- NA
  val <- suppressWarnings(as.numeric(x_chr))
  val[val < -900] <- NA
  val
}

lrr_raw <- raw_xl %>%
  slice(1:132) %>%
  transmute(
    Time_Index = row_number(),
    Year = as.integer(Period),
    Month_Num = as.integer(format(as.Date(Month), "%m")),
    Cases = as.numeric(Malaria_Cases_LRR),
    MMX_raw = clean_num(MMX),
    MMN_raw = clean_num(MMN),
    RH_raw  = clean_num(`RH...6`),
    Rain    = as.numeric(`RAINFALL...7`)
  ) %>%
  mutate(
    MMX_raw = ifelse(MMX_raw > 46.5, NA, MMX_raw),
    Pop_LRR = 82361 * (1.024 ^ (Year - 2013)),
    Inc_1000 = (Cases / Pop_LRR) * 1000
  )

pwr_lrr <- get_power(
  community = "ag", lonlat = c(-15.55, 13.45), pars = c("GWETTOP"),
  dates = c("2011-01-01", "2021-12-31"), temporal_api = "daily"
) %>%
  group_by(Year = YEAR, Month_Num = MM) %>%
  summarise(Wetness = mean(GWETTOP, na.rm = TRUE), .groups = "drop")

lrr_raw <- lrr_raw %>% left_join(pwr_lrr, by = c("Year", "Month_Num"))

df_full <- lrr_raw %>%
  mutate(
    MMX = as.numeric(na_kalman(ts(MMX_raw, frequency = 12), model = "StructTS")),
    MMN = as.numeric(na_kalman(ts(MMN_raw, frequency = 12), model = "StructTS")),
    RH  = as.numeric(na_kalman(ts(RH_raw, frequency = 12), model = "StructTS")),
    Temp_Mean = (MMX + MMN) / 2,
    DTR = MMX - MMN,
    es  = 0.5 * (0.6108 * exp((17.27 * MMX)/(MMX + 237.3)) + 0.6108 * exp((17.27 * MMN)/(MMN + 237.3))),
    VPD = es * (1 - RH / 100),
    Log_Inc = log(Cases + 1),
    Log_Lag1 = lag(Log_Inc, 1),
    Lag1_Rain = lag(Rain, 1),
    Lag1_Wet = lag(Wetness, 1),
    Lag1_VPD = lag(VPD, 1),
    Lag1_DTR = lag(DTR, 1)
  )

write_csv(df_full, "LRR_Revision_Outputs/LRR_Master_Harmonized_2011_2021.csv")

# ------------------------------------------------------------------------------
# 2. PRECISION-MATRIX PARTIAL CORRELATIONS & GRANGER CAUSALITY (TABLES 1A-1B)
# ------------------------------------------------------------------------------
net_df <- df_full %>%
  select(Malaria = Log_Inc, Memory = Log_Lag1, Rainfall = Lag1_Rain,
         Wetness = Lag1_Wet, VPD = Lag1_VPD, DTR = Lag1_DTR) %>%
  drop_na()

R_mat <- cor(net_df, method = "spearman")
P_mat <- solve(R_mat)
n_obs <- nrow(net_df)
n_nodes <- ncol(net_df)

edges_list <- list()
for (i in 1:(n_nodes - 1)) {
  for (j in (i + 1):n_nodes) {
    rho_p <- -P_mat[i, j] / sqrt(P_mat[i, i] * P_mat[j, j])
    t_stat <- rho_p * sqrt((n_obs - n_nodes) / (1 - rho_p^2))
    p_val  <- 2 * pt(-abs(t_stat), df = n_obs - n_nodes)
    edges_list[[length(edges_list) + 1]] <- tibble(
      Node_1 = colnames(net_df)[i], Node_2 = colnames(net_df)[j],
      Partial_Rho = round(rho_p, 3), P_Value = round(p_val, 4)
    )
  }
}
table1a <- bind_rows(edges_list) %>% filter(abs(Partial_Rho) >= 0.15)
write_csv(table1a, "LRR_Revision_Outputs/Table1A_Network_Partial_Correlations.csv")

table1b <- map_dfr(c("DTR", "VPD", "Rain", "Wetness"), function(v) {
  gt <- grangertest(df_full$Log_Inc ~ df_full[[v]], order = 2)
  tibble(Driver = v, Granger_F = round(gt$F[2], 3), P_Value = round(gt$`Pr(>F)`[2], 5))
})
write_csv(table1b, "LRR_Revision_Outputs/Table1B_Granger_Causality.csv")

# ------------------------------------------------------------------------------
# 3. DYNAMIC SEQUENTIAL & ORDER-INDEPENDENT SHAPLEY DEVIANCE (TABLE 2)
# ------------------------------------------------------------------------------
mod_df <- df_full %>% drop_na(Log_Lag1, Lag1_Rain, Lag1_Wet, Lag1_VPD, Lag1_DTR)
null_dev <- gam(Cases ~ 1, family = quasipoisson(), data = mod_df)$null.deviance

block_terms <- c(
  Memory = "Log_Lag1",
  Hydro  = "s(Lag1_Rain, k = 4) + s(Lag1_Wet, k = 4)",
  Therm  = "s(Lag1_VPD, k = 4) + s(Lag1_DTR, k = 4)",
  Trend  = "s(Time_Index, k = 5)"
)

seq_cum <- numeric(4)
for (s in 1:4) {
  fml_s <- as.formula(paste("Cases ~", paste(block_terms[1:s], collapse = " + ")))
  fit_s <- gam(fml_s, family = quasipoisson(), data = mod_df, method = "REML")
  seq_cum[s] <- (1 - fit_s$deviance / null_dev) * 100
}
seq_inc <- c(seq_cum[1], diff(seq_cum))

get_perms <- function(v) {
  if (length(v) == 1) return(matrix(v, 1, 1))
  res <- NULL
  for (i in seq_along(v)) res <- rbind(res, cbind(v[i], get_perms(v[-i])))
  res
}
perms <- get_perms(names(block_terms))
shap_mat <- matrix(0, nrow = nrow(perms), ncol = 4, dimnames = list(NULL, names(block_terms)))

for (p in seq_len(nrow(perms))) {
  ord <- perms[p, ]
  prev_d <- 0
  for (step in 1:4) {
    fml <- as.formula(paste("Cases ~", paste(block_terms[ord[1:step]], collapse = " + ")))
    fit <- gam(fml, family = quasipoisson(), data = mod_df, method = "REML")
    cur_d <- (1 - fit$deviance / null_dev) * 100
    shap_mat[p, ord[step]] <- cur_d - prev_d
    prev_d <- cur_d
  }
}

shap_means <- colMeans(shap_mat)
table2_exact <- tibble(
  Structural_Block = c("1. Endemic Persistence Memory (Lag-1)",
                       "2. Monsoon Hydrological Forcing (Rainfall & Wetness)",
                       "3. Thermal-Humidity Stress (VPD & DTR)",
                       "4. Secular Trajectory (2011-2021)"),
  Sequential_Incremental_Pct = round(seq_inc, 2),
  Sequential_Cumulative_Pct  = round(seq_cum, 2),
  Shapley_Attribution_Pct    = round(shap_means, 2),
  Perm_Min_Pct               = round(apply(shap_mat, 2, min), 2),
  Perm_Max_Pct               = round(apply(shap_mat, 2, max), 2)
)
write_csv(table2_exact, "LRR_Revision_Outputs/Table2_Dynamic_Sequential_and_Shapley.csv")

# ------------------------------------------------------------------------------
# 4. LEAK-FREE WITHIN-WINDOW KALMAN FORECASTING & BASELINES (TABLE 3)
# ------------------------------------------------------------------------------
val_res <- map_dfr(72:131, function(T_end) {
  tr_sub <- lrr_raw[1:T_end, ] %>%
    mutate(
      MMX = as.numeric(na_kalman(ts(MMX_raw, frequency = 12), model = "StructTS")),
      MMN = as.numeric(na_kalman(ts(MMN_raw, frequency = 12), model = "StructTS")),
      RH  = as.numeric(na_kalman(ts(RH_raw, frequency = 12), model = "StructTS")),
      es  = 0.5 * (0.6108 * exp((17.27 * MMX)/(MMX + 237.3)) + 0.6108 * exp((17.27 * MMN)/(MMN + 237.3))),
      VPD = es * (1 - RH / 100),
      Log_Lag1 = lag(log(Cases + 1), 1),
      Lag1_Rain = lag(Rain, 1),
      Lag1_Wet = lag(Wetness, 1),
      Lag1_VPD = lag(VPD, 1)
    )
  tr_fit <- tr_sub %>% drop_na(Log_Lag1, Lag1_Rain, Lag1_Wet, Lag1_VPD)
  mod_gamm <- gam(Cases ~ Log_Lag1 + s(Month_Num, bs = "cc", k = 6) +
                    s(Lag1_Rain, k = 4) + s(Lag1_Wet, k = 4) + s(Lag1_VPD, k = 4),
                  family = quasipoisson(), data = tr_fit, method = "REML")
  
  new_row <- tibble(
    Log_Lag1 = log(tr_sub$Cases[T_end] + 1), Month_Num = lrr_raw$Month_Num[T_end + 1],
    Lag1_Rain = tr_sub$Rain[T_end], Lag1_Wet = tr_sub$Wetness[T_end], Lag1_VPD = tr_sub$VPD[T_end]
  )
  fit_link <- predict(mod_gamm, newdata = new_row, type = "link", se.fit = TRUE)
  phi <- summary(mod_gamm)$scale
  sim_mu <- exp(rnorm(1000, mean = fit_link$fit, sd = fit_link$se.fit))
  sim_y  <- rnbinom(1000, mu = sim_mu, size = pmax(0.5, sim_mu / pmax(1.01, phi - 1)))
  
  tibble(
    Year = lrr_raw$Year[T_end + 1], Month = lrr_raw$Month_Num[T_end + 1],
    Obs = lrr_raw$Cases[T_end + 1], GAMM_P50 = as.numeric(exp(fit_link$fit)),
    GAMM_P10 = quantile(sim_y, 0.10), GAMM_P90 = quantile(sim_y, 0.90),
    AR1_Pred = lrr_raw$Cases[T_end], Seas_Pred = lrr_raw$Cases[T_end + 1 - 12]
  )
}) %>% mutate(Covered_80 = as.numeric(Obs >= GAMM_P10 & Obs <= GAMM_P90))

table3_out <- val_res %>%
  group_by(Year) %>%
  summarise(
    Obs_Cases = round(sum(Obs)), GAMM_Cases = round(sum(GAMM_P50)),
    GAMM_MAE = round(mean(abs(Obs - GAMM_P50)), 2), GAMM_RMSE = round(sqrt(mean((Obs - GAMM_P50)^2)), 2),
    AR1_MAE = round(mean(abs(Obs - AR1_Pred)), 2), Seas_Naive_MAE = round(mean(abs(Obs - Seas_Pred)), 2),
    Cov_80_Pct = round(mean(Covered_80) * 100, 1), .groups = "drop"
  ) %>%
  bind_rows(tibble(
    Year = 9999, Obs_Cases = round(mean(.$Obs_Cases)), GAMM_Cases = round(mean(.$GAMM_Cases)),
    GAMM_MAE = round(mean(abs(val_res$Obs - val_res$GAMM_P50)), 2),
    GAMM_RMSE = round(sqrt(mean((val_res$Obs - val_res$GAMM_P50)^2)), 2),
    AR1_MAE = round(mean(abs(val_res$Obs - val_res$AR1_Pred)), 2),
    Seas_Naive_MAE = round(mean(abs(val_res$Obs - val_res$Seas_Pred)), 2),
    Cov_80_Pct = round(mean(val_res$Covered_80) * 100, 1)
  ))
write_csv(table3_out, "LRR_Revision_Outputs/Table3_LeakFree_Validation_with_Baselines.csv")

# ------------------------------------------------------------------------------
# 5. GENUINE MONTE CARLO CMIP6 PROJECTIONS (1,000 DRAWS; TABLES 4A-4B)
# ------------------------------------------------------------------------------
base_decadal_cases <- mean(tapply(df_full$Cases, df_full$Year, sum)) * 10

cmip6_grid <- tribble(
  ~Scenario, ~Era, ~Temp_C, ~Rain_mm, ~Wetness, ~VPD_kPa, ~Suit_Pct,
  "SSP1-2.6 (Low)",          "2026-2035", 27.78, 762.6, 0.524, 1.83, 26.11,
  "SSP1-2.6 (Low)",          "2036-2045", 27.84, 760.8, 0.524, 1.84, 26.03,
  