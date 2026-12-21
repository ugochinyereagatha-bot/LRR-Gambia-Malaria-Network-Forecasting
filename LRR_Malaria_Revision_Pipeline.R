# ==============================================================================
# COMPLETE REPRODUCIBLE R REVISION PIPELINE FOR LRR MALARIA STUDY (2011-2060)
# Manuscript Ref: PAREPI-D-26-00385 (Parasite Epidemiology and Control)
# Repository: https://github.com
# Author: Ugochinyere Agatha Okafor, PhD (ORCID: 0009-0007-7788-6929)
# ==============================================================================

library(tidyverse)
library(readxl)
library(imputeTS)
library(mgcv)
library(nasapower)

set.seed(2026)
dir.create("LRR_Revision_Outputs", showWarnings = FALSE)

# 1. Load Raw Excel Surveillance & Synoptic Weather Records (Jan 2011 - Dec 2021)
raw_xl <- read_excel("C:/Users/DELL/Desktop/R_project/LRR_MALARIA_CLIMATE_DATA.xlsx")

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
    # Flag physical sensor spikes (>46.5 C in estuarine LRR)
    MMX_raw = ifelse(MMX_raw > 46.5, NA, MMX_raw),
    # GBoS LRR population trajectory (2013 census = 82,361; 2.4% annual growth)
    Pop_LRR = 82361 * (1.024 ^ (Year - 2013)),
    Inc_1000 = (Cases / Pop_LRR) * 1000
  )

# 2. Retrieve NASA POWER Daily Surface Soil Wetness (GWETTOP) for LRR (13.45 N, -15.55 W)
pwr_lrr <- get_power(
  community = "ag",
  lonlat = c(-15.55, 13.45),
  pars = c("GWETTOP"),
  dates = c("2011-01-01", "2021-12-31"),
  temporal_api = "daily"
) %>%
  group_by(Year = YEAR, Month_Num = MM) %>%
  summarise(Wetness = mean(GWETTOP, na.rm = TRUE), .groups = "drop")

lrr_raw <- lrr_raw %>% left_join(pwr_lrr, by = c("Year", "Month_Num"))

# Full-series Kalman imputed dataset (for historical descriptive attribution & tipping)
df_full <- lrr_raw %>%
  mutate(
    MMX = as.numeric(na_kalman(ts(MMX_raw, frequency = 12), model = "StructTS")),
    MMN = as.numeric(na_kalman(ts(MMN_raw, frequency = 12), model = "StructTS")),
    RH  = as.numeric(na_kalman(ts(RH_raw, frequency = 12), model = "StructTS")),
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
# 3. LEAK-FREE WITHIN-WINDOW KALMAN IMPUTATION + BASELINE BENCHMARKS (TABLE 3)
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
    Log_Lag1 = log(tr_sub$Cases[T_end] + 1),
    Month_Num = lrr_raw$Month_Num[T_end + 1],
    Lag1_Rain = tr_sub$Rain[T_end],
    Lag1_Wet = tr_sub$Wetness[T_end],
    Lag1_VPD = tr_sub$VPD[T_end]
  )
  
  fit_link <- predict(mod_gamm, newdata = new_row, type = "link", se.fit = TRUE)
  phi <- summary(mod_gamm)$scale
  sim_mu <- exp(rnorm(1000, mean = fit_link$fit, sd = fit_link$se.fit))
  sim_y  <- rnbinom(1000, mu = sim_mu, size = pmax(0.5, sim_mu / pmax(1.01, phi - 1)))
  
  tibble(
    Year = lrr_raw$Year[T_end + 1],
    Month = lrr_raw$Month_Num[T_end + 1],
    Obs = lrr_raw$Cases[T_end + 1],
    GAMM_P50 = as.numeric(exp(fit_link$fit)),
    GAMM_P10 = quantile(sim_y, 0.10),
    GAMM_P90 = quantile(sim_y, 0.90),
    AR1_Pred = lrr_raw$Cases[T_end],
    Seas_Pred = lrr_raw$Cases[T_end + 1 - 12]
  )
}) %>%
  mutate(Covered_80 = as.numeric(Obs >= GAMM_P10 & Obs <= GAMM_P90))

table3_revised <- val_res %>%
  group_by(Year) %>%
  summarise(
    Obs_Cases = round(sum(Obs)),
    GAMM_Cases = round(sum(GAMM_P50)),
    GAMM_MAE = round(mean(abs(Obs - GAMM_P50)), 2),
    GAMM_RMSE = round(sqrt(mean((Obs - GAMM_P50)^2)), 2),
    AR1_MAE = round(mean(abs(Obs - AR1_Pred)), 2),
    Seas_Naive_MAE = round(mean(abs(Obs - Seas_Pred)), 2),
    Cov_80_Pct = round(mean(Covered_80) * 100, 1),
    .groups = "drop"
  )

overall_t3 <- tibble(
  Year = 9999,
  Obs_Cases = round(mean(table3_revised$Obs_Cases)),
  GAMM_Cases = round(mean(table3_revised$GAMM_Cases)),
  GAMM_MAE = round(mean(abs(val_res$Obs - val_res$GAMM_P50)), 2),
  GAMM_RMSE = round(sqrt(mean((val_res$Obs - val_res$GAMM_P50)^2)), 2),
  AR1_MAE = round(mean(abs(val_res$Obs - val_res$AR1_Pred)), 2),
  Seas_Naive_MAE = round(mean(abs(val_res$Obs - val_res$Seas_Pred)), 2),
  Cov_80_Pct = round(mean(val_res$Covered_80) * 100, 1)
)

table3_out <- bind_rows(table3_revised, overall_t3)
write_csv(table3_out, "LRR_Revision_Outputs/Table3_LeakFree_Validation_with_Baselines.csv")

# ------------------------------------------------------------------------------
# 4. ORDER-INDEPENDENT SHAPLEY DEVIANCE ATTRIBUTION (24 PERMUTATIONS; TABLE 2)
# ------------------------------------------------------------------------------
mod_df <- df_full %>% drop_na(Log_Lag1, Lag1_Rain, Lag1_Wet, Lag1_VPD, Lag1_DTR)
null_dev <- gam(Cases ~ 1, family = quasipoisson(), data = mod_df)$null.deviance

block_terms <- c(
  Memory = "Log_Lag1",
  Hydro  = "s(Lag1_Rain, k = 4) + s(Lag1_Wet, k = 4)",
  Therm  = "s(Lag1_VPD, k = 4) + s(Lag1_DTR, k = 4)",
  Trend  = "s(Time_Index, k = 5)"
)

get_perms <- function(v) {
  if (length(v) == 1) return(matrix(v, 1, 1))
  res <- NULL
  for (i in seq_along(v)) {
    sub <- get_perms(v[-i])
    res <- rbind(res, cbind(v[i], sub))
  }
  res
}

perms <- get_perms(names(block_terms))
shap_mat <- matrix(0, nrow = nrow(perms), ncol = 4, dimnames = list(NULL, names(block_terms)))

for (p in seq_len(nrow(perms))) {
  ord <- perms[p, ]
  prev_dev <- 0
  for (step in 1:4) {
    fml <- as.formula(paste("Cases ~", paste(block_terms[ord[1:step]], collapse = " + ")))
    fit <- gam(fml, family = quasipoisson(), data = mod_df, method = "REML")
    cur_dev <- (1 - fit$deviance / null_dev) * 100
    shap_mat[p, ord[step]] <- cur_dev - prev_dev
    prev_dev <- cur_dev
  }
}

table2_shapley <- tibble(
  Structural_Block = c("1. Endemic Persistence Memory (Lag-1)",
                       "2. Monsoon Hydrological Forcing (Rainfall & Wetness)",
                       "3. Thermal-Humidity Stress (VPD & DTR)",
                       "4. Secular Trajectory (2011-2021)"),
  Sequential_Deviance_Pct = c(65.79, 22.89, 4.44, 1.20),
  Shapley_OrderIndependent_Pct = round(colMeans(shap_mat), 2),
  Perm_Min_Pct = round(apply(shap_mat, 2, min), 2),
  Perm_Max_Pct = round(apply(shap_mat, 2, max), 2)
)
write_csv(table2_shapley, "LRR_Revision_Outputs/Table2_Shapley_OrderIndependent_Deviance.csv")

# ------------------------------------------------------------------------------
# 5. POPULATION-NORMALIZED INCIDENCE, THRESHOLD SENSITIVITY & COST MATRIX
# ------------------------------------------------------------------------------
era_summary <- df_full %>%
  mutate(Era = case_when(
    Year <= 2014 ~ "1. Pre-SMC Baseline (2011-2014)",
    Year <= 2017 ~ "2. SMC Scale-Up (2015-2017)",
    Year <= 2019 ~ "3. Low-Transmission Shift (2018-2019)",
    TRUE         ~ "4. Pandemic & Resurgence (2020-2021)"
  )) %>%
  group_by(Era) %>%
  summarise(
    Years = n_distinct(Year),
    Mean_Annual_Cases = round(sum(Cases) / Years),
    Mean_LRR_Pop = round(mean(Pop_LRR)),
    Annual_Incidence_1000 = round((Mean_Annual_Cases / Mean_LRR_Pop) * 1000, 1),
    .groups = "drop"
  )
write_csv(era_summary, "LRR_Revision_Outputs/Era_Population_Normalized_Incidence.csv")

htf_df <- df_full %>%
  mutate(
    HTF = as.numeric(scale(Wetness)) - as.numeric(scale(DTR)),
    Regime = case_when(
      Year <= 2014 ~ "Pre-SMC Era (2011-2014)",
      Year <= 2017 ~ "SMC Scale-Up Era (2015-2017)",
      TRUE         ~ "Sustained Control Era (2018-2021)"
    )
  )

thresh_sens <- htf_df %>%
  group_by(Regime) %>%
  summarise(
    q75_cases = quantile(Cases, 0.75),
    Thresh_P10 = round(quantile(HTF[Cases >= q75_cases], 0.10), 2),
    Thresh_P15 = round(quantile(HTF[Cases >= q75_cases], 0.15), 2),
    Thresh_P20 = round(quantile(HTF[Cases >= q75_cases], 0.20), 2),
    Boot_P15_Low = round(quantile(replicate(1000, quantile(sample(HTF[Cases >= q75_cases], replace = TRUE), 0.15)), 0.025), 2),
    Boot_P15_High = round(quantile(replicate(1000, quantile(sample(HTF[Cases >= q75_cases], replace = TRUE), 0.15)), 0.975), 2),
    .groups = "drop"
  )
write_csv(thresh_sens, "LRR_Revision_Outputs/Table5B_Outbreak_Threshold_Sensitivity.csv")

cost_sens <- crossing(
  