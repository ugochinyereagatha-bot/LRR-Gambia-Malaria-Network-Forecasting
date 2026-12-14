# ==============================================================================
# Reproducible Analytical Pipeline: Lower River Region (LRR), The Gambia
# Paper: Hydroclimatic Network Connectivity, Stacked-Block Variance Attribution,
#        and Probabilistic Forecasting of Malaria Dynamics (2011-2021 & 2026-2055)
# R Version: 4.5.0 | Packages: tidyverse, imputeTS, lmtest, mgcv, scales, patchwork
# ==============================================================================

library(tidyverse)
library(imputeTS)
library(lmtest)
library(mgcv)
library(scales)
library(patchwork)

dir.create("LRR_Outputs", showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. LOAD DATA & QUALITY CONTROL (KALMAN SMOOTHING + DTR/VPD ENGINEERING)
# ------------------------------------------------------------------------------
# Expected CSV columns: Year, Month, Cases, MMX, MMN, RH, RAINFALL, GWETTOP
raw_df <- read_csv("LRR_Malaria_Climate_2011_2021.csv", show_col_types = FALSE) %>%
  arrange(Year, Month) %>%
  mutate(
    Time_Index = row_number(),
    Date = as.Date(sprintf("%04d-%02d-01", Year, Month)),
    # Clean sentinel/implausible entries (-9999 or >46 C spike) prior to Kalman smoothing
    MMX = ifelse(MMX < -100 | MMX > 46, NA, MMX),
    MMN = ifelse(MMN < -100 | MMN < 5, NA, MMN),
    RH  = ifelse(RH < 0 | RH > 100, NA, RH)
  )

df <- raw_df %>%
  mutate(
    MMX = as.numeric(na_kalman(ts(MMX, frequency = 12))),
    MMN = as.numeric(na_kalman(ts(MMN, frequency = 12))),
    RH  = as.numeric(na_kalman(ts(RH, frequency = 12))),
    DTR = MMX - MMN,
    es_max = 0.6108 * exp((17.27 * MMX) / (MMX + 237.3)),
    es_min = 0.6108 * exp((17.27 * MMN) / (MMN + 237.3)),
    es_mean = (es_max + es_min) / 2,
    VPD = es_mean * (1 - RH / 100),
    Log_Cases = log(Cases + 1),
    Lag1_LogCases = lag(Log_Cases, 1),
    Lag1_Rain = lag(RAINFALL, 1),
    Lag1_Wet  = lag(GWETTOP, 1),
    Lag1_VPD  = lag(VPD, 1),
    Lag1_DTR  = lag(DTR, 1),
    Era = case_when(
      Year %in% 2011:2014 ~ "2011–2014\n(Pre-SMC Baseline)",
      Year %in% 2015:2017 ~ "2015–2017\n(SMC Scale-Up)",
      Year %in% 2018:2019 ~ "2018–2019\n(Low-Transmission Shift)",
      Year %in% 2020:2021 ~ "2020–2021\n(Pandemic & Resurgence)"
    ),
    Quarter_Block = case_when(
      Month %in% 1:3   ~ "Q1: Cold-Dry Harmattan (Jan-Mar)",
      Month %in% 4:6   ~ "Q2: Hot Pre-Monsoon Peak (Apr-Jun)",
      Month %in% 7:9   ~ "Q3: Core Monsoon Rains (Jul-Sep)",
      Month %in% 10:12 ~ "Q4: Post-Monsoon Surge (Oct-Dec)"
    )
  )

write_csv(df, "LRR_Outputs/LRR_Clean_Harmonized_Dataset_2011_2021.csv")

# ------------------------------------------------------------------------------
# 2. GAUSSIAN GRAPHICAL PARTIAL CORRELATION NETWORK & GRANGER CAUSALITY (TABLES 1A-B)
# ------------------------------------------------------------------------------
net_df <- df %>%
  select(Log_Cases, Lag1_LogCases, Lag1_Rain, Lag1_Wet, Lag1_VPD, Lag1_DTR) %>%
  drop_na()

R_mat <- cor(net_df, method = "spearman")
P_mat <- solve(R_mat)
n_obs <- nrow(net_df)
n_nodes <- ncol(net_df)

partial_mat <- -P_mat / sqrt(outer(diag(P_mat), diag(P_mat)))
diag(partial_mat) <- 1

node_names <- c("Malaria (t)", "Memory (t-1)", "Rainfall (t-1)", "Wetness (t-1)", "VPD (t-1)", "Diurnal Temp (t-1)")
dimnames(partial_mat) <- list(node_names, node_names)

edges_list <- list()
idx <- 1
for (i in 1:(n_nodes - 1)) {
  for (j in (i + 1):n_nodes) {
    r_p <- partial_mat[i, j]
    t_stat <- r_p * sqrt((n_obs - n_nodes) / (1 - r_p^2))
    p_val <- 2 * pt(-abs(t_stat), df = n_obs - n_nodes)
    if (abs(r_p) >= 0.15) {
      edges_list[[idx]] <- tibble(
        Source = node_names[i],
        Target = node_names[j],
        Partial_Rho = round(r_p, 3),
        p_value = signif(p_val, 4),
        Pathway = ifelse(r_p > 0, "Positive Coupling (+)", "Inhibitory / Drying (-)")
      )
      idx <- idx + 1
    }
  }
}
table1a <- bind_rows(edges_list)
write_csv(table1a, "LRR_Outputs/Table1A_Partial_Correlation_Edges.csv")

# Second-Order Granger Causality Tests (Table 1B)
granger_vars <- c("DTR", "VPD", "RAINFALL", "GWETTOP")
table1b <- map_dfr(granger_vars, function(v) {
  gt <- grangertest(as.formula(paste("Log_Cases ~", v)), order = 2, data = df)
  tibble(
    Driver = v,
    F_Statistic = round(gt$F[2], 3),
    p_value = signif(gt$`Pr(>F)`[2], 4)
  )
})
write_csv(table1b, "LRR_Outputs/Table1B_Granger_Causality.csv")

# Figure 1: Circular Network Plot
angles <- seq(0, 2 * pi, length.out = n_nodes + 1)[1:n_nodes]
nodes_coord <- tibble(
  Node = node_names,
  x = cos(angles),
  y = sin(angles),
  Domain = c("Epidemiological State", "Epidemiological State", "Hydrological Forcing",
             "Hydrological Forcing", "Thermal-Humidity Stress", "Thermal-Humidity Stress")
)

edges_plot <- table1a %>%
  left_join(nodes_coord, by = c("Source" = "Node")) %>%
  rename(x1 = x, y1 = y) %>%
  left_join(nodes_coord, by = c("Target" = "Node")) %>%
  rename(x2 = x, y2 = y) %>%
  mutate(xm = (x1 + x2) / 2, ym = (y1 + y2) / 2)

fig1 <- ggplot() +
  geom_segment(data = edges_plot, aes(x = x1, y = y1, xend = x2, yend = y2,
                                      color = Pathway, linewidth = abs(Partial_Rho))) +
  geom_label(data = edges_plot, aes(x = xm, y = ym, label = Partial_Rho, color = Pathway),
             size = 3.2, fontface = "bold", label.size = 0.25) +
  geom_point(data = nodes_coord, aes(x = x, y = y, fill = Domain), shape = 21, size = 18, stroke = 1.5) +
  geom_text(data = nodes_coord, aes(x = x, y = y, label = str_replace(Node, " ", "\n")),
            color = "white", fontface = "bold", size = 3) +
  scale_color_manual(values = c("Positive Coupling (+)" = "#2e7d32", "Inhibitory / Drying (-)" = "#c62828")) +
  scale_fill_manual(values = c("Epidemiological State" = "#1b365d", "Hydrological Forcing" = "#0277bd",
                               "Thermal-Humidity Stress" = "#d84315")) +
  scale_linewidth_continuous(range = c(0.8, 3.2), guide = "none") +
  coord_equal(xlim = c(-1.35, 1.35), ylim = c(-1.35, 1.35)) +
  labs(title = "Lower River Region (LRR): Hydroclimatic-Epidemiological Partial Correlation Network",
       subtitle = "Conditional Spearman network edges (|rho_partial| >= 0.15) linking lagged hydrology, thermal stress & malaria memory") +
  theme_void(base_size = 12) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))

ggsave("LRR_Outputs/Figure1_Partial_Correlation_Network.png", fig1, width = 10, height = 7.5, dpi = 300)

# ------------------------------------------------------------------------------
# 3. NESTED STACKED-BLOCK DEVIANCE ATTRIBUTION & ERA COMPOSITION (TABLE 2, FIG 2)
# ------------------------------------------------------------------------------
mod_df <- df %>% drop_na(Lag1_LogCases, Lag1_Rain, Lag1_Wet, Lag1_VPD, Lag1_DTR)

m0 <- gam(Cases ~ 1, family = quasipoisson(), data = mod_df, method = "REML")
m1 <- gam(Cases ~ Lag1_LogCases, family = quasipoisson(), data = mod_df, method = "REML")
m2 <- gam(Cases ~ Lag1_LogCases + s(Lag1_Rain, k = 4) + s(Lag1_Wet, k = 4), family = quasipoisson(), data = mod_df, method = "REML")
m3 <- gam(Cases ~ Lag1_LogCases + s(Lag1_Rain, k = 4) + s(Lag1_Wet, k = 4) + s(Lag1_VPD, k = 4) + s(Lag1_DTR, k = 4), family = quasipoisson(), data = mod_df, method = "REML")
m4 <- gam(Cases ~ Lag1_LogCases + s(Lag1_Rain, k = 4) + s(Lag1_Wet, k = 4) + s(Lag1_VPD, k = 4) + s(Lag1_DTR, k = 4) + s(Time_Index, k = 5), family = quasipoisson(), data = mod_df, method = "REML")

dev_null <- deviance(m0)
cum_dev <- c(
  (1 - deviance(m1) / dev_null) * 100,
  (1 - deviance(m2) / dev_null) * 100,
  (1 - deviance(m3) / dev_null) * 100,
  (1 - deviance(m4) / dev_null) * 100,
  100.0
)
inc_dev <- c(cum_dev[1], diff(cum_dev))

table2 <- tibble(
  Block = c("1. Endemic Persistence Memory (Lag-1)",
            "2. Monsoon Hydrological Forcing (Rainfall & Wetness)",
            "3. Thermal-Humidity Stress (VPD & DTR)",
            "4. Secular Intervention Trajectory (2011-2021)",
            "5. Unexplained Stochastic Residual"),
  Incremental_Deviance_Pct = round(inc_dev, 2),
  Cumulative_Deviance_Pct  = round(cum_dev, 2)
)
write_csv(table2, "LRR_Outputs/Table2_Stacked_Block_Deviance.csv")

# Figure 2: Stacked Quarterly Burden Across Control Eras
era_summary <- df %>%
  group_by(Era, Quarter_Block) %>%
  summarise(Total_Cases = sum(Cases), .groups = "drop") %>%
  group_by(Era) %>%
  mutate(Pct = (Total_Cases / sum(Total_Cases)) * 100)

fig2 <- ggplot(era_summary, aes(x = Era, y = Total_Cases, fill = Quarter_Block)) +
  geom_col(color = "black", width = 0.58) +
  geom_text(aes(label = ifelse(Pct >= 6, sprintf("%.1f%%", Pct), "")),
            position = position_stack(vjust = 0.5), color = "white", fontface = "bold", size = 3.5) +
  scale_fill_manual(values = c("#3b6998", "#f4a261", "#52b788", "#d62828"), name = "Seasonal Block") +
  scale_y_continuous(labels = comma) +
  labs(title = "Lower River Region (LRR): Stacked-Block Epidemiological Burden Across Control Eras",
       x = "Epidemiological Era", y = "Cumulative Confirmed Malaria Cases") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"))

ggsave("LRR_Outputs/Figure2_Stacked_Era_Burden.png", fig2, width = 10.5, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# 4. LEAK-FREE ROLLING-ORIGIN PROBABILISTIC FORECASTING (2017-2021; TABLE 3, FIG 3)
# ------------------------------------------------------------------------------
set.seed(2026)
forecast_results <- list()

for (t_idx in 73:nrow(df)) {
  train_sub <- df[2:(t_idx - 1), ]
  test_row  <- df[t_idx, ]
  
  fit_gamm <- gam(
    Cases ~ Lag1_LogCases + s(Month, bs = "cc", k = 6) +
      s(Lag1_Rain, k = 4) + s(Lag1_Wet, k = 4) + s(Lag1_VPD, k = 4),
    