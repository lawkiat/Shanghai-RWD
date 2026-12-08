# Description ----
# Data preprocessing
# TREIV-PKPD model: simulate viral load and estimate antiviral efficacy
#
# Outputs:
#   Table 1             Characteristics of the SARS-CoV2 patients in the real world data from Shanghai, China
#   Table 2             Population parameter values for the viral dynamics model (M4)
#   Table 3             Population parameter values for the PK/PD model (M4)
#   Figure 2            Longitudinal comparison of SARS-CoV-2 viral load trajectories between treatment and control groups
#   Figure 3A/3B/3C/3D  efficacy and net response by host factor
#   Figure 4A/4B/4C     population viral-load / plasma-drug trajectories
#   S-Fig 2             individual parameter distributions
#   S-Fig 3             age x vaccination x efficacy scatter
#   S-Fig 4/5           individual model fits vs observed viral load
#   Paxlovid_longVL_detection.csv   individual longitudinal viral load
#   ind_metrics.csv     individual efficacy + treated-vs-untreated metrics
#   individual_fits.csv individual best-fit trajectories + 95% CI + observed VL
# Group-level result tables (population efficacy by group) print to console.
#
#
# Host-factor associations with viral clearance and treatment efficacy
#
# PRIMARY     : covariate effects estimated within the population model (SAEM) -
#               delta ~ age + vaccination, EC50 ~ vaccination. A post-hoc
#               regression of EBEs on the same covariates is partly circular
#               (age/vaccination are already in each EBE's prior); the SAEM
#               coefficient is a direct estimate.
# SENSITIVITY : two-step multivariable regression on EBEs - the previous primary
#               analysis, and the only test available for sex/comorbidity, which
#               are not covariates in the SAEM model.

# Import libraries and setup path ----
library(dplyr)
library(ggplot2)
library(purrr)
library(MatchIt)
library(cobalt)
library(tableone)
library(randomForest)
library(gtsummary)
library(gt)
library(ggpubr)
library(rstatix)
library(tableone)
library(deSolve)
library(emmeans)
library(ggtext)
library(purrr)
library(doParallel)
library(foreach)
library(data.table)
library(rstatix)
library(tidymodels)
library(betareg)

rm(list = ls())
setwd("D:/class/Ejima Lab/OneDrive - Nanyang Technological University/Keisuke Ejima (Asst Prof)'s files - Ejima lab/Projects/13. Fudan - Viral load Treatment (YY+S)")
#setwd("C:/Users/lawbo/Desktop/NTU_Onedrive/Nanyang Technological University/Keisuke Ejima (Asst Prof) - Projects/13. Fudan - Viral load Treatment (YY+S)")
path <- getwd()
path2 <- "D:/class/Self Project/Covid-19/China_VL/update_112526"
#path2 <- "C:/Users/lawbo/Desktop/Projects/China_VL/update_112526"
#Sys.setenv(CHROMOTE_CHROME = "C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe")

# Set project_root to the local checkout. Data/ and Code_clean/ sit under it.
monolix_root <- paste0(path, "/Monolix/update_112626")
monolix_dir  <- file.path(monolix_root, "M4_t1")
monolix_dir2 <- file.path(path2, "M4_t1")

# Use when setting path from OneDrive
#pop_file    <- file.path(monolix_dir, "populationParameters.txt")
#ebe_file    <- file.path(monolix_dir, "IndividualParameters", "estimatedIndividualParameters.txt")
#ebe_sim_file    <- file.path(monolix_dir, "IndividualParameters", "simulatedIndividualParameters.txt")

# Use when setting path from local PC (To encounter issue of file path too long)
pop_file        <- file.path(monolix_dir2, "populationParameters.txt")
ebe_file        <- file.path(monolix_dir2, "IndividualParameters", "estimatedIndividualParameters.txt")
ebe_sim_file    <- file.path(monolix_dir2, "IndividualParameters", "simulatedIndividualParameters.txt")

raw_vl_file <- file.path(path, "Data", "latest_112526", "Paxlovid_match_rpart_treated7day.csv")
out_dir     <- file.path(path, "Data", "latest_112526")
fig_dir     <- file.path(path, "Figures", "latest_112526")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Define functions to be used in the following part ----
# Function for showing the exclusion table
update_exclusion_table <- function(Group, step_description, initial_count, remaining_count) {
  excluded <- initial_count - remaining_count
  exclusion_table <<- rbind(exclusion_table, data.frame(
    Group = Group,
    Step = step_description,
    Excluded = excluded,
    Remaining = remaining_count
  ))
}

# Function to retrieve population parameters
get_par <- function(name) {
  v <- pop$value[pop$parameter == name]
  if (length(v) != 1) stop("Parameter '", name, "' not found in ", pop_file)
  as.numeric(v)
}

# Function to retreive population standard deviation for each parameters
get_omega <- function(name) {
  v <- pop$value[pop$parameter == name]
  if (length(v) == 0) return(0)   # no random effect estimated for this parameter
  as.numeric(v)
}

# Function to retrieve
get_est <- function(name) as.numeric(pop$value[pop$parameter == name])
get_se  <- function(name) as.numeric(pop$se_sa[pop$parameter == name])

# Typical delta / EC50 for a covariate group (age_65, vac_2plus are 0/1 flags).
# The reference group (both 0) reproduces delta_pop / EC50_pop exactly.
# unname() strips names that would otherwise propagate into the ODE output.
group_delta <- function(age_65 = 0, vac_2plus = 0) {
  unname(delta_pop * exp(beta_delta_age65 * age_65 + beta_delta_vac2 * vac_2plus))
}

group_EC50 <- function(vac_2plus = 0) {
  unname(EC50_pop * exp(beta_EC50_vac2 * vac_2plus))
}

# Sample population parameters (for the 95%/50% CI bands)
sample_population_pars <- function(n, age_65 = 0, vac_2plus = 0) {
  logit     <- function(p) log(p / (20 - p))
  inv_logit <- function(x) 20 * exp(x) / (1 + exp(x))   # tau is bounded 0-20 d
  
  data.frame(
    beta  = 10^rnorm(n, log10(beta_pop), get_omega("omega_log10beta")),
    pi    = 10^rnorm(n, log10(pi_pop),   get_omega("omega_log10pi")),
    phi   = 10^rnorm(n, log10(phi_pop),  get_omega("omega_log10phi")),
    rho   = 10^rnorm(n, log10(rho_pop),  get_omega("omega_log10rho")),
    delta = exp(rnorm(n, log(group_delta(age_65, vac_2plus)), get_omega("omega_delta"))),
    tau   = inv_logit(rnorm(n, logit(tau_pop), get_omega("omega_tau"))),
    EC50  = exp(rnorm(n, log(group_EC50(vac_2plus)), get_omega("omega_IC50")))
  )
}

# eps is a hard 0/1 switch at treatment start/end. Integrating before, during
# and after treatment as three separate ode() calls (eps constant within each)
# and chaining the state across boundaries avoids solver overshoot at the switch.
state_vars <- c("S", "R", "IE", "IP", "V", "A_G", "A_P", "A_L")

make_derivs <- function(beta, pi, phi, rho, delta, on, EC50) {
  function(t, y, parms) {
    with(as.list(y), {
      C_uM <- A_P * (1e6 / (Vol * MolMass))                  # plasma drug concentration
      eps  <- if (on) E_max * C_uM^hill_n / (EC50^hill_n + C_uM^hill_n) else 0
      
      dA_G <- -K_a * A_G
      dA_P <-  K_a * A_G + K_LP * A_L - (K_CL + K_PL) * A_P
      dA_L <-  K_PL * A_P - K_LP * A_L
      
      # S susceptible ("T" in the paper), R refractory, IE eclipse phase,
      # IP productively infected, V free virus
      dS  <- -beta * S * V - phi * IP * S + rho * R
      dR  <-  phi * IP * S - rho * R
      dIE <-  beta * S * V - k_eclipse * IE
      dIP <-  k_eclipse * IE - delta * IP
      dV  <- (1 - eps) * pi * IP - gamma * V
      
      list(c(dS, dR, dIE, dIP, dV, dA_G, dA_P, dA_L), eps = eps, C_uM = C_uM)
    })
  }
}

simulate_viral_load <- function(beta, pi, phi, rho, delta, tau, EC50,
                                t_treat = NA, treated = 0) {
  
  treated   <- as.numeric(treated)
  rec       <- if (treated == 1) round(t_treat + tau, 1) else Inf   # treatment start since infection
  treat_end <- rec + treat_days
  
  run_phase <- function(t_from, t_to, y_start, on, dose_events = NULL) {
    t_grid <- times[times >= t_from & times <= t_to]
    
    if (length(t_grid) < 2) {
      # Zero-width phase (a sampled tau rounds rec to exactly t_from): ode()
      # needs >= 2 time points, so report the starting state instead.
      C_uM <- unname(y_start["A_P"]) * (1e6 / (Vol * MolMass))
      eps  <- if (on) E_max * C_uM^hill_n / (EC50^hill_n + C_uM^hill_n) else 0
      return(data.frame(time = t_from, t(y_start), eps = eps, C_uM = C_uM))
    }
    
    derivs <- make_derivs(beta, pi, phi, rho, delta, on, EC50)
    as.data.frame(ode(y = y_start, times = t_grid, func = derivs, parms = NULL,
                      events = dose_events, method = "lsoda"))
  }
  
  y0 <- c(S = S0, R = 0, IE = 0, IP = 0, V = V0, A_G = 0, A_P = 0, A_L = 0)
  
  if (treated == 0 || !is.finite(rec) || rec >= Tmax) {
    out <- run_phase(Tmin, Tmax, y0, on = FALSE)
    
  } else {
    pre   <- run_phase(Tmin, rec, y0, on = FALSE)
    y_rec <- unlist(pre[nrow(pre), state_vars])
    
    dose_times  <- seq(rec, rec + treat_days - dose_interval, by = dose_interval)  # 10 doses
    dose_times  <- dose_times[dose_times <= min(treat_end, Tmax)]
    dose_events <- list(data = data.frame(var = "A_G", time = dose_times,
                                          value = dose_mg, method = "add"))
    
    on_treat <- run_phase(rec, treat_end, y_rec, on = TRUE, dose_events = dose_events)
    
    if (treat_end >= Tmax) {
      out <- rbind(pre, on_treat[-1, ])
    } else {
      y_end <- unlist(on_treat[nrow(on_treat), state_vars])
      post  <- run_phase(treat_end, Tmax, y_end, on = FALSE)
      out   <- rbind(pre, on_treat[-1, ], post[-1, ])
    }
  }
  
  data.frame(time = out$time, V_log10 = log10(pmax(out$V, 10^-10)),
             eps = out$eps, C_uM = out$C_uM, A_P = out$A_P)
}

# Average drug efficacy over the 5-day treatment window.
compute_eps_ave <- function(sim, t_start) {
  w <- sim[sim$time >= t_start & sim$time <= t_start + treat_days, ]
  if (nrow(w) < 2) return(NA_real_)
  sum(diff(w$time) * (head(w$eps, -1) + tail(w$eps, -1)) / 2) / treat_days
}

# Shedding duration and AUC above the assay detection limit.
shedding_duration <- function(sim) {
  above <- sim$V_log10 > LOD
  if (!any(above)) return(0)
  i0 <- which(above)[1]
  below_after <- which(!above & seq_along(above) > i0)
  if (!length(below_after)) return(Tmax)   # still shedding at end of window
  sim$time[below_after[1]] - sim$time[i0]
}

auc_above_lod <- function(sim) {
  y <- pmax(sim$V_log10 - LOD, 0)
  sum(diff(sim$time) * (head(y, -1) + tail(y, -1)) / 2)
}

# Shared plot theme
theme_vd <- function(base = 14) {
  theme_minimal(base_size = base) +
    theme(axis.text        = element_text(colour = "black"),
          axis.ticks       = element_line(colour = "black"),
          axis.line        = element_line(colour = "black"),
          panel.grid       = element_blank(),
          panel.background = element_blank(),
          strip.text       = element_text(size = base),
          strip.background = element_rect(fill = "grey85", colour = NA),
          legend.position  = "bottom",
          plot.margin      = ggplot2::margin(.5, .5, .5, .5, "cm"))
}

# Function to plot the boxplot in Figure 3
group_panel <- function(data, xvar, yvar, xlab, ylab, model_rhs) {
  m   <- lm(reformulate(model_rhs, response = yvar), data = data)
  emm <- as.data.frame(emmeans(m, specs = xvar))
  names(emm)[1] <- "x"
  d <- data %>% mutate(x = .data[[xvar]], y = .data[[yvar]])
  
  ggplot(d, aes(x, y)) +
    geom_boxplot(outlier.shape = NA, fill = "grey90", colour = "grey40") +
    geom_jitter(width = .1, alpha = .25, colour = "darkred") +
    geom_line(data = emm, aes(x, emmean, group = 1), colour = "blue",
              linetype = "dashed", linewidth = .7) +
    geom_errorbar(data = emm, aes(x, y = emmean, ymin = lower.CL, ymax = upper.CL),
                  width = .3, colour = "blue", linewidth = 1) +
    geom_point(data = emm, aes(x, emmean), colour = "blue", size = 3) +
    labs(x = xlab, y = ylab) +
    theme_vd()
}

group_panel_SAEM <- function(data, xvar, yvar, xlab, ylab) {
  data <- data %>%
    mutate(y_variable = if (yvar == "delta" | yvar == "IC50") {log(.data[[yvar]])} else {.data[[yvar]]})
  ggplot(data, aes(x = factor(.data[[xvar]]), y = y_variable)) +
    geom_boxplot(outlier.shape = NA, fill = "grey90", colour = "grey40") +
    geom_jitter(width = .1, alpha = .25, colour = "darkred") +
    stat_summary(aes(group = 1), fun = median, geom = "line", colour = "blue", linewidth = 0.7) +
    stat_summary(fun.data = function(x) {data.frame(y = median(x, na.rm = TRUE),
                                         ymin = quantile(x, 0.25, na.rm = TRUE),
                                         ymax = quantile(x, 0.75, na.rm = TRUE))},
                  geom = "errorbar", width = 0.3, colour = "blue", linewidth = 1) +
    stat_summary(fun = median, geom = "point", colour = "blue", size = 2) +
    labs(x = xlab, y = ylab) +
    theme_vd()
}

# Function save boxplot for each panel in Figure 3
save_panel <- function(plot, name, w = 5, h = 4.5) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), plot, width = w, height = h)
}

# Panel letters are set apart in bold via ggtext::element_markdown(), since
# plain strip.text cannot mix font weights within one label.
panel_letter <- function(letter, text) {
  sprintf("<span style='font-size:15pt; font-weight:bold;'>%s.</span> %s", letter, text)
}

plot_panels <- function(d, file, per_page = 120) {
    ids <- unique(d$id)
    pdf(file, 16, 16)
    for (s in seq(1, length(ids), per_page)) {
      chunk <- filter(d, id %in% ids[s:min(s + per_page - 1, length(ids))])
      print(
        ggplot(chunk, aes(time)) +
          geom_ribbon(aes(ymin = Min95, ymax = Max95, fill = "95% CI"), alpha = .7) +
          geom_line(aes(y = fit, colour = "Best fit"), linewidth = .3) +
          geom_hline(aes(yintercept = LOD, colour = "Detection limit"),
                     linetype = "dotted", linewidth = .6) +
          geom_point(aes(y = VL, colour = "Observed"), shape = 16, size = 1) +
          { if (all(!is.na(chunk$t_treat_since_inf)))
            geom_vline(aes(xintercept = t_treat_since_inf, colour = "Treatment start"),
                       linetype = "dotted", linewidth = .5) } +
          facet_wrap(~ id, ncol = 12) +
          scale_fill_manual(values = c("95% CI" = "pink")) +
          scale_colour_manual(values = c("Best fit" = "red", "Observed" = "blue",
                                         "Treatment start" = "green",
                                         "Detection limit" = "grey")) +
          labs(x = "Days after infection", y = expression(log[10]~"viral load"),
               colour = NULL, fill = NULL) +
          coord_cartesian(xlim = c(0, 30), ylim = c(-1.9, 10), expand = FALSE) +
          theme_vd(9)
      )
    }
    dev.off()
    }

# Function for retrieving the shrinkage of each parameters
shrinkage_of <- function(label, eta_i, omega, subset = rep(TRUE, length(eta_i))) {
  eta <- eta_i[subset]
  data.frame(parameter = label, n_informative = sum(subset), omega = omega,
             sd_eta = sd(eta, na.rm = TRUE),
             shrinkage_pct = round(100 * (1 - sd(eta, na.rm = TRUE) / omega), 1))
}

# Function for univariate regression analysis (Linear regression; not logistic regression)
regression_func <- function(data, outcome, regressor){
  f <- as.formula(paste(outcome, "~", regressor))
  m <- betareg(f, data = data)
  s <- summary(m)
  ci <- confint(m)
  
  coef_mean <- s$coefficients$mean
  ci <- confint(m)
  ci <- ci[rownames(coef_mean), , drop = FALSE]
  
  data.frame(outcome = outcome, term = rownames(coef_mean), estimate = coef_mean[, 1], exp_estimate = exp(coef_mean[, 1]),
             se = coef_mean[, 2], lo = ci[, 1], hi = ci[, 2], exp_lo = exp(ci[, 1]), exp_hi = exp(ci[, 2]), p_value = coef_mean[, 4], row.names = NULL) %>%
    filter(term != "(Intercept)")
}

# Data preprocessing ----
## Settings ----
DL <- log10(10^1.31) # detection limit
### Time grid
Tmin      <- 0
Tmax      <- 40
step_size <- 0.1
times     <- round(seq(Tmin, Tmax, step_size), 1)

### Fixed viral-dynamics constants
S0        <- 1e7    # initial susceptible cells
V0        <- 1      # initial viral load, RNA copies/mL (below assay LOD)
k_eclipse <- 4      # 1 / eclipse-phase length (0.25 d)
gamma     <- 15     # free virion clearance rate, /d
LOD       <- 1.31   # assay detection limit, log10 copies/mL

### Fixed PK/PD constants (Esmaeili 2024)
E_max         <- 0.999
K_a           <- 9.98
K_PL          <- 1.58
K_LP          <- 1.22
K_CL          <- 4.96
Vol           <- 41743
MolMass       <- 499.5
hill_n        <- 3.16
dose_mg       <- 300
dose_interval <- 0.5   # days between doses (q12h)
treat_days    <- 5     # nirmatrelvir-ritonavir course length

## Load in data into environment ----
## Preprocess data to be fitted into Monolix ----
# Read the original data into environment
load(file.path(path, "Data", "Original", "combine_df.RData"))
combine_df_factor <- combine_df %>%
  mutate(across(where(is.character), as.factor))
summary(combine_df_factor)

# Read the dataframe with the symptomatic information prior of hospitalization into environment
raw_symp_pre_df <- read.csv(file.path(path, "Data", "Original", "symptom_pre_hosp.csv")) 
summary(raw_symp_pre_df)
symp_pre_df <- raw_symp_pre_df %>%
  select(., hosp_id,matches("(date$|date1$|date2$|date3$)")) %>%
  mutate(pre_date = pmap_dbl(select(., 2:50), function(...) {
    vals <- c(...)
    if (all(is.na(vals))) {
      return(NA_real_)
    } else if (all(vals == 0, na.rm = TRUE)) {
      return(0)
    } else {
      # Return minimum non-zero, non-NA value
      min_val <- suppressWarnings(min(vals[vals != 0 & !is.na(vals)], na.rm = TRUE))
      return(min_val)
    }
  })) %>%
  mutate(hosp_id = as.character(hosp_id),
         pre_date = as.Date(pre_date, origin = "1899-12-30")) %>%
  select(c(hosp_id,pre_date))

# Read the dataframe with the symptomatic & monitoring information post hospitalization into environment
raw_symp_post_df <- read.csv(file.path(path, "Data", "Original", "symptom_post_hosp.csv"))
symp_post_df <- raw_symp_post_df%>%
  group_by(hosp_id) %>%
  arrange(symp_seq, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup %>%
  mutate(hosp_id = as.character(hosp_id),
         post_date = as.Date(symp_date)) %>%
  select(c(hosp_id,post_date))

# Merge the original dataframe, symptomatic information prior of hospitalization
# and symptomatic & monitoring information post hosputalization into single dataframe.
combine_df_clean <- combine_df %>%
  full_join(symp_pre_df, by = "hosp_id") %>%
  full_join(symp_post_df, by = "hosp_id") %>%
  mutate(age_cat = case_when(
    age < 65 ~ "18-64",
    #age >= 65 & age < 80 ~ "65-79",
    age >= 65 ~ ">=65"),
    age_cat = factor(age_cat, levels = c("18-64",">=65")),
    #age_cat = factor(age_cat, levels = c("18-59","60-79",">=80")),
    vaccination = case_when(
      vax_doses == 0 | vax_doses == 1 ~ "Notfull",
      vax_doses == 2 ~ "Full",
      vax_doses == 3 ~ "Booster"),
    vaccination = factor(vaccination, levels = c("Notfull","Full","Booster")),
    Severity = factor(Severity, levels = c("Mild","Severe","Critical","Death")),
    comorbidity_sum = coalesce((mh_hyp*1) + 
                           (mh_dm*1) +
                           (mh_cvd*1) +
                           (mh_haemato*1) + # include malignancy? Lymphoma*2/Leukemia*2
                           (mh_kidney*1) + # 1 = kidney disease
                           (mh_neurolo*1) + # some are the same as cvd
                           (mh_pulmonary*1) +
                           (mh_malignancy*1) +
                           (mh_liver*1) + # need to exclude severe liver disease based on text
                           (mh_rheumatolo*1) +  
                           (mh_HIV*1), 0),
    comorbidity_cat = case_when(
      comorbidity_sum == 0 ~ "0",
      #comorbidity_sum == 1 ~ "1",
      #comorbidity_sum == 2 ~ "2",
      comorbidity_sum >= 1 ~ ">=1"),
    comorbidity_cat = factor(comorbidity_cat, levels = c("0",">=1")),
    t_hosp = as.numeric(difftime(hosp_adm_date, epi_screen_date, units = "days")),
    t_treat = as.numeric(difftime(med_antiviral_date, epi_screen_date, units = "days")),
    t_treat = if_else(is.na(t_treat), 50, t_treat),
    T_treat = t_treat,
    Antiviral = if_else(med_antiviral_whe == 0 | is.na(med_antiviral_whe), 0, med_antiviral_whe),
    antiviral = Antiviral,
    Group = as.factor(ifelse(med_antiviral_whe==0 | is.na(med_antiviral_whe),"Control", "Treatment")),
    ref_date = if_else(med_antiviral_whe == 0 | is.na(med_antiviral_whe),
                       as.Date(epi_screen_date) + 4,
                       med_antiviral_date),
    ref_severity = case_when(
      (pgs_oxy == 0) | (pgs_oxy_date - ref_date > 0) ~ "Mild",
      (pgs_oxy == 1 & (pgs_oxy_date - ref_date <= 0)) & (pgs_cri == 0 | (pgs_cri == 1 & (pgs_cri_date - ref_date > 0))) ~ "Severe",
      (pgs_cri == 1 & (pgs_cri_date - ref_date <= 0)) & (pgs_death == 0 | (pgs_death == 1 & (pgs_death_date - ref_date < 0))) ~ "Critical",
      TRUE ~ "Death"),
    PCR_date = as.POSIXct(PCR_date, origin = "1970-01-01", tz = "UTC"),
    PCR_N_.Ct = pmin(PCR_N_.Ct, 40),
    VL = -0.32*as.numeric(PCR_N_.Ct)+14.11,
    censor = if_else(PCR_N_.Ct == 40, 1, 0),
    Day_since_detection = as.numeric(difftime(PCR_date, epi_screen_date, units = "days")),
    real_symp_date = if_else(pre_date == as.Date("1899-12-30"), post_date, pmin(pre_date, post_date, na.rm = TRUE)),
    Day_since_symptom = as.numeric(difftime(PCR_date, real_symp_date, units = "days"))) %>%
  group_by(hosp_id) %>%
  mutate(init_VL = first(VL[order(Day_since_detection)]),
         init_posit_VL = first(VL[VL > DL & order(Day_since_detection)]),
         ref_VL = first(VL[PCR_date >= ref_date])) %>%
  #filter(t_treat == 50 | sum(Day_since_detection >= t_treat) >= 3) %>%
  ungroup() %>%
  group_by(hosp_id, PCR_date) %>%
      mutate(
        Day_since_detection = case_when(
          n() == 2 & PCR_seq == max(PCR_seq) ~ Day_since_detection + 0.5,# For 2 replicates
          n() == 3 & PCR_seq == median(PCR_seq) ~ Day_since_detection + 0.3, # For 3 replicates
          n() == 3 & PCR_seq == max(PCR_seq) ~ Day_since_detection + 0.7,  # For 3 replicates
          TRUE ~ Day_since_detection),
        Day_since_symptom = case_when(
          n() == 2 & PCR_seq == max(PCR_seq) ~ Day_since_symptom + 0.5,# For 2 replicates
          n() == 3 & PCR_seq == median(PCR_seq) ~ Day_since_symptom + 0.3, # For 3 replicates
          n() == 3 & PCR_seq == max(PCR_seq) ~ Day_since_symptom + 0.7,  # For 3 replicates
          TRUE ~ Day_since_symptom)) %>%
      ungroup() %>%
      filter(!is.na(VL),
             !(mh_kidney %in% c(2,3)) & !(mh_liver == 1),
             !(is.na(epi_screen_date) |
                 (pgs_oxy == 1 & is.na(pgs_oxy_date)) |
                 (pgs_cri == 1 & is.na(pgs_cri_date))),
             (t_treat == 50 | t_treat <= 7),
             #(t_hosp <= 3),
             ref_severity == "Mild") %>%
  mutate(vac_cat = case_when(
    vaccination == "Notfull" ~ "<2 doses",
    vaccination == "Full" ~ ">=2 doses",
    vaccination == "Booster" ~ ">=2 doses"
  )) %>%
  select(c(hosp_id,age,age_cat,sex,vax_doses,vaccination,vac_cat,comorbidity_sum,comorbidity_cat,Severity,
           epi_screen_date,hosp_adm_date,Antiviral,antiviral,med_antiviral_date,ref_date,Group,t_hosp,t_treat,T_treat,
           init_VL,init_posit_VL,ref_VL,PCR_date,VL,censor,Day_since_detection,Day_since_symptom))

# Write the merged and cleaned dataframe into csv file
write.csv(combine_df_clean, file.path(out_dir, "Paxlovid_longVL_detection.csv"))

# Keep only the first row for each individual from the merged and cleaned dataframe
uniqueID_df <- combine_df_clean %>%
  group_by(hosp_id) %>%
  slice(1) %>% 
  ungroup() %>%
  mutate(age_cat = factor(age_cat, levels = c("18-64",">=65")),
         sex = factor(sex, levels = c("Female","Male")),
         vac_cat = factor(vac_cat, levels = c("<2 doses",">=2 doses")))

## Generate exclusion table ----
df <- combine_df %>%
  group_by(hosp_id) %>% slice(1) %>% ungroup() %>%
  mutate(Group = as.character(ifelse(med_antiviral_whe==0 | is.na(med_antiviral_whe),"Control","Treatment")),
         t_treat = as.numeric(difftime(med_antiviral_date, epi_screen_date, units = "days")))

# Create an exclusion table
exclusion_table <- data.frame(
  Treatment = character(),
  Step = character(),
  Excluded = integer(),
  Remaining = integer(),
  stringsAsFactors = FALSE
)

# Apply filtering to each treatment group
df_split <- split(df, df$Group)

for (Group in names(df_split)) {
  df <- df_split[[Group]]
  initial_count <- nrow(df)
  
  # Step 1: Exclude severe kindey and liver disease
  df <- df %>% filter(!(mh_kidney %in% c(2,3)) & !(mh_liver == 1))
  update_exclusion_table(Group, "kidney and liver disease", initial_count, nrow(df))
  
  # Step 2: Exclude Age < 18 years old
  df <- df %>% filter(!(is.na(epi_screen_date) | 
                        (pgs_oxy == 1 & is.na(pgs_oxy_date)) | 
                        (pgs_cri == 1 & is.na(pgs_cri_date)))) 
  update_exclusion_table(Group, "with detection or progression date", initial_count, nrow(df))
  
  # Step 3: Exclude without any risk factor
  df <- df %>% filter(is.na(t_treat) | t_treat<=7) 
  update_exclusion_table(Group, "treated within 7 days", initial_count, nrow(df))
  
  # Update the dataframe split
  df_split[[Group]] <- df
}

# View exclusion table
print(exclusion_table)

write.csv(exclusion_table, file = file.path(out_dir, "exclusion_table_part2.csv"))

##### Propensity score matching ----
#before matching table
uniqueID_df |> 
  select(age_cat,sex,comorbidity_cat,vac_cat,Antiviral,init_VL) |>
  tbl_summary(by = Antiviral,
              #label = list(age_cat = "Age",
              #             score_index = "Charlson Comorbidity Index score"),
              statistic = list(all_continuous() ~ "{mean} ({sd})")) |>
              #type = list(score_index ~ "continuous"))
  as_gt() |>
  gtsave(filename = "2posit_severe_after.png",
         path = file.path(fig_dir))

#matching
set.seed(123)
out <- matchit(Antiviral~age_cat+sex+vac_cat+comorbidity_cat+init_VL,
               data = uniqueID_df,
               #distance = 'logit',
               #distance = 'rpart',#classification and regression tree
               #distance.options = list(control = list(minsplit = 30, maxdepth = 25, cp = 0.001, xval = 10, minbucket = 10, maxcompete = 2)),
               #distance = 'glm',
               #distance = 'cbps',
               distance = 'gbm',
               distance.options = list(n.trees = 5000, interaction.depth = 3, shrinkage = 0.01, n.minobsinnode = 10, bag.fraction = 0.8),
               #distance = 'gam',
               #distance = 'bart',
               #distance = 'randomforest',
               #distance = 'nnet',
               #distance.options=list(size=10,decay=0.001,maxit=10000,MaxNWts=10000,trace=TRUE),
               #distance = 'euclidean',
               #distance = 'scaled_euclidean',
               #distance = 'mahalanobis',
               #distance = 'robust_mahalanobis',
               #method = "optimal",
               #method = "exact",
               #method = "cem",
               #method = "full",
               #method = "genetic",
               #method = "subclass",
               #method = "cardinality",
               #method = "quick",
               method = "nearest",
               #caliper = 0.1,
               #replace = TRUE,
               ratio = 1
)

out$model

mdata <- match.data(out)

match_df <- combine_df_clean %>%
  filter(hosp_id %in% mdata$hosp_id)

match_uniqueID_df <- match_df %>% 
  group_by(hosp_id) %>%
  arrange(Day_since_detection) %>%
  slice(1) %>% 
  mutate(Severity = factor(Severity, levels = c("Mild","Severe","Critical","Death")))%>%
  ungroup()

match_uniqueID_df |> 
  select(age_cat,sex,comorbidity_cat,vac_cat,Antiviral,init_VL) |>
  tbl_summary(by = Antiviral,
              statistic = list(all_continuous() ~ "{mean} ({sd})")) |>
  as_gt() |>
  gtsave(filename = "demo_after_match.png",
         path = file.path(fig_dir))   

write.csv(match_df, file = file.path(out_dir, "Paxlovid_match_rpart_treated7day.csv"))

#table for standardized mean difference
bal.tab(out, m.threshold = 0.1, un = TRUE, binary = 'std')


# Table1: Compute SMD value ----
vars <- c("age_cat", "sex", "vac_cat", "comorbidity_cat", "init_VL")
head_match_df <- match_df %>%
  group_by(hosp_id) %>%
  slice_head(n = 1) %>%
  ungroup()

tab <- CreateTableOne(vars = vars, strata = "Group", data = head_match_df, test = FALSE)
#print(tab, smd = TRUE)

tab_df <- print(tab, smd = TRUE, printToggle = FALSE, noSpaces = TRUE)

# Convert to data frame
tab1 <- data.frame(Variable = rownames(tab_df), tab_df, row.names = NULL, check.names = FALSE)

# Save as CSV
write.csv(tab1, file = file.path(out_dir, "TableOne_SMD.csv"), row.names = FALSE)


# Supplementary table 1 ----
# Retrieve IDs from the matched dataframe
id_match_df <- unique(match_df$hosp_id)

combine_df_filter <- combine_df %>%
  select(c(hosp_id, bmi, mh_hyp, mh_dm, mh_cvd, mh_haemato, mh_kidney, mh_neurolo,
           mh_pulmonary, mh_malignancy, mh_liver, mh_rheumatolo, mh_HIV,
           vax_type1, vax_type2, vax_type3)) %>%
  filter(hosp_id %in% id_match_df) %>%
  group_by(hosp_id) %>%
  slice_head(n = 1) %>%
  ungroup()

st1_df <- head_match_df %>%
  left_join(combine_df_filter, by = "hosp_id")

st1_tab <- tbl_summary(st1_df, include = c(age, t_hosp, bmi, mh_hyp, mh_dm, mh_cvd, mh_haemato, mh_kidney, mh_neurolo,
                                           mh_pulmonary, mh_malignancy, mh_rheumatolo, mh_HIV, mh_liver,
                                           vax_type1, vax_type2, vax_type3, vac_cat, t_treat),
                       by = Group, type = list(c(age, t_hosp, bmi, t_treat) ~ "continuous",
                                               c(vac_cat, starts_with("mh_"), starts_with("vax_type")) ~ "categorical"),
                       statistic = list(c(age, t_hosp, bmi, t_treat) ~ "{median} ({p25}, {p75})"),
                       label = list(age = "Age, years", t_hosp = "Detection to admission, days", bmi = "BMI, kg/m^2", mh_hyp = "Hypertension",
                                   mh_dm = "Diabetes", mh_cvd = "Cardiovascular disease", mh_haemato = "Hematologic disorder", mh_kidney = "Kidney disease",
                                   mh_neurolo = "Neurological condition", mh_pulmonary = "Pulmonary disease", mh_malignancy = "Malignancy", mh_rheumatolo = "Rheumatologic disease",
                                   mh_HIV = "HIV infection", mh_liver = "Liver disease",
                                   vax_type1 = "Vaccination type (First dose)", vax_type2 = "Vaccination type (Second dose)", vax_type3 = "Vaccination type (Third dose)",
                                   t_treat = "Detection to treatment, days")) |>
                       add_overall(last = FALSE, col_label = "Overall \nN = {N}")

st1_tbl <- as_gt(st1_tab)
gtsave(st1_tbl, filename = "supplementary_table1.png", path = file.path(fig_dir))         


# Fig2: Before and after matching with Wilcoxon sum-rank test by day and matching status ----
# Add a new column to each dataframe
before_df <- combine_df_clean %>%
  mutate(matching_status = "Before matching")

after_df <- match_df %>%
  mutate(matching_status = "After matching")

# Row bind the two dataframes
before_after_df <- bind_rows(before_df, after_df) %>%
  mutate(matching_status = factor(matching_status, levels = c("Before matching","After matching")))

#Figure 2 Before and after matching
before_after_df_plot <- before_after_df %>%
  filter(Day_since_detection %in% c(2,4,5,6,7,8),!is.na(VL),!is.na(Group)) %>%
  mutate(Day_since_detection = factor((round(Day_since_detection,0))))

# Wilcoxon rank-sum test by day and matching status
stat_test <- before_after_df_plot %>%
  filter(matching_status == "After matching") %>%
  group_by(matching_status, Day_since_detection) %>%
  filter(n_distinct(Group) == 2) %>%
  wilcox_test(VL ~ Group) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  mutate(
    xmin = as.numeric(Day_since_detection) - 0.2,
    xmax = as.numeric(Day_since_detection) + 0.2,
    x.position = as.numeric(Day_since_detection),
    y.position = 9.5
  )

# T test by day and matching status
stat_test <- before_after_df_plot %>%
  filter(matching_status == "After matching") %>%
  group_by(matching_status, Day_since_detection) %>%
  filter(n_distinct(Group) == 2) %>%
  rstatix::t_test(VL ~ Group, var.equal = FALSE) %>%
  rstatix::adjust_pvalue(method = "BH") %>%
  rstatix::add_significance("p.adj") %>%
  mutate(
    xmin = as.numeric(Day_since_detection) - 0.2,
    xmax = as.numeric(Day_since_detection) + 0.2,
    x.position = as.numeric(Day_since_detection),
    y.position = 9.5
  )

ggplot(data=before_after_df[before_after_df$Day_since_detection<=20,]) +
  geom_boxplot(aes(x=factor(round(Day_since_detection,0)),y=VL,colour=Group),outlier.shape = NA) + 
  geom_point(aes(x=factor(round(Day_since_detection,0)),y=VL,colour=Group),position=position_jitterdodge(dodge.width=0.8),alpha = 0.1,size=0.3) +
  stat_summary(aes(x = factor(round(Day_since_detection, 0)), y = VL, colour = Group, group = Group), fun = median, geom = "line", linewidth = 0.8, position = position_dodge(width = 0.8)) +
  #stat_pvalue_manual(
  #  stat_test,
  #  label = "p.adj.signif",
    #xmin = "xmin",
    #xmax = "xmax",
  #  x = "x.position",
  #  y.position = "y.position",
  #  inherit.aes = FALSE,
  #  remove.bracket = TRUE,
  #  hide.ns = TRUE) +
  xlab("Days after detection") +
  ylab("Viral load (copies/ml)")  +
  scale_x_discrete(
    breaks = c("0", "4", "8", "12","16", "20", "24", "28"),  # Specify the positions where you want labels
    labels = c("0", "4", "8", "12","16", "20", "24", "28")   # Set the corresponding labels
  )+
  facet_wrap(vars(matching_status))+
  scale_y_continuous(breaks=seq(0,10,by=2),labels = expression(10^0,10^2,10^4,10^6,10^8,10^10),limits=c(1,10.1)) +
  scale_colour_manual(values=c("#7570b3","#1b9e77"))+
  theme(axis.text = element_text(colour = "black"),
        axis.ticks = element_line(colour = "black"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        legend.position='top',
        axis.title.y = element_text(size=11,family="sans"),
        axis.title.x = element_text(size=11,family="sans"))

ggsave(file.path(fig_dir, "Figure2_without_asterik.png"), width = 10, height = 4.2, bg = "white")




# Preprocessing Monolix data ----
set.seed(20260811)
## Data preparation ----
# Read in the raw viral load file into environment
original_vl <- read.csv(raw_vl_file, stringsAsFactors = FALSE)

# Read in the population parameter file from Monolix
pop <- read.csv(pop_file, stringsAsFactors = FALSE)
pop$parameter <- trimws(pop$parameter)

# Read in the individual estimated parameters from Monolix output
Est <- read.csv(ebe_file, stringsAsFactors = FALSE)

# Covariate flags exactly as fed into the SAEM model.
Est$age_ge65 <- as.integer(Est$age_cat == ">=65")
Est$vac_ge2  <- as.integer(Est$vac_cat == ">=2 doses")
Est$age_cat  <- factor(Est$age_cat, levels = c("18-64", ">=65"))
Est$comorbidity_cat <- factor(as.character(Est$comorbidity_cat), levels = c("0", ">=1"))
Est$sex <- factor(Est$sex)

# 2-level vaccination split matching the SAEM covariate. Model-based prediction
# lines use this, not the 3-level `dose` below - the primary model only
# estimates a <2-vs->=2-dose effect.
Est$vac_group <- factor(ifelse(Est$vac_ge2 == 1, ">=2 doses", "<2 doses"),
                        levels = c("<2 doses", ">=2 doses"))

# Finer 3-level dose grouping for the sensitivity analysis only.
temp_merge_df <- original_vl %>%
  select(c(hosp_id, vaccination)) %>%
  group_by(hosp_id) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  rename("id" = "hosp_id") %>%
  mutate(id = as.numeric(id))

Est <- Est %>%
  left_join(temp_merge_df, by = "id")

# 2-level severity split (Whether subsequent oxygen requirement needed)
Est$severe_cat <- factor(ifelse(Est$Severity == "Mild", "No", "Yes"),
                         levels = c("No", "Yes"))

Est$dose <- factor(
  ifelse(Est$vaccination == "Booster", "3 doses",
         ifelse(Est$vaccination == "Full",    "2 doses", "less than 2 doses")),
  levels = c("less than 2 doses", "2 doses", "3 doses")
)

temp_sim_merge_df <- Est %>%
  select(c(id, age_ge65, vac_ge2, vac_group, severe_cat, vaccination, dose)) %>%
  group_by(id) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  mutate(id = as.numeric(id))

# Read in the individual simulated parameters from Monolix output
Sim <- read.csv(ebe_sim_file, stringsAsFactors = FALSE)

Sim <- Sim %>%
  left_join(temp_sim_merge_df, by = "id")

## Simulate individual viral load trajectory based on the estimated & simulated individual parameters from Monolix ----
# Setup CPU clusters for computing
num_cores <- parallel::detectCores() - 1
cl <- makeCluster(num_cores)
registerDoParallel(cl)

ind_fits_list <- foreach(i = 1:nrow(Est),
                    .packages = c("deSolve"),
                    .export = c("make_derivs", "simulate_viral_load")) %dopar% {
                      
                      r <- Est[i, ]

                      best <- simulate_viral_load(10^r$log10beta_mode, 10^r$log10pi_mode, 10^r$log10phi_mode,
                        10^r$log10rho_mode, r$delta_mode, r$tau_mode, r$IC50_mode,
                        t_treat = r$T_treat, treated = r$antiviral)

                      best_SAEM <- simulate_viral_load(10^r$log10beta_SAEM, 10^r$log10pi_SAEM, 10^r$log10phi_SAEM,
                        10^r$log10rho_SAEM, r$delta_SAEM, r$tau_SAEM, r$IC50_SAEM,
                        t_treat = r$T_treat, treated = r$antiviral)
                      
                      S <- max(Sim$rep)
                      P <- matrix(NA, nrow = length(seq(from = Tmin, to = Tmax, by = step_size)), ncol = S)

                      for (j in 1:S) {
                        index <- j + S * (i - 1)
                        sim_j <- Sim[index, ]

                        out <- simulate_viral_load(10^sim_j$log10beta, 10^sim_j$log10pi, 10^sim_j$log10phi,
                          10^sim_j$log10rho, sim_j$delta, sim_j$tau, sim_j$IC50,
                          t_treat = sim_j$T_treat, treated = sim_j$antiviral)
                        
                        P[, j] <- out$V_log10
                      }

                      Min95 <- apply(P, 1, function(x){quantile(x, 0.025)})
                      Max95  <- apply(P, 1, function(x){quantile(x, 0.975)})

                      obs      <- original_vl[original_vl$hosp_id == r$id, ]
                      obs_time <- round(obs$Day_since_detection + round(r$tau_mode, 1), 1)
                      
                      fit_i <- data.frame(id = r$id, time = best$time, fit = pmax(best$V_log10, -2),
                                          Min95 = Min95, Max95 = Max95)
                      fit_i_SAEM <- data.frame(id = r$id, time = best_SAEM$time, fit = pmax(best_SAEM$V_log10, -2),
                                               Min95 = Min95, Max95 = Max95)
                      
                      fit_i$VL      <- obs$VL[match(fit_i$time, obs_time)]
                      fit_i$treated <- r$antiviral
                      fit_i$t_treat_since_inf <- if (r$antiviral == 1) round(r$T_treat + r$tau_mode, 1) else NA_real_
                      
                      fit_i_SAEM$VL      <- obs$VL[match(fit_i_SAEM$time, obs_time)]
                      fit_i_SAEM$treated <- r$antiviral
                      fit_i_SAEM$t_treat_since_inf <- if (r$antiviral == 1) round(r$T_treat + r$tau_mode, 1) else NA_real_

                      list(fit_traject =  fit_i, fit_traject_SAEM = fit_i_SAEM, simulate_traject = data.frame(P))
                    }

stopCluster(cl)

ind_fits <- map_dfr(seq_along(ind_fits_list), function(i){
  output <- ind_fits_list[[i]]$fit_traject
  tibble(
    id = output$id,
    time = output$time,
    fit = output$fit,
    Min95 = output$Min95,
    Max95 = output$Max95,
    VL = output$VL,
    treated = output$treated,
    t_treat_since_inf = output$t_treat_since_inf
  )
})

ind_fits_SAEM <- map_dfr(seq_along(ind_fits_list), function(i){
  output <- ind_fits_list[[i]]$fit_traject_SAEM
  tibble(
    id = output$id,
    time = output$time,
    fit = output$fit,
    Min95 = output$Min95,
    Max95 = output$Max95,
    VL = output$VL,
    treated = output$treated,
    t_treat_since_inf = output$t_treat_since_inf
  )
})

sim_traject <- map_dfr(seq_along(ind_fits_list), function(i){
  id_frame <- ind_fits_list[[i]]$fit_traject
  output <- ind_fits_list[[i]]$simulate_traject
  
  colnames(output) <- paste0("sim_", seq_len(ncol(output)))

  bind_cols(
    tibble(
      id = id_frame$id,
      time = id_frame$time
    ),
    output
  )
})

write.csv(ind_fits, file.path(out_dir, "individual_fits.csv"), row.names = FALSE)
write.csv(ind_fits_SAEM, file.path(out_dir, "individual_fits_SAEM.csv"), row.names = FALSE)
write.csv(sim_traject, file.path(out_dir, "individual_simulated_rep.csv"), row.names = FALSE)

## Compute treatment efficacy at individual level (Using conditional mode (EBEs))----
treated_ids <- Est$id[Est$antiviral == 1]

ind_metrics <- data.frame(id = treated_ids, eps_ave = NA_real_,
                          shed_treated = NA_real_, shed_untreated = NA_real_,
                          auc_treated = NA_real_, auc_untreated = NA_real_,
                          peak_treated = NA_real_, peak_untreated = NA_real_)

# Setup CPU clusters for computing
num_cores <- parallel::detectCores() - 1
cl <- makeCluster(num_cores)
registerDoParallel(cl)

ind_metrics <- foreach(i = seq_along(treated_ids), .combine = rbind,
                       .packages = c("deSolve", "purrr", "ggpubr"),
                       .export = c("simulate_viral_load", "compute_eps_ave",
                                   "shedding_duration", "auc_above_lod")) %dopar% {
    id_i <- treated_ids[i]
    
    r <- Est[Est$id == treated_ids[i], ]
    
    beta  <- 10^r$log10beta_mode
    pi    <- 10^r$log10pi_mode
    phi   <- 10^r$log10phi_mode
    rho   <- 10^r$log10rho_mode
    delta <- r$delta_mode
    tau   <- r$tau_mode
    EC50  <- r$IC50_mode
    
    on  <- simulate_viral_load(beta, pi, phi, rho, delta, tau, EC50, t_treat = r$T_treat, treated = 1)
    off <- simulate_viral_load(beta, pi, phi, rho, delta, tau, EC50, t_treat = r$T_treat, treated = 0)
    
    data.frame(
      id              = id_i,
      eps_ave         = compute_eps_ave(on, round(r$T_treat + tau, 1)),
      shed_treated    = shedding_duration(on),
      shed_untreated  = shedding_duration(off),
      auc_treated     = auc_above_lod(on),
      auc_untreated   = auc_above_lod(off),
      peak_treated    = max(on$V_log10),
      peak_untreated  = max(off$V_log10)
    )
}

stopCluster(cl)

ind_metrics$shed_reduction <- ind_metrics$shed_untreated - ind_metrics$shed_treated
ind_metrics$auc_reduction  <- ind_metrics$auc_untreated  - ind_metrics$auc_treated
ind_metrics$peak_reduction <- ind_metrics$peak_untreated - ind_metrics$peak_treated

write.csv(ind_metrics, file.path(out_dir, "ind_metrics.csv"), row.names = FALSE)

ind_metrics <- read.csv(file.path(out_dir, "ind_metrics.csv"), stringsAsFactors = FALSE)
treated <- Est %>% filter(antiviral == 1) %>% left_join(ind_metrics, by = "id")

## Compute treatment efficacy at individual level (Using conditional distribution (simulated individual parameters)) ----
# Setup CPU clusters for computing
Sim_treat <- Sim %>%
      filter(id %in% treated_ids)
num_cores <- parallel::detectCores() - 1
cl <- makeCluster(num_cores)
registerDoParallel(cl)

ind_metrics_SAEM <- foreach(i = 1:nrow(Sim_treat), .combine = rbind,
                            .packages = c("deSolve", "purrr", "ggpubr"),
                            .export = c("simulate_viral_load", "compute_eps_ave",
                                        "shedding_duration", "auc_above_lod")) %dopar% {
    r <- Sim_treat[i, ]
    
    beta  <- 10^r$log10beta
    pi    <- 10^r$log10pi
    phi   <- 10^r$log10phi
    rho   <- 10^r$log10rho
    delta <- r$delta
    tau   <- r$tau
    EC50  <- r$IC50
    
    on  <- simulate_viral_load(beta, pi, phi, rho, delta, tau, EC50, t_treat = r$T_treat, treated = 1)
    off <- simulate_viral_load(beta, pi, phi, rho, delta, tau, EC50, t_treat = r$T_treat, treated = 0)

    data.frame(
      id              = Sim_treat[i,]$id,
      delta           = Sim_treat[i,]$delta,
      IC50            = Sim_treat[i,]$IC50,
      vac_group       = Sim_treat[i,]$vac_group,
      age_cat         = Sim_treat[i,]$age_cat,
      eps_ave         = compute_eps_ave(on, round(r$T_treat + tau, 1)),
      shed_treated    = shedding_duration(on),
      shed_untreated  = shedding_duration(off),
      auc_treated     = auc_above_lod(on),
      auc_untreated   = auc_above_lod(off),
      peak_treated    = max(on$V_log10),
      peak_untreated  = max(off$V_log10) 
      )
}

stopCluster(cl)

ind_metrics_SAEM$shed_reduction <- ind_metrics_SAEM$shed_untreated - ind_metrics_SAEM$shed_treated
ind_metrics_SAEM$auc_reduction  <- ind_metrics_SAEM$auc_untreated  - ind_metrics_SAEM$auc_treated
ind_metrics_SAEM$peak_reduction <- ind_metrics_SAEM$peak_untreated - ind_metrics_SAEM$peak_treated

write.csv(ind_metrics_SAEM, file.path(out_dir, "ind_metrics_SAEM.csv"), row.names = FALSE)

ind_metrics_SAEM <- read.csv(file.path(out_dir, "ind_metrics_SAEM.csv"), stringsAsFactors = FALSE)
#treated_SAEM <- Sim %>% filter(antiviral == 1) %>% left_join(ind_metrics_SAEM, by = "id")



# Fig3: efficacy and net response by host factor ----
rhs_treated <- c("age_cat", "sex", "comorbidity_cat", "vac_group")#, "severe_cat")

p3a <- group_panel(Est, "vac_group", "delta_mode", "Vaccination group",
                   expression("Infected cell clearance rate"~delta~(d^-1)), rhs_treated)
p3b <- group_panel(Est, "age_cat", "delta_mode", "Age group",
                   expression("Infected cell clearance rate"~delta~(d^-1)), rhs_treated)
p3c <- group_panel(treated, "vac_group", "eps_ave", "Vaccination group",
                   "Average treatment efficacy", rhs_treated)
p3d <- group_panel(treated, "age_cat", "eps_ave", "Age group",
                   "Average treatment efficacy", rhs_treated)

save_panel(p3a, "Fig3A_delta_by_vaccination")
save_panel(p3b, "Fig3B_delta_by_age")
save_panel(p3c, "Fig3C_efficacy_by_vaccination")
save_panel(p3d, "Fig3D_efficacy_by_age")

fig3 <- ggarrange(p3a, p3b, p3c, p3d, nrow = 2, ncol = 2, widths = c(1.5, 1.5), heights = c(1.5, 1.5), labels = c("A", "B", "C", "D"), label.x = 0,
                  label.y = 1, hjust = 0, vjust = 1, align = 'hv', font.label = list(size = 18, face = "bold", colour = "black"))
fig3
ggsave(file.path(fig_dir, "Fig3.pdf"), fig3, width = 10, height = 9)


## Based on the conditional distribution ----
p3a_dist <- group_panel_SAEM(Sim, "vac_group", "delta", "Vaccination group",
                   expression("Infected cell clearance rate log"~delta~(d^-1)))
p3b_dist <- group_panel_SAEM(Sim, "age_cat", "delta", "Age group",
                   expression("Infected cell clearance rate log"~delta~(d^-1)))
p3c_dist <- group_panel_SAEM(ind_metrics_SAEM, "vac_group", "eps_ave", "Vaccination group",
                   "Average treatment efficacy")
p3d_dist <- group_panel_SAEM(ind_metrics_SAEM, "age_cat", "eps_ave", "Age group",
                   "Average treatment efficacy")

save_panel(p3a_dist, "Fig3A_delta_by_vaccination_conddist")
save_panel(p3b_dist, "Fig3B_delta_by_age_conddist")
save_panel(p3c_dist, "Fig3C_efficacy_by_vaccination_conddist")
save_panel(p3d_dist, "Fig3D_efficacy_by_age_conddist")

fig3_dist <- ggarrange(p3a_dist, p3b_dist, p3c_dist, p3d_dist, nrow = 2, ncol = 2, widths = c(1.5, 1.5), heights = c(1.5, 1.5), labels = c("A", "B", "C", "D"), label.x = 0,
                       label.y = 1, hjust = 0, vjust = 1, align = 'hv', font.label = list(size = 18, face = "bold", colour = "black"))
fig3_dist
ggsave(file.path(fig_dir, "Fig3_conddist.pdf"), fig3_dist, width = 10, height = 9)


### Panel C & D on the IC50 ----
p3c_IC50 <- group_panel_SAEM(treated, "vac_group", "IC50_mode", "Vaccination group",
                             expression("Half-maximal inhibitory concentration, " * log(IC[50])))
p3d_IC50 <- group_panel_SAEM(treated, "age_cat", "IC50_mode", "Age group",
                             expression("Half-maximal inhibitory concentration, " * log(IC[50])))

save_panel(p3c_IC50, "Fig3C_IC50_by_vaccination")
save_panel(p3d_IC50, "Fig3D_IC50_by_age")

fig3_2 <- ggarrange(p3a, p3b, p3c_IC50, p3d_IC50, nrow = 2, ncol = 2, widths = c(1.5, 1.5), heights = c(1.5, 1.5), labels = c("A", "B", "C", "D"), label.x = 0,
                    label.y = 1, hjust = 0, vjust = 1, align = 'hv', font.label = list(size = 18, face = "bold", colour = "black"))
fig3_2
ggsave(file.path(fig_dir, "Fig3_2.pdf"), fig3_2, width = 10, height = 9)

p3c_IC50_dist <- group_panel_SAEM(ind_metrics_SAEM, "vac_group", "IC50", "Vaccination group",
                                  expression("Half-maximal inhibitory concentration, " * log(IC[50])))
p3d_IC50_dist <- group_panel_SAEM(ind_metrics_SAEM, "age_cat", "IC50", "Age group",
                                  expression("Half-maximal inhibitory concentration, " * log(IC[50])))

save_panel(p3c_IC50_dist, "Fig3C_IC50_by_vaccination_conddist")
save_panel(p3d_IC50_dist, "Fig3D_IC50_by_age_conddist")

fig3_dist2 <- ggarrange(p3a_dist, p3b_dist, p3c_IC50_dist, p3d_IC50_dist, nrow = 2, ncol = 2, widths = c(1.5, 1.5), heights = c(1.5, 1.5), labels = c("A", "B", "C", "D"), label.x = 0,
                        label.y = 1, hjust = 0, vjust = 1, align = 'hv', font.label = list(size = 18, face = "bold", colour = "black"))
fig3_dist2
ggsave(file.path(fig_dir, "Fig3_conddist2.pdf"), fig3_dist2, width = 10, height = 9)


# Table 2/3 ----
# delta and EC50 are lognormal in Monolix, so a coefficient b is a
# multiplicative effect exp(b) on the typical value. For EC50, exp(b) < 1 means
# a lower concentration is needed, i.e. higher apparent potency.
table2 <- data.frame(
  parameter    = c("delta", "delta", "EC50"),
  covariate    = c("Age >=65 (vs 18-64)",
                   "Vaccination >=2 doses (vs <2)",
                   "Vaccination >=2 doses (vs <2)"),
  monolix_name = c("beta_delta_age_cat___65",
                   "beta_delta_vac_cat___2_doses",
                   "beta_IC50_vac_cat___2_doses"),
  stringsAsFactors = FALSE
)
table2$estimate <- sapply(table2$monolix_name, get_est)
table2$se       <- sapply(table2$monolix_name, get_se)
table2$z        <- table2$estimate / table2$se
table2$p_value  <- 2 * pnorm(-abs(table2$z))
table2$ratio    <- exp(table2$estimate)
table2$ratio_lo <- exp(table2$estimate - 1.96 * table2$se)
table2$ratio_hi <- exp(table2$estimate + 1.96 * table2$se)
table2$interpretation <- c(
  "older age -> slower infected-cell clearance",
  "more vaccination -> faster infected-cell clearance",
  "more vaccination -> lower EC50 (higher apparent potency)"
)

print(table2 %>% mutate(across(c(estimate, se, z, ratio, ratio_lo, ratio_hi), ~ round(.x, 3)),
                        p_value = signif(p_value, 3)))
write.csv(table2, file.path(out_dir, "table2_primary_saem_covariates.csv"), row.names = FALSE)


# Fig4: population viral-load / plasma-drug trajectories ----
# Population fixed effects, natural scale. The Monolix run exports "IC50";
# the manuscript calls the same quantity EC50.
beta_pop  <- 10^get_par("log10beta_pop")
pi_pop    <- 10^get_par("log10pi_pop")
phi_pop   <- 10^get_par("log10phi_pop")
rho_pop   <- 10^get_par("log10rho_pop")
delta_pop <- get_par("delta_pop")
tau_pop   <- get_par("tau_pop")
EC50_pop  <- get_par("IC50_pop")

# Covariate model: delta ~ age + vaccination, EC50 ~ vaccination.
beta_delta_age65 <- get_par("beta_delta_age_cat___65")
beta_delta_vac2  <- get_par("beta_delta_vac_cat___2_doses")
beta_EC50_vac2   <- get_par("beta_IC50_vac_cat___2_doses")

# Reported in the Results as the mean reduction in viral production. EC50 carries
# a vaccination effect, so the value is group-specific.

groups <- list(   # age_65, vac_2plus flags per covariate group
  "18-64, <2 doses"  = c(age_65 = 0, vac_2plus = 0),
  "18-64, >=2 doses" = c(age_65 = 0, vac_2plus = 1),
  ">=65, <2 doses"   = c(age_65 = 1, vac_2plus = 0),
  ">=65, >=2 doses"  = c(age_65 = 1, vac_2plus = 1)
)

t_treat_ref <- 4   # median detection -> treatment delay, days (Supp Table 1)

eps_by_group <- data.frame(group = names(groups), delta = NA_real_,
                           EC50 = NA_real_, eps_ave = NA_real_)

for (i in seq_along(groups)) {
  g       <- groups[[i]]
  delta_g <- group_delta(g["age_65"], g["vac_2plus"])
  EC50_g  <- group_EC50(g["vac_2plus"])
  sim <- simulate_viral_load(beta_pop, pi_pop, phi_pop, rho_pop, delta_g, tau_pop, EC50_g,
                             t_treat = t_treat_ref, treated = 1)
  
  eps_by_group$delta[i]   <- delta_g
  eps_by_group$EC50[i]    <- EC50_g
  eps_by_group$eps_ave[i] <- compute_eps_ave(sim, round(t_treat_ref + tau_pop, 1))
}
print(eps_by_group)

pop_sim_fullvac <- simulate_viral_load(beta_pop, pi_pop, phi_pop, rho_pop, (delta_pop * exp(get_par("beta_delta_vac_cat___2_doses"))), tau_pop,
                                       (EC50_pop * exp(get_par("beta_IC50_vac_cat___2_doses"))), t_treat = t_treat_ref, treated = 1)
eps_pop_fullvac <- compute_eps_ave(pop_sim_fullvac, round(t_treat_ref + tau_pop, 1))
print(eps_pop_fullvac)

pop_sim_notvac <- simulate_viral_load(beta_pop, pi_pop, phi_pop, rho_pop, delta_pop, tau_pop,
                                       EC50_pop, t_treat = t_treat_ref, treated = 1)
eps_pop_notvac <- compute_eps_ave(pop_sim_notvac, round(t_treat_ref + tau_pop, 1))
print(eps_pop_notvac)

# Reference covariate group (18-64, <2 doses).
n_draws   <- 1000   # population draws for the 95%/50% CI envelope
scenarios <- data.frame(t_treat = c(0, 5, 0, 5), treated = c(1, 1, 0, 0))

# Setup CPU clusters for computing
num_cores <- parallel::detectCores() - 1
cl <- makeCluster(num_cores)
registerDoParallel(cl)

fit_pop <- foreach(g = seq_len(nrow(scenarios)), .combine = rbind,
                    .packages = c("deSolve", "purrr", "ggpubr"),
                    .export = c("sample_population_pars", "simulate_viral_load")) %dopar% {
    t_treat <- scenarios$t_treat[g]
    treated <- scenarios$treated[g]
    
    best_fit <- simulate_viral_load(beta_pop, pi_pop, phi_pop, rho_pop, delta_pop, tau_pop, EC50_pop,
                                    t_treat = t_treat, treated = treated)
    
    draws   <- sample_population_pars(n_draws)
    V_draws <- sapply(seq_len(n_draws), function(i) {
        simulate_viral_load(draws$beta[i], draws$pi[i], draws$phi[i], draws$rho[i],
                            draws$delta[i], draws$tau[i], draws$EC50[i],
                            t_treat = t_treat, treated = treated)$V_log10
                            })

    data.frame(time     = best_fit$time,
                best_fit = pmax(pmin(best_fit$V_log10, 11), -2),
                A_P      = best_fit$A_P,
                Min95    = pmax(apply(V_draws, 1, quantile, 0.025, na.rm = TRUE), -2),
                Max95    = pmin(apply(V_draws, 1, quantile, 0.975, na.rm = TRUE), 11),
                Min50    = pmax(apply(V_draws, 1, quantile, 0.25,  na.rm = TRUE), -2),
                Max50    = pmin(apply(V_draws, 1, quantile, 0.75,  na.rm = TRUE), 11),
                treated  = treated,
                t_treat_since_inf = round(t_treat + tau_pop, 1),
                panel    = paste("Treatment day", t_treat))
                }

stopCluster(cl)

fit_pop$treated <- factor(fit_pop$treated, levels = c(0, 1))

## Panel A: population tajectory, by treatment timing ----
p4a <- ggplot(fit_pop, aes(time, best_fit, group = treated)) +
  geom_ribbon(data = filter(fit_pop, treated == "1"),
              aes(ymin = Min95, ymax = Max95, fill = treated), alpha = .1) +
  geom_ribbon(data = filter(fit_pop, treated == "1"),
              aes(ymin = Min50, ymax = Max50, fill = treated), alpha = .2) +
  geom_line(aes(colour = treated), linewidth = .75, alpha = .8) +
  geom_vline(aes(xintercept = t_treat_since_inf), colour = "green",
             linetype = "dotted", linewidth = 1) +
  geom_vline(aes(xintercept = t_treat_since_inf + treat_days), colour = "green",
             linetype = "dotted", linewidth = 1) +
  geom_hline(yintercept = LOD, colour = "grey", linetype = "dotted", linewidth = 1) +
  facet_wrap(~ panel) +
  scale_colour_manual(values = c("0" = "#1f77b4", "1" = "#d62728"),
                      labels = c("Untreated", "Treated")) +
  scale_fill_manual(values = c("0" = "#1f77b4", "1" = "#d62728"), guide = "none") +
  labs(x = "Days after infection",
       y = expression(log[10]~"viral load (RNA copies/mL)"), colour = NULL) +
  coord_cartesian(xlim = c(0, 30), ylim = c(-2, 11), expand = FALSE) +
  theme_vd() +
  theme(panel.spacing.x = grid::unit(0.5, "cm"))
p4a

## Panel B: plasma drug trajectory, by treatment timing ----
p4b <- ggplot(fit_pop, aes(time, A_P, group = treated, colour = treated)) +
  geom_line(linewidth = .75, alpha = .8) +
  geom_vline(aes(xintercept = t_treat_since_inf), colour = "green",
             linetype = "dotted", linewidth = 1) +
  geom_vline(aes(xintercept = t_treat_since_inf + treat_days), colour = "green",
             linetype = "dotted", linewidth = 1) +
  facet_wrap(~ panel) +
  scale_colour_manual(values = c("0" = "#1f77b4", "1" = "#d62728"),
                      labels = c("Untreated", "Treated")) +
  labs(x = "Days after infection", y = "Amount of drug in plasma compartment (mg)", colour = NULL) +
  coord_cartesian(xlim = c(0, 20)) +
  theme_vd() +
  theme(panel.spacing.x = grid::unit(0.5, "cm"))
p4b

ggsave(file.path(fig_dir, "Fig4A_viral_load.pdf"), p4a, width = 9, height = 4.5)
ggsave(file.path(fig_dir, "Fig4B_plasma_drug.pdf"), p4b, width = 9, height = 4.5)

## Panel C: population trajectories stratified by age x vaccination ----
combinations <- expand.grid(label = names(groups), treated = c(1, 0), stringsAsFactors = FALSE)

# Setup CPU clusters
num_cores <- parallel::detectCores() - 1
cl <- makeCluster(num_cores)
registerDoParallel(cl)

fit4c <- foreach(k = seq_len(nrow(combinations)), .combine = rbind,
                .packages = c("deSolve", "purrr", "ggpubr"),
                .export = c("sample_population_pars", "simulate_viral_load")) %dopar% {
    # Current combination
    label   <- combinations$label[k]
    treated <- combinations$treated[k]
    
    # Group information
    g <- groups[[label]]
    age_65    <- as.numeric(g["age_65"])
    vac_2plus <- as.numeric(g["vac_2plus"])
    
    # Group-specific parameters
    delta_g <- group_delta(age_65, vac_2plus)
    EC50_g <- group_EC50(vac_2plus)
    
    best_fit <- simulate_viral_load(beta_pop, pi_pop, phi_pop, rho_pop, delta_g, tau_pop, EC50_g,
                                    t_treat = t_treat_ref, treated = treated)
    
    draws <- sample_population_pars(n_draws, age_65 = age_65, vac_2plus = vac_2plus)
    
    V_draws <- sapply(seq_len(n_draws), function(i) {
        simulate_viral_load(draws$beta[i], draws$pi[i], draws$phi[i], draws$rho[i],
                            draws$delta[i], draws$tau[i], draws$EC50[i],
                            t_treat = t_treat_ref, treated = treated)$V_log10
                            })
    data.frame(
    time = best_fit$time,
    best_fit = pmax(pmin(best_fit$V_log10, 11), -2),
    Min95 = pmax(apply(V_draws, 1, quantile, probs = 0.025, na.rm = TRUE), -2),
    Max95 = pmin(apply(V_draws, 1, quantile, probs = 0.975, na.rm = TRUE), 11),
    Min50 = pmax(apply(V_draws, 1, quantile, probs = 0.25, na.rm = TRUE), -2),
    Max50 = pmin(apply(V_draws, 1, quantile, probs = 0.75, na.rm = TRUE), 11),
    treated = treated,
    age_lab = ifelse(age_65 == 1, ">=65", "18-64"),
    vac_lab = ifelse(vac_2plus == 1, ">=2 doses", "<2 doses"),
    t_treat_since_inf = round(t_treat_ref + tau_pop, 1)
    )
    }

stopCluster(cl)

rownames(fit4c) <- NULL

fit4c$treated <- factor(fit4c$treated, levels = c(0, 1))
fit4c$age_lab <- factor(fit4c$age_lab, levels = c("18-64", ">=65"))
fit4c$vac_lab <- factor(fit4c$vac_lab, levels = c("<2 doses", ">=2 doses"))

p4c <- ggplot(fit4c, aes(time, best_fit, group = treated)) +
  geom_ribbon(data = filter(fit4c, treated == "1"),
              aes(ymin = Min95, ymax = Max95, fill = treated), alpha = .1) +
  geom_ribbon(data = filter(fit4c, treated == "1"),
              aes(ymin = Min50, ymax = Max50, fill = treated), alpha = .2) +
  geom_line(aes(colour = treated), linewidth = .75, alpha = .8) +
  geom_vline(aes(xintercept = t_treat_since_inf), colour = "green",
             linetype = "dotted", linewidth = 1) +
  geom_vline(aes(xintercept = t_treat_since_inf + treat_days), colour = "green",
             linetype = "dotted", linewidth = 1) +
  geom_hline(yintercept = LOD, colour = "grey", linetype = "dotted", linewidth = 1) +
  facet_grid(age_lab ~ vac_lab) +
  scale_colour_manual(values = c("0" = "#1f77b4", "1" = "#d62728"),
                      labels = c("Untreated", "Treated")) +
  scale_fill_manual(values = c("0" = "#1f77b4", "1" = "#d62728"), guide = "none") +
  labs(x = "Days after infection",
       y = expression(log[10]~"viral load (RNA copies/mL)"), colour = NULL) +
  coord_cartesian(xlim = c(0, 30), ylim = c(-2, 11), expand = FALSE) +
  theme_vd() +
  theme(panel.spacing.x = grid::unit(0.5, "cm"))

p4c

ggsave(file.path(fig_dir, "Fig4C_trajectories_by_covariate_group.pdf"),
       p4c, width = 9, height = 7)

fig4 <- ggarrange(p4a, p4b, p4c, nrow = 3, ncol = 1, heights = c(1.5, 1.5, 1.5), labels = c("A", "B", "C"), label.x = 0,
                  label.y = 1, hjust = 0, vjust = 1, font.label = list(size = 18, face = "bold", colour = "black"))
fig4
ggsave(file.path(fig_dir, "Fig4.pdf"), fig4, width = 9, height = 16)


# SFig 2: individual parameter distributions ----
sfig2_labels <- c(
  log10beta_mode = panel_letter("A", "Infectivity (log10 beta)"),
  log10pi_mode   = panel_letter("B", "Production rate (log10 pi)"),
  log10rho_mode  = panel_letter("C", "Reversion rate (log10 rho)"),
  log10phi_mode  = panel_letter("D", "Conversion rate (log10 phi)"),
  delta_mode     = panel_letter("E", "Clearance rate (delta)"),
  IC50_mode      = panel_letter("F", "EC50 (treated arm only)")
)

# EC50 is identified only for the treated arm (a control's efficacy term is
# zero throughout), so restrict its histogram to treated individuals - pooling
# all individuals produced two prior-value spikes instead of heterogeneity.
sfig2_dat <- do.call(rbind, lapply(names(sfig2_labels), function(col) {
  vals <- if (col == "IC50_mode") Est[[col]][Est$antiviral == 1] else Est[[col]]
  data.frame(parameter = sfig2_labels[[col]], value = vals)
}))

sfig2_dat$parameter <- factor(sfig2_dat$parameter, levels = unname(sfig2_labels))

p_sfig2 <- ggplot(sfig2_dat, aes(value)) +
  geom_histogram(bins = 30, fill = "skyblue", colour = "black") +
  facet_wrap(~ parameter, scales = "free_x", ncol = 3) +   # x free, y fixed
  coord_cartesian(ylim = c(0, 80)) +
  labs(x = NULL, y = "Count") +
  theme_vd(12) +
  theme(panel.spacing = unit(1, "cm"),
        strip.text = ggtext::element_markdown(size = 12))
ggsave(file.path(fig_dir, "SFig2_parameter_distributions.pdf"), p_sfig2, width = 11, height = 7)


## Based on the conditional distribution ----
sfig2_labels_cond <- c(
  log10beta = panel_letter("A", "Infectivity (log10 beta)"),
  log10pi   = panel_letter("B", "Production rate (log10 pi)"),
  log10rho  = panel_letter("C", "Reversion rate (log10 rho)"),
  log10phi  = panel_letter("D", "Conversion rate (log10 phi)"),
  delta     = panel_letter("E", "Clearance rate (delta)"),
  IC50      = panel_letter("F", "EC50 (treated arm only)")
)

sfig2_dat_dist <- do.call(rbind, lapply(names(sfig2_labels_cond), function(col) {
  vals <- if (col == "IC50") Sim[[col]][Sim$antiviral == 1] else Sim[[col]]
  data.frame(parameter = sfig2_labels_cond[[col]], value = vals)
}))

sfig2_dat_dist$parameter <- factor(sfig2_dat_dist$parameter, levels = unname(sfig2_labels_cond))

p_sfig2_dist <- ggplot(sfig2_dat_dist, aes(value)) +
  geom_histogram(bins = 30, fill = "skyblue", colour = "black") +
  #geom_density(bins = 30, fill = "skyblue", colour = "black") +
  facet_wrap(~ parameter, scales = "free_x", ncol = 3) +   # x free, y fixed
  coord_cartesian(ylim = c(0, 5000)) +
  labs(x = NULL, y = "Count") +
  theme_vd(12) +
  theme(panel.spacing = unit(1, "cm"),
        strip.text = ggtext::element_markdown(size = 12))
ggsave(file.path(fig_dir, "SFig2_parameter_distributions_conddist.pdf"), p_sfig2_dist, width = 11, height = 7)


# SFig 3: age x vaccination x efficacy scatter ----
if ("eps_ave" %in% names(treated)) {
  age_df <- original_vl %>%
              select(c(hosp_id, age)) %>%
              group_by(hosp_id) %>%
              slice_head(n = 1) %>%
              ungroup() %>%
              rename("id" = "hosp_id")
  
  treated <- treated %>%
              left_join(age_df, by = "id")
      
  p_sfig3 <- ggplot(treated, aes(age, eps_ave, colour = vac_group)) +
    geom_point() +
    facet_wrap(~ vac_group) +
    labs(x = "Age (years)", y = "Average efficacy", colour = "Vaccination status") +
    theme_vd()
  ggsave(file.path(fig_dir, "SFig3_age_vaccination_efficacy.pdf"), p_sfig3, width = 10, height = 5)
}

## Based on the conditional distribution ----
if ("eps_ave" %in% names(ind_metrics_SAEM)) {
  age_df <- original_vl %>%
              select(c(hosp_id, age)) %>%
              group_by(hosp_id) %>%
              slice_head(n = 1) %>%
              ungroup() %>%
              rename("id" = "hosp_id")
  
  treated_SAEM <- ind_metrics_SAEM %>%
              left_join(age_df, by = "id")
      
  p_sfig3_dist <- ggplot(treated_SAEM, aes(age, eps_ave, colour = vac_group)) +
    geom_point() +
    facet_wrap(~ vac_group) +
    labs(x = "Age (years)", y = "Average efficacy", colour = "Vaccination status") +
    theme_vd()
  ggsave(file.path(fig_dir, "SFig3_age_vaccination_efficacy_Conddist.pdf"), p_sfig3_dist, width = 10, height = 5)
}


# SFig 4/5: individual model fits vs observed viral load ----
plot_panels(filter(ind_fits, treated == 0), file.path(fig_dir, "SFig4_individual_fits_untreated.pdf"))
plot_panels(filter(ind_fits, treated == 1), file.path(fig_dir, "SFig5_individual_fits_treated.pdf"))

## Based on the conditional distribution ----
plot_panels(filter(ind_fits_SAEM, treated == 0), file.path(fig_dir, "SFig4_individual_fits_untreated_SAEM.pdf"))
plot_panels(filter(ind_fits_SAEM, treated == 1), file.path(fig_dir, "SFig5_individual_fits_treated_SAEM.pdf"))


# eta-shringkage  - for the response letter, not a manuscript table ----
# shrinkage = 1 - sd(eta)/omega. Above ~0.3 the EBEs are pulled hard toward the
# covariate-adjusted typical value, biasing a post-hoc regression toward the
# null. Controls contribute no information to EC50 (eps = 0 for the whole
# control arm), so EC50 EBEs shrink harder than delta EBEs.

delta_cov_offset <- get_est("beta_delta_age_cat___65") * Est$age_ge65 +
                    get_est("beta_delta_vac_cat___2_doses") * Est$vac_ge2
EC50_cov_offset  <- get_est("beta_IC50_vac_cat___2_doses") * Est$vac_ge2

# log10beta/pi/phi/rho are stored in log10 units (matching omega_log10*);
# delta/EC50 are natural-scale lognormal, so eta is on the natural-log scale
# (matching omega_delta/omega_IC50).
shrink <- bind_rows(
  shrinkage_of("log10beta", Est$log10beta_mode - get_est("log10beta_pop"), get_est("omega_log10beta")),
  shrinkage_of("log10pi",   Est$log10pi_mode   - get_est("log10pi_pop"),   get_est("omega_log10pi")),
  shrinkage_of("delta",     log(Est$delta_mode) - (log(get_est("delta_pop")) + delta_cov_offset), get_est("omega_delta")),
  shrinkage_of("EC50",      log(Est$IC50_mode)  - (log(get_est("IC50_pop")) + EC50_cov_offset),   get_est("omega_IC50"),
               subset = Est$antiviral == 1)
)
print(shrink)

# Univariate regression for initial VL and interval from VL detection to treatment on average treatment efficacy ----
init_df <- original_vl %>%
  filter(hosp_id %in% treated_ids) %>%
  group_by(hosp_id) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  select(c(hosp_id, init_VL)) %>%
  rename("id" = "hosp_id") %>%
  mutate(id = as.numeric(id))

treated_merge <- treated %>%
  left_join(init_df, by = 'id')

regress_tab <- data.frame()
treat_regress <- c("T_treat", "init_VL", "vac_group",
                   "T_treat + init_VL", "T_treat + vac_group", "init_VL + vac_group", "T_treat + init_VL + vac_group")
treat_regress <- treat_regress[
  sapply(treat_regress, function(x) {
    all(all.vars(as.formula(paste("~", x))) %in% names(treated_merge))
  })
]
for (out in treat_regress) {
  temp <- regression_func(treated_merge, "eps_ave", out)
  regress_tab <- bind_rows(regress_tab, temp, temp[NA_integer_, , drop = FALSE])
  }
regress_tab <- regress_tab[-nrow(regress_tab), , drop = FALSE]
print(regress_tab %>% mutate(across(c(estimate, se, lo, hi), ~ round(.x, 3)), p_value = signif(p_value, 3), significant = ifelse(p_value < 0.05, "Significant", "")))

write.csv(regress_tab %>% mutate(across(c(estimate, se, lo, hi), ~ round(.x, 3)), p_value = signif(p_value, 3), significant = ifelse(p_value < 0.05, "Significant", "")),
          file.path(out_dir, "efficacy_regress_time_vl_123026.csv"), row.names = FALSE)

## Based on the conditional distribution ----
init_df2 <- original_vl %>%
  filter(hosp_id %in% treated_ids) %>%
  group_by(hosp_id) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  select(c(hosp_id, init_VL, T_treat)) %>%
  rename("id" = "hosp_id") %>%
  mutate(id = as.numeric(id))

treated_merge_SAEM <- ind_metrics_SAEM %>%
  left_join(init_df2, by = 'id')

regress_tab_SAEM <- data.frame()
treat_regress_SAEM <- intersect(c("T_treat", "init_VL"), names(treated_merge_SAEM))
for (out in treat_regress_SAEM){
  regress_tab_SAEM <- bind_rows(regress_tab_SAEM, regression_func(treated_merge_SAEM, 'eps_ave', out))
}
print(regress_tab_SAEM %>% mutate(across(c(estimate, se, lo, hi), ~ round(.x, 3)), p_value = signif(p_value, 3)))

write.csv(regress_tab_SAEM %>% mutate(across(c(estimate, se, lo, hi), ~ round(.x, 3)), p_value = signif(p_value, 3)),
          file.path(out_dir, "efficacy_regress_time_vl_conddist.csv"), row.names = FALSE)


# Incubation distribution ----
incub_temp <- combine_df %>%
  full_join(symp_pre_df, by = "hosp_id") %>%
  full_join(symp_post_df, by = "hosp_id") %>%
  mutate(
    age_cat = case_when(
      age < 65 ~ "18-64",
      #age >= 65 & age < 80 ~ "65-79",
      age >= 65 ~ ">=65"),
    age_cat = factor(age_cat, levels = c("18-64",">=65")),
    vaccination = case_when(
      vax_doses == 0 | vax_doses == 1 ~ "Notfull",
      vax_doses == 2 ~ "Full",
      vax_doses == 3 ~ "Booster"),
    t_hosp = as.numeric(difftime(hosp_adm_date, epi_screen_date, units = "days")),
    t_treat = as.numeric(difftime(med_antiviral_date, epi_screen_date, units = "days")),
    t_treat = if_else(is.na(t_treat), 50, t_treat),
    T_treat = t_treat,
    Antiviral = if_else(med_antiviral_whe == 0 | is.na(med_antiviral_whe), 0, med_antiviral_whe),
    antiviral = Antiviral,
    Group = as.factor(ifelse(med_antiviral_whe==0 | is.na(med_antiviral_whe),"Control", "Treatment")),
    ref_date = if_else(med_antiviral_whe == 0 | is.na(med_antiviral_whe),
                       as.Date(epi_screen_date) + 4,
                       med_antiviral_date),
    ref_severity = case_when(
      (pgs_oxy == 0) | (pgs_oxy_date - ref_date > 0) ~ "Mild",
      (pgs_oxy == 1 & (pgs_oxy_date - ref_date <= 0)) & (pgs_cri == 0 | (pgs_cri == 1 & (pgs_cri_date - ref_date > 0))) ~ "Severe",
      (pgs_cri == 1 & (pgs_cri_date - ref_date <= 0)) & (pgs_death == 0 | (pgs_death == 1 & (pgs_death_date - ref_date < 0))) ~ "Critical",
      TRUE ~ "Death"),
    PCR_date = as.POSIXct(PCR_date, origin = "1970-01-01", tz = "UTC"),
    PCR_N_.Ct = pmin(PCR_N_.Ct, 40),
    VL = -0.32*as.numeric(PCR_N_.Ct)+14.11,
    censor = if_else(PCR_N_.Ct == 40, 1, 0),
    Day_since_detection = as.numeric(difftime(PCR_date, epi_screen_date, units = "days")),
    real_symp_date = if_else(pre_date == as.Date("1899-12-30"), post_date, pmin(pre_date, post_date, na.rm = TRUE)),
    Day_since_symptom = as.numeric(difftime(PCR_date, real_symp_date, units = "days"))) %>%
  group_by(hosp_id) %>%
  mutate(init_VL = first(VL[order(Day_since_detection)]),
         init_posit_VL = first(VL[VL > DL & order(Day_since_detection)]),
         ref_VL = first(VL[PCR_date >= ref_date])) %>%
  #filter(t_treat == 50 | sum(Day_since_detection >= t_treat) >= 3) %>%
  ungroup() %>%
  group_by(hosp_id, PCR_date) %>%
  mutate(
    Day_since_detection = case_when(
      n() == 2 & PCR_seq == max(PCR_seq) ~ Day_since_detection + 0.5,# For 2 replicates
      n() == 3 & PCR_seq == median(PCR_seq) ~ Day_since_detection + 0.3, # For 3 replicates
      n() == 3 & PCR_seq == max(PCR_seq) ~ Day_since_detection + 0.7,  # For 3 replicates
      TRUE ~ Day_since_detection),
    Day_since_symptom = case_when(
      n() == 2 & PCR_seq == max(PCR_seq) ~ Day_since_symptom + 0.5,# For 2 replicates
      n() == 3 & PCR_seq == median(PCR_seq) ~ Day_since_symptom + 0.3, # For 3 replicates
      n() == 3 & PCR_seq == max(PCR_seq) ~ Day_since_symptom + 0.7,  # For 3 replicates
      TRUE ~ Day_since_symptom)) %>%
  ungroup() %>%
  filter(!is.na(VL),
         !(mh_kidney %in% c(2,3)) & !(mh_liver == 1),
         !(is.na(epi_screen_date) |
             (pgs_oxy == 1 & is.na(pgs_oxy_date)) |
             (pgs_cri == 1 & is.na(pgs_cri_date))),
         (t_treat == 50 | t_treat <= 7),
         #(t_hosp <= 3),
         ref_severity == "Mild") %>%
  mutate(vac_cat = case_when(
    vaccination == "Notfull" ~ "<2 doses",
    vaccination == "Full" ~ ">=2 doses",
    vaccination == "Booster" ~ ">=2 doses"
  )) %>%
  select(c(hosp_id,real_symp_date,epi_screen_date,hosp_adm_date,Antiviral,antiviral,med_antiviral_date,ref_date,Group,t_hosp,t_treat,T_treat,
           init_VL,init_posit_VL,ref_VL,PCR_date,VL,censor,Day_since_detection,Day_since_symptom))

incub_df <- incub_temp %>%
  group_by(hosp_id) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  mutate(hosp_id = as.numeric(hosp_id)) %>%
  filter(hosp_id %in% Est$id) %>%
  left_join(Est %>% select(c(id, tau_SAEM, tau_mode)) %>% rename("hosp_id" = "id"), by = "hosp_id") %>%
  mutate(
    incubation_interval_mode = (as.numeric(difftime(real_symp_date, epi_screen_date, units = "days"))) + tau_mode,
    mean_incubation_mode = mean(incubation_interval_mode, na.rm = TRUE),
    sd_incubation_mode = sd(incubation_interval_mode, na.rm = TRUE),
    mean_incubation_mode_pos = mean(incubation_interval_mode[incubation_interval_mode >= 0], na.rm = TRUE),
    sd_incubation_mode_pos = sd(incubation_interval_mode[incubation_interval_mode >= 0], na.rm = TRUE),
    incubation_interval_SAEM = (as.numeric(difftime(real_symp_date, epi_screen_date, units = "days"))) + tau_SAEM,
    mean_incubation_SAEM = mean(incubation_interval_SAEM, na.rm = TRUE),
    sd_incubation_SAEM = sd(incubation_interval_SAEM, na.rm = TRUE),
    mean_incubation_SAEM_pos = mean(incubation_interval_SAEM[incubation_interval_SAEM >= 0], na.rm = TRUE),
    sd_incubation_SAEM_pos = sd(incubation_interval_SAEM[incubation_interval_SAEM >= 0], na.rm = TRUE)
  )

ggplot(data = incub_df, aes(x = incubation_interval_mode)) +
  geom_density(fill = "steelblue") +
  labs(x = "Time gap between infection to symptom onset", y = "Density") +
  theme_vd()
ggplot(data = incub_df, aes(x = incubation_interval_SAEM)) +
  geom_density(fill = "steelblue") +
  labs(x = "Time gap between infection to symptom onset", y = "Density") +
  theme_vd()

write.csv(incub_df, file.path(out_dir, "incubation_infection_onset_df.csv"), row.names = FALSE)


# Multivariate regression ----
ebe_regression_func <- function(data, outcome, regressor){
  f <- reformulate(regressor, response = outcome)
  m <- lm(f, data = data)
  s <- summary(m)
  ci <- confint(m)
  
  coef_mean <- s$coefficients
  ci <- confint(m)
  ci <- ci[rownames(coef_mean), , drop = FALSE]
  
  data.frame(outcome = outcome, term = rownames(coef_mean), estimate = coef_mean[, 1],
             se = coef_mean[, 2], lo = ci[, 1], hi = ci[, 2], p_value = coef_mean[, 4], row.names = NULL) %>%
    filter(term != "(Intercept)")
}
est_untreat_regress <- Est %>%
  filter(Group == "Control") %>%
  mutate(severe_cat_num = ifelse(severe_cat == 'No', 0, 1)) %>%
  select(c(log10beta_mode, log10pi_mode,log10rho_mode, log10phi_mode, delta_mode, log10beta_SAEM, log10pi_SAEM, log10rho_SAEM, log10phi_SAEM, delta_SAEM, age_cat, vac_group, severe_cat))
list_mode <- c('log10beta_mode', 'log10pi_mode','log10rho_mode', 'log10phi_mode', 'delta_mode')
list_SAEM <- c('log10beta_SAEM', 'log10pi_SAEM', 'log10rho_SAEM', 'log10phi_SAEM', 'delta_SAEM')

sev_regress_tab <- data.frame()
for (out in list_mode) {
  temp <- ebe_regression_func(est_untreat_regress, out, c("age_cat", "vac_group", "severe_cat"))
  sev_regress_tab <- bind_rows(sev_regress_tab, temp, temp[NA_integer_, , drop = FALSE])
}
sev_regress_tab <- sev_regress_tab[-nrow(sev_regress_tab), , drop = FALSE]
print(sev_regress_tab %>% mutate(across(c(estimate, se, lo, hi), ~ round(.x, 3)), p_value = signif(p_value, 3), significant = ifelse(p_value < 0.05, "Significant", "")))

write.csv(sev_regress_tab %>% mutate(across(c(estimate, se, lo, hi), ~ round(.x, 3)), p_value = signif(p_value, 3), significant = ifelse(p_value < 0.05, "Significant", "")),
          file.path(out_dir, "untreat_mode_regression.csv"), row.names = FALSE)

saem_sev_regress_tab <- data.frame()
for (out in list_SAEM) {
  temp <- ebe_regression_func(est_untreat_regress, out, c("age_cat", "vac_group", "severe_cat"))
  saem_sev_regress_tab <- bind_rows(saem_sev_regress_tab, temp, temp[NA_integer_, , drop = FALSE])
}
saem_sev_regress_tab <- saem_sev_regress_tab[-nrow(saem_sev_regress_tab), , drop = FALSE]
print(saem_sev_regress_tab %>% mutate(across(c(estimate, se, lo, hi), ~ round(.x, 3)), p_value = signif(p_value, 3), significant = ifelse(p_value < 0.05, "Significant", "")))

write.csv(saem_sev_regress_tab %>% mutate(across(c(estimate, se, lo, hi), ~ round(.x, 3)), p_value = signif(p_value, 3), significant = ifelse(p_value < 0.05, "Significant", "")),
          file.path(out_dir, "untreat_saem_regression.csv"), row.names = FALSE)


# Supplementary Table 6----
bins_file <- file.path(monolix_dir2, "ChartsData", "VisualPredictiveCheck", "VL_bins.txt")
observations_file <- file.path(monolix_dir2, "ChartsData", "VisualPredictiveCheck", "VL_observations.txt")
percentile_file <- file.path(monolix_dir2, "ChartsData", "VisualPredictiveCheck", "VL_percentiles.txt")
simulation_file <- file.path(monolix_dir2, "ChartsData", "VisualPredictiveCheck", "VL_simulations.txt")

bins_df <- read.csv(bins_file, stringsAsFactors = FALSE)
observations_df <- read.csv(observations_file, stringsAsFactors = FALSE)
percentile_df <- read.csv(percentile_file, stringsAsFactors = FALSE)
simulation_df <- read.csv(simulation_file, stringsAsFactors = FALSE)

observations_df <- observations_df %>%
  rename("id" = "ID") %>%
  filter((censored == 0) & (Antiviral == 0)) %>%
  left_join(
    select(temp_sim_merge_df, id, vac_group, age_ge65, severe_cat),
    by = "id"
  ) %>%
  mutate(age_cat = ifelse(age_ge65 == 1, ">=65", "18-64"),
         age_cat = factor(age_cat, levels = c("18-64", ">=65")))

simulation_df <- simulation_df %>%
  rename("id" = "ID") %>%
  filter(censored == 0) %>%
  left_join(
    select(temp_sim_merge_df, id, vac_group, age_ge65, severe_cat),
    by = "id"
  ) %>%
  mutate(age_cat = ifelse(age_ge65 == 1, ">=65", "18-64"),
         age_cat = factor(age_cat, levels = c("18-64", ">=65")))

bin_width <- 5
breaks <- seq(
  floor(min(observations_df$time) / bin_width) * bin_width,
  (floor(max(observations_df$time) / bin_width) + 1) * bin_width,
  by = bin_width
)

observations_df <- observations_df %>%
  mutate(
    bin = cut(time, breaks, labels = FALSE, right = FALSE),
    bin_mid = (breaks[bin] + breaks[bin + 1L]) / 2
  )

simulation_df <- simulation_df %>%
  mutate(
    bin = cut(time, breaks, labels = FALSE, right = FALSE),
    bin_mid = (breaks[bin] + breaks[bin + 1L]) / 2
  )

get_percentiles <- function(x) {
  tibble(
    percentile = c("P10", "P50", "P90"),
    value = quantile(x, c(0.10, 0.50, 0.90), type = 5, names = FALSE)
  )
}

observe_pct <- observations_df %>%
  group_by(vac_group, age_cat, bin_mid) %>%
  reframe(get_percentiles(VL)) %>%
  rename(observed_vl = value)

sim_pct <- simulation_df %>%
  filter(is.finite(sim_VL)) %>%
  group_by(vac_group, age_cat, bin_mid, rep) %>%
  reframe(get_percentiles(sim_VL)) %>%
  group_by(vac_group, age_cat, bin_mid, percentile) %>%
  summarise(
    lower = quantile(value, 0.05, type = 5),
    upper = quantile(value, 0.95, type = 5),
    n_reps = n_distinct(rep),
    .groups = "drop"
  )

vpc_df <- observe_pct %>%
  left_join(sim_pct, by = c("vac_group", "age_cat", "bin_mid", "percentile")) %>%
  #left_join(pred_pct, by = c("vac_group", "bin_mid", "percentile")) %>%
  mutate(
    band = if_else(percentile == "P50", "Median", "Outer percentiles"),
    outside = observed_vl < lower | observed_vl > upper
  )

p_vpc <- ggplot(vpc_df, aes(bin_mid, group = percentile)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = band), alpha = 0.55) +
  geom_line(aes(y = observed_vl), colour = "#3679A5", linewidth = 0.75) +
  #geom_line(aes(y = simulated_vl), colour = "black", linewidth = 0.75, linetype = '3313') +
  geom_point(aes(y = observed_vl), colour = "#3679A5", size = 1.7) +
  geom_point(
    data = filter(vpc_df, outside),
    aes(y = observed_vl),
    shape = 1, colour = "red", size = 3, stroke = 0.8
  ) +
  facet_grid(age_cat ~ vac_group) +
  scale_fill_manual(
    values = c("Median" = "#F6A1A1", "Outer percentiles" = "#73B8F0")
  ) +
  guides(fill = "none") +
  labs(x = "Days since detection (days)", y = expression(log[10]~"viral load (RNA copies/mL)")) +
  theme_vd() +
  theme(panel.grid.minor = element_blank(),
        panel.spacing.x = grid::unit(0.5, "cm"),
        panel.spacing.y = grid::unit(0.5, "cm")) +
  coord_cartesian(xlim = c(0, 30), ylim = c(0, 10), expand = FALSE)

p_vpc