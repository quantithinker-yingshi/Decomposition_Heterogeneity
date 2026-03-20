rm(list = ls())

############################
## 0. Load packages
############################
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(stringr)
library(tibble)
library(faircause)
library(sensemakr)
library(patchwork)

############################
## 1. Data preparation
############################

data0 <- read.csv("data_bi_imp_longi.csv")

## Use imputed SES
data <- subset(data0, select = -highSES)
names(data)[names(data) == "highSES_imp"] <- "highSES"

data_use <- data %>%
  mutate(
    depression   = as.numeric(depression),
    highPaconfli = as.integer(highPaconfli),
    resilience   = as.numeric(resilience),
    selfEsteem   = as.numeric(selfEsteem),
    personfun    = as.numeric(personfun),
    school       = factor(school, levels = c(1, 2, 3),
                          labels = c("School 1", "School 2", "School 3")),
    gender       = factor(gender, levels = c(1, 2),
                          labels = c("Male", "Female")),
    only_child   = factor(only_child, levels = c(1, 2),
                          labels = c("Only child", "Not only child")),
    homeplace    = factor(homeplace, levels = c(1, 2, 3),
                          labels = c("Rural", "Town", "City")),
    highSES      = factor(highSES, levels = c(0, 1),
                          labels = c("Low SES", "High SES"))
  )

str(data_use)

############################
## 2. Descriptive statistics
############################

table(data_use$gender)

## Overall summary by exposure group
desc_by_x <- data_use %>%
  group_by(highPaconfli) %>%
  summarise(
    n = n(),
    mean_depression = mean(depression),
    sd_depression = sd(depression),
    mean_resilience = mean(resilience),
    sd_resilience = sd(resilience),
    mean_selfEsteem = mean(selfEsteem),
    sd_selfEsteem = sd(selfEsteem),
    mean_personfun = mean(personfun),
    sd_personfun = sd(personfun),
    .groups = "drop"
  )

xtable::xtable(desc_by_x)

## Cross-tabulations for baseline covariates
with(data_use, table(highPaconfli, school))
with(data_use, table(highPaconfli, gender))
with(data_use, table(highPaconfli, only_child))
with(data_use, table(highPaconfli, highSES))
with(data_use, table(highPaconfli, homeplace))

############################
## 3. Overall Total Variation
############################
## TV_{0,1}(Y) = E(Y | X = 1) - E(Y | X = 0)

tv_overall <- data_use %>%
  summarise(
    TV = mean(depression[highPaconfli == 1]) -
      mean(depression[highPaconfli == 0])
  )

tv_overall

############################
## 4. Observed variation heterogeneity
############################
## subgroup-specific observed difference:
## TV_{0,1}(Y | S = s) = E(Y | X = 1, S = s) - E(Y | X = 0, S = s)

tv_by_group <- function(dt, group_var) {
  dt %>%
    group_by(.data[[group_var]]) %>%
    summarise(
      n = n(),
      n_x1 = sum(highPaconfli == 1),
      n_x0 = sum(highPaconfli == 0),
      mean_y_x1 = mean(depression[highPaconfli == 1]),
      mean_y_x0 = mean(depression[highPaconfli == 0]),
      TV = mean_y_x1 - mean_y_x0,
      .groups = "drop"
    )
}

tv_school     <- tv_by_group(data_use, "school")
tv_gender     <- tv_by_group(data_use, "gender")
tv_only_child <- tv_by_group(data_use, "only_child")
tv_homeplace  <- tv_by_group(data_use, "homeplace")
tv_highSES    <- tv_by_group(data_use, "highSES")

tv_school
tv_gender
tv_only_child
tv_homeplace
tv_highSES

############################
## 5. Overlap diagnostics
############################
## Check P(X = 1 | Z, W)

ps_mod <- glm(
  highPaconfli ~ school + gender + only_child + highSES + homeplace +
    resilience + selfEsteem + personfun,
  data = data_use,
  family = binomial()
)

data_use$ps <- predict(ps_mod, type = "response")

summary(data_use$ps)

table(cut(data_use$ps, c(0, .05, .1, .9, .95, 1), include.lowest = TRUE))

extreme_ps <- subset(data_use, ps < 0.05 | ps > 0.95)
nrow(extreme_ps)

## Plot propensity score distribution by exposure group
ggplot(data_use, aes(x = ps, fill = factor(highPaconfli))) +
  geom_histogram(alpha = 0.5, bins = 30, position = "identity") +
  theme_bw() +
  labs(
    x = "Estimated propensity score",
    y = "Count",
    fill = "High interparental conflict",
    title = "Overlap diagnostic: propensity score distribution"
  )

############################
## 6. Overall variation decomposition
############################
## X = highPaconfli
## Z = school, gender, only_child, highSES, homeplace
## W = resilience, selfEsteem, personfun
## Y = depression

X <- "highPaconfli"
Z <- c("school", "gender", "only_child", "highSES", "homeplace")
W <- c("resilience", "selfEsteem", "personfun")
Y <- "depression"

fcb <- fairness_cookbook(
  data = data_use,
  X = X,
  Z = Z,
  W = W,
  Y = Y,
  x0 = 0,
  x1 = 1,
  method = "medDML",
  model = "ranger"
)

summary(fcb)

pdf(file = "vdecomp.pdf", width = 5, height = 4)
autoplot(fcb) +
  labs(
    title = "Variation decomposition of depression difference",
    y = "Difference in depression"
  ) +
  theme_minimal() +
  scale_x_discrete(
    labels = c("Total Variation", "Direct", "Indirect", "Confounded"),
    name = "Pathway"
  ) +
  scale_fill_discrete(
    labels = c("Total Variation", "Direct", "Indirect", "Confounded"),
    name = "Pathway"
  )
dev.off()

############################
## 7. Helper functions
############################

parse_fcb <- function(fcb_obj) {
  txt <- capture.output(summary(fcb_obj))
  decomp_line <- txt[grepl("TV_x0x1\\(y\\)", txt)]
  
  vals <- str_match_all(decomp_line, "\\((-?[0-9.]+)\\)")[[1]][, 2]
  vals <- as.numeric(vals)
  
  tibble(
    TV = vals[1],
    DE = vals[2],
    IE_reported = vals[3],
    SE = vals[4],
    IE_contribution = -vals[3]
  )
}

overall_decomp <- parse_fcb(fcb)
overall_decomp

############################
## 8A. Understanding the spurious variation
############################
## Examine baseline covariate distributions across X

tab_prop <- function(dt, zvar) {
  dt %>%
    count(highPaconfli, .data[[zvar]]) %>%
    group_by(highPaconfli) %>%
    mutate(prop = n / sum(n)) %>%
    ungroup()
}

sp_school     <- tab_prop(data_use, "school")
sp_gender     <- tab_prop(data_use, "gender")
sp_only_child <- tab_prop(data_use, "only_child")
sp_highSES    <- tab_prop(data_use, "highSES")
sp_homeplace  <- tab_prop(data_use, "homeplace")

plot_spurious <- function(tab_dat, xvar, title_txt) {
  ggplot(tab_dat, aes_string(x = xvar, y = "prop", fill = "factor(highPaconfli)")) +
    geom_col(position = "dodge") +
    theme_bw() +
    labs(
      x = title_txt,
      y = "Proportion within exposure group",
      fill = "High interparental conflict"
    ) +
    theme(
      axis.text.x = element_text(size = 8),
      axis.text.y = element_text(size = 8),
      axis.title = element_text(size = 9),
      plot.title = element_text(size = 10),
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 9)
    )
}

p1 <- plot_spurious(sp_gender, "gender", "Gender")
p2 <- plot_spurious(sp_highSES, "highSES", "Family socioeconomic status")
p3 <- plot_spurious(sp_school, "school", "School")
p4 <- plot_spurious(sp_only_child, "only_child", "Only-child status")
p5 <- plot_spurious(sp_homeplace, "homeplace", "Residence location")

combined_plot <- (p1 + p2 + p3 + p4 + p5) +
  plot_layout(ncol = 5, guides = "collect") &
  theme(legend.position = "bottom")

combined_plot

ggsave(
  "spurious_associations.pdf",
  combined_plot,
  width = 10,
  height = 4,
  units = "in"
)

############################
## 8B. z-specific DE and IE by gender and SES
############################
##   z-DE_{x0,x1}(Y | Zj = z)
##   z-IE_{x1,x0}(Y | Zj = z)

z_all <- c("school", "gender", "only_child", "highSES", "homeplace")
w_all <- c("resilience", "selfEsteem", "personfun")

run_z_decomp <- function(dt, z_name, z_level,
                         x_var = "highPaconfli",
                         y_var = "depression",
                         z_vars_all = c("school", "gender", "only_child", "highSES", "homeplace"),
                         w_vars_all = c("resilience", "selfEsteem", "personfun")) {
  
  dt_sub <- dt %>% filter(.data[[z_name]] == z_level)
  z_vars <- setdiff(z_vars_all, z_name)
  
  fcb_sub <- fairness_cookbook(
    data = dt_sub,
    X = x_var,
    Z = z_vars,
    W = w_vars_all,
    Y = y_var,
    x0 = 0,
    x1 = 1,
    method = "medDML",
    model = "ranger"
  )
  
  parse_fcb(fcb_sub) %>%
    transmute(
      TV = TV,
      z_DE = DE,
      z_IE_reported = IE_reported,
      z_SE = SE,
      z_IE_contribution = IE_contribution
    ) %>%
    mutate(
      z_variable = z_name,
      z_level = as.character(z_level),
      n = nrow(dt_sub),
      n_x1 = sum(dt_sub[[x_var]] == 1, na.rm = TRUE),
      n_x0 = sum(dt_sub[[x_var]] == 0, na.rm = TRUE)
    )
}

## z-DE and z-IE by gender
z_gender_res <- map_dfr(levels(data_use$gender), function(g) {
  run_z_decomp(
    dt = data_use,
    z_name = "gender",
    z_level = g
  )
})

z_gender_res

## z-DE and z-IE by SES
z_ses_res <- map_dfr(levels(data_use$highSES), function(s) {
  run_z_decomp(
    dt = data_use,
    z_name = "highSES",
    z_level = s
  )
})

z_ses_res

## Combine results
z_decomp_res <- bind_rows(z_gender_res, z_ses_res)
z_decomp_res

## Tidy table for plotting
z_plot_dat <- z_decomp_res %>%
  select(z_variable, z_level, z_DE, z_IE_contribution) %>%
  pivot_longer(
    cols = c(z_DE, z_IE_contribution),
    names_to = "component",
    values_to = "estimate"
  ) %>%
  mutate(
    component = recode(
      component,
      z_DE = "z-DE",
      z_IE_contribution = "z-IE"
    ),
    z_variable = recode(
      z_variable,
      gender = "Gender",
      highSES = "Family SES"
    )
  )

z_plot_dat

## Plot z-DE and z-IE
ggplot(z_plot_dat, aes(x = z_level, y = estimate, fill = component)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  facet_wrap(~ z_variable, scales = "free_x") +
  theme_bw() +
  labs(
    x = NULL,
    y = "Estimated component",
    fill = NULL,
    title = "z-specific direct and indirect components by gender and family SES"
  )

############################
## 8C. Bootstrap CI for z-DE and z-IE
############################
## Percentile bootstrap within each fixed z stratum

boot_z_decomp <- function(dt, z_name, z_level, B = 200, seed = 1234,
                          x_var = "highPaconfli",
                          y_var = "depression",
                          z_vars_all = c("school", "gender", "only_child", "highSES", "homeplace"),
                          w_vars_all = c("resilience", "selfEsteem", "personfun")) {
  set.seed(seed)
  
  dt_sub <- dt %>% filter(.data[[z_name]] == z_level)
  z_vars <- setdiff(z_vars_all, z_name)
  
  est0 <- run_z_decomp(
    dt = dt,
    z_name = z_name,
    z_level = z_level,
    x_var = x_var,
    y_var = y_var,
    z_vars_all = z_vars_all,
    w_vars_all = w_vars_all
  )
  
  boot_res <- map_dfr(seq_len(B), function(b) {
    idx <- sample(seq_len(nrow(dt_sub)), size = nrow(dt_sub), replace = TRUE)
    dt_b <- dt_sub[idx, ]
    
    out <- tryCatch({
      fcb_b <- fairness_cookbook(
        data = dt_b,
        X = x_var,
        Z = z_vars,
        W = w_vars_all,
        Y = y_var,
        x0 = 0,
        x1 = 1,
        method = "medDML",
        model = "ranger"
      )
      
      parse_fcb(fcb_b) %>%
        transmute(
          z_DE = DE,
          z_IE_contribution = IE_contribution
        )
    }, error = function(e) {
      NULL
    })
    
    out
  })
  
  ci <- boot_res %>%
    summarise(
      z_DE_l = quantile(z_DE, 0.025, na.rm = TRUE),
      z_DE_u = quantile(z_DE, 0.975, na.rm = TRUE),
      z_IE_l = quantile(z_IE_contribution, 0.025, na.rm = TRUE),
      z_IE_u = quantile(z_IE_contribution, 0.975, na.rm = TRUE)
    )
  
  bind_cols(est0, ci)
}

## Bootstrap by gender
z_gender_boot <- map_dfr(levels(data_use$gender), function(g) {
  boot_z_decomp(
    dt = data_use,
    z_name = "gender",
    z_level = g,
    B = 200
  )
})

z_gender_boot

## Bootstrap by SES
z_ses_boot <- map_dfr(levels(data_use$highSES), function(s) {
  boot_z_decomp(
    dt = data_use,
    z_name = "highSES",
    z_level = s,
    B = 200
  )
})

z_ses_boot

z_boot_res <- bind_rows(z_gender_boot, z_ses_boot)
z_boot_res

## Forest plot with bootstrap CI
z_boot_plot <- z_boot_res %>%
  select(z_variable, z_level, z_DE, z_DE_l, z_DE_u, z_IE_contribution, z_IE_l, z_IE_u) %>%
  pivot_longer(
    cols = c(z_DE, z_IE_contribution),
    names_to = "component",
    values_to = "estimate"
  ) %>%
  mutate(
    lower = case_when(
      component == "z_DE" ~ z_DE_l,
      component == "z_IE_contribution" ~ z_IE_l
    ),
    upper = case_when(
      component == "z_DE" ~ z_DE_u,
      component == "z_IE_contribution" ~ z_IE_u
    ),
    component = recode(
      component,
      z_DE = "z-DE",
      z_IE_contribution = "z-IE"
    ),
    z_variable = recode(
      z_variable,
      gender = "Gender",
      highSES = "Family SES"
    )
  ) %>%
  select(z_variable, z_level, component, estimate, lower, upper)

z_boot_plot

pdf(file = "vdecomp_het.pdf", width = 5, height = 4)
ggplot(z_boot_plot,
       aes(x = estimate, y = z_level, color = component)) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbarh(
    aes(xmin = lower, xmax = upper),
    position = position_dodge(width = 0.5),
    height = 0.2
  ) +
  facet_wrap(~ z_variable, scales = "free_y") +
  theme_bw() +
  labs(
    x = "Estimated component",
    y = NULL,
    color = NULL,
    title = "z-specific components with bootstrap CIs"
  )
dev.off()

############################
## 8D. Mediator models to understand the indirect pathway
############################
## These models examine how X is associated with each mediator
## after adjusting for subgroup-specific covariates.
## This helps explain which mediators may be driving z-IE.

# extract coefficient and p value safely
extract_lm_result <- function(fit, term = "highPaconfli") {
  coefs <- summary(fit)$coefficients
  
  if (!term %in% rownames(coefs)) {
    return(tibble(beta_x = NA_real_, p_val = NA_real_))
  }
  
  tibble(
    beta_x = coefs[term, "Estimate"],
    p_val  = coefs[term, "Pr(>|t|)"]
  )
}

## By gender
med_models_gender <- map_dfr(levels(data_use$gender), function(g) {
  dt_sub <- data_use %>% filter(gender == g)
  
  fit_r <- lm(
    resilience ~ highPaconfli + school + only_child + highSES + homeplace,
    data = dt_sub
  )
  
  fit_s <- lm(
    selfEsteem ~ highPaconfli + school + only_child + highSES + homeplace,
    data = dt_sub
  )
  
  fit_p <- lm(
    personfun ~ highPaconfli + school + only_child + highSES + homeplace,
    data = dt_sub
  )
  
  bind_rows(
    extract_lm_result(fit_r),
    extract_lm_result(fit_s),
    extract_lm_result(fit_p)
  ) %>%
    mutate(
      subgroup_type = "Gender",
      subgroup = g,
      mediator = c("Resilience", "Self-esteem", "Personality functioning"),
      .before = 1
    )
})

## By SES
med_models_ses <- map_dfr(levels(data_use$highSES), function(s) {
  dt_sub <- data_use %>% filter(highSES == s)
  
  fit_r <- lm(
    resilience ~ highPaconfli + school + gender + only_child + homeplace,
    data = dt_sub
  )
  
  fit_s <- lm(
    selfEsteem ~ highPaconfli + school + gender + only_child + homeplace,
    data = dt_sub
  )
  
  fit_p <- lm(
    personfun ~ highPaconfli + school + gender + only_child + homeplace,
    data = dt_sub
  )
  
  bind_rows(
    extract_lm_result(fit_r),
    extract_lm_result(fit_s),
    extract_lm_result(fit_p)
  ) %>%
    mutate(
      subgroup_type = "SES",
      subgroup = s,
      mediator = c("Resilience", "Self-esteem", "Personality functioning"),
      .before = 1
    )
})

med_plot_dat <- bind_rows(med_models_gender, med_models_ses) %>%
  mutate(
    mediator = factor(
      mediator,
      levels = c("Resilience", "Self-esteem", "Personality functioning")
    ),
    sig = case_when(
      is.na(p_val)   ~ "",
      p_val < .001   ~ "***",
      p_val < .01    ~ "**",
      p_val < .05    ~ "*",
      TRUE           ~ ""
    ),
    # place stars above positive bars and below negative bars
    star_y = case_when(
      is.na(beta_x) ~ NA_real_,
      beta_x >= 0   ~ beta_x + 0.04 * max(abs(beta_x), na.rm = TRUE),
      beta_x < 0    ~ beta_x - 0.04 * max(abs(beta_x), na.rm = TRUE)
    ),
    vjust_star = ifelse(beta_x >= 0, 0, 1)
  )

pdf(file = "medi.pdf", width = 7, height = 6)
ggplot(med_plot_dat, aes(x = mediator, y = beta_x, fill = subgroup)) +
  geom_col(
    position = position_dodge(width = 0.7),
    width = 0.6
  ) +
  geom_text(
    aes(y = star_y, label = sig, group = subgroup),
    position = position_dodge(width = 0.7),
    vjust = med_plot_dat$vjust_star,
    size = 5,
    na.rm = TRUE
  ) +
  facet_wrap(~ subgroup_type, scales = "free_x") +
  labs(
    x = NULL,
    y = "Coefficient of high interparental conflict",
    fill = NULL,
    title = "Mediators that drive the indirect pathway"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    plot.title = element_text(face = "bold"),
    legend.position = "top",
    panel.grid.minor = element_blank()
  )
dev.off()

############################
## 9. Sensitivity Analysis for Unobserved Confounding
############################

## Main linear model
fit_main <- lm(
  depression ~ highPaconfli + school + gender + only_child + highSES + homeplace,
  data = data_use
)

summary(fit_main)

## Extract the treatment coefficient
beta_hat <- coef(summary(fit_main))["highPaconfli", "Estimate"]
se_hat   <- coef(summary(fit_main))["highPaconfli", "Std. Error"]
t_val    <- coef(summary(fit_main))["highPaconfli", "t value"]
df_res   <- df.residual(fit_main)

beta_hat
se_hat
t_val
df_res

## Robustness Value
sens_obj <- sensemakr(
  model = fit_main,
  treatment = "highPaconfli",
  q = 1,       # enough to explain away the estimate
  alpha = 0.05
)

summary(sens_obj)

## Extract RV
rv_pkg <- sens_obj$sensitivity_stats$rv_q
rv_pkg

## Contour plot

pdf("sensi.pdf", width = 4, height = 4)
plot(sens_obj)
dev.off()

############################
## 10. Save results
############################

save.image(file = "ParentConDep.Rdata")