################################################################
## META-ANALYSIS PIPELINE FOR CURATED fowdata.csv
## Multilevel log response-ratio models with CR2 inference
################################################################

## =========================================================
## 0) PACKAGES
## =========================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(metafor)
  library(clubSandwich)
  library(janitor)
  library(readr)
  library(fs)
  library(glue)
  library(stringr)
  library(scales)
})

## =========================================================
## 1) PATHS AND SETTINGS
## =========================================================
input_csv  <- "fowdata.csv"
output_dir <- "meta_outputs_fowdata_curated_lnrr"
dir_create(output_dir)

# Minimum evidence for reporting a subgroup estimate.
min_effects_subgroup <- 3
min_studies_subgroup <- 2

# Minimum evidence for retaining a named level in broad moderator models.
min_effects_named <- 10
min_studies_named <- 3

# Nutrient treatments used in the prespecified subgroup analysis.
nutrient_levels <- c("N", "P", "NP")

# pH and already-log-transformed outcomes are not suitable for lnRR.
exclude_unit_regex <- regex(
  "log10|log[- ]?transformed|pH units",
  ignore_case = TRUE
)

if (!file.exists(input_csv)) {
  stop("Cannot find '", input_csv, "' in the working directory.")
}

## =========================================================
## 2) HELPERS
## =========================================================
safe_file <- function(x) {
  x |>
    as.character() |>
    str_replace_all("[/\\\\]", "-") |>
    str_replace_all("[:*?\"<>|]", "") |>
    str_replace_all("\\s+", "_") |>
    str_replace_all("_+", "_") |>
    str_trim()
}

theme_pub <- function(base_size = 13) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(size = rel(0.95)),
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
}

p_txt <- function(p) {
  case_when(
    is.na(p) ~ "NA",
    p < 0.001 ~ "<0.001",
    TRUE ~ formatC(p, digits = 3, format = "fg")
  )
}

lnrr_to_percent <- function(x) {
  100 * (exp(x) - 1)
}

tau2_total <- function(model) {
  sum(model$sigma2, na.rm = TRUE)
}

i2_mv_approx <- function(model, df) {
  tau2 <- tau2_total(model)
  typical_vi <- mean(df$vi, na.rm = TRUE)

  if (!is.finite(tau2) ||
      !is.finite(typical_vi) ||
      tau2 + typical_vi <= 0) {
    return(NA_real_)
  }

  100 * tau2 / (tau2 + typical_vi)
}

# Broad domains are derived only for high-level summaries.
# Outcome_Class remains the principal endpoint classification in the updated file.
derive_outcome_domain <- function(outcome_class) {
  case_when(
    outcome_class %in% c(
      "Soil nitrogen pool",
      "Soil carbon pool",
      "Soil phosphorus pool",
      "Soil physicochemical property",
      "Soil pH"
    ) ~ "Soil",

    outcome_class %in% c(
      "Plant biomass",
      "Plant alpha diversity",
      "Plant community structure"
    ) ~ "Plant",

    outcome_class %in% c(
      "Microbial biomass",
      "Microbial functional gene",
      "Extracellular enzyme activity",
      "Microbial community ratio",
      "Bacterial alpha diversity"
    ) ~ "Microbial",

    outcome_class %in% c(
      "AMF abundance",
      "AMF alpha diversity",
      "AMF colonization",
      "Fungal alpha diversity"
    ) ~ "Fungal/AMF",

    outcome_class %in% c(
      "Nematode abundance",
      "Nematode alpha diversity",
      "Nematode beta diversity",
      "Nematode food-web index"
    ) ~ "Nematode",

    outcome_class %in% c(
      "Nitrogen-cycling process",
      "Carbon-cycling process",
      "Ecosystem respiration"
    ) ~ "Biogeochemical process",

    TRUE ~ "Other"
  )
}


# Harmonize spelling and encoding of unit labels.
# This does not force biologically different quantities onto one scale.
standardize_unit_label <- function(x) {
  x |>
    as.character() |>
    str_squish() |>
    str_replace_all("\uFFFDmol", "\u00B5mol") |>
    str_replace_all("\uFFFDg", "\u00B5g") |>
    str_replace_all("\u03BC", "\u00B5") |>
    str_replace_all("umol", "\u00B5mol") |>
    str_replace_all("ug", "\u00B5g") |>
    str_replace_all("\\s*\\^\\s*", "^") |>
    str_replace_all("\\s+", " ")
}

classify_unit_family <- function(unit, metric_type) {
  case_when(
    is.na(unit) ~ "Missing unit",
    str_detect(unit, regex("^pH units?$", ignore_case = TRUE)) ~
      "pH scale",
    str_detect(unit, regex("^log10\\s+copies", ignore_case = TRUE)) ~
      "Log10 abundance",
    str_detect(unit, regex("original reported scale", ignore_case = TRUE)) ~
      "Unknown original scale",
    str_detect(unit, regex("copies\\s+g\\^-1", ignore_case = TRUE)) ~
      "Absolute gene abundance",
    str_detect(unit, regex("nmol\\s+PLFA", ignore_case = TRUE)) ~
      "PLFA abundance",
    str_detect(unit, regex("mg\\s+kg\\^-1\\s+dry matter", ignore_case = TRUE)) ~
      "Mass concentration",
    str_detect(unit, regex("mg\\s+[CNP]\\s+kg\\^-1", ignore_case = TRUE)) ~
      "Element mass concentration",
    str_detect(unit, regex("individuals\\s+kg\\^-1", ignore_case = TRUE)) ~
      "Abundance per soil mass",
    str_detect(unit, regex("individuals\\s+m\\^-2", ignore_case = TRUE)) ~
      "Abundance per area",
    str_detect(unit, regex("count per 1000 sequences", ignore_case = TRUE)) ~
      "Sequencing-standardized richness",
    str_detect(unit, regex("species\\s+plot\\^-1", ignore_case = TRUE)) ~
      "Plot-level richness",
    str_detect(unit, regex("^count$", ignore_case = TRUE)) ~
      "Count/richness",
    str_detect(unit, regex("^unitless$", ignore_case = TRUE)) ~
      "Unitless index or ratio",
    TRUE ~ paste0("Other: ", unit)
  )
}

classify_lnrr_scale <- function(unit_family) {
  case_when(
    unit_family == "pH scale" ~ "Exclude: interval scale",
    unit_family == "Log10 abundance" ~ "Exclude: already log-transformed",
    unit_family == "Unknown original scale" ~ "Exclude: unit unresolved",
    unit_family == "Missing unit" ~ "Review: missing unit",
    TRUE ~ "Eligible ratio scale"
  )
}

fit_mv <- function(df, mods = NULL) {
  if (nrow(df) < 2) {
    stop("At least two effect sizes are required.")
  }

  if (is.null(mods)) {
    rma.mv(
      yi = yi,
      V = vi,
      random = ~ 1 | source_study_id/effect_id,
      data = df,
      method = "REML",
      sparse = TRUE
    )
  } else {
    rma.mv(
      yi = yi,
      V = vi,
      mods = mods,
      random = ~ 1 | source_study_id/effect_id,
      data = df,
      method = "REML",
      sparse = TRUE
    )
  }
}

cr2_test <- function(model, df) {
  coef_test(
    model,
    vcov = "CR2",
    cluster = df$source_study_id,
    test = "Satterthwaite"
  )
}

extract_cr2_column <- function(x, candidates) {
  found <- intersect(candidates, names(x))

  if (length(found) == 0) {
    return(rep(NA_real_, nrow(x)))
  }

  as.numeric(x[[found[1]]])
}

tidy_cr2 <- function(robust) {
  if (is.null(robust)) {
    return(tibble())
  }

  tibble(
    term = rownames(robust),
    estimate_lnRR = extract_cr2_column(
      robust, c("beta", "Estimate", "Coef")
    ),
    SE_CR2 = extract_cr2_column(
      robust, c("SE", "Std. Error")
    ),
    df_CR2 = extract_cr2_column(
      robust, c("df_Satt", "d.f. (Satt)", "df")
    ),
    p_CR2 = extract_cr2_column(
      robust, c("p_Satt", "p-val (Satt)", "p_val")
    )
  )
}

report_intercept_model <- function(model, df, label) {
  robust <- tryCatch(
    cr2_test(model, df),
    error = function(e) NULL
  )

  estimate_model <- as.numeric(coef(model)[1])
  se_model <- sqrt(as.numeric(vcov(model)[1, 1]))
  ci_model <- estimate_model + c(-1, 1) * 1.96 * se_model

  robust_tidy <- tidy_cr2(robust)

  if (nrow(robust_tidy) >= 1 &&
      is.finite(robust_tidy$estimate_lnRR[1]) &&
      is.finite(robust_tidy$SE_CR2[1]) &&
      is.finite(robust_tidy$df_CR2[1]) &&
      robust_tidy$df_CR2[1] > 0) {
    estimate <- robust_tidy$estimate_lnRR[1]
    se_cr2 <- robust_tidy$SE_CR2[1]
    df_cr2 <- robust_tidy$df_CR2[1]
    critical_value <- qt(0.975, df = df_cr2)
    ci <- estimate + c(-1, 1) * critical_value * se_cr2
    p_cr2 <- robust_tidy$p_CR2[1]
  } else {
    estimate <- estimate_model
    se_cr2 <- NA_real_
    df_cr2 <- NA_real_
    ci <- ci_model
    p_cr2 <- NA_real_
  }

  tibble(
    section = label,
    lnRR = estimate,
    lnRR_CI_low = ci[1],
    lnRR_CI_high = ci[2],
    percent_change = lnrr_to_percent(estimate),
    percent_CI_low = lnrr_to_percent(ci[1]),
    percent_CI_high = lnrr_to_percent(ci[2]),
    SE_CR2 = se_cr2,
    df_CR2 = df_cr2,
    p_CR2 = p_cr2,
    QE = suppressWarnings(as.numeric(model$QE)),
    QEp = suppressWarnings(as.numeric(model$QEp)),
    tau2_total = tau2_total(model),
    I2_approx = i2_mv_approx(model, df),
    k_effects = nrow(df),
    k_studies = n_distinct(df$source_study_id)
  )
}

fit_subgroups <- function(
    df,
    subgroup_var,
    min_effects = min_effects_subgroup,
    min_studies = min_studies_subgroup
) {
  groups <- df |>
    filter(!is.na(.data[[subgroup_var]])) |>
    distinct(.data[[subgroup_var]]) |>
    pull()

  map_dfr(groups, function(g) {
    d <- df |>
      filter(.data[[subgroup_var]] == g) |>
      droplevels()

    if (nrow(d) < min_effects ||
        n_distinct(d$source_study_id) < min_studies) {
      return(tibble())
    }

    model <- tryCatch(fit_mv(d), error = function(e) NULL)
    if (is.null(model)) return(tibble())

    report_intercept_model(
      model,
      d,
      label = paste(subgroup_var, "=", as.character(g))
    ) |>
      mutate(
        subgroup_variable = subgroup_var,
        subgroup_level = as.character(g)
      )
  })
}

make_orchard_plot <- function(results, title) {
  if (nrow(results) == 0) return(NULL)

  ggplot(
    results,
    aes(
      x = percent_change,
      y = fct_reorder(subgroup_level, percent_change)
    )
  ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 0.5,
      color = "grey50"
    ) +
    geom_errorbar(
      aes(
        xmin = percent_CI_low,
        xmax = percent_CI_high
      ),
      orientation = "y",
      width = 0.18,
      linewidth = 0.6
    ) +
    geom_point(
      aes(size = k_studies),
      shape = 21,
      fill = "white",
      stroke = 0.8
    ) +
    scale_size_continuous(name = "Source studies") +
    scale_x_continuous(
      name = "Change relative to control (%)",
      breaks = pretty_breaks(n = 6)
    ) +
    labs(title = title, y = NULL) +
    theme_pub(12) +
    theme(legend.position = "bottom")
}

retain_levels <- function(
    df,
    variable,
    min_effects = min_effects_named,
    min_studies = min_studies_named
) {
  df |>
    filter(!is.na(.data[[variable]])) |>
    group_by(.data[[variable]]) |>
    summarise(
      k_effects = n(),
      k_studies = n_distinct(source_study_id),
      .groups = "drop"
    ) |>
    filter(
      k_effects >= min_effects,
      k_studies >= min_studies
    ) |>
    pull(1) |>
    as.character()
}

fit_moderator <- function(df, variable) {
  d <- df |>
    filter(!is.na(.data[[variable]])) |>
    droplevels()

  if (nrow(d) < 10 ||
      n_distinct(d$source_study_id) < 4 ||
      n_distinct(d[[variable]]) < 2) {
    return(NULL)
  }

  model <- tryCatch(
    fit_mv(d, mods = reformulate(variable)),
    error = function(e) NULL
  )

  if (is.null(model)) return(NULL)

  list(
    model = model,
    robust = tryCatch(cr2_test(model, d), error = function(e) NULL),
    data = d
  )
}

## =========================================================
## 3) READ UPDATED DATA
## =========================================================
# The updated file is UTF-8 encoded.
dat_raw <- read_csv(
  input_csv,
  locale = locale(encoding = "UTF-8"),
  show_col_types = FALSE,
  na = c("", "NA", "N/A", "na", "NaN")
) |>
  clean_names() |>
  mutate(
    across(where(is.character), ~ na_if(str_squish(.x), ""))
  )

required <- c(
  "study_id",
  "unique_id",
  "grassland_type",
  "nutrient_combination",
  "metric_type",
  "outcome",
  "outcome_class",
  "unit",
  "treatment_mean",
  "treatment_sd",
  "treatment_n",
  "control_mean",
  "control_sd",
  "control_n"
)

missing_columns <- setdiff(required, names(dat_raw))

if (length(missing_columns) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

extra_columns <- setdiff(names(dat_raw), required)

if (length(extra_columns) > 0) {
  message(
    "Additional columns not used by the analysis: ",
    paste(extra_columns, collapse = ", ")
  )
}

# Remove rows that are fully blank across the required fields.
dat_raw <- dat_raw |>
  filter(if_any(all_of(required), ~ !is.na(.x)))

## =========================================================
## 4) CLEAN AND DERIVE ANALYSIS FIELDS
## =========================================================
dat <- dat_raw |>
  transmute(
    source_study_id = as.character(study_id),
    effect_id = as.character(unique_id),

    grassland_type = as.character(grassland_type),
    nutrient_combination = as.character(nutrient_combination),
    metric_type = as.character(metric_type),
    outcome = as.character(outcome),
    outcome_class = as.character(outcome_class),
    unit_raw = as.character(unit),

    mean_treat = suppressWarnings(as.numeric(treatment_mean)),
    sd_treat = suppressWarnings(as.numeric(treatment_sd)),
    n_treat = suppressWarnings(as.numeric(treatment_n)),

    mean_ctrl = suppressWarnings(as.numeric(control_mean)),
    sd_ctrl = suppressWarnings(as.numeric(control_sd)),
    n_ctrl = suppressWarnings(as.numeric(control_n))
  ) |>
  mutate(
    # Standardize treatment labels defensively.
    nutrient_combination_raw = nutrient_combination,

    nutrient_combination = case_when(
      str_to_upper(nutrient_combination) == "N" ~ "N",
      str_to_upper(nutrient_combination) == "P" ~ "P",
      str_to_upper(nutrient_combination) %in%
        c("NP", "N+P", "N + P", "PN", "P+N", "P + N") ~ "NP",
      is.na(nutrient_combination) ~ NA_character_,
      TRUE ~ NA_character_
    ),

    nutrient_status = case_when(
      nutrient_combination %in% nutrient_levels ~ "Known N/P/NP treatment",
      is.na(nutrient_combination_raw) ~ "Missing nutrient combination",
      TRUE ~ "Unrecognized nutrient label"
    ),

    outcome_domain = derive_outcome_domain(outcome_class),

    unit = standardize_unit_label(unit_raw),
    unit_family = classify_unit_family(unit, metric_type),
    lnrr_scale_status = classify_lnrr_scale(unit_family),

    # Distinguishes outcomes measured using substantively different methods.
    # lnRR is unitless, but this field is useful for diagnostics and
    # sensitivity analyses.
    measurement_endpoint = paste(
      outcome,
      unit_family,
      sep = " | "
    ),

    source_study_id = factor(source_study_id),
    effect_id = factor(effect_id),
    grassland_type = factor(grassland_type),
    nutrient_combination = factor(
      nutrient_combination,
      levels = nutrient_levels
    ),
    nutrient_combination_raw = factor(nutrient_combination_raw),
    nutrient_status = factor(nutrient_status),
    metric_type = factor(metric_type),
    outcome = factor(outcome),
    outcome_class = factor(outcome_class),
    outcome_domain = factor(outcome_domain),
    unit_raw = factor(unit_raw),
    unit = factor(unit),
    unit_family = factor(unit_family),
    lnrr_scale_status = factor(lnrr_scale_status),
    measurement_endpoint = factor(measurement_endpoint),

    unresolved_outcome =
      is.na(outcome_class) |
      is.na(outcome),

    scale_eligible_lnrr =
      as.character(lnrr_scale_status) == "Eligible ratio scale"
  )

if (anyDuplicated(dat$effect_id) > 0) {
  stop("Unique_ID is not unique. Resolve duplicated effect identifiers.")
}

write_csv(
  dat,
  file.path(output_dir, "data_after_cleaning.csv")
)

## =========================================================
## 5) DATA DIAGNOSTICS
## =========================================================
diagnostics <- tibble(
  n_rows = nrow(dat),
  n_effect_ids = n_distinct(dat$effect_id),
  n_source_studies = n_distinct(dat$source_study_id),
  n_outcomes = n_distinct(dat$outcome, na.rm = TRUE),
  n_outcome_classes = n_distinct(dat$outcome_class, na.rm = TRUE),
  n_outcome_domains = n_distinct(dat$outcome_domain, na.rm = TRUE),

  missing_grassland_type = sum(is.na(dat$grassland_type)),
  missing_nutrient_combination = sum(
    dat$nutrient_status == "Missing nutrient combination",
    na.rm = TRUE
  ),
  unrecognized_nutrient_labels = sum(
    dat$nutrient_status == "Unrecognized nutrient label",
    na.rm = TRUE
  ),
  known_N_P_NP_records = sum(
    dat$nutrient_status == "Known N/P/NP treatment",
    na.rm = TRUE
  ),
  missing_outcome = sum(is.na(dat$outcome)),
  unresolved_outcome = sum(dat$unresolved_outcome, na.rm = TRUE),

  nonpositive_treatment_means = sum(dat$mean_treat <= 0, na.rm = TRUE),
  nonpositive_control_means = sum(dat$mean_ctrl <= 0, na.rm = TRUE),
  nonpositive_treatment_sd = sum(dat$sd_treat <= 0, na.rm = TRUE),
  nonpositive_control_sd = sum(dat$sd_ctrl <= 0, na.rm = TRUE),
  sample_size_below_2 = sum(
    dat$n_treat < 2 | dat$n_ctrl < 2,
    na.rm = TRUE
  ),
  excluded_nonratio_or_unresolved_scale = sum(
    !dat$scale_eligible_lnrr,
    na.rm = TRUE
  )
)

write_csv(
  diagnostics,
  file.path(output_dir, "diag_dataset_summary.csv")
)

diagnostic_variables <- c(
  "source_study_id",
  "grassland_type",
  "nutrient_combination",
  "metric_type",
  "outcome_domain",
  "outcome_class",
  "outcome",
  "unit_raw",
  "unit",
  "unit_family",
  "lnrr_scale_status"
)

walk(
  diagnostic_variables,
  function(v) {
    dat |>
      count(.data[[v]], sort = TRUE, name = "k_effects") |>
      write_csv(
        file.path(
          output_dir,
          paste0("diag_counts_", safe_file(v), ".csv")
        )
      )
  }
)

write_csv(
  dat |>
    filter(nutrient_status != "Known N/P/NP treatment"),
  file.path(output_dir, "records_without_known_N_P_NP_treatment.csv")
)

write_csv(
  dat |>
    filter(outcome_domain == "Other") |>
    distinct(outcome_class) |>
    arrange(outcome_class),
  file.path(output_dir, "diag_unmapped_outcome_classes.csv")
)

write_csv(
  dat |>
    count(outcome_domain, outcome_class, name = "k_effects") |>
    arrange(outcome_domain, outcome_class),
  file.path(output_dir, "diag_outcome_class_domain_mapping.csv")
)



# Unit audit: the same named outcome may legitimately use different
# measurement methods. These combinations should be reviewed rather than
# mechanically converted.
unit_audit <- dat |>
  count(
    outcome_domain,
    outcome_class,
    outcome,
    metric_type,
    unit_raw,
    unit,
    unit_family,
    lnrr_scale_status,
    name = "k_effects"
  ) |>
  group_by(outcome_class, outcome) |>
  mutate(
    n_unit_families_for_outcome = n_distinct(unit_family),
    multiple_measurement_families =
      n_unit_families_for_outcome > 1
  ) |>
  ungroup() |>
  arrange(
    desc(multiple_measurement_families),
    outcome_class,
    outcome,
    unit_family
  )

write_csv(
  unit_audit,
  file.path(output_dir, "diag_outcome_unit_audit.csv")
)

write_csv(
  dat |>
    filter(!scale_eligible_lnrr),
  file.path(
    output_dir,
    "records_excluded_nonratio_or_unresolved_units.csv"
  )
)

write_csv(
  unit_audit |>
    filter(multiple_measurement_families),
  file.path(
    output_dir,
    "diag_outcomes_with_multiple_measurement_families.csv"
  )
)

## =========================================================
## 6) EFFECT SIZES: LOG RESPONSE RATIO
## =========================================================
# yi = ln(treatment mean / control mean)
#
# vi = SD_t^2 / (n_t * mean_t^2) +
#      SD_c^2 / (n_c * mean_c^2)
#
# Assumptions:
# - means are strictly positive;
# - SD columns contain standard deviations, not standard errors;
# - n columns contain independent experimental replicates;
# - outcomes are measured on a positive ratio scale;
# - outcomes are not already logarithmically transformed;
# - treatment mean, control mean, and SDs use the same unit within a row.
#
# Multiplying both group means and SDs by the same unit-conversion factor
# leaves yi and vi unchanged. Therefore, raw means are not globally rescaled.

dat_es <- dat |>
  filter(
    scale_eligible_lnrr,
    !unresolved_outcome,
    is.finite(mean_treat),
    is.finite(mean_ctrl),
    is.finite(sd_treat),
    is.finite(sd_ctrl),
    is.finite(n_treat),
    is.finite(n_ctrl),
    mean_treat > 0,
    mean_ctrl > 0,
    sd_treat > 0,
    sd_ctrl > 0,
    n_treat >= 2,
    n_ctrl >= 2
  ) |>
  mutate(
    yi = log(mean_treat / mean_ctrl),

    vi =
      sd_treat^2 / (n_treat * mean_treat^2) +
      sd_ctrl^2 / (n_ctrl * mean_ctrl^2),

    sei = sqrt(vi),
    percent_change = lnrr_to_percent(yi)
  ) |>
  filter(
    is.finite(yi),
    is.finite(vi),
    vi > 0
  ) |>
  droplevels()

if (nrow(dat_es) == 0) {
  stop("No rows remained eligible for lnRR analysis.")
}

write_csv(
  dat_es,
  file.path(output_dir, "effect_sizes_lnRR.csv")
)

# Prespecified N/P/NP analysis dataset.
# Records with missing or unrecognized nutrient labels remain in dat_es for
# overall outcome summaries but are excluded from nutrient comparisons.
dat_es_nutrient <- dat_es |>
  filter(
    nutrient_status == "Known N/P/NP treatment",
    !is.na(nutrient_combination)
  ) |>
  droplevels()

if (nrow(dat_es_nutrient) == 0) {
  stop("No eligible effects had a recognized N, P, or NP treatment label.")
}

write_csv(
  dat_es_nutrient,
  file.path(output_dir, "effect_sizes_lnRR_known_N_P_NP.csv")
)

nutrient_analysis_flow <- tibble(
  stage = c(
    "Eligible lnRR effects",
    "Known N/P/NP treatment",
    "Excluded from N/P/NP analysis"
  ),
  k_records = c(
    nrow(dat_es),
    nrow(dat_es_nutrient),
    nrow(dat_es) - nrow(dat_es_nutrient)
  )
)

write_csv(
  nutrient_analysis_flow,
  file.path(output_dir, "table_nutrient_analysis_flow.csv")
)

## =========================================================
## 7) REPLICATION AND MODEL-READINESS TABLES
## =========================================================
replication_domain <- dat_es |>
  group_by(outcome_domain) |>
  summarise(
    k_effects = n(),
    k_studies = n_distinct(source_study_id),
    .groups = "drop"
  ) |>
  arrange(desc(k_studies), desc(k_effects))

replication_class <- dat_es |>
  group_by(outcome_domain, outcome_class) |>
  summarise(
    k_effects = n(),
    k_studies = n_distinct(source_study_id),
    .groups = "drop"
  ) |>
  arrange(outcome_domain, desc(k_studies), desc(k_effects))

replication_nutrient <- dat_es_nutrient |>
  group_by(outcome_domain, outcome_class, nutrient_combination) |>
  summarise(
    k_effects = n(),
    k_studies = n_distinct(source_study_id),
    .groups = "drop"
  ) |>
  arrange(outcome_domain, outcome_class, nutrient_combination)

replication_outcome <- dat_es |>
  group_by(outcome_domain, outcome_class, outcome) |>
  summarise(
    k_effects = n(),
    k_studies = n_distinct(source_study_id),
    .groups = "drop"
  ) |>
  arrange(outcome_domain, outcome_class, desc(k_studies), desc(k_effects))

model_readiness <- replication_class |>
  mutate(
    evidence_category = case_when(
      k_studies < 3 ~ "Do not pool / descriptive only",
      k_studies < 5 ~ "Very limited / exploratory",
      k_studies < 10 ~ "Moderate but uncertain",
      TRUE ~ "Better-supported"
    ),
    moderator_recommendation = case_when(
      k_studies < 5 ~ "Avoid moderator analysis",
      k_studies < 10 ~ "At most one simple moderator",
      TRUE ~ "One prespecified moderator; add a second cautiously"
    )
  )

write_csv(
  replication_domain,
  file.path(output_dir, "replication_by_outcome_domain.csv")
)
write_csv(
  replication_class,
  file.path(output_dir, "replication_by_outcome_class.csv")
)
write_csv(
  replication_nutrient,
  file.path(output_dir, "replication_by_class_and_nutrient.csv")
)
write_csv(
  replication_outcome,
  file.path(output_dir, "replication_by_outcome.csv")
)
write_csv(
  model_readiness,
  file.path(output_dir, "table_model_readiness.csv")
)

## =========================================================
## 8) COLLAPSE SPARSE LEVELS FOR BROAD MODELS ONLY
## =========================================================
large_outcome_classes <- retain_levels(dat_es, "outcome_class")
large_grassland_types <- retain_levels(dat_es, "grassland_type")

dat_es <- dat_es |>
  mutate(
    outcome_class_k = if_else(
      as.character(outcome_class) %in% large_outcome_classes,
      as.character(outcome_class),
      "Other / low-information outcome classes"
    ),

    grassland_type_k = if_else(
      !is.na(grassland_type) &
        as.character(grassland_type) %in% large_grassland_types,
      as.character(grassland_type),
      "Other / missing / low-information grassland types"
    ),

    outcome_class_k = factor(outcome_class_k),
    grassland_type_k = factor(grassland_type_k)
  )

## =========================================================
## 9) OVERALL DESCRIPTIVE MODEL
## =========================================================
# Interpret cautiously because biologically different endpoints are pooled.

m_overall <- fit_mv(dat_es)

overall_result <- report_intercept_model(
  m_overall,
  dat_es,
  "Overall proportional response across eligible outcomes"
)

write_csv(
  overall_result,
  file.path(output_dir, "report_overall_table.csv")
)

write_csv(
  tidy_cr2(tryCatch(cr2_test(m_overall, dat_es), error = function(e) NULL)),
  file.path(output_dir, "table_overall_model_CR2.csv")
)

writeLines(
  c(
    glue(
      "Average response: {round(overall_result$percent_change, 1)}% ",
      "(CR2 95% CI {round(overall_result$percent_CI_low, 1)}% to ",
      "{round(overall_result$percent_CI_high, 1)}%; ",
      "p={p_txt(overall_result$p_CR2)})."
    ),
    glue(
      "Evidence base: {overall_result$k_effects} effects from ",
      "{overall_result$k_studies} source studies."
    ),
    glue(
      "Approximate heterogeneity: I²={round(overall_result$I2_approx, 1)}%; ",
      "total tau²={round(overall_result$tau2_total, 4)}."
    ),
    "",
    "Caution: this overall model pools biologically different endpoints.",
    "Primary interpretation should use outcome-class-specific models."
  ),
  file.path(output_dir, "report_overall_text.txt")
)

## =========================================================
## 10) PRIMARY SUBGROUP ESTIMATES
## =========================================================
results_domain <- fit_subgroups(dat_es, "outcome_domain")
results_class <- fit_subgroups(dat_es, "outcome_class")
results_nutrient <- fit_subgroups(dat_es_nutrient, "nutrient_combination")

# Grassland type is exploratory because more than half the records are missing it.
results_grassland <- fit_subgroups(dat_es, "grassland_type_k")

write_csv(
  results_domain,
  file.path(output_dir, "report_by_outcome_domain.csv")
)
write_csv(
  results_class,
  file.path(output_dir, "report_by_outcome_class.csv")
)
write_csv(
  results_nutrient,
  file.path(output_dir, "report_by_nutrient_combination.csv")
)
write_csv(
  results_grassland,
  file.path(output_dir, "report_by_grassland_type_exploratory.csv")
)

plots <- list(
  outcome_domain = make_orchard_plot(
    results_domain,
    "Nutrient-addition effects by broad outcome domain"
  ),
  outcome_class = make_orchard_plot(
    results_class,
    "Nutrient-addition effects by outcome class"
  ),
  nutrient = make_orchard_plot(
    results_nutrient,
    "Nutrient-addition effects by nutrient combination"
  ),
  grassland = make_orchard_plot(
    results_grassland,
    "Exploratory effects by grassland type"
  )
)

iwalk(
  plots,
  function(p, nm) {
    if (is.null(p)) return(invisible(NULL))

    ggsave(
      filename = file.path(output_dir, paste0("figure_", nm, ".png")),
      plot = p,
      width = 8.5,
      height = 7,
      dpi = 600,
      bg = "white"
    )
  }
)

## =========================================================
## 11) MAIN MODERATOR MODELS
## =========================================================
# Do not place all variables in one global model.
# The prespecified main moderator is nutrient combination.
# Only recognized N, P, and NP records enter nutrient moderator models.
#
# Outcome class is used primarily to define separate analyses.
# Grassland type is exploratory.
# Functional pathway is analyzed only in a scientifically relevant subset.

moderator_variables <- c(
  "nutrient_combination",
  "outcome_class_k",
  "grassland_type_k"
)

moderator_tests <- map(
  moderator_variables,
  function(v) {
    analysis_data <- if (v == "nutrient_combination") {
      dat_es_nutrient
    } else {
      dat_es
    }

    fit_moderator(analysis_data, v)
  }
)
names(moderator_tests) <- moderator_variables

moderator_coefficients <- imap_dfr(
  moderator_tests,
  function(x, variable) {
    if (is.null(x) || is.null(x$robust)) return(tibble())

    tidy_cr2(x$robust) |>
      mutate(
        moderator = variable,
        k_effects = nrow(x$data),
        k_studies = n_distinct(x$data$source_study_id),
        .before = 1
      )
  }
)

write_csv(
  moderator_coefficients,
  file.path(output_dir, "table_main_moderator_coefficients_CR2.csv")
)

## =========================================================
## 12) PRIMARY MODEL WITHIN EACH OUTCOME CLASS
## =========================================================
# Within each class, fit nutrient combination as the main moderator
# only when at least four studies and at least two nutrient levels occur.

nutrient_within_class <- dat_es_nutrient |>
  filter(
    !is.na(outcome_class),
    !is.na(nutrient_combination)
  ) |>
  group_split(outcome_class) |>
  map(function(d) {
    class_name <- as.character(unique(d$outcome_class))

    if (nrow(d) < 10 ||
        n_distinct(d$source_study_id) < 4 ||
        n_distinct(d$nutrient_combination) < 2) {
      return(NULL)
    }

    model <- tryCatch(
      fit_mv(d, mods = ~ nutrient_combination),
      error = function(e) NULL
    )

    if (is.null(model)) return(NULL)

    list(
      outcome_class = class_name,
      model = model,
      robust = tryCatch(cr2_test(model, d), error = function(e) NULL),
      data = d
    )
  }) |>
  compact()

nutrient_within_class_coefficients <- map_dfr(
  nutrient_within_class,
  function(x) {
    tidy_cr2(x$robust) |>
      mutate(
        outcome_class = x$outcome_class,
        k_effects = nrow(x$data),
        k_studies = n_distinct(x$data$source_study_id),
        .before = 1
      )
  }
)

write_csv(
  nutrient_within_class_coefficients,
  file.path(output_dir, "table_nutrient_within_outcome_class_CR2.csv")
)

## =========================================================
## 13) OUTCOME CLASS × NUTRIENT SUBGROUP ESTIMATES
## =========================================================
class_nutrient_results <- dat_es_nutrient |>
  filter(
    !is.na(outcome_class),
    !is.na(nutrient_combination)
  ) |>
  group_split(outcome_class, nutrient_combination) |>
  map_dfr(function(d) {
    class_name <- as.character(unique(d$outcome_class))
    nutrient_name <- as.character(unique(d$nutrient_combination))

    if (nrow(d) < min_effects_subgroup ||
        n_distinct(d$source_study_id) < min_studies_subgroup) {
      return(tibble())
    }

    model <- tryCatch(fit_mv(d), error = function(e) NULL)
    if (is.null(model)) return(tibble())

    report_intercept_model(
      model,
      d,
      paste(class_name, nutrient_name, sep = " | ")
    ) |>
      mutate(
        outcome_class = class_name,
        nutrient_combination = nutrient_name
      )
  })

write_csv(
  class_nutrient_results,
  file.path(output_dir, "report_outcome_class_by_nutrient.csv")
)


## =========================================================
## 13B) NUTRIENT COMBINATION × OUTCOME CLASS CONTRASTS
## =========================================================
# Purpose:
# 1. Estimate N, P, and NP responses within each outcome class.
# 2. Test direct pairwise contrasts (P - N, NP - N, NP - P).
# 3. Adjust the three pairwise p-values within each outcome class by Holm.
#
# Do not infer differences from overlap/non-overlap of separate confidence
# intervals. The contrast tests below directly test differences in lnRR.
#
# Evidence rules:
# - A cell estimate is reported when it has at least 3 effects from 2 studies.
# - A class-level contrast model requires at least 10 effects, 4 studies,
#   and at least 2 nutrient levels.
# - A particular pairwise contrast is retained only when both nutrient levels
#   contain at least 2 source studies.
#
# Interpretation:
# - A positive contrast means the first treatment has the larger lnRR.
# - Because lnRR is multiplicative, exp(contrast) is a ratio of response ratios.
# - 100 * (exp(contrast) - 1) is the percentage difference between the two
#   treatment response ratios, not a raw difference in outcome means.

nutrient_cell_support <- dat_es_nutrient |>
  filter(
    !is.na(outcome_class),
    !is.na(nutrient_combination)
  ) |>
  mutate(
    nutrient_combination = factor(
      as.character(nutrient_combination),
      levels = nutrient_levels
    )
  ) |>
  count(
    outcome_class,
    nutrient_combination,
    source_study_id,
    name = "k_effects_study"
  ) |>
  summarise(
    k_effects = sum(k_effects_study),
    k_studies = n_distinct(source_study_id),
    .by = c(outcome_class, nutrient_combination)
  ) |>
  complete(
    outcome_class,
    nutrient_combination = factor(
      nutrient_levels,
      levels = nutrient_levels
    ),
    fill = list(k_effects = 0L, k_studies = 0L)
  )

write_csv(
  nutrient_cell_support,
  file.path(
    output_dir,
    "table_support_outcome_class_by_nutrient.csv"
  )
)

# Descriptive class × nutrient estimates using the same multilevel model
# and CR2 inference as elsewhere in the pipeline.
class_nutrient_estimates <- dat_es_nutrient |>
  filter(
    !is.na(outcome_class),
    !is.na(nutrient_combination)
  ) |>
  group_split(outcome_class, nutrient_combination) |>
  map_dfr(function(d) {
    class_name <- as.character(unique(d$outcome_class))
    nutrient_name <- as.character(unique(d$nutrient_combination))

    if (nrow(d) < min_effects_subgroup ||
        n_distinct(d$source_study_id) < min_studies_subgroup) {
      return(tibble())
    }

    model <- tryCatch(fit_mv(d), error = function(e) NULL)
    if (is.null(model)) return(tibble())

    report_intercept_model(
      model,
      d,
      paste(class_name, nutrient_name, sep = " | ")
    ) |>
      mutate(
        outcome_class = class_name,
        nutrient_combination = nutrient_name,
        .before = 1
      )
  })

write_csv(
  class_nutrient_estimates,
  file.path(
    output_dir,
    "report_outcome_class_by_nutrient_estimates.csv"
  )
)

# Helper to pull columns safely from linear_contrast() output.
extract_first_named <- function(x, candidates) {
  nm <- intersect(candidates, names(x))
  if (length(nm) == 0) return(rep(NA_real_, nrow(x)))
  as.numeric(x[[nm[1]]])
}

tidy_linear_contrast <- function(x, contrast_name) {
  if (is.null(x)) return(tibble())

  out <- as.data.frame(x) |>
    rownames_to_column("contrast_row") |>
    clean_names()

  tibble(
    contrast = contrast_name,
    estimate_lnRR_difference = extract_first_named(
      out,
      c("est", "estimate", "beta", "coef")
    ),
    SE_CR2 = extract_first_named(
      out,
      c("se", "std_error")
    ),
    df_CR2 = extract_first_named(
      out,
      c("df", "df_satt", "d_f_satt")
    ),
    p_CR2 = extract_first_named(
      out,
      c("p_val", "p_value", "p_satt")
    ),
    lnRR_CI_low = extract_first_named(
      out,
      c("ci_l", "ci_low", "lower_cl", "lower")
    ),
    lnRR_CI_high = extract_first_named(
      out,
      c("ci_u", "ci_high", "upper_cl", "upper")
    )
  ) |>
    slice(1)
}

contrast_definitions <- tribble(
  ~contrast, ~first, ~second,
  "P - N",    "P",     "N",
  "NP - N",   "NP",    "N",
  "NP - P",   "NP",    "P"
)

fit_class_nutrient_contrasts <- function(d) {
  d <- d |>
    filter(!is.na(nutrient_combination)) |>
    mutate(
      nutrient_combination = factor(
        as.character(nutrient_combination),
        levels = nutrient_levels
      )
    ) |>
    droplevels()

  class_name <- as.character(unique(d$outcome_class))

  support <- d |>
    summarise(
      k_effects = n(),
      k_studies = n_distinct(source_study_id),
      .by = nutrient_combination
    ) |>
    mutate(nutrient_combination = as.character(nutrient_combination))

  if (nrow(d) < 10 ||
      n_distinct(d$source_study_id) < 4 ||
      n_distinct(d$nutrient_combination) < 2) {
    return(tibble())
  }

  model <- tryCatch(
    fit_mv(d, mods = ~ 0 + nutrient_combination),
    error = function(e) NULL
  )
  if (is.null(model)) return(tibble())

  V_CR2 <- tryCatch(
    vcovCR(
      model,
      cluster = d$source_study_id,
      type = "CR2"
    ),
    error = function(e) NULL
  )
  if (is.null(V_CR2)) return(tibble())

  coef_names <- names(coef(model))

  map_dfr(seq_len(nrow(contrast_definitions)), function(i) {
    first <- contrast_definitions$first[i]
    second <- contrast_definitions$second[i]
    contrast_name <- contrast_definitions$contrast[i]

    first_support <- support |>
      filter(nutrient_combination == first)
    second_support <- support |>
      filter(nutrient_combination == second)

    if (nrow(first_support) == 0 ||
        nrow(second_support) == 0 ||
        first_support$k_studies < 2 ||
        second_support$k_studies < 2) {
      return(tibble())
    }

    first_coef <- paste0("nutrient_combination", first)
    second_coef <- paste0("nutrient_combination", second)

    if (!all(c(first_coef, second_coef) %in% coef_names)) {
      return(tibble())
    }

    L <- matrix(
      0,
      nrow = 1,
      ncol = length(coef_names),
      dimnames = list(contrast_name, coef_names)
    )
    L[1, first_coef] <- 1
    L[1, second_coef] <- -1

    result <- tryCatch(
      linear_contrast(
        model,
        vcov = V_CR2,
        contrasts = L,
        level = 0.95,
        test = "Satterthwaite",
        p_values = TRUE
      ),
      error = function(e) NULL
    )

    tidy_linear_contrast(result, contrast_name) |>
      mutate(
        outcome_class = class_name,
        first = first,
        second = second,
        k_effects_first = first_support$k_effects,
        k_studies_first = first_support$k_studies,
        k_effects_second = second_support$k_effects,
        k_studies_second = second_support$k_studies,
        .before = 1
      )
  })
}

class_nutrient_contrasts <- dat_es_nutrient |>
  filter(
    !is.na(outcome_class),
    !is.na(nutrient_combination)
  ) |>
  group_split(outcome_class) |>
  map_dfr(fit_class_nutrient_contrasts) |>
  group_by(outcome_class) |>
  mutate(
    p_Holm_within_class = p.adjust(p_CR2, method = "holm"),
    response_ratio_ratio = exp(estimate_lnRR_difference),
    percent_difference_in_response_ratio =
      100 * (response_ratio_ratio - 1),
    ratio_CI_low = exp(lnRR_CI_low),
    ratio_CI_high = exp(lnRR_CI_high),
    evidence = case_when(
      is.na(p_Holm_within_class) ~ "Not estimable",
      p_Holm_within_class < 0.05 &
        lnRR_CI_low > 0 ~ "First treatment larger",
      p_Holm_within_class < 0.05 &
        lnRR_CI_high < 0 ~ "Second treatment larger",
      TRUE ~ "No clear difference"
    )
  ) |>
  ungroup()

write_csv(
  class_nutrient_contrasts,
  file.path(
    output_dir,
    "table_pairwise_nutrient_contrasts_within_outcome_class_CR2.csv"
  )
)

# Summarize the observed ordering of point estimates. This is descriptive:
# it does not by itself establish that an expected pattern occurred.
observed_nutrient_order <- class_nutrient_estimates |>
  filter(
    nutrient_combination %in% nutrient_levels
  ) |>
  arrange(
    outcome_class,
    desc(lnRR)
  ) |>
  summarise(
    observed_order = paste(nutrient_combination, collapse = " > "),
    n_supported_levels = n_distinct(nutrient_combination),
    .by = outcome_class
  )

pattern_summary <- observed_nutrient_order |>
  left_join(
    class_nutrient_contrasts |>
      summarise(
        n_pairwise_tests = n(),
        n_clear_pairwise_differences = sum(
          p_Holm_within_class < 0.05,
          na.rm = TRUE
        ),
        min_pairwise_df_CR2 = suppressWarnings(
          min(df_CR2, na.rm = TRUE)
        ),
        .by = outcome_class
      ),
    by = "outcome_class"
  ) |>
  mutate(
    min_pairwise_df_CR2 = if_else(
      is.infinite(min_pairwise_df_CR2),
      NA_real_,
      min_pairwise_df_CR2
    ),
    interpretation = case_when(
      n_supported_levels < 3 ~
        "Incomplete N/P/NP evidence",
      is.na(n_pairwise_tests) | n_pairwise_tests == 0 ~
        "Descriptive ordering only",
      n_clear_pairwise_differences == 0 ~
        "Ordering observed, but no adjusted pairwise difference",
      TRUE ~
        "At least one adjusted pairwise difference supports separation"
    )
  )

write_csv(
  pattern_summary,
  file.path(
    output_dir,
    "report_observed_N_P_NP_patterns_by_outcome_class.csv"
  )
)

# Plot class-specific estimates. Faceting keeps biologically different
# outcome classes separate.
if (nrow(class_nutrient_estimates) > 0) {
  p_class_nutrient <- class_nutrient_estimates |>
    mutate(
      nutrient_combination = factor(
        nutrient_combination,
        levels = nutrient_levels
      )
    ) |>
    ggplot(
      aes(
        x = nutrient_combination,
        y = percent_change,
        ymin = percent_CI_low,
        ymax = percent_CI_high
      )
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.4,
      color = "grey50"
    ) +
    geom_errorbar(width = 0.15) +
    geom_point(
      aes(size = k_studies),
      shape = 21,
      fill = "white"
    ) +
    facet_wrap(
      vars(outcome_class),
      scales = "free_y"
    ) +
    scale_size_continuous(name = "Source studies") +
    labs(
      title = "N, P, and NP responses within outcome classes",
      subtitle = "Points are multilevel lnRR estimates transformed to percent change; bars are CR2 95% CIs",
      x = "Nutrient combination",
      y = "Change relative to control (%)"
    ) +
    theme_pub(11) +
    theme(
      legend.position = "bottom",
      strip.text = element_text(face = "bold")
    )

  ggsave(
    filename = file.path(
      output_dir,
      "figure_N_P_NP_by_outcome_class.png"
    ),
    plot = p_class_nutrient,
    width = 13,
    height = 10,
    dpi = 600,
    bg = "white"
  )
}

## =========================================================
## 15) LEAVE-ONE-STUDY-OUT SENSITIVITY
## =========================================================
loo_results <- map_dfr(
  levels(dat_es$source_study_id),
  function(study_removed) {
    d <- dat_es |>
      filter(source_study_id != study_removed) |>
      droplevels()

    if (nrow(d) < 3 ||
        n_distinct(d$source_study_id) < 2) {
      return(tibble())
    }

    model <- tryCatch(fit_mv(d), error = function(e) NULL)
    if (is.null(model)) return(tibble())

    estimate <- as.numeric(coef(model)[1])

    tibble(
      source_study_removed = study_removed,
      lnRR = estimate,
      percent_change = lnrr_to_percent(estimate)
    )
  }
)

write_csv(
  loo_results,
  file.path(output_dir, "table_leave_one_source_study_out.csv")
)

if (nrow(loo_results) > 0) {
  p_loo <- ggplot(
    loo_results,
    aes(
      x = fct_reorder(source_study_removed, percent_change),
      y = percent_change
    )
  ) +
    geom_hline(
      yintercept = overall_result$percent_change,
      linetype = "dashed"
    ) +
    geom_point(size = 2) +
    coord_flip() +
    labs(
      title = "Leave-one-source-study-out sensitivity",
      subtitle = "Dashed line is the full-data estimate",
      x = "Source study removed",
      y = "Average change relative to control (%)"
    ) +
    theme_pub(12)

  ggsave(
    filename = file.path(
      output_dir,
      "figure_leave_one_source_study_out.png"
    ),
    plot = p_loo,
    width = 8,
    height = 6.5,
    dpi = 600,
    bg = "white"
  )
}

## =========================================================
## 16) SMALL-STUDY DIAGNOSTICS
## =========================================================
# Exploratory only.
# Aggregate to one estimate per study × outcome class first.

agg_for_bias <- dat_es |>
  group_by(source_study_id, outcome_class) |>
  summarise(
    sum_weights = sum(1 / vi, na.rm = TRUE),
    yi = weighted.mean(yi, w = 1 / vi, na.rm = TRUE),
    vi = if_else(sum_weights > 0, 1 / sum_weights, NA_real_),
    sei = sqrt(vi),
    .groups = "drop"
  ) |>
  filter(
    is.finite(yi),
    is.finite(vi),
    vi > 0
  )

bias_results <- agg_for_bias |>
  group_split(outcome_class) |>
  map_dfr(function(d) {
    class_name <- as.character(unique(d$outcome_class))
    k_studies <- n_distinct(d$source_study_id)

    if (k_studies < 10) {
      return(
        tibble(
          outcome_class = class_name,
          k_source_studies = k_studies,
          Egger_p = NA_real_,
          note = "Not run because fewer than 10 source studies"
        )
      )
    }

    model <- tryCatch(
      rma(yi = yi, vi = vi, data = d, method = "REML"),
      error = function(e) NULL
    )

    if (is.null(model)) {
      return(
        tibble(
          outcome_class = class_name,
          k_source_studies = k_studies,
          Egger_p = NA_real_,
          note = "Model failed"
        )
      )
    }

    egger <- tryCatch(
      regtest(model, model = "rma", predictor = "sei"),
      error = function(e) NULL
    )

    tibble(
      outcome_class = class_name,
      k_source_studies = k_studies,
      Egger_p = if (!is.null(egger)) as.numeric(egger$pval) else NA_real_,
      note = "Exploratory; based on study-level aggregated estimates"
    )
  })

write_csv(
  bias_results,
  file.path(output_dir, "table_small_study_diagnostics.csv")
)

## =========================================================
## 17) EXCLUSION FLOW
## =========================================================
complete_inputs <- with(
  dat,
  is.finite(mean_treat) &
    is.finite(mean_ctrl) &
    is.finite(sd_treat) &
    is.finite(sd_ctrl) &
    is.finite(n_treat) &
    is.finite(n_ctrl)
)

positive_means <- with(
  dat,
  mean_treat > 0 & mean_ctrl > 0
)

positive_sds <- with(
  dat,
  sd_treat > 0 & sd_ctrl > 0
)

adequate_n <- with(
  dat,
  n_treat >= 2 & n_ctrl >= 2
)

exclusion_flow <- tibble(
  stage = c(
    "Populated records",
    "Resolved outcome class",
    "Eligible non-logarithmic scale",
    "Complete effect-size inputs",
    "Positive means",
    "Positive SDs",
    "Sample sizes at least 2",
    "Valid finite lnRR and variance"
  ),
  k_records = c(
    nrow(dat),

    sum(!dat$unresolved_outcome, na.rm = TRUE),

    sum(
      !dat$unresolved_outcome &
        dat$scale_eligible_lnrr,
      na.rm = TRUE
    ),

    sum(
      !dat$unresolved_outcome &
        dat$scale_eligible_lnrr &
        complete_inputs,
      na.rm = TRUE
    ),

    sum(
      !dat$unresolved_outcome &
        dat$scale_eligible_lnrr &
        complete_inputs &
        positive_means,
      na.rm = TRUE
    ),

    sum(
      !dat$unresolved_outcome &
        dat$scale_eligible_lnrr &
        complete_inputs &
        positive_means &
        positive_sds,
      na.rm = TRUE
    ),

    sum(
      !dat$unresolved_outcome &
        dat$scale_eligible_lnrr &
        complete_inputs &
        positive_means &
        positive_sds &
        adequate_n,
      na.rm = TRUE
    ),

    nrow(dat_es)
  )
)

write_csv(
  exclusion_flow,
  file.path(output_dir, "table_effect_size_exclusion_flow.csv")
)

## =========================================================
## 18) SOFTWARE VERSIONS
## =========================================================
packages_used <- c(
  "tidyverse",
  "metafor",
  "clubSandwich",
  "janitor",
  "readr",
  "fs",
  "glue",
  "stringr",
  "scales"
)

software_versions <- tibble(
  R = R.version.string,
  package = packages_used,
  version = map_chr(
    packages_used,
    ~ as.character(packageVersion(.x))
  )
)

write_csv(
  software_versions,
  file.path(output_dir, "table_software_versions.csv")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)

## =========================================================
## 19) DATASET-SPECIFIC AUDIT
## =========================================================
dataset_specific_audit <- tibble(
  item = c(
    "Rows",
    "Unique effects",
    "Source studies",
    "Outcome classes",
    "Distinct units",
    "Missing nutrient labels",
    "Eligible lnRR effects",
    "Eligible N/P/NP effects"
  ),
  value = c(
    nrow(dat),
    n_distinct(dat$effect_id),
    n_distinct(dat$source_study_id),
    n_distinct(dat$outcome_class),
    n_distinct(dat$unit),
    sum(is.na(dat$nutrient_combination)),
    nrow(dat_es),
    nrow(dat_es_nutrient)
  )
)

write_csv(
  dataset_specific_audit,
  file.path(output_dir, "diag_dataset_specific_audit.csv")
)

## =========================================================
## 20) FINAL SUMMARY
## =========================================================
message("Meta-analysis completed.")
message("Outputs saved in: ", output_dir)
message("Primary effect size: log response ratio (lnRR).")
message("Source-study cluster: Study_ID.")
message("Effect identifier: Unique_ID.")
message("Populated records: ", nrow(dat))
message("Eligible lnRR effects: ", nrow(dat_es))
message(
  "Eligible effects with known N/P/NP treatment: ",
  nrow(dat_es_nutrient)
)
message(
  "Eligible effects excluded from N/P/NP comparisons: ",
  nrow(dat_es) - nrow(dat_es_nutrient)
)
message(
  "Source studies represented: ",
  n_distinct(dat_es$source_study_id)
)
message(
  "Outcome classes represented: ",
  n_distinct(dat_es$outcome_class)
)
message(
  "Primary interpretation: nutrient combination within outcome classes."
)
