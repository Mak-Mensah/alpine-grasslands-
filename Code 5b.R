################################################################
## PUBLICATION-READY TABLES AND FIGURES
## Fertilization effects in alpine meadows
##
## Input folder:
##   meta_outputs_fowdata_curated_lnrr
##
## Output folder:
##   meta_outputs_fowdata_curated_lnrr/publication_ready
##
## Main outputs:
##   Table_1_evidence_base.csv / .docx
##   Table_2_overall_and_outcome_effects.csv / .docx
##   Table_3_nutrient_combination_effects.csv / .docx
##   Table_4_nutrient_by_outcome_effects.csv / .docx
##   Table_5_pairwise_nutrient_contrasts.csv / .docx
##
## Supplementary outputs:
##   Table_S1_heterogeneity_and_robustness.csv / .docx
##   Table_S2_small_study_diagnostics.csv / .docx
##   Table_S3_model_readiness.csv / .docx
##
## Figures:
##   Fig_1_outcome_class_effects.tiff / .png
##   Fig_2_nutrient_combination_effects.tiff / .png
##   Fig_3_N_P_NP_by_outcome_class.tiff / .png
##   Fig_4_leave_one_source_study_out.tiff / .png
##
## Notes:
##   - Uses the outputs created by the curated lnRR meta-analysis pipeline.
##   - Exact values are read from the exported CSV files.
##   - Broad outcome-domain and grassland-type results are treated as
##     supplementary because they duplicate more specific analyses or contain
##     only one retained grassland type.
##   - Pairwise comparisons use Holm-adjusted CR2 p-values where available.
################################################################

## =========================================================
## 0) PACKAGES
## =========================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(readr)
  library(stringr)
  library(forcats)
  library(glue)
  library(janitor)
  library(flextable)
  library(officer)
  library(scales)
})

## =========================================================
## 1) PATHS
## =========================================================
output_dir <- "meta_outputs_fowdata_curated_lnrr"
pub_dir <- file.path(output_dir, "publication_ready")
dir.create(pub_dir, showWarnings = FALSE, recursive = TRUE)

required_files <- c(
  "effect_sizes_lnRR.csv",
  "effect_sizes_lnRR_known_N_P_NP.csv",
  "diag_dataset_summary.csv",
  "table_effect_size_exclusion_flow.csv",
  "table_nutrient_analysis_flow.csv",
  "replication_by_outcome_class.csv",
  "replication_by_class_and_nutrient.csv",
  "report_overall_table.csv",
  "report_by_outcome_class.csv",
  "report_by_nutrient_combination.csv",
  "report_outcome_class_by_nutrient_estimates.csv",
  "table_support_outcome_class_by_nutrient.csv",
  "table_pairwise_nutrient_contrasts_within_outcome_class_CR2.csv",
  "table_leave_one_source_study_out.csv"
)

optional_files <- c(
  "report_by_outcome_domain.csv",
  "report_by_grassland_type_exploratory.csv",
  "table_main_moderator_coefficients_CR2.csv",
  "table_nutrient_within_outcome_class_CR2.csv",
  "report_observed_N_P_NP_patterns_by_outcome_class.csv",
  "table_small_study_diagnostics.csv",
  "table_model_readiness.csv"
)

missing_files <- required_files[
  !file.exists(file.path(output_dir, required_files))
]

if (length(missing_files) > 0) {
  stop(
    "These required files are missing from ", output_dir, ":\n",
    paste(missing_files, collapse = "\n")
  )
}

## =========================================================
## 2) HELPER FUNCTIONS
## =========================================================
fmt_num <- function(x, digits = 2) {
  ifelse(
    is.na(x) | !is.finite(as.numeric(x)),
    "",
    formatC(as.numeric(x), format = "f", digits = digits)
  )
}

fmt_int <- function(x) {
  ifelse(
    is.na(x) | !is.finite(as.numeric(x)),
    "",
    formatC(as.numeric(x), format = "f", digits = 0)
  )
}

fmt_p <- function(p) {
  case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "<0.001",
    TRUE ~ fmt_num(p, 3)
  )
}

fmt_ci <- function(est, lo, hi, digits = 1, suffix = "") {
  ifelse(
    is.na(est) | is.na(lo) | is.na(hi),
    "",
    glue(
      "{fmt_num(est, digits)}{suffix} ",
      "({fmt_num(lo, digits)} to {fmt_num(hi, digits)}{suffix})"
    )
  )
}

fmt_lnrr_ci <- function(est, lo, hi, digits = 3) {
  ifelse(
    is.na(est) | is.na(lo) | is.na(hi),
    "",
    glue(
      "{fmt_num(est, digits)} ",
      "({fmt_num(lo, digits)} to {fmt_num(hi, digits)})"
    )
  )
}

safe_min <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  min(x, na.rm = TRUE)
}

safe_max <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  max(x, na.rm = TRUE)
}

theme_pub <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      plot.title = element_text(face = "bold", size = base_size + 2),
      plot.subtitle = element_text(size = base_size),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold"),
      legend.position = "bottom",
      strip.background = element_rect(fill = "grey95", color = NA),
      strip.text = element_text(face = "bold")
    )
}

make_ft <- function(
    df,
    caption,
    font_size = 8.5,
    first_col_left = TRUE
) {
  ft <- flextable(df) |>
    set_caption(caption) |>
    theme_booktabs() |>
    fontsize(size = font_size, part = "all") |>
    font(fontname = "Arial", part = "all") |>
    align(align = "center", part = "all") |>
    autofit()

  if (first_col_left && ncol(df) >= 1) {
    ft <- ft |>
      align(j = 1, align = "left", part = "all")
  }

  ft
}

read_required <- function(filename) {
  read_csv(
    file.path(output_dir, filename),
    show_col_types = FALSE
  ) |>
    clean_names()
}

read_optional <- function(filename) {
  path <- file.path(output_dir, filename)

  if (!file.exists(path)) {
    return(tibble())
  }

  read_csv(path, show_col_types = FALSE) |>
    clean_names()
}

save_table_outputs <- function(
    df,
    csv_name,
    docx_name,
    caption,
    font_size = 8.5,
    first_col_left = TRUE
) {
  write_csv(df, file.path(pub_dir, csv_name))

  ft <- make_ft(
    df,
    caption = caption,
    font_size = font_size,
    first_col_left = first_col_left
  )

  save_as_docx(
    ft,
    path = file.path(pub_dir, docx_name)
  )
}

save_figure <- function(
    plot,
    stem,
    width_mm,
    height_mm
) {
  ggsave(
    filename = file.path(pub_dir, paste0(stem, ".tiff")),
    plot = plot,
    width = width_mm,
    height = height_mm,
    units = "mm",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )

  ggsave(
    filename = file.path(pub_dir, paste0(stem, ".png")),
    plot = plot,
    width = width_mm,
    height = height_mm,
    units = "mm",
    dpi = 600,
    bg = "white"
  )
}

clean_subgroup_level <- function(x) {
  x |>
    as.character() |>
    str_squish()
}

nutrient_order <- c("N", "P", "NP")

outcome_order <- c(
  "Plant biomass",
  "Soil nitrogen pool",
  "Soil carbon pool",
  "Microbial biomass"
)

evidence_label <- function(k_studies) {
  case_when(
    is.na(k_studies) ~ "",
    k_studies < 3 ~ "Descriptive only",
    k_studies < 5 ~ "Very limited",
    k_studies < 10 ~ "Moderate",
    TRUE ~ "Better-supported"
  )
}

## =========================================================
## 3) READ ANALYSIS OUTPUTS
## =========================================================
dat_es <- read_required("effect_sizes_lnRR.csv")
dat_es_nutrient <- read_required(
  "effect_sizes_lnRR_known_N_P_NP.csv"
)

diag_summary <- read_required("diag_dataset_summary.csv")
exclusion_flow <- read_required(
  "table_effect_size_exclusion_flow.csv"
)
nutrient_flow <- read_required(
  "table_nutrient_analysis_flow.csv"
)

rep_class <- read_required(
  "replication_by_outcome_class.csv"
)
rep_class_nutrient <- read_required(
  "replication_by_class_and_nutrient.csv"
)

overall_raw <- read_required("report_overall_table.csv")
class_raw <- read_required("report_by_outcome_class.csv")
nutrient_raw <- read_required(
  "report_by_nutrient_combination.csv"
)
class_nutrient_raw <- read_required(
  "report_outcome_class_by_nutrient_estimates.csv"
)
class_nutrient_support <- read_required(
  "table_support_outcome_class_by_nutrient.csv"
)
contrast_raw <- read_required(
  "table_pairwise_nutrient_contrasts_within_outcome_class_CR2.csv"
)
loo_raw <- read_required(
  "table_leave_one_source_study_out.csv"
)

domain_raw <- read_optional("report_by_outcome_domain.csv")
grassland_raw <- read_optional(
  "report_by_grassland_type_exploratory.csv"
)
moderator_raw <- read_optional(
  "table_main_moderator_coefficients_CR2.csv"
)
within_class_raw <- read_optional(
  "table_nutrient_within_outcome_class_CR2.csv"
)
pattern_raw <- read_optional(
  "report_observed_N_P_NP_patterns_by_outcome_class.csv"
)
bias_raw <- read_optional(
  "table_small_study_diagnostics.csv"
)
model_readiness_raw <- read_optional(
  "table_model_readiness.csv"
)

## =========================================================
## 4) STANDARDIZE KEY LABELS AND ORDER
## =========================================================
class_raw <- class_raw |>
  mutate(
    subgroup_level = clean_subgroup_level(subgroup_level),
    outcome_class = factor(
      subgroup_level,
      levels = outcome_order
    )
  )

nutrient_raw <- nutrient_raw |>
  mutate(
    subgroup_level = clean_subgroup_level(subgroup_level),
    nutrient_combination = factor(
      subgroup_level,
      levels = nutrient_order
    )
  )

class_nutrient_raw <- class_nutrient_raw |>
  mutate(
    outcome_class = clean_subgroup_level(outcome_class),
    nutrient_combination = factor(
      nutrient_combination,
      levels = nutrient_order
    ),
    outcome_class = factor(
      outcome_class,
      levels = outcome_order
    )
  )

class_nutrient_support <- class_nutrient_support |>
  mutate(
    outcome_class = clean_subgroup_level(outcome_class),
    nutrient_combination = factor(
      nutrient_combination,
      levels = nutrient_order
    )
  )

contrast_raw <- contrast_raw |>
  mutate(
    outcome_class = clean_subgroup_level(outcome_class)
  )

## =========================================================
## 5) TABLE 1. EVIDENCE BASE AND DATASET STRUCTURE
## =========================================================
n_effects <- nrow(dat_es)
n_studies <- n_distinct(dat_es$source_study_id)
n_nutrient_effects <- nrow(dat_es_nutrient)
n_nutrient_studies <- n_distinct(dat_es_nutrient$source_study_id)
n_outcome_classes <- n_distinct(dat_es$outcome_class)
n_outcomes <- n_distinct(dat_es$outcome)

n_excluded_from_nutrient <- n_effects - n_nutrient_effects

grassland_text <- dat_es |>
  filter(!is.na(grassland_type)) |>
  count(grassland_type, sort = TRUE) |>
  mutate(
    txt = glue(
      "{grassland_type} ",
      "(k = {n}; {fmt_num(100 * n / sum(n), 1)}%)"
    )
  ) |>
  pull(txt) |>
  paste(collapse = "; ")

if (identical(grassland_text, character(0)) ||
    is.na(grassland_text) ||
    grassland_text == "") {
  grassland_text <- "Not reported"
}

nutrient_counts <- dat_es_nutrient |>
  count(nutrient_combination, name = "k_effects") |>
  left_join(
    dat_es_nutrient |>
      summarise(
        k_studies = n_distinct(source_study_id),
        .by = nutrient_combination
      ),
    by = "nutrient_combination"
  ) |>
  mutate(
    nutrient_combination = factor(
      nutrient_combination,
      levels = nutrient_order
    ),
    Component = paste0(
      "Nutrient treatment: ",
      nutrient_combination
    ),
    Summary = glue(
      "{k_effects} effects from {k_studies} studies"
    )
  ) |>
  arrange(nutrient_combination) |>
  select(Component, Summary)

outcome_counts <- rep_class |>
  mutate(
    outcome_class = as.character(outcome_class),
    outcome_class = factor(
      outcome_class,
      levels = outcome_order
    ),
    Component = paste0(
      "Outcome class: ",
      outcome_class
    ),
    Summary = glue(
      "{k_effects} effects from {k_studies} studies"
    )
  ) |>
  arrange(outcome_class) |>
  filter(!is.na(outcome_class)) |>
  select(Component, Summary)

table1_summary <- tibble(
  Component = c(
    "Eligible lnRR effect sizes",
    "Independent source studies",
    "Effect-size metric",
    "Eligible N/P/NP effect sizes",
    "Studies represented in N/P/NP analysis",
    "Effects excluded from N/P/NP comparisons",
    "Distinct outcomes",
    "Retained outcome classes",
    "Grassland type representation",
    "Minimum subgroup evidence",
    "Primary statistical model"
  ),
  Summary = c(
    as.character(n_effects),
    as.character(n_studies),
    "Log response ratio, ln(treatment mean/control mean)",
    as.character(n_nutrient_effects),
    as.character(n_nutrient_studies),
    as.character(n_excluded_from_nutrient),
    as.character(n_outcomes),
    as.character(n_outcome_classes),
    grassland_text,
    "At least 3 effects from at least 2 source studies",
    "Multilevel REML model with CR2 cluster-robust inference"
  )
)

table1 <- bind_rows(
  table1_summary,
  nutrient_counts,
  outcome_counts
)

save_table_outputs(
  table1,
  csv_name = "Table_1_evidence_base.csv",
  docx_name = "Table_1_evidence_base.docx",
  caption = paste(
    "Table 1. Evidence base, nutrient-treatment representation,",
    "and retained outcome classes."
  ),
  font_size = 8.5
)

## =========================================================
## 6) TABLE 2. OVERALL AND OUTCOME-CLASS EFFECTS
## =========================================================
overall_tbl <- overall_raw |>
  transmute(
    Group = "Overall",
    lnrr = ln_rr,
    lnrr_ci_low = ln_rr_ci_low,
    lnrr_ci_high = ln_rr_ci_high,
    percent_change,
    percent_ci_low,
    percent_ci_high,
    se_cr2,
    df_cr2,
    p_cr2,
    qe,
    q_ep,
    tau2_total,
    i2_approx,
    k_effects,
    k_studies
  )

class_tbl <- class_raw |>
  transmute(
    Group = as.character(outcome_class),
    lnrr = ln_rr,
    lnrr_ci_low = ln_rr_ci_low,
    lnrr_ci_high = ln_rr_ci_high,
    percent_change,
    percent_ci_low,
    percent_ci_high,
    se_cr2,
    df_cr2,
    p_cr2,
    qe,
    q_ep,
    tau2_total,
    i2_approx,
    k_effects,
    k_studies
  ) |>
  filter(!is.na(Group))

table2 <- bind_rows(overall_tbl, class_tbl) |>
  mutate(
    Group = factor(
      Group,
      levels = c("Overall", outcome_order)
    )
  ) |>
  arrange(Group) |>
  transmute(
    Group = as.character(Group),
    `lnRR (95% CI)` = fmt_lnrr_ci(
      lnrr,
      lnrr_ci_low,
      lnrr_ci_high
    ),
    `Change relative to control, % (95% CI)` = fmt_ci(
      percent_change,
      percent_ci_low,
      percent_ci_high,
      digits = 1,
      suffix = "%"
    ),
    `CR2 p` = fmt_p(p_cr2),
    `CR2 df` = fmt_num(df_cr2, 1),
    Effects = fmt_int(k_effects),
    Studies = fmt_int(k_studies),
    `Q_E` = fmt_num(qe, 2),
    `p(Q_E)` = fmt_p(q_ep),
    `I² (%)` = fmt_num(i2_approx, 1),
    `Total τ²` = fmt_num(tau2_total, 4)
  )

save_table_outputs(
  table2,
  csv_name = "Table_2_overall_and_outcome_effects.csv",
  docx_name = "Table_2_overall_and_outcome_effects.docx",
  caption = paste(
    "Table 2. Overall and outcome-specific responses",
    "to nutrient addition in alpine meadows."
  ),
  font_size = 7.3
)

## =========================================================
## 7) TABLE 3. OVERALL EFFECTS BY NUTRIENT COMBINATION
## =========================================================
table3 <- nutrient_raw |>
  arrange(nutrient_combination) |>
  transmute(
    `Nutrient combination` = as.character(
      nutrient_combination
    ),
    `lnRR (95% CI)` = fmt_lnrr_ci(
      ln_rr,
      ln_rr_ci_low,
      ln_rr_ci_high
    ),
    `Change relative to control, % (95% CI)` = fmt_ci(
      percent_change,
      percent_ci_low,
      percent_ci_high,
      digits = 1,
      suffix = "%"
    ),
    `CR2 p` = fmt_p(p_cr2),
    `CR2 df` = fmt_num(df_cr2, 1),
    Effects = fmt_int(k_effects),
    Studies = fmt_int(k_studies),
    `Q_E` = fmt_num(qe, 2),
    `p(Q_E)` = fmt_p(q_ep),
    `I² (%)` = fmt_num(i2_approx, 1),
    `Total τ²` = fmt_num(tau2_total, 4)
  )

save_table_outputs(
  table3,
  csv_name = "Table_3_nutrient_combination_effects.csv",
  docx_name = "Table_3_nutrient_combination_effects.docx",
  caption = paste(
    "Table 3. Overall effects of N, P, and combined NP addition."
  ),
  font_size = 7.5
)

## =========================================================
## 8) TABLE 4. NUTRIENT-SPECIFIC RESPONSES WITHIN OUTCOME CLASSES
## =========================================================
support_small <- class_nutrient_support |>
  transmute(
    outcome_class = as.character(outcome_class),
    nutrient_combination = as.character(
      nutrient_combination
    ),
    support_effects = k_effects,
    support_studies = k_studies
  )

class_nutrient_joined <- class_nutrient_raw |>
  mutate(
    outcome_class_chr = as.character(outcome_class),
    nutrient_chr = as.character(nutrient_combination)
  ) |>
  left_join(
    support_small,
    by = c(
      "outcome_class_chr" = "outcome_class",
      "nutrient_chr" = "nutrient_combination"
    )
  ) |>
  mutate(
    final_effects = ifelse(
      is.na(support_effects),
      k_effects,
      support_effects
    ),
    final_studies = ifelse(
      is.na(support_studies),
      k_studies,
      support_studies
    ),
    Evidence = evidence_label(final_studies)
  )

table4 <- class_nutrient_joined |>
  arrange(outcome_class, nutrient_combination) |>
  transmute(
    `Outcome class` = outcome_class_chr,
    Treatment = nutrient_chr,
    `lnRR (95% CI)` = fmt_lnrr_ci(
      ln_rr,
      ln_rr_ci_low,
      ln_rr_ci_high
    ),
    `Change relative to control, % (95% CI)` = fmt_ci(
      percent_change,
      percent_ci_low,
      percent_ci_high,
      digits = 1,
      suffix = "%"
    ),
    `CR2 p` = fmt_p(p_cr2),
    `CR2 df` = fmt_num(df_cr2, 1),
    Effects = fmt_int(final_effects),
    Studies = fmt_int(final_studies),
    Evidence,
    `I² (%)` = fmt_num(i2_approx, 1),
    `Total τ²` = fmt_num(tau2_total, 4)
  )

save_table_outputs(
  table4,
  csv_name = "Table_4_nutrient_by_outcome_effects.csv",
  docx_name = "Table_4_nutrient_by_outcome_effects.docx",
  caption = paste(
    "Table 4. N-, P-, and NP-specific responses within retained",
    "plant, soil, and microbial outcome classes."
  ),
  font_size = 6.8
)

## =========================================================
## 9) TABLE 5. DIRECT PAIRWISE NUTRIENT CONTRASTS
## =========================================================
if (nrow(contrast_raw) > 0) {
  table5 <- contrast_raw |>
    arrange(
      factor(outcome_class, levels = outcome_order),
      contrast
    ) |>
    transmute(
      `Outcome class` = outcome_class,
      Contrast = contrast,
      `lnRR difference (95% CI)` = fmt_lnrr_ci(
        estimate_ln_rr_difference,
        ln_rr_ci_low,
        ln_rr_ci_high
      ),
      `Difference between response ratios, %` = fmt_num(
        percent_difference_in_response_ratio,
        1
      ),
      `CR2 p` = fmt_p(p_cr2),
      `Holm-adjusted p` = fmt_p(
        p_holm_within_class
      ),
      `CR2 df` = fmt_num(df_cr2, 1),
      `First treatment: effects/studies` = glue(
        "{fmt_int(k_effects_first)}/",
        "{fmt_int(k_studies_first)}"
      ),
      `Second treatment: effects/studies` = glue(
        "{fmt_int(k_effects_second)}/",
        "{fmt_int(k_studies_second)}"
      ),
      Evidence = evidence
    )

  save_table_outputs(
    table5,
    csv_name = "Table_5_pairwise_nutrient_contrasts.csv",
    docx_name = "Table_5_pairwise_nutrient_contrasts.docx",
    caption = paste(
      "Table 5. Direct CR2 pairwise contrasts among N, P, and NP",
      "within outcome classes. P-values are Holm-adjusted within",
      "each outcome class."
    ),
    font_size = 6.7
  )
}

## =========================================================
## 10) SUPPLEMENTARY TABLE S1. HETEROGENEITY AND ROBUSTNESS
## =========================================================
loo_summary <- tibble(
  Analysis = c(
    "Full-data pooled estimate",
    "Minimum leave-one-source-study-out estimate",
    "Maximum leave-one-source-study-out estimate",
    "Leave-one-source-study-out range"
  ),
  `Percent change` = c(
    overall_raw$percent_change[1],
    safe_min(loo_raw$percent_change),
    safe_max(loo_raw$percent_change),
    safe_max(loo_raw$percent_change) -
      safe_min(loo_raw$percent_change)
  )
)

heterogeneity_summary <- bind_rows(
  overall_raw |>
    transmute(
      Analysis = "Overall",
      qe,
      q_ep,
      tau2_total,
      i2_approx,
      k_effects,
      k_studies
    ),
  class_raw |>
    transmute(
      Analysis = subgroup_level,
      qe,
      q_ep,
      tau2_total,
      i2_approx,
      k_effects,
      k_studies
    ),
  nutrient_raw |>
    transmute(
      Analysis = paste0(
        "Nutrient: ",
        subgroup_level
      ),
      qe,
      q_ep,
      tau2_total,
      i2_approx,
      k_effects,
      k_studies
    )
) |>
  transmute(
    Analysis,
    `Q_E` = fmt_num(qe, 2),
    `p(Q_E)` = fmt_p(q_ep),
    `Total τ²` = fmt_num(tau2_total, 4),
    `I² (%)` = fmt_num(i2_approx, 1),
    Effects = fmt_int(k_effects),
    Studies = fmt_int(k_studies)
  )

loo_summary_formatted <- loo_summary |>
  transmute(
    Analysis,
    `Q_E` = "",
    `p(Q_E)` = "",
    `Total τ²` = "",
    `I² (%)` = "",
    Effects = "",
    Studies = "",
    `Additional result` = glue(
      "{fmt_num(`Percent change`, 1)}%"
    )
  )

heterogeneity_formatted <- heterogeneity_summary |>
  mutate(`Additional result` = "")

table_s1 <- bind_rows(
  heterogeneity_formatted,
  loo_summary_formatted
)

save_table_outputs(
  table_s1,
  csv_name = "Table_S1_heterogeneity_and_robustness.csv",
  docx_name = "Table_S1_heterogeneity_and_robustness.docx",
  caption = paste(
    "Table S1. Residual heterogeneity and leave-one-source-study-out",
    "robustness summary."
  ),
  font_size = 7.2
)

## =========================================================
## 11) SUPPLEMENTARY TABLE S2. SMALL-STUDY DIAGNOSTICS
## =========================================================
if (nrow(bias_raw) > 0) {
  table_s2 <- bias_raw |>
    transmute(
      `Outcome class` = outcome_class,
      `Source studies` = fmt_int(k_source_studies),
      `Egger p` = fmt_p(egger_p),
      Note = note
    )

  save_table_outputs(
    table_s2,
    csv_name = "Table_S2_small_study_diagnostics.csv",
    docx_name = "Table_S2_small_study_diagnostics.docx",
    caption = paste(
      "Table S2. Exploratory small-study-effect diagnostics",
      "based on study-level aggregated estimates."
    ),
    font_size = 8
  )
}

## =========================================================
## 12) SUPPLEMENTARY TABLE S3. MODEL READINESS
## =========================================================
if (nrow(model_readiness_raw) > 0) {
  table_s3 <- model_readiness_raw |>
    transmute(
      `Outcome domain` = outcome_domain,
      `Outcome class` = outcome_class,
      Effects = fmt_int(k_effects),
      Studies = fmt_int(k_studies),
      `Evidence category` = evidence_category,
      `Moderator recommendation` = moderator_recommendation
    )

  save_table_outputs(
    table_s3,
    csv_name = "Table_S3_model_readiness.csv",
    docx_name = "Table_S3_model_readiness.docx",
    caption = paste(
      "Table S3. Evidence strength and model-readiness assessment",
      "for retained outcome classes."
    ),
    font_size = 7.5
  )
}

## =========================================================
## 13) FIGURE 1. OUTCOME-CLASS EFFECTS
## =========================================================
fig1_dat <- class_raw |>
  filter(!is.na(outcome_class)) |>
  mutate(
    outcome_class = fct_relevel(
      outcome_class,
      rev(outcome_order)
    )
  )

fig1 <- ggplot(
  fig1_dat,
  aes(
    x = percent_change,
    y = outcome_class
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey40"
  ) +
  geom_errorbar(
    aes(
      xmin = percent_ci_low,
      xmax = percent_ci_high
    ),
    orientation = "y",
    width = 0.18,
    linewidth = 0.6
  ) +
  geom_point(
    aes(size = k_studies),
    shape = 21,
    fill = "white",
    stroke = 0.9
  ) +
  scale_size_continuous(
    range = c(2.8, 6.5),
    name = "Source studies"
  ) +
  scale_x_continuous(
    breaks = pretty_breaks(n = 6)
  ) +
  labs(
    title = "Nutrient-addition effects by outcome class",
    subtitle = paste(
      "Multilevel lnRR estimates transformed to percent change;",
      "bars are CR2 95% confidence intervals"
    ),
    x = "Change relative to control (%)",
    y = NULL
  ) +
  theme_pub(11)

save_figure(
  fig1,
  stem = "Fig_1_outcome_class_effects",
  width_mm = 180,
  height_mm = 125
)

## =========================================================
## 14) FIGURE 2. NUTRIENT-COMBINATION EFFECTS
## =========================================================
fig2_dat <- nutrient_raw |>
  mutate(
    nutrient_combination = factor(
      nutrient_combination,
      levels = rev(nutrient_order)
    )
  )

fig2 <- ggplot(
  fig2_dat,
  aes(
    x = percent_change,
    y = nutrient_combination
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey40"
  ) +
  geom_errorbar(
    aes(
      xmin = percent_ci_low,
      xmax = percent_ci_high
    ),
    orientation = "y",
    width = 0.18,
    linewidth = 0.6
  ) +
  geom_point(
    aes(size = k_studies),
    shape = 21,
    fill = "white",
    stroke = 0.9
  ) +
  scale_size_continuous(
    range = c(2.8, 6.5),
    name = "Source studies"
  ) +
  scale_x_continuous(
    breaks = pretty_breaks(n = 6)
  ) +
  labs(
    title = "Nutrient-addition effects by nutrient combination",
    subtitle = paste(
      "N, P, and NP estimates pool the retained outcome classes"
    ),
    x = "Change relative to control (%)",
    y = NULL
  ) +
  theme_pub(11)

save_figure(
  fig2,
  stem = "Fig_2_nutrient_combination_effects",
  width_mm = 180,
  height_mm = 115
)

## =========================================================
## 15) FIGURE 3. N, P, AND NP WITHIN OUTCOME CLASSES
## =========================================================
fig3_dat <- class_nutrient_joined |>
  mutate(
    outcome_class = factor(
      outcome_class_chr,
      levels = outcome_order
    ),
    nutrient_combination = factor(
      nutrient_chr,
      levels = nutrient_order
    )
  )

fig3 <- ggplot(
  fig3_dat,
  aes(
    x = nutrient_combination,
    y = percent_change,
    ymin = percent_ci_low,
    ymax = percent_ci_high
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey45"
  ) +
  geom_errorbar(
    width = 0.15,
    linewidth = 0.55
  ) +
  geom_point(
    aes(size = final_studies),
    shape = 21,
    fill = "white",
    stroke = 0.8
  ) +
  facet_wrap(
    vars(outcome_class),
    scales = "free_y",
    ncol = 2
  ) +
  scale_size_continuous(
    range = c(2.5, 6),
    name = "Source studies"
  ) +
  labs(
    title = "N, P, and NP responses within outcome classes",
    subtitle = paste(
      "Points are multilevel lnRR estimates transformed to percent change;",
      "bars are CR2 95% confidence intervals"
    ),
    x = "Nutrient combination",
    y = "Change relative to control (%)"
  ) +
  theme_pub(10.5) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

save_figure(
  fig3,
  stem = "Fig_3_N_P_NP_by_outcome_class",
  width_mm = 190,
  height_mm = 175
)

## =========================================================
## 16) FIGURE 4. SIMPLIFIED LEAVE-ONE-SOURCE-STUDY-OUT
## =========================================================
loo_min <- safe_min(loo_raw$percent_change)
loo_max <- safe_max(loo_raw$percent_change)
overall_percent <- overall_raw$percent_change[1]
overall_low <- overall_raw$percent_ci_low[1]
overall_high <- overall_raw$percent_ci_high[1]

fig4 <- ggplot(
  loo_raw,
  aes(
    x = percent_change,
    y = 1
  )
) +
  annotate(
    "rect",
    xmin = overall_low,
    xmax = overall_high,
    ymin = -Inf,
    ymax = Inf,
    alpha = 0.08
  ) +
  geom_vline(
    xintercept = overall_percent,
    linetype = "dashed",
    linewidth = 0.55,
    color = "grey30"
  ) +
  geom_point(
    alpha = 0.65,
    size = 2
  ) +
  scale_y_continuous(
    NULL,
    breaks = NULL
  ) +
  scale_x_continuous(
    breaks = pretty_breaks(n = 6)
  ) +
  labs(
    title = "Leave-one-source-study-out sensitivity",
    subtitle = glue(
      "Full-data estimate = {fmt_num(overall_percent, 1)}%; ",
      "leave-one-out range = {fmt_num(loo_min, 1)}% to ",
      "{fmt_num(loo_max, 1)}%"
    ),
    x = paste(
      "Average change after omitting one source study (%)"
    )
  ) +
  theme_pub(11)

save_figure(
  fig4,
  stem = "Fig_4_leave_one_source_study_out",
  width_mm = 180,
  height_mm = 85
)

## =========================================================
## 17) COPY USEFUL ORIGINAL OUTPUTS
## =========================================================
original_outputs <- c(
  "figure_outcome_class.png",
  "figure_nutrient.png",
  "figure_N_P_NP_by_outcome_class.png",
  "figure_outcome_domain.png",
  "figure_grassland.png",
  "figure_leave_one_source_study_out.png",
  "report_by_outcome_domain.csv",
  "report_by_grassland_type_exploratory.csv",
  "table_main_moderator_coefficients_CR2.csv",
  "table_nutrient_within_outcome_class_CR2.csv",
  "report_observed_N_P_NP_patterns_by_outcome_class.csv"
)

for (ff in original_outputs) {
  old_path <- file.path(output_dir, ff)

  if (file.exists(old_path)) {
    file.copy(
      from = old_path,
      to = file.path(
        pub_dir,
        paste0("original_", ff)
      ),
      overwrite = TRUE
    )
  }
}

## =========================================================
## 18) EXPORT A MANUSCRIPT-OUTPUT MAP
## =========================================================
output_map <- tribble(
  ~results_subsection, ~main_table, ~main_figure, ~supplementary_outputs,
  "3.1 Evidence base and study characteristics",
  "Table_1_evidence_base",
  "Not generated; use PRISMA flow diagram separately",
  paste(
    "table_effect_size_exclusion_flow;",
    "table_nutrient_analysis_flow;",
    "Table_S3_model_readiness"
  ),
  "3.2 Overall and outcome-specific responses",
  "Table_2_overall_and_outcome_effects",
  "Fig_1_outcome_class_effects",
  "Original broad outcome-domain outputs",
  "3.3 Nutrient-specific responses across outcome classes",
  paste(
    "Table_3_nutrient_combination_effects;",
    "Table_4_nutrient_by_outcome_effects;",
    "Table_5_pairwise_nutrient_contrasts"
  ),
  paste(
    "Fig_2_nutrient_combination_effects;",
    "Fig_3_N_P_NP_by_outcome_class"
  ),
  paste(
    "table_support_outcome_class_by_nutrient;",
    "report_observed_N_P_NP_patterns_by_outcome_class"
  ),
  "3.4 Heterogeneity and robustness analyses",
  "Table_S1_heterogeneity_and_robustness",
  "Fig_4_leave_one_source_study_out",
  "Table_S2_small_study_diagnostics"
)

write_csv(
  output_map,
  file.path(
    pub_dir,
    "manuscript_results_output_map.csv"
  )
)

## =========================================================
## 19) SUMMARY MESSAGE
## =========================================================
message("Publication-ready outputs saved in: ", pub_dir)
message("Main tables created as CSV and Word documents.")
message("Main figures created as TIFF and PNG.")
message("Use TIFF files for journal submission when possible.")
message(
  "Primary interpretation should emphasize outcome-class-specific ",
  "and nutrient-within-outcome-class results."
)
message(
  "Do not infer N/P/NP differences from separate confidence intervals; ",
  "use Table_5 pairwise contrasts."
)
