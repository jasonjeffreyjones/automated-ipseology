#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(tidyverse))
library(patchwork)

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
sex_labels <- c("Female", "Male")
age_breaks <- c(18, 30, 45, 60, Inf)
age_labels <- c("18–29", "30–44", "45–59", "60+")
min_answers <- 50L
min_respondents <- 20L
alpha <- 0.05

answers <- read_csv(
  data_path,
  col_types = cols(
    .default = col_character(),
    endorsed = col_double(),
    observation_date = col_date(format = "%Y-%m-%d"),
    age = col_double()
  ),
  show_col_types = FALSE
)
expected_columns <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)
stopifnot(
  identical(names(answers), expected_columns),
  nrow(problems(answers)) == 0,
  all(answers$endorsed %in% c(0, 1)),
  !anyNA(answers$observation_date),
  !anyNA(answers$signifier),
  all(nzchar(answers$signifier)),
  all(str_detect(answers$hashed_respondent_id, "^[0-9a-f]{12}$")),
  all(answers$demographics_status %in% c("available", "consent_revoked", "data_expired")),
  all(is.finite(answers$age[!is.na(answers$age)])),
  anyDuplicated(answers[c("hashed_respondent_id", "observation_date", "signifier")]) == 0L
)

classified <- answers |>
  mutate(
    age_group = cut(age, breaks = age_breaks, labels = age_labels, right = FALSE),
    inclusion = case_when(
      is.na(age) | is.na(sex) ~ "Missing age or sex",
      !sex %in% sex_labels ~ "Other recorded sex",
      is.na(age_group) ~ "Age below 18",
      TRUE ~ "Known adult age and Female or Male"
    )
  )
available <- classified |>
  filter(inclusion == "Known adult age and Female or Male") |>
  select(signifier, endorsed, observation_date, hashed_respondent_id, sex, age_group)

cell_counts <- available |>
  group_by(signifier, age_group, sex) |>
  summarise(
    answers = n(),
    yes = sum(endorsed),
    respondents = n_distinct(hashed_respondent_id),
    .groups = "drop"
  )
eligible_signifiers <- cell_counts |>
  filter(answers >= min_answers, respondents >= min_respondents) |>
  count(signifier, name = "eligible_cells") |>
  filter(eligible_cells == length(age_labels) * length(sex_labels)) |>
  select(signifier)
eligible <- semi_join(available, eligible_signifiers, by = "signifier")
stopifnot(
  nrow(eligible_signifiers) > 0,
  !any(str_detect(eligible_signifiers$signifier, "[@<>[:cntrl:]]|[[:xdigit:]]{12}"))
)

# An answer is the unit of the prevalence estimate. Summarizing answer totals
# within respondent, age and sex keeps all answers while enabling clustered SEs.
respondent_counts <- eligible |>
  group_by(signifier, age_group, sex, hashed_respondent_id) |>
  summarise(answers = n(), yes = sum(endorsed), .groups = "drop")

cluster_se <- function(influence) {
  clusters <- length(influence)
  sqrt(clusters / (clusters - 1) * sum(influence^2))
}

add_uncertainty <- function(contrasts) {
  # A zero variance estimate supplies no normal-approximation evidence.
  contrasts |>
    mutate(
      has_se = is.finite(se) & se > 0,
      bound = if_else(str_starts(contrast, "Adjusted "), 2, 1),
      lower = if_else(has_se, pmax(-bound, gap - qnorm(1 - alpha / 2) * se), NA_real_),
      upper = if_else(has_se, pmin(bound, gap + qnorm(1 - alpha / 2) * se), NA_real_),
      z = gap / if_else(has_se, se, 1),
      p_greater = if_else(has_se, pnorm(z, lower.tail = FALSE), 1),
      p_less = if_else(has_se, pnorm(z), 1)
    )
}

estimate_gaps <- function(records) {
  cells <- records |>
    group_by(age_group, sex) |>
    summarise(cell_n = sum(answers), rate = sum(yes) / cell_n, .groups = "drop") |>
    mutate(direction = if_else(sex == "Female", 1, -1))
  item_n <- sum(cells$cell_n)
  ages <- cells |>
    group_by(age_group) |>
    summarise(weight = sum(cell_n) / item_n, gap = sum(direction * rate), .groups = "drop")
  sexes <- records |>
    group_by(sex) |>
    summarise(sex_n = sum(answers), crude_rate = sum(yes) / sex_n, .groups = "drop")
  standardized_gap <- sum(ages$weight * ages$gap)
  crude_gap <- sexes$crude_rate[sexes$sex == "Female"] -
    sexes$crude_rate[sexes$sex == "Male"]

  # Linearize the rates and the pooled age weights. Sum influences within a
  # respondent before squaring, including when their age group changes.
  influence <- records |>
    left_join(cells, by = c("age_group", "sex")) |>
    left_join(ages, by = "age_group") |>
    left_join(sexes, by = "sex") |>
    mutate(
      age_if = direction * (yes - answers * rate) / cell_n,
      weight_if = answers / item_n * (gap - standardized_gap),
      adjusted_if = weight * age_if + weight_if,
      crude_if = direction * (yes - answers * crude_rate) / sex_n
    )
  within_age <- influence |>
    group_by(age_group, hashed_respondent_id) |>
    summarise(age_if = sum(age_if), .groups = "drop") |>
    group_by(age_group) |>
    summarise(se = cluster_se(age_if), .groups = "drop") |>
    left_join(select(ages, age_group, gap), by = "age_group") |>
    transmute(contrast = as.character(age_group), gap, se)
  pooled <- influence |>
    group_by(hashed_respondent_id) |>
    summarise(adjusted_if = sum(adjusted_if), crude_if = sum(crude_if), .groups = "drop")

  bind_rows(
    within_age,
    tibble(
      contrast = c("Raw", "Age-adjusted", "Adjusted minus raw", "Adjusted plus raw"),
      gap = c(
        crude_gap, standardized_gap, standardized_gap - crude_gap,
        standardized_gap + crude_gap
      ),
      se = c(
        cluster_se(pooled$crude_if), cluster_se(pooled$adjusted_if),
        cluster_se(pooled$adjusted_if - pooled$crude_if),
        cluster_se(pooled$adjusted_if + pooled$crude_if)
      )
    )
  ) |>
    add_uncertainty()
}

estimates <- respondent_counts |>
  group_by(signifier) |>
  group_modify(~ estimate_gaps(.x)) |>
  ungroup()

screen_signifier <- function(contrasts) {
  ages <- filter(contrasts, contrast %in% age_labels)
  raw_result <- filter(contrasts, contrast == "Raw")
  adjusted_result <- filter(contrasts, contrast == "Age-adjusted")
  change_result <- filter(contrasts, contrast == "Adjusted minus raw")
  total <- filter(contrasts, contrast == "Adjusted plus raw")

  # All component inequalities must hold in a given direction. Take the
  # largest one-sided p-value, then correct for checking either direction.
  # For raw > 0, |adjusted| < |raw| exactly when change < 0 and total > 0.
  tibble(
    raw = raw_result$gap,
    adjusted = adjusted_result$gap,
    change = change_result$gap,
    shrinkage = abs(raw) - abs(adjusted),
    same_age_direction = all(ages$gap > 0) | all(ages$gap < 0),
    point_reversal = raw * adjusted < 0,
    consistent = min(1, 2 * min(max(ages$p_greater), max(ages$p_less))),
    shrinks = min(1, 2 * min(
      max(raw_result$p_greater, change_result$p_less, total$p_greater),
      max(raw_result$p_less, change_result$p_greater, total$p_less)
    )),
    reverses = min(1, 2 * min(
      max(raw_result$p_greater, adjusted_result$p_less),
      max(raw_result$p_less, adjusted_result$p_greater)
    ))
  )
}

items <- estimates |>
  group_by(signifier) |>
  group_modify(~ screen_signifier(.x)) |>
  ungroup() |>
  pivot_longer(c(consistent, shrinks, reverses), names_to = "test", values_to = "p") |>
  mutate(p_holm = p.adjust(p, method = "holm")) |>
  select(-p) |>
  pivot_wider(names_from = test, values_from = p_holm)

consistent_items <- items |>
  filter(consistent < alpha) |>
  arrange(desc(abs(adjusted)), signifier)
shrinking_items <- items |>
  filter(shrinks < alpha) |>
  arrange(desc(shrinkage), signifier)
reversing_items <- items |>
  filter(reverses < alpha) |>
  arrange(desc(abs(raw)), signifier)
point_reversals <- items |>
  filter(point_reversal) |>
  arrange(desc(abs(raw)), signifier)

# Show a large and an age-varying example of each supported direction.
age_ranges <- estimates |>
  filter(contrast %in% age_labels) |>
  group_by(signifier) |>
  summarise(age_range = max(gap) - min(gap), .groups = "drop")
largest_gaps <- consistent_items |>
  group_by(direction = adjusted > 0) |>
  slice_head(n = 1) |>
  ungroup()
widest_ranges <- consistent_items |>
  anti_join(largest_gaps, by = "signifier") |>
  left_join(age_ranges, by = "signifier") |>
  group_by(direction = adjusted > 0) |>
  slice_max(age_range, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(-age_range)
age_examples <- bind_rows(largest_gaps, widest_ranges) |>
  arrange(desc(adjusted))

# Prioritize supported changes, include a point-estimate reversal when
# available, and fill any remaining rows with the largest estimated shrinkage.
overall_examples <- bind_rows(
  slice_head(reversing_items, n = 4),
  slice_head(shrinking_items, n = 3),
  slice_head(point_reversals, n = 1),
  arrange(items, desc(shrinkage), signifier)
) |>
  distinct(signifier, .keep_all = TRUE) |>
  slice_head(n = 4) |>
  arrange(reverses >= alpha, point_reversal, shrinks >= alpha, desc(shrinkage))

sample_sizes <- function(data) {
  c(
    answers = nrow(data),
    respondent_days = n_distinct(data$hashed_respondent_id, data$observation_date),
    respondents = n_distinct(data$hashed_respondent_id)
  )
}

counts_by_item <- eligible |>
  group_by(signifier) |>
  summarise(
    answers = n(),
    respondent_days = n_distinct(hashed_respondent_id, observation_date),
    respondents = n_distinct(hashed_respondent_id),
    dates = n_distinct(observation_date),
    .groups = "drop"
  )
counts_by_age <- eligible |>
  group_by(age_group, sex) |>
  summarise(
    answers = n(),
    respondent_days = n_distinct(hashed_respondent_id, observation_date),
    respondents = n_distinct(hashed_respondent_id),
    .groups = "drop_last"
  ) |>
  group_by(sex) |>
  mutate(answer_share = answers / sum(answers)) |>
  ungroup()

display_n <- function(x) formatC(x, format = "d", big.mark = ",")
display_pp <- function(x) formatC(100 * x, format = "f", digits = 1, decimal.mark = ".")
display_p <- function(x) {
  if_else(x < 1e-300, "<1e-300", trimws(formatC(x, format = "g", digits = 4, decimal.mark = ".")))
}
tsv <- function(table) {
  c(paste(names(table), collapse = "\t"),
    do.call(paste, c(as.list(table), sep = "\t")))
}
sample_line <- function(label, data) paste(label, paste(display_n(sample_sizes(data)), collapse = "\t"), sep = "\t")
list_items <- function(data) {
  if (nrow(data) == 0L) return("(none)")
  tsv(transmute(
    data, signifier, raw_pp = display_pp(raw), adjusted_pp = display_pp(adjusted),
    change_pp = display_pp(change), shrinkage_pp = display_pp(shrinkage),
    age_consistency_p = display_p(consistent), shrinkage_p = display_p(shrinks),
    reversal_p = display_p(reverses)
  ))
}

writeLines(c(
  "Female minus Male endorsement gaps. Positive values indicate more Yes answers among Female respondents.",
  paste("Coverage", min(answers$observation_date), "through", max(answers$observation_date)),
  paste("Observation dates", display_n(n_distinct(answers$observation_date))),
  paste("Signifiers in snapshot", display_n(n_distinct(answers$signifier))),
  paste("Signifiers analyzed", display_n(nrow(items))),
  paste("Signifiers below the cell requirements", display_n(n_distinct(answers$signifier) - nrow(items))),
  paste("Age groups", paste(age_labels, collapse = ", ")),
  paste("Minimum per sex and age cell", min_answers, "answers and", min_respondents, "respondents"),
  paste0("Pointwise interval level ", round(100 * (1 - alpha)), "%"),
  "Intervals are limited to the possible range of each contrast.",
  paste0("Holm cutoff ", round(100 * alpha), "% across ", display_n(3L * nrow(items)), " tests"),
  "",
  "SAMPLE SIZES",
  "Sample\tAnswers\tRespondent-days\tRespondents",
  sample_line("Full snapshot", answers),
  sample_line("Known adult age and Female or Male", available),
  sample_line("Missing age or sex", filter(classified, inclusion == "Missing age or sex")),
  sample_line("Other recorded sex with known age", filter(classified, inclusion == "Other recorded sex")),
  sample_line("Age below 18 with Female or Male recorded", filter(classified, inclusion == "Age below 18")),
  sample_line("Eligible signifiers", eligible),
  "",
  "AGE COMPOSITION AMONG ANSWERS TO ELIGIBLE SIGNIFIERS",
  tsv(mutate(
    counts_by_age, across(c(answers, respondent_days, respondents), display_n),
    answer_share = display_pp(answer_share)
  ) |> rename(answer_share_percent = answer_share)),
  "",
  "SCREENING SUMMARY",
  paste("Signifiers with point estimates in the same direction in every age group", display_n(sum(items$same_age_direction))),
  paste("Consistent gaps after multiplicity correction", display_n(nrow(consistent_items))),
  paste("Consistent gaps with higher Female endorsement", display_n(sum(consistent_items$adjusted > 0))),
  paste("Consistent gaps with higher Male endorsement", display_n(sum(consistent_items$adjusted < 0))),
  paste("Gaps smaller in magnitude after adjustment, point estimates", display_n(sum(items$shrinkage > 0))),
  paste("Gaps smaller in magnitude after multiplicity correction", display_n(nrow(shrinking_items))),
  paste("Point-estimate reversals", display_n(nrow(point_reversals))),
  paste("Reversals after multiplicity correction", display_n(nrow(reversing_items))),
  "",
  "CONSISTENT GAPS",
  list_items(consistent_items),
  "",
  "SUPPORTED SHRINKAGE",
  list_items(shrinking_items),
  "",
  "SUPPORTED REVERSALS",
  list_items(reversing_items),
  "",
  "POINT-ESTIMATE REVERSALS",
  list_items(point_reversals),
  "",
  "LARGEST SHRINKAGE IN THE POINT ESTIMATES",
  list_items(slice_head(arrange(items, desc(shrinkage), signifier), n = 10)),
  "",
  "FIGURE A SIGNIFIERS",
  age_examples$signifier,
  "",
  "FIGURE B SIGNIFIERS",
  overall_examples$signifier,
  "",
  "SIGNIFIER SAMPLES",
  tsv(mutate(counts_by_item, across(where(is.numeric), display_n))),
  "",
  "SEX AND AGE CELLS FOR ANALYZED SIGNIFIERS",
  tsv(
    cell_counts |>
      semi_join(eligible_signifiers, by = "signifier") |>
      group_by(signifier, sex) |>
      mutate(answer_share_percent = display_pp(answers / sum(answers))) |>
      ungroup() |>
      transmute(
        signifier, age_group, sex, yes_percent = display_pp(yes / answers),
        answer_share_percent, answers = display_n(answers), respondents = display_n(respondents)
      )
  ),
  "",
  "ALL SIGNIFIER SCREENS",
  list_items(items),
  "",
  "ALL GAPS AND POINTWISE INTERVALS, PERCENTAGE POINTS",
  tsv(transmute(estimates, signifier, contrast, across(c(gap, lower, upper), display_pp)))
), "results.txt")

plot_theme <- theme_minimal(base_size = 15) +
  theme(
    text = element_text(colour = "#202F3C"),
    plot.title = element_text(face = "bold", size = 17, margin = margin(b = 5)),
    plot.title.position = "plot",
    axis.title.x = element_text(size = 13, margin = margin(t = 7)),
    axis.text = element_text(colour = "#202F3C", size = 13),
    axis.text.y = element_text(face = "bold"),
    panel.grid = element_blank(),
    panel.grid.major.x = element_line(colour = "#DEE5EA", linewidth = 0.35),
    plot.margin = margin(10, 12, 8, 12),
    legend.position = "top",
    legend.justification = "left",
    legend.title = element_blank(),
    legend.margin = margin(0, 0, 4, 0),
    legend.box.spacing = unit(0, "pt"),
    legend.text = element_text(size = 13)
  )

plot_gaps <- function(examples, contrasts, colours, shapes, title) {
  plot_rows <- estimates |>
    semi_join(examples, by = "signifier") |>
    filter(contrast %in% contrasts) |>
    mutate(
      signifier = factor(signifier, levels = rev(examples$signifier)),
      contrast = factor(contrast, levels = contrasts)
    )
  dodge <- position_dodge(width = 0.8)

  ggplot(plot_rows, aes(signifier, 100 * gap, colour = contrast, shape = contrast)) +
    geom_hline(yintercept = 0, colour = "#526674", linewidth = 0.55) +
    geom_linerange(
      aes(ymin = 100 * lower, ymax = 100 * upper),
      position = dodge, linewidth = 0.7, na.rm = TRUE, show.legend = FALSE
    ) +
    geom_point(position = dodge, size = 2.5, stroke = 1) +
    scale_colour_manual(values = colours) +
    scale_shape_manual(values = shapes) +
    scale_y_continuous(
      breaks = scales::breaks_extended(n = 6),
      labels = scales::label_number(style_positive = "plus", style_negative = "minus")
    ) +
    coord_flip() +
    labs(title = title, x = NULL, y = "Female minus Male (percentage points)") +
    plot_theme
}

age_plot <- plot_gaps(
  age_examples, age_labels, c("#356B9A", "#007766", "#A34A15", "#7B407E"),
  c(16, 17, 15, 18), "A   Gaps that held across age groups"
)
overall_plot <- plot_gaps(
  overall_examples, c("Raw", "Age-adjusted"), c("#526674", "#A34A15"),
  c(1, 18), "B   Before and after age adjustment"
)

figure <- (age_plot / overall_plot) +
  plot_layout(heights = c(1.2, 1)) +
  plot_annotation(
    title = "Sex gaps in identity endorsement",
    subtitle = paste(
      "Negative gaps indicate more Yes answers among Male respondents.",
      "Lines show 95% intervals accounting for repeat participation.",
      sep = "\n"
    ),
    theme = theme(
      plot.title = element_text(colour = "#202F3C", face = "bold", size = 21),
      plot.subtitle = element_text(colour = "#405766", size = 12, lineheight = 1.15),
      plot.margin = margin(12, 10, 6, 10)
    )
  )
ggsave("visualization.png", figure, width = 6.7, height = 7.7, dpi = 220, bg = "white")
