#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(splines)
})

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
responses <- read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(),
    hashed_respondent_id = col_character(),
    age = col_double(),
    employment = col_character()
  ),
  na = c("", "NA"),
  progress = FALSE
)
stopifnot(
  nrow(problems(responses)) == 0L,
  all(responses$endorsed %in% c(0L, 1L)),
  !anyNA(responses$observation_date),
  !anyNA(responses$hashed_respondent_id)
)

# Select labels by topic and sample coverage, without using endorsement rates.
items <- c(
  "employed", "unemployed", "retired", "professional",
  "student", "confident", "anxious", "friend"
)
groups <- c(
  "Full-time", "Part-time", "Unemployed and seeking work", "Not in paid work"
)
status_labels <- c(
  "Full-Time" = "Full-time",
  "Part-Time" = "Part-time",
  "Unemployed (and job seeking)" = "Unemployed and seeking work",
  "Not in paid work (e.g. homemaker', 'retired or disabled)" = "Not in paid work",
  "Due to start a new job within the next month" = "Starting a job",
  "Other" = "Other"
)
stopifnot(all(na.omit(unique(responses$employment)) %in% names(status_labels)))

selected <- responses |>
  filter(signifier %in% items) |>
  mutate(
    signifier = factor(signifier, levels = items),
    status = unname(status_labels[employment]),
    eligibility = case_when(
      is.na(status) ~ "Missing employment",
      !status %in% groups | is.na(age) ~ "Outside comparison groups or missing age",
      TRUE ~ "Included"
    )
  )

analysis_rows <- selected |>
  filter(eligibility == "Included") |>
  mutate(
    employment_group = factor(status, levels = groups),
    survey_quarter = factor(cut(observation_date, "quarter"))
  )

sample_counts <- function(rows) {
  rows |>
    summarise(
      responses = n(),
      respondent_days = n_distinct(hashed_respondent_id, observation_date),
      unique_respondents = n_distinct(hashed_respondent_id),
      .groups = "drop"
    )
}

cell_counts <- analysis_rows |>
  group_by(signifier, employment_group) |>
  sample_counts()
stopifnot(
  nrow(cell_counts) == length(items) * length(groups),
  all(cell_counts$responses >= 50L),
  all(cell_counts$unique_respondents >= 20L)
)

confidence_level <- 0.95
comparison_count <- length(items) * (length(groups) - 1L)
pointwise_critical <- qnorm((1 + confidence_level) / 2)
simultaneous_critical <- qnorm(1 - (1 - confidence_level) / (2 * comparison_count))

fit_item <- function(rows) {
  # A respondent-day has at most one answer for this item. Fit an additive
  # logistic model to those answers, then standardize to their pooled ages
  # and quarters by predicting each answer under each employment category.
  fit <- glm(
    endorsed ~ employment_group + ns(age, df = 4) + survey_quarter,
    family = binomial(),
    data = rows
  )
  coefficients <- coef(fit)
  stopifnot(fit$converged, all(is.finite(coefficients)))

  design <- model.matrix(fit)
  fitted_probability <- fitted(fit)
  logistic_weights <- fitted_probability * (1 - fitted_probability)
  bread <- chol2inv(chol(crossprod(design, design * logistic_weights)))
  person_scores <- rowsum(
    design * (rows$endorsed - fitted_probability),
    group = rows$hashed_respondent_id,
    reorder = FALSE
  )
  person_count <- nrow(person_scores)
  observation_count <- nrow(design)
  correction <- person_count / (person_count - 1) *
    (observation_count - 1) / (observation_count - ncol(design))
  covariance <- correction * crossprod(person_scores %*% bread)

  predictions <- map(groups, function(group) {
    prediction_rows <- mutate(rows, employment_group = factor(group, levels = groups))
    prediction_design <- model.matrix(
      delete.response(terms(fit)),
      data = prediction_rows,
      contrasts.arg = fit$contrasts,
      xlev = fit$xlevels
    )
    probability <- plogis(drop(prediction_design %*% coefficients))
    list(
      probability = mean(probability),
      gradient = colMeans(prediction_design * probability * (1 - probability))
    )
  })
  probability <- map_dbl(predictions, "probability")
  gradient <- do.call(rbind, map(predictions, "gradient"))
  probability_se <- sqrt(rowSums((gradient %*% covariance) * gradient))

  # Form each contrast before computing its variance so that it includes
  # covariance with the shared full-time reference.
  contrast <- probability[-1] - probability[1]
  contrast_gradient <- sweep(gradient[-1, , drop = FALSE], 2, gradient[1, ], "-")
  contrast_se <- sqrt(rowSums((contrast_gradient %*% covariance) * contrast_gradient))
  observed <- map_dbl(groups, ~ mean(rows$endorsed[rows$employment_group == .x]))

  tibble(
    signifier = rows$signifier[1],
    employment_group = factor(groups, levels = groups),
    observed_yes_pct = 100 * observed,
    adjusted_yes_pct = 100 * probability,
    adjusted_yes_lower_pct = 100 * pmax(0, probability - pointwise_critical * probability_se),
    adjusted_yes_upper_pct = 100 * pmin(1, probability + pointwise_critical * probability_se),
    observed_gap_pp = c(0, 100 * (observed[-1] - observed[1])),
    adjusted_gap_pp = c(0, 100 * contrast),
    adjusted_gap_lower_pp = c(NA_real_, 100 * (contrast - simultaneous_critical * contrast_se)),
    adjusted_gap_upper_pp = c(NA_real_, 100 * (contrast + simultaneous_critical * contrast_se))
  )
}

estimates <- analysis_rows |>
  group_by(signifier) |>
  group_split() |>
  map_dfr(fit_item) |>
  left_join(cell_counts, by = c("signifier", "employment_group")) |>
  select(signifier, employment_group, responses, respondent_days, unique_respondents, everything())

cohorts <- bind_rows(
  sample_counts(responses) |> mutate(scope = "Full snapshot"),
  sample_counts(selected) |> mutate(scope = "Selected items"),
  selected |> group_by(eligibility) |> sample_counts() |> rename(scope = eligibility)
) |>
  select(scope, everything())

included_days <- analysis_rows |>
  distinct(hashed_respondent_id, observation_date, employment_group, age)

group_ages <- included_days |>
  group_by(employment_group) |>
  summarise(median_respondent_day_age = median(age), .groups = "drop")

group_counts <- analysis_rows |>
  group_by(employment_group) |>
  sample_counts() |>
  left_join(group_ages, by = "employment_group")

repeat_count <- included_days |>
  count(hashed_respondent_id) |>
  summarise(people = sum(n > 1L)) |>
  pull(people)

# Write deterministic tab-separated tables with explicit precision.
table_lines <- function(values) {
  fields <- map(values, function(column) {
    if (is.double(column)) {
      return(if_else(is.na(column), "-", formatC(column, format = "f", digits = 1)))
    }
    as.character(column)
  })
  c(paste(names(values), collapse = "\t"), do.call(paste, c(unname(fields), sep = "\t")))
}

writeLines(
  c(
    "Ipseity Daily | Identity and employment status",
    paste("Snapshot first observation:", min(responses$observation_date)),
    paste("Snapshot last observation:", max(responses$observation_date)),
    paste("Observation dates in the snapshot:", n_distinct(responses$observation_date)),
    paste("Identity labels selected:", length(items)),
    paste("Employment groups compared:", length(groups)),
    paste("Included respondents observed on multiple days:", repeat_count),
    paste(
      "Selected answers missing employment (%):",
      formatC(100 * mean(is.na(selected$status)), format = "f", digits = 1)
    ),
    "",
    "Sample sizes. An individual may appear in more than one scope, group or label.",
    table_lines(cohorts),
    "",
    "Included samples by employment group",
    table_lines(group_counts),
    "",
    "Estimates by identity label and employment group",
    "Yes rates are percentages. Gaps are percentage points relative to full-time respondents.",
    "Adjusted rates use each label's pooled age and survey-quarter distribution.",
    paste0("Adjusted rate intervals are pointwise ", 100 * confidence_level, "% confidence intervals."),
    paste0(
      "Adjusted gap intervals have ", 100 * confidence_level,
      "% simultaneous coverage by Bonferroni adjustment across ", comparison_count, " contrasts."
    ),
    "Uncertainty is clustered by respondent.",
    table_lines(estimates)
  ),
  con = "results.txt"
)

item_rows <- setNames(c(9:6, 4:1), items)
group_offsets <- setNames(c(0.22, 0, -0.22), groups[-1])
plot_data <- estimates |>
  filter(employment_group != groups[1]) |>
  mutate(
    employment_group = droplevels(employment_group),
    plot_row = unname(item_rows[as.character(signifier)]) +
      unname(group_offsets[as.character(employment_group)])
  )

legend_labels <- c("Part-time", "Unemployed job seekers", "Not in paid work")

figure <- ggplot(plot_data, aes(colour = employment_group, shape = employment_group)) +
  geom_hline(yintercept = unname(item_rows), colour = "#EBEFF0", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "#68757B", linewidth = 0.55) +
  geom_segment(
    aes(x = adjusted_gap_lower_pp, xend = adjusted_gap_upper_pp, y = plot_row, yend = plot_row),
    linewidth = 0.75,
    lineend = "round",
    show.legend = FALSE
  ) +
  geom_point(aes(x = adjusted_gap_pp, y = plot_row), size = 3.1) +
  scale_colour_manual(values = c("#136C68", "#9A461C", "#4D438C"), labels = legend_labels) +
  scale_shape_manual(values = c(16, 17, 15), labels = legend_labels) +
  scale_y_continuous(breaks = unname(item_rows), labels = names(item_rows)) +
  scale_x_continuous(
    breaks = seq(-100, 100, by = 25),
    labels = function(gap) if_else(gap > 0, paste0("+", gap), as.character(gap))
  ) +
  labs(
    title = "Identity labels by employment status",
    subtitle = "Gaps from full-time workers, adjusted for age and survey quarter",
    x = "Difference in Yes answers (percentage points)",
    y = NULL,
    colour = NULL,
    shape = NULL,
    caption = "Bars show simultaneous 95% confidence intervals.\nEach label uses the answers given for that label."
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "top",
    legend.justification = "left",
    legend.text = element_text(size = 11, colour = "#263940"),
    panel.grid = element_blank(),
    axis.text.x = element_text(colour = "#33464D"),
    axis.text.y = element_text(colour = "#263940", face = "italic"),
    axis.title.x = element_text(margin = margin(t = 12), colour = "#263940"),
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.title = element_text(face = "bold", size = 21, colour = "#142E36"),
    plot.subtitle = element_text(size = 12, colour = "#33464D", margin = margin(t = 5, b = 8)),
    plot.caption = element_text(size = 11, colour = "#33464D", hjust = 0, margin = margin(t = 13)),
    plot.margin = margin(16, 18, 14, 16)
  )

ggsave(
  "visualization.png", plot = figure, width = 6.8, height = 7.6, dpi = 180, bg = "white"
)
