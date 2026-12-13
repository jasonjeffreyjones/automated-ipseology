#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
canonical_columns <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)
canonical <- read_csv(
  data_path,
  col_types = cols(
    .default = col_character(),
    endorsed = col_integer(),
    observation_date = col_date(format = "%Y-%m-%d"),
    age = col_double(),
    time_on_task = col_double(),
    approvals = col_double()
  ),
  show_col_types = FALSE,
  progress = FALSE
)

key <- c("hashed_respondent_id", "observation_date", "signifier")
stopifnot(
  identical(names(canonical), canonical_columns),
  nrow(problems(canonical)) == 0L,
  !anyNA(canonical[key]),
  anyDuplicated(canonical[key]) == 0L,
  all(canonical$endorsed %in% c(0L, 1L)),
  all(canonical$demographics_status %in% c("available", "consent_revoked", "data_expired"))
)

responses <- canonical |>
  select(all_of(key), endorsed, approvals, time_on_task)
surveys <- responses |>
  count(hashed_respondent_id, observation_date, approvals, time_on_task, name = "answers")
stopifnot(
  anyDuplicated(select(surveys, hashed_respondent_id, observation_date)) == 0L,
  all(is.na(surveys$approvals) |
        (is.finite(surveys$approvals) & surveys$approvals >= 0 &
           surveys$approvals == floor(surveys$approvals)))
)

# Set approval bands using survey occasions, so answering more questions does
# not give someone more influence over the thresholds.
approval_cutoffs <- quantile(
  surveys$approvals, probs = c(0.25, 0.50, 0.75), type = 1, na.rm = TRUE, names = FALSE
)
band_names <- c("Lowest", "Lower-middle", "Upper-middle", "Highest")
approval_band <- function(approvals) {
  cut(approvals, breaks = c(-Inf, approval_cutoffs, Inf), labels = band_names)
}
endorsement_sample <- responses |>
  filter(!is.na(approvals)) |>
  mutate(band = approval_band(approvals), outcome = endorsed)
timing_sample <- surveys |>
  filter(!is.na(approvals), is.finite(time_on_task), time_on_task > 0) |>
  mutate(band = approval_band(approvals), outcome = log(time_on_task))
modal_answer_count <- timing_sample |>
  count(answers, sort = TRUE) |>
  arrange(desc(n), answers) |>
  slice_head(n = 1) |>
  pull(answers)

# Absorb the group intercepts by centering each model column within its group.
# The slopes are those of a regression with an intercept for every group.
fit_within_groups <- function(data, group_columns) {
  sample <- data |>
    group_by(across(all_of(group_columns))) |>
    filter(n_distinct(band) > 1L) |>
    mutate(group = cur_group_id()) |>
    ungroup()

  design <- model.matrix(~ band, sample)[, -1L, drop = FALSE]
  model_columns <- cbind(outcome = sample$outcome, design)
  group_totals <- rowsum(cbind(size = 1, model_columns), sample$group, reorder = FALSE)
  group_index <- match(sample$group, unique(sample$group))
  centered <- model_columns -
    group_totals[group_index, -1L, drop = FALSE] / group_totals[group_index, 1L]
  outcome <- centered[, 1L]
  design <- centered[, -1L, drop = FALSE]
  fit <- lm.fit(design, outcome)
  stopifnot(fit$rank == ncol(design))

  # Sum the score contributions of all observations from each respondent
  # before computing the cluster-robust covariance for the band contrasts.
  scores <- rowsum(design * fit$residuals, sample$hashed_respondent_id, reorder = FALSE)
  cluster_count <- nrow(scores)
  group_count <- nrow(group_totals)
  observation_count <- nrow(sample)
  correction <- cluster_count / (cluster_count - 1) *
    (observation_count - 1) / (observation_count - group_count - ncol(design))
  inverse_information <- solve(crossprod(design))
  covariance <- correction * inverse_information %*% crossprod(scores) %*% inverse_information
  list(
    sample = sample,
    effects = tibble(
      band = factor(band_names[-1L], levels = band_names),
      coefficient = unname(fit$coefficients),
      standard_error = sqrt(diag(covariance)),
      degrees_freedom = cluster_count - 1
    )
  )
}

endorsement <- fit_within_groups(endorsement_sample, c("observation_date", "signifier"))
timing <- fit_within_groups(timing_sample, "observation_date")
modal_timing <- fit_within_groups(
  filter(timing_sample, answers == modal_answer_count), "observation_date"
)

# Protect the interval coverage across the six main band comparisons and the
# highest-versus-lowest comparison for surveys with the modal answer count.
family_confidence <- 0.95
contrast_count <- nrow(endorsement$effects) + nrow(timing$effects) + 1L
intervals <- function(effects, transform) {
  effects |>
    mutate(
      critical = qt(1 - (1 - family_confidence) / (2 * contrast_count), degrees_freedom),
      estimate = 100 * transform(coefficient),
      lower = 100 * transform(coefficient - critical * standard_error),
      upper = 100 * transform(coefficient + critical * standard_error)
    ) |>
    select(band, estimate, lower, upper)
}
endorsement_effects <- intervals(endorsement$effects, identity)
timing_effects <- intervals(timing$effects, expm1)
modal_timing_effect <- intervals(filter(modal_timing$effects, band == "Highest"), expm1)

sample_counts <- function(data, response_rows) {
  tibble(
    responses = response_rows,
    respondent_days = n_distinct(data$hashed_respondent_id, data$observation_date),
    respondents = n_distinct(data$hashed_respondent_id),
    dates = n_distinct(data$observation_date)
  )
}
full_counts <- sample_counts(responses, nrow(responses))
endorsement_counts <- sample_counts(endorsement$sample, nrow(endorsement$sample))
timing_counts <- sample_counts(timing$sample, sum(timing$sample$answers))
modal_timing_counts <- sample_counts(modal_timing$sample, sum(modal_timing$sample$answers))
band_labels <- setNames(c(
  paste0(scales::comma(min(surveys$approvals, na.rm = TRUE)), "\u2013", scales::comma(approval_cutoffs[1L])),
  paste0(scales::comma(approval_cutoffs[1L] + 1), "\u2013", scales::comma(approval_cutoffs[2L])),
  paste0(scales::comma(approval_cutoffs[2L] + 1), "\u2013", scales::comma(approval_cutoffs[3L])),
  paste0(scales::comma(approval_cutoffs[3L] + 1), "+")
), band_names)

count_line <- function(label, counts) {
  paste(label, paste(unlist(counts, use.names = FALSE), collapse = "\t"), sep = "\t")
}
band_count_lines <- function(data, timing_outcome = FALSE) {
  counts <- data |>
    group_by(band) |>
    summarise(
      responses = if (timing_outcome) sum(answers) else n(),
      respondent_days = n_distinct(hashed_respondent_id, observation_date),
      respondents = n_distinct(hashed_respondent_id),
      dates = n_distinct(observation_date),
      .groups = "drop"
    )
  stopifnot(all(counts$responses >= 50), all(counts$respondents >= 20))
  do.call(paste, c(as.list(counts), sep = "\t"))
}
effect_lines <- function(effects) {
  with(effects, sprintf("%s\t%.1f\t%.1f\t%.1f", band, estimate, lower, upper))
}

count_header <- "Sample\tResponse observations\tRespondent-days\tUnique respondents\tDates"
effect_header <- "Approval band vs. Lowest\tEstimate\tLower limit\tUpper limit"
writeLines(c(
  "Ipseity Daily: Approval count, endorsement and survey duration",
  sprintf("Observation dates: %s through %s", min(surveys$observation_date), max(surveys$observation_date)),
  paste("Signifiers in snapshot:", n_distinct(responses$signifier)),
  paste("Respondents observed on multiple dates:", sum(count(surveys, hashed_respondent_id)$n > 1L)),
  paste("Respondent-days with missing approval count:", sum(is.na(surveys$approvals))),
  paste("Respondent-days with missing survey time:", sum(is.na(surveys$time_on_task))),
  paste("Respondent-days with nonmissing but unusable survey time:",
        sum(!is.na(surveys$time_on_task) & (!is.finite(surveys$time_on_task) | surveys$time_on_task <= 0))),
  "",
  "Analysis samples (only strata with multiple bands contribute to fitted models)",
  count_header,
  count_line("Full snapshot", full_counts),
  count_line("Endorsement model", endorsement_counts),
  count_line("Timing model", timing_counts),
  count_line("Timing check with the modal answer count", modal_timing_counts),
  "",
  "Approval bands (quartile boundaries from respondent-days with approval counts)",
  paste(band_names, band_labels, sep = "\t"),
  "",
  "Endorsement model counts by band",
  count_header,
  band_count_lines(endorsement$sample),
  "",
  "Timing model counts by band",
  count_header,
  band_count_lines(timing$sample, timing_outcome = TRUE),
  "",
  "Modal-answer-count timing check counts by band",
  count_header,
  band_count_lines(modal_timing$sample, timing_outcome = TRUE),
  "",
  sprintf("Respondent-clustered intervals: %.0f%% simultaneous confidence across %d comparisons (Bonferroni)",
          100 * family_confidence, contrast_count),
  "Endorsement differences for the same signifier and date (percentage points)",
  effect_header,
  effect_lines(endorsement_effects),
  "",
  "Geometric mean survey duration differences for the same date (percent)",
  effect_header,
  effect_lines(timing_effects),
  "",
  sprintf("Geometric mean duration difference at %d completed answers (percent)", modal_answer_count),
  effect_header,
  effect_lines(modal_timing_effect)
), "results.txt")

effect_panel <- function(effects, title, y_label, accent) {
  reference <- tibble(band = factor("Lowest", levels = band_names), estimate = 0)
  ggplot(effects, aes(band, estimate)) +
    geom_hline(yintercept = 0, linewidth = 0.45, linetype = "dashed", color = "#697580") +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.12, linewidth = 0.75, color = accent) +
    geom_point(size = 3, color = accent) +
    geom_point(data = reference, shape = 21, size = 3, fill = "white", color = accent, stroke = 1.05) +
    scale_x_discrete(labels = band_labels, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.16, 0.16)), n.breaks = 5) +
    labs(title = title, x = NULL, y = y_label) +
    theme_minimal(base_size = 13) +
    theme(
      text = element_text(color = "#142937"),
      plot.title = element_text(face = "bold", size = 15, margin = margin(b = 7)),
      axis.text = element_text(color = "#314551", size = 13),
      axis.title.y = element_text(margin = margin(r = 8)),
      axis.text.x = element_text(margin = margin(t = 4)),
      panel.grid.major.y = element_line(color = "#DEE5E8", linewidth = 0.35),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(9, 18, 6, 16)
    )
}

endorsement_panel <- effect_panel(
  endorsement_effects, "Yes answers", "Percentage points", "#126878"
)
timing_panel <- effect_panel(timing_effects, "Survey duration", "Percent difference", "#84421C") +
  labs(x = "Approval count") +
  theme(axis.title.x = element_text(margin = margin(t = 7)))

figure <- (endorsement_panel / timing_panel) +
  plot_annotation(
    title = "Yes answers and survey time by approvals",
    subtitle = "Each band compared with the lowest",
    caption = "Bars show 95% simultaneous confidence intervals.\nCompared within date and, for Yes answers, within signifier.",
    theme = theme(
      text = element_text(color = "#142937"),
      plot.title = element_text(face = "bold", size = 18, margin = margin(b = 5)),
      plot.subtitle = element_text(size = 13, margin = margin(b = 4)),
      plot.caption = element_text(size = 11, hjust = 0, lineheight = 1.15, margin = margin(t = 7)),
      plot.margin = margin(16, 16, 12, 16)
    )
  )
ggsave("visualization.png", figure, width = 6.6, height = 6.8, dpi = 180, bg = "white")
