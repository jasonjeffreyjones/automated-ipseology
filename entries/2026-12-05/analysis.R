#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(ragg)
})

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
expected_columns <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)
survey <- read_csv(
  data_path,
  col_types = cols(
    .default = col_character(),
    endorsed = col_integer(),
    observation_date = col_date("%Y-%m-%d"),
    age = col_double()
  ),
  trim_ws = FALSE,
  progress = FALSE
)
stopifnot(
  identical(names(survey), expected_columns),
  nrow(problems(survey)) == 0L,
  all(survey$endorsed %in% c(0L, 1L)),
  all(!is.na(survey$signifier) & nzchar(survey$signifier)),
  all(!is.na(survey$observation_date)),
  all(str_detect(survey$hashed_respondent_id, "^[[:xdigit:]]{12}$")),
  !anyDuplicated(select(survey, hashed_respondent_id, observation_date, signifier)),
  all(survey$demographics_status %in% c("available", "consent_revoked", "data_expired"))
)

demographic_fields <- expected_columns[6:14]
missing_demographics <- rowSums(is.na(select(survey, all_of(demographic_fields))))
stopifnot(
  all(missing_demographics[survey$demographics_status == "consent_revoked"] ==
    length(demographic_fields)),
  all(missing_demographics[survey$demographics_status == "data_expired"] > 0L)
)

answers <- survey |>
  filter(signifier == "tired") |>
  select(endorsed, observation_date, hashed_respondent_id) |>
  mutate(
    day_of_week = as.integer(format(observation_date, "%u")),
    weekend = as.integer(day_of_week >= 6L),
    day_type = factor(weekend, levels = c(0L, 1L), labels = c("Weekday", "Weekend")),
    week_start = observation_date - (day_of_week - 1L)
  )

summarize_answers <- function(data) {
  data |>
    summarise(
      answers = n(),
      respondent_days = n_distinct(hashed_respondent_id, observation_date),
      respondents = n_distinct(hashed_respondent_id),
      yes = sum(endorsed),
      dates = n_distinct(observation_date),
      weeks = n_distinct(week_start),
      first_date = min(observation_date),
      last_date = max(observation_date),
      .groups = "drop"
    )
}

all_counts <- summarize_answers(answers)
type_counts <- answers |>
  group_by(day_type) |>
  summarize_answers()
stopifnot(
  nrow(type_counts) == 2L,
  all(type_counts$answers == type_counts$respondent_days),
  all(type_counts$answers >= 50L & type_counts$respondents >= 20L)
)
both_types_respondents <- sum(type_counts$respondents) - all_counts$respondents

# A week fixed effect compares day types within the same Monday–Sunday week.
# Only weeks with answers from both day types identify the contrast.
mixed_weeks <- answers |>
  group_by(week_start) |>
  filter(n_distinct(day_type) == 2L) |>
  ungroup()
mixed_counts <- summarize_answers(mixed_weeks)
mixed_type_counts <- mixed_weeks |>
  group_by(day_type) |>
  summarize_answers()
stopifnot(
  nrow(mixed_type_counts) == 2L,
  all(mixed_type_counts$answers >= 50L & mixed_type_counts$respondents >= 20L)
)

confidence_level <- 0.95

clustered_intervals <- function(model, data, contrasts) {
  design <- model.matrix(model)
  scores <- design * residuals(model)
  clusters <- list(
    data$hashed_respondent_id,
    data$week_start,
    interaction(data$hashed_respondent_id, data$week_start, drop = TRUE)
  )
  cluster_counts <- map_int(clusters, n_distinct)
  stopifnot(all(cluster_counts > 1L), model$rank == ncol(design), df.residual(model) > 0L)

  # Add the respondent and week covariances, then subtract the intersection
  # counted in both. Each component gets a finite-cluster correction.
  cluster_covariances <- map2(clusters, cluster_counts, function(cluster, count) {
    totals <- rowsum(scores, cluster, reorder = FALSE)
    crossprod(totals) * count / (count - 1L)
  })
  meat <- cluster_covariances[[1]] + cluster_covariances[[2]] - cluster_covariances[[3]]
  bread <- solve(crossprod(design))
  covariance <- bread %*% meat %*% bread * (nrow(design) - 1L) / df.residual(model)
  critical_value <- qt((1 + confidence_level) / 2, min(cluster_counts[1:2]) - 1L)

  imap_dfr(contrasts, function(weights, label) {
    stopifnot(all(names(weights) %in% colnames(design)))
    contrast <- setNames(numeric(ncol(design)), colnames(design))
    contrast[names(weights)] <- weights
    estimate <- sum(contrast * coef(model))
    variance <- drop(crossprod(contrast, covariance %*% contrast))
    stopifnot(is.finite(variance), variance >= 0)
    margin <- critical_value * sqrt(variance)
    tibble(label, estimate, lower = estimate - margin, upper = estimate + margin)
  })
}

# With a binary outcome and no intercept, the coefficients are the Yes shares.
pooled <- clustered_intervals(
  lm(endorsed ~ 0 + day_type, data = answers),
  answers,
  list(
    Weekday = c(day_typeWeekday = 1),
    Weekend = c(day_typeWeekend = 1),
    `All answers` = c(day_typeWeekday = -1, day_typeWeekend = 1)
  )
)
within_week <- clustered_intervals(
  lm(endorsed ~ weekend + factor(week_start), data = mixed_weeks),
  mixed_weeks,
  list(`Same weeks` = c(weekend = 1))
)

prevalence <- pooled |>
  filter(label %in% levels(answers$day_type)) |>
  mutate(label = factor(label, levels = rev(levels(answers$day_type))))
differences <- pooled |>
  filter(label == "All answers") |>
  bind_rows(within_week) |>
  mutate(label = factor(label, levels = c("Same weeks", "All answers")))

percent <- function(value) sprintf("%.1f%%", 100 * value)
percentage_points <- function(value) sprintf("%+.1f", 100 * value)
confidence_label <- sprintf("%.0f%%", 100 * confidence_level)
count_line <- function(label, counts) {
  sprintf(
    "%s: %d answers, %d respondent-days, %d respondents, %d Yes, %d dates, %d weeks; %s through %s",
    label, counts$answers, counts$respondent_days, counts$respondents, counts$yes,
    counts$dates, counts$weeks, counts$first_date, counts$last_date
  )
}

result_lines <- c(
  sprintf(
    "Snapshot: %d response observations on %d dates; %s through %s",
    nrow(survey), n_distinct(survey$observation_date),
    min(survey$observation_date), max(survey$observation_date)
  ),
  count_line("Tired, all answers", all_counts),
  count_line("Weekday, Monday to Friday", filter(type_counts, day_type == "Weekday")),
  count_line("Weekend, Saturday and Sunday", filter(type_counts, day_type == "Weekend")),
  sprintf("Respondents who answered on both day types: %d", both_types_respondents),
  sprintf(
    "Yes share, %s: %s (%s confidence interval %s to %s)",
    prevalence$label, percent(prevalence$estimate), confidence_label,
    percent(prevalence$lower), percent(prevalence$upper)
  ),
  count_line("Weeks with both day types, all answers", mixed_counts),
  count_line("Weeks with both day types, weekday", filter(mixed_type_counts, day_type == "Weekday")),
  count_line("Weeks with both day types, weekend", filter(mixed_type_counts, day_type == "Weekend")),
  sprintf(
    "Weekend minus weekday, %s: %s percentage points (%s confidence interval %s to %s)",
    differences$label, percentage_points(differences$estimate), confidence_label,
    percentage_points(differences$lower), percentage_points(differences$upper)
  ),
  "Confidence intervals allow for clustering by respondent and Monday–Sunday week."
)
writeLines(result_lines, "results.txt", useBytes = TRUE)

ink <- "#173047"
muted <- "#485C6C"
accent <- "#086759"
chart_theme <- theme_minimal(base_size = 15) +
  theme(
    text = element_text(color = ink),
    axis.text = element_text(color = muted, size = 15),
    axis.text.y = element_text(color = ink, face = "bold", margin = margin(r = 10)),
    axis.title.x = element_text(color = muted, size = 16, margin = margin(t = 7)),
    panel.grid.major.x = element_line(color = "#DCE6ED", linewidth = 0.4),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 17, margin = margin(b = 8)),
    plot.title.position = "plot",
    plot.margin = margin(t = 7, r = 16, b = 9, l = 0)
  )

share_plot <- ggplot(prevalence, aes(x = 100 * estimate, y = label)) +
  geom_errorbar(
    aes(xmin = 100 * lower, xmax = 100 * upper),
    orientation = "y", width = 0.13, linewidth = 0.9, color = accent
  ) +
  geom_point(size = 3.6, color = accent) +
  scale_x_continuous(
    breaks = seq(0, 100, 20), labels = function(x) paste0(x, "%"),
    expand = expansion(mult = 0.025)
  ) +
  coord_cartesian(xlim = c(0, 100)) +
  labs(title = "Share who said Yes", x = "Percent of completed answers", y = NULL) +
  chart_theme

max_gap <- max(abs(c(differences$lower, differences$upper))) * 100
difference_limit <- max(10, ceiling(max_gap / 5) * 5)
gap_plot <- ggplot(differences, aes(x = 100 * estimate, y = label)) +
  geom_vline(xintercept = 0, color = muted, linewidth = 0.55, linetype = "dashed") +
  geom_errorbar(
    aes(xmin = 100 * lower, xmax = 100 * upper),
    orientation = "y", width = 0.13, linewidth = 0.9, color = accent
  ) +
  geom_point(size = 3.6, color = accent) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 5)) +
  coord_cartesian(xlim = c(-difference_limit, difference_limit)) +
  labs(title = "Difference in Yes shares", x = "Weekend minus weekday (percentage points)", y = NULL) +
  chart_theme

figure <- share_plot / gap_plot +
  plot_annotation(
    title = "Does ‘tired’ describe you today?",
    subtitle = paste0("Dots show estimates. Lines show ", confidence_label, " confidence intervals."),
    caption = "Source · Ipseity Daily",
    theme = theme_minimal(base_size = 15) +
      theme(
        text = element_text(color = ink),
        plot.title = element_text(size = 25, face = "bold", margin = margin(b = 8)),
        plot.subtitle = element_text(color = muted, margin = margin(b = 12)),
        plot.caption = element_text(color = muted, hjust = 0),
        plot.margin = margin(20, 22, 17, 22),
        plot.background = element_rect(fill = "white", color = NA)
      )
  )

ggsave("visualization.png", figure, device = agg_png, width = 7.6, height = 6.4,
       units = "in", dpi = 180, bg = "white")
