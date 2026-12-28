#!/usr/bin/env Rscript

library(tidyverse)
library(Matrix)
library(splines)

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
canonical_columns <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)
header <- names(read_csv(data_path, n_max = 0, show_col_types = FALSE))
stopifnot("Expected the canonical CSV schema" = identical(header, canonical_columns))

responses <- read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date("%Y-%m-%d"),
    hashed_respondent_id = col_character(),
    time_on_task = col_double()
  ),
  show_col_types = FALSE,
  progress = FALSE
)
stopifnot(
  "CSV fields must parse without errors" = nrow(problems(responses)) == 0,
  "Invalid answer" = all(responses$endorsed %in% 0:1),
  "Missing observation date" = !anyNA(responses$observation_date),
  "Invalid signifier" = all(!is.na(responses$signifier) & nzchar(responses$signifier)),
  "Invalid respondent key" = all(
    grepl("^[0-9a-fA-F]{12}$", responses$hashed_respondent_id)
  )
)

responses <- responses |>
  transmute(
    respondent = match(hashed_respondent_id, unique(hashed_respondent_id)),
    observation_date,
    item = match(signifier, unique(signifier)),
    endorsed,
    duration = time_on_task
  )
stopifnot(
  "Duplicate response key" =
    !anyDuplicated(responses[c("respondent", "observation_date", "item")])
)

sessions <- responses |>
  group_by(respondent, observation_date) |>
  summarise(
    answer_count = n(),
    yes_share = mean(endorsed),
    duration_consistent = n_distinct(duration) == 1L,
    duration = first(duration),
    answered_set = paste(sort(item), collapse = ","),
    .groups = "drop"
  )
stopifnot("Conflicting durations within a session" = all(sessions$duration_consistent))

timed <- sessions |>
  filter(is.finite(duration), duration > 0)
duration_probs <- c(.01, .05, .25, .50, .75, .95, .99)
duration_quantiles <- quantile(timed$duration, duration_probs, names = FALSE)
median_duration <- duration_quantiles[4]
log_relative_time <- function(duration) log2(duration / median_duration)

# Define the curve using the observed duration distribution, without using endorsements.
time_basis <- ns(
  log_relative_time(timed$duration),
  knots = log_relative_time(duration_quantiles[c(3, 4, 5)]),
  Boundary.knots = log_relative_time(duration_quantiles[c(1, 7)])
)
basis_terms <- paste0("time_", seq_len(ncol(time_basis)))
colnames(time_basis) <- basis_terms
timed <- bind_cols(timed, as_tibble(time_basis))

item_data <- responses |>
  select(-duration) |>
  inner_join(
    timed |> select(respondent, observation_date, answer_count, all_of(basis_terms)),
    by = c("respondent", "observation_date"),
    relationship = "many-to-one"
  )

# Sparse weighted least squares keeps the many item and date indicators tractable.
# Retain the time coefficients and compute their sandwich covariance from
# respondent-level score sums, allowing dependence across answers and dates.
fit_curve <- function(data, outcome, weight, controls = character()) {
  formula <- reformulate(c(basis_terms, controls))
  design <- sparse.model.matrix(formula, data = data)
  root_weight <- sqrt(weight)
  weighted_design <- design * root_weight
  weighted_outcome <- data[[outcome]] * root_weight
  information <- crossprod(weighted_design)
  decomposition <- Cholesky(information, LDL = FALSE)
  coefficients <- solve(decomposition, crossprod(weighted_design, weighted_outcome))
  residuals <- weighted_outcome - as.numeric(weighted_design %*% coefficients)

  time_columns <- match(basis_terms, colnames(design))
  selector <- sparseMatrix(
    i = time_columns,
    j = seq_along(time_columns),
    x = 1,
    dims = c(ncol(design), length(time_columns))
  )
  influence <- as.matrix(weighted_design %*% solve(decomposition, selector))
  cluster_scores <- rowsum(influence * residuals, data$respondent, reorder = FALSE)
  clusters <- nrow(cluster_scores)
  list(
    coefficient = as.numeric(coefficients[time_columns, , drop = FALSE]),
    covariance = (clusters / (clusters - 1)) * crossprod(cluster_scores),
    df = clusters - 1
  )
}

session_controls <- c("factor(answer_count)", "factor(observation_date)")
full_controls <- c(session_controls, "factor(item)")
crude <- fit_curve(timed, "yes_share", rep(1, nrow(timed)))
count_date <- fit_curve(timed, "yes_share", rep(1, nrow(timed)), session_controls)
adjusted <- fit_curve(item_data, "endorsed", 1 / item_data$answer_count, full_controls)

central_sessions <- timed |>
  filter(between(duration, duration_quantiles[1], duration_quantiles[7]))
central_items <- item_data |>
  semi_join(central_sessions, by = c("respondent", "observation_date"))
central <- fit_curve(
  central_items, "endorsed", 1 / central_items$answer_count, full_controls
)

confidence <- 0.95
estimate_difference <- function(fit, lower_time, upper_time) {
  number_of_contrasts <- max(length(lower_time), length(upper_time))
  lower_basis <- predict(time_basis, log_relative_time(rep_len(lower_time, number_of_contrasts)))
  upper_basis <- predict(time_basis, log_relative_time(rep_len(upper_time, number_of_contrasts)))
  contrast <- upper_basis - lower_basis
  estimate <- 100 * as.numeric(contrast %*% fit$coefficient)
  standard_error <- 100 * sqrt(rowSums((contrast %*% fit$covariance) * contrast))
  margin <- qt((1 + confidence) / 2, df = fit$df) * standard_error
  tibble(estimate = estimate, lower = estimate - margin, upper = estimate + margin)
}

describe_sample <- function(sample, rows) {
  sprintf(
    "%d response observations, %d respondent-days, %d unique respondents",
    rows, nrow(sample), n_distinct(sample$respondent)
  )
}

describe_fit <- function(label, fit) {
  comparisons <- tribble(
    ~comparison, ~lower_index, ~upper_index,
    "25th to 75th percentile", 3L, 5L,
    "25th percentile to median", 3L, 4L,
    "median to 75th percentile", 4L, 5L,
    "median to 95th percentile", 4L, 6L,
    "5th percentile to median", 2L, 4L
  )
  differences <- estimate_difference(
    fit, duration_quantiles[comparisons$lower_index],
    duration_quantiles[comparisons$upper_index]
  )
  numerator_df <- length(fit$coefficient)
  statistic <- drop(crossprod(fit$coefficient, solve(fit$covariance, fit$coefficient))) /
    numerator_df
  p_value <- pf(statistic, numerator_df, fit$df, lower.tail = FALSE)
  c(
    label,
    sprintf(
      "  %s: %+.2f pp (%.0f%% CI %+.2f to %+.2f)",
      comparisons$comparison, differences$estimate, 100 * confidence,
      differences$lower, differences$upper
    ),
    sprintf(
      "  Overall duration association: F(%d, %d) = %.4f, p = %.4g",
      numerator_df, fit$df, statistic, p_value
    )
  )
}

record <- c(
  "Session completion time and signifier endorsement",
  sprintf("Snapshot: %s", describe_sample(sessions, nrow(responses))),
  sprintf(
    "Observation dates: %s through %s (%d dates)",
    min(sessions$observation_date), max(sessions$observation_date),
    n_distinct(sessions$observation_date)
  ),
  sprintf("Timed analysis: %s", describe_sample(timed, nrow(item_data))),
  sprintf(
    "Excluded sessions: %d missing duration, %d non-finite or nonpositive duration",
    sum(is.na(sessions$duration)),
    sum(!is.na(sessions$duration) & (!is.finite(sessions$duration) | sessions$duration <= 0))
  ),
  sprintf(
    "Timed respondents observed on multiple dates: %d",
    sum(count(timed, respondent)$n > 1)
  ),
  sprintf("Distinct signifiers in timed sessions: %d", n_distinct(item_data$item)),
  sprintf("Median answered signifiers per timed session: %.0f", median(timed$answer_count)),
  sprintf("Mean timed session endorsement share: %.2f%%", 100 * mean(timed$yes_share)),
  sprintf(
    "Timed sessions with a repeated exact answered set: %d",
    sum(duplicated(timed$answered_set) | duplicated(timed$answered_set, fromLast = TRUE))
  ),
  sprintf(
    "Duration percentiles (%.0f%%): recorded value %.2f, %.2fx median",
    100 * duration_probs, duration_quantiles, duration_quantiles / median_duration
  ),
  sprintf(
    "Central duration analysis (%g%% to %g%% duration quantiles, inclusive): %s",
    100 * duration_probs[1], 100 * duration_probs[7],
    describe_sample(central_sessions, nrow(central_items))
  ),
  describe_fit("Unadjusted", crude),
  describe_fit("Adjusted for answer count and survey date", count_date),
  describe_fit("Adjusted for answer count, survey date, and signifier", adjusted),
  describe_fit("Fully adjusted, excluding the duration tails", central)
)
writeLines(record, "results.txt")

plot_duration <- median_duration * 2^seq(
  log_relative_time(duration_quantiles[2]),
  log_relative_time(duration_quantiles[6]),
  length.out = 200
)
plot_duration <- sort(c(plot_duration, median_duration))
model_labels <- c("Unadjusted", "Adjusted for count, date and signifiers")
plot_data <- bind_rows(
  estimate_difference(crude, median_duration, plot_duration),
  estimate_difference(adjusted, median_duration, plot_duration)
) |>
  mutate(
    relative_duration = rep(plot_duration / median_duration, times = length(model_labels)),
    model = factor(rep(model_labels, each = length(plot_duration)), levels = model_labels)
  )

colors <- setNames(c("#A64E12", "#125C70"), model_labels)
figure <- ggplot(plot_data, aes(x = relative_duration, y = estimate)) +
  geom_hline(yintercept = 0, color = "#9CA8AC", linewidth = 0.4) +
  geom_vline(xintercept = 1, color = "#9CA8AC", linewidth = 0.4) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = model), alpha = 0.16) +
  geom_line(aes(color = model, linetype = model), linewidth = 1.14) +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors, guide = "none") +
  scale_linetype_manual(values = setNames(c("22", "solid"), model_labels)) +
  scale_x_continuous(
    trans = "log2",
    breaks = c(0.65, 0.8, 1, 1.25, 1.6, 2, 2.4),
    labels = c("0.65×", "0.8×", "1×", "1.25×", "1.6×", "2×", "2.4×")
  ) +
  labs(
    title = "Endorsement varies with session duration",
    subtitle = "Estimated difference from endorsement at the median duration",
    x = "Completion time relative to the median (log scale)",
    y = "Difference in Yes share\n(percentage points)",
    color = NULL,
    linetype = NULL,
    caption = "Bands show pointwise 95% confidence intervals clustered by respondent."
  ) +
  theme_minimal(base_size = 15) +
  theme(
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.title = element_text(face = "bold", color = "#182D36", size = 20),
    plot.subtitle = element_text(color = "#334C55", size = 13),
    plot.caption = element_text(hjust = 0, color = "#405A63", size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "#DFE7E9", linewidth = 0.35),
    axis.title.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.text = element_text(color = "#334C55"),
    legend.position = "top",
    legend.justification = "left",
    legend.key.width = grid::unit(26, "pt"),
    plot.margin = margin(13, 16, 13, 16)
  )

ggsave("visualization.png", plot = figure, width = 8, height = 5.2, dpi = 180, bg = "white")
