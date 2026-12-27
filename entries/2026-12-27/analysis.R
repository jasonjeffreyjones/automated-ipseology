#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(tidyverse))

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
minimum_answers <- 50L
minimum_respondents <- 20L
confidence_level <- 0.95
figure_items <- 10L
beer_group <- "Beer only"
wine_group <- "Wine only"
focal_items <- c("beer lover", "wine lover")

responses <- read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(),
    hashed_respondent_id = col_character()
  ),
  show_col_types = FALSE,
  progress = FALSE
)
stopifnot(
  nrow(problems(responses)) == 0,
  all(complete.cases(responses)),
  all(responses$endorsed %in% c(0L, 1L)),
  all(nzchar(responses$signifier)),
  anyDuplicated(select(responses, hashed_respondent_id, observation_date, signifier)) == 0
)

# The focal responses and the candidate response must refer to the same day.
paired_days <- responses |>
  filter(signifier %in% focal_items) |>
  pivot_wider(names_from = signifier, values_from = endorsed) |>
  filter(!is.na(`beer lover`), !is.na(`wine lover`))

exclusive_days <- paired_days |>
  filter(`beer lover` != `wine lover`) |>
  transmute(
    hashed_respondent_id,
    observation_date,
    group = if_else(`beer lover` == 1L, beer_group, wine_group)
  )

candidate_responses <- responses |>
  filter(!signifier %in% focal_items) |>
  inner_join(
    exclusive_days,
    by = join_by(hashed_respondent_id, observation_date),
    relationship = "many-to-one"
  ) |>
  mutate(month = format(observation_date, "%Y-%m"))

# Keep only months in which both groups answered the candidate signifier.
shared_month_responses <- candidate_responses |>
  filter(n_distinct(group) == 2L, .by = c(signifier, month))

eligible_items <- shared_month_responses |>
  summarise(
    answers = n(),
    respondents = n_distinct(hashed_respondent_id),
    .by = c(signifier, group)
  ) |>
  summarise(
    eligible = all(answers >= minimum_answers & respondents >= minimum_respondents),
    .by = signifier
  ) |>
  filter(eligible)
stopifnot(nrow(eligible_items) > 0)

estimate_gap <- function(item) {
  beer <- filter(item, group == beer_group)
  wine <- filter(item, group == wine_group)
  month_rates <- item |>
    summarise(
      beer_count = sum(group == beer_group),
      wine_count = sum(group == wine_group),
      beer_rate = mean(endorsed[group == beer_group]),
      wine_rate = mean(endorsed[group == wine_group]),
      .by = month
    ) |>
    mutate(overlap_weight = beer_count * wine_count / (beer_count + wine_count))
  beer_rate <- weighted.mean(month_rates$beer_rate, month_rates$overlap_weight)
  wine_rate <- weighted.mean(month_rates$wine_rate, month_rates$overlap_weight)
  gap <- beer_rate - wine_rate

  # The overlap-weighted gap is also the beer-group coefficient from a
  # linear regression with a separate intercept for each month. Use the
  # within-month regression to get respondent-clustered standard errors.
  within_month <- item |>
    mutate(
      beer_indicator = as.integer(group == beer_group),
      centered_group = beer_indicator - mean(beer_indicator),
      centered_endorsement = endorsed - mean(endorsed),
      .by = month
    ) |>
    mutate(score = centered_group * (centered_endorsement - gap * centered_group))
  information <- sum(within_month$centered_group^2)
  cluster_scores <- within_month |>
    summarise(score = sum(score), .by = hashed_respondent_id)
  respondent_count <- nrow(cluster_scores)
  parameter_count <- nrow(month_rates) + 1L
  correction <- (respondent_count / (respondent_count - 1)) *
    ((nrow(item) - 1) / (nrow(item) - parameter_count))
  standard_error <- sqrt(correction * sum(cluster_scores$score^2)) / information
  beer_respondents <- n_distinct(beer$hashed_respondent_id)
  wine_respondents <- n_distinct(wine$hashed_respondent_id)

  tibble(
    months = nrow(month_rates),
    beer_answers = nrow(beer),
    wine_answers = nrow(wine),
    beer_respondents = beer_respondents,
    wine_respondents = wine_respondents,
    respondents = respondent_count,
    beer_rate = beer_rate,
    wine_rate = wine_rate,
    gap = gap,
    unadjusted_gap = mean(beer$endorsed) - mean(wine$endorsed),
    standard_error = standard_error,
    degrees_freedom = min(beer_respondents, wine_respondents) - 1L
  )
}

alpha <- 1 - confidence_level
ranked <- shared_month_responses |>
  semi_join(eligible_items, by = "signifier") |>
  group_by(signifier) |>
  group_modify(~ estimate_gap(.x)) |>
  ungroup()
stopifnot(all(is.finite(ranked$standard_error) & ranked$standard_error > 0))

ranked <- ranked |>
  mutate(
    pointwise_margin = qt(1 - alpha / 2, degrees_freedom) * standard_error,
    simultaneous_margin = qt(1 - alpha / (2 * n()), degrees_freedom) * standard_error,
    pointwise_lower = pmax(-1, gap - pointwise_margin),
    pointwise_upper = pmin(1, gap + pointwise_margin),
    lower = pmax(-1, gap - simultaneous_margin),
    upper = pmin(1, gap + simultaneous_margin),
    distinguishable = lower > 0 | upper < 0
  ) |>
  arrange(desc(abs(gap)), signifier, .locale = "C") |>
  mutate(rank = row_number())

figure_data <- ranked |>
  slice_head(n = figure_items) |>
  mutate(
    signifier = fct_reorder(signifier, gap),
    direction = if_else(gap > 0, "Beer only", "Wine only")
  )
axis_limit <- min(100, max(20, ceiling(max(abs(c(figure_data$lower, figure_data$upper))) * 5) * 20))

figure <- ggplot(figure_data, aes(y = signifier, colour = direction)) +
  geom_vline(xintercept = 0, colour = "#6D787F", linewidth = 0.55, linetype = "dashed") +
  geom_errorbar(
    aes(xmin = 100 * lower, xmax = 100 * upper),
    orientation = "y", width = 0.18, linewidth = 0.8
  ) +
  geom_point(aes(x = 100 * gap), size = 3.4) +
  scale_colour_manual(values = c("Beer only" = "#1A6C66", "Wine only" = "#934421"), guide = "none") +
  scale_x_continuous(
    breaks = seq(-axis_limit, axis_limit, length.out = 5),
    labels = function(x) ifelse(x > 0, paste0("+", x), as.character(x)),
    expand = expansion(mult = 0.045)
  ) +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 23)) +
  coord_cartesian(xlim = c(-axis_limit, axis_limit)) +
  labs(
    title = "What else describes beer and wine lovers?",
    subtitle = paste(
      "Largest endorsement gaps among people who chose just one label",
      "Comparisons use answers from the same calendar months",
      sep = "\n"
    ),
    x = "Endorsement gap (percentage points)\n\u2190 Wine only higher        Beer only higher \u2192",
    y = "Signifier",
    caption = sprintf(
      "Bars show %.0f%% simultaneous confidence intervals\nacross all %d eligible signifiers.",
      100 * confidence_level, nrow(ranked)
    )
  ) +
  theme_minimal(base_size = 17) +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 23, colour = "#18282E"),
    plot.subtitle = element_text(size = 16, colour = "#334950", margin = margin(b = 14)),
    plot.caption.position = "plot",
    plot.caption = element_text(hjust = 0, size = 14, colour = "#334950", margin = margin(t = 14)),
    axis.title.x = element_text(size = 15, margin = margin(t = 12)),
    axis.title.y = element_text(size = 14, margin = margin(r = 12)),
    axis.text = element_text(colour = "#18282E"),
    panel.grid.major.x = element_line(colour = "#E2E8E8", linewidth = 0.35),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(17, 22, 15, 18)
  )

data_days <- distinct(responses, hashed_respondent_id, observation_date)
paired_beer <- filter(exclusive_days, group == beer_group)
paired_wine <- filter(exclusive_days, group == wine_group)
both_yes <- filter(paired_days, `beer lover` == 1L, `wine lover` == 1L)
both_no <- filter(paired_days, `beer lover` == 0L, `wine lover` == 0L)
same_day_dates <- intersect(paired_beer$observation_date, paired_wine$observation_date)
study_counts <- c(
  sprintf("Snapshot date range: %s to %s", min(responses$observation_date), max(responses$observation_date)),
  sprintf("Snapshot response observations: %d", nrow(responses)),
  sprintf("Snapshot respondent-days: %d", nrow(data_days)),
  sprintf("Snapshot unique respondents: %d", n_distinct(data_days$hashed_respondent_id)),
  sprintf("Snapshot distinct signifiers: %d", n_distinct(responses$signifier)),
  sprintf("Beer lover response observations (including when asked alone): %d", sum(responses$signifier == focal_items[1])),
  sprintf("Wine lover response observations (including when asked alone): %d", sum(responses$signifier == focal_items[2])),
  sprintf("Paired focal response observations: %d", 2L * nrow(paired_days)),
  sprintf("Paired focal respondent-days: %d", nrow(paired_days)),
  sprintf("Unique respondents with paired focal answers: %d", n_distinct(paired_days$hashed_respondent_id)),
  sprintf("Respondent-days endorsing both focal labels: %d", nrow(both_yes)),
  sprintf("Respondent-days endorsing neither focal label: %d", nrow(both_no)),
  sprintf("Exclusive focal response observations: %d", 2L * nrow(exclusive_days)),
  sprintf("Exclusive focal respondent-days: %d", nrow(exclusive_days)),
  sprintf("Unique respondents with exclusive focal answers: %d", n_distinct(exclusive_days$hashed_respondent_id)),
  sprintf("Beer-only respondent-days: %d", nrow(paired_beer)),
  sprintf("Beer-only unique respondents: %d", n_distinct(paired_beer$hashed_respondent_id)),
  sprintf("Wine-only respondent-days: %d", nrow(paired_wine)),
  sprintf("Wine-only unique respondents: %d", n_distinct(paired_wine$hashed_respondent_id)),
  sprintf("Survey dates with both exclusive groups represented: %d", length(same_day_dates)),
  sprintf("Other signifiers answered on exclusive focal days: %d", n_distinct(candidate_responses$signifier)),
  sprintf("Required candidate answers (one per respondent-day) per group in shared months: %d", minimum_answers),
  sprintf("Required unique candidate respondents per group in shared months: %d", minimum_respondents),
  sprintf("Eligible signifiers tested: %d", nrow(ranked)),
  sprintf("Number with simultaneous intervals excluding zero: %d", sum(ranked$distinguishable)),
  sprintf("Signifiers shown in figure: %d", nrow(figure_data)),
  sprintf("Pointwise and simultaneous confidence level (percent): %.0f", 100 * confidence_level)
)

result_table <- ranked |>
  transmute(
    rank, signifier, months,
    beer_answers, wine_answers, beer_respondents, wine_respondents, respondents,
    beer_pct = sprintf("%.1f", 100 * beer_rate),
    wine_pct = sprintf("%.1f", 100 * wine_rate),
    gap_pp = sprintf("%+.1f", 100 * gap),
    unadjusted_gap_pp = sprintf("%+.1f", 100 * unadjusted_gap),
    pointwise_lower_pp = sprintf("%+.1f", 100 * pointwise_lower),
    pointwise_upper_pp = sprintf("%+.1f", 100 * pointwise_upper),
    simultaneous_lower_pp = sprintf("%+.1f", 100 * lower),
    simultaneous_upper_pp = sprintf("%+.1f", 100 * upper),
    distinguishable
  )
result_rows <- do.call(paste, c(as.list(result_table), sep = "\t"))
write_lines(
  c(
    "Beer lover versus wine lover",
    study_counts,
    "",
    "Candidate ranks by absolute month-overlap-weighted endorsement gap.",
    "Percentages use the same month weights in both groups. Gaps are beer only minus wine only.",
    "Group answers are signifier responses and respondent-days. Respondent counts can overlap.",
    "The unadjusted gap uses the same respondent-days without month weighting.",
    "Intervals cluster by respondent. Simultaneous intervals use the Bonferroni correction.",
    paste(names(result_table), collapse = "\t"),
    result_rows
  ),
  "results.txt"
)
ggsave("visualization.png", plot = figure, width = 8.4, height = 7.6, dpi = 180, bg = "white")
