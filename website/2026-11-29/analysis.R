#!/usr/bin/env Rscript

library(tidyverse)

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
minimum_respondents <- 50L
family_confidence <- 0.95
signifiers_per_end <- 5L

responses <- read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(),
    hashed_respondent_id = col_character(),
    birth_country = col_character(),
    residence_country = col_character()
  ),
  na = c("", "NA"),
  trim_ws = TRUE,
  progress = FALSE
)

stopifnot(
  nrow(problems(responses)) == 0L,
  nrow(responses) == 807560L,
  max(responses$observation_date) == as.Date("2026-11-28"),
  all(responses$endorsed %in% c(0L, 1L)),
  !anyNA(responses[c("observation_date", "hashed_respondent_id", "signifier")]),
  all(str_detect(responses$hashed_respondent_id, "^[0-9a-f]{12}$")),
  anyDuplicated(responses[c("hashed_respondent_id", "observation_date", "signifier")]) == 0L
)

responses <- responses |>
  mutate(
    across(c(birth_country, residence_country), ~ na_if(str_trim(.x), "")),
    country_group = case_when(
      is.na(birth_country) | is.na(residence_country) ~ "Missing country",
      birth_country == residence_country ~ "Birth country",
      TRUE ~ "Elsewhere"
    )
  )

respondent_days <- responses |>
  distinct(hashed_respondent_id, observation_date, birth_country, residence_country)
stopifnot(anyDuplicated(respondent_days[c("hashed_respondent_id", "observation_date")]) == 0L)

classified <- responses |>
  filter(country_group != "Missing country") |>
  mutate(elsewhere = country_group == "Elsewhere")

sample_counts <- function(data) {
  data |>
    summarise(
      answers = n(),
      respondent_days = n_distinct(hashed_respondent_id, observation_date),
      respondents = n_distinct(hashed_respondent_id)
    )
}

# Compare answers to the same signifier on dates represented by both groups.
shared_dates <- classified |>
  summarise(
    n_elsewhere = sum(elsewhere),
    n_birth = sum(!elsewhere),
    yes_elsewhere = sum(endorsed[elsewhere]),
    yes_birth = sum(endorsed[!elsewhere]),
    .by = c(signifier, observation_date)
  ) |>
  filter(n_elsewhere > 0L, n_birth > 0L)

shared_answers <- classified |>
  inner_join(shared_dates, by = c("signifier", "observation_date"), relationship = "many-to-one")

eligible <- shared_answers |>
  summarise(
    n_answers_birth = sum(!elsewhere),
    n_people_birth = n_distinct(hashed_respondent_id[!elsewhere]),
    n_answers_elsewhere = sum(elsewhere),
    n_people_elsewhere = n_distinct(hashed_respondent_id[elsewhere]),
    shared_dates = n_distinct(observation_date),
    .by = signifier
  ) |>
  filter(n_people_birth >= minimum_respondents, n_people_elsewhere >= minimum_respondents) |>
  arrange(signifier)

comparison_answers <- shared_answers |>
  semi_join(eligible, by = "signifier")
stopifnot(nrow(eligible) >= 2L * signifiers_per_end)

# The weight for a date is the product of group sizes divided by their sum.
# Each weighted Yes rate can be computed without dividing by either group size.
date_contributions <- function(n_birth, n_elsewhere, yes_birth, yes_elsewhere) {
  total <- n_birth + n_elsewhere
  tibble(
    weight = n_birth * n_elsewhere / total,
    birth = n_elsewhere * yes_birth / total,
    elsewhere = n_birth * yes_elsewhere / total
  )
}

estimate_signifier <- function(answers) {
  dates <- answers |> distinct(observation_date, .keep_all = TRUE)
  contributions <- date_contributions(
    dates$n_birth, dates$n_elsewhere, dates$yes_birth, dates$yes_elsewhere
  )
  total_weight <- sum(contributions$weight)
  birth_rate <- sum(contributions$birth) / total_weight
  elsewhere_rate <- sum(contributions$elsewhere) / total_weight
  gap <- elsewhere_rate - birth_rate

  # Delete each respondent across all their dates. The unique response key
  # guarantees that each date they contributed to loses exactly one answer.
  # If deletion removes a group's last answer on a date, its weight becomes zero.
  original <- date_contributions(
    answers$n_birth, answers$n_elsewhere, answers$yes_birth, answers$yes_elsewhere
  )
  after_deletion <- date_contributions(
    answers$n_birth - !answers$elsewhere,
    answers$n_elsewhere - answers$elsewhere,
    answers$yes_birth - answers$endorsed * !answers$elsewhere,
    answers$yes_elsewhere - answers$endorsed * answers$elsewhere
  )
  deletions <- tibble(
    hashed_respondent_id = answers$hashed_respondent_id,
    change_weight = after_deletion$weight - original$weight,
    change_gap_numerator = (after_deletion$elsewhere - after_deletion$birth) -
      (original$elsewhere - original$birth)
  ) |>
    summarise(
      change_weight = sum(change_weight),
      change_gap_numerator = sum(change_gap_numerator),
      .by = hashed_respondent_id
    )
  stopifnot(all(total_weight + deletions$change_weight > 0))
  deleted_gaps <- (total_weight * gap + deletions$change_gap_numerator) /
    (total_weight + deletions$change_weight)
  n_people <- length(deleted_gaps)
  jackknife_se <- sqrt((n_people - 1) / n_people * sum((deleted_gaps - mean(deleted_gaps))^2))

  tibble(
    birth_yes_pct = 100 * birth_rate,
    elsewhere_yes_pct = 100 * elsewhere_rate,
    gap_pp = 100 * gap,
    se_pp = 100 * jackknife_se
  )
}

tail_probability <- (1 - family_confidence) / (2 * nrow(eligible))
estimates <- comparison_answers |>
  group_by(signifier) |>
  group_modify(~ estimate_signifier(.x)) |>
  ungroup() |>
  inner_join(eligible, by = "signifier", relationship = "one-to-one") |>
  mutate(
    # Use the smaller group's count for a cautious t cutoff with unequal groups.
    df = pmin(n_people_birth, n_people_elsewhere) - 1L,
    critical_value = qt(tail_probability, df = df, lower.tail = FALSE),
    lower_pp = pmax(-100, gap_pp - critical_value * se_pp),
    upper_pp = pmin(100, gap_pp + critical_value * se_pp),
    interval_excludes_zero = lower_pp > 0 | upper_pp < 0
  ) |>
  arrange(gap_pp, signifier)

extremes <- c(head(estimates$signifier, signifiers_per_end), tail(estimates$signifier, signifiers_per_end))
shown <- estimates |>
  filter(signifier %in% extremes | interval_excludes_zero) |>
  mutate(
    signifier = factor(signifier, levels = as.character(signifier)),
    interval_position = if_else(interval_excludes_zero, "Excludes zero", "Includes zero"),
    interval_position = factor(interval_position, levels = c("Excludes zero", "Includes zero"))
  )

axis_limit <- 20 * ceiling(max(abs(c(shown$lower_pp, shown$upper_pp))) / 20)
figure <- ggplot(shown, aes(x = gap_pp, y = signifier)) +
  geom_vline(xintercept = 0, colour = "#384553", linewidth = 0.6) +
  geom_segment(
    aes(x = lower_pp, xend = upper_pp, yend = signifier),
    colour = "#42667A", linewidth = 0.85, lineend = "round"
  ) +
  geom_point(aes(fill = interval_position), shape = 21, size = 3.6, colour = "#1D4C65", stroke = 1.1) +
  scale_fill_manual(values = c("Excludes zero" = "#1D4C65", "Includes zero" = "white"), drop = FALSE) +
  scale_x_continuous(limits = c(-axis_limit, axis_limit), breaks = seq(-axis_limit, axis_limit, by = 20)) +
  labs(
    title = "Differences in self-description",
    subtitle = paste0(
      "The ", signifiers_per_end, " largest estimated gaps in each direction, plus any other\n",
      "signifier whose adjusted interval excludes zero"
    ),
    x = "Gap in Yes responses (percentage points)",
    y = NULL,
    fill = "Interval",
    caption = paste(
      "Negative gaps indicate higher endorsement in the birth-country group.",
      "Positive gaps indicate higher endorsement in the elsewhere group.",
      sprintf("Bars show %.0f%% confidence intervals adjusted for all %d comparisons.",
              100 * family_confidence, nrow(estimates)),
      sep = "\n"
    )
  ) +
  theme_minimal(base_size = 17) +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(23, 23, 18, 23),
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 25, margin = margin(b = 8), colour = "#152E40"),
    plot.subtitle = element_text(size = 15, lineheight = 1.15, colour = "#384553", margin = margin(b = 14)),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(colour = "#DFE7EA", linewidth = 0.45),
    panel.grid.major.y = element_line(colour = "#EDF1F3", linewidth = 0.4),
    axis.text.y = element_text(colour = "#152E40", margin = margin(r = 9)),
    axis.text.x = element_text(colour = "#384553"),
    axis.title.x = element_text(size = 14, margin = margin(t = 9), colour = "#152E40"),
    legend.position = "bottom",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12),
    legend.margin = margin(0, 0, 0, 0),
    plot.caption.position = "plot",
    plot.caption = element_text(hjust = 0, size = 11, lineheight = 1.18, colour = "#384553")
  )

ggsave("visualization.png", figure, width = 8, height = 7.9, dpi = 180, bg = "white")

count_line <- function(label, count) {
  paste(label, count$answers, count$respondent_days, count$respondents, sep = "\t")
}

birth <- classified |> filter(!elsewhere)
away <- classified |> filter(elsewhere)
compared_birth <- comparison_answers |> filter(!elsewhere)
compared_away <- comparison_answers |> filter(elsewhere)

table_columns <- estimates |>
  transmute(
    signifier,
    shared_dates,
    n_answers_birth,
    n_people_birth,
    n_answers_elsewhere,
    n_people_elsewhere,
    birth_yes_pct = sprintf("%.1f", birth_yes_pct),
    elsewhere_yes_pct = sprintf("%.1f", elsewhere_yes_pct),
    gap_pp = sprintf("%.1f", gap_pp),
    lower_pp = sprintf("%.1f", lower_pp),
    upper_pp = sprintf("%.1f", upper_pp),
    se_pp = sprintf("%.2f", se_pp),
    df,
    interval_excludes_zero
  )

results <- c(
  "Birth country and signifier endorsement",
  "",
  "Snapshot",
  "Data source is Ipseity Daily, released under CC BY 4.0.",
  paste("First observation date", min(responses$observation_date), sep = "\t"),
  paste("Last observation date", max(responses$observation_date), sep = "\t"),
  paste("Observation dates", n_distinct(responses$observation_date), sep = "\t"),
  paste("Signifiers in snapshot", n_distinct(responses$signifier), sep = "\t"),
  paste("Residence countries among classified respondent-days",
        n_distinct(classified$residence_country), sep = "\t"),
  paste("Residence country when all classified respondent-days share one",
        if (n_distinct(classified$residence_country) == 1L) unique(classified$residence_country) else "Multiple",
        sep = "\t"),
  "",
  "Sample counts",
  "Sample\tAnswers\tRespondent-days\tUnique respondents",
  count_line("Full snapshot", sample_counts(responses)),
  count_line("Missing at least one country", sample_counts(filter(responses, country_group == "Missing country"))),
  count_line("Both countries reported", sample_counts(classified)),
  count_line("Birth country, all classified answers", sample_counts(birth)),
  count_line("Elsewhere, all classified answers", sample_counts(away)),
  count_line("Eligible signifiers on shared dates", sample_counts(comparison_answers)),
  count_line("Birth country, eligible signifiers on shared dates", sample_counts(compared_birth)),
  count_line("Elsewhere, eligible signifiers on shared dates", sample_counts(compared_away)),
  "",
  "Analysis design and coverage",
  "A shared date for a signifier has a completed answer in both groups.",
  "Reported Yes rates use the same date weights in each group.",
  "Date weight is the product of the two answer counts divided by their sum.",
  "The gap is the elsewhere Yes rate minus the birth-country Yes rate in percentage points.",
  "The jackknife deletes one respondent across all dates and refits the gap.",
  "Intervals use jackknife standard errors and Bonferroni-adjusted t cutoffs.",
  "Degrees of freedom equal the smaller group respondent count minus one.",
  "Signifier answer counts also count distinct respondent-days for that signifier.",
  paste("Required unique respondents per group and signifier", minimum_respondents, sep = "\t"),
  paste("Signifiers compared", nrow(estimates), sep = "\t"),
  paste("Family confidence level (percent)", 100 * family_confidence, sep = "\t"),
  paste("Minimum shared dates per eligible signifier", min(estimates$shared_dates), sep = "\t"),
  paste("Maximum shared dates per eligible signifier", max(estimates$shared_dates), sep = "\t"),
  paste("Minimum unique birth-country respondents per eligible signifier",
        min(estimates$n_people_birth), sep = "\t"),
  paste("Minimum unique elsewhere respondents per eligible signifier",
        min(estimates$n_people_elsewhere), sep = "\t"),
  paste("Positive gap estimates", sum(estimates$gap_pp > 0), sep = "\t"),
  paste("Negative gap estimates", sum(estimates$gap_pp < 0), sep = "\t"),
  paste("Zero gap estimates", sum(estimates$gap_pp == 0), sep = "\t"),
  paste("Intervals entirely above zero", sum(estimates$lower_pp > 0), sep = "\t"),
  paste("Intervals entirely below zero", sum(estimates$upper_pp < 0), sep = "\t"),
  paste("Intervals including zero", sum(!estimates$interval_excludes_zero), sep = "\t"),
  paste("Signifiers displayed from each end of the point estimates", signifiers_per_end, sep = "\t"),
  "All signifiers whose interval excludes zero are displayed.",
  paste("Total signifiers displayed", nrow(shown), sep = "\t"),
  paste("Displayed signifiers from top to bottom", paste(rev(as.character(shown$signifier)), collapse = ", "), sep = "\t"),
  "",
  "Signifier estimates in ascending order of the estimated gap",
  paste(names(table_columns), collapse = "\t"),
  do.call(paste, c(as.list(table_columns), sep = "\t"))
)
writeLines(enc2utf8(results), "results.txt", useBytes = TRUE)
