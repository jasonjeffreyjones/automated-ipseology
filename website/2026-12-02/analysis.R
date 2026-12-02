#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(tidyverse))

age_cutoff <- 40
minimum_answers <- 50L
minimum_respondents <- 20L
number_to_report <- 10L
confidence_level <- 0.95

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
survey <- read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character(),
    age = col_double()
  ),
  na = c("", "NA"),
  progress = FALSE
)

if (nrow(problems(survey)) > 0L ||
    anyNA(survey[c("endorsed", "signifier", "observation_date", "hashed_respondent_id")]) ||
    any(!survey$endorsed %in% c(0L, 1L)) ||
    any(!is.finite(survey$age[!is.na(survey$age)])) ||
    anyDuplicated(survey[c("hashed_respondent_id", "observation_date", "signifier")]) > 0L) {
  stop("The source data contain invalid or duplicate responses.")
}

survey <- survey |>
  mutate(age_group = case_when(
    is.na(age) ~ "Missing age",
    age > age_cutoff ~ "Older",
    TRUE ~ "Younger"
  ))
age_known <- survey |> filter(!is.na(age))

sample_counts <- function(data, label) {
  data |>
    summarise(
      sample = label,
      answers = n(),
      respondent_days = n_distinct(hashed_respondent_id, observation_date),
      respondents = n_distinct(hashed_respondent_id)
    )
}

coverage <- bind_rows(
  sample_counts(survey, "Full snapshot"),
  sample_counts(age_known, "Known age"),
  sample_counts(filter(age_known, age_group == "Older"), "Older"),
  sample_counts(filter(age_known, age_group == "Younger"), "Younger"),
  sample_counts(filter(survey, age_group == "Missing age"), "Missing age")
)

participation <- age_known |>
  summarise(
    dates = n_distinct(observation_date),
    age_groups = n_distinct(age_group),
    .by = hashed_respondent_id
  )

# Each proportion is the share of answered observations that were Yes.
# Keep each respondent's counts so the variance can allow for repeat answers.
respondent_counts <- age_known |>
  summarise(
    answers = n(),
    yes = sum(endorsed),
    .by = c(signifier, age_group, hashed_respondent_id)
  )

group_rates <- respondent_counts |>
  summarise(
    answers = sum(answers),
    yes = sum(yes),
    respondents = n(),
    .by = c(signifier, age_group)
  ) |>
  mutate(rate = yes / answers)

eligible <- group_rates |>
  filter(answers >= minimum_answers, respondents >= minimum_respondents) |>
  summarise(groups_passing = n(), .by = signifier) |>
  filter(groups_passing == 2L) |>
  select(signifier)

if (nrow(eligible) < number_to_report) {
  stop("Too few signifiers meet the minimum sample sizes in both age groups.")
}

eligible_rates <- semi_join(group_rates, eligible, by = "signifier")

# The score is this respondent's contribution to the difference in proportions.
# Sum the two age-group contributions before squaring if a person is in both.
cluster_variance <- respondent_counts |>
  inner_join(
    select(eligible_rates, signifier, age_group, group_answers = answers, rate),
    by = c("signifier", "age_group")
  ) |>
  mutate(
    score = (yes - rate * answers) / group_answers,
    score = if_else(age_group == "Older", score, -score)
  ) |>
  summarise(score = sum(score), .by = c(signifier, hashed_respondent_id)) |>
  summarise(
    clusters = n(),
    variance = sum(score^2) * clusters / (clusters - 1),
    .by = signifier
  )

# Use a Bonferroni adjustment across the entire family screened for the ranking.
tail_probability <- (1 - confidence_level) / (2 * nrow(eligible))
estimates <- eligible_rates |>
  mutate(age_group = str_to_lower(age_group, locale = "en")) |>
  pivot_wider(
    names_from = age_group,
    values_from = c(answers, yes, respondents, rate),
    names_glue = "{age_group}_{.value}"
  ) |>
  inner_join(cluster_variance, by = "signifier") |>
  mutate(
    difference = older_rate - younger_rate,
    margin = qt(1 - tail_probability, df = clusters - 1) * sqrt(variance),
    lower = difference - margin,
    upper = difference + margin
  ) |>
  arrange(desc(difference), signifier, .locale = "C")

top <- estimates |>
  slice_head(n = number_to_report) |>
  mutate(rank = row_number())

# Labels are data. Check that the public output will contain safe, single-line labels.
if (any(str_detect(top$signifier, "@|[[:cntrl:]]|(?i)\\b[0-9a-f]{12}\\b"))) {
  stop("A selected signifier cannot be used as a public label.")
}

all_signifiers <- n_distinct(survey$signifier)
results <- c(
  "Ipseity Daily age-group endorsement comparison",
  "Data source: Ipseity Daily, Creative Commons Attribution 4.0 International.",
  "",
  sprintf("Observation date range (UTC): %s to %s", min(survey$observation_date),
          max(survey$observation_date)),
  sprintf("Observation dates represented: %d", n_distinct(survey$observation_date)),
  "Sample\tResponse observations\tRespondent-days\tUnique respondents",
  with(coverage, sprintf("%s\t%d\t%d\t%d", sample, answers, respondent_days, respondents)),
  sprintf("Known-age respondents with answers on multiple dates: %d",
          sum(participation$dates > 1L)),
  sprintf("Respondents counted in both age groups: %d",
          sum(participation$age_groups > 1L)),
  "",
  sprintf("Older: age > %d. Younger: age <= %d.", age_cutoff, age_cutoff),
  "Rate: Yes answers divided by all answered observations for the same signifier and age group.",
  sprintf("Eligibility per age group: at least %d answers from at least %d respondents.",
          minimum_answers, minimum_respondents),
  sprintf("Signifiers in full snapshot: %d", all_signifiers),
  sprintf("Eligible signifiers: %d", nrow(estimates)),
  sprintf("Ineligible signifiers: %d", all_signifiers - nrow(estimates)),
  sprintf("Eligible signifiers with positive estimated gaps: %d", sum(estimates$difference > 0)),
  sprintf("Reported signifiers: %d", nrow(top)),
  "Ranking: largest signed Older minus Younger rate difference first.",
  sprintf("Intervals: approximate %.0f%% simultaneous confidence intervals across eligible signifiers.",
          100 * confidence_level),
  "Intervals use respondent-clustered standard errors and Bonferroni-adjusted t critical values.",
  sprintf("Reported signifiers with a lower interval bound above zero: %d", sum(top$lower > 0)),
  "Within each signifier and age group, the respondent-day count equals the answer count.",
  "Respondent counts can overlap across signifiers and age groups.",
  "",
  paste(
    "Rank", "Signifier", "Older answers", "Older Yes", "Older respondents", "Older rate (%)",
    "Younger answers", "Younger Yes", "Younger respondents", "Younger rate (%)",
    "Gap (percentage points)", "Lower bound (percentage points)", "Upper bound (percentage points)",
    sep = "\t"
  ),
  with(top, sprintf(
    "%d\t%s\t%d\t%d\t%d\t%.1f\t%d\t%d\t%d\t%.1f\t%.1f\t%.1f\t%.1f",
    rank, signifier, older_answers, older_yes, older_respondents, 100 * older_rate,
    younger_answers, younger_yes, younger_respondents, 100 * younger_rate,
    100 * difference, 100 * lower, 100 * upper
  ))
)

figure <- top |>
  mutate(signifier = factor(signifier, levels = rev(signifier))) |>
  ggplot(aes(x = 100 * difference, y = signifier)) +
  geom_vline(xintercept = 0, colour = "#576672", linewidth = 0.7, linetype = "dashed") +
  geom_segment(
    aes(x = 100 * lower, xend = 100 * upper, yend = signifier),
    linewidth = 0.9, lineend = "round", colour = "#3D6475"
  ) +
  geom_point(size = 3.4, colour = "#143E52") +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 6)) +
  scale_y_discrete(labels = function(labels) str_wrap(labels, width = 21)) +
  labs(
    title = "Largest gaps in Yes responses by age",
    subtitle = sprintf(
      paste0("Ages over %d compared with ages %d and younger\n",
             "Lines show %.0f%% simultaneous confidence intervals"),
      age_cutoff, age_cutoff, 100 * confidence_level
    ),
    x = "Older minus Younger (percentage points)",
    y = NULL
  ) +
  theme_minimal(base_size = 16) +
  theme(
    plot.title.position = "plot",
    plot.title = element_text(face = "bold", size = 21, colour = "#172C36"),
    plot.subtitle = element_text(size = 14, colour = "#334B57", margin = margin(b = 12)),
    axis.text = element_text(colour = "#172C36"),
    axis.text.y = element_text(margin = margin(r = 8)),
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(colour = "#D9E3E8", linewidth = 0.45),
    plot.margin = margin(14, 18, 12, 16)
  )

ggsave("visualization.png", plot = figure, width = 7.6, height = 5.9, dpi = 180, bg = "white")
write_lines(results, "results.txt")
