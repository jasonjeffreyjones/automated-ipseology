#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(tidyverse))

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
target <- "churchgoer"
minimum_answers <- 50L
minimum_people <- 20L
rank_count <- 20L
confidence_level <- 0.95

responses <- read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character()
  ),
  trim_ws = FALSE,
  show_col_types = FALSE,
  progress = FALSE
)
stopifnot(
  nrow(problems(responses)) == 0L,
  !anyNA(responses),
  all(responses$endorsed %in% c(0L, 1L)),
  anyDuplicated(select(responses, hashed_respondent_id, observation_date, signifier)) == 0L
)

churchgoer_days <- responses |>
  filter(signifier == target) |>
  select(hashed_respondent_id, observation_date, churchgoer = endorsed)

paired <- responses |>
  filter(signifier != target) |>
  inner_join(
    churchgoer_days,
    by = c("hashed_respondent_id", "observation_date"),
    relationship = "many-to-one"
  )

# Use only dates with answers to both items in each churchgoer group. The
# overlap weight is the same for both Yes rates and is largest when both
# groups have substantial numbers of answers on the date.
date_overlap <- paired |>
  group_by(signifier, observation_date) |>
  summarise(
    group_yes = sum(churchgoer),
    group_no = n() - group_yes,
    endorsed_yes = sum(endorsed * churchgoer),
    endorsed_no = sum(endorsed) - endorsed_yes,
    .groups = "drop"
  ) |>
  filter(group_yes > 0L, group_no > 0L) |>
  mutate(
    group_fraction = group_yes / (group_yes + group_no),
    overall_rate = (endorsed_yes + endorsed_no) / (group_yes + group_no),
    rate_yes = endorsed_yes / group_yes,
    rate_no = endorsed_no / group_no,
    overlap_weight = group_fraction * group_no
  )

comparable <- paired |>
  semi_join(date_overlap, by = c("signifier", "observation_date"))

eligible <- comparable |>
  group_by(signifier, churchgoer) |>
  summarise(
    answers = n(),
    people = n_distinct(hashed_respondent_id),
    .groups = "drop"
  ) |>
  group_by(signifier) |>
  filter(all(answers >= minimum_answers), all(people >= minimum_people)) |>
  ungroup() |>
  pivot_wider(names_from = churchgoer, values_from = c(answers, people)) |>
  rename(answers_yes = answers_1, answers_no = answers_0,
         people_yes = people_1, people_no = people_0)

analysis_rows <- comparable |>
  semi_join(eligible, by = "signifier")

effects <- date_overlap |>
  semi_join(eligible, by = "signifier") |>
  group_by(signifier) |>
  summarise(
    dates = n(),
    weight_sum = sum(overlap_weight),
    rate_yes = weighted.mean(rate_yes, overlap_weight),
    rate_no = weighted.mean(rate_no, overlap_weight),
    .groups = "drop"
  ) |>
  mutate(gap = rate_yes - rate_no)

# The overlap-weighted gap is the coefficient from a linear regression of
# endorsement on churchgoer answer with a separate intercept for each date.
# Compute its sandwich variance by adding scores within each respondent
# before squaring, so all of a person's dates form a single cluster.
respondent_scores <- analysis_rows |>
  inner_join(
    select(date_overlap, signifier, observation_date, group_fraction, overall_rate),
    by = c("signifier", "observation_date"),
    relationship = "many-to-one"
  ) |>
  inner_join(select(effects, signifier, gap), by = "signifier", relationship = "many-to-one") |>
  mutate(
    centered_group = churchgoer - group_fraction,
    residual = endorsed - overall_rate - gap * centered_group
  ) |>
  group_by(signifier, hashed_respondent_id) |>
  summarise(score = sum(centered_group * residual), .groups = "drop") |>
  group_by(signifier) |>
  summarise(clusters = n(), score_sum_squares = sum(score^2), .groups = "drop")

# Bonferroni simultaneous intervals cover the whole screened family. A
# degenerate sandwich estimate receives the full logically possible range.
family_size <- nrow(effects)
stopifnot(family_size >= rank_count)
ranked <- effects |>
  inner_join(eligible, by = "signifier", relationship = "one-to-one") |>
  inner_join(respondent_scores, by = "signifier", relationship = "one-to-one") |>
  mutate(
    answers = answers_yes + answers_no,
    correction = (clusters / (clusters - 1)) * ((answers - 1) / (answers - dates - 1)),
    standard_error = sqrt(correction * score_sum_squares) / weight_sum,
    critical_value = qt(1 - (1 - confidence_level) / (2 * family_size), df = clusters - 1),
    margin = if_else(standard_error > sqrt(.Machine$double.eps),
                     critical_value * standard_error, Inf),
    lower = pmax(-1, gap - margin),
    upper = pmin(1, gap + margin)
  ) |>
  arrange(desc(abs(gap)), signifier, .locale = "C") |>
  mutate(rank = row_number())

top <- slice_head(ranked, n = rank_count)
stopifnot(all(is.finite(top$lower)), all(is.finite(top$upper)))
stopifnot(!any(str_detect(top$signifier, "[[:cntrl:]@<>]|[[:xdigit:]]{12}")))

snapshot_counts <- responses |>
  summarise(
    answers = n(),
    respondent_days = n_distinct(hashed_respondent_id, observation_date),
    people = n_distinct(hashed_respondent_id),
    signifiers = n_distinct(signifier),
    dates = n_distinct(observation_date),
    first_date = min(observation_date),
    last_date = max(observation_date)
  )
churchgoer_counts <- churchgoer_days |>
  summarise(
    answers = n(),
    people = n_distinct(hashed_respondent_id),
    dates = n_distinct(observation_date),
    yes_answers = sum(churchgoer),
    no_answers = n() - yes_answers,
    yes_people = n_distinct(hashed_respondent_id[churchgoer == 1L]),
    no_people = n_distinct(hashed_respondent_id[churchgoer == 0L])
  )
analytic_counts <- analysis_rows |>
  summarise(
    answers = n(),
    respondent_days = n_distinct(hashed_respondent_id, observation_date),
    people = n_distinct(hashed_respondent_id)
  )

result_lines <- c(
  "Churchgoer Yes versus No: same-day co-endorsement",
  sprintf("Snapshot coverage: %s through %s (%d dates)",
          snapshot_counts$first_date, snapshot_counts$last_date, snapshot_counts$dates),
  sprintf("Snapshot: %d response observations; %d respondent-days; %d unique respondents; %d signifiers",
          snapshot_counts$answers, snapshot_counts$respondent_days, snapshot_counts$people,
          snapshot_counts$signifiers),
  sprintf("Churchgoer: %d response observations and respondent-days; %d unique respondents; %d dates",
          churchgoer_counts$answers, churchgoer_counts$people, churchgoer_counts$dates),
  sprintf("Churchgoer Yes: %d respondent-days; %d unique respondents",
          churchgoer_counts$yes_answers, churchgoer_counts$yes_people),
  sprintf("Churchgoer No: %d respondent-days; %d unique respondents",
          churchgoer_counts$no_answers, churchgoer_counts$no_people),
  sprintf("Minimum support per churchgoer group per signifier: %d response observations and %d unique respondents",
          minimum_answers, minimum_people),
  sprintf("Eligible signifiers compared: %d of %d other signifiers",
          family_size, snapshot_counts$signifiers - 1L),
  sprintf("Eligible comparisons: %d other-signifier response observations; %d respondent-days; %d unique respondents",
          analytic_counts$answers, analytic_counts$respondent_days, analytic_counts$people),
  sprintf("Top %d: %d positive gaps; %d negative gaps",
          rank_count, sum(top$gap > 0), sum(top$gap < 0)),
  sprintf("Bonferroni simultaneous %.0f%% intervals exclude zero: %d of %d displayed; %d of %d eligible",
          100 * confidence_level, sum(top$lower > 0 | top$upper < 0), rank_count,
          sum(ranked$lower > 0 | ranked$upper < 0), family_size),
  "Rates use the same date weights for both groups. Gap = Yes-group rate minus No-group rate.",
  "Answers in each group are also that signifier's respondent-day count in the group.",
  "",
  paste("rank", "signifier", "yes_rate_pct", "no_rate_pct", "gap_pp", "simultaneous_lower_pp",
        "simultaneous_upper_pp", "yes_group_answers", "no_group_answers", "yes_group_people",
        "no_group_people", "people_total", "dates", sep = "\t"),
  with(top, sprintf("%d\t%s\t%.1f\t%.1f\t%+.1f\t%+.1f\t%+.1f\t%d\t%d\t%d\t%d\t%d\t%d",
                    rank, signifier, 100 * rate_yes, 100 * rate_no, 100 * gap,
                    100 * lower, 100 * upper, answers_yes, answers_no, people_yes, people_no,
                    clusters, dates))
)

plot_data <- top |>
  mutate(
    signifier = factor(signifier, levels = rev(signifier)),
    direction = if_else(gap > 0, "Churchgoer Yes", "Churchgoer No")
  )

figure <- ggplot(plot_data, aes(y = signifier)) +
  geom_vline(xintercept = 0, linewidth = 0.65, colour = "#6B7880") +
  geom_segment(aes(x = 100 * lower, xend = 100 * upper, yend = signifier, colour = direction),
               linewidth = 0.75, alpha = 0.8) +
  geom_point(aes(x = 100 * gap, colour = direction), size = 2.8) +
  scale_colour_manual(values = c("Churchgoer Yes" = "#12596C", "Churchgoer No" = "#9D4928"),
                      guide = "none") +
  scale_y_discrete(labels = function(labels) {
    if_else(labels == "\U0001F64F", "folded hands emoji", labels)
  }) +
  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 5),
    labels = function(x) ifelse(x > 0, paste0("+", x), as.character(x)),
    expand = expansion(mult = c(0.05, 0.06))
  ) +
  labs(
    title = "What goes with ‘churchgoer’?",
    subtitle = sprintf("The %d largest Yes-rate gaps between churchgoer groups,\ncomparing responses from the same survey dates.", rank_count),
    x = "Yes-rate gap (percentage points)",
    y = NULL,
    caption = sprintf("Left of zero, Yes rates are higher in the churchgoer No group.\nRight of zero, they are higher in the churchgoer Yes group.\nLines show simultaneous %.0f%% confidence intervals.", 100 * confidence_level)
  ) +
  theme_minimal(base_size = 15) +
  theme(
    text = element_text(colour = "#202F36"),
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.title = element_text(size = 23, face = "bold", margin = margin(b = 8)),
    plot.subtitle = element_text(size = 13.5, lineheight = 1.1, margin = margin(b = 12)),
    axis.text.y = element_text(size = 14, colour = "#202F36"),
    axis.text.x = element_text(size = 12, colour = "#465762"),
    axis.title.x = element_text(size = 14, margin = margin(t = 8)),
    panel.grid.major.x = element_line(colour = "#DCE5E8", linewidth = 0.4),
    panel.grid.major.y = element_line(colour = "#E9EFF1", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    plot.caption = element_text(size = 11.5, hjust = 0, lineheight = 1.1, margin = margin(t = 13)),
    plot.margin = margin(t = 18, r = 22, b = 17, l = 18)
  )

ggsave("visualization.png", figure, width = 7.4, height = 9.5, units = "in", dpi = 220, bg = "white")
writeLines(enc2utf8(result_lines), "results.txt", useBytes = TRUE)
