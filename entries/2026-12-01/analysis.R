#!/usr/bin/env Rscript

library(tidyverse)

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
responses <- read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character()
  ),
  progress = FALSE
)
stopifnot(
  nrow(problems(responses)) == 0L,
  !anyNA(responses),
  all(responses$endorsed %in% c(0L, 1L))
)

signifiers <- c(
  "Cleveland Browns fan" = "browns",
  "Buffalo Bills fan" = "bills",
  "happy" = "happy"
)
team_names <- c(browns = "Cleveland Browns", bills = "Buffalo Bills")
selected <- responses |>
  filter(signifier %in% names(signifiers)) |>
  mutate(signifier = unname(signifiers[signifier]))
stopifnot(
  setequal(selected$signifier, unname(signifiers)),
  anyDuplicated(select(selected, hashed_respondent_id, observation_date, signifier)) == 0L
)

# Match answers on the same respondent-day. A missing team or happy response
# provides no evidence about the answer to that item.
matched <- selected |>
  pivot_wider(names_from = signifier, values_from = endorsed) |>
  filter(!is.na(happy)) |>
  pivot_longer(all_of(names(team_names)), names_to = "team", values_to = "fan") |>
  filter(!is.na(fan))

# A respondent-day can contribute to both groups if both team answers were Yes.
fan_days <- matched |>
  filter(fan == 1L)

group_rates <- fan_days |>
  group_by(team) |>
  summarize(
    happy_answers = n(),
    respondents = n_distinct(hashed_respondent_id),
    happy_yes = sum(happy),
    share = happy_yes / happy_answers,
    .groups = "drop"
  )
stopifnot(
  setequal(group_rates$team, names(team_names)),
  all(group_rates$happy_answers >= 50L),
  all(group_rates$respondents >= 20L)
)
group_rates <- group_rates |>
  left_join(count(matched, team, name = "paired_days"), by = "team") |>
  arrange(match(team, names(team_names)))

# Keep each respondent's dates and both team memberships together when drawing
# a bootstrap sample. Sum the sampled counts to preserve day weighting.
participant_totals <- fan_days |>
  group_by(hashed_respondent_id, team) |>
  summarize(answers = n(), yes = sum(happy), .groups = "drop") |>
  pivot_wider(names_from = team, values_from = c(answers, yes), values_fill = 0L) |>
  arrange(hashed_respondent_id, .locale = "C") |>
  select(answers_browns, answers_bills, yes_browns, yes_bills) |>
  as.matrix()

bootstrap_replicates <- 10000L
confidence_level <- 0.95
set.seed(20261201, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
bootstrap <- replicate(bootstrap_replicates, {
  sampled <- sample.int(nrow(participant_totals), replace = TRUE)
  counts <- colSums(participant_totals[sampled, , drop = FALSE])
  browns <- counts[["yes_browns"]] / counts[["answers_browns"]]
  bills <- counts[["yes_bills"]] / counts[["answers_bills"]]
  c(browns = browns, bills = bills, difference = bills - browns)
})
stopifnot(all(is.finite(bootstrap)))

tail_probability <- (1 - confidence_level) / 2
intervals <- apply(bootstrap, 1, quantile,
  probs = c(tail_probability, 1 - tail_probability), names = FALSE, type = 7
)
group_rates <- group_rates |>
  mutate(
    lower = intervals[1, team],
    upper = intervals[2, team]
  )
difference <- diff(group_rates$share)

format_count <- function(value) {
  formatC(value, format = "d", big.mark = ",")
}

percent <- scales::label_percent(accuracy = 0.1, decimal.mark = ".", big.mark = ",")
confidence_label <- scales::label_percent(accuracy = 1)(confidence_level)

results <- c(
  "Same-day happiness reports by self-identified football fandom",
  sprintf("Snapshot has %s response observations from %s through %s.",
    format_count(nrow(responses)), min(responses$observation_date), max(responses$observation_date)
  ),
  sprintf("The snapshot contains %s answered happy items.",
    format_count(sum(selected$signifier == "happy"))
  ),
  sprintf("Percentile intervals use %s bootstrap samples of whole respondents.",
    format_count(bootstrap_replicates)
  ),
  "",
  sprintf("%s fan and happy items were both answered on %s respondent-days.",
    unname(team_names[group_rates$team]), format_count(group_rates$paired_days)
  ),
  sprintf("%s fans gave %s happy Yes answers among %s happy answers on %s respondent-days from %s unique respondents.",
    unname(team_names[group_rates$team]), format_count(group_rates$happy_yes),
    format_count(group_rates$happy_answers), format_count(group_rates$happy_answers),
    format_count(group_rates$respondents)
  ),
  sprintf("%s fans said Yes to happy on %s of days (%s interval %s to %s).",
    unname(team_names[group_rates$team]), percent(group_rates$share),
    confidence_label, percent(group_rates$lower), percent(group_rates$upper)
  ),
  "",
  sprintf("Buffalo Bills minus Cleveland Browns was %+.1f percentage points (%s interval %+.1f to %+.1f percentage points).",
    100 * difference, confidence_label, 100 * intervals[1, "difference"],
    100 * intervals[2, "difference"]
  )
)
writeLines(results, "results.txt", useBytes = TRUE)

figure_data <- group_rates |>
  mutate(team_label = factor(
    paste(unname(team_names[team]), "fans"),
    levels = paste(unname(team_names), "fans")
  ))

figure <- ggplot(figure_data, aes(y = team_label, x = share)) +
  geom_linerange(aes(xmin = lower, xmax = upper), orientation = "y",
    linewidth = 1.2, colour = "#31607B"
  ) +
  geom_point(size = 3.8, colour = "#12374D") +
  geom_text(aes(label = percent(share)), nudge_y = 0.23, size = 4.2, colour = "#12374D") +
  scale_x_continuous(
    breaks = seq(0, 1, by = 0.25), labels = scales::label_percent(),
    limits = c(0, 1), expand = expansion(mult = c(0.02, 0.05))
  ) +
  scale_y_discrete(expand = expansion(add = 0.65)) +
  labs(
    title = "How often did ‘happy’ describe fans?",
    subtitle = "Team fandom and happiness were reported on the same day.",
    x = "Share of days fans answered Yes to ‘happy’",
    y = NULL,
    caption = paste("Dots show observed shares. Lines show", confidence_label, "intervals.")
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.title = element_text(colour = "#152B38", face = "bold", margin = margin(b = 8)),
    plot.subtitle = element_text(colour = "#364B58", size = 12, margin = margin(b = 13)),
    plot.caption = element_text(colour = "#364B58", hjust = 0, size = 11, margin = margin(t = 13)),
    plot.margin = margin(16, 16, 14, 16),
    axis.text = element_text(colour = "#243B4A"),
    axis.title.x = element_text(colour = "#243B4A", size = 12, margin = margin(t = 8)),
    panel.grid.major.x = element_line(colour = "#DBE4E8", linewidth = 0.45),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave("visualization.png", figure, width = 6.6, height = 3.6, dpi = 200, bg = "white")
