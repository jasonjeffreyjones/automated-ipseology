#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(tidyverse))

invisible(Sys.setlocale("LC_NUMERIC", "C"))

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
diet_labels <- c("gluten-free", "keto", "paleo", "vegan", "vegetarian")
minimum_days <- 50L
minimum_people <- 20L
confidence_level <- 0.95

answers <- read_csv(
  data_path,
  col_select = c(endorsed, signifier, observation_date, hashed_respondent_id),
  col_types = cols(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character()
  ),
  progress = FALSE
)

stopifnot(
  nrow(problems(answers)) == 0L,
  !anyNA(answers),
  all(answers$endorsed %in% c(0L, 1L)),
  all(diet_labels %in% answers$signifier),
  anyDuplicated(select(answers, -endorsed)) == 0L
)

sample_sizes <- function(data) {
  summarise(
    data,
    responses = n(),
    respondent_days = n_distinct(hashed_respondent_id, observation_date),
    respondents = n_distinct(hashed_respondent_id)
  )
}

diet_answers <- filter(answers, signifier %in% diet_labels)
daily_answers <- diet_answers |>
  pivot_wider(names_from = signifier, values_from = endorsed)

estimate_pair <- function(first_label, second_label) {
  joint_days <- daily_answers |>
    transmute(
      hashed_respondent_id, observation_date,
      first_yes = .data[[first_label]], second_yes = .data[[second_label]]
    ) |>
    drop_na(first_yes, second_yes)

  # Use the earliest jointly answered day per person for this pair. This gives
  # each person one observation and keeps the two answers from the same survey.
  joint_people <- joint_days |>
    group_by(hashed_respondent_id) |>
    slice_min(observation_date, n = 1L, with_ties = FALSE) |>
    ungroup()

  pair <- tibble(
    first_label, second_label,
    paired_days = nrow(joint_days),
    respondents = nrow(joint_people),
    eligible = paired_days >= minimum_days & respondents >= minimum_people
  )
  if (!pair$eligible) {
    return(pair)
  }

  both_yes <- sum(joint_people$first_yes == 1L & joint_people$second_yes == 1L)
  first_rate <- mean(joint_people$first_yes)
  second_rate <- mean(joint_people$second_yes)
  interval <- binom.test(both_yes, pair$respondents, conf.level = confidence_level)$conf.int
  answer_table <- with(joint_people, table(
    factor(first_yes, levels = 0:1),
    factor(second_yes, levels = 0:1)
  ))
  # An association test requires both Yes and No answers for each item.
  p_value <- NA_real_
  if (all(rowSums(answer_table) > 0L) && all(colSums(answer_table) > 0L)) {
    p_value <- fisher.test(answer_table)$p.value
  }

  mutate(
    pair,
    observed = both_yes / respondents,
    lower = interval[1],
    upper = interval[2],
    first_rate = first_rate,
    second_rate = second_rate,
    independent = first_rate * second_rate,
    p_value = p_value
  )
}

label_pairs <- combn(diet_labels, 2L)
pairs <- map2(label_pairs[1, ], label_pairs[2, ], estimate_pair) |>
  list_rbind()
estimates <- pairs |>
  filter(eligible) |>
  mutate(p_holm = p.adjust(p_value, method = "holm", n = sum(!is.na(p_value))))

format_count <- function(x) formatC(x, format = "d", big.mark = ",")
format_percent <- function(x) sprintf("%.1f%%", 100 * x)
format_p <- function(x) formatC(x, digits = 3L, format = "g", flag = "#")

describe_sample <- function(label, data) {
  sizes <- sample_sizes(data)
  sprintf(
    "%s: %s response observations, %s respondent-days, %s unique respondents",
    label, format_count(sizes$responses), format_count(sizes$respondent_days),
    format_count(sizes$respondents)
  )
}

availability_lines <- pairs |>
  transmute(line = sprintf(
    "%s + %s: %s response observations, %s paired days, %s respondents%s",
    first_label, second_label, format_count(2L * paired_days),
    format_count(paired_days), format_count(respondents),
    if_else(eligible, "", " (below threshold)")
  )) |>
  pull(line)

estimate_lines <- estimates |>
  transmute(line = sprintf(
    paste0(
      "%s + %s: n=%s respondents; both Yes %s (%d%% CI %s to %s); ",
      "same-sample Yes rates %s and %s; expected under independence %s; %s"
    ),
    first_label, second_label, format_count(respondents), format_percent(observed),
    as.integer(100 * confidence_level), format_percent(lower), format_percent(upper),
    format_percent(first_rate), format_percent(second_rate), format_percent(independent),
    if_else(
      is.na(p_value), "association test unavailable (an item had no variation)",
      sprintf("Fisher p=%s, Holm-adjusted p=%s", format_p(p_value), format_p(p_holm))
    )
  )) |>
  pull(line)

write_lines(c(
  "Co-endorsement of diet signifiers",
  sprintf("Snapshot dates: %s through %s", min(answers$observation_date), max(answers$observation_date)),
  describe_sample("Full snapshot", answers),
  describe_sample("Selected diet items", diet_answers),
  sprintf("%d selected signifiers: %s", length(diet_labels), paste(diet_labels, collapse = ", ")),
  sprintf("%d possible pairs; %d estimated; %d below threshold", nrow(pairs), nrow(estimates), sum(!pairs$eligible)),
  sprintf("Pair eligibility: at least %d paired respondent-days and %d respondents", minimum_days, minimum_people),
  "",
  "Pair availability across all dates (two answers per paired day):",
  availability_lines,
  "",
  "Estimates using one jointly answered day per respondent per pair (the earliest):",
  sprintf(
    "Joint probabilities use exact binomial intervals. Fisher tests are two-sided and adjusted across the %d testable pairs.",
    sum(!is.na(estimates$p_value))
  ),
  estimate_lines
), "results.txt")

plot_data <- estimates |>
  arrange(first_label, second_label) |>
  mutate(
    pair_label = paste(first_label, second_label, sep = " + "),
    pair_label = factor(pair_label, levels = rev(pair_label))
  )
plot_markers <- plot_data |>
  pivot_longer(c(observed, independent), names_to = "estimate", values_to = "probability")

figure <- ggplot(plot_markers, aes(probability, pair_label)) +
  geom_segment(
    data = plot_data,
    aes(x = lower, xend = upper, y = pair_label, yend = pair_label),
    inherit.aes = FALSE, colour = "#31596B", linewidth = 0.8
  ) +
  geom_point(
    data = filter(plot_markers, estimate == "observed"),
    aes(shape = estimate, colour = estimate), size = 3.2, stroke = 1
  ) +
  geom_point(
    data = filter(plot_markers, estimate == "independent"),
    aes(shape = estimate, colour = estimate), size = 3.2, stroke = 1,
    position = position_nudge(y = 0.22)
  ) +
  scale_shape_manual(
    values = c(observed = 16, independent = 5),
    breaks = c("observed", "independent"),
    labels = c("Observed", "Expected under independence")
  ) +
  scale_colour_manual(values = c(observed = "#254C60", independent = "#A34721"), guide = "none") +
  guides(shape = guide_legend(override.aes = list(colour = c("#254C60", "#A34721")))) +
  scale_x_continuous(labels = scales::label_percent(), expand = expansion(mult = c(0.04, 0.06))) +
  labs(
    title = "Which diet labels go together?",
    subtitle = "Respondents who answered both items on the same day",
    x = "Share who answered Yes to both", y = NULL, shape = NULL,
    caption = sprintf(
      "Lines show %d%% confidence intervals.\n%d pairs had too few joint answers to plot.",
      as.integer(100 * confidence_level), sum(!pairs$eligible)
    )
  ) +
  theme_minimal(base_size = 14, base_family = "sans") +
  theme(
    text = element_text(colour = "#172C34"),
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.title = element_text(size = 22, face = "bold", margin = margin(b = 6)),
    plot.subtitle = element_text(size = 13, margin = margin(b = 10)),
    plot.caption = element_text(hjust = 0, size = 11, colour = "#43545A", lineheight = 1.12),
    axis.text = element_text(colour = "#273A42"),
    axis.title.x = element_text(margin = margin(t = 8)),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(colour = "#DEE6E7", linewidth = 0.4),
    panel.grid.major.y = element_line(colour = "#EEF2F3", linewidth = 0.4),
    legend.position = "top",
    legend.justification = "left",
    legend.text = element_text(size = 11),
    plot.margin = margin(20, 20, 18, 20)
  )

ggsave(
  "visualization.png", plot = figure, device = "png",
  width = 7.5, height = 5.25, units = "in", dpi = 200, bg = "white"
)
