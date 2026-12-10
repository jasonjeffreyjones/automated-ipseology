library(tidyverse)

election_day <- as.Date("2026-11-03")
window_days <- 35L
items <- c("happy", "sad", "trusting", "anxious")
periods <- c("Before", "After")
confidence_level <- 0.95

responses <- read_csv(
  Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz"),
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character()
  ),
  num_threads = 1,
  progress = FALSE
)
stop_for_problems(responses)

calendar <- tibble(
  observation_date = c(
    seq(election_day - window_days, election_day - 1L, by = "day"),
    seq(election_day + 1L, election_day + window_days, by = "day")
  ),
  period = rep(periods, each = window_days)
) %>%
  mutate(weekday = as.POSIXlt(observation_date, tz = "UTC")$wday)

coverage <- calendar %>%
  mutate(observed = observation_date %in% responses$observation_date) %>%
  group_by(period) %>%
  summarise(
    start = min(observation_date),
    end = max(observation_date),
    observed_dates = sum(observed),
    missing_dates = paste(observation_date[!observed], collapse = ", "),
    .groups = "drop"
  ) %>%
  arrange(match(period, periods))

window_responses <- responses %>%
  filter(signifier %in% c("Republican", items)) %>%
  inner_join(calendar, by = "observation_date")

republican_answers <- window_responses %>%
  filter(signifier == "Republican")

republican_days <- republican_answers %>%
  filter(endorsed == 1L) %>%
  select(hashed_respondent_id, observation_date)

# Require a Yes to Republican on the same survey date as the completed item.
item_answers <- window_responses %>%
  filter(signifier %in% items) %>%
  semi_join(republican_days, by = c("hashed_respondent_id", "observation_date"))

sample_size <- function(answers) {
  c(
    responses = nrow(answers),
    respondent_days = nrow(distinct(answers, hashed_respondent_id, observation_date)),
    respondents = n_distinct(answers$hashed_respondent_id)
  )
}

count_in_both_periods <- function(answers) {
  answers %>%
    distinct(hashed_respondent_id, period) %>%
    count(hashed_respondent_id, name = "periods_answered") %>%
    filter(periods_answered == length(periods)) %>%
    nrow()
}

cluster_variance <- function(scores, ...) {
  totals <- scores %>%
    group_by(...) %>%
    summarise(cluster_score = sum(score), .groups = "drop")
  clusters <- nrow(totals)
  clusters / (clusters - 1L) * sum(totals$cluster_score^2)
}

estimate_change <- function(answers, equal_weekdays = FALSE) {
  # For the primary estimate, each period has one stratum. The sensitivity
  # check gives each weekday equal weight within each period.
  answers <- answers %>%
    mutate(stratum = if (equal_weekdays) weekday else 0L)

  strata <- answers %>%
    group_by(period, stratum) %>%
    summarise(n_answers = n(), rate = mean(endorsed), .groups = "drop") %>%
    group_by(period) %>%
    mutate(weight = 1 / n()) %>%
    ungroup()

  expected_strata <- if (equal_weekdays) 7L else 1L
  stopifnot(nrow(strata) == length(periods) * expected_strata)

  rates <- strata %>%
    group_by(period) %>%
    summarise(rate = sum(weight * rate), .groups = "drop")
  before <- rates$rate[rates$period == "Before"]
  after <- rates$rate[rates$period == "After"]
  change <- after - before

  # Each score is the answer's contribution to the linearized after-minus-
  # before contrast. Clustering allows dependence by respondent and date;
  # subtract their intersection because it is included in both components.
  scores <- answers %>%
    left_join(strata, by = c("period", "stratum")) %>%
    mutate(
      direction = if_else(period == "After", 1, -1),
      score = direction * weight * (endorsed - rate) / n_answers
    )
  person_variance <- cluster_variance(scores, hashed_respondent_id)
  date_variance <- cluster_variance(scores, observation_date)
  intersection_variance <- cluster_variance(scores, hashed_respondent_id, observation_date)
  variance <- person_variance + date_variance - intersection_variance
  variance_method <- "respondent + date - respondent-day"
  if (variance <= 0) {
    variance <- person_variance + date_variance
    variance_method <- "respondent + date (nonpositive two-way estimate)"
  }
  stopifnot(is.finite(variance), variance > 0)

  date_counts <- answers %>%
    distinct(period, observation_date) %>%
    count(period)
  df <- min(date_counts$n) - 1L
  se <- sqrt(variance)
  cutoff <- qt(1 - (1 - confidence_level) / (2 * length(items)), df)
  p_value <- 2 * pt(abs(change / se), df, lower.tail = FALSE)

  tibble(
    before = before,
    after = after,
    change = change,
    lower = change - cutoff * se,
    upper = change + cutoff * se,
    se = se,
    df = df,
    adjusted_p = min(1, p_value * length(items)),
    variance_method = variance_method
  )
}

by_item <- map(items, function(item) filter(item_answers, signifier == item)) %>%
  set_names(items)

comparisons <- imap(by_item, function(answers, item) {
  estimate_change(answers) %>%
    mutate(signifier = item)
}) %>%
  list_rbind()

weekday_comparisons <- imap(by_item, function(answers, item) {
  estimate_change(answers, equal_weekdays = TRUE) %>%
    mutate(signifier = item)
}) %>%
  list_rbind()

sample_line <- function(label, answers) {
  size <- sample_size(answers)
  sprintf(
    "%s: %d response observations, %d respondent-days, %d unique respondents",
    label, size[["responses"]], size[["respondent_days"]], size[["respondents"]]
  )
}

period_line <- function(label, answers) {
  period_answers <- filter(answers, period == label)
  paste0(
    sample_line(label, period_answers),
    sprintf(
      "; %d Yes, %d No, %d observed dates",
      sum(period_answers$endorsed == 1L), sum(period_answers$endorsed == 0L),
      n_distinct(period_answers$observation_date)
    )
  )
}

comparison_line <- function(estimates) {
  with(estimates, sprintf(
    paste0(
      "%s: before %.1f%%; after %.1f%%; change %+.1f percentage points ",
      "(simultaneous %.0f%% CI [%+.1f, %+.1f]); SE %.3f points; df %d; ",
      "Bonferroni-adjusted p %.4f; variance: %s"
    ),
    signifier, 100 * before, 100 * after, 100 * change, 100 * confidence_level,
    100 * lower, 100 * upper, 100 * se, df, adjusted_p, variance_method
  ))
}

coverage_lines <- pmap_chr(coverage, function(period, start, end, observed_dates,
                                                missing_dates) {
  sprintf(
    "%s: %s through %s; %d of %d survey dates observed; missing dates: %s",
    period, start, end, observed_dates, window_days,
    if (missing_dates == "") "none" else missing_dates
  )
})

item_sample_lines <- imap(by_item, function(answers, item) {
  c(
    sample_line(item, answers),
    map_chr(periods, period_line, answers = answers),
    sprintf("Unique respondents in both periods: %d", count_in_both_periods(answers))
  )
})

writeLines(c(
  "Ipseity Daily | November 2026 election comparison",
  sprintf("Snapshot: %d response observations through %s", nrow(responses),
          max(responses$observation_date)),
  sprintf("Election Day excluded: %s", election_day),
  sprintf("Calendar window length on each side: %d days (%d weeks)",
          window_days, window_days %/% 7L),
  coverage_lines,
  "",
  "Republican item alone",
  map_chr(periods, period_line, answers = republican_answers),
  "",
  sprintf("Matched answers across the %d target signifiers", length(items)),
  sample_line("Both periods combined", item_answers),
  map_chr(periods, function(period_name) {
    sample_line(period_name, filter(item_answers, period == period_name))
  }),
  sprintf("Unique respondents in both periods: %d", count_in_both_periods(item_answers)),
  "",
  "Samples by signifier",
  unlist(item_sample_lines, use.names = FALSE),
  "",
  "Primary comparison | each completed answer gets equal weight",
  comparison_line(comparisons),
  "",
  "Sensitivity comparison | each weekday gets equal weight within its period",
  comparison_line(weekday_comparisons)
), "results.txt")

plot_data <- comparisons %>%
  mutate(signifier = factor(signifier, levels = rev(items), labels = str_to_title(rev(items))))

chart <- ggplot(plot_data, aes(y = signifier)) +
  geom_vline(xintercept = 0, colour = "#586775", linetype = "dashed", linewidth = 0.6) +
  geom_errorbar(
    aes(xmin = 100 * lower, xmax = 100 * upper),
    orientation = "y", width = 0.13, linewidth = 0.85, colour = "#12657D"
  ) +
  geom_point(aes(x = 100 * change), size = 3.9, colour = "#12657D") +
  scale_x_continuous(
    breaks = scales::breaks_width(10),
    labels = function(x) ifelse(x > 0, paste0("+", x), as.character(x)),
    expand = expansion(mult = 0.09)
  ) +
  scale_y_discrete(expand = expansion(add = 0.52)) +
  labs(
    title = "After the November election",
    subtitle = "Change in Yes rates among people who\nsaid Yes to Republican that day",
    x = "After minus before (percentage points)",
    y = NULL,
    caption = "Bars show 95% confidence intervals\nadjusted for all four comparisons."
  ) +
  theme_minimal(base_size = 16) +
  theme(
    text = element_text(colour = "#172B3A"),
    plot.title = element_text(size = 21, face = "bold", margin = margin(b = 6)),
    plot.subtitle = element_text(size = 14, colour = "#405463", margin = margin(b = 15)),
    plot.caption = element_text(size = 12, colour = "#405463", hjust = 0,
                                margin = margin(t = 12)),
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.margin = margin(16, 19, 14, 17),
    axis.text = element_text(size = 14, colour = "#172B3A"),
    axis.text.y = element_text(face = "bold", margin = margin(r = 9)),
    axis.title.x = element_text(size = 13, margin = margin(t = 9)),
    panel.grid.major = element_line(colour = "#DCE4E9", linewidth = 0.4),
    panel.grid.minor = element_blank()
  )

ggsave("visualization.png", chart, width = 6.3, height = 5.4, dpi = 180, bg = "white")
