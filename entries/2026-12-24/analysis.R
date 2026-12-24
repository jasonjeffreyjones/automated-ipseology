suppressPackageStartupMessages(library(tidyverse))

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
responses <- read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(),
    hashed_respondent_id = col_character(),
    age = col_double()
  ),
  progress = FALSE
)
stopifnot(nrow(problems(responses)) == 0L)

signifiers <- c("student", "homeowner")
answered <- responses |> filter(signifier %in% signifiers)
yes_answers <- answered |> filter(endorsed == 1L)
aged_yes <- yes_answers |> filter(!is.na(age))

count_units <- function(data) {
  tibble(
    observations = nrow(data),
    respondent_days = n_distinct(data$hashed_respondent_id, data$observation_date),
    respondents = n_distinct(data$hashed_respondent_id)
  )
}

# Use the first age recorded at a Yes answer within each respondent and signifier.
first_ages <- aged_yes |>
  arrange(observation_date) |>
  distinct(hashed_respondent_id, signifier, .keep_all = TRUE)

# Keep both ages on the same row when a respondent belongs to both groups.
respondent_ages <- first_ages |>
  select(hashed_respondent_id, signifier, age) |>
  pivot_wider(names_from = signifier, values_from = age) |>
  arrange(hashed_respondent_id)
overlap <- sum(!is.na(respondent_ages$student) & !is.na(respondent_ages$homeowner))

age_summary <- first_ages |>
  group_by(signifier) |>
  summarize(
    respondents = n(),
    mean = mean(age),
    sd = sd(age),
    median = median(age),
    q1 = quantile(age, 0.25),
    q3 = quantile(age, 0.75),
    .groups = "drop"
  )

age_grid <- sort(unique(first_ages$age))
student_index <- match(respondent_ages$student, age_grid, nomatch = 0L)
homeowner_index <- match(respondent_ages$homeowner, age_grid, nomatch = 0L)

compare_ages <- function(student_indices, homeowner_indices) {
  # tabulate() ignores zeros, which represent respondents absent from a group.
  student_counts <- tabulate(student_indices, nbins = length(age_grid))
  homeowner_counts <- tabulate(homeowner_indices, nbins = length(age_grid))
  student_share <- student_counts / sum(student_counts)
  homeowner_share <- homeowner_counts / sum(homeowner_counts)
  student_cdf <- cumsum(student_share)
  homeowner_cdf <- cumsum(homeowner_share)

  list(
    mean_difference = sum(age_grid * (homeowner_share - student_share)),
    # The homeowner is older than a random student, with half credit for ties.
    rank_probability = sum(homeowner_share * (student_cdf - student_share / 2)),
    cdf_difference = student_cdf - homeowner_cdf,
    student_cdf = student_cdf,
    homeowner_cdf = homeowner_cdf
  )
}

observed <- compare_ages(student_index, homeowner_index)
gap_index <- which.max(abs(observed$cdf_difference))
observed_gap <- abs(observed$cdf_difference[gap_index])

# Resample respondents from the union of the two groups. Center the bootstrap
# differences at the observed values to estimate the null variation for each test.
set.seed(20261224, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
replicates <- 9999L
respondents <- nrow(respondent_ages)
bootstrap_errors <- replicate(replicates, {
  sampled <- sample.int(respondents, size = respondents, replace = TRUE)
  estimate <- compare_ages(student_index[sampled], homeowner_index[sampled])
  c(
    mean = estimate$mean_difference - observed$mean_difference,
    rank = estimate$rank_probability - observed$rank_probability,
    gap = max(abs(estimate$cdf_difference - observed$cdf_difference))
  )
})

confidence <- 0.95
tail_probability <- (1 - confidence) / 2
basic_interval <- function(estimate, errors) {
  estimate - quantile(errors, c(1 - tail_probability, tail_probability), names = FALSE)
}

mean_ci <- basic_interval(observed$mean_difference, bootstrap_errors["mean", ])
rank_ci <- basic_interval(observed$rank_probability, bootstrap_errors["rank", ])
gap_radius <- quantile(bootstrap_errors["gap", ], confidence, names = FALSE)
# A simultaneous band for the CDF difference also bounds its maximum absolute gap.
gap_ci <- c(max(0, observed_gap - gap_radius), min(1, observed_gap + gap_radius))

null_thresholds <- c(
  mean = abs(observed$mean_difference),
  rank = abs(observed$rank_probability - 0.5),
  gap = observed_gap
)
exceedances <- rowSums(sweep(abs(bootstrap_errors), 1L, null_thresholds, FUN = ">="))
p_values <- (exceedances + 1) / (replicates + 1)
adjusted <- p.adjust(p_values, method = "holm")

format_count <- function(x) {
  format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
}

coverage_line <- function(label, data) {
  units <- count_units(data)
  sprintf(
    "%s: %s response observations; %s respondent-days; %s unique respondents.",
    label, format_count(units$observations), format_count(units$respondent_days),
    format_count(units$respondents)
  )
}

group_lines <- vapply(signifiers, function(item) {
  all_item <- answered |> filter(signifier == item)
  yes_item <- yes_answers |> filter(signifier == item)
  aged_item <- aged_yes |> filter(signifier == item)
  retained_item <- first_ages |> filter(signifier == item)
  summary <- age_summary |> filter(signifier == item)
  label <- str_to_sentence(item)
  paste(
    coverage_line(paste(label, "all answered"), all_item),
    coverage_line(paste(label, "Yes"), yes_item),
    coverage_line(paste(label, "Yes with age"), aged_item),
    coverage_line(paste(label, "retained age observations"), retained_item),
    sprintf("%s Yes answers missing age: %s.", label, format_count(nrow(yes_item) - nrow(aged_item))),
    sprintf(
      "%s age in years (n = %s): mean %.1f; SD %.1f; median %g; Q1 %g; Q3 %g.",
      label, format_count(summary$respondents), summary$mean, summary$sd,
      summary$median, summary$q1, summary$q3
    ),
    sep = "\n"
  )
}, character(1))

results <- c(
  "Source: Ipseity Daily, CC BY 4.0.",
  sprintf(
    "Snapshot: %s response observations from %s through %s.",
    format_count(nrow(responses)), min(responses$observation_date), max(responses$observation_date)
  ),
  "Unit: first Yes with a recorded age per respondent per signifier.",
  "",
  group_lines,
  "",
  coverage_line("Either signifier, Yes with age", aged_yes),
  coverage_line("Either signifier, retained age observations", first_ages),
  sprintf("Respondents with a retained age in both groups: %s.", format_count(overlap)),
  "",
  sprintf(
    "%s respondent bootstrap replicates; %.0f%% confidence intervals; %s tests with Holm adjustment.",
    format_count(replicates), 100 * confidence, length(p_values)
  ),
  sprintf(
    "Mean difference (homeowner minus student): %.1f years (%.0f%% CI %.1f to %.1f); p = %.4f; adjusted p = %.4f.",
    observed$mean_difference, 100 * confidence, mean_ci[1], mean_ci[2], p_values["mean"], adjusted["mean"]
  ),
  sprintf(
    paste(
      "Probability that a randomly drawn homeowner endorser is older than a randomly drawn student",
      "endorser, with ties counting half: %.1f%% (%.0f%% CI %.1f%% to %.1f%%);",
      "null 50%%; p = %.4f; adjusted p = %.4f."
    ),
    100 * observed$rank_probability, 100 * confidence, 100 * rank_ci[1], 100 * rank_ci[2],
    p_values["rank"], adjusted["rank"]
  ),
  sprintf(
    paste(
      "Largest absolute cumulative gap: %.1f percentage points (%.0f%% CI %.1f to %.1f), at age %g.",
      "At or below this age: %.1f%% of student endorsers and %.1f%% of homeowner endorsers.",
      "Omnibus p = %.4f; adjusted p = %.4f."
    ),
    100 * observed_gap, 100 * confidence, 100 * gap_ci[1], 100 * gap_ci[2], age_grid[gap_index],
    100 * observed$student_cdf[gap_index], 100 * observed$homeowner_cdf[gap_index],
    p_values["gap"], adjusted["gap"]
  ),
  sprintf(
    "Bootstrap replicates at least as extreme as observed: mean %s; rank %s; cumulative gap %s.",
    format_count(exceedances["mean"]), format_count(exceedances["rank"]), format_count(exceedances["gap"])
  )
)

plot_ages <- c(min(age_grid) - 1, age_grid, max(age_grid) + 1)
plot_data <- bind_rows(
  tibble(age = plot_ages, cumulative_share = c(0, observed$student_cdf, 1), group = "Student"),
  tibble(age = plot_ages, cumulative_share = c(0, observed$homeowner_cdf, 1), group = "Homeowner")
) |>
  mutate(group = factor(group, levels = c("Student", "Homeowner")))

figure <- ggplot(plot_data, aes(age, cumulative_share, colour = group, linetype = group)) +
  geom_step(linewidth = 1.05) +
  scale_colour_manual(values = c(Student = "#08747C", Homeowner = "#A74419")) +
  scale_linetype_manual(values = c(Student = "solid", Homeowner = "dashed")) +
  scale_x_continuous(breaks = scales::breaks_width(10), expand = expansion(mult = 0.015)) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.25),
    labels = scales::label_percent(),
    expand = expansion(mult = c(0.025, 0.04))
  ) +
  labs(
    title = "Age of student and homeowner endorsers",
    subtitle = "Share of each group at or below a given age",
    x = "Age (years)",
    y = "Cumulative share",
    colour = NULL,
    linetype = NULL
  ) +
  theme_minimal(base_size = 14, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 19, colour = "#14252B"),
    plot.subtitle = element_text(size = 14, colour = "#394950", margin = margin(t = 5)),
    plot.title.position = "plot",
    plot.margin = margin(14, 19, 12, 14),
    legend.position = "top",
    legend.justification = "left",
    legend.key.width = grid::unit(34, "pt"),
    legend.margin = margin(t = 5, b = 4),
    axis.title.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 8)),
    axis.text = element_text(colour = "#394950"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "#DEE5E7", linewidth = 0.4)
  )

ggsave(
  "visualization.png", plot = figure, device = grDevices::png, type = "cairo",
  width = 7.2, height = 4.6, units = "in", dpi = 200, bg = "white"
)
writeLines(results, "results.txt")
