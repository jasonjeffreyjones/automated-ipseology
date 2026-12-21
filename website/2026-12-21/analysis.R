#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(scales)
  library(grid)
})

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
expected_columns <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)
header <- read_csv(data_path, n_max = 0, col_types = cols(.default = col_character()),
                   show_col_types = FALSE, progress = FALSE)
stopifnot(identical(names(header), expected_columns))
responses <- read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(), signifier = col_character(), observation_date = col_date(),
    hashed_respondent_id = col_character(), demographics_status = col_character(),
    student = col_character(), employment = col_character()
  ),
  na = c("", "NA"), show_col_types = FALSE, progress = FALSE, num_threads = 1
) %>%
  rename(id = hashed_respondent_id, date = observation_date)

paid_work <- c("Full-Time", "Part-Time")
other_work <- c(
  "Not in paid work (e.g. homemaker', 'retired or disabled)",
  "Unemployed (and job seeking)", "Other", "Due to start a new job within the next month"
)
consent_revoked <- responses$demographics_status %in% "consent_revoked"
stopifnot(
  nrow(problems(responses)) == 0,
  nrow(responses) == 843858L,
  max(responses$date) == as.Date("2026-12-20"),
  all(responses$endorsed %in% c(0L, 1L)),
  !anyNA(responses[c("id", "date", "signifier")]),
  !anyDuplicated(responses[c("id", "date", "signifier")]),
  all(responses$demographics_status %in% c("available", "consent_revoked", "data_expired")),
  all(responses$student %in% c("Yes", "No", NA_character_)),
  all(responses$employment %in% c(paid_work, other_work, NA_character_)),
  all(is.na(responses$student[consent_revoked])),
  all(is.na(responses$employment[consent_revoked]))
)

groups <- c(student = "Students", employed = "Employed non-students", other = "Other non-students")
days <- responses %>%
  group_by(id, date, student, employment) %>%
  summarise(n_answers = n(), day_share = mean(endorsed), .groups = "drop") %>%
  mutate(
    month = format(date, "%Y-%m"),
    group = case_when(
      student == "Yes" ~ "student",
      student == "No" & employment %in% paid_work ~ "employed",
      student == "No" & employment %in% other_work ~ "other"
    )
  )
stopifnot(!anyDuplicated(days[c("id", "date")]))

classified <- days %>% filter(!is.na(group))
answers <- responses %>%
  select(id, date, signifier, endorsed) %>%
  inner_join(select(classified, id, date, month, group), by = c("id", "date"))

group_sizes <- classified %>% count(group, name = "group_days")
coverage_min <- 0.90
coverage <- answers %>%
  count(signifier, group, name = "answered_days") %>%
  inner_join(group_sizes, by = "group") %>%
  mutate(coverage = answered_days / group_days)
common_items <- coverage %>%
  filter(coverage >= coverage_min) %>%
  count(signifier, name = "groups_covered") %>%
  filter(groups_covered == length(groups)) %>%
  pull(signifier) %>%
  sort(method = "radix")
common_without_student <- setdiff(common_items, "student")
stopifnot(length(common_without_student) > 0L, "student" %in% common_items)

all_label <- "All answered items"
common_label <- "Common items"
without_label <- "Common items except student"
summary_labels <- c(all_label, common_label, without_label)
stopifnot(!any(summary_labels %in% common_items))

# Give each group the pooled distribution of classified respondent-days by month.
# Within a month, each item uses only the respondent-days with a completed answer.
# The full questionnaire measure first averages each day's own completed answers.
month_weights <- classified %>%
  count(month, name = "days_in_month") %>%
  mutate(weight = days_in_month / sum(days_in_month))
observations <- bind_rows(
  classified %>% transmute(id, month, group, measure = all_label, value = day_share),
  answers %>%
    filter(signifier %in% common_items) %>%
    transmute(id, month, group, measure = signifier, value = endorsed)
)
respondent_cells <- observations %>%
  group_by(measure, group, month, id) %>%
  summarise(answers = n(), value_sum = sum(value), .groups = "drop")
cells <- respondent_cells %>%
  group_by(measure, group, month) %>%
  summarise(
    n_answers = sum(answers), rate = sum(value_sum) / n_answers, .groups = "drop"
  ) %>%
  inner_join(month_weights, by = "month")
stopifnot(nrow(cells) == (length(common_items) + 1L) * length(groups) * nrow(month_weights))

base_rates <- cells %>%
  group_by(measure, group) %>%
  summarise(estimate = sum(weight * rate), .groups = "drop")

# Linearize each weighted mean around its observed cell means. Sum contributions
# across a respondent's dates before taking variances. Pooled month weights are fixed.
base_scores <- respondent_cells %>%
  inner_join(cells, by = c("measure", "group", "month")) %>%
  mutate(score = weight * (value_sum - answers * rate) / n_answers) %>%
  group_by(measure, group, id) %>%
  summarise(score = sum(score), .groups = "drop")

# A common-item composite gives every included signifier the same weight.
rates <- bind_rows(
  base_rates,
  base_rates %>%
    filter(measure %in% common_items) %>%
    group_by(group) %>%
    summarise(measure = common_label, estimate = mean(estimate), .groups = "drop"),
  base_rates %>%
    filter(measure %in% common_without_student) %>%
    group_by(group) %>%
    summarise(measure = without_label, estimate = mean(estimate), .groups = "drop")
)
scores <- bind_rows(
  base_scores,
  base_scores %>%
    filter(measure %in% common_items) %>%
    group_by(group, id) %>%
    summarise(measure = common_label, score = sum(score) / length(common_items), .groups = "drop"),
  base_scores %>%
    filter(measure %in% common_without_student) %>%
    group_by(group, id) %>%
    summarise(measure = without_label, score = sum(score) / length(common_without_student),
              .groups = "drop")
)

confidence_level <- 0.95
alpha <- 1 - confidence_level
classified_clusters <- n_distinct(classified$id)
cluster_correction <- sqrt(classified_clusters / (classified_clusters - 1))
rate_critical <- qnorm(1 - alpha / 2)
rate_intervals <- scores %>%
  group_by(measure, group) %>%
  summarise(se = cluster_correction * sqrt(sum(score^2)), .groups = "drop") %>%
  inner_join(rates, by = c("measure", "group")) %>%
  mutate(lower = pmax(0, estimate - rate_critical * se),
         upper = pmin(1, estimate + rate_critical * se))

pair_labels <- c(
  student_employed = "Students minus employed non-students",
  student_other = "Students minus other non-students",
  employed_other = "Employed minus other non-students"
)
item_comparisons <- length(common_items) * length(pair_labels)

# A respondent who changes groups contributes to both sides of the same contrast.
contrast_scores <- scores %>%
  pivot_wider(names_from = group, values_from = score, values_fill = 0) %>%
  group_by(measure) %>%
  summarise(
    student_employed = sum((student - employed)^2),
    student_other = sum((student - other)^2),
    employed_other = sum((employed - other)^2),
    .groups = "drop"
  ) %>%
  pivot_longer(-measure, names_to = "pair", values_to = "sum_sq")
contrasts <- rates %>%
  pivot_wider(names_from = group, values_from = estimate) %>%
  transmute(measure, student_employed = student - employed, student_other = student - other,
            employed_other = employed - other) %>%
  pivot_longer(-measure, names_to = "pair", values_to = "estimate") %>%
  inner_join(contrast_scores, by = c("measure", "pair")) %>%
  mutate(
    se = cluster_correction * sqrt(sum_sq),
    comparisons = case_when(
      measure == common_label ~ length(pair_labels),
      measure %in% common_items ~ item_comparisons,
      TRUE ~ 1L
    ),
    critical = qnorm(1 - alpha / (2 * comparisons)),
    lower = estimate - critical * se,
    upper = estimate + critical * se,
    excludes_zero = lower > 0 | upper < 0
  )

item_evidence <- contrasts %>%
  filter(measure %in% common_items) %>%
  group_by(pair) %>%
  summarise(
    compared = n(), higher = sum(lower > 0), lower = sum(upper < 0),
    intervals_excluding_zero = sum(excludes_zero), .groups = "drop"
  )

sample_sizes <- function(day_data) {
  summarise(day_data, response_observations = sum(n_answers), respondent_days = n(),
            unique_respondents = n_distinct(id))
}

sample_table <- bind_rows(
  sample_sizes(days) %>% mutate(sample = "Canonical snapshot"),
  sample_sizes(classified) %>% mutate(sample = "Classified"),
  sample_sizes(filter(days, is.na(group))) %>% mutate(sample = "Unclassified"),
  classified %>% group_by(group) %>% sample_sizes() %>% ungroup() %>%
    arrange(match(group, names(groups))) %>% mutate(sample = unname(groups[group])) %>%
    select(-group)
) %>%
  select(sample, everything())

item_sizes <- answers %>%
  filter(signifier %in% common_items) %>%
  group_by(signifier, group) %>%
  summarise(response_observations = n(), unique_respondents = n_distinct(id), .groups = "drop") %>%
  inner_join(coverage, by = c("signifier", "group"))
stopifnot(all(item_sizes$response_observations >= 50L), all(item_sizes$unique_respondents >= 20L))

common_sample <- answers %>%
  filter(signifier %in% common_items) %>%
  group_by(id, date, group) %>%
  summarise(n_answers = n(), .groups = "drop")
switching <- classified %>% distinct(id, group) %>% count(id) %>% filter(n > 1L) %>% nrow()
student_paid <- sum(classified$group == "student" & classified$employment %in% paid_work)
missing_student <- sum(is.na(days$student))
missing_employment_nonstudents <- sum(days$student %in% "No" & is.na(days$employment))

descriptors <- tribble(
  ~panel, ~measure, ~label,
  "Overall endorsement", all_label, "All answered items",
  "Overall endorsement", common_label, "Common items",
  "Overall endorsement", without_label, "Common items\nwithout ‘student’",
  "Roles and circumstances", "student", "Student",
  "Roles and circumstances", "homeowner", "Homeowner",
  "Roles and circumstances", "investor", "Investor",
  "Roles and circumstances", "restaurant server", "Restaurant server",
  "Social life and interests", "friend", "Friend",
  "Social life and interests", "gamer", "Gamer",
  "Social life and interests", "movie lover", "Movie lover",
  "Feelings and traits", "curious", "Curious",
  "Feelings and traits", "anxious", "Anxious",
  "Feelings and traits", "calm", "Calm"
)
stopifnot(all(descriptors$measure %in% rates$measure))
plot_data <- rate_intervals %>%
  inner_join(descriptors, by = "measure") %>%
  mutate(
    panel = factor(panel, levels = unique(descriptors$panel)),
    label = factor(label, levels = rev(descriptors$label)),
    group = factor(group, levels = names(groups), labels = unname(groups))
  )

figure <- ggplot(plot_data, aes(x = estimate, y = label, color = group, shape = group)) +
  geom_pointrange(aes(xmin = lower, xmax = upper), orientation = "y",
                 position = position_dodge(width = 0.68),
                 linewidth = 0.46, size = 0.63, fatten = 3) +
  facet_wrap(vars(panel), ncol = 1, scales = "free_y") +
  scale_x_continuous(breaks = seq(0, 1, by = 0.25), labels = label_percent(),
                     limits = c(0, 1), expand = expansion(mult = 0.025)) +
  scale_color_manual(values = c("#68358C", "#07695D", "#A34615")) +
  scale_shape_manual(values = c(16, 17, 15)) +
  labs(
    title = "Which signifiers do people endorse?",
    subtitle = "Students and non-students compared at the same mix of survey months",
    x = "Yes responses (%)", y = NULL, color = NULL, shape = NULL,
    caption = "Bars show 95% confidence intervals for group rates."
  ) +
  theme_minimal(base_size = 12, base_family = "sans") +
  theme(
    plot.title = element_text(size = 17, face = "bold", color = "#17252B"),
    plot.subtitle = element_text(size = 11.5, color = "#354750", margin = margin(b = 9)),
    plot.caption = element_text(size = 10, hjust = 0, color = "#354750"),
    plot.title.position = "plot", plot.caption.position = "plot",
    axis.text = element_text(color = "#26383F"),
    axis.text.y = element_text(size = 11, lineheight = 0.91),
    axis.title.x = element_text(size = 11, margin = margin(t = 6)),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "#DDE4E5", linewidth = 0.35),
    panel.grid.major.y = element_line(color = "#EEF1F1", linewidth = 0.3),
    panel.spacing = unit(0.42, "lines"),
    strip.text = element_text(face = "bold", hjust = 0, size = 11.3, color = "#17252B",
                              margin = margin(t = 5, b = 3)),
    legend.position = "top", legend.justification = "left", legend.text = element_text(size = 10),
    legend.key.width = unit(1.2, "lines"), legend.box.spacing = unit(0.1, "lines"),
    plot.margin = margin(11, 13, 10, 12)
  )
ggsave("visualization.png", figure, width = 6.75, height = 8.4, units = "in",
       dpi = 180, bg = "white")

percentage <- function(x) sprintf("%.1f", 100 * x)
table_order <- c(summary_labels, common_items)
rate_table <- rate_intervals %>%
  arrange(match(measure, table_order), match(group, names(groups))) %>%
  transmute(measure, group = unname(groups[group]), yes_pct = percentage(estimate),
            ci_low_pct = percentage(lower), ci_high_pct = percentage(upper))
contrast_table <- contrasts %>%
  arrange(match(measure, table_order), match(pair, names(pair_labels))) %>%
  transmute(measure, comparison = unname(pair_labels[pair]), difference_pp = percentage(estimate),
            ci_low_pp = percentage(lower), ci_high_pp = percentage(upper), comparisons,
            excludes_zero)
item_count_table <- item_sizes %>%
  arrange(match(signifier, common_items), match(group, names(groups))) %>%
  transmute(signifier, group = unname(groups[group]), response_observations,
            respondent_days = answered_days, unique_respondents,
            coverage_pct = percentage(coverage))

write_results <- function() {
  output <- file("results.txt", open = "wt", encoding = "UTF-8")
  on.exit(close(output))
  write_section <- function(heading, table) {
    writeLines(c("", heading), output)
    write.table(table, output, sep = "\t", quote = FALSE, row.names = FALSE)
  }
  writeLines(c(
    "Ipseity Daily endorsement by student and employment status",
    sprintf("Observation dates: %s to %s", min(days$date), max(days$date)),
    sprintf("Observed dates: %d", n_distinct(days$date)),
    sprintf("Survey months used for standardization: %d", nrow(month_weights)),
    sprintf("Distinct signifiers in snapshot: %d", n_distinct(responses$signifier)),
    sprintf("Unclassified respondent-days (percent): %s", percentage(mean(is.na(days$group)))),
    sprintf("Respondent-days with missing student status: %d", missing_student),
    sprintf("Non-student respondent-days with missing employment: %d", missing_employment_nonstudents),
    sprintf("Student respondent-days also reporting full- or part-time work: %d", student_paid),
    sprintf("Unique respondents observed in more than one group: %d", switching),
    sprintf("Common item coverage threshold in every group (percent): %s", percentage(coverage_min)),
    sprintf("Common signifiers: %d", length(common_items)),
    sprintf("Common signifiers except student: %d", length(common_without_student)),
    sprintf("Confidence level (percent): %s", percentage(confidence_level)),
    sprintf("Primary composite pairwise comparisons: %d", length(pair_labels)),
    sprintf("Item-level pairwise comparisons: %d", item_comparisons),
    "Group rates and secondary contrasts have pointwise intervals.",
    "Primary composite and item-level contrast intervals are Bonferroni-adjusted within their respective families.",
    "All standard errors use respondent-clustered contributions and fixed pooled month weights.",
    "Numeric values are rounded for display. Whether intervals exclude zero is based on unrounded limits."
  ), output)
  write_section("Sample sizes (unique respondents may occur in multiple groups)", sample_table)
  write_section("Completed answers on the common items",
                bind_rows(sample_sizes(common_sample) %>% mutate(group = "All classified groups"),
                          common_sample %>% group_by(group) %>% sample_sizes() %>% ungroup() %>%
                            arrange(match(group, names(groups))) %>% mutate(group = unname(groups[group]))) %>%
                  select(group, everything()))
  write_section("Standardized endorsement rates and pointwise intervals (percent)", rate_table)
  write_section("Standardized pairwise contrasts and intervals (percentage points)", contrast_table)
  write_section("Common item contrasts with adjusted intervals excluding zero",
                item_evidence %>% arrange(match(pair, names(pair_labels))) %>%
                  mutate(pair = unname(pair_labels[pair])))
  write_section("Completed answers, unique respondents, and coverage for each common signifier",
                item_count_table)
}

write_results()
