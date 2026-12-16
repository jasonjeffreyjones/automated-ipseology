library(tidyverse)

data_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
expected_columns <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)
header <- read_csv(data_path, n_max = 0, show_col_types = FALSE)
stopifnot(identical(names(header), expected_columns))

responses <- read_csv(
  data_path,
  col_types = cols_only(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character(),
    age = col_double(),
    sex = col_character()
  ),
  na = c("", "NA"),
  progress = FALSE
)
stopifnot(
  nrow(problems(responses)) == 0L,
  all(responses$endorsed %in% 0:1),
  !anyNA(responses$signifier),
  !anyNA(responses$observation_date)
)

signs <- c(
  "Aries", "Taurus", "Gemini", "Cancer", "Leo", "Virgo", "Libra", "Scorpio",
  "Sagittarius", "Capricorn", "Aquarius", "Pisces"
)
age_levels <- c("18–29", "30–44", "45–59", "60+")
sex_levels <- c("Female", "Male")

zodiac <- responses |>
  filter(signifier %in% signs)
stopifnot(
  setequal(zodiac$signifier, signs),
  !anyNA(zodiac$hashed_respondent_id),
  !anyDuplicated(select(zodiac, hashed_respondent_id, observation_date, signifier)),
  all(is.na(zodiac$age) | (is.finite(zodiac$age) & zodiac$age >= 18))
)

eligible <- zodiac |>
  filter(!is.na(age), sex %in% sex_levels) |>
  mutate(
    age_band = cut(age, c(18, 30, 45, 60, Inf), labels = age_levels, right = FALSE),
    sex = factor(sex, levels = sex_levels)
  )

sample_sizes <- function(data) {
  summarise(
    data,
    answers = n(),
    respondent_days = n_distinct(hashed_respondent_id, observation_date),
    respondents = n_distinct(hashed_respondent_id),
    .groups = "drop"
  )
}

all_zodiac_sizes <- sample_sizes(zodiac)
eligible_sizes <- sample_sizes(eligible)
repeat_respondents <- eligible |>
  distinct(hashed_respondent_id, observation_date) |>
  count(hashed_respondent_id) |>
  filter(n > 1L) |>
  nrow()

groups <- eligible |>
  group_by(age_band, sex) |>
  sample_sizes() |>
  arrange(age_band, sex) |>
  mutate(group = row_number())
stopifnot(
  nrow(groups) == length(age_levels) * length(sex_levels),
  all(groups$answers >= 50L),
  all(groups$respondents >= 20L)
)

# Each sign contributes one equally weighted Yes proportion to its group's rate.
item_rates <- eligible |>
  group_by(age_band, sex, signifier) |>
  summarise(item_n = n(), item_rate = mean(endorsed), .groups = "drop")
stopifnot(nrow(item_rates) == nrow(groups) * length(signs))

group_rates <- item_rates |>
  group_by(age_band, sex) |>
  summarise(
    rate = mean(item_rate),
    raw_rate = weighted.mean(item_rate, item_n),
    .groups = "drop"
  ) |>
  right_join(groups, by = c("age_band", "sex")) |>
  arrange(group)

# Linearize each sign-specific mean. Sum its centered contributions within
# respondent before forming the covariance, including across demographic groups.
cluster_scores <- eligible |>
  inner_join(item_rates, by = c("age_band", "sex", "signifier")) |>
  inner_join(select(groups, age_band, sex, group), by = c("age_band", "sex")) |>
  mutate(score = (endorsed - item_rate) / (item_n * length(signs))) |>
  summarise(score = sum(score), .by = c(hashed_respondent_id, group)) |>
  arrange(hashed_respondent_id) |>
  pivot_wider(names_from = group, values_from = score, values_fill = 0, names_sort = TRUE) |>
  select(all_of(as.character(groups$group))) |>
  as.matrix()

n_clusters <- nrow(cluster_scores)
covariance <- crossprod(cluster_scores) * n_clusters / (n_clusters - 1)
confidence <- 0.95
critical_pointwise <- qnorm(1 - (1 - confidence) / 2)
group_rates <- group_rates |>
  mutate(
    se = sqrt(diag(covariance)),
    lower = rate - critical_pointwise * se,
    upper = rate + critical_pointwise * se
  )

# Compare sexes within each band and compare each older band with ages 18–29
# within each sex. Adjust the intervals jointly for these comparisons.
sex_comparisons <- groups |>
  select(age_band, sex, group) |>
  pivot_wider(names_from = sex, values_from = group) |>
  transmute(comparison = paste(age_band, "Female minus Male"), plus = Female, minus = Male)

age_comparisons <- groups |>
  group_by(sex) |>
  mutate(reference = group[age_band == first(age_levels)]) |>
  ungroup() |>
  filter(age_band != first(age_levels)) |>
  arrange(sex, age_band) |>
  transmute(
    comparison = paste(sex, age_band, "minus", first(age_levels)),
    plus = group,
    minus = reference
  )

comparisons <- bind_rows(sex_comparisons, age_comparisons)
contrast <- matrix(0, nrow(comparisons), nrow(groups))
contrast[cbind(seq_len(nrow(comparisons)), comparisons$plus)] <- 1
contrast[cbind(seq_len(nrow(comparisons)), comparisons$minus)] <- -1

critical_simultaneous <- qnorm(1 - (1 - confidence) / (2 * nrow(comparisons)))
comparisons <- comparisons |>
  mutate(
    difference = as.vector(contrast %*% group_rates$rate),
    se = sqrt(diag(contrast %*% covariance %*% t(contrast))),
    lower = difference - critical_simultaneous * se,
    upper = difference + critical_simultaneous * se
  )

format_sizes <- function(label, sizes) {
  sprintf(
    "%s: %d answers; %d respondent-days; %d unique respondents",
    label, sizes$answers, sizes$respondent_days, sizes$respondents
  )
}

result_lines <- c(
  sprintf("Snapshot: %d answers through %s", nrow(responses), max(responses$observation_date)),
  sprintf(
    "Zodiac items: %d signs, %s through %s, %d distinct observation dates",
    length(signs), min(zodiac$observation_date), max(zodiac$observation_date),
    n_distinct(zodiac$observation_date)
  ),
  format_sizes("All zodiac answers", all_zodiac_sizes),
  format_sizes("Zodiac answers with recorded age and Female or Male sex", eligible_sizes),
  sprintf("Zodiac answers outside the age-by-sex analysis: %d", nrow(zodiac) - nrow(eligible)),
  sprintf("Zodiac answers missing age: %d", sum(is.na(zodiac$age))),
  sprintf("Zodiac answers missing sex: %d", sum(is.na(zodiac$sex))),
  sprintf(
    "Zodiac answers with sex recorded as Prefer not to say: %d",
    sum(zodiac$sex == "Prefer not to say", na.rm = TRUE)
  ),
  sprintf("Youngest and oldest included ages: %.0f and %.0f", min(eligible$age), max(eligible$age)),
  sprintf("Included respondents with answers on multiple dates: %d", repeat_respondents),
  sprintf("Included respondents with multiple zodiac answers: %d", sum(count(eligible, hashed_respondent_id)$n > 1L)),
  sprintf("Largest absolute gap between adjusted and raw group rates: %.1f percentage points",
    100 * max(abs(group_rates$rate - group_rates$raw_rate))),
  "",
  sprintf("Group rates in percent with respondent-clustered, pointwise %.0f%% confidence intervals", 100 * confidence),
  "Age | Sex | Answers | Respondent-days | Unique respondents | Equal-sign rate | Lower | Upper | Raw rate",
  with(group_rates, sprintf(
    "%s | %s | %d | %d | %d | %.1f | %.1f | %.1f | %.1f",
    age_band, sex, answers, respondent_days, respondents,
    100 * rate, 100 * lower, 100 * upper, 100 * raw_rate
  )),
  "",
  sprintf(
    "Differences in percentage points with simultaneous %.0f%% confidence intervals (Bonferroni, %d comparisons)",
    100 * confidence, nrow(comparisons)
  ),
  "Comparison | Difference | Lower | Upper",
  with(comparisons, sprintf("%s | %+.1f | %+.1f | %+.1f", comparison, 100 * difference, 100 * lower, 100 * upper))
)

plot_data <- group_rates |>
  mutate(
    age_position = length(age_levels) + 1 - as.integer(age_band),
    age_position = age_position + if_else(sex == first(sex_levels), 0.13, -0.13)
  )
figure <- ggplot(plot_data, aes(x = rate, y = age_position, colour = sex, shape = sex)) +
  geom_errorbar(
    aes(xmin = lower, xmax = upper), width = 0.15, linewidth = 0.8, orientation = "y"
  ) +
  geom_point(size = 3.5) +
  scale_x_continuous(
    labels = scales::label_percent(), limits = c(0, NA), expand = expansion(mult = c(0, 0.06))
  ) +
  scale_y_continuous(
    breaks = seq_along(age_levels), labels = rev(age_levels), expand = expansion(add = 0.42)
  ) +
  scale_colour_manual(values = c(Female = "#00676F", Male = "#99421E")) +
  scale_shape_manual(values = c(Female = 16, Male = 17)) +
  labs(
    title = "Who endorses a zodiac sign?",
    subtitle = "Equal weight for every sign in each group",
    x = "Estimated share of answers saying Yes",
    y = "Age in years",
    colour = "Reported sex",
    shape = "Reported sex",
    caption = "Bars show 95% confidence intervals for each estimate.\nIntervals account for repeat respondents."
  ) +
  theme_minimal(base_size = 15, base_family = "sans") +
  theme(
    text = element_text(colour = "#172628"),
    plot.title = element_text(size = 19, face = "bold"),
    plot.subtitle = element_text(size = 13, margin = margin(b = 6)),
    panel.grid.major = element_line(colour = "#DCE4E5"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text = element_text(size = 14, colour = "#172628"),
    axis.title.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 9)),
    legend.position = "top",
    legend.justification = "left",
    legend.title = element_text(face = "bold"),
    plot.caption = element_text(size = 11, hjust = 0, margin = margin(t = 10)),
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.margin = margin(14, 18, 13, 16)
  )

ggsave("visualization.png", plot = figure, width = 6.1, height = 4.8, dpi = 200, bg = "white")
writeLines(result_lines, "results.txt", useBytes = TRUE)
