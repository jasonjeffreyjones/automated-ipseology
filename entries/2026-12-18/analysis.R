#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(tidyverse))
library(splines)

input_path <- Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz")
minimum_answers <- 3000L
minimum_band_answers <- 50L
minimum_band_respondents <- 20L
fit_age_limits <- c(18L, 79L)
band_breaks <- c(18L, 30L, 40L, 50L, 60L, 70L, 80L)
age_knots <- c(30L, 45L, 60L)
anchor_ages <- seq(20L, 70L, 10L)
curve_ages <- seq(min(anchor_ages), max(anchor_ages))
confidence <- 0.95
number_shown <- 6L

expected_columns <- c(
  "endorsed", "signifier", "observation_date", "hashed_respondent_id",
  "demographics_status", "age", "sex", "ethnicity", "birth_country",
  "residence_country", "nationality", "language", "student", "employment",
  "time_on_task", "approvals"
)
responses <- read_csv(
  input_path,
  col_types = cols(
    .default = col_character(), endorsed = col_integer(), age = col_double(),
    observation_date = col_date()
  ),
  progress = FALSE
)
stopifnot(
  identical(names(responses), expected_columns),
  nrow(problems(responses)) == 0L,
  all(responses$endorsed %in% c(0L, 1L)),
  all(!is.na(responses$signifier) & nzchar(responses$signifier)),
  all(!is.na(responses$observation_date)),
  all(!is.na(responses$hashed_respondent_id) &
        str_detect(responses$hashed_respondent_id, "^[0-9a-f]{12}$")),
  all(responses$demographics_status %in% c("available", "consent_revoked", "data_expired")),
  all(is.na(responses$age[responses$demographics_status == "consent_revoked"])),
  !anyDuplicated(select(responses, hashed_respondent_id, observation_date, signifier))
)

sample_size <- function(data) {
  tibble(
    answers = nrow(data),
    respondent_days = n_distinct(data$hashed_respondent_id, data$observation_date),
    respondents = n_distinct(data$hashed_respondent_id)
  )
}

eligible <- responses %>%
  filter(between(age, fit_age_limits[1], fit_age_limits[2])) %>%
  transmute(
    endorsed, signifier, observation_date, hashed_respondent_id, age,
    quarter = factor(paste0(format(observation_date, "%Y"), " Q",
                           (as.integer(format(observation_date, "%m")) - 1L) %/% 3L + 1L)),
    age_band = cut(age, band_breaks, right = FALSE)
  )

# Standardize every prediction to the same calendar-quarter mix of eligible survey days.
quarter_mix <- eligible %>%
  distinct(hashed_respondent_id, observation_date, quarter) %>%
  count(quarter, name = "respondent_days") %>%
  mutate(weight = respondent_days / sum(respondent_days))

band_support <- eligible %>%
  group_by(signifier, age_band) %>%
  summarise(answers = n(), respondents = n_distinct(hashed_respondent_id), .groups = "drop") %>%
  group_by(signifier) %>%
  summarise(
    total_answers = sum(answers), bands_present = n(),
    smallest_band_answers = min(answers), smallest_band_respondents = min(respondents),
    .groups = "drop"
  )

common_items <- band_support %>%
  filter(
    total_answers >= minimum_answers, bands_present == length(band_breaks) - 1L,
    smallest_band_answers >= minimum_band_answers,
    smallest_band_respondents >= minimum_band_respondents
  )

analysis_data <- eligible %>%
  semi_join(common_items, by = "signifier")

stopifnot(
  nrow(common_items) >= number_shown,
  !any(str_detect(common_items$signifier, "[@[:cntrl:]]|(?i)https?://|\\b[0-9a-fA-F]{12}\\b")),
  all(count(distinct(analysis_data, signifier, quarter), signifier)$n == nrow(quarter_mix))
)

prediction_grid <- expand_grid(age = curve_ages, quarter = quarter_mix$quarter) %>%
  left_join(select(quarter_mix, quarter, weight), by = "quarter")

fit_formula <- endorsed ~ ns(age, knots = age_knots, Boundary.knots = fit_age_limits) + quarter

fit_curve <- function(data, answer_weights, cluster_intervals) {
  data <- mutate(data, model_weight = answer_weights)
  model <- glm(fit_formula, data = data, family = quasibinomial(), weights = model_weight)
  stopifnot(model$converged, !anyNA(coef(model)))

  prediction_matrix <- model.matrix(
    delete.response(terms(model)), data = prediction_grid, contrasts.arg = model$contrasts
  )
  fitted_probability <- plogis(drop(prediction_matrix %*% coef(model)))
  probability <- drop(rowsum(
    fitted_probability * prediction_grid$weight, prediction_grid$age, reorder = FALSE
  ))
  curve <- tibble(age = curve_ages, probability = probability)
  if (!cluster_intervals) {
    return(list(curve = curve))
  }

  # Cluster scores combine all answers from a respondent before estimating covariance.
  design <- model.matrix(model)
  independent_score <- design * (answer_weights * (data$endorsed - fitted(model)))
  respondent_score <- rowsum(independent_score, data$hashed_respondent_id, reorder = FALSE)
  inverse_information <- solve(crossprod(design, design * model$weights))
  respondents <- nrow(respondent_score)
  observations <- nrow(design)
  parameters <- ncol(design)
  correction <- respondents / (respondents - 1) * (observations - 1) / (observations - parameters)
  covariance <- correction * crossprod(respondent_score %*% inverse_information)

  # Differentiate the quarter-weighted probability with respect to model coefficients.
  probability_gradient <- rowsum(
    prediction_matrix * (fitted_probability * (1 - fitted_probability) * prediction_grid$weight),
    prediction_grid$age, reorder = FALSE
  )
  standard_error <- sqrt(rowSums((probability_gradient %*% covariance) * probability_gradient))
  pointwise_critical <- qnorm((1 + confidence) / 2)
  curve <- curve %>%
    mutate(
      lower = pmax(0, probability - pointwise_critical * standard_error),
      upper = pmin(1, probability + pointwise_critical * standard_error)
    )

  anchor_gradients <- probability_gradient[match(anchor_ages, curve_ages), , drop = FALSE]
  list(curve = curve, anchor_covariance = anchor_gradients %*% covariance %*% t(anchor_gradients))
}

# All pairwise anchor contrasts measure change in Yes probability from younger to older.
pairs <- t(combn(seq_along(anchor_ages), 2L))
anchor_basis <- diag(length(anchor_ages))
pair_weights <- anchor_basis[pairs[, 2], ] - anchor_basis[pairs[, 1], ]

# A straight rate of change would put each interior estimate on the endpoint chord.
interior <- seq.int(2L, length(anchor_ages) - 1L)
position <- (anchor_ages[interior] - min(anchor_ages)) / diff(range(anchor_ages))
bend_weights <- anchor_basis[interior, ]
bend_weights[, 1] <- -(1 - position)
bend_weights[, length(anchor_ages)] <- -position
contrast_weights <- rbind(pair_weights, bend_weights)
family_size <- nrow(contrast_weights) * nrow(common_items)
critical <- qnorm(1 - (1 - confidence) / (2 * family_size))

analyze_item <- function(data) {
  primary <- fit_curve(data, rep(1, nrow(data)), cluster_intervals = TRUE)
  equal_respondent <- data %>%
    add_count(hashed_respondent_id, name = "answers_by_respondent")
  sensitivity <- fit_curve(
    equal_respondent, 1 / equal_respondent$answers_by_respondent, cluster_intervals = FALSE
  )

  anchor_values <- primary$curve$probability[match(anchor_ages, curve_ages)]
  sensitivity_values <- sensitivity$curve$probability[match(anchor_ages, curve_ages)]
  estimate <- drop(contrast_weights %*% anchor_values)
  variance <- rowSums((contrast_weights %*% primary$anchor_covariance) * contrast_weights)
  margin <- critical * sqrt(variance)
  contrasts <- tibble(estimate = estimate, lower = estimate - margin, upper = estimate + margin)
  pair_results <- bind_cols(
    tibble(younger = anchor_ages[pairs[, 1]], older = anchor_ages[pairs[, 2]]),
    slice_head(contrasts, n = nrow(pairs))
  )
  bend_results <- bind_cols(tibble(age = anchor_ages[interior]), slice_tail(contrasts, n = length(interior)))

  # Bound the full range with the joint intervals, allowing any age pair to be the true extreme.
  spread_lower <- max(0, pair_results$lower, -pair_results$upper)
  spread_upper <- min(1, max(pair_results$upper, -pair_results$lower))
  list(
    curve = primary$curve, anchor_values = anchor_values,
    pair_results = pair_results, bend_results = bend_results,
    spread = diff(range(anchor_values)), spread_lower = spread_lower, spread_upper = spread_upper,
    sensitivity_spread = diff(range(sensitivity_values))
  )
}

items <- analysis_data %>%
  nest(.by = signifier) %>%
  mutate(
    size = map(data, sample_size), fit = map(data, analyze_item),
    spread = map_dbl(fit, "spread"), sensitivity_spread = map_dbl(fit, "sensitivity_spread")
  ) %>%
  arrange(desc(spread), signifier)

featured_items <- slice_head(items, n = number_shown)
sensitivity_leaders <- items %>%
  arrange(desc(sensitivity_spread), signifier) %>%
  slice_head(n = number_shown)

format_rates <- function(probability) {
  formatC(100 * probability, digits = 1L, format = "f", decimal.mark = ".")
}

format_interval <- function(lower, upper) {
  paste0("[", format_rates(lower), ", ", format_rates(upper), "]")
}

format_size <- function(label, counts) {
  paste0(label, " answers=", counts$answers, " respondent_days=", counts$respondent_days,
         " unique_respondents=", counts$respondents)
}

format_item_results <- function(signifier, size, fit) {
  strongest_pair <- fit$pair_results %>%
    slice_max(abs(estimate), n = 1, with_ties = FALSE)
  decade_changes <- fit$pair_results %>%
    filter(older - younger == diff(anchor_ages)[1])
  straight_departures <- fit$bend_results

  c(
    format_size(paste0("SIGNIFIER ", signifier), size),
    paste0(
      "  spread_pp=", format_rates(fit$spread), " ", format_interval(fit$spread_lower, fit$spread_upper),
      "; lowest_rate_age=", anchor_ages[which.min(fit$anchor_values)],
      "; highest_rate_age=", anchor_ages[which.max(fit$anchor_values)],
      "; greatest_signed_change_pp=", format_rates(strongest_pair$estimate), " ",
      format_interval(strongest_pair$lower, strongest_pair$upper),
      "; equal_respondent_spread_pp=", format_rates(fit$sensitivity_spread)
    ),
    paste0("  fitted_yes_percent: ", paste(paste0(anchor_ages, "=", format_rates(fit$anchor_values)), collapse = " ")),
    paste0("  adjacent_age_changes_pp: ", paste(
      paste0(decade_changes$younger, "-", decade_changes$older, "=", format_rates(decade_changes$estimate),
             " ", format_interval(decade_changes$lower, decade_changes$upper)), collapse = "; "
    )),
    paste0("  departures_from_straight_line_pp: ", paste(
      paste0(straight_departures$age, "=", format_rates(straight_departures$estimate),
             " ", format_interval(straight_departures$lower, straight_departures$upper)), collapse = "; "
    ))
  )
}

repeat_respondents <- analysis_data %>%
  distinct(hashed_respondent_id, observation_date) %>%
  count(hashed_respondent_id) %>%
  summarise(total = sum(n > 1L)) %>%
  pull(total)

summary_lines <- c(
  paste0("Observation dates: ", min(responses$observation_date), " through ", max(responses$observation_date)),
  format_size("Full snapshot:", sample_size(responses)),
  paste0("Snapshot signifiers: ", n_distinct(responses$signifier)),
  paste0("Answers missing age: ", sum(is.na(responses$age))),
  paste0("Answers with known age outside modeled ages: ", sum(!is.na(responses$age) &
    !between(responses$age, fit_age_limits[1], fit_age_limits[2]))),
  format_size("All answers in modeled ages:", sample_size(eligible)),
  paste0("Modeled ages: ", paste(fit_age_limits, collapse = "-")),
  paste0("Support age bands: ", paste(levels(eligible$age_band), collapse = " ")),
  paste0("Common-item criteria: >=", minimum_answers, " eligible answers overall; >=",
         minimum_band_answers, " answers and >=", minimum_band_respondents, " respondents per age band"),
  paste0("Common signifiers: ", nrow(items)),
  format_size("Common-signifier analysis:", sample_size(analysis_data)),
  paste0("Respondents with multiple survey days in analysis: ", repeat_respondents),
  paste0("Smallest age-band counts across common signifiers: answers=", min(common_items$smallest_band_answers),
         " unique_respondents=", min(common_items$smallest_band_respondents)),
  paste0("Calendar quarters: ", nrow(quarter_mix), " (", paste(quarter_mix$quarter, collapse = ", "), ")"),
  paste0("Spline internal knots: ", paste(age_knots, collapse = ", ")),
  paste0("Ranking ages: ", paste(anchor_ages, collapse = ", ")),
  paste0("Featured signifiers: ", number_shown, " (", paste(featured_items$signifier, collapse = ", "), ")"),
  paste0("Equal-respondent-weight leaders: ", paste(sensitivity_leaders$signifier, collapse = ", ")),
  paste0("Number of featured items also in equal-weight leaders: ",
         sum(featured_items$signifier %in% sensitivity_leaders$signifier)),
  paste0("Intervals: ", 100 * confidence, "% simultaneous Bonferroni across ", family_size,
         " pair and bend contrasts; ", 100 * confidence, "% pointwise intervals in figure"),
  "Items ordered by fitted Yes-rate spread across ranking ages. Changes are older minus younger.",
  "Spread bounds cover the true anchor range. The signed change interval covers the displayed age pair.",
  "Departures compare interior fitted rates to a straight line joining the fitted endpoint rates.",
  ""
)

results <- pmap(list(items$signifier, items$size, items$fit), format_item_results)
writeLines(c(summary_lines, unlist(results, use.names = FALSE)), "results.txt", useBytes = TRUE)

plot_curves <- featured_items %>%
  transmute(signifier, curve = map(fit, "curve")) %>%
  unnest(curve) %>%
  mutate(signifier = factor(signifier, levels = featured_items$signifier))

plot_chords <- plot_curves %>%
  filter(age %in% range(anchor_ages))

figure <- ggplot(plot_curves, aes(age, probability)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#C5DFE9") +
  geom_line(data = plot_chords, linetype = "dashed", color = "#585E62", linewidth = 0.75) +
  geom_line(color = "#07516F", linewidth = 1.05) +
  facet_wrap(vars(signifier), ncol = 2) +
  scale_x_continuous(breaks = anchor_ages, minor_breaks = NULL, expand = expansion(mult = 0.025)) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.25), labels = scales::label_percent(accuracy = 1),
    minor_breaks = NULL, limits = c(0, 1)
  ) +
  labs(
    title = "Where age gradients are steepest",
    subtitle = "Fitted Yes rates for the six signifiers with the largest age differences\nDashed lines show a constant rate of change",
    x = "Age (years)", y = "Fitted Yes rate",
    caption = "Shading shows 95% intervals at each age. Rates use a shared calendar-quarter mix."
  ) +
  theme_minimal(base_size = 13) +
  theme(
    text = element_text(color = "#202C31"),
    plot.title = element_text(size = 21, face = "bold", margin = margin(b = 6)),
    plot.subtitle = element_text(size = 13, lineheight = 1.15, margin = margin(b = 13)),
    plot.title.position = "plot",
    plot.caption = element_text(size = 10, hjust = 0, color = "#414C52", margin = margin(t = 9)),
    plot.caption.position = "plot",
    strip.text = element_text(size = 14, face = "bold", hjust = 0, margin = margin(b = 4)),
    axis.text = element_text(color = "#39474D", size = 11),
    axis.title = element_text(size = 13),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "#D7DFE3", linewidth = 0.35),
    panel.spacing.x = unit(18, "pt"),
    panel.spacing.y = unit(8, "pt"),
    plot.margin = margin(11, 14, 11, 11)
  )

ggsave("visualization.png", figure, width = 7.6, height = 7.6, units = "in", dpi = 180, bg = "white")
