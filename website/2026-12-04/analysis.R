#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(ragg)
  library(systemfonts)
})

options(dplyr.summarise.inform = FALSE, OutDec = ".")
years <- c(2025L, 2026L)
number_selected <- 100L
family_error_rate <- 0.05
minimum_answers <- 50L
minimum_respondents <- 20L

responses <- read_csv(
  Sys.getenv("IPSEITY_DATA_PATH", "data/ipseity.csv.gz"),
  col_select = c(endorsed, signifier, observation_date, hashed_respondent_id),
  col_types = cols(
    endorsed = col_integer(),
    signifier = col_character(),
    observation_date = col_date(format = "%Y-%m-%d"),
    hashed_respondent_id = col_character()
  ),
  show_col_types = FALSE,
  progress = FALSE
) |>
  mutate(year = as.integer(format(observation_date, "%Y")))

stopifnot(
  nrow(problems(responses)) == 0L,
  !anyNA(responses),
  all(responses$endorsed %in% 0:1),
  isTRUE(setequal(unique(responses$year), years)),
  anyDuplicated(select(responses, hashed_respondent_id, observation_date, signifier)) == 0L
)

# Rank by the number of recorded answers across the supplied snapshot.
ranking <- responses |>
  count(signifier, name = "observation_count") |>
  arrange(desc(observation_count), signifier, .locale = "C")
selected <- ranking |> slice_head(n = number_selected)
stopifnot(nrow(selected) == number_selected)

selected_responses <- responses |> semi_join(selected, by = "signifier")

respondent_answers <- selected_responses |>
  group_by(signifier, year, hashed_respondent_id) |>
  summarise(answers = n(), yes = sum(endorsed), .groups = "drop")

annual <- respondent_answers |>
  group_by(signifier, year) |>
  summarise(
    total_answers = sum(answers),
    total_yes = sum(yes),
    respondents = n(),
    rate = total_yes / total_answers,
    .groups = "drop"
  )

stopifnot(
  nrow(annual) == number_selected * length(years),
  all(annual$total_answers >= minimum_answers),
  all(annual$respondents >= minimum_respondents)
)

# These scores give the respondent-clustered sandwich variance for a
# difference of two Yes proportions. Add both years' contributions within
# each respondent before squaring so that the covariance is retained.
cluster_variation <- respondent_answers |>
  left_join(annual |> select(signifier, year, total_answers, rate),
            by = c("signifier", "year")) |>
  mutate(
    direction = if_else(year == years[2], 1, -1),
    contribution = direction * (yes - answers * rate) / total_answers
  ) |>
  group_by(signifier, hashed_respondent_id) |>
  summarise(score = sum(contribution), .groups = "drop") |>
  group_by(signifier) |>
  summarise(clusters = n(), squared_scores = sum(score^2), .groups = "drop")

estimates <- selected |>
  left_join(
    annual |>
      pivot_wider(
        names_from = year,
        values_from = c(total_answers, total_yes, respondents, rate)
      ),
    by = "signifier"
  ) |>
  left_join(cluster_variation, by = "signifier") |>
  mutate(
    prevalence = (total_yes_2025 + total_yes_2026) / observation_count,
    change_pp = 100 * (rate_2026 - rate_2025),
    # CR1 finite-sample correction for an intercept and one year indicator.
    correction = (clusters / (clusters - 1)) *
      ((observation_count - 1) / (observation_count - 2)),
    se_pp = 100 * sqrt(correction * squared_scores),
    critical = qt(
      1 - family_error_rate / (2 * number_selected),
      df = clusters - 1
    ),
    lower_pp = change_pp - critical * se_pp,
    upper_pp = change_pp + critical * se_pp
  )

sample_sizes <- function(data, window) {
  tibble(
    window = window,
    first_date = min(data$observation_date),
    last_date = max(data$observation_date),
    observation_dates = n_distinct(data$observation_date),
    response_observations = nrow(data),
    respondent_days = n_distinct(data$hashed_respondent_id, data$observation_date),
    unique_respondents = n_distinct(data$hashed_respondent_id)
  )
}

describe_sample <- function(data) {
  bind_rows(
    sample_sizes(data, "Both periods"),
    sample_sizes(filter(data, year == years[1]), as.character(years[1])),
    sample_sizes(filter(data, year == years[2]), as.character(years[2]))
  )
}

put_table <- function(data) {
  rows <- do.call(paste, c(lapply(data, as.character), sep = "\t"))
  c(paste(names(data), collapse = "\t"), rows)
}

format_number <- function(x, digits = 2L) {
  formatC(x, format = "f", digits = digits, decimal.mark = ".")
}

full_sample <- describe_sample(responses)
analysis_sample <- describe_sample(selected_responses)
respondents_in_both_years <- sum(
  analysis_sample$unique_respondents[2:3]
) - analysis_sample$unique_respondents[1]
intervals_excluding_zero <- sum(estimates$lower_pp > 0 | estimates$upper_pp < 0)
absolute_change <- abs(estimates$change_pp)
scale_end <- 2 * ceiling(max(absolute_change) / 2)
small_prevalence <- 0.10

public_estimates <- estimates |>
  transmute(
    rank = row_number(),
    signifier,
    observation_count,
    answers_2025 = total_answers_2025,
    yes_2025 = total_yes_2025,
    respondents_2025,
    rate_2025_pct = format_number(100 * rate_2025),
    answers_2026 = total_answers_2026,
    yes_2026 = total_yes_2026,
    respondents_2026,
    rate_2026_pct = format_number(100 * rate_2026),
    unique_respondents = clusters,
    respondents_in_both_periods = respondents_2025 + respondents_2026 - clusters,
    pooled_rate_pct = format_number(100 * prevalence),
    change_pp = format_number(change_pp),
    clustered_se_pp = format_number(se_pp),
    simultaneous_lower_pp = format_number(lower_pp),
    simultaneous_upper_pp = format_number(upper_pp),
    interval_includes_zero = lower_pp <= 0 & upper_pp >= 0
  )

results <- c(
  "Ipseity Daily: endorsement by signifier and year",
  "Data source: Ipseity Daily, CC BY 4.0.",
  "Rates are percentages of answered rows. Changes are 2026 minus 2025 in percentage points.",
  "Pooled rates use all answered rows for each signifier in both periods.",
  "Signifiers are ranked by observation_count, descending, then by signifier in C locale.",
  "",
  "Full snapshot",
  put_table(full_sample),
  "",
  "Selected signifiers",
  put_table(analysis_sample),
  "",
  sprintf("Signifiers in snapshot: %d", nrow(ranking)),
  sprintf("Signifiers selected: %d", number_selected),
  sprintf("Smallest and largest selected observation counts: %d and %d",
          min(selected$observation_count), max(selected$observation_count)),
  sprintf("Largest observation count outside the selected set: %d",
          ranking$observation_count[number_selected + 1L]),
  sprintf("Selected respondents in both periods: %d", respondents_in_both_years),
  sprintf("Answers per 2025 signifier, minimum and maximum: %d and %d",
          min(estimates$total_answers_2025), max(estimates$total_answers_2025)),
  sprintf("Answers per 2026 signifier, minimum and maximum: %d and %d",
          min(estimates$total_answers_2026), max(estimates$total_answers_2026)),
  sprintf("Unique respondents per 2025 signifier, minimum and maximum: %d and %d",
          min(estimates$respondents_2025), max(estimates$respondents_2025)),
  sprintf("Unique respondents per 2026 signifier, minimum and maximum: %d and %d",
          min(estimates$respondents_2026), max(estimates$respondents_2026)),
  sprintf("Changes above, below, and equal to zero: %d, %d, %d",
          sum(estimates$change_pp > 0), sum(estimates$change_pp < 0),
          sum(estimates$change_pp == 0)),
  sprintf("Median absolute change (percentage points): %s",
          format_number(median(absolute_change))),
  sprintf("Changes under 2 percentage points in absolute value: %d",
          sum(absolute_change < 2)),
  sprintf("Changes of at least 4 percentage points in absolute value: %d",
          sum(absolute_change >= 4)),
  sprintf("Confidence level for simultaneous intervals (percent): %.0f",
          100 * (1 - family_error_rate)),
  sprintf("Simultaneous intervals excluding zero: %d", intervals_excluding_zero),
  sprintf("Figure color limits, in percentage points: -%d to +%d", scale_end, scale_end),
  sprintf("Figure detail: %d signifiers with pooled Yes rates below %.0f%%",
          sum(estimates$prevalence < small_prevalence), 100 * small_prevalence),
  "",
  "All selected signifiers. Simultaneous intervals use Bonferroni-adjusted",
  "respondent-clustered t intervals across the selected set.",
  put_table(public_estimates)
)
writeLines(results, "results.txt", useBytes = TRUE)

# Split a rectangle along its longer side, placing consecutive signifiers
# into two rectangles whose areas match their shares of the pooled rates.
partition_tiles <- function(items, left, top, width, height) {
  if (nrow(items) == 1L) {
    return(mutate(items, left = left, right = left + width,
                  top = top, bottom = top + height))
  }
  shares <- cumsum(items$prevalence) / sum(items$prevalence)
  split <- which.min(abs(head(shares, -1L) - 0.5))
  fraction <- shares[split]
  first <- slice_head(items, n = split)
  second <- slice_tail(items, n = nrow(items) - split)
  if (width >= height) {
    first_width <- width * fraction
    return(bind_rows(
      partition_tiles(first, left, top, first_width, height),
      partition_tiles(second, left + first_width, top, width - first_width, height)
    ))
  }
  first_height <- height * fraction
  bind_rows(
    partition_tiles(first, left, top, width, first_height),
    partition_tiles(second, left, top + first_height, width, height - first_height)
  )
}

ranked_tiles <- estimates |>
  select(signifier, prevalence, change_pp) |>
  arrange(desc(prevalence), signifier, .locale = "C")
stopifnot(all(ranked_tiles$prevalence > 0))
small_tiles <- filter(ranked_tiles, prevalence < small_prevalence)
large_tiles <- filter(ranked_tiles, prevalence >= small_prevalence)

# Reserve a compact corner of the main treemap for the smallest rectangles.
# The detail below enlarges the same layout without changing its proportions.
canvas_width <- 840
margin <- 30
chart_width <- canvas_width - 2 * margin
chart_top <- 166
chart_height <- 525
chart_bottom <- chart_top + chart_height
total_prevalence <- sum(ranked_tiles$prevalence)
small_share <- sum(small_tiles$prevalence) / total_prevalence
desired_corner_aspect <- 3.1
preferred_band_height <- sqrt(chart_width * chart_height * small_share /
                               desired_corner_aspect)
top_shares <- cumsum(large_tiles$prevalence) / total_prevalence
band_cut <- which.min(abs(head(top_shares, -1L) -
                            (1 - preferred_band_height / chart_height)))
upper_height <- chart_height * top_shares[band_cut]
band_height <- chart_height - upper_height
corner_width <- chart_width * small_share * chart_height / band_height
corner_left <- margin + chart_width - corner_width
band_top <- chart_top + upper_height

main_larger <- bind_rows(
  partition_tiles(slice_head(large_tiles, n = band_cut),
                  margin, chart_top, chart_width, upper_height),
  partition_tiles(slice_tail(large_tiles, n = nrow(large_tiles) - band_cut),
                  margin, band_top, chart_width - corner_width, band_height)
)
main_small <- partition_tiles(small_tiles, corner_left, band_top,
                              corner_width, band_height)
main_tiles <- bind_rows(main_larger, main_small)
stopifnot(isTRUE(all.equal(
  (main_tiles$right - main_tiles$left) * (main_tiles$bottom - main_tiles$top) /
    (chart_width * chart_height),
  main_tiles$prevalence / total_prevalence
)))

detail_top <- chart_bottom + 58
enlargement <- chart_width / corner_width
detail_bottom <- detail_top + band_height * enlargement
detail_tiles <- main_small |>
  mutate(
    across(c(left, right), ~ margin + (.x - corner_left) * enlargement),
    across(c(top, bottom), ~ detail_top + (.x - band_top) * enlargement)
  )
canvas_height <- detail_bottom + 31

palette <- scales::gradient_n_pal(c("#A43C26", "#F0EEE6", "#176D82"))
fill_color <- function(change) palette((change + scale_end) / (2 * scale_end))

background <- "#FAF9F5"
ink <- "#192B34"
secondary_ink <- "#46565B"
label_font <- "Lato"
title_font <- "Alegreya"

format_change <- function(change) {
  magnitude <- format_number(abs(change))
  sign <- if_else(change < 0, "\u2212", "+")
  if_else(magnitude == "0.00", magnitude, paste0(sign, magnitude))
}

relative_luminance <- function(color) {
  rgb <- col2rgb(color) / 255
  linear <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  drop(c(0.2126, 0.7152, 0.0722) %*% linear)
}

label_ink <- function(fill) {
  dark_ink <- "#17272E"
  luminance <- relative_luminance(fill)
  dark_contrast <- (luminance + 0.05) / (relative_luminance(dark_ink) + 0.05)
  white_contrast <- 1.05 / (luminance + 0.05)
  if_else(white_contrast > dark_contrast, "#FFFFFF", dark_ink)
}

wrap_to_width <- function(label, max_width, font_size) {
  words <- strsplit(label, " ", fixed = TRUE)[[1]]
  lines <- words[1]
  for (word in words[-1]) {
    last <- length(lines)
    combined <- paste(lines[last], word)
    if (string_width(combined, family = label_font, bold = TRUE,
                     size = font_size) <= max_width) {
      lines[last] <- combined
    } else {
      lines <- c(lines, word)
    }
  }
  lines
}

fit_label <- function(signifier, change_pp, left, right, top, bottom) {
  width <- right - left
  height <- bottom - top
  max_font <- min(20, 13 + sqrt(width * height) / 18)
  change <- format_change(change_pp)
  for (font_size in seq(max_font, 4, by = -0.25)) {
    lines <- wrap_to_width(signifier, width - 8, font_size)
    widths <- string_width(lines, family = label_font, bold = TRUE, size = font_size)
    number_size <- font_size * 0.91
    number_width <- string_width(change, family = label_font, size = number_size)
    line_spacing <- font_size * 1.10
    number_spacing <- font_size * 1.19
    label_span <- (length(lines) - 1) * line_spacing + number_spacing
    if (max(widths, number_width) <= width - 8 &&
        label_span + font_size <= height - 6) {
      middle <- (top + bottom) / 2
      first_line <- middle - label_span / 2
      return(tibble(
        x = (left + right) / 2,
        y = c(first_line + (seq_along(lines) - 1L) * line_spacing,
              first_line + label_span),
        label = c(lines, change),
        points = c(rep(font_size, length(lines)), number_size),
        face = c(rep("bold", length(lines)), "plain"),
        ink = label_ink(fill_color(change_pp))
      ))
    }
  }
  stop("A treemap label does not fit.")
}

labels <- bind_rows(main_larger, detail_tiles) |>
  select(signifier, change_pp, left, right, top, bottom) |>
  pmap_dfr(fit_label)

legend_left <- margin
legend_right <- margin + 380
legend_edges <- seq(legend_left, legend_right, length.out = 151)
legend_gradient <- tibble(
  left = head(legend_edges, -1),
  right = pmin(tail(legend_edges, -1) + 0.15, legend_right),
  fill = fill_color(seq(-scale_end, scale_end, length.out = 150))
)
legend_ticks <- tibble(
  x = seq(legend_left, legend_right, length.out = 5),
  label = c(paste0("\u2212", scale_end), paste0("\u2212", scale_end / 2),
            "0", paste0("+", scale_end / 2), paste0("+", scale_end))
)

plot_tiles <- bind_rows(main_tiles, detail_tiles) |>
  mutate(fill = fill_color(change_pp))

figure <- ggplot() +
  annotate("text", x = margin, y = 23, hjust = 0, vjust = 1,
           label = "How endorsement shifted from 2025 to 2026",
           family = title_font, fontface = "bold", size = 34 / .pt, color = ink) +
  annotate("text", x = margin, y = 68, hjust = 0, vjust = 1,
           label = sprintf("The %d most-answered signifiers in Ipseity Daily", number_selected),
           family = label_font, size = 16 / .pt, color = secondary_ink) +
  annotate("text", x = legend_left, y = 104, hjust = 0, vjust = 1,
           label = "Change in Yes rate  ·  percentage points",
           family = label_font, fontface = "bold", size = 12 / .pt, color = ink) +
  geom_rect(data = legend_gradient,
            aes(xmin = left, xmax = right, ymin = 126, ymax = 135, fill = fill)) +
  geom_segment(data = legend_ticks, aes(x = x, xend = x, y = 135, yend = 139),
               color = secondary_ink, linewidth = 0.25) +
  geom_text(data = legend_ticks, aes(x = x, y = 149, label = label),
            family = label_font, size = 10.5 / .pt, color = secondary_ink) +
  annotate("text", x = margin + 420, y = 109, hjust = 0, vjust = 1,
           label = "Tile area shows the pooled Yes rate for each signifier.",
           family = label_font, size = 12.5 / .pt, color = ink) +
  annotate("text", x = margin + 420, y = 131, hjust = 0, vjust = 1,
           label = "\u2212 Lower in 2026     + Higher in 2026",
           family = label_font, size = 12 / .pt, color = secondary_ink) +
  geom_rect(data = plot_tiles,
            aes(xmin = left, xmax = right, ymin = top, ymax = bottom, fill = fill),
            color = background, linewidth = 0.32) +
  annotate("rect", xmin = corner_left, xmax = margin + chart_width,
           ymin = band_top, ymax = chart_bottom,
           fill = NA, color = secondary_ink, linewidth = 0.60) +
  geom_text(data = labels,
            aes(x = x, y = y, label = label, size = points / .pt,
                fontface = face, color = ink), family = label_font) +
  annotate("text", x = margin, y = chart_bottom + 19, hjust = 0, vjust = 1,
           label = "Small tiles, enlarged",
           family = label_font, fontface = "bold", size = 16 / .pt, color = ink) +
  annotate("text", x = margin + chart_width, y = chart_bottom + 22, hjust = 1, vjust = 1,
           label = sprintf("Boxed tiles have pooled Yes rates below %.0f%%",
                           100 * small_prevalence),
           family = label_font, size = 12 / .pt, color = secondary_ink) +
  scale_x_continuous(limits = c(0, canvas_width), expand = expansion(0)) +
  scale_y_reverse(limits = c(canvas_height, 0), expand = expansion(0)) +
  scale_fill_identity() +
  scale_color_identity() +
  scale_size_identity() +
  coord_fixed(expand = FALSE) +
  theme_void(base_family = label_font) +
  theme(
    plot.background = element_rect(fill = background, color = NA),
    plot.margin = margin(0, 0, 0, 0)
  )

ggsave(
  "visualization.png", figure, device = agg_png,
  width = canvas_width / 72, height = canvas_height / 72, units = "in",
  dpi = 216, bg = background
)
