library(dplyr)
library(changepoint)
library(ggplot2)
library(patchwork)
library(cowplot)

root <- if (dir.exists("Data")) "." else ".."
out_dir <- file.path(root, "Figures", "CPD")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

START_WY <- 2006
END_WY <- 2025
MIN_COVERAGE_MEAN <- 0.90
MIN_COVERAGE_TOTAL <- 0.98

cameras <- data.frame(
  camera = c(1, 2, 4, 6, 7),
  site = c("Fairbank", "CharlestonMesquite", "Hunter", "Contention", "St.David"),
  name = c("Fairbank", "Charleston Mesquite", "Hunter", "Contention", "St. David"),
  stringsAsFactors = FALSE
)

season_labels <- c("Cool-Season Recharge", "Pre-Monsoon Dry", "Monsoon", "Post-Monsoon Recession")

variables <- list(
  et = list(title = "Evapotranspiration", ylab = "ET (mm)", color = "forestgreen"),
  temp = list(title = "Mean Temperature", ylab = "T (°C)", color = "firebrick"),
  fp = list(title = "Mean Flow Persistence", ylab = "Mean FP", color = "#1F77B4"),
  precip = list(title = "Precipitation", ylab = "P (mm)", color = "#800080"),
  vpd = list(title = "Mean Vapor Pressure Deficit", ylab = "VPD (kPa)", color = "#FFA500"),
  gw = list(title = "Minimum Height Above Lowest Groundwater Level", ylab = "ΔGW Above Min (mm)", color = "saddlebrown")
)

water_year <- function(date) {
  y <- as.integer(format(date, "%Y"))
  m <- as.integer(format(date, "%m"))
  ifelse(m >= 10, y + 1L, y)
}

season_of <- function(date) {
  c(1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 1)[as.integer(format(date, "%m"))]
}

calendar <- data.frame(date = seq(as.Date("2005-10-01"), as.Date("2026-09-30"), by = "day"))
calendar$WY <- water_year(calendar$date)
calendar$Season <- season_of(calendar$date)
season_info <- calendar %>%
  group_by(WY, Season) %>%
  summarise(expected = n(), season_end = max(date), .groups = "drop")

seasonal_aggregate <- function(daily, statistic, min_coverage, complete_through = NULL) {
  agg <- switch(statistic, mean = mean, total = sum, min = min)
  out <- daily %>%
    filter(!is.na(value)) %>%
    mutate(WY = water_year(date), Season = season_of(date)) %>%
    group_by(camera, WY, Season) %>%
    summarise(n = n(), value = agg(value), .groups = "drop") %>%
    left_join(season_info, by = c("WY", "Season")) %>%
    filter(n / expected >= min_coverage, WY >= START_WY, WY <= END_WY)
  if (statistic == "total") out$value <- out$value * out$expected / out$n
  if (!is.null(complete_through)) out <- out %>% filter(season_end <= complete_through)
  out %>% select(camera, WY, Season, value) %>% arrange(camera, Season, WY)
}

annual_info <- calendar %>%
  group_by(WY) %>%
  summarise(expected = n(), wy_end = max(date), .groups = "drop")

annual_aggregate <- function(daily, statistic, min_coverage, complete_through = NULL) {
  agg <- switch(statistic, mean = mean, total = sum, min = min)
  out <- daily %>%
    filter(!is.na(value)) %>%
    mutate(WY = water_year(date)) %>%
    group_by(camera, WY) %>%
    summarise(n = n(), value = agg(value), .groups = "drop") %>%
    left_join(annual_info, by = "WY") %>%
    filter(n / expected >= min_coverage, WY >= START_WY, WY <= END_WY)
  if (statistic == "total") out$value <- out$value * out$expected / out$n
  if (!is.null(complete_through)) out <- out %>% filter(wy_end <= complete_through)
  out %>% select(camera, WY, value) %>% arrange(camera, WY)
}

fp_daily <- read.csv(file.path(root, "Data", "SPRNCAPredFP.csv"), stringsAsFactors = FALSE) %>%
  inner_join(cameras, by = "site") %>%
  transmute(camera, date = as.Date(date), value = fp_final)

daymet <- read.csv(file.path(root, "Data", "Daymet2006_2025.csv"), stringsAsFactors = FALSE)
daymet$date <- as.Date(daymet$date, format = "%m/%d/%Y")
daymet <- daymet[daymet$camera %in% cameras$camera, ]
temp_daily <- with(daymet, data.frame(camera, date, value = (tmax + tmin) / 2))
precip_daily <- with(daymet, data.frame(camera, date, value = prcp))
vpd_daily <- with(daymet, data.frame(camera, date, value = tvpd))

nagler_raw <- read.csv(
  file.path(root, "Data", "ET", "NaglerET.csv"),
  header = FALSE, skip = 7, stringsAsFactors = FALSE, check.names = FALSE
)
nagler_columns <- data.frame(
  site = c("Fairbank", "CharlestonMesquite", "Hunter", "Contention", "St.David"),
  date_col = c(4, 4, 4, 55, 55),
  et_col = c(37, 25, 13, 58, 64)
)
nagler_daily_series <- function(dates, rate) {
  keep <- !is.na(dates) & !is.na(rate)
  dates <- dates[keep]
  rate <- rate[keep]
  o <- order(dates)
  dates <- as.numeric(dates[o])
  rate <- rate[o]
  days <- seq(min(dates) - 8, max(dates) + 8, by = 1)
  midpoints <- (dates[-1] + dates[-length(dates)]) / 2
  data.frame(date = as.Date(days, origin = "1970-01-01"), value = rate[findInterval(days, midpoints) + 1])
}
et_daily <- bind_rows(lapply(seq_len(nrow(cameras)), function(i) {
  cols <- nagler_columns[nagler_columns$site == cameras$site[i], ]
  dates <- as.Date(nagler_raw[[cols$date_col]], format = "%m/%d/%Y")
  rate <- suppressWarnings(as.numeric(nagler_raw[[cols$et_col]]))
  cbind(camera = cameras$camera[i], nagler_daily_series(dates, rate))
}))

gw <- read.csv(file.path(root, "Data", "GW", "CamSPRNCA_GW.csv"), stringsAsFactors = FALSE)
gw <- gw[gw$camera %in% cameras$camera, ]
gw_daily <- with(gw, data.frame(camera, date = as.Date(datetime), value = height_abv_lowest_ft * 304.8))

series <- list(
  et = seasonal_aggregate(et_daily, "total", MIN_COVERAGE_TOTAL),
  temp = seasonal_aggregate(temp_daily, "mean", MIN_COVERAGE_MEAN),
  fp = seasonal_aggregate(fp_daily, "mean", MIN_COVERAGE_MEAN),
  precip = seasonal_aggregate(precip_daily, "total", MIN_COVERAGE_TOTAL),
  vpd = seasonal_aggregate(vpd_daily, "mean", MIN_COVERAGE_MEAN),
  gw = seasonal_aggregate(gw_daily, "min", 0, complete_through = max(gw_daily$date))
)

annual <- list(
  et = annual_aggregate(et_daily, "total", MIN_COVERAGE_TOTAL),
  temp = annual_aggregate(temp_daily, "mean", MIN_COVERAGE_MEAN),
  fp = annual_aggregate(fp_daily, "mean", MIN_COVERAGE_MEAN),
  precip = annual_aggregate(precip_daily, "total", MIN_COVERAGE_TOTAL),
  vpd = annual_aggregate(vpd_daily, "mean", MIN_COVERAGE_MEAN),
  gw = annual_aggregate(gw_daily, "min", 0, complete_through = max(gw_daily$date))
)

find_change_points <- function(n, detect) {
  if (n < 6) return(integer(0))
  cps <- tryCatch(suppressWarnings(detect()), error = function(e) integer(0))
  as.integer(cps[cps >= 1 & cps < n])
}

MIN_SEG_LEN <- 5

analyze_series <- function(x, y) {
  n <- length(y)
  mean_cps <- find_change_points(n, function() {
    cpts(cpt.mean(y / sd(y), method = "PELT", penalty = "AIC", minseglen = MIN_SEG_LEN))
  })
  var_cps <- find_change_points(n, function() cpts(cpt.var(y, method = "PELT", penalty = "AIC", minseglen = MIN_SEG_LEN)))
  boundary_x <- function(cps) (x[cps] + x[cps + 1]) / 2

  mean_ends <- c(mean_cps, n)
  mean_starts <- c(1, mean_cps + 1)
  mean_segments <- bind_rows(lapply(seq_along(mean_starts), function(i) {
    if (n == 0) return(NULL)
    idx <- mean_starts[i]:mean_ends[i]
    data.frame(segment = i, x0 = min(x[idx]), x1 = max(x[idx]), n = length(idx), mean = mean(y[idx]))
  }))

  var_starts <- c(1, var_cps + 1)
  var_ends <- c(var_cps, n)
  var_edges_lo <- c(x[1], boundary_x(var_cps))
  var_edges_hi <- c(boundary_x(var_cps), x[n])
  variance <- bind_rows(lapply(seq_along(var_starts), function(i) {
    ys <- y[var_starts[i]:var_ends[i]]
    if (length(ys) < 2) return(NULL)
    data.frame(
      segment = i, xmin = var_edges_lo[i], xmax = var_edges_hi[i], n = length(ys),
      mean = mean(ys), sd = sd(ys)
    )
  }))

  list(
    mean = mean_segments, variance = variance,
    mean_breaks = boundary_x(mean_cps), var_breaks = boundary_x(var_cps)
  )
}

y_limits <- function(y, is_fp) {
  if (is_fp) return(c(-0.05, 1.05))
  span <- max(max(y) - min(y), 1e-9)
  c(min(y) - 0.10 * span, max(y) + 0.15 * span)
}

panel_plot <- function(df, fit, spec, title, is_fp, title_size = 12, tag_x = 0.02) {
  color <- spec$color
  p <- ggplot(df, aes(WY, value))
  if (nrow(fit$variance) > 0) {
    p <- p + geom_rect(
      data = fit$variance,
      aes(xmin = xmin, xmax = xmax, ymin = mean - sd, ymax = mean + sd),
      inherit.aes = FALSE, fill = color, alpha = 0.18
    )
  }
  breaks <- c(fit$mean_breaks, fit$var_breaks)
  if (length(breaks) > 0) {
    p <- p + geom_vline(xintercept = breaks, linetype = "dashed", linewidth = 0.4, alpha = 0.6)
  }
  if (nrow(fit$mean) > 0) {
    p <- p + geom_segment(
      data = fit$mean, aes(x = x0, xend = x1, y = mean, yend = mean),
      inherit.aes = FALSE, color = color, linewidth = 1
    )
  }
  p +
    geom_point(shape = 21, size = 3, fill = color, color = "black", stroke = 0.6) +
    scale_x_continuous(breaks = scales::breaks_width(2), expand = expansion(add = 0.6)) +
    scale_y_continuous(expand = expansion(0), breaks = function(l) {
      b <- scales::breaks_pretty(5)(l)
      if (isTRUE(spec$allow_negative)) b else b[b >= 0 & b <= 1e9]
    }) +
    coord_cartesian(ylim = y_limits(df$value, is_fp), clip = "on") +
    labs(x = NULL, y = spec$ylab, title = title) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(size = title_size, hjust = 0.5),
      plot.tag = element_text(size = 13),
      plot.tag.location = "plot",
      plot.tag.position = c(tag_x, 1),
      plot.margin = margin(t = 5.5, r = 5.5, b = 5.5, l = 16),
      axis.text = element_text(color = "black"),
      panel.grid = element_blank()
    )
}

fit_records <- function(df, fit, cam, var, s) {
  bind_rows(
    df %>% transmute(type = "series", camera = cam, variable = var, season = s, WY, value),
    if (length(c(fit$mean_breaks, fit$var_breaks)) > 0) {
      data.frame(
        type = "breakpoint", camera = cam, variable = var, season = s,
        method = rep(c("mean", "variance"), c(length(fit$mean_breaks), length(fit$var_breaks))),
        bp_year = c(fit$mean_breaks, fit$var_breaks)
      )
    },
    if (nrow(fit$mean) > 0) {
      fit$mean %>% transmute(
        type = "mean_segment", camera = cam, variable = var, season = s,
        segment_id = segment, segment_start_year = x0, segment_end_year = x1, n, mean
      )
    },
    if (nrow(fit$variance) > 0) {
      fit$variance %>% transmute(
        type = "variance_segment", camera = cam, variable = var, season = s,
        segment_id = segment, segment_start_year = xmin, segment_end_year = xmax, n, mean, sd
      )
    }
  )
}

results <- list()

for (var in names(variables)) {
  spec <- variables[[var]]
  for (i in seq_len(nrow(cameras))) {
    cam <- cameras$camera[i]

    df <- annual[[var]] %>% filter(camera == cam) %>% arrange(WY)
    fit <- analyze_series(df$WY, df$value)
    panels <- list(panel_plot(df, fit, spec, "Annual", is_fp = var == "fp", title_size = 14, tag_x = 0.01))
    results[[length(results) + 1]] <- fit_records(df, fit, cam, var, 0)

    for (s in 1:4) {
      df <- series[[var]] %>% filter(camera == cam, Season == s) %>% arrange(WY)
      fit <- analyze_series(df$WY, df$value)
      panels[[s + 1]] <- panel_plot(df, fit, spec, season_labels[s], is_fp = var == "fp")
      results[[length(results) + 1]] <- fit_records(df, fit, cam, var, s)
    }

    figure <- wrap_plots(panels, design = "AA\nBC\nDE", heights = c(0.75, 0.65, 0.65)) +
      plot_annotation(
        title = sprintf("%s Change-Points at %s (C%d)", spec$title, cameras$name[i], cam),
        tag_levels = "a", tag_suffix = ")",
        theme = theme(
          plot.title = element_text(size = 18, hjust = 0.5, margin = margin(b = 20)),
          plot.margin = margin(t = 19, r = 5.5, b = 20, l = 5.5)
        )
      )

    canvas <- ggdraw(patchworkGrob(figure))
    if (var == "fp") canvas <- canvas + draw_label("*GF", x = 0.99, y = 0.012, hjust = 1, vjust = 0, size = 12)

    file <- file.path(out_dir, sprintf("%s_cpd_c%d.png", var, cam))
    ggsave(file, canvas, width = 11, height = 11, dpi = 300, bg = "white", device = ragg::agg_png)
    cat(sprintf("saved %s\n", basename(file)))
  }
}

DECEMBER <- 12
december_fp <- fp_daily %>%
  filter(!is.na(value), as.integer(format(date, "%m")) == 12) %>%
  mutate(WY = water_year(date)) %>%
  group_by(camera, WY) %>%
  summarise(n = n(), value = mean(value), .groups = "drop") %>%
  filter(n / 31 >= MIN_COVERAGE_MEAN, WY >= START_WY, WY <= END_WY)
for (i in seq_len(nrow(cameras))) {
  cam <- cameras$camera[i]
  df <- december_fp %>% filter(camera == cam) %>% arrange(WY)
  fit <- analyze_series(df$WY, df$value)
  results[[length(results) + 1]] <- fit_records(df, fit, cam, "fp", DECEMBER)
}

grace_file <- list.files(file.path(root, "Data"), pattern = "grace", full.names = TRUE, ignore.case = TRUE)[1]
grace_raw <- read.csv(grace_file, fileEncoding = "UTF-8-BOM", check.names = FALSE)
grace_obs <- data.frame(date = as.Date(substr(grace_raw[[1]], 1, 10)), value = grace_raw[[2]]) %>%
  mutate(month = as.Date(format(date, "%Y-%m-01"))) %>%
  group_by(month) %>%
  summarise(value = mean(value), .groups = "drop")
grace_months <- data.frame(month = seq(min(grace_obs$month), max(grace_obs$month), by = "month")) %>%
  left_join(grace_obs, by = "month")
grace_months$value <- zoo::na.approx(grace_months$value, maxgap = 2, na.rm = FALSE)
grace_monthly <- grace_months %>%
  filter(!is.na(value)) %>%
  transmute(date = month, value, WY = water_year(month), Season = season_of(month)) %>%
  filter(WY >= START_WY, WY <= END_WY)
season_months <- c(4, 3, 3, 2)
grace_annual <- grace_monthly %>%
  group_by(WY) %>%
  summarise(n = n(), value = mean(value), .groups = "drop") %>%
  filter(n >= 9) %>%
  arrange(WY)
grace_seasonal <- grace_monthly %>%
  group_by(WY, Season) %>%
  summarise(n = n(), value = mean(value), .groups = "drop") %>%
  filter(n / season_months[Season] >= 0.75)

grace_spec <- list(title = "Terrestrial Water Storage", ylab = "TWS Anomaly (cm)", color = "saddlebrown", allow_negative = TRUE)
grace_fit <- analyze_series(grace_annual$WY, grace_annual$value)
grace_panels <- list(panel_plot(grace_annual, grace_fit, grace_spec, "Annual", is_fp = FALSE, title_size = 14, tag_x = 0.01))
results[[length(results) + 1]] <- fit_records(grace_annual, grace_fit, 0, "grace", 0)
for (s in 1:4) {
  df <- grace_seasonal %>% filter(Season == s) %>% arrange(WY)
  fit <- analyze_series(df$WY, df$value)
  grace_panels[[s + 1]] <- panel_plot(df, fit, grace_spec, season_labels[s], is_fp = FALSE)
  results[[length(results) + 1]] <- fit_records(df, fit, 0, "grace", s)
}
grace_figure <- wrap_plots(grace_panels, design = "AA\nBC\nDE", heights = c(0.75, 0.65, 0.65)) +
  plot_annotation(
    title = "Regional Terrestrial Water Storage Change-Points",
    tag_levels = "a", tag_suffix = ")",
    theme = theme(
      plot.title = element_text(size = 18, hjust = 0.5, margin = margin(b = 20)),
      plot.margin = margin(t = 19, r = 5.5, b = 20, l = 5.5)
    )
  )
ggsave(file.path(out_dir, "grace_cpd.png"), ggdraw(patchworkGrob(grace_figure)), width = 11, height = 11, dpi = 300, bg = "white", device = ragg::agg_png)
cat("saved grace_cpd.png\n")

write.csv(bind_rows(results), file.path(root, "Data", "permutation_cpd_results.csv"), row.names = FALSE)
