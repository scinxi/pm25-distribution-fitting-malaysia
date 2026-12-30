# PM2.5 distribution fitting: Method of Moments (MoM) vs Maximum Likelihood (MLE)
#
# Fits 5 distributions to daily PM2.5 readings at each station, then compares
# them with AIC, BIC, Kolmogorov-Smirnov (KS) and Anderson-Darling (AD) tests.
#
# Run on the sample:      Rscript pm25_distribution_fitting.R
# Run on your own file:   Rscript pm25_distribution_fitting.R input.csv output_folder
# The CSV needs these columns: Location, DateTime, PM25

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(fitdistrplus)  # MLE
  library(goftest)       # Anderson-Darling test
})

args       <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(args) >= 1) args[1] else "data/pm25_sample.csv"
output_dir <- if (length(args) >= 2) args[2] else "output_sample"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Load data ------------------------------------------------------------

pm25 <- read.csv(input_file) |>
  filter(!is.na(PM25), PM25 > 0)
stations <- sort(unique(pm25$Location))
cat("Loaded", nrow(pm25), "readings from", length(stations), "stations\n")

# ---- 2. Estimate parameters --------------------------------------------------
# Parameters are always calculated from the data, never typed in by hand.

fit_mom <- function(x) {
  m <- mean(x)
  v <- var(x)
  weibull_shape <- (m / sqrt(v))^1.086   # standard approximation
  list(
    Normal      = c(mean = m, sd = sqrt(v)),
    Lognormal   = c(meanlog = log(m^2 / sqrt(v + m^2)), sdlog = sqrt(log(1 + v / m^2))),
    Gamma       = c(shape = m^2 / v, rate = m / v),
    Weibull     = c(shape = weibull_shape, scale = m / gamma(1 + 1 / weibull_shape)),
    Exponential = c(rate = 1 / m)
  )
}

fit_mle <- function(x) {
  codes <- c(Normal = "norm", Lognormal = "lnorm", Gamma = "gamma",
             Weibull = "weibull", Exponential = "exp")
  lapply(codes, function(code) fitdist(x, code)$estimate)
}

# ---- 3. Score each fitted distribution ---------------------------------------

r_names <- c(Normal = "norm", Lognormal = "lnorm", Gamma = "gamma",
             Weibull = "weibull", Exponential = "exp")

score_fit <- function(x, dist, params) {
  dens   <- paste0("d", r_names[[dist]])
  cdf    <- paste0("p", r_names[[dist]])
  p      <- as.list(params)
  loglik <- sum(do.call(dens, c(list(x), p, log = TRUE)))
  k      <- length(params)
  # Repeated readings trigger a harmless "ties" warning in ks.test
  ks <- suppressWarnings(do.call(ks.test, c(list(x, cdf), p)))
  ad <- do.call(ad.test, c(list(x, cdf), p))
  data.frame(
    Param1 = params[[1]],
    Param2 = if (k == 2) params[[2]] else NA,
    LogLik = loglik,
    AIC    = 2 * k - 2 * loglik,
    BIC    = k * log(length(x)) - 2 * loglik,
    KS_stat = unname(ks$statistic), KS_p = ks$p.value,
    AD_stat = unname(ad$statistic), AD_p = ad$p.value
  )
}

results <- bind_rows(lapply(stations, function(st) {
  x    <- pm25$PM25[pm25$Location == st]
  fits <- list(MoM = fit_mom(x), MLE = fit_mle(x))
  bind_rows(lapply(names(fits), function(method) {
    bind_rows(lapply(names(fits[[method]]), function(dist) {
      cbind(Station = st, n = length(x), Distribution = dist, Method = method,
            score_fit(x, dist, fits[[method]][[dist]]))
    }))
  }))
}))

# ---- 4. Summary tables -------------------------------------------------------

best <- results |>
  group_by(Station) |>
  slice_min(AIC, n = 1, with_ties = FALSE) |>
  ungroup()

mom_vs_mle <- results |>
  dplyr::select(Station, Distribution, Method, AIC) |>
  pivot_wider(names_from = Method, values_from = AIC, names_prefix = "AIC_") |>
  mutate(AIC_gain_from_MLE = AIC_MoM - AIC_MLE)

save_table <- function(df, name) {
  df <- mutate(df, across(where(is.numeric), \(v) round(v, 4)))
  write.csv(df, file.path(output_dir, name), row.names = FALSE)
}
save_table(arrange(results, Station, AIC), "all_model_scores.csv")
save_table(best, "best_model_per_station.csv")
save_table(mom_vs_mle, "mom_vs_mle_aic.csv")

cat("\nBest model per station (lowest AIC):\n")
print(as.data.frame(best[, c("Station", "n", "Distribution", "Method", "AIC", "KS_p", "AD_p")]),
      digits = 5)
cat("\nAIC gain from MLE over MoM, Lognormal:\n")
print(as.data.frame(filter(mom_vs_mle, Distribution == "Lognormal")), digits = 6)

# ---- 5. Charts ---------------------------------------------------------------

dist_colors <- c(Lognormal = "#D55E00", Gamma = "#0072B2", Weibull = "#009E73",
                 Normal = "#CC79A7", Exponential = "#7F7F7F")

curves <- bind_rows(lapply(stations, function(st) {
  x_max <- quantile(pm25$PM25[pm25$Location == st], 0.995)
  grid  <- seq(0.1, x_max, length.out = 400)
  rows  <- filter(results, Station == st, Method == "MLE")
  bind_rows(lapply(seq_len(nrow(rows)), function(i) {
    p <- na.omit(c(rows$Param1[i], rows$Param2[i]))
    dens <- switch(rows$Distribution[i],
      Normal      = dnorm(grid, p[1], p[2]),
      Lognormal   = dlnorm(grid, p[1], p[2]),
      Gamma       = dgamma(grid, shape = p[1], rate = p[2]),
      Weibull     = dweibull(grid, shape = p[1], scale = p[2]),
      Exponential = dexp(grid, p[1]))
    data.frame(Location = st, x = grid, Density = dens, Distribution = rows$Distribution[i])
  }))
})) |>
  mutate(Distribution = factor(Distribution, levels = names(dist_colors)))

p1 <- ggplot() +
  geom_histogram(data = pm25, aes(PM25, after_stat(density)), binwidth = 3,
                 boundary = 0, fill = "grey85", color = "white") +
  geom_line(data = curves, aes(x, Density, color = Distribution, linewidth = Distribution)) +
  facet_wrap(~Location, ncol = 2) +
  coord_cartesian(xlim = c(0, 80)) +
  scale_color_manual(values = dist_colors) +
  scale_linewidth_manual(values = c(Lognormal = 1.3, Gamma = 0.6, Weibull = 0.6,
                                    Normal = 0.6, Exponential = 0.6)) +
  labs(title = "Fitted distributions for daily PM2.5 (MLE)",
       subtitle = "Axis cut at 80 so the main shape is readable; higher haze days are not shown",
       x = "PM2.5 (\u00b5g/m\u00b3)", y = "Density") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"),
        plot.background = element_rect(fill = "white", color = NA))
ggsave(file.path(output_dir, "fitted_distributions.png"), p1, width = 10, height = 10, dpi = 150)

p2 <- mom_vs_mle |>
  filter(Distribution == "Lognormal") |>
  ggplot(aes(AIC_gain_from_MLE, reorder(Station, AIC_gain_from_MLE))) +
  geom_col(fill = "#D55E00", width = 0.6) +
  geom_text(aes(label = round(AIC_gain_from_MLE)), hjust = -0.25) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = "How much MLE improved the Lognormal fit",
       x = "AIC points better than Method of Moments", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank(),
        plot.background = element_rect(fill = "white", color = NA))
ggsave(file.path(output_dir, "mle_vs_mom_lognormal.png"), p2, width = 8, height = 4, dpi = 150)

cat("\nSaved 3 tables and 2 charts to", output_dir, "\n")
