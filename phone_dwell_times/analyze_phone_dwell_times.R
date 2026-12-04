#!/usr/bin/env Rscript
# Phone lock/unlock dwell times in the College Experience Study (CES).
#
# Reads the public Kaggle release (Nepal et al., 2024) and asks:
#   1. Are locked and unlocked episode durations memoryless (exponential), or
#      does the chance of switching depend on how long the state has lasted?
#   2. Do person differences in episode duration persist over time?
#   3. Does the previous day's self-report (PHQ-4, stress, affect) or sleep
#      predict the next day's locked-episode durations within a person?
#
# Usage:   Rscript analyze_phone_dwell_times.R
# Data:    CES_DATA_DIR, default data/kaggle_release/ next to this script
# Output:  results/  aggregate tables
#          figures/  aggregate figure
#          derived/  participant-level intermediates (git-ignored, never shared)

suppressPackageStartupMessages({library(data.table); library(survival)})
set.seed(20260909)

script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
})
release <- Sys.getenv("CES_DATA_DIR", file.path(script_dir, "data", "kaggle_release"))
unlock_dir <- file.path(release, "Raw Sensing", "unlock")
derived <- file.path(script_dir, "derived")
results <- file.path(script_dir, "results")
figures <- file.path(script_dir, "figures")
for (d in c(derived, results, figures)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(unlock_dir)) stop("Unlock logs not found in ", unlock_dir, "; see README.md for the download.")
files <- sort(list.files(unlock_dir, pattern = "^[^.].*\\.csv$", full.names = TRUE))

# ---------------------------------------------------------------------------
# 1. Episodes from the raw unlock logs (cached in derived/ after the first run)
# ---------------------------------------------------------------------------
# Each log row is a timestamped lock (0) or unlock (1) reading. Repeated
# readings of the same state are collapsed, so an episode runs from one state
# change to the next. Gaps longer than six hours are treated as unobserved,
# not as long locked episodes. Up to 5,000 evenly spaced episodes per person
# enter the models; daily summaries use every valid episode.
cache_files <- file.path(derived, c("unlock_file_audit.csv", "episode_sample.csv", "daily_state_summary.csv"))
if (all(file.exists(cache_files))) {
  audits <- fread(cache_files[1])
  ep <- fread(cache_files[2]); ep[, timestamp := as.POSIXct(timestamp, tz = "UTC")]; ep[, start_day := as.IDate(start_day)]
  dy <- fread(cache_files[3]); dy[, start_day := as.IDate(start_day)]
  message("using cached episode tables in derived/")
} else {
  episodes <- list(); audits <- list(); daily <- list()
  for (i in seq_along(files)) {
    x <- fread(files[i], select = c("uid", "date", "data"), showProgress = FALSE)
    n_raw <- nrow(x); x <- x[data %in% c(0, 1) & !is.na(date)]
    x[, timestamp := as.POSIXct(date, tz = "UTC")]; x <- x[!is.na(timestamp)]
    setorder(x, timestamp); x <- x[, .SD[.N], by = timestamp]
    x <- x[seq_len(.N) == 1L | data != shift(data)]
    x[, end := shift(timestamp, type = "lead")]
    x[, duration_sec := as.numeric(end - timestamp, units = "secs")]
    x[, `:=`(uid = sub("\\.csv$", "", basename(files[i])), state = as.integer(data),
             start_day = as.IDate(timestamp), hour = as.integer(format(timestamp, "%H")))]
    x[, prev_duration_sec := shift(duration_sec)]
    x[, valid_episode := is.finite(duration_sec) & duration_sec > 0 & duration_sec <= 6 * 3600]
    valid <- x[valid_episode == TRUE]
    if (nrow(valid)) {
      # Each person's first 70% of episodes (by time) are "early", the rest "late".
      cuttime <- quantile(as.numeric(valid$timestamp), .70, na.rm = TRUE)
      valid[, time_block := ifelse(as.numeric(timestamp) <= cuttime, "early", "late")]
      take <- if (nrow(valid) > 5000) unique(round(seq(1, nrow(valid), length.out = 5000))) else seq_len(nrow(valid))
      episodes[[i]] <- valid[take, .(uid, timestamp, start_day, hour, state, duration_sec, prev_duration_sec, time_block)]
      daily[[i]] <- valid[, .(episodes = .N, total_observed_sec = sum(duration_sec), median_duration_sec = median(duration_sec),
                              median_locked_duration_sec = median(duration_sec[state == 0], na.rm = TRUE),
                              median_unlocked_duration_sec = median(duration_sec[state == 1], na.rm = TRUE),
                              unlock_seconds = sum(duration_sec[state == 1]), locked_seconds = sum(duration_sec[state == 0])),
                          by = .(uid, start_day)]
    }
    audits[[i]] <- data.table(uid = sub("\\.csv$", "", basename(files[i])), raw_rows = n_raw, unique_time_rows = nrow(x),
                              state_changes = max(0, nrow(x) - 1), valid_episodes = nrow(valid),
                              long_or_invalid_gaps = sum(!x$valid_episode, na.rm = TRUE),
                              start = min(x$timestamp, na.rm = TRUE), end = max(x$timestamp, na.rm = TRUE))
    if (i %% 25 == 0) message("processed ", i, "/", length(files), " unlock files")
  }
  audits <- rbindlist(audits, fill = TRUE); ep <- rbindlist(episodes); dy <- rbindlist(daily)
  fwrite(audits, cache_files[1]); fwrite(ep, cache_files[2]); fwrite(dy, cache_files[3])
}
fwrite(audits[, .(participants = .N, raw_rows = sum(raw_rows), unique_time_rows = sum(unique_time_rows),
                  valid_episodes = sum(valid_episodes), gaps_over_6h_or_invalid = sum(long_or_invalid_gaps))],
       file.path(results, "ingestion_totals.csv"))

# ---------------------------------------------------------------------------
# 2. Out-of-time comparison of duration models
# ---------------------------------------------------------------------------
# Fit on each person's early episodes, score the log likelihood of the late ones.
ep <- ep[is.finite(duration_sec) & duration_sec > 0]
ep[, `:=`(sin_hour = sin(2 * pi * hour / 24), cos_hour = cos(2 * pi * hour / 24), log_prev = log1p(prev_duration_sec))]
model_ep <- if (nrow(ep) > 250000) ep[unique(round(seq(1, nrow(ep), length.out = 250000)))] else ep
train <- model_ep[time_block == "early"]; test <- model_ep[time_block == "late"]

exp_rates <- train[, .(rate = 1 / mean(duration_sec)), by = state]
test0 <- merge(test, exp_rates, by = "state")
ll0 <- sum(dexp(test0$duration_sec, rate = test0$rate, log = TRUE))

models <- list(
  weibull_duration = survreg(Surv(duration_sec) ~ factor(state), data = train, dist = "weibull"),
  history_circadian = survreg(Surv(duration_sec) ~ factor(state) * (log_prev + sin_hour + cos_hour),
                              data = train[is.finite(log_prev)], dist = "weibull"),
  history_circadian_person = survreg(Surv(duration_sec) ~ factor(state) * (log_prev + sin_hour + cos_hour) + factor(uid),
                                     data = train[is.finite(log_prev)], dist = "weibull")
)
weib_ll <- function(fit, newdata) {
  ok <- complete.cases(newdata[, .(duration_sec, state, log_prev, sin_hour, cos_hour, uid)])
  nd <- newdata[ok]; mu <- predict(fit, newdata = nd, type = "lp")
  sum(dweibull(nd$duration_sec, shape = 1 / fit$scale, scale = exp(mu), log = TRUE))
}
mc <- data.table(model = "exponential_by_state", n_test = nrow(test0), log_likelihood = ll0,
                 mean_log_score = ll0 / nrow(test0), parameters = 2)
for (nm in names(models)) {
  fit <- models[[nm]]; ll <- weib_ll(fit, test)
  n_ok <- nrow(test[complete.cases(duration_sec, state, log_prev, sin_hour, cos_hour, uid)])
  mc <- rbind(mc, data.table(model = nm, n_test = n_ok, log_likelihood = ll, mean_log_score = ll / n_ok,
                             parameters = length(coef(fit)) + 1))
}
mc[, gain_vs_exponential := mean_log_score - mc[model == "exponential_by_state", mean_log_score]]
fwrite(mc, file.path(results, "duration_model_comparison.csv"))

# Duration shape per state: Weibull shape < 1 means the hazard of switching
# falls the longer the current state has lasted.
shape <- rbindlist(lapply(0:1, function(st) {
  f <- survreg(Surv(duration_sec) ~ 1, data = train[state == st], dist = "weibull")
  data.table(state = st, episode = ifelse(st == 0, "locked", "unlocked"), n = sum(train$state == st),
             weibull_shape = 1 / f$scale, weibull_scale_seconds = exp(coef(f)[1]))
}))
fwrite(shape, file.path(results, "duration_shape_by_state.csv"))

# ---------------------------------------------------------------------------
# 3. Stability of person differences (early vs late block)
# ---------------------------------------------------------------------------
# Requires at least 100 sampled episodes per person, state and block.
ps <- ep[, .(n = .N, median_log_duration = median(log1p(duration_sec))), by = .(uid, state, time_block)]
pw <- dcast(ps[n >= 100], uid + state ~ time_block, value.var = "median_log_duration")
stability <- pw[, .(participants = .N, spearman = cor(early, late, method = "spearman", use = "complete.obs")), by = state]
stability[, episode := ifelse(state == 0, "locked", "unlocked")]
fwrite(ps, file.path(derived, "person_timeblock_summary.csv"))
fwrite(stability, file.path(results, "person_stability.csv"))

# ---------------------------------------------------------------------------
# 4. Strictly lagged day-level predictors
# ---------------------------------------------------------------------------
# Day-d self-report or sleep predicts the median locked-episode duration on
# day d+1; same-day pairs are never used. Predictors are centred on each
# person's own mean; models include person and weekday fixed effects.
ema <- fread(file.path(release, "EMA", "general_ema.csv"), select = c("uid", "day", "pam", "phq4_score", "stress"))
ema[, day := as.IDate(as.character(day), format = "%Y%m%d")]
first_nonmissing <- function(x) { z <- x[is.finite(x)]; if (length(z)) z[1] else NA_real_ }
ema <- ema[, .(pam = first_nonmissing(pam), phq4_score = first_nonmissing(phq4_score), stress = first_nonmissing(stress)),
           by = .(uid, day)]
sleep <- fread(file.path(release, "Sensing", "sensing.csv"), select = c("uid", "day", "sleep_duration"), showProgress = FALSE)
sleep[, day := as.IDate(as.character(day), format = "%Y%m%d")]
lagged <- merge(ema, sleep, by = c("uid", "day"), all = TRUE)
lagged[, outcome_day := day + 1L]
nextday <- dy[, .(nextday_locked_median = median(median_locked_duration_sec[locked_seconds > 0], na.rm = TRUE),
                  nextday_observed_hours = sum(total_observed_sec) / 3600), by = .(uid, outcome_day = start_day)]
lagged <- merge(lagged, nextday, by = c("uid", "outcome_day"))
lagged <- lagged[nextday_observed_hours >= 6 & is.finite(nextday_locked_median)]
for (v in c("pam", "phq4_score", "stress", "sleep_duration")) lagged[, paste0(v, "_within") := get(v) - mean(get(v), na.rm = TRUE), by = uid]
mods <- list()
for (v in c("pam", "phq4_score", "stress", "sleep_duration")) {
  vv <- paste0(v, "_within"); z <- lagged[is.finite(get(vv))]
  if (nrow(z) < 100) next
  f <- lm(as.formula(paste("log1p(nextday_locked_median) ~", vv, "+ factor(uid) + factor(weekdays(outcome_day))")), data = z)
  co <- coef(summary(f))[vv, ]
  mods[[length(mods) + 1L]] <- data.table(predictor = v, n = nrow(z), participants = uniqueN(z$uid),
                                          estimate = co[1], std_error = co[2], t = co[3], p = co[4])
}
mods <- rbindlist(mods, fill = TRUE)
fwrite(mods, file.path(results, "lagged_day_level_predictors.csv"))
fwrite(lagged, file.path(derived, "lagged_analysis_table.csv"))

# ---------------------------------------------------------------------------
# 5. What each release component can and cannot show
# ---------------------------------------------------------------------------
apps <- list.files(file.path(release, "Raw Sensing", "running_apps"), pattern = "^[^.].*\\.csv$")
release_audit <- data.table(
  component = c("unlock", "running_apps", "general_EMA", "COVID_EMA", "daily_sensing"),
  files = c(length(files), length(apps), 1, 1, 1),
  what_it_measures = c("binary phone lock/unlock state", "background-app proxy; 24-person subset",
                       "day-level self-report; used only as a prior-day predictor",
                       "pandemic-specific day-level self-report", "processed daily covariates; no event timing"))
fwrite(release_audit, file.path(results, "release_components.csv"))

# ---------------------------------------------------------------------------
# 6. Figure: survival of late-period episodes against early-period fits
# ---------------------------------------------------------------------------
grid <- 10^seq(0, log10(6 * 3600), length.out = 200)
png(file.path(figures, "dwell_time_survival.png"), width = 1800, height = 820, res = 200)
par(mfrow = c(1, 2), mar = c(4.2, 4.6, 2.4, 1), mgp = c(3.1, .7, 0))
for (st in 0:1) {
  d <- sort(test[state == st, duration_sec])
  s_emp <- 1 - findInterval(grid, d) / length(d); keep <- s_emp > 0
  rate <- exp_rates[state == st, rate]; w <- shape[state == st]
  plot(grid[keep], s_emp[keep], log = "xy", type = "l", lwd = 2.4, col = "black", xlim = range(grid), ylim = c(1e-4, 1),
       xaxt = "n", yaxt = "n", xlab = "Time in current state", ylab = "Episodes still in the state",
       main = sprintf("%s episodes (n = %s)", ifelse(st == 0, "Locked", "Unlocked"), format(length(d), big.mark = ",")),
       font.main = 1, cex.main = 1.05)
  axis(1, at = c(1, 10, 60, 600, 3600, 6 * 3600), labels = c("1 s", "10 s", "1 min", "10 min", "1 h", "6 h"))
  axis(2, at = 10^(0:-4), labels = c("100%", "10%", "1%", "0.1%", "0.01%"), las = 1, cex.axis = .9)
  lines(grid, exp(-rate * grid), lwd = 2, lty = 2, col = "#B2182B")
  lines(grid, exp(-(grid / w$weibull_scale_seconds)^w$weibull_shape), lwd = 2, col = "#2166AC")
  legend("bottomleft", bty = "n", cex = .74, lwd = c(2.4, 2, 2), lty = c(1, 2, 1), col = c("black", "#B2182B", "#2166AC"),
         legend = c("Observed, late period", "Exponential, early-period fit",
                    sprintf("Weibull (shape %.2f), early-period fit", w$weibull_shape)))
}
invisible(dev.off())

print(release_audit); print(mc); print(shape); print(stability); print(mods)
