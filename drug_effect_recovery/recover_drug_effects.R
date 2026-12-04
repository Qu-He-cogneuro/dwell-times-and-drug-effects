#!/usr/bin/env Rscript
# Which drug effects on effort and delay discounting can the design recover?
#
# Public data of Erfanian Abdoust et al. (2024, PLOS Biology): 62 participants,
# three within-person sessions (placebo, haloperidol, biperiden), each with a
# delay-discounting and an effort-discounting choice task.
#
#   1. Design audit: what the release contains.
#   2. Held-out prediction: fit each session on odd trials, score even trials,
#      with placebo parameters carried over or with session-specific ones.
#   3. Parameter recovery under every participant's actual trial sequence:
#      simulate choices from known parameters and drug shifts, refit, correlate.
#
# Usage:   Rscript recover_drug_effects.R   (after ./get_data.sh)
# Data:    OSF_DATA_DIR, default data/osfstorage/ next to this script
# Output:  results/  aggregate tables
#          figures/  aggregate figure
#          derived/  trial- and participant-level tables (git-ignored, never shared)

suppressPackageStartupMessages(library(data.table))
set.seed(20260909)

script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
})
raw <- Sys.getenv("OSF_DATA_DIR", file.path(script_dir, "data", "osfstorage"))
derived <- file.path(script_dir, "derived")
results <- file.path(script_dir, "results")
figures <- file.path(script_dir, "figures")
for (d in c(derived, results, figures)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(file.path(raw, "Behavioural Data"))) stop("OSF files not found in ", raw, "; run ./get_data.sh first.")

# ---------------------------------------------------------------------------
# 1. Design audit
# ---------------------------------------------------------------------------
delay <- readRDS(file.path(raw, "Behavioural Data", "Delay Discounting Task", "Choice_Data_Delay.rds"))
effort <- readRDS(file.path(raw, "Behavioural Data", "Effort Discounting Task", "Choice_Data_Effort.rds"))
setDT(delay); setDT(effort)
delay[, `:=`(Left_reward = as.numeric(Left_reward), Right_reward = as.numeric(Right_reward))]
effort[, Choice_RT_seconds := suppressWarnings(as.numeric(Choice_RT))]
fwrite(delay, file.path(derived, "delay_trials_clean.csv"))
fwrite(effort, file.path(derived, "effort_trials_clean.csv"))

audit <- rbindlist(list(
  data.table(task = "delay", rows = nrow(delay), participants = uniqueN(delay$ID), sessions = uniqueN(delay$Session),
             trials_per_participant_session = median(delay[, .N, by = .(ID, Session)]$N),
             choice_rt_present = sum(is.finite(delay$ChoiceResponseTime)), invalid_trials = NA_integer_,
             action_onset_field = FALSE, participant_fields = "sex only"),
  data.table(task = "effort", rows = nrow(effort), participants = uniqueN(effort$ID), sessions = uniqueN(effort$Session),
             trials_per_participant_session = median(effort[, .N, by = .(ID, Session)]$N),
             choice_rt_present = sum(is.finite(effort$Choice_RT_seconds)), invalid_trials = sum(effort$InvalidTrial == 1, na.rm = TRUE),
             action_onset_field = FALSE, participant_fields = "sex only")
), fill = TRUE)
fwrite(audit, file.path(results, "design_audit.csv"))

load_env <- function(path) { e <- new.env(); load(path, envir = e); e$dataList }
dd <- load_env(file.path(raw, "Behavioural Data", "Delay Discounting Task", "DDT_DataList_FULL.RData"))
ed <- load_env(file.path(raw, "Behavioural Data", "Effort Discounting Task", "EDT_DataList_FULL.RData"))

# ---------------------------------------------------------------------------
# Choice models (maximum likelihood, bounded L-BFGS-B)
# ---------------------------------------------------------------------------
# Delay: hyperbolic value A / (1 + k D), fitted on log k.
# Effort: parabolic value A - k E^2.
# Both: P(choose the larger/harder option) = logistic(beta * value difference),
# where beta (inverse temperature) sets how deterministic choices are.
cond_label <- function(hal, bip) ifelse(hal == 1, "HAL", ifelse(bip == 1, "BIP", "PLC"))
fit_delay <- function(amount_later, delay_later, amount_sooner, y) {
  nll <- function(p) {
    klog <- p[1]; beta <- exp(p[2]); dv <- amount_later / (1 + exp(klog) * delay_later) - amount_sooner
    prob <- pmin(pmax(plogis(beta * dv), 1e-12), 1 - 1e-12)
    val <- -sum(dbinom(y, 1, prob, log = TRUE)); if (is.finite(val)) val else 1e100
  }
  z <- optim(c(-4.5, log(.5)), nll, method = "L-BFGS-B", lower = c(-12, -8), upper = c(3, 3), control = list(maxit = 500))
  c(klog = z$par[1], beta = exp(z$par[2]), convergence = z$convergence)
}
fit_effort <- function(amount_harder, effort_harder, amount_simpler, effort_simpler, y) {
  nll <- function(p) {
    k <- exp(p[1]); beta <- exp(p[2]); dv <- amount_harder - k * effort_harder^2 - (amount_simpler - k * effort_simpler^2)
    prob <- pmin(pmax(plogis(beta * dv), 1e-12), 1 - 1e-12)
    val <- -sum(dbinom(y, 1, prob, log = TRUE)); if (is.finite(val)) val else 1e100
  }
  z <- optim(c(log(.1), log(.5)), nll, method = "L-BFGS-B", lower = c(-8, -8), upper = c(log(5), 3), control = list(maxit = 500))
  c(k = exp(z$par[1]), beta = exp(z$par[2]), convergence = z$convergence)
}

array_rows <- function(dl, s, task) {
  ans <- vector("list", dl$nConditions)
  for (cc in seq_len(dl$nConditions)) {
    idx <- seq_len(dl$Tsubj[cc, s]); lab <- cond_label(dl$cond_HAL[cc, s, idx][1], dl$cond_BIP[cc, s, idx][1])
    if (task == "delay") ans[[cc]] <- data.table(condition = lab, choice = dl$choice[cc, s, idx],
      a1 = dl$amount_later[cc, s, idx], x1 = dl$delay_later[cc, s, idx], a0 = dl$amount_sooner[cc, s, idx])
    else ans[[cc]] <- data.table(condition = lab, choice = dl$choice[cc, s, idx],
      a1 = dl$amount_harder[cc, s, idx], x1 = dl$effort_harder[cc, s, idx],
      a0 = dl$amount_simpler[cc, s, idx], x0 = dl$effort_simpler[cc, s, idx])
  }
  rbindlist(ans)
}

# ---------------------------------------------------------------------------
# 2. Held-out prediction: fit on odd trials, score even trials
# ---------------------------------------------------------------------------
predictive <- list(); empirical <- list(); q <- 0L
for (task in c("delay", "effort")) {
  dl <- if (task == "delay") dd else ed
  for (s in seq_len(dl$nSubjects)) {
    dat <- array_rows(dl, s, task); dat[, within_condition_trial := seq_len(.N), by = condition]
    fits <- list()
    for (lab in c("PLC", "HAL", "BIP")) {
      tr <- dat[condition == lab & within_condition_trial %% 2 == 1]
      fits[[lab]] <- if (task == "delay") fit_delay(tr$a1, tr$x1, tr$a0, tr$choice) else fit_effort(tr$a1, tr$x1, tr$a0, tr$x0, tr$choice)
      q <- q + 1L; empirical[[q]] <- data.table(task = task, subject = s, condition = lab,
                                                parameter = names(fits[[lab]])[1:2], estimate = fits[[lab]][1:2])
    }
    for (lab in c("PLC", "HAL", "BIP")) {
      te <- dat[condition == lab & within_condition_trial %% 2 == 0]
      for (model in c("placebo_carried_over", "session_specific")) {
        p <- fits[[if (model == "placebo_carried_over") "PLC" else lab]]
        if (task == "delay") dv <- te$a1 / (1 + exp(p["klog"]) * te$x1) - te$a0
        else dv <- te$a1 - p["k"] * te$x1^2 - (te$a0 - p["k"] * te$x0^2)
        prob <- pmin(pmax(plogis(p["beta"] * dv), 1e-9), 1 - 1e-9)
        predictive[[length(predictive) + 1L]] <- data.table(task = task, subject = s, condition = lab, model = model, n = nrow(te),
          logloss = -mean(te$choice * log(prob) + (1 - te$choice) * log(1 - prob)), accuracy = mean((prob >= .5) == te$choice))
      }
    }
  }
}
fwrite(rbindlist(empirical), file.path(derived, "empirical_half_fit_parameters.csv"))
pred <- rbindlist(predictive)
fwrite(pred, file.path(derived, "trial_blocked_predictions.csv"))
fwrite(pred[, .(n = sum(n), logloss = weighted.mean(logloss, n), accuracy = weighted.mean(accuracy, n)), by = .(task, condition, model)],
       file.path(results, "held_out_prediction.csv"))

# ---------------------------------------------------------------------------
# 3. Recovery under every participant's actual three-session design
# ---------------------------------------------------------------------------
# Parameters are fitted separately per session and then differenced. This is
# a favourable test: if a drug shift is not recovered here, a selective drug
# effect on that parameter cannot be claimed from these data.
n_rep <- 20L
rec <- list(); rr <- 0L
for (task in c("delay", "effort")) {
  dl <- if (task == "delay") dd else ed
  for (rep in seq_len(n_rep)) {
    one <- list()
    for (s in seq_len(dl$nSubjects)) {
      dat <- array_rows(dl, s, task)
      base1 <- if (task == "delay") rnorm(1, -4.5, .7) else exp(rnorm(1, log(.10), .35))
      base2 <- exp(rnorm(1, log(.55), .35))
      shifts1 <- c(PLC = 0, HAL = rnorm(1, .20, .25), BIP = rnorm(1, -.15, .25))
      shifts2 <- c(PLC = 0, HAL = rnorm(1, -.08, .18), BIP = rnorm(1, .08, .18))
      for (lab in c("PLC", "HAL", "BIP")) {
        z <- dat[condition == lab]
        if (task == "delay") {
          true1 <- base1 + shifts1[lab]; true2 <- base2 * exp(shifts2[lab])
          dv <- z$a1 / (1 + exp(true1) * z$x1) - z$a0
          y <- rbinom(nrow(z), 1, plogis(true2 * dv)); fit <- fit_delay(z$a1, z$x1, z$a0, y)
          est1 <- fit["klog"]
        } else {
          true1 <- base1 * exp(shifts1[lab]); true2 <- base2 * exp(shifts2[lab])
          dv <- z$a1 - true1 * z$x1^2 - (z$a0 - true1 * z$x0^2)
          y <- rbinom(nrow(z), 1, plogis(true2 * dv)); fit <- fit_effort(z$a1, z$x1, z$a0, z$x0, y)
          est1 <- fit["k"]
        }
        one[[length(one) + 1L]] <- data.table(subject = s, condition = lab, true_value = true1, true_beta = true2,
                                              est_value = as.numeric(est1), est_beta = as.numeric(fit["beta"]))
      }
    }
    one <- rbindlist(one)
    wide <- dcast(one, subject ~ condition, value.var = c("true_value", "true_beta", "est_value", "est_beta"))
    pars <- list(
      k_placebo = c("true_value_PLC", "est_value_PLC"),
      beta_placebo = c("true_beta_PLC", "est_beta_PLC"),
      k_shift_haloperidol = c("true_value_HAL", "est_value_HAL", "true_value_PLC", "est_value_PLC"),
      k_shift_biperiden = c("true_value_BIP", "est_value_BIP", "true_value_PLC", "est_value_PLC"),
      beta_shift_haloperidol = c("true_beta_HAL", "est_beta_HAL", "true_beta_PLC", "est_beta_PLC"),
      beta_shift_biperiden = c("true_beta_BIP", "est_beta_BIP", "true_beta_PLC", "est_beta_PLC"))
    for (nm in names(pars)) {
      v <- pars[[nm]]
      if (length(v) == 2) { truth <- wide[[v[1]]]; estimate <- wide[[v[2]]] }
      else { truth <- wide[[v[1]]] - wide[[v[3]]]; estimate <- wide[[v[2]]] - wide[[v[4]]] }
      rr <- rr + 1L; rec[[rr]] <- data.table(task = task, replicate = rep, parameter = nm, r = cor(truth, estimate, use = "complete.obs"),
                                             bias = mean(estimate - truth, na.rm = TRUE), rmse = sqrt(mean((estimate - truth)^2, na.rm = TRUE)))
    }
    # Do errors in k and in beta go together? (correlation of estimation errors)
    for (lab in c("PLC", "HAL", "BIP")) {
      rr <- rr + 1L
      rec[[rr]] <- data.table(task = task, replicate = rep,
        parameter = paste0("k_beta_error_correlation_", c(PLC = "placebo", HAL = "haloperidol", BIP = "biperiden")[[lab]]),
        r = cor(one[condition == lab, est_value - true_value], one[condition == lab, est_beta - true_beta], use = "complete.obs"),
        bias = NA_real_, rmse = NA_real_)
    }
  }
}
rec <- rbindlist(rec); fwrite(rec, file.path(results, "recovery_replicates.csv"))
rec_sum <- rec[, .(replicates = .N, median_r = median(r, na.rm = TRUE), q10_r = quantile(r, .1, na.rm = TRUE),
                   q90_r = quantile(r, .9, na.rm = TRUE), mean_bias = mean(bias, na.rm = TRUE), mean_rmse = mean(rmse, na.rm = TRUE)),
               by = .(task, parameter)]
rec_sum[, recovery := fcase(grepl("error_correlation", parameter), "diagnostic", median_r >= .8, "good",
                            median_r >= .5, "moderate", default = "poor")]
fwrite(rec_sum, file.path(results, "recovery_summary.csv"))

# ---------------------------------------------------------------------------
# 4. Figure: recovery of each parameter (median and 10th-90th percentile of r)
# ---------------------------------------------------------------------------
labels <- c(k_placebo = "k, placebo", beta_placebo = "beta, placebo",
            k_shift_haloperidol = "k shift, haloperidol", k_shift_biperiden = "k shift, biperiden",
            beta_shift_haloperidol = "beta shift, haloperidol", beta_shift_biperiden = "beta shift, biperiden")
png(file.path(figures, "recovery.png"), width = 1600, height = 1000, res = 200)
par(mar = c(4.4, 11, 1.2, 1), mgp = c(2.6, .8, 0))
rows <- rev(names(labels)); y0 <- seq_along(rows)
plot(NA, xlim = c(0, 1), ylim = c(.5, length(rows) + .5), yaxt = "n",
     xlab = "Correlation of true and recovered values (20 replicates)", ylab = "")
abline(v = c(.5, .8), lty = 3, col = "grey50")
axis(2, at = y0, labels = labels[rows], las = 1, cex.axis = .85)
style <- list(effort = list(dy = .16, pch = 19, col = "#2166AC"), delay = list(dy = -.16, pch = 21, col = "#B2182B"))
for (tk in names(style)) {
  z <- rec_sum[task == tk][match(rows, parameter)]; s <- style[[tk]]
  segments(z$q10_r, y0 + s$dy, z$q90_r, y0 + s$dy, lwd = 2, col = s$col)
  points(z$median_r, y0 + s$dy, pch = s$pch, bg = "white", col = s$col, cex = 1.1, lwd = 1.6)
}
legend("topleft", bty = "n", cex = .8, pch = c(19, 21), col = c("#2166AC", "#B2182B"), pt.bg = "white",
       legend = c("Effort discounting", "Delay discounting (k on log scale)"))
invisible(dev.off())

print(audit); print(rec_sum)
