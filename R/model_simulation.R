## access ODE model uncertainty based on experimentally measured r for Appendix I

# shared by all treatments
SIM_FIXED <- c(Kw = 50, Kv = 50, avw = 1.3, awv = 0.35, nwp = 0.08, nvp = 0.08, ew = 0.1, ev = 0.1, m = 0.1)

# predator-specific attack rates + starting predator density
SIM_PRED <- list(
  Control = c(dvp = 0,     dwp = 0,    P0 = 0),
  Tetra   = c(dvp = 0.02,  dwp = 0.08, P0 = 2),
  Glauc   = c(dvp = 0.025, dwp = 0.12, P0 = 2),
  P.cau   = c(dvp = 0.1,   dwp = 0.12, P0 = 2)
)

# LV competition between the 2 prey + type II functional response
chlamy_pred_ode <- function(t, y, p) {
  with(as.list(c(y, p)), {
    denom <- 1 + dvp * nvp * V + dwp * nwp * W
    dW <- rw * W * (1 - W / Kw - awv * V / Kw) - dwp * W * P / denom
    dV <- rv * V * (1 - V / Kv - avw * W / Kv) - dvp * V * P / denom
    dP <- (ev * dvp * V * P + ew * dwp * W * P) / denom - m * P
    list(c(dW, dV, dP))
  })
}

# one run per treatment x r draw; same r draws reused in every treatment
run_sims <- function(rw, rv, times) {
  bind_rows(lapply(names(SIM_PRED), function(trt) {
    bind_rows(lapply(seq_along(rw), function(i) {
      p   <- c(SIM_FIXED, SIM_PRED[[trt]], rw = rw[i], rv = rv[i])
      out <- ode(c(W = 10, V = 10, P = p[["P0"]]), times, chlamy_pred_ode, p)
      data.frame(out, Trt = trt, draw = i)
    }))
  }))
}

# run the simulations ----------
set.seed(1)
n_draws <- 100
times <- seq(0, 15, by = 0.5)

# mean and SD of r in the predator-free controls (all temperatures pooled)
chlamy_r_stats <- chlamy_r %>% dplyr::filter(Trt == "Control") %>% 
  group_by(Strain) %>%
  dplyr::summarise(mean = mean(r, na.rm = TRUE), sd = sd(r, na.rm = TRUE))

# draw r for each strain (replaces rw and rv from the parameter table)
rw <- rnorm(n_draws, chlamy_r_stats$mean[chlamy_r_stats$Strain == "WT-mNG"], chlamy_r_stats$sd[chlamy_r_stats$Strain == "WT-mNG"])
rv <- rnorm(n_draws, chlamy_r_stats$mean[chlamy_r_stats$Strain == "VFL1-1"], chlamy_r_stats$sd[chlamy_r_stats$Strain == "VFL1-1"])
stopifnot(length(rw) == n_draws, length(rv) == n_draws, all(rw > 0), all(rv > 0))

sims <- run_sims(rw, rv, times) %>% 
  dplyr::mutate(Freq = V/(W + V), Trt = factor(Trt, levels = names(SIM_PRED)))

# long format for the density panel
sims_dens <- bind_rows(
  data.frame(sims[c("Trt", "draw", "time")], Strain = "WT-mNG", Dens = sims$W),
  data.frame(sims[c("Trt", "draw", "time")], Strain = "VFL1-1", Dens = sims$V)
) %>% dplyr::mutate(Strain = factor(Strain, levels = STRAIN_LEVELS))

# deterministic model output (Fig 2a-b) on the same 0-15 day window, for the overlay
model_pred_15 <- model_pred %>% dplyr::filter(t <= 15) %>%
  dplyr::mutate(Trt = factor(Trt, levels = names(SIM_PRED)), Strain = factor(Strain, levels = STRAIN_LEVELS))
model_pred_15_vfl <- dplyr::filter(model_pred_15, Strain == "VFL1-1")