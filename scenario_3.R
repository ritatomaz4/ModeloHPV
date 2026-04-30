# ==============================================================================
# scenario_3.R
# Cenario 3 — Vacinacao expandida (S2) + reforco progressivo do rastreio
#
# Vacinacao: identica ao Cenario 2 (rotina + catch-up a partir de 2026).
#
# Rastreio:
#   - Idades elegiveis alargadas para 25-69 anos (actualizacao do programa
#     nacional, outubro 2024).
#   - Cobertura efectiva aumenta linearmente de 57% (2024) para 70% (2030),
#     permanecendo em 70% dai em diante.
#   - Taxa continua calculada com janela de 5 anos (consistente com S1 e S2).
#
# Requer: inputs.R, model.R, outputs.R, scenario_2.R ja executados (por main.R).
# ==============================================================================

library(deSolve)


# ==============================================================================
# PARAMETROS DO RASTREIO — S3
# ==============================================================================

screen_ages_s3     <- 25:69    # idades elegiveis (alargamento vs 25-64 no S1/S2)

screen_uptake_2024 <- 0.57     # cobertura de rastreio em 2024 (ponto de partida)
screen_uptake_2030 <- 0.70     # cobertura alvo em 2030 (mantida depois)
year_start_ramp    <- 2025     # inicio do aumento progressivo
year_end_ramp      <- 2030     # fim do aumento (valor de plateau atingido)


# ==============================================================================
# FUNCOES AUXILIARES DO RASTREIO — S3
# ==============================================================================

# Devolve a cobertura efectiva de rastreio para o ano t.
# Aumenta linearmente entre year_start_ramp e year_end_ramp.
get_screen_uptake_s3 <- function(t) {
  if (t < year_start_ramp) {
    return(screen_uptake_2024)
  } else if (t >= year_end_ramp) {
    return(screen_uptake_2030)
  } else {
    frac <- (t - year_start_ramp) / (year_end_ramp - year_start_ramp)
    return(screen_uptake_2024 + frac * (screen_uptake_2030 - screen_uptake_2024))
  }
}

# Devolve o vector de taxas continuas de rastreio por idade para o ano t.
get_screen_rates_s3 <- function(p, t) {
  p_screen_t <- numeric(p$nage)
  uptake_t   <- get_screen_uptake_s3(t)
  p_screen_t[ages %in% screen_ages_s3] <- cov_to_rate(uptake_t, window = 5)
  p_screen_t
}


# ==============================================================================
# FUNCAO ODE — S3
# Copia de modelo_hpv com duas alteracoes:
#   1. get_screen_rates_s3 em vez de get_screen_rates (idades + cobertura alteradas)
#   2. get_vaccination_rates_s2 para o catch-up (definido em scenario_2.R)
# As equacoes diferenciais sao identicas ao modelo base.
# ==============================================================================

modelo_hpv_s3 <- function(t, x, p) {

  n <- p$nage

  Sf     <- x[          1 :    n ]
  If     <- x[  (n + 1) : (2*n) ]
  Rf     <- x[ (2*n + 1): (3*n) ]
  Vf     <- x[ (3*n + 1): (4*n) ]
  CIN1f  <- x[ (4*n + 1): (5*n) ]
  CIN23f <- x[ (5*n + 1): (6*n) ]
  CCUf   <- x[ (6*n + 1): (7*n) ]
  Sm     <- x[ (7*n + 1): (8*n) ]
  Im     <- x[ (8*n + 1): (9*n) ]
  Rm     <- x[ (9*n + 1):(10*n) ]
  Vm     <- x[(10*n + 1):(11*n) ]

  Nf <- Sf + If + Rf + Vf + CIN1f + CIN23f + CCUf
  Nm <- Sm + Im + Rm + Vm

  B        <- sum(p$fert * Nf)
  births_f <- numeric(n); births_f[1] <- 0.5 * B
  births_m <- numeric(n); births_m[1] <- 0.5 * B

  # Rastreio com idades e cobertura do S3
  p_screen_t <- get_screen_rates_s3(p, t)

  aging_in <- function(X) p$tau * c(0, X[1:(n - 1)])

  # Vacinacao com catch-up do S2
  vac_t   <- get_vaccination_rates_s2(t, p)
  vac_f_t <- vac_t$vac_f
  vac_m_t <- vac_t$vac_m

  hpv_trans_f <- If + CIN1f + CIN23f
  hpv_trans_m <- Im

  prev_vec <- ifelse(c(Nm, Nf) > 0,
                     c(hpv_trans_m, hpv_trans_f) / c(Nm, Nf), 0)
  lambda   <- p$beta_rho * (p$C %*% prev_vec)
  lambda_m <- lambda[1:n]
  lambda_f <- lambda[(n + 1):(2 * n)]

  # --- Mulheres ---
  dSf <- births_f +
    p$gamma * (1 - p$omega) * If +
    p_screen_t * p$sens * CIN23f -
    lambda_f * Sf - vac_f_t * Sf - p$mu_f * Sf - Sf + aging_in(Sf)

  dIf <- lambda_f * Sf +
    p$rr_reinf * lambda_f * Rf +
    lambda_f * (1 - p$ve) * Vf +
    p$reg_CIN1 * CIN1f -
    p$gamma * If - p$prog_I_CIN1 * If - p$mu_f * If - If + aging_in(If)

  dRf <- p$gamma * p$omega * If -
    p$rr_reinf * lambda_f * Rf - p$mu_f * Rf - Rf + aging_in(Rf)

  dVf <- vac_f_t * Sf -
    lambda_f * (1 - p$ve) * Vf - p$mu_f * Vf - Vf + aging_in(Vf)

  dCIN1f <- p$prog_I_CIN1 * If +
    p$reg_CIN23_CIN1 * CIN23f -
    p$reg_CIN1 * CIN1f - p$prog_CIN1_CIN23 * CIN1f -
    p$mu_f * CIN1f - CIN1f + aging_in(CIN1f)

  dCIN23f <- p$prog_CIN1_CIN23 * CIN1f -
    p$reg_CIN23_CIN1 * CIN23f -
    p_screen_t * p$sens * CIN23f -
    p$prog_CIN23_CCU * CIN23f -
    p$mu_f * CIN23f - CIN23f + aging_in(CIN23f)

  dCCUf <- p$prog_CIN23_CCU * CIN23f -
    p$mu_CCU * CCUf - CCUf + aging_in(CCUf)

  # --- Homens ---
  dSm <- births_m +
    p$gamma * (1 - p$omega) * Im -
    lambda_m * Sm - vac_m_t * Sm - p$mu_m * Sm - Sm + aging_in(Sm)

  dIm <- lambda_m * Sm +
    p$rr_reinf * lambda_m * Rm +
    lambda_m * (1 - p$ve) * Vm -
    p$gamma * Im - p$mu_m * Im - Im + aging_in(Im)

  dRm <- p$gamma * p$omega * Im -
    p$rr_reinf * lambda_m * Rm - p$mu_m * Rm - Rm + aging_in(Rm)

  dVm <- vac_m_t * Sm -
    lambda_m * (1 - p$ve) * Vm - p$mu_m * Vm - Vm + aging_in(Vm)

  list(c(dSf, dIf, dRf, dVf, dCIN1f, dCIN23f, dCCUf,
         dSm, dIm, dRm, dVm))
}


# ==============================================================================
# CORRER O CENARIO 3
# ==============================================================================

out_s3 <- ode(y = init, times = times, func = modelo_hpv_s3, parms = p) |>
  as.data.frame()
colnames(out_s3) <- c("time", build_colnames(ages))

agg_s3          <- aggregate_results(out_s3, ages, p)
agg_s3$scenario <- "S3: Vaccination + Screening"
