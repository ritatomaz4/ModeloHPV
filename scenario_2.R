# ==============================================================================
# scenario_2.R
# Cenario 2 — Estrategia HPV 2026 (DGS, 2025)
#
# Vacinacao de rotina (identica ao S1) mais catch-up alargado a partir de 2026:
#
#   Feminino:  idades 18-26, cobertura de 70% das nao vacinadas, em 2026.
#
#   Masculino: programa escalonado por coorte de nascimento —
#     2026: coortes 2000-2002  (24-26 anos em 2026)
#     2027: coortes 2003-2005  (21-23 anos em 2027)
#     2028: coortes 2006-2007  (19-20 anos em 2028)
#     2029: coorte  2008       (18 anos em 2029)
#     Cobertura: 30% de cada coorte no ano de elegibilidade.
#
# Rastreio: inalterado face ao S1.
#
# Requer: inputs.R, model.R, outputs.R ja executados (por main.R).
# ==============================================================================

library(deSolve)


# ==============================================================================
# PARAMETROS DO CATCH-UP
# ==============================================================================

vac_catchup_cov_f  <- 0.70   # cobertura feminina do catch-up (proporcao das nao vacinadas)
vac_catchup_cov_m  <- 0.30   # cobertura masculina por coorte
vac_catchup_window <- 1      # janela de vacinacao por coorte (1 ano)

catchup_ages_f <- 18:26      # idades elegiveis para catch-up feminino (em 2026)

# Calendario do catch-up masculino: ano -> coortes de nascimento elegiveis
catchup_male_schedule <- list(
  "2026" = 2000:2002,
  "2027" = 2003:2005,
  "2028" = 2006:2007,
  "2029" = 2008:2008
)


# ==============================================================================
# FUNCAO DE VACINACAO — S2
# Substitui get_vaccination_rates durante o cenario 2 e 3.
# Devolve as taxas continuas de vacinacao por idade e sexo para o ano t.
# ==============================================================================

get_vaccination_rates_s2 <- function(t, p) {

  vac_f_t <- numeric(p$nage)
  vac_m_t <- numeric(p$nage)

  # Vacinacao de rotina feminina: 1 dose aos 10 anos, cobertura 90%
  vac_f_t[ages == 10] <- cov_to_rate(0.90)

  # Vacinacao de rotina masculina: arrancou em 2020
  if (t >= 2020) {
    vac_m_t[ages == 10] <- cov_to_rate(0.90)
  }

  # Catch-up feminino: idades 18-26, a partir de 2026
  if (floor(t) >= 2026) {
    rate_f <- cov_to_rate(vac_catchup_cov_f, window = vac_catchup_window)
    vac_f_t[ages %in% catchup_ages_f] <- pmax(
      vac_f_t[ages %in% catchup_ages_f],
      rate_f
    )
  }

  # Catch-up masculino: coorte elegivel no ano corrente
  birth_years_eligible <- catchup_male_schedule[[as.character(floor(t))]]
  if (!is.null(birth_years_eligible)) {
    birth_year     <- floor(t) - ages
    catchup_ages_m <- ages[birth_year %in% birth_years_eligible]
    if (length(catchup_ages_m) > 0) {
      rate_m <- cov_to_rate(vac_catchup_cov_m, window = vac_catchup_window)
      vac_m_t[ages %in% catchup_ages_m] <- pmax(
        vac_m_t[ages %in% catchup_ages_m],
        rate_m
      )
    }
  }

  list(vac_f = vac_f_t, vac_m = vac_m_t)
}


# ==============================================================================
# CORRER O CENARIO 2
# Substitui temporariamente a funcao de vacinacao, corre a ODE e restaura.
# ==============================================================================

# Guardar a funcao de rotina definida em inputs.R
get_vaccination_rates_original <- get_vaccination_rates

# Activar a funcao do S2
get_vaccination_rates <- get_vaccination_rates_s2

# Resolver as equacoes diferenciais com as condicoes iniciais de t = 2018
out_s2 <- ode(y = init, times = times, func = modelo_hpv, parms = p) |>
  as.data.frame()
colnames(out_s2) <- c("time", build_colnames(ages))

# Restaurar a funcao de vacinacao original (para nao afectar codigo posterior)
get_vaccination_rates <- get_vaccination_rates_original


# ==============================================================================
# POS-PROCESSAMENTO
# ==============================================================================

agg_s2          <- aggregate_results(out_s2, ages, p)
agg_s2$scenario <- "S2: HPV Strategy 2026"
