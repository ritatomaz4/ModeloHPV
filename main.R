# ==============================================================================
# main.R
# Ponto de entrada do modelo HPV — Portugal Continental.
#
# Corre tres cenarios e produz um ficheiro HTML interactivo com todos os graficos.
#
# Cenarios:
#   S1 — Status quo (vacinacao de rotina + rastreio actual, sem intervencoes adicionais)
#   S2 — Estrategia HPV 2026 (rotina + catch-up alargado a partir de 2026)
#   S3 — Estrategia S2 + reforco progressivo do rastreio (cobertura 57% -> 70%)
#
# Output: modelo_hpv.html (na pasta de trabalho)
# ==============================================================================

rm(list = ls())
graphics.off()

library(deSolve)
library(tidyverse)
library(plotly)
library(htmlwidgets)
library(htmltools)

source("inputs.R")
source("model.R")
source("outputs.R")

# Construir a matriz de mistura e a lista de parametros
C <- build_C_proporcional(nage, pop_f, pop_m, c_f, c_m)
p <- build_params(C)

# Horizonte temporal: 2018 (baseline) a 2050
times <- seq(2018, 2050, by = 1)


# ==============================================================================
# CENARIO 1 — Status quo
# Vacinacao de rotina (feminina desde 2018; masculina a partir de 2020).
# Rastreio citologico com cobertura de 57%, idades 25-64.
# ==============================================================================

out <- ode(y = init, times = times, func = modelo_hpv, parms = p) |>
  as.data.frame()
colnames(out) <- c("time", build_colnames(ages))

agg          <- aggregate_results(out, ages, p)
agg$scenario <- "S1: Status quo"


# ==============================================================================
# CENARIO 2 — Estrategia HPV 2026
# Adiciona catch-up de vacinacao a partir de 2026.
# (parametros e calendario definidos em scenario_2.R)
# ==============================================================================

source("scenario_2.R")
agg_s2$scenario <- "S2: HPV Strategy 2026"


# ==============================================================================
# CENARIO 3 — Vacinacao S2 + reforco do rastreio
# Catch-up identico ao S2 mais aumento progressivo da cobertura de rastreio.
# (parametros definidos em scenario_3.R)
# ==============================================================================

source("scenario_3.R")
agg_s3$scenario <- "S3: Vaccination + Screening"


# ==============================================================================
# GRAFICOS INDIVIDUAIS POR CENARIO
# ==============================================================================

w1_comp  <- plot_compartments(agg)
w1_bruta <- plot_incidence_crude(agg)
w1_asr   <- plot_incidence_asr(agg)

w2_comp  <- plot_compartments(agg_s2)
w2_bruta <- plot_incidence_crude(agg_s2)
w2_asr   <- plot_incidence_asr(agg_s2)

w3_comp  <- plot_compartments(agg_s3)
w3_bruta <- plot_incidence_crude(agg_s3)
w3_asr   <- plot_incidence_asr(agg_s3)


# ==============================================================================
# GRAFICOS DE COMPARACAO S1 vs S2 vs S3
# ==============================================================================

cores <- c(
  "S1: Status quo"              = "#e63946",
  "S2: HPV Strategy 2026"       = "#457b9d",
  "S3: Vaccination + Screening" = "#2a9d8f"
)

agg_comp <- rbind(agg, agg_s2, agg_s3)

# Dados observados de incidencia ASR (RON 2025)
obs <- data.frame(
  ano = c(2018, 2019, 2020, 2021, 2022),
  inc = c(10.3,  9.1,  8.1,  9.9,  9.8)
)

# Comparacao — taxa bruta
w_comp_bruta <- plot_ly()
for (scen in unique(agg_comp$scenario)) {
  d <- agg_comp[agg_comp$scenario == scen, ]
  w_comp_bruta <- w_comp_bruta |> add_trace(
    x = d$time, y = d$incCCU_100k,
    type = "scatter", mode = "lines", name = scen,
    line = list(color = cores[scen], width = 2.5)
  )
}
w_comp_bruta <- w_comp_bruta |>
  add_segments(x = 2018, xend = 2050, y = 4, yend = 4,
               line = list(color = "grey", dash = "dash", width = 1.5),
               name = "Limiar WHO (4/100k)") |>
  layout(
    title     = list(text = "S1 vs S2 vs S3 — Incidencia CCU (taxa bruta)", x = 0.5),
    yaxis     = list(title = "por 100 000 mulheres-ano", rangemode = "tozero"),
    xaxis     = list(title = "Ano"),
    hovermode = "x unified"
  )

# Comparacao — ASR com dados observados
w_comp_asr <- plot_ly()
for (scen in unique(agg_comp$scenario)) {
  d <- agg_comp[agg_comp$scenario == scen, ]
  w_comp_asr <- w_comp_asr |> add_trace(
    x = d$time, y = d$incCCU_asr,
    type = "scatter", mode = "lines", name = scen,
    line = list(color = cores[scen], width = 2.5)
  )
}
w_comp_asr <- w_comp_asr |>
  add_trace(data = obs, x = ~ano, y = ~inc,
            type = "scatter", mode = "markers",
            name = "Observado — RON 2025",
            marker = list(color = "black", size = 9,
                          line = list(color = "white", width = 1.5))) |>
  add_segments(x = 2018, xend = 2050, y = 4, yend = 4,
               line = list(color = "grey", dash = "dash", width = 1.5),
               name = "Limiar WHO (4/100k)") |>
  layout(
    title     = list(text = "S1 vs S2 vs S3 — Incidencia CCU (ASR ESP2013)", x = 0.5),
    yaxis     = list(title = "por 100 000 (ASR ESP2013)", rangemode = "tozero"),
    xaxis     = list(title = "Ano"),
    hovermode = "x unified"
  )


# ==============================================================================
# VALIDACAO DEMOGRAFICA — Populacao do modelo vs Projecoes INE
# ==============================================================================

w_pop_ine <- plot_population_vs_ine(agg)


# ==============================================================================
# CONSTRUCAO DO HTML FINAL
# ==============================================================================

combined <- browsable(tagList(

  tags$h1("Modelo HPV — Portugal Continental",
          style = "font-family:Arial;text-align:center;color:#222;margin-top:40px"),

  # Nota sobre condicoes iniciais
  tags$div(
    style = paste0("font-family:Arial;font-size:13px;color:#555;",
                   "max-width:900px;margin:10px auto 30px;",
                   "background:#f8f9fa;border-left:4px solid #457b9d;",
                   "padding:12px 18px;border-radius:4px"),
    tags$b("Condicoes iniciais (t = 2018): "),
    sprintf("CIN23f = %d (528 / prog_CIN23_CCU); ", sum(CIN23f_0)),
    sprintf("CIN1f = %d (balanco de fluxos); ",      sum(CIN1f_0)),
    sprintf("If = %d (balanco de fluxos); ",          sum(If_0)),
    sprintf("CCUf = %d (obitos / mu_CCU); ",          sum(CCUf_0)),
    sprintf("Rf = %d; Rm = %d (pragmatico: residual x imm_prev).",
            sum(Rf_0), sum(Rm_0))
  ),

  tags$hr(style = "margin:20px 0"),

  # ---- Cenario 1 ----
  tags$h2("Cenario 1 — Status quo",
          style = "font-family:Arial;text-align:center;color:#333;margin-top:30px"),
  tags$h3("Compartimentos",
          style = "font-family:Arial;text-align:center;color:#666"),
  w1_comp,
  tags$h3("Incidencia CCU — taxa bruta",
          style = "font-family:Arial;text-align:center;color:#666"),
  w1_bruta,
  tags$h3("Incidencia CCU — padronizada ESP2013",
          style = "font-family:Arial;text-align:center;color:#666"),
  w1_asr,
  tags$hr(style = "margin:40px 0"),

  # ---- Cenario 2 ----
  tags$h2("Cenario 2 — Estrategia HPV 2026",
          style = "font-family:Arial;text-align:center;color:#333"),
  tags$h3("Compartimentos",
          style = "font-family:Arial;text-align:center;color:#666"),
  w2_comp,
  tags$h3("Incidencia CCU — taxa bruta",
          style = "font-family:Arial;text-align:center;color:#666"),
  w2_bruta,
  tags$h3("Incidencia CCU — padronizada ESP2013",
          style = "font-family:Arial;text-align:center;color:#666"),
  w2_asr,
  tags$hr(style = "margin:40px 0"),

  # ---- Cenario 3 ----
  tags$h2("Cenario 3 — Vacinacao S2 + Reforco do Rastreio",
          style = "font-family:Arial;text-align:center;color:#333"),
  tags$h3("Compartimentos",
          style = "font-family:Arial;text-align:center;color:#666"),
  w3_comp,
  tags$h3("Incidencia CCU — taxa bruta",
          style = "font-family:Arial;text-align:center;color:#666"),
  w3_bruta,
  tags$h3("Incidencia CCU — padronizada ESP2013",
          style = "font-family:Arial;text-align:center;color:#666"),
  w3_asr,
  tags$hr(style = "margin:40px 0"),

  # ---- Comparacao ----
  tags$h2("Comparacao S1 vs S2 vs S3",
          style = "font-family:Arial;text-align:center;color:#333"),
  tags$h3("Incidencia CCU — taxa bruta",
          style = "font-family:Arial;text-align:center;color:#666"),
  w_comp_bruta,
  tags$h3("Incidencia CCU — padronizada ESP2013 + dados RON",
          style = "font-family:Arial;text-align:center;color:#666"),
  w_comp_asr,
  tags$hr(style = "margin:40px 0"),

  # ---- Validacao demografica ----
  tags$h2("Validacao demografica — Populacao do modelo vs Projecoes INE",
          style = "font-family:Arial;text-align:center;color:#333"),
  tags$p(
    paste0("Cenario S1. Linha tracejada = cenario Central INE. ",
           "Linha ponteada = cenario Sem migracoes INE. ",
           "Ponto 2018 = populacao residente INE (baseline do modelo)."),
    style = paste0("font-family:Arial;font-size:12px;color:#777;",
                   "text-align:center;max-width:800px;margin:0 auto 10px")
  ),
  w_pop_ine

))

output_path <- file.path(getwd(), "modelo_hpv.html")
save_html(combined, output_path)
message("Guardado em: ", output_path)
