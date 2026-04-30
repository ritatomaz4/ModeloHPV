# ==============================================================================
# outputs.R
# Funcoes de pos-processamento e visualizacao.
#
# Funcoes exportadas:
#   build_colnames          — nomes de colunas para o data frame de resultados ODE
#   aggregate_results       — agrega o output do solver em metricas epidemiologicas
#   plot_compartments       — subplots de todos os compartimentos
#   plot_incidence_crude    — incidencia CCU bruta (por 100k)
#   plot_incidence_asr      — incidencia CCU padronizada (ASR ESP2013) + observados
#   plot_population_vs_ine  — populacao do modelo vs projecoes INE (3 paineis)
# ==============================================================================


# ==============================================================================
# build_colnames
# Gera o vector de nomes de colunas para o data frame de resultados do solver.
# Formato: <compartimento>_<idade>, e.g. "Sf_0", "CIN23f_45", "Im_30".
# ==============================================================================

build_colnames <- function(ages) {
  comps_f <- c("Sf", "If", "Rf", "Vf", "CIN1f", "CIN23f", "CCUf")
  comps_m <- c("Sm", "Im", "Rm", "Vm")
  c(
    paste0(rep(comps_f, each = length(ages)), "_", rep(ages, times = length(comps_f))),
    paste0(rep(comps_m, each = length(ages)), "_", rep(ages, times = length(comps_m)))
  )
}


# ==============================================================================
# aggregate_results
# Converte o output bruto do solver (matriz de estados por tempo e idade) em
# metricas agregadas por ano: stocks populacionais, prevalencias, incidencia CCU
# (bruta e padronizada), e obitos estimados.
#
# Argumentos:
#   out  — data frame com colunas [time, <compartimentos_por_idade>]
#   ages — vector de idades (0:99)
#   p    — lista de parametros (saida de build_params)
# ==============================================================================

aggregate_results <- function(out, ages, p) {

  n <- length(ages)
  X <- as.matrix(out[, -1])

  # Extrair matrizes [tempo x idade] para cada compartimento
  Sf     <- X[,          1 :    n , drop = FALSE]
  If_m   <- X[,  (n + 1):(2*n)   , drop = FALSE]
  Rf     <- X[, (2*n + 1):(3*n)  , drop = FALSE]
  Vf     <- X[, (3*n + 1):(4*n)  , drop = FALSE]
  CIN1f  <- X[, (4*n + 1):(5*n)  , drop = FALSE]
  CIN23f <- X[, (5*n + 1):(6*n)  , drop = FALSE]
  CCUf   <- X[, (6*n + 1):(7*n)  , drop = FALSE]
  Sm     <- X[, (7*n + 1):(8*n)  , drop = FALSE]
  Im     <- X[, (8*n + 1):(9*n)  , drop = FALSE]
  Rm     <- X[, (9*n + 1):(10*n) , drop = FALSE]
  Vm     <- X[,(10*n + 1):(11*n) , drop = FALSE]

  # Populacoes totais por sexo e tempo
  Nf     <- Sf + If_m + Rf + Vf + CIN1f + CIN23f + CCUf
  Nm     <- Sm + Im + Rm + Vm
  Nf_tot <- rowSums(Nf)
  Nm_tot <- rowSums(Nm)

  # Prevalencia de HR-HPV nas idades sexualmente activas (15-64)
  active    <- ages >= 15 & ages <= 64
  prevHPV_f <- (rowSums(If_m[, active, drop = FALSE]) +
                rowSums(CIN1f[, active, drop = FALSE]) +
                rowSums(CIN23f[, active, drop = FALSE])) /
               pmax(rowSums(Nf[, active, drop = FALSE]), 1)
  prevHPV_m <- rowSums(Im[, active, drop = FALSE]) /
               pmax(rowSums(Nm[, active, drop = FALSE]), 1)

  # Incidencia de CCU: novos casos por ano = prog_CIN23_CCU * CIN23f
  incCCU_byage <- p$prog_CIN23_CCU * CIN23f
  incCCU_abs   <- rowSums(incCCU_byage)
  incCCU_100k  <- incCCU_abs / pmax(Nf_tot, 1) * 1e5

  # Incidencia padronizada pela populacao europeia (ESP2013)
  # Pesos para grupos quinquenais 0-4, 5-9, ..., 95-99
  esp_weights <- rep(c(1000, 4000, 5500, 5500, 5500,
                       6000, 6000, 6500, 7000, 7000,
                       7000, 6500, 6000, 5500, 5000,
                       4000, 2500, 1500,  800,  200), each = 5)
  esp_weights <- esp_weights / sum(esp_weights)

  rate_byage <- incCCU_byage / pmax(Nf, 1) * 1e5
  incCCU_asr <- as.numeric(rate_byage %*% esp_weights)

  data.frame(
    time        = out$time,
    Nf          = Nf_tot,
    Nm          = Nm_tot,
    Sf          = rowSums(Sf),
    If          = rowSums(If_m),
    Rf          = rowSums(Rf),
    Vf          = rowSums(Vf),
    CIN1f       = rowSums(CIN1f),
    CIN23f      = rowSums(CIN23f),
    CCUf        = rowSums(CCUf),
    Sm          = rowSums(Sm),
    Im          = rowSums(Im),
    Rm          = rowSums(Rm),
    Vm          = rowSums(Vm),
    prevHPV_f   = prevHPV_f,
    prevHPV_m   = prevHPV_m,
    incCCU_abs  = incCCU_abs,
    incCCU_100k = incCCU_100k,
    incCCU_asr  = incCCU_asr,
    CCU_deaths  = p$mu_CCU * rowSums(CCUf)   # obitos estimados: mu_CCU * CCUf
  )
}


# ==============================================================================
# plot_compartments
# Grafico interactivo (plotly) com um subplot por compartimento.
# Layout: 3 linhas x 4 colunas
#   Linha 1: Sf, If, Rf, Vf              (femininos)
#   Linha 2: CIN1f, CIN23f, CCUf, taxa   (clinicos + incidencia)
#   Linha 3: Sm, Im, Rm, Vm              (masculinos)
# ==============================================================================

plot_compartments <- function(agg) {

  # Funcao interna para criar um subplot individual
  mk <- function(y_col, titulo, cor) {
    plot_ly(agg, x = ~time,
            y = as.formula(paste0("~", y_col)),
            type = "scatter", mode = "lines",
            name = titulo,
            line = list(color = cor, width = 2),
            showlegend = FALSE) |>
      layout(
        annotations = list(list(
          text = titulo, x = 0.5, y = 1.05,
          xref = "paper", yref = "paper",
          showarrow = FALSE, font = list(size = 11)
        )),
        yaxis = list(title = "N"),
        xaxis = list(title = "Ano")
      )
  }

  p_Sf    <- mk("Sf",    "Susceptiveis (F)", "#e63946")
  p_If    <- mk("If",    "Infetadas (F)",    "#f4a261")
  p_Rf    <- mk("Rf",    "Imunes (F)",       "#2a9d8f")
  p_Vf    <- mk("Vf",    "Vacinadas (F)",    "#457b9d")
  p_CIN1  <- mk("CIN1f", "CIN1 (F)",         "#e9c46a")
  p_CIN23 <- mk("CIN23f","CIN2/3 (F)",       "#e76f51")
  p_CCUf  <- mk("CCUf",  "CCU (F)",          "#6a4c93")

  p_inc <- plot_ly(agg, x = ~time, y = ~incCCU_100k,
                   type = "scatter", mode = "lines",
                   name = "Incidencia CCU",
                   line = list(color = "#c1121f", width = 2),
                   showlegend = FALSE) |>
    layout(
      annotations = list(list(
        text = "Incidencia CCU (/100k)", x = 0.5, y = 1.05,
        xref = "paper", yref = "paper",
        showarrow = FALSE, font = list(size = 11)
      )),
      yaxis = list(title = "por 100k"),
      xaxis = list(title = "Ano")
    )

  p_Sm <- mk("Sm", "Susceptiveis (M)", "#e63946")
  p_Im <- mk("Im", "Infetados (M)",    "#f4a261")
  p_Rm <- mk("Rm", "Imunes (M)",       "#2a9d8f")
  p_Vm <- mk("Vm", "Vacinados (M)",    "#457b9d")

  subplot(
    p_Sf, p_If, p_Rf, p_Vf,
    p_CIN1, p_CIN23, p_CCUf, p_inc,
    p_Sm, p_Im, p_Rm, p_Vm,
    nrows = 3, shareX = TRUE, titleY = TRUE, margin = 0.05
  ) |>
    layout(
      title     = list(text = "Modelo HPV — Compartimentos", x = 0.5),
      hovermode = "x unified",
      margin    = list(t = 60)
    )
}


# ==============================================================================
# plot_incidence_crude
# Incidencia bruta de CCU por 100 000 mulheres-ano, com limiar WHO (4/100k).
# ==============================================================================

plot_incidence_crude <- function(agg) {
  plot_ly(agg, x = ~time) |>
    add_trace(y = ~incCCU_100k,
              type = "scatter", mode = "lines",
              name = "Incidencia bruta",
              line = list(color = "#e63946", width = 2.5)) |>
    add_segments(x = min(agg$time), xend = max(agg$time), y = 4, yend = 4,
                 line = list(color = "grey", dash = "dash", width = 1.5),
                 name = "Limiar WHO (4/100k)") |>
    layout(
      title     = list(text = "Incidencia CCU — taxa bruta", x = 0.5),
      yaxis     = list(title = "por 100 000 mulheres-ano", rangemode = "tozero"),
      xaxis     = list(title = "Ano"),
      hovermode = "x unified"
    )
}


# ==============================================================================
# plot_incidence_asr
# Incidencia de CCU padronizada pela populacao europeia (ASR ESP2013),
# sobreposta com os dados observados do RON 2025 (2018-2022).
# ==============================================================================

plot_incidence_asr <- function(agg) {

  # Dados observados de incidencia ASR (RON 2025)
  obs <- data.frame(
    ano = c(2018, 2019, 2020, 2021, 2022),
    inc = c(10.3,  9.1,  8.1,  9.9,  9.8)
  )

  plot_ly(agg, x = ~time) |>
    add_trace(y = ~incCCU_asr,
              type = "scatter", mode = "lines",
              name = "Modelo (ASR ESP2013)",
              line = list(color = "#457b9d", width = 2.5)) |>
    add_trace(data = obs, x = ~ano, y = ~inc,
              type = "scatter", mode = "markers",
              name = "Observado — RON 2025",
              marker = list(color = "#457b9d", size = 10,
                            line = list(color = "white", width = 2))) |>
    add_segments(x = min(agg$time), xend = max(agg$time), y = 4, yend = 4,
                 line = list(color = "grey", dash = "dash", width = 1.5),
                 name = "Limiar WHO (4/100k)") |>
    layout(
      title     = list(text = "Incidencia CCU — padronizada ESP2013", x = 0.5),
      yaxis     = list(title = "por 100 000 (ASR ESP2013)", rangemode = "tozero"),
      xaxis     = list(title = "Ano"),
      hovermode = "x unified"
    )
}


# ==============================================================================
# plot_population_vs_ine
# Compara a populacao total do modelo com as projecoes INE (Portugal Continental).
# Produz tres paineis justapostos: Total (HM), Feminino, Masculino.
# Mostra dois cenarios INE: Central e Sem migracoes.
#
# Argumento:
#   agg — data frame de resultados agregados (saida de aggregate_results),
#         com colunas Nf, Nm e time. Tipicamente o cenario S1.
#
# Os vectores INE (ine_anos, ine_hm_central, ine_hm_semmig, etc.) sao lidos
# do ambiente global (definidos em inputs.R).
# ==============================================================================

plot_population_vs_ine <- function(agg) {

  cor_modelo  <- "#e63946"   # vermelho — curva do modelo
  cor_central <- "#457b9d"   # azul — cenario Central INE
  cor_semmig  <- "#2a9d8f"   # verde — cenario Sem migracoes INE

  # Populacoes INE de referencia em 2018 (baseline do modelo)
  pop_2018_hm <- sum(pop_f) + sum(pop_m)
  pop_2018_f  <- sum(pop_f)
  pop_2018_m  <- sum(pop_m)

  # Extender a serie INE com 2018 e 2019 (sem projecao — so o ponto base)
  anos_ine_ext <- c(2018, 2019, ine_anos)
  pad <- function(vec) c(NA, NA, vec)   # NA para 2018 e 2019 (sem projecao)

  # Funcao interna para criar um painel (um sexo ou total)
  mk_painel <- function(modelo_y, ine_c, ine_sm, pop_base, titulo,
                        unidade = "N.") {

    fig <- plot_ly()

    # Cenario Central INE (linha tracejada azul)
    fig <- fig |> add_trace(
      x    = anos_ine_ext, y = pad(ine_c),
      type = "scatter", mode = "lines",
      name = "INE: Cenario Central",
      line = list(color = cor_central, width = 2, dash = "dash")
    )

    # Cenario Sem migracoes INE (linha ponteada verde)
    fig <- fig |> add_trace(
      x    = anos_ine_ext, y = pad(ine_sm),
      type = "scatter", mode = "lines",
      name = "INE: Sem migracoes",
      line = list(color = cor_semmig, width = 2, dash = "dot")
    )

    # Ponto de ancoragem 2018 (populacao INE de partida)
    fig <- fig |> add_trace(
      x      = 2018, y = pop_base,
      type   = "scatter", mode = "markers",
      name   = "INE 2018 (baseline)",
      marker = list(color = cor_central, size = 8,
                    line = list(color = "white", width = 1.5)),
      showlegend = TRUE
    )

    # Curva de populacao do modelo
    fig <- fig |> add_trace(
      x    = agg$time, y = modelo_y,
      type = "scatter", mode = "lines",
      name = "Modelo",
      line = list(color = cor_modelo, width = 2.5)
    )

    fig |> layout(
      title     = list(text = titulo, x = 0.5, font = list(size = 13)),
      xaxis     = list(title = "Ano"),
      yaxis     = list(title = unidade, rangemode = "tozero"),
      hovermode = "x unified",
      legend    = list(orientation = "h", x = 0.01, y = -0.18,
                       font = list(size = 10))
    )
  }

  p_hm <- mk_painel(agg$Nf + agg$Nm,
                    ine_hm_central, ine_hm_semmig,
                    pop_2018_hm,
                    "Populacao total (HM) -- Modelo vs INE 2018-2050")

  p_f  <- mk_painel(agg$Nf,
                    ine_f_central, ine_f_semmig,
                    pop_2018_f,
                    "Populacao feminina -- Modelo vs INE")

  p_m  <- mk_painel(agg$Nm,
                    ine_m_central, ine_m_semmig,
                    pop_2018_m,
                    "Populacao masculina -- Modelo vs INE")

  subplot(p_hm, p_f, p_m, nrows = 1, shareX = TRUE,
          titleY = TRUE, margin = 0.06) |>
    layout(
      title = list(
        text = paste0("Populacao do Modelo vs Projecoes INE -- Portugal Continental",
                      "<br><sup>Fonte: INE, Projecoes 2018-2080 (cenarios Central e Sem migracoes)</sup>"),
        x = 0.5
      ),
      hovermode = "x unified",
      margin    = list(t = 80, b = 80)
    )
}
