# ==============================================================================
# inputs.R
# Parametros demograficos, epidemiologicos e condicoes iniciais do modelo HPV.
#
# Estrutura:
#   1.  Dimensoes e indices de idade
#   2.  Fecundidade (INE, Portugal Continental 2018)
#   3.  Mortalidade geral por idade e sexo (INE, 2018)
#   4.  Actividade sexual por idade (Natsal-3)
#   5.  Populacoes residentes por idade e sexo (INE, 2018)
#   6.  Funcoes auxiliares
#   7.  Mulheres vacinadas em 2018 — cobertura por coorte (DGS/SPMS)
#   8.  Prevalencia HR-HPV basal feminina (CLEOPATRE Portugal)
#   9.  Parametros de progressao da doenca
#   10. Condicoes iniciais (back-calculation a partir de dados observados 2018)
#   11. Rastreio citologico (padrao)
#   12. Vacinacao de rotina (padrao)
#   13. Lista de parametros do modelo (build_params)
#   14. Projecoes populacionais INE 2020-2050 (por cenario)
# ==============================================================================


# ==============================================================================
# 1. DIMENSOES E INDICES DE IDADE
# ==============================================================================

nage <- 100     # numero de grupos de idade (idades simples: 0 a 99 anos)
ages <- 0:99    # vector de idades


# ==============================================================================
# 2. FECUNDIDADE — Portugal Continental 2018 (INE)
# Taxas especificas de fecundidade por idade (nascimentos por mulher por ano)
# ==============================================================================

fert <- numeric(nage)
fert[ages >= 15 & ages <= 19] <-  7.50 / 1000
fert[ages >= 20 & ages <= 24] <- 32.82 / 1000
fert[ages >= 25 & ages <= 29] <- 69.97 / 1000
fert[ages >= 30 & ages <= 34] <- 96.81 / 1000
fert[ages >= 35 & ages <= 39] <- 61.28 / 1000
fert[ages >= 40 & ages <= 44] <- 14.38 / 1000
fert[ages >= 45 & ages <= 49] <-  0.99 / 1000


# ==============================================================================
# 3. MORTALIDADE GERAL — Portugal Continental 2018 (INE)
# Taxas de mortalidade especificas por idade e sexo (por ano)
# ==============================================================================

# Feminino
mu_f <- numeric(nage)
mu_f[ages == 0]               <- 312.4   / 100000
mu_f[ages >= 1  & ages <= 4]  <-  19.6   / 100000
mu_f[ages >= 5  & ages <= 14] <-   9.8   / 100000
mu_f[ages >= 15 & ages <= 24] <-  16.0   / 100000
mu_f[ages >= 25 & ages <= 34] <-  34.5   / 100000
mu_f[ages >= 35 & ages <= 44] <-  66.9   / 100000
mu_f[ages >= 45 & ages <= 54] <- 169.0   / 100000
mu_f[ages >= 55 & ages <= 64] <- 367.7   / 100000
mu_f[ages >= 65 & ages <= 74] <- 902.2   / 100000
mu_f[ages >= 75 & ages <= 84] <- 3368.7  / 100000
mu_f[ages >= 85]              <- 14281.4 / 100000

# Masculino
mu_m <- numeric(nage)
mu_m[ages == 0]               <- 348.4   / 100000
mu_m[ages >= 1  & ages <= 4]  <-  18.0   / 100000
mu_m[ages >= 5  & ages <= 14] <-   7.3   / 100000
mu_m[ages >= 15 & ages <= 24] <-  35.5   / 100000
mu_m[ages >= 25 & ages <= 34] <-  62.9   / 100000
mu_m[ages >= 35 & ages <= 44] <- 137.1   / 100000
mu_m[ages >= 45 & ages <= 54] <- 417.3   / 100000
mu_m[ages >= 55 & ages <= 64] <- 969.4   / 100000
mu_m[ages >= 65 & ages <= 74] <- 1990.7  / 100000
mu_m[ages >= 75 & ages <= 84] <- 5486.5  / 100000
mu_m[ages >= 85]              <- 17688.1 / 100000


# ==============================================================================
# 4. ACTIVIDADE SEXUAL — Natsal-3 (2010-2012)
# Numero medio de parcerias sexuais por ano, por grupo etario e sexo.
# Usado para construir a matriz de mistura proporcional em model.R.
# ==============================================================================

# Feminino
c_f <- numeric(nage)
c_f[ages >= 15 & ages <= 24] <- 1.5
c_f[ages >= 25 & ages <= 34] <- 1.2
c_f[ages >= 35 & ages <= 44] <- 1.3
c_f[ages >= 45 & ages <= 54] <- 0.9
c_f[ages >= 55 & ages <= 64] <- 0.7
c_f[ages >= 65 & ages <= 74] <- 0.4

# Masculino
c_m <- numeric(nage)
c_m[ages >= 15 & ages <= 24] <- 1.9
c_m[ages >= 25 & ages <= 34] <- 1.6
c_m[ages >= 35 & ages <= 44] <- 1.2
c_m[ages >= 45 & ages <= 54] <- 1.1
c_m[ages >= 55 & ages <= 64] <- 1.0
c_m[ages >= 65 & ages <= 74] <- 0.7


# ==============================================================================
# 5. POPULACOES RESIDENTES — Portugal Continental 2018 (INE)
# Um valor por idade simples (0 a 99 anos)
# ==============================================================================

pop_f <- c(
  40634, 40117, 40454, 39862, 38087, 38628, 41440, 44601, 47095, 45174,
  46710, 45879, 47250, 48563, 48126, 49259, 49697, 49373, 53986, 53040,
  51262, 51286, 50082, 49394, 49217, 51415, 52023, 52175, 52107, 51510,
  52451, 52926, 54294, 56242, 60742, 62546, 66327, 67486, 70869, 70812,
  73467, 79153, 81215, 81056, 80373, 78107, 78595, 78075, 75553, 73956,
  73676, 74482, 75335, 75681, 76611, 74516, 74595, 74205, 73561, 71001,
  71264, 70472, 68188, 69292, 66611, 65311, 66733, 65616, 64329, 62544,
  64751, 57966, 57572, 59237, 54843, 51698, 48038, 45560, 45591, 46677,
  45068, 42983, 42059, 39857, 35314, 33083, 31074, 27228, 23950, 20843,
  18133, 14499, 12420,  9621,  7550,  5663,  4150,  2921,  2063,  1118
)

pop_m <- c(
  42066, 41850, 42572, 41598, 40479, 40338, 44037, 47045, 48247, 46826,
  49081, 47847, 48960, 51365, 50409, 51786, 52455, 52166, 56540, 54825,
  53251, 52350, 52143, 51235, 50433, 51871, 51844, 52615, 52131, 51032,
  51591, 51447, 52130, 53744, 57570, 58805, 61329, 61798, 64705, 65189,
  66943, 73186, 74550, 75203, 73347, 71503, 71921, 71469, 69360, 67835,
  67498, 66854, 67785, 67951, 68351, 66297, 66110, 65845, 65916, 62598,
  62467, 61776, 59775, 59839, 58117, 56021, 56535, 56978, 55577, 53974,
  53567, 47425, 46141, 46437, 42511, 39901, 36174, 34812, 34215, 32921,
  31628, 28521, 28346, 25390, 21865, 19519, 17175, 15116, 12603, 10296,
   8287,  6330,  4941,  3659,  2762,  1908,  1350,   853,   586,   285
)


# ==============================================================================
# 6. FUNCOES AUXILIARES
# ==============================================================================

# Distribui um total inteiro proporcional a um vector de pesos, garantindo que
# a soma dos inteiros resultantes e exactamente igual ao total (sem perda
# por arredondamento). O metodo de Hamilton distribui os residuos pelos grupos
# com maiores restos fracionarios.
allocate_integer_total <- function(total, weights) {
  out <- integer(length(weights))
  if (total <= 0) return(out)
  weights <- pmax(weights, 0)
  if (sum(weights) <= 0) return(out)
  raw       <- total * weights / sum(weights)
  out       <- floor(raw)
  remainder <- total - sum(out)
  if (remainder > 0) {
    idx      <- order(raw - out, decreasing = TRUE)[seq_len(remainder)]
    out[idx] <- out[idx] + 1L
  }
  out
}

# Converte sobrevivencia acumulada num intervalo (window anos) em taxa continua.
surv_to_rate <- function(surv, window = 5) -log(pmax(surv, 1e-12)) / window

# Converte cobertura de vacinacao/rastreio observada numa janela (window anos)
# em taxa continua equivalente. Pressupoe reducao exponencial da susceptibilidade.
cov_to_rate  <- function(cov,  window = 1) -log(pmax(1 - cov, 1e-12)) / window


# ==============================================================================
# 7. MULHERES VACINADAS EM 2018 — cobertura acumulada por coorte (DGS/SPMS)
# Coortes elegiveis: mulheres com 11 a 26 anos em 2018 (nascidas 1992-2007).
# A vacinacao masculina nao estava em vigor em 2018 (Vm_0 = 0).
# ==============================================================================

cov_vf_2018 <- c(
  `11` = 0.7976855, `12` = 0.9042569, `13` = 0.9276453, `14` = 0.9377338,
  `15` = 0.8771614, `16` = 0.8545687, `17` = 0.7159368, `18` = 0.8917878,
  `19` = 0.9122356, `20` = 0.9189249, `21` = 0.9112100, `22` = 0.9053138,
  `23` = 0.9007254, `24` = 0.8406839, `25` = 0.8400619, `26` = 0.8264747
)

Vf_0   <- numeric(nage)
vf_idx <- which(ages %in% as.integer(names(cov_vf_2018)))
Vf_0[vf_idx] <- round(pop_f[vf_idx] * cov_vf_2018[as.character(ages[vf_idx])])

# Populacao feminina nao vacinada: base para calcular o pool HR-HPV positivo
pop_f_unvacc <- pmax(pop_f - Vf_0, 0)


# ==============================================================================
# 8. PREVALENCIA HR-HPV BASAL FEMININA — CLEOPATRE Portugal
# Prevalencia de HR-HPV em mulheres nao vacinadas, por grupo etario.
# Extensa a idades nao cobertas pelo estudo original por extrapolacao conservadora.
# ==============================================================================

prev_init <- numeric(nage)
prev_init[ages >= 15 & ages <= 17] <- 0.10
prev_init[ages >= 18 & ages <= 19] <- 0.212
prev_init[ages >= 20 & ages <= 24] <- 0.234
prev_init[ages >= 25 & ages <= 29] <- 0.162
prev_init[ages >= 30 & ages <= 39] <- 0.094
prev_init[ages >= 40 & ages <= 49] <- 0.049
prev_init[ages >= 50 & ages <= 59] <- 0.031
prev_init[ages >= 60 & ages <= 64] <- 0.046
prev_init[ages >= 65 & ages <= 74] <- 0.030

# Pool de mulheres HR-HPV positivas nao vacinadas por idade.
# Usado como vector de pesos para distribuicao etaria de If_0, CIN1f_0 e CIN23f_0.
hpv_pos_pool_f <- round(pop_f_unvacc * prev_init)


# ==============================================================================
# 9. PARAMETROS DE PROGRESSAO DA DOENCA
# Taxas anuais de transicao entre compartimentos clinicos.
# Tambem usadas nas equacoes de quasi-equilibrio do back-calculation abaixo.
# ==============================================================================

prog_CIN23_CCU_baseline <- 0.04     # CIN2/3 -> CCU   (progressao para cancro invasivo)
prog_I_CIN1_bc          <- 0.026    # I      -> CIN1  (desenvolvimento de lesao de baixo grau)
prog_CIN1_CIN23_bc      <- 0.0934   # CIN1   -> CIN2/3 (progressao para lesao de alto grau)
reg_CIN1_bc             <- 0.133    # CIN1   -> I     (regressao de lesao leve)
reg_CIN23_CIN1_bc       <- 0.126    # CIN2/3 -> CIN1  (regressao parcial de lesao de alto grau)


# ==============================================================================
# 10. CONDICOES INICIAIS (t = 2018)
#
# Metodo: back-calculation a partir de dados observados em Portugal Continental.
#
# CIN23f_0 — ancoragem directa na incidencia de CCU observada (RON 2025):
#            Inc_CCU = prog_CIN23_CCU * CIN23f  =>  CIN23f_0 = 528 / 0.04 = 13 200
#
# CIN1f_0  — balanco de fluxos CIN1 <-> CIN2/3, assumindo quasi-equilibrio:
#            prog_CIN1_CIN23 * CIN1f = (reg_CIN23_CIN1 + prog_CIN23_CCU) * CIN23f
#            => CIN1f_0 = 13200 * (0.126 + 0.04) / 0.0934 = 23 460
#
# If_0     — balanco de fluxos I <-> CIN1 <-> CIN2/3, assumindo quasi-equilibrio:
#            prog_I_CIN1 * If = (reg_CIN1 + prog_CIN1_CIN23) * CIN1f
#                               - reg_CIN23_CIN1 * CIN23f
#            => If_0 = [(0.133+0.0934)*23460 - 0.126*13200] / 0.026 = 140 313
#
# CCUf_0   — ancoragem nos obitos observados e sobrevivencia net a 5 anos:
#            mu_CCU = -ln(0.637) / 5 = 0.090 / ano
#            CCUf_0 = obitos_continente_2018 / mu_CCU = 2 365
#
# Rf_0/Rm_0 — imputacao pragmatica como fraccao da populacao residual,
#             baseada na literatura de imunidade natural parcial pos-HPV
#             (Beachler et al. 2016; Yokoji et al. 2023; CDC ACIP comparison).
#             Sujeita a analise de sensibilidade.
# ==============================================================================

# Pesos etarios para distribuicao de CIN23f_0 e CIN1f_0 por idade.
# Reflectem a concentracao epidemiologica de lesoes de alto grau nas idades adultas.
cin23_age_weight <- numeric(nage)
cin23_age_weight[ages >= 15 & ages <= 24] <- 1
cin23_age_weight[ages >= 25 & ages <= 34] <- 3
cin23_age_weight[ages >= 35 & ages <= 44] <- 4
cin23_age_weight[ages >= 45 & ages <= 54] <- 4
cin23_age_weight[ages >= 55 & ages <= 64] <- 3
cin23_age_weight[ages >= 65 & ages <= 74] <- 2

# --- CIN23f_0 ---
ccu_incident_cont_2018 <- 528   # novos casos CCU, Portugal Continental, 2018 (RON)
cin23_target_2018      <- round(ccu_incident_cont_2018 / prog_CIN23_CCU_baseline)

CIN23f_0 <- allocate_integer_total(
  total   = cin23_target_2018,           # 13 200
  weights = hpv_pos_pool_f * cin23_age_weight
)

# --- CIN1f_0 ---
cin1_total_bc <- round(
  cin23_target_2018 *
    (reg_CIN23_CIN1_bc + prog_CIN23_CCU_baseline) / prog_CIN1_CIN23_bc
)

CIN1f_0 <- allocate_integer_total(
  total   = cin1_total_bc,               # 23 460
  weights = hpv_pos_pool_f * cin23_age_weight
)

# --- If_0 ---
if_total_bc <- round(
  ((reg_CIN1_bc + prog_CIN1_CIN23_bc) * cin1_total_bc -
     reg_CIN23_CIN1_bc * cin23_target_2018) / prog_I_CIN1_bc
)

If_0 <- allocate_integer_total(
  total   = if_total_bc,                 # 140 313
  weights = hpv_pos_pool_f
)

# --- CCUf_0 ---
surv5_net_2018          <- 0.637   # sobrevivencia net a 5 anos para CCU (RON 2025)
mu_CCU_baseline         <- surv_to_rate(surv5_net_2018, window = 5)
ccu_incident_pt_2018    <- 557     # novos casos CCU, Portugal total, 2018 (RON)
ccu_deaths_pt_2018      <- 225     # obitos por CCU, Portugal total, 2018 (DGS)
continent_factor_ccu    <- ccu_incident_cont_2018 / ccu_incident_pt_2018
ccu_prevalent_cont_2018 <- round(
  ccu_deaths_pt_2018 * continent_factor_ccu / mu_CCU_baseline
)

ccu_age_weight <- numeric(nage)
ccu_age_weight[ages >= 25 & ages <= 34] <- 1
ccu_age_weight[ages >= 35 & ages <= 44] <- 3
ccu_age_weight[ages >= 45 & ages <= 54] <- 4
ccu_age_weight[ages >= 55 & ages <= 64] <- 4
ccu_age_weight[ages >= 65 & ages <= 74] <- 3
ccu_age_weight[ages >= 75]              <- 1

CCUf_0 <- allocate_integer_total(
  total   = ccu_prevalent_cont_2018,     # 2 365
  weights = pop_f_unvacc * ccu_age_weight
)

# --- Rf_0: imunidade natural feminina ---
# Fraccao da populacao residual feminina considerada imune.
# Baseada na literatura: a fraccao aumenta com a idade adulta (acumulacao de
# exposicoes) e decresce apos os 65 anos (senescencia imunologica).
imm_prev_f <- numeric(nage)
imm_prev_f[ages >= 15 & ages <= 19] <- 0.02
imm_prev_f[ages >= 20 & ages <= 24] <- 0.04
imm_prev_f[ages >= 25 & ages <= 29] <- 0.07
imm_prev_f[ages >= 30 & ages <= 39] <- 0.10
imm_prev_f[ages >= 40 & ages <= 49] <- 0.12
imm_prev_f[ages >= 50 & ages <= 64] <- 0.12
imm_prev_f[ages >= 65 & ages <= 74] <- 0.08
imm_prev_f[ages >= 75]              <- 0.04

residual_f <- pop_f - (Vf_0 + If_0 + CIN1f_0 + CIN23f_0 + CCUf_0)
Rf_0       <- round(pmax(residual_f, 0) * imm_prev_f)
Sf_0       <- residual_f - Rf_0

# --- Homens ---
# Im_0: prevalencia basal de infeccao HR-HPV masculina (meta-analise WHO)
prev_init_m <- numeric(nage)
prev_init_m[ages >= 15 & ages <= 17] <- 0.08
prev_init_m[ages >= 18 & ages <= 19] <- 0.15
prev_init_m[ages >= 20 & ages <= 24] <- 0.22
prev_init_m[ages >= 25 & ages <= 29] <- 0.24
prev_init_m[ages >= 30 & ages <= 39] <- 0.22
prev_init_m[ages >= 40 & ages <= 49] <- 0.20
prev_init_m[ages >= 50 & ages <= 64] <- 0.18
prev_init_m[ages >= 65 & ages <= 74] <- 0.12

Vm_0 <- numeric(nage)           # programa de vacinacao masculina nao iniciado em 2018
Im_0 <- round(pop_m * prev_init_m)

# Rm_0: imunidade natural masculina.
# Fraccao sistematicamente mais baixa do que nas mulheres, em linha com
# a evidencia de menor e mais inconsistente seroconversao pos-infeccao.
imm_prev_m <- numeric(nage)
imm_prev_m[ages >= 15 & ages <= 19] <- 0.000
imm_prev_m[ages >= 20 & ages <= 24] <- 0.010
imm_prev_m[ages >= 25 & ages <= 29] <- 0.020
imm_prev_m[ages >= 30 & ages <= 39] <- 0.030
imm_prev_m[ages >= 40 & ages <= 49] <- 0.030
imm_prev_m[ages >= 50 & ages <= 64] <- 0.025
imm_prev_m[ages >= 65 & ages <= 74] <- 0.015
imm_prev_m[ages >= 75]              <- 0.005

residual_m <- pop_m - (Im_0 + Vm_0)
Rm_0       <- round(pmax(residual_m, 0) * imm_prev_m)
Sm_0       <- residual_m - Rm_0

# --- Verificacoes de consistencia ---
# Garantem que a soma dos compartimentos iguala exactamente a populacao INE em t = 2018.
stopifnot(all(Sf_0 >= 0), all(Sm_0 >= 0))
stopifnot(all(Sf_0 + If_0 + Rf_0 + Vf_0 + CIN1f_0 + CIN23f_0 + CCUf_0 == pop_f))
stopifnot(all(Sm_0 + Im_0 + Rm_0 + Vm_0 == pop_m))

# Vector de estado inicial para o solver ODE.
# Ordem dos blocos: [Sf, If, Rf, Vf, CIN1f, CIN23f, CCUf, Sm, Im, Rm, Vm]
# Cada bloco tem comprimento nage = 100 (uma entrada por idade simples).
init <- c(
  Sf_0, If_0, Rf_0, Vf_0, CIN1f_0, CIN23f_0, CCUf_0,
  Sm_0, Im_0, Rm_0, Vm_0
)


# ==============================================================================
# 11. RASTREIO CITOLOGICO — padrao (S1)
# Cobertura de 57%, idades elegiveis 25-64, janela de rastreio de 5 anos.
# ==============================================================================

screen_uptake <- 0.57    # proporcao rastreada numa janela de 5 anos
screen_ages   <- 25:64   # idades elegiveis

# Devolve o vector de taxas continuas de rastreio por idade para o ano corrente.
get_screen_rates <- function(p) {
  p_screen_t <- numeric(p$nage)
  p_screen_t[ages %in% screen_ages] <- cov_to_rate(p$screen_uptake, window = 5)
  p_screen_t
}


# ==============================================================================
# 12. VACINACAO DE ROTINA — padrao (S1)
# Vacinacao aos 10 anos, cobertura de 90%.
# Feminino: desde o inicio do horizonte temporal (2018).
# Masculino: a partir de 2020 (arranque do programa PNV masculino).
# ==============================================================================

# Devolve uma lista com os vectores de taxas de vacinacao por idade para o ano t.
get_vaccination_rates <- function(t, p,
                                  vac_cov_f = 0.90,
                                  vac_cov_m = 0.90) {
  vac_f_t <- numeric(p$nage)
  vac_m_t <- numeric(p$nage)
  vac_f_t[ages == 10] <- cov_to_rate(vac_cov_f)
  if (t >= 2020) vac_m_t[ages == 10] <- cov_to_rate(vac_cov_m)
  list(vac_f = vac_f_t, vac_m = vac_m_t)
}


# ==============================================================================
# 13. LISTA DE PARAMETROS DO MODELO
# Agrega todos os parametros necessarios para a funcao ODE (model.R).
# Argumento: C_matrix — matriz de mistura, construida por build_C_proporcional().
# ==============================================================================

build_params <- function(C_matrix) {
  list(
    nage            = nage,
    tau             = c(0, rep(1, nage - 1)),  # mascara de envelhecimento (idade 0 nao envelhece)
    mu_f            = mu_f,
    mu_m            = mu_m,
    fert            = fert,
    c_f             = c_f,
    c_m             = c_m,
    screen_uptake   = screen_uptake,
    sens            = 0.90,      # sensibilidade do rastreio para CIN2/3
    beta_rho        = 0.85,      # probabilidade de transmissao por contacto efectivo
    gamma           = 0.824,     # taxa de clearance da infeccao HPV (por ano)
    omega           = 0.50,      # fraccao de clearances que resulta em imunidade parcial
    rr_reinf        = 0.70,      # risco relativo de reinfeccao (imune vs susceptivel)
    ve              = 0.90,      # eficacia vacinal contra infeccao
    C               = C_matrix,
    prog_I_CIN1     = prog_I_CIN1_bc,
    prog_CIN1_CIN23 = prog_CIN1_CIN23_bc,
    prog_CIN23_CCU  = prog_CIN23_CCU_baseline,
    reg_CIN1        = reg_CIN1_bc,
    reg_CIN23_CIN1  = reg_CIN23_CIN1_bc,
    mu_CCU          = mu_CCU_baseline
  )
}


# ==============================================================================
# 14. PROJECOES POPULACIONAIS INE — Portugal Continental 2020-2050
#
# Fonte: INE, Projecoes da populacao residente 2018-2080.
# Metodo de agregacao: soma das cinco NUTS II do Continente
#   (Norte + Centro + Area Metropolitana de Lisboa + Alentejo + Algarve).
# Dois cenarios: Central e Sem migracoes.
# Usadas em outputs.R para comparacao demografica com o modelo.
# ==============================================================================

ine_anos <- 2020:2050   # 31 anos (um valor por posicao nos vectores abaixo)

# --- Total (HM) ---
ine_hm_central <- c(9833172,9868605,9897454,9914321,9918642,9911358,9895365,
                    9873559,9848771,9823380,9798879,9776141,9754960,9734891,
                    9715087,9694744,9673242,9650000,9624736,9597426,9568069,
                    9536981,9504297,9470496,9435426,9399292,9361755,9322954,
                    9282732,9241268,9198690)
ine_hm_semmig  <- c(9732120,9707669,9681879,9654570,9625663,9595128,9563160,
                    9529898,9495478,9460195,9424170,9387619,9350312,9312166,
                    9272918,9232382,9190504,9147070,9102017,9055454,9007315,
                    8957843,8907087,8855366,8802460,8748487,8693092,8636369,
                    8578181,8518667,8457962)

# --- Feminino ---
ine_f_central  <- c(5203142,5226103,5245322,5258211,5264547,5264788,5260419,
                    5252925,5243749,5234052,5224624,5216017,5208189,5200942,
                    5193730,5186166,5177947,5168721,5158335,5146782,5134039,
                    5120186,5105288,5089725,5073504,5056704,5039061,5020682,
                    5001351,4981165,4960191)
ine_f_semmig   <- c(5138117,5124876,5110933,5096221,5080671,5064218,5046971,
                    5028994,5010362,4991187,4971543,4951647,4931447,4910904,
                    4889768,4867960,4845441,4822045,4797740,4772557,4746462,
                    4719484,4691658,4663273,4634311,4604799,4574473,4543423,
                    4511438,4478605,4445001)

# --- Masculino ---
ine_m_central  <- c(4630030,4642502,4652132,4656110,4654095,4646570,4634946,
                    4620634,4605022,4589328,4574255,4560124,4546771,4533949,
                    4521357,4508578,4495295,4481279,4466401,4450644,4434030,
                    4416795,4399009,4380771,4361922,4342588,4322694,4302272,
                    4281381,4260103,4238499)
ine_m_semmig   <- c(4594003,4582793,4570946,4558349,4544992,4530910,4516189,
                    4500904,4485116,4469008,4452627,4435972,4418865,4401262,
                    4383150,4364422,4345063,4325025,4304277,4282897,4260853,
                    4238359,4215429,4192093,4168149,4143688,4118619,4092946,
                    4066743,4040062,4012961)
