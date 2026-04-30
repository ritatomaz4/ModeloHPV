# ==============================================================================
# model.R
# Matriz de mistura proporcional e funcao ODE do modelo HPV.
#
# Compartimentos do modelo (por idade simples, 0-99 anos):
#   Femininos : Sf  — susceptiveis
#               If  — infetadas com HR-HPV sem lesao
#               Rf  — com imunidade natural parcial
#               Vf  — vacinadas
#               CIN1f  — lesao intraepitelial de baixo grau
#               CIN23f — lesao intraepitelial de alto grau (CIN2/3)
#               CCUf   — cancro do colo do utero invasivo
#   Masculinos: Sm, Im, Rm, Vm (sem compartimentos de lesao)
# ==============================================================================


# ==============================================================================
# build_C_proporcional
# Constroi a matriz de mistura sexual proporcional pura (200 x 200).
#
# Na mistura proporcional, a probabilidade de um individuo de idade i escolher
# um parceiro de idade j e proporcional ao peso de j no pool total de parcerias
# disponiveis. Todas as linhas da submatriz de um sexo sao identicas.
#
# A matriz C de dimensao (2n x 2n) tem quatro blocos:
#   C[1:n, (n+1):(2n)]     — parceiros masculinos escolhidos por mulheres
#   C[(n+1):(2n), 1:n]     — parceiras femininas escolhidas por homens
#   (os blocos homossexuais ficam a zero nesta versao)
# ==============================================================================

build_C_proporcional <- function(n, pop_f, pop_m, c_f, c_m) {

  Pf <- c_f * pop_f    # peso do pool de parcerias femininas por idade
  Pm <- c_m * pop_m    # peso do pool de parcerias masculinas por idade

  prop_f <- Pf / sum(Pf)   # proporcao do pool feminino (soma = 1)
  prop_m <- Pm / sum(Pm)   # proporcao do pool masculino (soma = 1)

  # Submatriz: colunas = prop_f (todos os homens escolhem igual)
  C_mf <- matrix(prop_f, nrow = n, ncol = n, byrow = TRUE)
  # Submatriz: colunas = prop_m (todas as mulheres escolhem igual)
  C_fm <- matrix(prop_m, nrow = n, ncol = n, byrow = TRUE)

  C                                  <- matrix(0, 2 * n, 2 * n)
  C[1:n,         (n + 1):(2 * n)]   <- C_mf   # homens -> mulheres
  C[(n + 1):(2 * n), 1:n]           <- C_fm   # mulheres -> homens

  return(C)
}


# ==============================================================================
# modelo_hpv
# Funcao ODE compativel com deSolve::ode().
#
# Argumentos:
#   t — tempo actual (ano continuo)
#   x — vector de estado (comprimento = 11 * nage)
#   p — lista de parametros (saida de build_params em inputs.R)
#
# O vector de estado tem a seguinte ordem de blocos (cada bloco com nage valores):
#   [Sf | If | Rf | Vf | CIN1f | CIN23f | CCUf | Sm | Im | Rm | Vm]
#
# Nota sobre transmissao: mulheres em CIN1f e CIN23f continuam a contribuir
# para a forca de infeccao. O cancro invasivo (CCUf) nao entra na transmissao.
# ==============================================================================

modelo_hpv <- function(t, x, p) {

  n <- p$nage

  # --- Extrair compartimentos do vector de estado ---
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

  # Populacoes totais por sexo e idade
  Nf <- Sf + If + Rf + Vf + CIN1f + CIN23f + CCUf
  Nm <- Sm + Im + Rm + Vm

  # --- Nascimentos (distribuidos 50/50 por sexo, todos entram na idade 0) ---
  B        <- sum(p$fert * Nf)
  births_f <- numeric(n); births_f[1] <- 0.5 * B
  births_m <- numeric(n); births_m[1] <- 0.5 * B

  # --- Rastreio (taxa por idade, actualizada a cada passo de tempo) ---
  p_screen_t <- get_screen_rates(p)

  # --- Envelhecimento (fluxo de idade a para a+1) ---
  # tau[1] = 0 impede que a classe de idade 0 receba fluxo de "menos 1"
  aging_in <- function(X) p$tau * c(0, X[1:(n - 1)])

  # --- Vacinacao (taxa por idade e sexo para o ano t) ---
  vac_t   <- get_vaccination_rates(t, p)
  vac_f_t <- vac_t$vac_f
  vac_m_t <- vac_t$vac_m

  # --- Forca de infeccao ---
  # Contributos femininos para transmissao: If + CIN1f + CIN23f (CCUf excluido)
  hpv_trans_f <- If + CIN1f + CIN23f
  hpv_trans_m <- Im

  # Prevalencia infecciosa como fraccao da populacao total por sexo e idade
  prev_vec <- ifelse(c(Nm, Nf) > 0,
                     c(hpv_trans_m, hpv_trans_f) / c(Nm, Nf),
                     0)

  # lambda = beta_rho * C %*% prev_vec
  lambda   <- p$beta_rho * (p$C %*% prev_vec)
  lambda_m <- lambda[1:n]
  lambda_f <- lambda[(n + 1):(2 * n)]


  # ==========================================================================
  # EQUACOES DIFERENCIAIS — Mulheres
  # ==========================================================================

  # Susceptiveis: entram por nascimento e clearance sem imunidade;
  # saem por infeccao, vacinacao e mortalidade/envelhecimento.
  dSf <- births_f +
    p$gamma * (1 - p$omega) * If +       # clearance de If sem imunidade -> Sf
    p_screen_t * p$sens * CIN23f -        # deteccao + tratamento de CIN23 -> Sf (assumindo cura)
    lambda_f * Sf -                        # infeccao de Sf
    vac_f_t * Sf -                         # vacinacao de Sf
    p$mu_f * Sf -                          # mortalidade geral
    Sf + aging_in(Sf)                      # envelhecimento

  # Infetadas sem lesao: entram por infeccao de Sf, Rf e Vf, e por regressao de CIN1;
  # saem por clearance (com ou sem imunidade), progressao para CIN1, mortalidade.
  dIf <- lambda_f * Sf +                   # infeccao de suscetiveis
    p$rr_reinf * lambda_f * Rf +           # reinfeccao de imunes
    lambda_f * (1 - p$ve) * Vf +           # infeccao de vacinadas (eficacia parcial)
    p$reg_CIN1 * CIN1f -                   # regressao de CIN1 para If
    p$gamma * If -                         # clearance total de If
    p$prog_I_CIN1 * If -                   # progressao If -> CIN1
    p$mu_f * If -
    If + aging_in(If)

  # Imunes naturais: entram por clearance com imunidade;
  # saem por reinfeccao e mortalidade.
  dRf <- p$gamma * p$omega * If -          # clearance de If com imunidade parcial -> Rf
    p$rr_reinf * lambda_f * Rf -           # reinfeccao (risco reduzido)
    p$mu_f * Rf -
    Rf + aging_in(Rf)

  # Vacinadas: entram por vacinacao de Sf;
  # saem por infeccao breakthrough e mortalidade.
  dVf <- vac_f_t * Sf -
    lambda_f * (1 - p$ve) * Vf -           # infeccao breakthrough (ve < 1)
    p$mu_f * Vf -
    Vf + aging_in(Vf)

  # CIN1: entram por progressao de If e regressao de CIN2/3;
  # saem por regressao para If, progressao para CIN2/3 e mortalidade.
  dCIN1f <- p$prog_I_CIN1 * If +           # progressao If -> CIN1
    p$reg_CIN23_CIN1 * CIN23f -            # regressao parcial CIN2/3 -> CIN1
    p$reg_CIN1 * CIN1f -                   # regressao CIN1 -> If
    p$prog_CIN1_CIN23 * CIN1f -            # progressao CIN1 -> CIN2/3
    p$mu_f * CIN1f -
    CIN1f + aging_in(CIN1f)

  # CIN2/3: entram por progressao de CIN1;
  # saem por rastreio/tratamento, regressao para CIN1, progressao para CCU e mortalidade.
  dCIN23f <- p$prog_CIN1_CIN23 * CIN1f -
    p$reg_CIN23_CIN1 * CIN23f -            # regressao parcial CIN2/3 -> CIN1
    p_screen_t * p$sens * CIN23f -          # rastreio: deteccao e tratamento
    p$prog_CIN23_CCU * CIN23f -            # progressao para CCU invasivo
    p$mu_f * CIN23f -
    CIN23f + aging_in(CIN23f)

  # CCU: entram por progressao de CIN2/3;
  # saem por mortalidade especifica do cancro (mu_CCU) e mortalidade geral.
  # Nota: CCUf nao contribui para a transmissao.
  dCCUf <- p$prog_CIN23_CCU * CIN23f -
    p$mu_CCU * CCUf -                      # mortalidade especifica por CCU
    CCUf + aging_in(CCUf)


  # ==========================================================================
  # EQUACOES DIFERENCIAIS — Homens
  # ==========================================================================

  dSm <- births_m +
    p$gamma * (1 - p$omega) * Im -
    lambda_m * Sm -
    vac_m_t * Sm -
    p$mu_m * Sm -
    Sm + aging_in(Sm)

  dIm <- lambda_m * Sm +
    p$rr_reinf * lambda_m * Rm +
    lambda_m * (1 - p$ve) * Vm -
    p$gamma * Im -
    p$mu_m * Im -
    Im + aging_in(Im)

  dRm <- p$gamma * p$omega * Im -
    p$rr_reinf * lambda_m * Rm -
    p$mu_m * Rm -
    Rm + aging_in(Rm)

  dVm <- vac_m_t * Sm -
    lambda_m * (1 - p$ve) * Vm -
    p$mu_m * Vm -
    Vm + aging_in(Vm)


  list(c(dSf, dIf, dRf, dVf, dCIN1f, dCIN23f, dCCUf,
         dSm, dIm, dRm, dVm))
}
