# ==============================================================================
# SIF - Selective Intensity Function
# ==============================================================================
library(dplyr)

set.seed(1001)

# 1. Leitura dos dados (ne_aux.txt)
#setwd("C://...")
pontos <- read.table(
  "ne_aux.txt",
  header = FALSE,
  col.names = c("ponto", "x", "y", "populacao", "casos")
) %>%
  as_tibble()

m <- nrow(pontos)
pop <- pontos$populacao
cas_obs <- pontos$casos
P_total <- sum(pop)
C_total <- sum(cas_obs)

# Parâmetros do SIF
N_mc <- 100
gamma_grid <- c(1.00, 0.90, 0.75, 0.50, 0.40, 0.25, 0.20, 0.10, 0.05)
max_pop <- 0.5 * P_total

# 2. Pré-cálculo da matriz de distâncias e janelas circulares base W(a_i, r)
mat_dist <- as.matrix(dist(pontos[, c("x", "y")], method = "euclidean"))

janelas_base <- vector("list", m)
for (i in seq_len(m)) {
  ord <- order(mat_dist[i, ])
  cum_pop <- cumsum(pop[ord])
  limite <- sum(cum_pop <= max_pop)
  if (limite < 1) limite <- 1
  janelas_base[[i]] <- ord[seq_len(limite)]
}

# 3. Funções auxiliares
termo_llr <- function(x, y) {
  ifelse(x == 0, 0, x * log(x / y))
}

calc_llr <- function(cz, pz, C_tot, P_tot) {
  mu_z <- C_tot * (pz / P_tot)
  ifelse(
    cz > mu_z,
    termo_llr(cz, mu_z) + termo_llr(C_tot - cz, C_tot - mu_z),
    0
  )
}

calc_co <- function(z_idx, mat_dist, pop) {
  pz <- sum(pop[z_idx])
  if (length(z_idx) == 1) return(1.0)
  
  min_p_theta <- Inf
  for (i in z_idx) {
    r_i <- max(mat_dist[i, z_idx])
    p_theta_i <- sum(pop[mat_dist[i, ] <= r_i])
    if (p_theta_i < min_p_theta) {
      min_p_theta <- p_theta_i
    }
  }
  return(pz / min_p_theta)
}

extrair_pareto <- function(llr_vec, co_vec) {
  ord <- order(-llr_vec, -co_vec)
  max_co <- -Inf
  pareto_mask <- logical(length(llr_vec))
  
  i <- 1
  n <- length(ord)
  while (i <= n) {
    idx <- ord[i]
    j <- i
    while (j < n &&
           llr_vec[ord[j + 1]] == llr_vec[idx] &&
           co_vec[ord[j + 1]] == co_vec[idx]) {
      j <- j + 1
    }
    if (co_vec[idx] > max_co) {
      pareto_mask[ord[i:j]] <- TRUE
      max_co <- co_vec[idx]
    }
    i <- j + 1
  }
  return(which(pareto_mask))
}

# 4. Loop principal de Monte Carlo
contagem <- numeric(m)
prob_obs <- cas_obs / C_total

for (k in seq_len(N_mc)) {
  cat(sprintf("SIF - Rodada Monte Carlo: %d / %d\n", k, N_mc))
  flush.console()
  
  c_sim <- as.vector(rmultinom(1, size = C_total, prob = prob_obs))
  lambda_i <- calc_llr(c_sim, pop, C_total, P_total)
  perm <- order(lambda_i, runif(m), decreasing = TRUE)
  
  zonas_dict <- new.env(hash = TRUE, parent = emptyenv())
  
  for (gamma in gamma_grid) {
    k_sel <- floor(gamma * m)
    if (k_sel < 1) next
    
    in_S_gamma <- logical(m)
    in_S_gamma[perm[seq_len(k_sel)]] <- TRUE
    
    for (i in seq_len(m)) {
      seq_filtrada <- janelas_base[[i]][in_S_gamma[janelas_base[[i]]]]
      n_f <- length(seq_filtrada)
      if (n_f == 0) next
      
      for (t in seq_len(n_f)) {
        z <- sort(seq_filtrada[seq_len(t)])
        chave <- paste(z, collapse = ",")
        if (!exists(chave, envir = zonas_dict, inherits = FALSE)) {
          assign(chave, z, envir = zonas_dict)
        }
      }
    }
  }
  
  zonas_lista <- as.list(zonas_dict)
  n_z <- length(zonas_lista)
  
  llr_z <- numeric(n_z)
  co_z <- numeric(n_z)
  
  for (idx in seq_len(n_z)) {
    z <- zonas_lista[[idx]]
    llr_z[idx] <- calc_llr(sum(c_sim[z]), sum(pop[z]), C_total, P_total)
    co_z[idx] <- calc_co(z, mat_dist, pop)
  }
  
  pareto_ids <- extrair_pareto(llr_z, co_z)
  
  for (p_id in pareto_ids) {
    z <- zonas_lista[[p_id]]
    contagem[z] <- contagem[z] + 1
  }
}

# 5. Normalização final
SIF <- if (max(contagem) > 0) contagem / max(contagem) else contagem

resultado_sif <- pontos %>%
  mutate(
    contagem = contagem,
    SIF = SIF
  )

print(resultado_sif)