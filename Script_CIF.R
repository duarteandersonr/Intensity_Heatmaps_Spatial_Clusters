# ==============================================================================
# CIF - Circular Intensity Function (CO = 1 / Scan Circular)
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

# Parâmetros do CIF
N_mc <- 100
max_pop <- 0.5 * P_total

# 2. Construção da matriz de distâncias e das zonas circulares únicas (Z)
mat_dist <- as.matrix(dist(pontos[, c("x", "y")], method = "euclidean"))

zonas_dict <- new.env(hash = TRUE, parent = emptyenv())
for (i in seq_len(m)) {
  ord <- order(mat_dist[i, ])
  cum_pop <- cumsum(pop[ord])
  limite <- sum(cum_pop <= max_pop)
  if (limite < 1) limite <- 1
  
  for (t in seq_len(limite)) {
    z <- sort(ord[seq_len(t)])
    chave <- paste(z, collapse = ",")
    if (!exists(chave, envir = zonas_dict, inherits = FALSE)) {
      assign(chave, z, envir = zonas_dict)
    }
  }
}

zonas_lista <- as.list(zonas_dict)
n_zonas <- length(zonas_lista)

mat_zonas <- matrix(0, nrow = n_zonas, ncol = m)
for (idx in seq_len(n_zonas)) {
  mat_zonas[idx, zonas_lista[[idx]]] <- 1
}

pop_z <- as.vector(mat_zonas %*% pop)
mu_z <- C_total * (pop_z / P_total)

termo_llr <- function(x, y) {
  ifelse(x == 0, 0, x * log(x / y))
}

# 3. Loop principal de Monte Carlo
contagem <- numeric(m)
prob_obs <- cas_obs / C_total

for (k in seq_len(N_mc)) {
  cat(sprintf("CIF - Rodada Monte Carlo: %d / %d\n", k, N_mc))
  flush.console()
  
  c_sim <- as.vector(rmultinom(1, size = C_total, prob = prob_obs))
  casos_z_sim <- as.vector(mat_zonas %*% c_sim)
  
  llr_z <- ifelse(
    casos_z_sim > mu_z,
    termo_llr(casos_z_sim, mu_z) +
      termo_llr(C_total - casos_z_sim, C_total - mu_z),
    0
  )
  
  melhor_zona <- which.max(llr_z)
  contagem <- contagem + mat_zonas[melhor_zona, ]
}

# 4. Normalização final
CIF <- if (max(contagem) > 0) contagem / max(contagem) else contagem

resultado_cif <- pontos %>%
  mutate(
    contagem = contagem,
    CIF = CIF
  )

print(resultado_cif)
