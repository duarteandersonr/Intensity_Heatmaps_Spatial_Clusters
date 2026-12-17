# ==============================================================================
# Circular Intensity Function (CIF) under H_A - Artificial Cluster Evaluation
#
# Reference paper:
#   Moura, F. R., Duczmal, L. H., Quinino, R. C., Duarte, A. R., &
#   Martins, H. S. R. (2026). "Intensity Heatmaps for the Delineation of
#   Irregular Spatial Clusters."
#
# Ownership & License:
#   Copyright (c) 2026 Flávio R. Moura, Luiz H. Duczmal, Roberto C. Quinino,
#   Anderson R. Duarte, and Helgem S. R. Martins (UFOP / UFMG, Brazil).
#   All rights reserved. This code is the intellectual property of the authors
#   and is provided strictly for academic, educational, and research purposes.
#   Corresponding author: Anderson R. Duarte (anderson.duarte@ufop.edu.br)
# ==============================================================================

library(dplyr)
library(smerc)
library(sf)
library(ggplot2)
library(scales)

# 1. Load spatial dataset (centroids, population, and baseline cases)
#setwd("C://...")
pontos <- read.table(
  "ne_aux.txt",
  header = FALSE,
  col.names = c("ponto", "x", "y", "populacao", "casos")
) %>%
  as_tibble()

m <- nrow(pontos)
pop <- pontos$populacao
P_total <- sum(pop)

# ==============================================================================
# 2. Artificial cluster definitions and simulation settings
# ==============================================================================
lista_clusters <- list(
  cluster_A   = c(2, 4, 18, 19, 20, 69, 70, 71, 76, 234, 236, 240, 244, 245),
  cluster_B   = c(98, 108, 111, 115, 117, 118, 133, 137, 139, 141, 142, 144, 153, 154, 155, 157),
  cluster_C   = c(103, 120, 125, 129, 134, 135, 156),
  cluster_D   = c(34, 39, 170, 173, 176, 177, 180, 181, 195, 200, 208, 209, 214, 219, 226),
  cluster_E   = c(34, 39, 101, 151, 167, 170, 173, 176, 177, 180, 181, 195, 199, 200, 206, 208, 209, 214, 219, 225, 226),
  cluster_F   = c(1, 4, 5, 6, 13, 15, 16, 17, 22, 23, 24, 25, 53, 55, 57, 58, 62, 64, 65, 66, 74, 229, 231),
  cluster_NYC = c(1, 5, 78, 79, 83, 85, 88, 89, 90, 91, 92, 96, 100, 121, 127, 128, 138, 140, 149, 157),
  cluster_BOS = c(13, 15, 17, 19, 21, 23, 24, 25, 26, 230),
  cluster_WAS = c(9, 28, 29, 30, 31, 33, 35, 37, 40, 42, 43, 46, 48)
)

C_total        <- 600             # Total simulated cases per realization
poder_esperado <- 0.999         # Target statistical power under H_A
alpha          <- 0.05            # Significance level
N_mc_HA        <- 100              # Outer Monte Carlo runs under H_A
N_mc_CIF       <- 1000            # Inner Monte Carlo replications for CIF
max_pop        <- 0.5 * P_total   # Maximum population cap per circular window (50%)
semente_base   <- 1001            # Fixed seed per cluster for paired CIF/SIF runs

# ==============================================================================
# 3. Helper functions (RR, LLR, SOC, SBA)
# ==============================================================================

# Compute the relative risk (RR) needed to hit the target power (Kulldorff et al., 2003)
calcular_rr_por_poder <- function(pop_cluster, pop_total, C, poder = 0.999, alpha = 0.05) {
  p0 <- pop_cluster / pop_total
  k_crit <- qbinom(1 - alpha, size = C, prob = p0)
  while (1 - pbinom(k_crit - 1, size = C, prob = p0) > alpha && k_crit < C) {
    k_crit <- k_crit + 1
  }
  objetivo <- function(rr) {
    p1 <- (rr * pop_cluster) / (rr * pop_cluster + (pop_total - pop_cluster))
    (1 - pbinom(k_crit - 1, size = C, prob = p1)) - poder
  }
  uniroot(objetivo, interval = c(1.0001, 1000), tol = 1e-8)$root
}

# Safe log-likelihood term avoiding 0 * log(0)
termo_llr <- function(x, y) {
  ifelse(x == 0, 0, x * log(x / y))
}

# Soft Overlap Coefficient (SOC)
calcular_soc <- function(Y, H) {
  denom <- min(sum(Y), sum(H))
  if (denom == 0) return(0)
  sum(pmin(Y, H)) / denom
}

# Soft Balanced Accuracy (SBA)
calcular_sba <- function(Y, H) {
  h_cluster    <- mean(H[Y == 1])
  h_background <- mean(H[Y == 0])
  0.5 * (h_cluster + (1 - h_background))
}

# ==============================================================================
# 4. One-time precomputation of unique circular zones (Z)
# ==============================================================================
cat("Building circular zone matrix (one-time setup)...\n")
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
mu_z  <- C_total * (pop_z / P_total)

# ==============================================================================
# 5. Main batch loop across all artificial clusters
# ==============================================================================
resultados_todos_clusters <- list()
tabela_resumo_geral       <- list()
tabela_intensidades       <- pontos %>% select(ponto, x, y, populacao)

for (nome_cluster in names(lista_clusters)) {
  set.seed(semente_base) # Reset seed per cluster to stay paired with SIF
  
  codigos_cluster <- lista_clusters[[nome_cluster]]
  Y_true <- as.integer(pontos$ponto %in% codigos_cluster)
  
  if (sum(Y_true) == 0) {
    warning(sprintf("No region IDs from '%s' matched pontos$ponto. Skipping.", nome_cluster))
    next
  }
  
  pop_cluster <- sum(pop[Y_true == 1])
  RR_calc     <- calcular_rr_por_poder(pop_cluster, P_total, C_total, poder = poder_esperado, alpha = alpha)
  
  pesos_HA <- ifelse(Y_true == 1, pop * RR_calc, pop)
  prob_HA  <- pesos_HA / sum(pesos_HA)
  
  E_H0 <- C_total * (pop_cluster / P_total)
  E_HA <- C_total * sum(prob_HA[Y_true == 1])
  
  cat("\n==================================================================\n")
  cat(sprintf("Running CIF under H_A: %s (%d regions | RR = %.4f)\n",
              nome_cluster, sum(Y_true), RR_calc))
  cat("==================================================================\n")
  flush.console()
  
  soc_rodadas       <- numeric(N_mc_HA)
  sba_rodadas       <- numeric(N_mc_HA)
  matriz_CIF        <- matrix(0, nrow = N_mc_HA, ncol = m)
  tempos_mc_interno <- matrix(0, nrow = N_mc_HA, ncol = N_mc_CIF)
  
  for (r in seq_len(N_mc_HA)) {
    # Draw a single realization under H_A to serve as the "observed" map
    casos_supostos <- as.vector(rmultinom(1, size = C_total, prob = prob_HA))
    
    # Inner CIF Monte Carlo loop
    contagem <- numeric(m)
    prob_emp <- casos_supostos / C_total
    
    ultimo_marco <- -1
    cat(sprintf("\r  [%s] Outer H_A: %d/%d | Inner CIF: 0/%d (0%%)",
                nome_cluster, r, N_mc_HA, N_mc_CIF))
    flush.console()
    
    for (k in seq_len(N_mc_CIF)) {
      t_ini <- proc.time()[["elapsed"]]
      
      c_sim <- as.vector(rmultinom(1, size = C_total, prob = prob_emp))
      casos_z_sim <- as.vector(mat_zonas %*% c_sim)
      
      llr_z <- ifelse(
        casos_z_sim > mu_z,
        termo_llr(casos_z_sim, mu_z) +
          termo_llr(C_total - casos_z_sim, C_total - mu_z),
        0
      )
      
      melhor_zona <- which.max(llr_z)
      contagem <- contagem + mat_zonas[melhor_zona, ]
      
      tempos_mc_interno[r, k] <- proc.time()[["elapsed"]] - t_ini
      
      # Update progress on screen every 5% of the inner Monte Carlo
      pct_atual <- floor((k / N_mc_CIF) * 100)
      marco_5   <- (pct_atual %/% 5) * 5
      if (marco_5 > ultimo_marco && marco_5 > 0) {
        ultimo_marco <- marco_5
        cat(sprintf(
          "\r  [%s] Outer H_A: %d/%d | Inner CIF: %d/%d (%d%%)   ",
          nome_cluster, r, N_mc_HA, k, N_mc_CIF, marco_5
        ))
        flush.console()
      }
    }
    cat("\n")
    
    # Normalize intensity map to [0, 1] and evaluate SOC / SBA
    H_r <- if (max(contagem) > 0) contagem / max(contagem) else contagem
    matriz_CIF[r, ] <- H_r
    
    soc_rodadas[r] <- calcular_soc(Y_true, H_r)
    sba_rodadas[r] <- calcular_sba(Y_true, H_r)
  }
  
  todos_tempos_mc <- as.vector(tempos_mc_interno)
  cif_medio       <- colMeans(matriz_CIF)
  
  resumo_metricas <- tibble(
    Cluster  = nome_cluster,
    RR       = RR_calc,
    E_c_H0   = E_H0,
    E_c_HA   = E_HA,
    Metrica  = c("SOC", "SBA", "Tempo_MC_Interno_seg"),
    Media    = c(mean(soc_rodadas), mean(sba_rodadas), mean(todos_tempos_mc)),
    IC95_Inf = c(quantile(soc_rodadas, 0.025, names = FALSE),
                 quantile(sba_rodadas, 0.025, names = FALSE),
                 quantile(todos_tempos_mc, 0.025, names = FALSE)),
    IC95_Sup = c(quantile(soc_rodadas, 0.975, names = FALSE),
                 quantile(sba_rodadas, 0.975, names = FALSE),
                 quantile(todos_tempos_mc, 0.975, names = FALSE))
  )
  
  resumo_tempo_por_HA <- tibble(
    Cluster   = nome_cluster,
    Rodada_HA = seq_len(N_mc_HA),
    SOC       = soc_rodadas,
    SBA       = sba_rodadas,
    Media_seg = rowMeans(tempos_mc_interno),
    IC95_Inf  = apply(tempos_mc_interno, 1, quantile, probs = 0.025, names = FALSE),
    IC95_Sup  = apply(tempos_mc_interno, 1, quantile, probs = 0.975, names = FALSE)
  )
  
  mapa_intensidade <- pontos %>%
    mutate(
      cluster_true = Y_true,
      CIF_medio    = cif_medio
    )
  
  # Store all outputs for this cluster
  resultados_todos_clusters[[nome_cluster]] <- list(
    codigos_cluster     = codigos_cluster,
    RR                  = RR_calc,
    E_c_H0              = E_H0,
    E_c_HA              = E_HA,
    resumo_metricas     = resumo_metricas,
    resumo_tempo_por_HA = resumo_tempo_por_HA,
    soc_rodadas         = soc_rodadas,
    sba_rodadas         = sba_rodadas,
    tempos_mc_interno   = tempos_mc_interno,
    mapa_intensidade    = mapa_intensidade
  )
  
  tabela_resumo_geral[[nome_cluster]] <- resumo_metricas
  tabela_intensidades[[paste0("CIF_", nome_cluster)]] <- cif_medio
}

# Consolidate summary table and save full results to disk (.rds)
resumo_geral_cif <- bind_rows(tabela_resumo_geral)
print(resumo_geral_cif, n = Inf)

saveRDS(
  list(
    resumo_geral        = resumo_geral_cif,
    tabela_intensidades = tabela_intensidades,
    detalhes_clusters   = resultados_todos_clusters
  ),
  file = "resultados_CIF_HA_todos_clusters.rds"
)

# ==============================================================================
# 5.5 Export full simulation report to a plain-text file
# ==============================================================================
arquivo_txt <- "output_CIF_HA_resultados.txt"
largura_ant <- getOption("width")
options(width = 1000)

sink(arquivo_txt)
tryCatch({
  cat("================================================================================\n")
  cat("SIMULATION REPORT - CIF UNDER H_A (ARTIFICIAL CLUSTERS)\n")
  cat(sprintf("Generated on: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  cat("================================================================================\n\n")
  
  cat("1. GENERAL SIMULATION PARAMETERS\n")
  cat("--------------------------------------------------------------------------------\n")
  cat(sprintf("Number of regions (m)          : %d\n", m))
  cat(sprintf("Total population (P_total)     : %.0f\n", P_total))
  cat(sprintf("Unique circular zones (Z)      : %d\n", n_zonas))
  cat(sprintf("Simulated total cases (C)      : %d\n", C_total))
  cat(sprintf("Target power                   : %.4f\n", poder_esperado))
  cat(sprintf("Significance level (alpha)     : %.4f\n", alpha))
  cat(sprintf("Outer Monte Carlo runs (H_A)   : %d\n", N_mc_HA))
  cat(sprintf("Inner Monte Carlo runs (CIF)   : %d\n", N_mc_CIF))
  cat(sprintf("Base random seed               : %d\n\n", semente_base))
  
  cat("2. CONSOLIDATED SUMMARY (SOC, SBA, AND INNER MC RUNTIME)\n")
  cat("--------------------------------------------------------------------------------\n")
  print(as.data.frame(resumo_geral_cif), row.names = FALSE)
  cat("\n")
  
  cat("3. DETAILED RESULTS PER CLUSTER (BY H_A RUN)\n")
  cat("--------------------------------------------------------------------------------\n")
  for (nome_cluster in names(resultados_todos_clusters)) {
    det <- resultados_todos_clusters[[nome_cluster]]
    cat(sprintf("\n>>> %s\n", nome_cluster))
    cat(sprintf("Cluster region IDs (%d regions): %s\n",
                length(det$codigos_cluster),
                paste(det$codigos_cluster, collapse = ", ")))
    cat(sprintf("RR = %.6f | E[c | H0] = %.4f | E[c | HA] = %.4f\n\n",
                det$RR, det$E_c_H0, det$E_c_HA))
    
    cat("Summary metrics:\n")
    print(as.data.frame(det$resumo_metricas), row.names = FALSE)
    cat("\nMetrics and inner runtime per H_A run:\n")
    print(as.data.frame(det$resumo_tempo_por_HA), row.names = FALSE)
    cat("\n")
  }
  
  cat("4. MEAN CIF INTENSITY BY REGION\n")
  cat("--------------------------------------------------------------------------------\n")
  print(as.data.frame(tabela_intensidades), row.names = FALSE)
  cat("\n================================================================================\n")
  cat("END OF REPORT\n")
  cat("================================================================================\n")
}, finally = {
  sink()
  options(width = largura_ant)
})

cat(sprintf("\nText report saved to: %s\n", arquivo_txt))

# ==============================================================================
# 6. Generate and export PDF heatmaps (one per cluster)
# ==============================================================================
data(neast)
sf_use_s2(FALSE)

estados <- neast %>%
  mutate(estado = substr(id, 1, 2)) %>%
  group_by(estado) %>%
  summarise(geometry = st_union(geometry), .groups = "drop")

cores_pers <- c(
  '#FFFFCB', '#FFF7BC', '#FFF7BC', '#FFF7BC', '#FFF19C',
  '#F2E77E', '#F2E77E', '#F4E987', '#F1E876', '#F1E96B',
  '#F0EB5F', '#EFED52', '#EFEF46', '#F6ED45', '#FEEC44',
  '#FCD446', '#FBBB48', '#F9A139', '#FE9929', '#EC7014',
  '#C7662AFF', '#D84D16', '#CC4C02', '#993404', '#662506'
)

mapas_cif <- list()

for (nome_cluster in names(resultados_todos_clusters)) {
  dados_cl <- resultados_todos_clusters[[nome_cluster]]$mapa_intensidade %>%
    transmute(
      ponto     = as.character(ponto),
      valor_cif = CIF_medio
    )
  
  if (any(as.character(neast$id) %in% dados_cl$ponto)) {
    neast_cif <- neast %>%
      mutate(id_chr = as.character(id)) %>%
      left_join(dados_cl, by = c("id_chr" = "ponto"))
  } else {
    neast_cif <- neast %>%
      mutate(valor_cif = dados_cl$valor_cif)
  }
  
  p <- ggplot() +
    geom_sf(
      data = neast_cif,
      aes(fill = valor_cif),
      color = "gray50",
      linewidth = 0.2
    ) +
    geom_sf(
      data = estados,
      fill = NA,
      color = "black",
      linewidth = 0.6
    ) +
    scale_fill_gradientn(
      colours = cores_pers,
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.2),
      labels = number_format(accuracy = 0.1),
      name = NULL
    ) +
    guides(
      fill = guide_colorbar(
        barwidth = 0.8,
        barheight = 8
      )
    ) +
    theme_void() +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.88, 0.35),
      legend.background = element_rect(fill = "transparent", color = NA),
      plot.caption = element_text(hjust = 0.5, size = 10, margin = margin(t = 8))
    )
  
  mapas_cif[[nome_cluster]] <- p
  
  arquivo_pdf <- sprintf("heatmap_CIF_%s.pdf", nome_cluster)
  ggsave(arquivo_pdf, plot = p, width = 6.3, height = 5.85, units = "in", bg = "white")
  cat(sprintf("Heatmap saved: %s\n", arquivo_pdf))
}
