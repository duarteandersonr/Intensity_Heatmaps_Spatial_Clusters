# ==============================================================================
# Selective Intensity Function (SIF) under H_A - Artificial Cluster Evaluation
# (Memory-Safe & High-Performance Version)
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
library(compiler)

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
poder_esperado <- 0.999           # Target statistical power under H_A
alpha          <- 0.05            # Significance level
N_mc_HA        <- 100              # Outer Monte Carlo runs under H_A
N_mc_SIF       <- 1000            # Inner Monte Carlo replications for SIF
max_pop        <- 0.5 * P_total   # Maximum population cap per window (50%)
semente_base   <- 1001            # Fixed seed per cluster for paired CIF/SIF runs

# Selective Set thresholds (gamma = 1.00 is handled directly by the circular scan)
Gamma_grid_menor <- c(0.90, 0.75, 0.50, 0.40, 0.25, 0.20, 0.10, 0.05)
n_gamma_menor    <- length(Gamma_grid_menor)

# ==============================================================================
# 3. Helper functions (compiled for speed)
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

# Fast vectorized Poisson log-likelihood ratio
calcular_llr_fast <- cmpfun(function(cz, muz, C) {
  res <- numeric(length(cz))
  ok <- (cz > muz) & (cz > 0) & (cz < C)
  if (any(ok)) {
    c_ok  <- cz[ok]
    mu_ok <- muz[ok]
    res[ok] <- c_ok * log(c_ok / mu_ok) + (C - c_ok) * log((C - c_ok) / (C - mu_ok))
  }
  res
})

# Circular Occupancy CO(z) using precomputed transposed matrix P_circ_t
calcular_co_fast <- cmpfun(function(z_idx, pop_vec, P_circ_t) {
  k <- length(z_idx)
  if (k == 1L) return(1.0)
  pz <- sum(pop_vec[z_idx])
  sub_Pt <- P_circ_t[z_idx, z_idx, drop = FALSE]
  min_pop_circ <- Inf
  for (j in seq_len(k)) {
    mx <- max(sub_Pt[, j])
    if (mx < min_pop_circ) min_pop_circ <- mx
  }
  pz / min_pop_circ
})

# Soft Overlap Coefficient (SOC)
calcular_soc <- function(Y, H) {
  denom <- min(sum(Y), sum(H))
  if (denom == 0) return(0)
  sum(pmin(Y, H)) / denom
}

# Soft Balanced Accuracy (SBA)
calcular_sba <- function(Y, H) {
  0.5 * (mean(H[Y == 1]) + (1 - mean(H[Y == 0])))
}

# ==============================================================================
# 4. One-time spatial precomputation (lightweight, zero symbol-table leaks)
# ==============================================================================
cat("Precomputing spatial structures for SIF...\n")
mat_dist <- as.matrix(dist(pontos[, c("x", "y")], method = "euclidean"))

vizinhos_centro <- vector("list", m)
P_circ <- matrix(0, nrow = m, ncol = m)

for (i in seq_len(m)) {
  d_i <- mat_dist[i, ]
  ord <- order(d_i)
  
  # Cumulative population handling exact distance ties properly
  d_ord <- d_i[ord]
  p_acum <- cumsum(pop[ord])
  ult_empate <- !duplicated(d_ord, fromLast = TRUE)
  idx_ult <- which(ult_empate)
  grp <- findInterval(seq_len(m) - 0.5, c(0, idx_ult))
  P_circ[i, ord] <- p_acum[idx_ult[grp]]
  
  limite <- sum(p_acum <= max_pop)
  if (limite < 1L) limite <- 1L
  vizinhos_centro[[i]] <- ord[seq_len(limite)]
}

# Transpose P_circ once so CO lookups read contiguous columns
P_circ_t <- t(P_circ)
rm(P_circ, mat_dist)

# Pack neighbor lists into a padded matrix (L_max x m) to vectorize all centers at once
L_max <- max(lengths(vizinhos_centro))
M_viz <- matrix(m + 1L, nrow = L_max, ncol = m)
for (i in seq_len(m)) {
  v_i <- vizinhos_centro[[i]]
  M_viz[seq_len(length(v_i)), i] <- v_i
}
M_viz_vec     <- as.integer(M_viz)
valid_viz_vec <- M_viz_vec <= m
idx_ends      <- seq_len(m - 1L) * L_max
pop_pad       <- c(pop, 0)
pop_M_viz     <- pop_pad[M_viz_vec]

# Precompute expected counts for the circular scan (gamma = 1.00) directly on M_viz
mu_ind   <- C_total * (pop / P_total)
fator_mu <- C_total / P_total

cs_p_circ    <- cumsum(pop_M_viz * valid_viz_vec)
muz_circ_all <- (cs_p_circ - rep(c(0, cs_p_circ[idx_ends]), each = L_max)) * fator_mu
n_zonas_circ <- sum(valid_viz_vec)

# ==============================================================================
# 5. Main batch loop across all artificial clusters
# ==============================================================================
resultados_todos_clusters_sif <- list()
tabela_resumo_geral_sif       <- list()
tabela_intensidades_sif       <- pontos %>% select(ponto, x, y, populacao)

for (nome_cluster in names(lista_clusters)) {
  set.seed(semente_base) # Reset seed per cluster to stay paired with CIF
  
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
  cat(sprintf("Running SIF under H_A: %s (%d regions | RR = %.4f)\n",
              nome_cluster, sum(Y_true), RR_calc))
  cat("==================================================================\n")
  flush.console()
  
  soc_rodadas       <- numeric(N_mc_HA)
  sba_rodadas       <- numeric(N_mc_HA)
  matriz_SIF        <- matrix(0, nrow = N_mc_HA, ncol = m)
  tempos_mc_interno <- matrix(0, nrow = N_mc_HA, ncol = N_mc_SIF)
  
  for (r in seq_len(N_mc_HA)) {
    # Draw a single realization under H_A to serve as the "observed" map
    casos_supostos <- as.vector(rmultinom(1, size = C_total, prob = prob_HA))
    
    # Inner SIF Monte Carlo loop
    contagem <- numeric(m)
    prob_emp <- casos_supostos / C_total
    
    ultimo_marco <- -1
    cat(sprintf("\r  [%s] Outer H_A: %d/%d | Inner SIF: 0/%d (0%%)",
                nome_cluster, r, N_mc_HA, N_mc_SIF))
    flush.console()
    
    for (k in seq_len(N_mc_SIF)) {
      t_ini <- proc.time()[["elapsed"]]
      
      c_sim     <- as.vector(rmultinom(1, size = C_total, prob = prob_emp))
      c_sim_pad <- c(c_sim, 0)
      c_M_viz   <- c_sim_pad[M_viz_vec]
      
      # Step A: Fast circular scan (gamma = 1.00) on M_viz -> exact bound T_circ
      cs_c_circ   <- cumsum(c_M_viz * valid_viz_vec)
      cz_circ_all <- cs_c_circ - rep(c(0, cs_c_circ[idx_ends]), each = L_max)
      
      ok_circ <- valid_viz_vec & (cz_circ_all > muz_circ_all) & (cz_circ_all > 0) & (cz_circ_all < C_total)
      if (any(ok_circ)) {
        idx_c_ok <- which(ok_circ)
        c_ok     <- cz_circ_all[idx_c_ok]
        mu_ok    <- muz_circ_all[idx_c_ok]
        llr_c_ok <- c_ok * log(c_ok / mu_ok) + (C_total - c_ok) * log((C_total - c_ok) / (C_total - mu_ok))
        T_circ   <- max(llr_c_ok)
      } else {
        T_circ <- 0
      }
      
      if (T_circ > 0) {
        # Store only integer references (pos, gamma_idx, llr) - zero strings allocated
        cand_pos_list <- vector("list", n_gamma_menor + 1L)
        cand_gam_list <- vector("list", n_gamma_menor + 1L)
        cand_llr_list <- vector("list", n_gamma_menor + 1L)
        
        melhores_c <- which(llr_c_ok >= T_circ - 1e-12)
        cand_pos_list[[1L]] <- idx_c_ok[melhores_c]
        cand_gam_list[[1L]] <- rep(0L, length(melhores_c)) # 0L = circular scan (gamma = 1.00)
        cand_llr_list[[1L]] <- llr_c_ok[melhores_c]
        
        # Step B: Vectorized Selective Sets evaluation across all centers
        lambda_i      <- calcular_llr_fast(c_sim, mu_ind, C_total)
        ordem_regioes <- order(lambda_i, runif(m), decreasing = TRUE)
        em_S_list     <- vector("list", n_gamma_menor)
        
        for (g_i in seq_len(n_gamma_menor)) {
          k_top <- max(1L, floor(Gamma_grid_menor[g_i] * m))
          em_S  <- logical(m + 1L)
          em_S[ordem_regioes[seq_len(k_top)]] <- TRUE
          em_S_list[[g_i]] <- em_S
          
          mask_vec <- em_S[M_viz_vec]
          
          cs_c   <- cumsum(c_M_viz * mask_vec)
          cz_all <- cs_c - rep(c(0, cs_c[idx_ends]), each = L_max)
          
          cs_p    <- cumsum(pop_M_viz * mask_vec)
          muz_all <- (cs_p - rep(c(0, cs_p[idx_ends]), each = L_max)) * fator_mu
          
          ok <- mask_vec & (cz_all > muz_all) & (cz_all > 0) & (cz_all < C_total)
          if (any(ok)) {
            idx_ok <- which(ok)
            c_ok   <- cz_all[idx_ok]
            mu_ok  <- muz_all[idx_ok]
            llr_ok <- c_ok * log(c_ok / mu_ok) + (C_total - c_ok) * log((C_total - c_ok) / (C_total - mu_ok))
            
            bons_rel <- which(llr_ok >= T_circ - 1e-12)
            if (length(bons_rel) > 0L) {
              cand_pos_list[[g_i + 1L]] <- idx_ok[bons_rel]
              cand_gam_list[[g_i + 1L]] <- rep(g_i, length(bons_rel))
              cand_llr_list[[g_i + 1L]] <- llr_ok[bons_rel]
            }
          }
        }
        
        # Step C: Online Pareto front extraction (sorted by LLR desc, with early stop)
        all_pos <- unlist(cand_pos_list, use.names = FALSE)
        all_gam <- unlist(cand_gam_list, use.names = FALSE)
        all_llr <- unlist(cand_llr_list, use.names = FALSE)
        
        ord_c <- order(all_llr, decreasing = TRUE)
        
        pareto_zones <- list()
        pareto_llr   <- numeric(0)
        pareto_co    <- numeric(0)
        n_p          <- 0L
        max_co       <- -1
        ult_llr      <- Inf
        
        for (idx_o in ord_c) {
          li <- all_llr[idx_o]
          
          # Early exit: once max_co == 1.0, strictly smaller LLR can never enter Pareto
          if (max_co >= 1.0 - 1e-12 && li < ult_llr - 1e-12) break
          
          pos   <- all_pos[idx_o]
          g_i   <- all_gam[idx_o]
          col_j <- ((pos - 1L) %/% L_max) + 1L
          row_r <- ((pos - 1L) %% L_max) + 1L
          v_sub <- M_viz[seq_len(row_r), col_j]
          
          if (g_i == 0L) {
            z_cand <- sort(v_sub)
            co_val <- 1.0
          } else {
            z_cand <- sort(v_sub[em_S_list[[g_i]][v_sub]])
            co_val <- calcular_co_fast(z_cand, pop, P_circ_t)
          }
          
          if (co_val > max_co + 1e-12) {
            # If tied in LLR with previous Pareto entries, this higher CO dominates them
            if (n_p > 0L && abs(li - ult_llr) <= 1e-12) {
              while (n_p > 0L && abs(pareto_llr[n_p] - li) <= 1e-12) {
                n_p <- n_p - 1L
              }
            }
            n_p <- n_p + 1L
            pareto_zones[[n_p]] <- z_cand
            pareto_llr[n_p]     <- li
            pareto_co[n_p]      <- co_val
            max_co              <- co_val
            ult_llr             <- li
          } else if (abs(co_val - max_co) <= 1e-12 && abs(li - ult_llr) <= 1e-12) {
            # Exact (LLR, CO) tie: keep only if the zone is not already in the tie group
            ja_existe <- FALSE
            j_chk <- n_p
            while (j_chk >= 1L && abs(pareto_llr[j_chk] - li) <= 1e-12) {
              if (identical(pareto_zones[[j_chk]], z_cand)) {
                ja_existe <- TRUE
                break
              }
              j_chk <- j_chk - 1L
            }
            if (!ja_existe) {
              n_p <- n_p + 1L
              pareto_zones[[n_p]] <- z_cand
              pareto_llr[n_p]     <- li
              pareto_co[n_p]      <- co_val
            }
          }
        }
        
        if (n_p > 0L) {
          for (p_i in seq_len(n_p)) {
            z_p <- pareto_zones[[p_i]]
            contagem[z_p] <- contagem[z_p] + 1
          }
        }
      }
      
      tempos_mc_interno[r, k] <- proc.time()[["elapsed"]] - t_ini
      
      # Update progress on screen every 5% of the inner Monte Carlo
      pct_atual <- floor((k / N_mc_SIF) * 100)
      marco_5   <- (pct_atual %/% 5) * 5
      if (marco_5 > ultimo_marco && marco_5 > 0) {
        ultimo_marco <- marco_5
        cat(sprintf(
          "\r  [%s] Outer H_A: %d/%d | Inner SIF: %d/%d (%d%% | last MC: %.3fs)   ",
          nome_cluster, r, N_mc_HA, k, N_mc_SIF, marco_5, tempos_mc_interno[r, k]
        ))
        flush.console()
      }
    }
    cat("\n")
    
    # Normalize intensity map to [0, 1] and evaluate SOC / SBA
    H_r <- if (max(contagem) > 0) contagem / max(contagem) else contagem
    matriz_SIF[r, ] <- H_r
    soc_rodadas[r]  <- calcular_soc(Y_true, H_r)
    sba_rodadas[r]  <- calcular_sba(Y_true, H_r)
    
    # Keep RAM usage flat between outer H_A runs
    gc(FALSE)
  }
  
  todos_tempos_mc <- as.vector(tempos_mc_interno)
  sif_medio       <- colMeans(matriz_SIF)
  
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
      SIF_medio    = sif_medio
    )
  
  # Store all outputs for this cluster
  resultados_todos_clusters_sif[[nome_cluster]] <- list(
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
  
  tabela_resumo_geral_sif[[nome_cluster]] <- resumo_metricas
  tabela_intensidades_sif[[paste0("SIF_", nome_cluster)]] <- sif_medio
}

# Consolidate summary table and save full results to disk (.rds)
resumo_geral_sif <- bind_rows(tabela_resumo_geral_sif)
print(resumo_geral_sif, n = Inf)

saveRDS(
  list(
    resumo_geral        = resumo_geral_sif,
    tabela_intensidades = tabela_intensidades_sif,
    detalhes_clusters   = resultados_todos_clusters_sif
  ),
  file = "resultados_SIF_HA_todos_clusters.rds"
)

# ==============================================================================
# 5.5 Export full simulation report to a plain-text file
# ==============================================================================
arquivo_txt <- "output_SIF_HA_resultados.txt"
largura_ant <- getOption("width")
options(width = 1000)

sink(arquivo_txt)
tryCatch({
  cat("================================================================================\n")
  cat("SIMULATION REPORT - SIF UNDER H_A (ARTIFICIAL CLUSTERS)\n")
  cat(sprintf("Generated on: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  cat("================================================================================\n\n")
  
  cat("1. GENERAL SIMULATION PARAMETERS\n")
  cat("--------------------------------------------------------------------------------\n")
  cat(sprintf("Number of regions (m)          : %d\n", m))
  cat(sprintf("Total population (P_total)     : %.0f\n", P_total))
  cat(sprintf("Circular windows evaluated     : %d\n", n_zonas_circ))
  cat(sprintf("Gamma grid                     : 1.00, %s\n", paste(Gamma_grid_menor, collapse = ", ")))
  cat(sprintf("Simulated total cases (C)      : %d\n", C_total))
  cat(sprintf("Target power                   : %.4f\n", poder_esperado))
  cat(sprintf("Significance level (alpha)     : %.4f\n", alpha))
  cat(sprintf("Outer Monte Carlo runs (H_A)   : %d\n", N_mc_HA))
  cat(sprintf("Inner Monte Carlo runs (SIF)   : %d\n", N_mc_SIF))
  cat(sprintf("Base random seed               : %d\n\n", semente_base))
  
  cat("2. CONSOLIDATED SUMMARY (SOC, SBA, AND INNER MC RUNTIME)\n")
  cat("--------------------------------------------------------------------------------\n")
  print(as.data.frame(resumo_geral_sif), row.names = FALSE)
  cat("\n")
  
  cat("3. DETAILED RESULTS PER CLUSTER (BY H_A RUN)\n")
  cat("--------------------------------------------------------------------------------\n")
  for (nome_cluster in names(resultados_todos_clusters_sif)) {
    det <- resultados_todos_clusters_sif[[nome_cluster]]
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
  
  cat("4. MEAN SIF INTENSITY BY REGION\n")
  cat("--------------------------------------------------------------------------------\n")
  print(as.data.frame(tabela_intensidades_sif), row.names = FALSE)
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

mapas_sif <- list()

for (nome_cluster in names(resultados_todos_clusters_sif)) {
  dados_cl <- resultados_todos_clusters_sif[[nome_cluster]]$mapa_intensidade %>%
    transmute(
      ponto     = as.character(ponto),
      valor_sif = SIF_medio
    )
  
  if (any(as.character(neast$id) %in% dados_cl$ponto)) {
    neast_sif <- neast %>%
      mutate(id_chr = as.character(id)) %>%
      left_join(dados_cl, by = c("id_chr" = "ponto"))
  } else {
    neast_sif <- neast %>%
      mutate(valor_sif = dados_cl$valor_sif)
  }
  
  p <- ggplot() +
    geom_sf(
      data = neast_sif,
      aes(fill = valor_sif),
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
  
  mapas_sif[[nome_cluster]] <- p
  
  arquivo_pdf <- sprintf("heatmap_SIF_%s.pdf", nome_cluster)
  ggsave(arquivo_pdf, plot = p, width = 6.3, height = 5.85, units = "in", bg = "white")
  cat(sprintf("Heatmap saved: %s\n", arquivo_pdf))
}
