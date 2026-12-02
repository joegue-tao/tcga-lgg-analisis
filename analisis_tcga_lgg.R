# ==============================================================================
# TÍTULO: Estatus de IDH y asociación SQSTM1/HAVCR2/PDCD1 en LGG (TCGA-LGG)
# AUTOR: Joel Gutiérrez Bello
# DESCRIPCIÓN: Flujo reproducible para el análisis de expresión diferencial,
#   correlación de Spearman (global, estratificada y comparación por z de Fisher)
#   y supervivencia global (Kaplan-Meier / Log-Rank y regresión de Cox con
#   diagnóstico de riesgos proporcionales mediante cox.zph) en la cohorte
#   TCGA PanCancer Atlas Lower-Grade Glioma (LGG).
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. LIBRERÍAS Y RUTAS
# ------------------------------------------------------------------------------
library(dplyr)
library(survival)
library(ggplot2)
library(broom)

# Carpeta con los archivos descargados de cBioPortal (por defecto "data/")
dir_datos <- "data"
if (!dir.exists(dir_datos)) {
  dir_datos <- "~/Desktop"
}

dir.create("resultados", showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. CARGA E INTEGRACIÓN DE MATRICES (cBioPortal / TCGA PanCancer Atlas)
# ------------------------------------------------------------------------------
clinicos <- read.delim(
  file.path(dir_datos, "lgg_tcga_pan_can_atlas_2018_clinical_data.tsv"),
  stringsAsFactors = FALSE
) %>%
  rename(SAMPLE_ID = sampleId)

# Se conserva SAMPLE_ID para restringir la cohorte a pacientes con perfil
# mutacional completo (n = 497). El estatus de IDH se toma de SUBTYPE.
mutaciones <- read.delim(
  file.path(dir_datos, "mutations.txt"),
  stringsAsFactors = FALSE
) %>%
  select(SAMPLE_ID) %>%
  distinct()

expresion <- read.delim(
  file.path(dir_datos, "mRNA Expression, RSEM (Batch normalized from Illumina HiSeq_RNASeqV2).txt"),
  stringsAsFactors = FALSE
) %>%
  select(SAMPLE_ID, PDCD1_expr = PDCD1, HAVCR2_expr = HAVCR2, SQSTM1_expr = SQSTM1)

datos_maestros <- clinicos %>%
  inner_join(mutaciones, by = "SAMPLE_ID") %>%
  inner_join(expresion, by = "SAMPLE_ID")

# ------------------------------------------------------------------------------
# 2. CURACIÓN DE VARIABLES
# ------------------------------------------------------------------------------
datos_maestros <- datos_maestros %>%
  mutate(
    # Estatus de IDH (IDH1/2) y codeleción 1p/19q desde SUBTYPE (TCGA).
    # Categorías de referencia: "MUT" y "Codel". Casos sin anotación quedan como NA.
    IDH_status = factor(case_when(
      SUBTYPE == "LGG_IDHwt" ~ "WT",
      SUBTYPE %in% c("LGG_IDHmut-codel", "LGG_IDHmut-non-codel") ~ "MUT"
    ), levels = c("MUT", "WT")),

    Codel_1p19q = factor(case_when(
      SUBTYPE == "LGG_IDHmut-codel" ~ "Codel",
      SUBTYPE %in% c("LGG_IDHmut-non-codel", "LGG_IDHwt") ~ "Non-codel"
    ), levels = c("Codel", "Non-codel")),

    # Supervivencia global
    Tiempo_Meses = as.numeric(OS_MONTHS),
    Estado_Vital = ifelse(grepl("1|DECEASED", OS_STATUS, ignore.case = TRUE), 1, 0),

    # Transformación log2(x + 1) para visualización y modelos continuos
    PD1_log2    = log2(PDCD1_expr + 1),
    TIM3_log2   = log2(HAVCR2_expr + 1),
    SQSTM1_log2 = log2(SQSTM1_expr + 1),

    # Dicotomización por la mediana de la cohorte (referencia: "Bajo")
    PD1_Nivel    = factor(ifelse(PDCD1_expr  > median(PDCD1_expr,  na.rm = TRUE), "Alto", "Bajo"), levels = c("Bajo", "Alto")),
    TIM3_Nivel   = factor(ifelse(HAVCR2_expr > median(HAVCR2_expr, na.rm = TRUE), "Alto", "Bajo"), levels = c("Bajo", "Alto")),
    SQSTM1_Nivel = factor(ifelse(SQSTM1_expr > median(SQSTM1_expr, na.rm = TRUE), "Alto", "Bajo"), levels = c("Bajo", "Alto")),

    # Covariables clínicas
    AGE_numeric = as.numeric(AGE),
    GRADE_clean = factor(case_when(
      grepl("G2", GRADE, ignore.case = TRUE) ~ "G2",
      grepl("G3", GRADE, ignore.case = TRUE) ~ "G3"
    ), levels = c("G2", "G3"))
  )

cat("Cohorte consolidada (n):", nrow(datos_maestros), "\n")
cat("\nIDH_status vs SUBTYPE:\n")
print(table(datos_maestros$IDH_status, datos_maestros$SUBTYPE, useNA = "ifany"))
cat("\nCodel_1p19q:\n")
print(table(datos_maestros$Codel_1p19q, useNA = "ifany"))
cat("\nGrado histológico:\n")
print(table(datos_maestros$GRADE_clean, useNA = "ifany"))
cat("\nEventos (1 = fallecido) por estatus de IDH:\n")
print(table(IDH = datos_maestros$IDH_status, Evento = datos_maestros$Estado_Vital, useNA = "ifany"))

# ------------------------------------------------------------------------------
# 3. PRUEBA DE NORMALIDAD (Shapiro-Wilk)
# ------------------------------------------------------------------------------
cat("\n--- 3. Shapiro-Wilk ---\n")
for (g in c("HAVCR2_expr", "PDCD1_expr", "SQSTM1_expr")) {
  cat(g, "\n")
  print(shapiro.test(na.omit(datos_maestros[[g]])))
}

# ------------------------------------------------------------------------------
# 4. MANN-WHITNEY U + TAMAÑO DEL EFECTO (r) + AJUSTE FDR (BH)
# ------------------------------------------------------------------------------
analizar_mw <- function(variable, grupo, nombre_gen) {
  df_sub <- data.frame(val = variable, grp = grupo) %>% na.omit()
  test   <- wilcox.test(val ~ grp, data = df_sub, exact = FALSE)
  z_val  <- qnorm(test$p.value / 2)
  r_val  <- abs(z_val) / sqrt(nrow(df_sub))

  med_mut <- median(df_sub$val[df_sub$grp == "MUT"])
  med_wt  <- median(df_sub$val[df_sub$grp == "WT"])

  data.frame(
    Gen = nombre_gen,
    n_MUT = sum(df_sub$grp == "MUT"),
    n_WT  = sum(df_sub$grp == "WT"),
    Mediana_MUT = med_mut,
    Mediana_WT  = med_wt,
    Dif_Medianas = med_wt - med_mut,
    p_raw = test$p.value,
    r_efecto = r_val
  )
}

res_mw <- bind_rows(
  analizar_mw(datos_maestros$PDCD1_expr,  datos_maestros$IDH_status, "PDCD1 (PD-1)"),
  analizar_mw(datos_maestros$HAVCR2_expr, datos_maestros$IDH_status, "HAVCR2 (TIM-3)"),
  analizar_mw(datos_maestros$SQSTM1_expr, datos_maestros$IDH_status, "SQSTM1 (p62)")
) %>%
  mutate(p_FDR = p.adjust(p_raw, method = "BH"))

cat("\n--- 4. Mann-Whitney U + r + FDR ---\n")
print(res_mw)

# Figura 1: boxplots en escala log2 con r y p_FDR
etiquetas <- res_mw %>%
  mutate(Panel = paste0(Gen, "\nr = ", round(r_efecto, 2),
                        "; p_FDR = ", format(p_FDR, digits = 2, scientific = TRUE))) %>%
  select(Gen, Panel)

df_box <- bind_rows(
  datos_maestros %>% transmute(Gen = "PDCD1 (PD-1)",   IDH_status, expr = PD1_log2),
  datos_maestros %>% transmute(Gen = "HAVCR2 (TIM-3)", IDH_status, expr = TIM3_log2),
  datos_maestros %>% transmute(Gen = "SQSTM1 (p62)",   IDH_status, expr = SQSTM1_log2)
) %>%
  filter(!is.na(IDH_status)) %>%
  left_join(etiquetas, by = "Gen")

fig1 <- ggplot(df_box, aes(x = IDH_status, y = expr, fill = IDH_status)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 0.6, alpha = 0.3) +
  facet_wrap(~ Panel, scales = "free_y") +
  scale_fill_manual(values = c(MUT = "steelblue", WT = "indianred")) +
  labs(x = "Estatus de IDH", y = "Expresión de ARNm, log2(RSEM + 1)") +
  theme_minimal() +
  theme(legend.position = "none")
ggsave("resultados/Figura_1_Boxplots_IDH.pdf", fig1, width = 10, height = 4.5)

# ------------------------------------------------------------------------------
# 5. CORRELACIÓN DE SPEARMAN (GLOBAL Y ESTRATIFICADA) + FDR + Z DE FISHER
# ------------------------------------------------------------------------------
una_cor <- function(df, x, y, grupo, par) {
  t <- cor.test(df[[x]], df[[y]], method = "spearman", exact = FALSE)
  data.frame(
    Grupo = grupo,
    Par = par,
    n = nrow(df),
    rho = unname(t$estimate),
    p_raw = t$p.value
  )
}

d_mut <- filter(datos_maestros, IDH_status == "MUT")
d_wt  <- filter(datos_maestros, IDH_status == "WT")

res_cor <- bind_rows(
  una_cor(datos_maestros, "SQSTM1_expr", "HAVCR2_expr", "Todos", "SQSTM1 vs HAVCR2 (TIM-3)"),
  una_cor(datos_maestros, "SQSTM1_expr", "PDCD1_expr",  "Todos", "SQSTM1 vs PDCD1 (PD-1)"),
  una_cor(d_mut,          "SQSTM1_expr", "HAVCR2_expr", "MUT",   "SQSTM1 vs HAVCR2 (TIM-3)"),
  una_cor(d_mut,          "SQSTM1_expr", "PDCD1_expr",  "MUT",   "SQSTM1 vs PDCD1 (PD-1)"),
  una_cor(d_wt,           "SQSTM1_expr", "HAVCR2_expr", "WT",    "SQSTM1 vs HAVCR2 (TIM-3)"),
  una_cor(d_wt,           "SQSTM1_expr", "PDCD1_expr",  "WT",    "SQSTM1 vs PDCD1 (PD-1)")
) %>%
  mutate(p_FDR = p.adjust(p_raw, method = "BH"))

cat("\n--- 5. Spearman (global y por grupo de IDH) + FDR ---\n")
print(res_cor)

comparar_spearman_fisher <- function(r1, n1, r2, n2, par) {
  z1 <- atanh(r1)
  z2 <- atanh(r2)
  se_fisher <- sqrt(1 / (n1 - 3) + 1 / (n2 - 3))
  se_bw     <- sqrt((1 + r1^2 / 2) / (n1 - 3) + (1 + r2^2 / 2) / (n2 - 3))
  z_f  <- (z1 - z2) / se_fisher
  z_bw <- (z1 - z2) / se_bw
  data.frame(
    Par = par,
    rho_WT = r1,
    rho_MUT = r2,
    z_Fisher = z_f,
    p_Fisher = 2 * pnorm(-abs(z_f)),
    z_BonettWright = z_bw,
    p_BonettWright = 2 * pnorm(-abs(z_bw))
  )
}

res_fisher <- bind_rows(
  comparar_spearman_fisher(res_cor$rho[5], res_cor$n[5], res_cor$rho[3], res_cor$n[3], "SQSTM1 vs HAVCR2 (WT vs MUT)"),
  comparar_spearman_fisher(res_cor$rho[6], res_cor$n[6], res_cor$rho[4], res_cor$n[4], "SQSTM1 vs PDCD1 (WT vs MUT)")
)

cat("\n--- 5b. Comparación de correlaciones entre WT y MUT (z de Fisher) ---\n")
print(res_fisher)

# Figura 2: SQSTM1 vs TIM-3 coloreada por estatus de IDH
fig2 <- datos_maestros %>%
  filter(!is.na(IDH_status)) %>%
  ggplot(aes(x = SQSTM1_log2, y = TIM3_log2, color = IDH_status)) +
  geom_point(alpha = 0.5, size = 1.2) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE) +
  scale_color_manual(values = c(MUT = "steelblue", WT = "indianred")) +
  labs(
    title = "SQSTM1 vs TIM-3 según estatus de IDH",
    x = "SQSTM1, log2(RSEM + 1)",
    y = "HAVCR2 (TIM-3), log2(RSEM + 1)",
    color = "IDH"
  ) +
  theme_minimal()
ggsave("resultados/Figura_2_Correlacion_SQSTM1_TIM3.pdf", fig2, width = 7, height = 6)

# ------------------------------------------------------------------------------
# 6. KAPLAN-MEIER Y PRUEBA LOG-RANK (FDR)
# ------------------------------------------------------------------------------
niveles <- c("TIM3_Nivel", "PD1_Nivel", "SQSTM1_Nivel")
nombres <- c("TIM-3", "PD-1", "SQSTM1")

res_km <- bind_rows(lapply(seq_along(niveles), function(i) {
  f  <- as.formula(paste("Surv(Tiempo_Meses, Estado_Vital) ~", niveles[i]))
  lr <- survdiff(f, data = datos_maestros)
  data.frame(
    Marcador = paste(nombres[i], "(Alto vs Bajo)"),
    ChiSq = lr$chisq,
    p_raw = pchisq(lr$chisq, df = 1, lower.tail = FALSE)
  )
})) %>%
  mutate(p_FDR = p.adjust(p_raw, method = "BH"))

cat("\n--- 6. Log-Rank univariado + FDR ---\n")
print(res_km)

pdf("resultados/Figura_3_KaplanMeier.pdf", width = 12, height = 4.5)
par(mfrow = c(1, 3))
for (i in seq_along(niveles)) {
  f   <- as.formula(paste("Surv(Tiempo_Meses, Estado_Vital) ~", niveles[i]))
  fit <- survfit(f, data = datos_maestros)
  cat("\nSupervivencia según", nombres[i], "\n")
  print(fit)
  plot(fit, col = c("deepskyblue", "purple"), lwd = 2, mark.time = TRUE,
       xlab = "Tiempo (meses)", ylab = "Probabilidad de supervivencia global",
       main = paste("Supervivencia global según", nombres[i]))
  legend("bottomleft", legend = c(paste(nombres[i], "Bajo"), paste(nombres[i], "Alto")),
         col = c("deepskyblue", "purple"), lwd = 2, bty = "n")
  legend("topright", legend = paste0("Log-Rank p_FDR = ", format(res_km$p_FDR[i], digits = 2)),
         bty = "n")
}
dev.off()

# ------------------------------------------------------------------------------
# 7. MODELOS DE COX Y DIAGNÓSTICO DE RIESGOS PROPORCIONALES (cox.zph)
# ------------------------------------------------------------------------------
# 7A) Modelo principal (dicotomizado)
modelo_cox_principal <- coxph(
  Surv(Tiempo_Meses, Estado_Vital) ~ TIM3_Nivel + PD1_Nivel + SQSTM1_Nivel +
    IDH_status + Codel_1p19q + AGE_numeric + GRADE_clean,
  data = datos_maestros
)
zph_principal <- cox.zph(modelo_cox_principal)
cat("\n--- 7A. Cox principal (dicotomizado) ---\n")
print(summary(modelo_cox_principal))
cat("\ncox.zph (modelo principal):\n")
print(zph_principal)

# 7B) Sensibilidad (i): expresión continua en escala log2(x + 1)
modelo_cox_continuo <- coxph(
  Surv(Tiempo_Meses, Estado_Vital) ~ TIM3_log2 + PD1_log2 + SQSTM1_log2 +
    IDH_status + Codel_1p19q + AGE_numeric + GRADE_clean,
  data = datos_maestros
)
zph_continuo <- cox.zph(modelo_cox_continuo)
cat("\n--- 7B. Cox continuo (log2) ---\n")
print(summary(modelo_cox_continuo))
cat("\ncox.zph (modelo continuo):\n")
print(zph_continuo)

# 7C) Sensibilidad (ii): interacción IDH x TIM-3
modelo_cox_interaccion <- coxph(
  Surv(Tiempo_Meses, Estado_Vital) ~ TIM3_Nivel * IDH_status + PD1_Nivel + SQSTM1_Nivel +
    Codel_1p19q + AGE_numeric + GRADE_clean,
  data = datos_maestros
)
cat("\n--- 7C. Cox con interacción IDH x TIM-3 ---\n")
print(summary(modelo_cox_interaccion))

# 7D) Sensibilidad (iii): estratificado por IDH y grado histológico
modelo_cox_estrat <- coxph(
  Surv(Tiempo_Meses, Estado_Vital) ~ TIM3_Nivel + PD1_Nivel + SQSTM1_Nivel +
    strata(IDH_status, GRADE_clean) + Codel_1p19q + AGE_numeric,
  data = datos_maestros
)
zph_estrat <- cox.zph(modelo_cox_estrat)
cat("\n--- 7D. Cox estratificado por IDH y grado ---\n")
print(summary(modelo_cox_estrat))
cat("\ncox.zph (modelo estratificado):\n")
print(zph_estrat)

# ------------------------------------------------------------------------------
# 8. FOREST PLOT DEL MODELO PRINCIPAL (Figura 4)
# ------------------------------------------------------------------------------
resultados_cox <- tidy(modelo_cox_principal, exponentiate = TRUE, conf.int = TRUE) %>%
  mutate(
    Variable = case_when(
      term == "TIM3_NivelAlto"       ~ "TIM-3 Alto (vs Bajo)",
      term == "PD1_NivelAlto"        ~ "PD-1 Alto (vs Bajo)",
      term == "SQSTM1_NivelAlto"     ~ "SQSTM1 Alto (vs Bajo)",
      term == "IDH_statusWT"         ~ "IDH silvestre (vs mutado)",
      term == "Codel_1p19qNon-codel" ~ "Sin codeleción 1p/19q (vs con codeleción)",
      term == "GRADE_cleanG3"        ~ "Grado III (vs grado II)",
      term == "AGE_numeric"          ~ "Edad (por cada año)",
      TRUE ~ term
    ),
    Significancia = ifelse(p.value < 0.05, "Significativo", "No significativo")
  )

grafico_forest <- ggplot(resultados_cox,
                         aes(x = estimate, y = reorder(Variable, estimate), color = Significancia)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray30", linewidth = 0.8) +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high), width = 0.2, linewidth = 1.2, orientation = "y") +
  geom_point(size = 4) +
  scale_color_manual(values = c("Significativo" = "firebrick", "No significativo" = "gray60")) +
  scale_x_log10(breaks = c(0.5, 1, 2, 3, 4)) +
  labs(
    title = "Modelo multivariado de Cox en gliomas de grado inferior",
    subtitle = paste0("n = ", modelo_cox_principal$n, "; eventos = ", modelo_cox_principal$nevent),
    x = "Hazard Ratio (escala logarítmica, IC 95%)",
    y = ""
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 11, face = "bold", color = "black"),
    axis.text.x = element_text(size = 11, color = "black"),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    legend.position = "none",
    panel.grid.minor = element_blank()
  )
ggsave("resultados/Figura_4_ForestPlot_Cox.pdf", plot = grafico_forest, width = 9.5, height = 6, device = "pdf")

# ------------------------------------------------------------------------------
# 9. EXPORTAR TABLAS Y METADATOS DE SESIÓN
# ------------------------------------------------------------------------------
write.csv(res_mw,         "resultados/tabla_MannWhitney.csv",        row.names = FALSE)
write.csv(res_cor,        "resultados/tabla_Spearman.csv",           row.names = FALSE)
write.csv(res_fisher,     "resultados/tabla_Fisher_Spearman.csv",    row.names = FALSE)
write.csv(res_km,         "resultados/tabla_LogRank.csv",            row.names = FALSE)
write.csv(resultados_cox, "resultados/tabla_Cox_principal.csv",      row.names = FALSE)
write.csv(tidy(modelo_cox_continuo,    exponentiate = TRUE, conf.int = TRUE), "resultados/tabla_Cox_continuo.csv",     row.names = FALSE)
write.csv(tidy(modelo_cox_interaccion, exponentiate = TRUE, conf.int = TRUE), "resultados/tabla_Cox_interaccion.csv",  row.names = FALSE)
write.csv(tidy(modelo_cox_estrat,      exponentiate = TRUE, conf.int = TRUE), "resultados/tabla_Cox_estratificado.csv", row.names = FALSE)
write.csv(as.data.frame(zph_principal$table)  %>% tibble::rownames_to_column("term"), "resultados/cox_zph_principal.csv",    row.names = FALSE)
write.csv(as.data.frame(zph_continuo$table)   %>% tibble::rownames_to_column("term"), "resultados/cox_zph_continuo.csv",     row.names = FALSE)
write.csv(as.data.frame(zph_estrat$table)     %>% tibble::rownames_to_column("term"), "resultados/cox_zph_estratificado.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "resultados/sessionInfo.txt")

cat("\nAnálisis completado. Resultados guardados en 'resultados/'.\n")