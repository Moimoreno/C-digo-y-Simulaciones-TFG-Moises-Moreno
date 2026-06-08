## Load data

library("fdaPOIFD")
library(ggplot2)
library(dplyr)
library(reshape2)
library("ddalpha")
source("FNmejorada.R")
library(DiceOptim)
library(fda.usc)
source("funcionesTFG.R")
library(tidyr)
library(doParallel)
library(foreach)
library(fda.usc)
library(MASS)
library(mgcv)


load("quantile_data_moises_TFG.RData")
#load("C:/Users/Usuario/OneDrive/Desktop/Universidad/TFG/quantile_data_moises_TFG.RData")

## "price_Qmat" contains the matrix of curves in price_Qmat (each row is one curve)
## Each column is one point of the domain of the curves (quatiles from 0 to 1)
## Rownames are the names of the curves (one per hour)

# The vector outliers contains the position in price_Qmat of the curves that are outliers
# the names are the names of the curves 

## The goal is to study why these curves are outlier based on the alpha function
## New: Compute one alpha function for each outlier



dim(price_Qmat)
length(outliers)


matplot(t(price_Qmat), type = "l", lty = 1, col = "lightgrey", 
        xlab = "Puntos del dominio (Cuantiles)", 
        ylab = "Precio", 
        main = "Curvas de Precio: Normales vs Outliers")
matlines(t(price_Qmat[outliers, ]), type = "l", lty = 1, lwd = 2, col = "red")
legend("topleft", legend = c("Curvas Normales", "Outliers"), 
       col = c("lightgrey", "red"), lty = 1, lwd = c(1, 2))

alpha_puntitos <- function(datos_punto, etiqueta, grid_alpha) {
  
  n_curvas <- nrow(datos_punto) 
  resultados <- numeric(length(grid_alpha))
  
  for (i in seq_along(grid_alpha)) {
    a <- grid_alpha[i]
    
    # Calculamos outliers para este alpha
    valores <- POIFD_alpha(datos_punto, alpha = a)
    outlier <- boxplot(valores, plot = FALSE)$out
    
    # Calculamos mcc 
    if (length(outlier) > 0) {
      mcc_val <- calculoMCC(pos_reales = etiqueta, n.curves = n_curvas, pos_detectadas = as.numeric(names(outlier)))
      
      # Si el MCC da NA (por división por cero), lo forzamos a 0
      resultados[i] <- ifelse(is.na(mcc_val), 0, mcc_val)
      
    } else {
      resultados[i] <- 0
    }
  }
  
  mejor_a <- which.max(resultados) 
  
  if (length(mejor_a) == 0) {
    return(list(
      mejor_alpha = grid_alpha[1], # Asignamos el primer alpha del grid por defecto
      mejor_score = 0
    ))
  }
  
  return(list(
    mejor_alpha = grid_alpha[mejor_a],
    mejor_score = resultados[mejor_a]
  ))
}
func_alpha_puntos2 <- function(datos, outliers_reales, grid_alpha, plot ) {
  if(missing(plot)) { plot <- TRUE}
  m_prueba <- t(datos)
  n_puntos <- ncol(m_prueba) 
  
  mejores_alphas_por_punto <- numeric(n_puntos)
  mejores_scores_por_punto <- numeric(n_puntos)
  
  
  
  clasif <- outliers_reales
  
  
  for (i in 1:n_puntos) {
    
    columna_i <- m_prueba[, i, drop = FALSE]
    
    # Buscamos el mejor alpha
    division_alpha <- alpha_puntitos(
      datos_punto = columna_i, 
      etiqueta = clasif, 
      grid_alpha = grid_alpha
    )
    
    mejores_alphas_por_punto[i] <- division_alpha$mejor_alpha
    mejores_scores_por_punto[i] <- division_alpha$mejor_score
    
  }
  
  if(plot) {
    # Gráfico de alpha óptimo
    plot(1:n_puntos, mejores_alphas_por_punto, type = "s", col = "blue", lwd = 2,
         main = "Evolución del Parámetro Alpha Óptimo en el Tiempo",
         xlab = "Punto Temporal (Índice de columna)", 
         ylab = "Mejor Valor de Alpha",
         ylim = c(min(grid_alpha), max(grid_alpha)))
    
    # Valores de mcc
    plot(1:n_puntos, mejores_scores_por_punto, type = "l", col = "red", lwd = 2,
         main = "Precisión Máxima por Punto Temporal",
         xlab = "Punto Temporal", ylab = "Precisión (Score)")
  }
  return(list(mejores_alphas_por_punto = mejores_alphas_por_punto, mejores_scores_por_punto = mejores_scores_por_punto))
}


analisis_outliers_unico <- function(datos, outliers_reales, grid_alpha) {
  
  
  # Determinar el número de curvas
  if (inherits(datos, "fdata")) {
    n.curves <- nrow(datos$data)
  } else {
    n.curves <- nrow(datos)
  }
  
  pos_reales <- outliers_reales
  pos_normales <- setdiff(1:n.curves, pos_reales)
  
  calcular_metricas <- function(detectados) {
    TP <- sum(detectados %in% pos_reales)
    FP <- sum(detectados %in% pos_normales)
    FN <- length(pos_reales) - TP
    TN <- length(pos_normales) - FP
    
    pc <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
    pf <- ifelse((FP + TN) == 0, NA, FP / (FP + TN))
    
    mcc_num <- (TP * TN) - (FP * FN)
    mcc_den <- sqrt(as.numeric(TP + FP) * as.numeric(TP + FN) * as.numeric(TN + FP) * as.numeric(TN + FN))
    mcc <- ifelse(mcc_den == 0, 0, mcc_num / mcc_den)
    
    return(c(pc = pc, pf = pf, mcc = mcc))
  }
  
  # Alpha Constante
  
  mat_mcc <- numeric(length(grid_alpha))
  lista_outliers_const <- list()
  metricas_const_temp <- list()
  
  for (i in seq_along(grid_alpha)) {
    a_actual <- grid_alpha[i]
    detectados <- boxplotPOFD_alpha(datos, depth = "AL", alpha = a_actual, plot = FALSE)$all.out
    
    mets <- calcular_metricas(detectados)
    mat_mcc[i] <- mets["mcc"]
    metricas_const_temp[[i]] <- mets
    lista_outliers_const[[i]] <- detectados
  }
  
  # Nos quedamos con el Alpha que dio el mejor MCC
  posi_sim <- which.max(mat_mcc)
  mejor_alpha_const <- grid_alpha[posi_sim]
  outliers_constante <- lista_outliers_const[[posi_sim]]
  metricas_constante <- metricas_const_temp[[posi_sim]]
  
  # Alpha Puntos 
  
  sol_puntos <- func_alpha_puntos2(datos = datos, outliers_reales = pos_reales, grid_alpha = grid_alpha, plot = FALSE)
  outliers_puntos <- boxplotPOFD_alpha_puntos(datos, grid_alpha = sol_puntos$mejores_alphas_por_punto, plot = FALSE)$all.out
  metricas_puntos <- calcular_metricas(outliers_puntos)
  
  # MBD
  outliers_mbd <- boxplotPOFD_alpha(datos, depth = "MBD", plot = FALSE)$all.out
  metricas_mbd <- calcular_metricas(outliers_mbd)
  
  
  df_metricas <- data.frame(
    Metodo = c("Alpha Puntos", "Alpha Constante Optimo", "MBD Clásico"),
    pc = c(metricas_puntos["pc"], metricas_constante["pc"], metricas_mbd["pc"]),
    pf = c(metricas_puntos["pf"], metricas_constante["pf"], metricas_mbd["pf"]),
    MCC = c(metricas_puntos["mcc"], metricas_constante["mcc"], metricas_mbd["mcc"])
  )
  rownames(df_metricas) <- NULL
  
  # Redondeamos solo las columnas numéricas (de la 2 a la 4)
  df_metricas[, 2:4] <- round(df_metricas[, 2:4], 4)
  
  cat(" Resultados\n")
  print(df_metricas)
  
  resultados_finales <- list(
    Metricas = df_metricas,
    Outliers_Detectados = list(
      Alpha_Puntos = outliers_puntos,
      Alpha_Constante_Optimo = outliers_constante,
      MBD = outliers_mbd
    ),
    Parametros_Usados = list(
      Mejor_Alpha_Constante = mejor_alpha_const,
      Alphas_Puntos_Vector = sol_puntos$mejores_alphas_por_punto
    )
  )
  
  return(resultados_finales)
}


m <- price_Qmat
rownames(m) <- NULL
colnames(m) <- NULL
b <- outliers
names(b) <- NULL

#Para ver como funciona con cada curva de outlier

elegido <- b[3]
no_elegidos <- setdiff(b, elegido)
conjunto_final <- setdiff(1:nrow(m), no_elegidos)
m <- m[conjunto_final,]
nuevo_indice <- which(conjunto_final == elegido)


r1 <- (analisis_outliers_unico(
  datos = t(m), 
  outliers_reales = nuevo_indice, 
  grid_alpha = c(seq(0.5, 8, by = 0.5), 9:16)
))

resultados_totales <- list()

# if (file.exists("progreso_b.txt")) file.remove("progreso_b.txt")

cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

clusterExport(cl, c("m", "b", "analisis_outliers_unico", "boxplotPOFD_alpha", 
                    "func_alpha_puntos", "boxplotPOFD_alpha_puntos"))

resultados_totales <- foreach(i = seq_along(b), .packages = c("fda.usc")) %dopar% {
  
  elegido <- b[i]
  no_elegidos <- setdiff(b, elegido)
  conjunto_final <- setdiff(1:nrow(m), no_elegidos)
  
  m_temp <- m[conjunto_final, ]
  
  nuevo_indice <- which(conjunto_final == elegido)
  
  resultado <- (analisis_outliers_unico(
    datos = t(m_temp), 
    outliers_reales = nuevo_indice, 
    grid_alpha = seq(0.5, 16, by = 0.5)
  ))
  
  #cat(paste("Iteracion", i, "de", length(b), "completada a las", format(Sys.time(), "%H:%M:%S"), "\n"), file = "progreso_b.txt", append = TRUE)
  
  return(resultado)
}

stopCluster(cl)

#resultados_totales

alphas_constantes <- sapply(resultados_totales, function(x) x$Parametros_Usados$Mejor_Alpha_Constante)

alphas_funcionales <- sapply(resultados_totales, function(x) x$Parametros_Usados$Alphas_Puntos_Vector)

mediana_funcional <- apply(alphas_funcionales, 1, median, na.rm = TRUE)


frecuencias <- table(factor(alphas_constantes, levels = seq(0.5, 16, by = 0.5)))
barplot(frecuencias, 
        main = "Frecuencia de Alpha Constante", 
        xlab = expression(alpha), 
        ylab = "Frecuencia Total", 
        col = "#4682B4", 
        border = "white",
        las = 1, 
        cex.names = 0.7)

matplot(alphas_funcionales, 
        type = "l", 
        lty = 1, 
        col = rgb(0.6, 0.6, 0.6, 0.3), 
        main = "Funciones Alpha con Mediana", 
        xlab = "Instante de Tiempo (Puntos)", 
        ylab = expression(alpha),
        las = 1,
        ylim = c(0.5, 16))

lines(mediana_funcional, col = "red", lwd = 3)


saveRDS(resultados_totales, file = "resultados_analisis_oferta.rds")

resultados_totales2 <- list()




# Prueba 2


#if (file.exists("progreso_b.txt")) file.remove("progreso_b.txt")

cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

clusterExport(cl, c("m", "b", "analisis_outliers_unico", "boxplotPOFD_alpha", 
                    "func_alpha_puntos", "boxplotPOFD_alpha_puntos"))

resultados_totales2 <- foreach(i = seq_along(b), .packages = c("fda.usc")) %dopar% {
  
  elegido <- b[i]
  no_elegidos <- setdiff(b, elegido)
  conjunto_final <- setdiff(1:nrow(m), no_elegidos)
  
  m_temp <- m[conjunto_final, ]
  
  nuevo_indice <- which(conjunto_final == elegido)
  
  resultado <- (analisis_outliers_unico(
    datos = t(m_temp), 
    outliers_reales = nuevo_indice, 
    grid_alpha = c(seq(0.5, 8, by = 0.5), 9:16)
  ))
  
 # cat(paste("Iteracion", i, "de", length(b), "completada a las", format(Sys.time(), "%H:%M:%S"), "\n"), file = "progreso_b.txt", append = TRUE)
  
  return(resultado)
}

stopCluster(cl)





alphas_constantes2 <- sapply(resultados_totales2, function(x) x$Parametros_Usados$Mejor_Alpha_Constante)

alphas_funcionales2 <- sapply(resultados_totales2, function(x) x$Parametros_Usados$Alphas_Puntos_Vector)

mediana_funcional2 <- apply(alphas_funcionales2, 1, median, na.rm = TRUE)


frecuencias2 <- table(factor(alphas_constantes2, levels = seq(0.5, 16, by = 0.5)))
barplot(frecuencias2, 
        main = "Frecuencia de Alpha Constante", 
        xlab = expression(alpha), 
        ylab = "Frecuencia Total", 
        col = "#4682B4", 
        border = "white",
        las = 1, 
        cex.names = 0.7)

matplot(alphas_funcionales2, 
        type = "l", 
        lty = 1, 
        col = rgb(0.6, 0.6, 0.6, 0.3), 
        main = "Funciones Alpha con Mediana", 
        xlab = "Instante de Tiempo (Puntos)", 
        ylab = expression(alpha),
        las = 1,
        ylim = c(0.5, 16))

lines(mediana_funcional2, col = "red", lwd = 3)

df_todos2 <- do.call(rbind, lapply(resultados_totales2, function(x) x$Metricas))

medias2 <- aggregate(cbind(pc, pf, MCC) ~ Metodo, data = df_todos2, FUN = mean, na.rm = TRUE)
sds2 <- aggregate(cbind(pc, pf, MCC) ~ Metodo, data = df_todos2, FUN = sd, na.rm = TRUE)

resumen_final2 <- data.frame(
  Metodo = medias2$Metodo,
  Media_pc = round(medias2$pc, 4),
  SD_pc = round(sds2$pc, 4),
  Media_pf = round(medias2$pf, 4),
  SD_pf = round(sds2$pf, 4),
  Media_MCC = round(medias2$MCC, 4),
  SD_MCC = round(sds2$MCC, 4)
)

print(resumen_final2)


saveRDS(resultados_totales2, file = "resultados_analisis_oferta2.rds")





indices_normales <- setdiff(1:nrow(m), b)

set.seed(1)
curvas_aleatorias <- sample(indices_normales, 300)

conjunto_final <- indices_normales
m_temp <- m[conjunto_final, ]




#if (file.exists("progreso_c.txt")) file.remove("progreso_c.txt")

cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

clusterExport(cl, c("curvas_aleatorias", "conjunto_final", "m_temp", 
                    "analisis_outliers_unico", "boxplotPOFD_alpha", 
                    "func_alpha_puntos", "boxplotPOFD_alpha_puntos"))

resultados_totales3 <- foreach(i = seq_along(curvas_aleatorias), .packages = c("fda.usc")) %dopar% {
  
  elegido <- curvas_aleatorias[i]
  nuevo_indice <- which(conjunto_final == elegido)
  
  resultado <- (analisis_outliers_unico(
    datos = t(m_temp), 
    outliers_reales = nuevo_indice, 
    grid_alpha = c(seq(0.5, 8, by = 0.5), 9:16)
  ))
  
#  cat(paste("Iteracion", i, "de", length(curvas_aleatorias), "completada a las", format(Sys.time(), "%H:%M:%S"), "\n"), file = "progreso_c.txt", append = TRUE)
  
  return(resultado)
}

stopCluster(cl)




alphas_constantes3 <- sapply(resultados_totales3, function(x) x$Parametros_Usados$Mejor_Alpha_Constante)

alphas_funcionales3 <- sapply(resultados_totales3, function(x) x$Parametros_Usados$Alphas_Puntos_Vector)

mediana_funcional3 <- apply(alphas_funcionales3, 1, median, na.rm = TRUE)


frecuencias3 <- table(factor(alphas_constantes3, levels = seq(0.5, 16, by = 0.5)))
barplot(frecuencias3, 
        main = "Frecuencia de Alpha Constante", 
        xlab = expression(alpha), 
        ylab = "Frecuencia Total", 
        col = "#4682B4", 
        border = "white",
        las = 1, 
        cex.names = 0.7)

matplot(alphas_funcionales3, 
        type = "l", 
        lty = 1, 
        col = rgb(0.6, 0.6, 0.6, 0.3), 
        main = "Funciones Alpha con Mediana", 
        xlab = "Instante de Tiempo (Puntos)", 
        ylab = expression(alpha),
        las = 1,
        ylim = c(0.5, 16))

lines(mediana_funcional3, col = "red", lwd = 3)

df_todos3 <- do.call(rbind, lapply(resultados_totales3, function(x) x$Metricas))

medias3 <- aggregate(cbind(pc, pf, MCC) ~ Metodo, data = df_todos3, FUN = mean, na.rm = TRUE)
sds3 <- aggregate(cbind(pc, pf, MCC) ~ Metodo, data = df_todos3, FUN = sd, na.rm = TRUE)

resumen_final3 <- data.frame(
  Metodo = medias3$Metodo,
  Media_pc = round(medias3$pc, 4),
  SD_pc = round(sds3$pc, 4),
  Media_pf = round(medias3$pf, 4),
  SD_pf = round(sds3$pf, 4),
  Media_MCC = round(medias3$MCC, 4),
  SD_MCC = round(sds3$MCC, 4)
)

print(resumen_final3)

saveRDS(resultados_totales3, file = "resultados_analisis_oferta3.rds")


