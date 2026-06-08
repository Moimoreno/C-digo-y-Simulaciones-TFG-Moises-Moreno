library("fdaPOIFD")
library(ggplot2)
library(dplyr)
library(reshape2)
library("ddalpha")
source("FNmejorada.R")
library(DiceOptim)
library(fda.usc)


# Creación modelos de detección de outliers

cov.fun=function(d,k,c,mu){ k*exp(-c*d^mu) 
}

modelo1 <- function(n.curves, grid) {
  t = seq(0, 1, len = grid)
  
  d = dist(t, upper = TRUE, diag = TRUE)
  d.matrix = as.matrix(d)
  t.cov = cov.fun(d.matrix, 1, 1, 1)
  
  L = chol(t.cov)
  
  mu = 4 * t
  
  e = matrix(rnorm(n.curves * grid), grid, n.curves)
  lista_Res = mu + t(L) %*% e
  
  lista_Outliers = integer(0)
  
  return(list(lista_Res = lista_Res, lista_Outliers = lista_Outliers))
}

modelo2 <- function(n.curves, grid, n.outliers){
  t=seq(0,1,len=grid)
  d=dist(t,upper=T,diag=T)
  d.matrix=as.matrix(d)
  #covariance function in time
  t.cov=cov.fun(d.matrix,1,1,1)
  # Cholesky Decomposition
  L=chol(t.cov)
  mu=4*t
  k = 6
  if (missing(n.outliers)) { C = rbinom(n.curves, 1, 0.1) 
  } else  # si queremos hacer lo mismo que haciamos antes
  {C = sample(c(rep(1, n.outliers), rep(0, n.curves - n.outliers)))} # si queremos hacerlo eligiendo el numero de outliers
  s = 2 * rbinom(n.curves, 1, 0.5) - 1
  cs.m = matrix(C * s, grid, n.curves, byrow = T)
  e = matrix(rnorm(n.curves * grid), grid, n.curves)
  lista_Res = mu + t(L) %*% e + k * cs.m
  lista_Outliers = which(C == 1)
  
  return(list(lista_Res = lista_Res, lista_Outliers = lista_Outliers))
}


modelo3 <- function(n.curves, grid, n.outliers){
  t=seq(0,1,len=grid)
  d=dist(t,upper=T,diag=T)
  d.matrix=as.matrix(d)
  #covariance function in time
  t.cov=cov.fun(d.matrix,1,1,1)
  # Cholesky Decomposition
  L=chol(t.cov)
  mu=4*t
  k = 6
  y <- NULL # Para que no de problema al iniciar cada vuelta del bucle
  if (missing(n.outliers)) { C = rbinom(n.curves, 1, 0.1) 
  } else  # si queremos hacer lo mismo que haciamos antes
  {C = sample(c(rep(1, n.outliers), rep(0, n.curves - n.outliers)))} # si queremos hacerlo eligiendo el numero de outliers
  for (i in 1:n.curves) {
    ti <- runif(1, 1, grid)
    e <- rnorm(grid)
    z <- mu + t(L) %*% e
    s <- 2 * rbinom(1, 1, 0.5) - 1
    z[floor(ti):grid] <- z[floor(ti):grid] + C[i] * k * s
    y <- cbind(y, z)
  }
  return(list(lista_Res = y, lista_Outliers =  which(C == 1)))
}


modelo4 <- function(n.curves, grid, n.outliers){
  t=seq(0,1,len=grid)
  d=dist(t,upper=T,diag=T)
  d.matrix=as.matrix(d)
  #covariance function in time
  t.cov=cov.fun(d.matrix,1,1,1)
  # Cholesky Decomposition
  L=chol(t.cov)
  mu=4*t
  k = 6
  l = 3
  y <- NULL # Para que no de problema al iniciar cada vuelta del bucle
  if (missing(n.outliers)) { C = rbinom(n.curves, 1, 0.1) 
  } else  # si queremos hacer lo mismo que haciamos antes
  {C = sample(c(rep(1, n.outliers), rep(0, n.curves - n.outliers)))} # si queremos hacerlo eligiendo el numero de outliers
  for (i in 1:n.curves){
    ti <- runif(1,1,50-l)
    e <- rnorm(grid)
    z <- mu+t(L)%*%e
    s <- 2*rbinom(1,1,0.5)-1
    z[floor(ti):floor(ti+l)] <- z[floor(ti):(ti+l)]+C[i]*k*s
    y <- cbind(y,z)
  }
  return(list(lista_Res = y, lista_Outliers =  which(C == 1)))
}


modelo5 <- function(n.curves, grid, n.outliers){
  t=seq(0,1,len=grid)
  d=dist(t,upper=T,diag=T)
  d.matrix=as.matrix(d)
  #covariance function in time
  t.cov=cov.fun(d.matrix,1,1,1)
  # Cholesky Decomposition
  L=chol(t.cov)
  mu=4*t
  k = 6
  t.cov1=cov.fun(d.matrix,8,1,0.2)
  L1=chol(t.cov1)
  y <- NULL # Para que no de problema al iniciar cada vuelta del bucle
  if (missing(n.outliers)) { C = rbinom(n.curves, 1, 0.1) 
  } else  # si queremos hacer lo mismo que haciamos antes
  {C = sample(c(rep(1, n.outliers), rep(0, n.curves - n.outliers)))} # si queremos hacerlo eligiendo el numero de outliers
  for (i in 1:n.curves) {
    e <- rnorm(grid)
    z <- (1-C[i])*(mu+t(L)%*%e)+C[i]*(mu+t(L1)%*%e)
    y <- cbind(y,z)
  }
  return(list(lista_Res = y, lista_Outliers =  which(C == 1)))
}


# Funciones para realizar detección de outliers


conteo_outlier <- function(datos, grid_alpha) {
  
  n_curvas <- ncol(datos)
  K <- length(grid_alpha)
  
  # Vector para contar
  conteo_outliers <- numeric(n_curvas)
  
  
  for (k in 1:K) {
    a <- grid_alpha[k]
    
    outlier <- boxplotPOFD_alpha(datos, depth = "AL", alpha = a, plot = FALSE)$all.out
    
    
    # Vector lógico: TRUE (1) si es outlier, FALSE (0) si no
    posicion <- as.numeric(1:n_curvas %in% outlier)
    
    # 3. Sumar al contador general
    conteo_outliers <- conteo_outliers + posicion
  }
  
  # Calcular el índice F_i (Frecuencia de atipicidad)
  frecuencia_atipicidad <- conteo_outliers / K
  
  # Crear un data.frame con los resultados
  resultados <- data.frame(
    ID_Curva = 1:n_curvas,
    Veces_Detectado = conteo_outliers,
    Frecuencia = frecuencia_atipicidad
  )
  
  return(resultados)
}




calculoMCC <- function(pos_reales, n.curves, pos_detectadas) {
  pos_normales <- setdiff(1:n.curves, pos_reales)
  
  total_TP <- sum(pos_detectadas %in% pos_reales)
  total_FP <- sum((pos_detectadas %in% pos_normales))
  total_FN <- length(pos_reales) - total_TP
  total_TN <- length(pos_normales) - total_FP
  
  mcc_num <- (total_TP * total_TN) - (total_FP * total_FN)
  mcc_den <- sqrt( as.numeric(total_TP + total_FP) * as.numeric(total_TP + total_FN) * as.numeric(total_TN + total_FP) * as.numeric(total_TN + total_FN) )
  
  
  
  mcc <- mcc_num / mcc_den
  return(mcc) 
}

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
# alpha_puntitos <- function(datos_punto, etiqueta, grid_alpha) {
#   
#   n_curvas <- nrow(datos_punto) 
#   resultados <- numeric(length(grid_alpha))
#   
#   for (i in seq_along(grid_alpha)) {
#     a <- grid_alpha[i]
#     
#     # Calculamos outliers para este alpha
#     valores <- POIFD_alpha(datos_punto, alpha = a)
#     outlier <- boxplot(valores, plot = FALSE)$out
#     #boxplotPOFD_alpha(datos_punto, depth = "AL", alpha = a, plot = FALSE)$all.out
#     
#     # Calculamos mcc 
#     if (length(outlier) > 0) {
#       resultados[i] <- calculoMCC(pos_reales = etiqueta, n.curves = n_curvas, pos_detectadas = as.numeric(names(outlier)))
#     } else {resultados[i] <- 0}
#   }
#   mejor_a <- which.max(resultados) 
#   
#   return(list(
#     mejor_alpha = grid_alpha[mejor_a],
#     mejor_score = resultados[mejor_a]
#   ))
# }

POIFD_alpha_puntos <- function(data, phi, grid_alpha){
  
  n <- nrow(data)
  d <- ncol(data)
  
  #pFMD <- apply(data, 2, function(x) {
  #  1 - (2 * abs(1/2 - ecdf(x)(x)))^grid_alpha
  #})
  base_matriz <- apply(data, 2, function(x) {
     2 * abs(1/2 - ecdf(x)(x))
   })
   
   # 2. Elevamos cada columna a su alpha correspondiente de forma segura usando sweep()
  pFMD <- 1 - sweep(base_matriz, MARGIN = 2, STATS = grid_alpha, FUN = "^")
  
  if(missing(phi)){
    POIFD <- apply(pFMD,1,function(x) sum(x,na.rm=TRUE)/d)
  }else{
    phi_mat <- matrix(rep(phi, n), ncol = d)
    wPO_pDepth <- phi_mat*pFMD
    nums <- apply(wPO_pDepth,1,function(x) sum(x,na.rm=TRUE)/d)
    denoms <- apply(phi_mat,1,function(x) sum(x,na.rm=TRUE)/d)
    POIFD <- nums/denoms
  }
  
  if(!is.null(rownames(data))){
    names(POIFD) <- rownames(data)
  }else{
    names(POIFD) <- 1:n
  }
  
  return(POIFD)
}

POIFD_nueva_puntos <- function(data, grid_alpha, phi, t = NULL){
  
  if(is.matrix(data)){
    n <- dim(data)[2]
    
    if(is.null(colnames(data))){colnames(data) <- c(1:n)}
    
    data <- data[rowMeans(is.na(data)) != 1,] #No full NAs
    
  }
  
  # Estimation of O
  if(is.list(data)){
    
    n <- length(data)
    
    if(is.null(names(data))){names(data) <- c(1:n)}
    
    data <- estimate_O_interpolate(data, t, rho = function(x) 1/sqrt(length(x)))
    
    data <- t(data[,colMeans(is.na(data)) != 1])
  }
  
  if(!missing(phi)){phi <- phi[rowMeans(is.na(data)) != 1]}
  
  depth <- POIFD_alpha_puntos(t(data),phi, grid_alpha = grid_alpha)
  
  return(depth)
}


boxplotPOFD_alpha_puntos <- function(data, grid_alpha, centralRegion = 0.5, fmag = 1.5, fdom = 0, plot)
{
  N <- dim(data)[2]
  P <- dim(data)[1]
  w <- (N-rowSums(is.na(data)))/(N)
  
  if(is.null(rownames(data))){rownames(data) <- x <- c(1:P)}else{x <- as.numeric(rownames(data))}
  if(is.null(colnames(data))){colnames(data) <- ids <- c(1:N)}else{ids <- colnames(data)}
  
  mbd.ordered <- sort(POIFD_nueva_puntos(data, grid_alpha = grid_alpha), decreasing = TRUE)
  mbd.ids <- mbd.ordered[ids]
  median <- names(mbd.ordered)[1]
  
  # Magnitude outliers using PoFD MBD
  idCR <- names(mbd.ordered[1:ceiling(N*centralRegion)]) # bagId
  center <- data[,idCR]
  propCR <- rowMeans(!is.na(center))
  
  infCR <- apply(center, 1,function(x) suppressWarnings(min(x, na.rm=TRUE))); infCR[infCR == Inf | infCR == -Inf] = NA
  supCR <- apply(center, 1,function(x) suppressWarnings(max(x, na.rm=TRUE))); supCR[supCR == Inf | supCR == -Inf] = NA
  upperWhisker <- supCR + fmag*(supCR-infCR)
  lowerWhisker <- infCR - fmag*(supCR-infCR)
  
  #outliers rule if fdom = 1 dom.out = mag.out if fdom = 0 dom.out only where there is not CR
  #mag.out includes all the outliers dom.out only the ones determine by a region poorly observed
  
  if(fdom < 1){
    dom.out <- which(colSums(data < lowerWhisker & propCR <= fdom |
                               data > upperWhisker & propCR <= fdom, na.rm = TRUE) != 0)
  }else{
    dom.out <- which(colSums(data < lowerWhisker & propCR < fdom |
                               data > upperWhisker & propCR < fdom, na.rm = TRUE) != 0)
  }
  
  mag.out <- which(colSums( data < lowerWhisker | data > upperWhisker , na.rm = TRUE) != 0)
  if(missing(plot)) {plot = TRUE}
  
  if(plot){
    fdata <- data.frame(id = rep(ids, each = P),
                        x = rep(x, N),
                        y = c(data)
    )
    
    fdataMag <- data.frame(id = rep(mag.out, each = P),
                           x = rep(x, length(mag.out)),
                           y = c(data[,mag.out])
    )
    
    fdataDom <- data.frame(id = rep(dom.out, each = P),
                           x = rep(x, length(dom.out)),
                           y = c(data[,dom.out])
    )
    
    dataWinkler <- data.frame(id = c(rep(1, P), rep(2, P)),
                              x = c(x, rev(x)),
                              y = c(upperWhisker, rev(lowerWhisker)),
                              wcol = c(w, rev(w)))
    
    dataWinklerBars <- data.frame(
      colBar = c(w[ceiling(P/2)], w[ceiling(P/2)]),
      x1 = c(x[ceiling(P/2)], x[ceiling(P/2)]),
      x2 = c(x[ceiling(P/2)], x[ceiling(P/2)]),
      y1 = c(supCR[ceiling(P/2)], infCR[ceiling(P/2)]),
      y2 = c(upperWhisker[ceiling(P/2)], lowerWhisker[ceiling(P/2)])
    )
    
    auxPolygonX <- c(matrix(rep(c(1,2,2,1), P-1), nrow = 4) + matrix(rep(seq(0:c(P-2))-1, each = 4), nrow = 4))
    auxPolygonLowHigh <- c(matrix(rep(c(1,2,P+2,P+1), P-1), nrow = 4) + matrix(rep(seq(0:c(P-2))-1, each = 4), nrow = 4))
    
    dataBand <- data.frame(
      id = rep(factor(1:c(P-1)), each = 4),
      x = x[auxPolygonX],
      y = c(infCR, supCR)[auxPolygonLowHigh],
      wcol = rep(w[2:P], each = 4)
    )
    
    ggplot() +
      geom_polygon(data = dataBand, aes(x = .data$x, y = .data$y, group = .data$id, fill = .data$wcol, color = .data$wcol)) +
      geom_line(data = fdata[fdata$id == median,], aes(x = .data$x, y = .data$y), color = 'yellow', cex = 0.75) +
      geom_line(data = dataWinkler, aes(x = .data$x, y = .data$y, group = .data$id, color = .data$wcol), cex = 1) +
      geom_segment(data = dataWinklerBars, aes(x = .data$x1, y = .data$y1, xend = .data$x2, yend = .data$y2, color =.data$colBar), size = 0.75) +
      geom_line(data = fdataMag, aes(x = .data$x, y = .data$y, group = .data$id), color='blue', cex = 0.75)+
      geom_line(data = fdataDom, aes(x = .data$x, y = .data$y, group = .data$id), color='red', linetype = "dashed", cex = 0.75)+
      scale_fill_gradient(low = "white", high = "black", limits=c(0, 1) , aesthetics = c('fill', "color")) +
      labs(x = "", y ="")+
      theme(legend.position = "none",
            legend.key.size = unit(0.75, "cm"),
            legend.title = element_blank(),
            panel.background = element_blank(),
            plot.title = element_text(hjust = 0.5),
            axis.line = element_line(colour = "black",
                                     size = rel(1))
      ) -> boxplotPartially
    
    
    return(list(fboxplot = boxplotPartially,
                all.out = colnames(data)[unique(c(mag.out, dom.out))],
                magnitude = colnames(data)[mag.out],
                domain = colnames(data)[dom.out]))
    
  }else{
    return(list(all.out = colnames(data)[unique(c(mag.out, dom.out))],
                magnitude = colnames(data)[mag.out],
                domain = colnames(data)[dom.out]))
  }
}

func_alpha_puntos <- function(datos, grid_alpha, plot ) {
  if(missing(plot)) { plot <- TRUE}
  m_prueba <- t(datos)
  n_puntos <- ncol(m_prueba) 
  
  mejores_alphas_por_punto <- numeric(n_puntos)
  mejores_scores_por_punto <- numeric(n_puntos)
  
  conteo <- conteo_outlier(datos,grid_alpha = grid_alpha)
  
  clasif <- as.numeric(rownames(conteo[conteo$Frecuencia > 0, ])) 
  
  #cat("Iniciando optimización para los", n_puntos, "puntos...\n")
  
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


# Función para comparar todos los modelos

alpha_prof_puntos_total <- function(type = c("Modelo2", "Modelo3", "Modelo4", "Modelo5"), n.sim, n.curves, grid, n.outliers, grid_alpha){
  
  modelo <- switch(type,
                   Modelo2 = modelo2,
                   Modelo3 = modelo3,
                   Modelo4 = modelo4,
                   Modelo5 = modelo5)
  
  
  lista_y <- list()    # lista de cada conjunto de datos de cada simulacion
  lista_reales <- list()  # lista de los outliers reales
  clasif <- list()
  
  for (kk in 1:n.sim) {  # Hacemos los conjuntos de datos con datos atípicos y lo añadimos a la lista_y y los outliers a la lista_reales
    set.seed(kk)
    m <- modelo(n.curves, grid, n.outliers)
    
    lista_y[[kk]] = m$lista_Res
    lista_reales[[kk]] = m$lista_Outliers
    
    conteo <- conteo_outlier(lista_y[[kk]],grid_alpha = grid_alpha)
    clasif[[kk]] <- as.numeric(rownames(conteo[conteo$Frecuencia > 0, ])) 
  }
  
  total_TP <- numeric(n.sim) # True positives (en outliers)
  total_TN <- numeric(n.sim) # True negatives (en datos normales)
  total_FP <- numeric(n.sim) # False positives (datos normales clasificados como outlier)
  total_FN <- numeric(n.sim) # False negatives (datos outliers detectados como normales)
  total_pc <- numeric(n.sim)
  total_pf <- numeric(n.sim)
  total_mcc <- numeric(n.sim)
  
  media_pc <- numeric(length(grid_alpha))
  media_pf <- numeric(length(grid_alpha))
  media_mcc <- numeric(length(grid_alpha))
  sd_pc <- numeric(length(grid_alpha))
  sd_pf <- numeric(length(grid_alpha))
  sd_mcc <- numeric(length(grid_alpha))
  
  for (a in 1:length(grid_alpha)) {
    #print(a)
    for (kk in 1:n.sim) {
      a_actual <- grid_alpha[a]
      
      
      pos_detectadas <- boxplotPOFD_alpha(lista_y[[kk]], depth = "AL",  alpha = a_actual, plot = FALSE)$all.out
      pos_reales <- clasif[[kk]]
      pos_normales <- setdiff(1:n.curves,pos_reales)
      
      TP <- sum(pos_detectadas %in% pos_reales)
      FP <- sum((pos_detectadas %in% pos_normales))
      FN <- length(pos_reales) - TP
      TN <- length(pos_normales) - FP
      
      
      total_pc[kk] <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
      total_pf[kk] <- ifelse((FP + TN) == 0, NA, FP / (FP + TN))
      
      mcc_num <- (TP * TN) - (FP * FN)
      mcc_den <- sqrt(as.numeric(TP + FP) * as.numeric(TP + FN) * as.numeric(TN + FP) * as.numeric(TN + FN))
      
      total_mcc[kk] <- ifelse(mcc_den == 0, 0, mcc_num / mcc_den)
      
      
      # Guardamos el resultado en todas las simulaciones de este alpha
      
    }
    
    media_pc[a] <- mean(total_pc, na.rm = TRUE)
    sd_pc[a]    <- sd(total_pc, na.rm = TRUE)
    
    media_pf[a] <- mean(total_pf, na.rm = TRUE)
    sd_pf[a]    <- sd(total_pf, na.rm = TRUE)
    
    media_mcc[a] <- mean(total_mcc, na.rm = TRUE)
    sd_mcc[a]    <- sd(total_mcc, na.rm = TRUE)
    
  }
  ranking <- order(-media_mcc, sd_mcc)
  posi <- ranking[1]
  alpha_optimo <- grid_alpha[posi]
  # print(paste0("El mejor alpha es: ", alpha_optimo))
  # print(paste0("pc: media: ", media_pc[posi], ", sd: ", sd_pc[posi]))
  # print(paste0("pf: media: ", media_pf[posi], ", sd: ", sd_pf[posi]))
  # print(paste0("mcc: media: ", media_mcc[posi],", sd:",  sd_mcc[posi]))
  
  
  # Cogemos 10xn.curves curvas si hay mas de 10 simulaciones para ver cual es la alpha-función para nuestros datos
  
  if(n.sim < 10) {n_ind  <- 1} else {n_ind <- 10}
  
  indices_y <- sample(1:n.sim, n_ind)
  
  d1_entrenamiento <- lapply(indices_y, function(kk) {
    lista_y[[kk]] })
  datos_entrenamiento <- do.call(cbind,d1_entrenamiento)
  
  sol <- func_alpha_puntos(datos = datos_entrenamiento, grid_alpha = grid_alpha)
  
  total_TP1 <- numeric(n.sim) # True positives (en outliers)
  total_TN1 <- numeric(n.sim) # True negatives (en datos normales)
  total_FP1 <- numeric(n.sim) # False positives (datos normales clasificados como outlier)
  total_FN1 <- numeric(n.sim) # False negatives (datos outliers detectados como normales)
  total_pc1 <- numeric(n.sim)
  total_pf1 <- numeric(n.sim)
  total_mcc1 <- numeric(n.sim)
  
  real_pc  <- numeric(n.sim)
  real_pf  <- numeric(n.sim)
  real_mcc <- numeric(n.sim)
  
  total_TP3 <- numeric(n.sim) # True positives (en outliers)
  total_TN3 <- numeric(n.sim) # True negatives (en datos normales)
  total_FP3 <- numeric(n.sim) # False positives (datos normales clasificados como outlier)
  total_FN3 <- numeric(n.sim) # False negatives (datos outliers detectados como normales)
  total_pc3 <- numeric(n.sim)
  total_pf3 <- numeric(n.sim)
  total_mcc3 <- numeric(n.sim)
  
  for (kk in 1:n.sim) {
    pos_detectadas <- boxplotPOFD_alpha_puntos(lista_y[[kk]], grid_alpha = sol$mejores_alphas_por_punto, plot = FALSE)$all.out
    
    pos_detectadas2 <- boxplotPOFD_alpha(lista_y[[kk]], depth = "AL", alpha = alpha_optimo, plot = FALSE)$all.out
    
    pos_detectadas3 <- boxplotPOFD_alpha(lista_y[[kk]], depth = "MBD", plot = FALSE)$all.out
    
    pos_reales <- lista_reales[[kk]]
    pos_normales <- setdiff(1:n.curves,pos_reales)
    
    TP <- sum(pos_detectadas %in% pos_reales)
    FP <- sum((pos_detectadas %in% pos_normales))
    FN <- length(pos_reales) - TP
    TN <- length(pos_normales) - FP
    
    TP2 <- sum(pos_detectadas2 %in% pos_reales)
    FP2 <- sum((pos_detectadas2 %in% pos_normales))
    FN2 <- length(pos_reales) - TP2
    TN2 <- length(pos_normales) - FP2
    
    TP3 <- sum(pos_detectadas3 %in% pos_reales)
    FP3 <- sum((pos_detectadas3 %in% pos_normales))
    FN3 <- length(pos_reales) - TP3
    TN3 <- length(pos_normales) - FP3
    
    
    total_TP1[kk] <- TP
    total_TN1[kk] <- TN
    total_FP1[kk] <- FP
    total_FN1[kk] <- FN
    
    total_TP[kk] <- TP2
    total_TN[kk] <- TN2
    total_FP[kk] <- FP2
    total_FN[kk] <- FN2
    
    total_TP3[kk] <- TP3
    total_TN3[kk] <- TN3
    total_FP3[kk] <- FP3
    total_FN3[kk] <- FN3
    
    total_pc1[kk] <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
    total_pf1[kk] <- ifelse((FP + TN) == 0, NA, FP / (FP + TN))
    
    mcc_num <- (TP * TN) - (FP * FN)
    mcc_den <- sqrt(as.numeric(TP + FP) * as.numeric(TP + FN) * as.numeric(TN + FP) * as.numeric(TN + FN))
    
    total_mcc1[kk] <- ifelse(mcc_den == 0, 0, mcc_num / mcc_den)
    
    real_pc[kk] <- ifelse((TP2 + FN2) == 0, NA, TP2 / (TP2 + FN2))
    real_pf[kk] <- ifelse((FP2 + TN2) == 0, NA, FP2 / (FP2 + TN2))
    
    mcc_num <- (TP2 * TN2) - (FP2 * FN2)
    mcc_den <- sqrt(as.numeric(TP2 + FP2) * as.numeric(TP2 + FN2) * as.numeric(TN2 + FP2) * as.numeric(TN2 + FN2))
    
    real_mcc[kk] <- ifelse(mcc_den == 0, 0, mcc_num / mcc_den)
    
    total_pc3[kk] <- ifelse((TP3 + FN3) == 0, NA, TP3 / (TP3 + FN3))
    total_pf3[kk] <- ifelse((FP3 + TN3) == 0, NA, FP3 / (FP3 + TN3))
    
    mcc_num <- (TP3 * TN3) - (FP3 * FN3)
    mcc_den <- sqrt(as.numeric(TP3 + FP3) * as.numeric(TP3 + FN3) * as.numeric(TN3 + FP3) * as.numeric(TN3 + FN3))
    
    total_mcc3[kk] <- ifelse(mcc_den == 0, 0, mcc_num / mcc_den)
    # Guardamos el resultado en todas las simulaciones de este alpha
    
  }
  
  media_pc <- mean(total_pc1, na.rm = TRUE)
  sd_pc    <- sd(total_pc1, na.rm = TRUE)
  
  media_pf <- mean(total_pf1, na.rm = TRUE)
  sd_pf    <- sd(total_pf1, na.rm = TRUE)
  
  media_mcc <- mean(total_mcc1, na.rm = TRUE)
  sd_mcc    <- sd(total_mcc1, na.rm = TRUE)
  
  media_pc_a <- mean(real_pc, na.rm = TRUE)
  sd_pc_a    <- sd(real_pc, na.rm = TRUE)
  
  media_pf_a <- mean(real_pf, na.rm = TRUE)
  sd_pf_a    <- sd(real_pf, na.rm = TRUE)
  
  media_mcc_a <- mean(real_mcc, na.rm = TRUE)
  sd_mcc_a    <- sd(real_mcc, na.rm = TRUE)
  
  media_pc_b <- mean(total_pc3, na.rm = TRUE)
  sd_pc_b    <- sd(total_pc3, na.rm = TRUE)
  
  media_pf_b <- mean(total_pf3, na.rm = TRUE)
  sd_pf_b    <- sd(total_pf3, na.rm = TRUE)
  
  media_mcc_b <- mean(total_mcc3, na.rm = TRUE)
  sd_mcc_b    <- sd(total_mcc3, na.rm = TRUE)
  
  print("Función alpha")
  print(paste0("pc: media: ", media_pc, ", sd: ", sd_pc))
  print(paste0("pf: media: ", media_pf, ", sd: ", sd_pf))
  print(paste0("mcc: media: ", media_mcc,", sd: ",  sd_mcc))
  
  print(paste0("Alpha único ", alpha_optimo))
  print(paste0("pc: media: ", media_pc_a, ", sd: ", sd_pc_a))
  print(paste0("pf: media: ", media_pf_a, ", sd: ", sd_pf_a))
  print(paste0("mcc: media: ", media_mcc_a,", sd: ",  sd_mcc_a))
  
  print("MBD")
  print(paste0("pc: media: ", media_pc_b, ", sd: ", sd_pc_b))
  print(paste0("pf: media: ", media_pf_b, ", sd: ", sd_pf_b))
  print(paste0("mcc: media: ", media_mcc_b,", sd: ",  sd_mcc_b))
  
  
  resultados_finales <- list(
    
    Resumen1 = data.frame(
      Metrica = c("pc", "pf", "MCC"),
      Media = c(media_pc, media_pf, media_mcc),
      SD = c(sd_pc, sd_pf, sd_mcc)
    ),
    Resumen2 = data.frame(
      Metrica = c("pc", "pf", "MCC"),
      Media = c(media_pc_a, media_pf_a, media_mcc_a),
      SD = c(sd_pc_a, sd_pf_a, sd_mcc_a)
    ),
    Resumen3 = data.frame(
      Metrica = c("pc", "pf", "MCC"),
      Media = c(media_pc_b, media_pf_b, media_mcc_b),
      SD = c(sd_pc_b, sd_pf_b, sd_mcc_b)
    )
  )
  
  return(resultados_finales)
}





# Generar datos de problema de clasificación


SampleUnif=function(a,b,n,p){
  sample=matrix(0*c(1:(2*n)),ncol=2)
  size=0
  while (size < n){
    dato=runif(2,min=-1,max=1)
    if (sum(dato^2)<b^2 & sum(dato^2)>a^2){
      dato[1]=dato[1]-1+2*p*round(runif(1))
      size=size+1
      sample[size,]=dato
    }
  }
  sample
}


modelo1Clasif <- function(n_datos1, n_datos2,n_test) {
  if(missing(n_datos2)){n_datos2 = n_datos1}
  n<-51
  tt<-seq(0,1,len=n)
  k0<-1.1
  # Model 1
  mu0<-30*(1-tt)*(tt^k0)
  mu1<-30*((1-tt)^k0)*(tt)
  
  scala<-.5
  theta<-.3                               
  e<-outer(tt,tt, function(u,v) {(scala*exp(-abs(u-v)/theta))})
  e2<-outer(tt,tt, function(u,v) {(scala/2*exp(-abs(u-v)/theta))})
  
  xx <- c(rproc2fdata(n_datos1, tt, mu=mu0, sigma=e), 
          rproc2fdata(n_datos2, tt, mu=mu1, sigma=e2))
  yy <- factor(c(rep(1, n_datos1), rep(2, n_datos2)))
  
  x.test  <- c(rproc2fdata(n_test, tt, mu=mu0, sigma=e), 
               rproc2fdata(n_test, tt, mu=mu1, sigma=e2))
  yy.test <- factor(c(rep(1, n_test), rep(2, n_test)))
  
  xx.d1 <- fdata.deriv(xx, nbasis=9)
  x.test.d1 <- fdata.deriv(x.test, nbasis=9)
  
  return(list( xx = xx, yy = yy,x.test = x.test,yy.test = yy.test,xx.d1 = xx.d1,x.test.d1 = x.test.d1))
}







mdepth.alpha <- function(x, xx, mi_alpha, ...) {
  n_filas_x <- nrow(x)
  prof_x <- numeric(n_filas_x) 
  if(missing(mi_alpha)){mi_alpha = 4}
  for (i in 1:n_filas_x) {
    punto_actual <- x[i, , drop = FALSE]
    datos_unidos <- rbind(punto_actual, xx)
    prof_total <- POIFD_alpha(datos_unidos, alpha = mi_alpha)
    prof_x[i] <- prof_total[1]
  }
  
  return(list(dep = prof_x))
}


modelo4Clasif <- function(n_datos1, n_datos2, n_datos3, n_datos4, n_test) {
  if(missing(n_datos2)){n_datos2 = n_datos1}
  if(missing(n_datos3)){n_datos3 = n_datos1}
  if(missing(n_datos4)){n_datos4 = n_datos1}
  
  n <- 51
  tt <- seq(0, 1, len=n)
  k0 <- 1.1
  
  # Model 4
  mu0 <- 30*(1-tt)*(tt^k0)
  mu1 <- 26*((1-tt)^k0)*(tt)
  mu2 <- 22*(1-tt)*(tt^k0)
  mu3 <- 34*((1-tt)^k0)*(tt)
  
  scala <- .5
  theta <- .3                                       
  e <- outer(tt,tt, function(u,v) {(scala*exp(-abs(u-v)/theta))})
  e2 <- outer(tt,tt, function(u,v) {(scala/2*exp(-abs(u-v)/theta))}) 
  
  p1 <- rproc2fdata(n_datos1 + n_test, tt, mu=mu0, sigma=e)
  p2 <- rproc2fdata(n_datos2 + n_test, tt, mu=mu1, sigma=e2)
  p3 <- rproc2fdata(n_datos3 + n_test, tt, mu=mu2, sigma=e)
  p4 <- rproc2fdata(n_datos4 + n_test, tt, mu=mu3, sigma=e2) 
  
  xx <- c(p1[1:n_datos1], p2[1:n_datos2], p3[1:n_datos3], p4[1:n_datos4])
  yy <- factor(c(rep(1, n_datos1), rep(2, n_datos2), rep(3, n_datos3), rep(4, n_datos4)))
  
  x.test <- c(p1[(n_datos1+1):(n_datos1+n_test)], 
              p2[(n_datos2+1):(n_datos2+n_test)], 
              p3[(n_datos3+1):(n_datos3+n_test)], 
              p4[(n_datos4+1):(n_datos4+n_test)])
  yy.test <- factor(c(rep(1, n_test), rep(2, n_test), rep(3, n_test), rep(4, n_test)))
  
  xx.d1 <- fdata.deriv(xx, nbasis=9)
  x.test.d1 <- fdata.deriv(x.test, nbasis=9)
  
  return(list(xx = xx, yy = yy, x.test = x.test, yy.test = yy.test, xx.d1 = xx.d1, x.test.d1 = x.test.d1))
}


# Funciones para poder comparar los datos test con los de entrenamiento para poder clasificarlos



depth.alpha <- function(fdataobj, fdataori, mi_alpha, ...) {
  x_obj <- fdataobj$data   
  x_ref <- fdataori$data   
  if(missing(mi_alpha)) {mi_alpha <- 4}
  m <- nrow(x_obj)
  n <- nrow(x_ref)
  d <- ncol(x_obj)
  
  pFMD_obj <- matrix(0, nrow = m, ncol = d)
  
  for (j in 1:d) {
    col_ref <- x_ref[, j]
    col_obj <- x_obj[, j]
    
    F_ref <- ecdf(col_ref)
    eval_ecdf <- (n * F_ref(col_obj) + 1) / (n + 1)
    pFMD_obj[, j] <- 1 - (2 * abs(1/2 - eval_ecdf))^mi_alpha
  }
  
  prof_x <- rowMeans(pFMD_obj, na.rm = TRUE)
  
  if(!is.null(rownames(x_obj))) {
    names(prof_x) <- rownames(x_obj)
  } else {
    names(prof_x) <- 1:m
  }
  
  return(list(dep = prof_x))
}

# Función Definitiva para observar alpha y alpha(t)

# alpha_prof_puntos_totalD <- function(type = c("Modelo2", "Modelo3", "Modelo4", "Modelo5"), n.sim, n.curves, grid, n.outliers, grid_alpha){
#   
#   modelo <- switch(type,
#                    Modelo2 = modelo2,
#                    Modelo3 = modelo3,
#                    Modelo4 = modelo4,
#                    Modelo5 = modelo5)
#   
#   lista_y <- list()    
#   lista_reales <- list()  
#   clasif <- list()
#   
#   for (kk in 1:n.sim) {  
#     set.seed(kk)
#     m <- modelo(n.curves, grid, n.outliers)
#     
#     lista_y[[kk]] = m$lista_Res
#     lista_reales[[kk]] = m$lista_Outliers
#     
#     conteo <- conteo_outlier(lista_y[[kk]],grid_alpha = grid_alpha)
#     clasif[[kk]] <- as.numeric(rownames(conteo[conteo$Frecuencia > 0, ])) 
#   }
#   
#   total_TP <- numeric(n.sim) 
#   total_TN <- numeric(n.sim) 
#   total_FP <- numeric(n.sim) 
#   total_FN <- numeric(n.sim) 
#   total_pc <- numeric(n.sim)
#   total_pf <- numeric(n.sim)
#   total_mcc <- numeric(n.sim)
#   
#   mat_pc <- matrix(NA, nrow = n.sim, ncol = length(grid_alpha))
#   mat_pf <- matrix(NA, nrow = n.sim, ncol = length(grid_alpha))
#   mat_mcc <- matrix(NA, nrow = n.sim, ncol = length(grid_alpha))
#   
#   for (a in 1:length(grid_alpha)) {
#     for (kk in 1:n.sim) {
#       a_actual <- grid_alpha[a]
#       
#       pos_detectadas <- boxplotPOFD_alpha(lista_y[[kk]], depth = "AL",  alpha = a_actual, plot = FALSE)$all.out
#       pos_reales <- clasif[[kk]]
#       pos_normales <- setdiff(1:n.curves,pos_reales)
#       
#       TP <- sum(pos_detectadas %in% pos_reales)
#       FP <- sum((pos_detectadas %in% pos_normales))
#       FN <- length(pos_reales) - TP
#       TN <- length(pos_normales) - FP
#       
#       total_pc[kk] <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
#       total_pf[kk] <- ifelse((FP + TN) == 0, NA, FP / (FP + TN))
#       
#       mcc_num <- (TP * TN) - (FP * FN)
#       mcc_den <- sqrt(as.numeric(TP + FP) * as.numeric(TP + FN) * as.numeric(TN + FP) * as.numeric(TN + FN))
#       
#       total_mcc[kk] <- ifelse(mcc_den == 0, 0, mcc_num / mcc_den)
#       
#       mat_pc[kk, a] <- total_pc[kk]
#       mat_pf[kk, a] <- total_pf[kk]
#       mat_mcc[kk, a] <- total_mcc[kk]
#     }
#   }
#   
#   mejor_alpha_sim <- numeric(n.sim)
#   pc_mejor_alpha_sim <- numeric(n.sim)
#   pf_mejor_alpha_sim <- numeric(n.sim)
#   mcc_mejor_alpha_sim <- numeric(n.sim)
#   
#   for (kk in 1:n.sim) {
#     posi_sim <- which.max(mat_mcc[kk, ])
#     if(length(posi_sim) > 0) {
#       mejor_alpha_sim[kk] <- grid_alpha[posi_sim]
#       pc_mejor_alpha_sim[kk] <- mat_pc[kk, posi_sim]
#       pf_mejor_alpha_sim[kk] <- mat_pf[kk, posi_sim]
#       mcc_mejor_alpha_sim[kk] <- mat_mcc[kk, posi_sim]
#     } else {
#       mejor_alpha_sim[kk] <- NA
#       pc_mejor_alpha_sim[kk] <- NA
#       pf_mejor_alpha_sim[kk] <- NA
#       mcc_mejor_alpha_sim[kk] <- NA
#     }
#   }
#   
#   df_mejor_alpha_sim <- data.frame(
#     Simulacion = 1:n.sim,
#     Alpha_Optimo = mejor_alpha_sim,
#     pc = pc_mejor_alpha_sim,
#     pf = pf_mejor_alpha_sim,
#     MCC = mcc_mejor_alpha_sim
#   )
#   
#   total_TP1 <- numeric(n.sim) 
#   total_TN1 <- numeric(n.sim) 
#   total_FP1 <- numeric(n.sim) 
#   total_FN1 <- numeric(n.sim) 
#   total_pc1 <- numeric(n.sim)
#   total_pf1 <- numeric(n.sim)
#   total_mcc1 <- numeric(n.sim)
#   
#   real_pc  <- numeric(n.sim)
#   real_pf  <- numeric(n.sim)
#   real_mcc <- numeric(n.sim)
#   
#   total_TP3 <- numeric(n.sim) 
#   total_TN3 <- numeric(n.sim) 
#   total_FP3 <- numeric(n.sim) 
#   total_FN3 <- numeric(n.sim) 
#   total_pc3 <- numeric(n.sim)
#   total_pf3 <- numeric(n.sim)
#   total_mcc3 <- numeric(n.sim)
#   
#   lista_sol_alpha_puntos <- list()
#   
#   for (kk in 1:n.sim) {
#     
#     sol <- func_alpha_puntos(datos = lista_y[[kk]], grid_alpha = grid_alpha, plot = FALSE)
#     
#     pos_detectadas <- boxplotPOFD_alpha_puntos(lista_y[[kk]], grid_alpha = sol$mejores_alphas_por_punto, plot = FALSE)$all.out
#     
#     pos_detectadas2 <- boxplotPOFD_alpha(lista_y[[kk]], depth = "AL", alpha = mejor_alpha_sim[kk], plot = FALSE)$all.out
#     
#     pos_detectadas3 <- boxplotPOFD_alpha(lista_y[[kk]], depth = "MBD", plot = FALSE)$all.out
#     
#     pos_reales <- lista_reales[[kk]]
#     pos_normales <- setdiff(1:n.curves,pos_reales)
#     
#     TP <- sum(pos_detectadas %in% pos_reales)
#     FP <- sum((pos_detectadas %in% pos_normales))
#     FN <- length(pos_reales) - TP
#     TN <- length(pos_normales) - FP
#     
#     TP2 <- sum(pos_detectadas2 %in% pos_reales)
#     FP2 <- sum((pos_detectadas2 %in% pos_normales))
#     FN2 <- length(pos_reales) - TP2
#     TN2 <- length(pos_normales) - FP2
#     
#     TP3 <- sum(pos_detectadas3 %in% pos_reales)
#     FP3 <- sum((pos_detectadas3 %in% pos_normales))
#     FN3 <- length(pos_reales) - TP3
#     TN3 <- length(pos_normales) - FP3
#     
#     total_TP1[kk] <- TP
#     total_TN1[kk] <- TN
#     total_FP1[kk] <- FP
#     total_FN1[kk] <- FN
#     
#     total_TP[kk] <- TP2
#     total_TN[kk] <- TN2
#     total_FP[kk] <- FP2
#     total_FN[kk] <- FN2
#     
#     total_TP3[kk] <- TP3
#     total_TN3[kk] <- TN3
#     total_FP3[kk] <- FP3
#     total_FN3[kk] <- FN3
#     
#     total_pc1[kk] <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
#     total_pf1[kk] <- ifelse((FP + TN) == 0, NA, FP / (FP + TN))
#     
#     mcc_num <- (TP * TN) - (FP * FN)
#     mcc_den <- sqrt(as.numeric(TP + FP) * as.numeric(TP + FN) * as.numeric(TN + FP) * as.numeric(TN + FN))
#     
#     total_mcc1[kk] <- ifelse(mcc_den == 0, 0, mcc_num / mcc_den)
#     
#     real_pc[kk] <- ifelse((TP2 + FN2) == 0, NA, TP2 / (TP2 + FN2))
#     real_pf[kk] <- ifelse((FP2 + TN2) == 0, NA, FP2 / (FP2 + TN2))
#     
#     mcc_num <- (TP2 * TN2) - (FP2 * FN2)
#     mcc_den <- sqrt(as.numeric(TP2 + FP2) * as.numeric(TP2 + FN2) * as.numeric(TN2 + FP2) * as.numeric(TN2 + FN2))
#     
#     real_mcc[kk] <- ifelse(mcc_den == 0, 0, mcc_num / mcc_den)
#     
#     total_pc3[kk] <- ifelse((TP3 + FN3) == 0, NA, TP3 / (TP3 + FN3))
#     total_pf3[kk] <- ifelse((FP3 + TN3) == 0, NA, FP3 / (FP3 + TN3))
#     
#     mcc_num <- (TP3 * TN3) - (FP3 * FN3)
#     mcc_den <- sqrt(as.numeric(TP3 + FP3) * as.numeric(TP3 + FN3) * as.numeric(TN3 + FP3) * as.numeric(TN3 + FN3))
#     
#     total_mcc3[kk] <- ifelse(mcc_den == 0, 0, mcc_num / mcc_den)
#     
#     lista_sol_alpha_puntos[[kk]] <- list(
#       Mejores_Alphas_Puntos = sol$mejores_alphas_por_punto,
#       pc = total_pc1[kk],
#       pf = total_pf1[kk],
#       mcc = total_mcc1[kk]
#     )
#     
#   }
#   
#   media_pc <- mean(total_pc1, na.rm = TRUE)
#   sd_pc    <- sd(total_pc1, na.rm = TRUE)
#   
#   media_pf <- mean(total_pf1, na.rm = TRUE)
#   sd_pf    <- sd(total_pf1, na.rm = TRUE)
#   
#   media_mcc <- mean(total_mcc1, na.rm = TRUE)
#   sd_mcc    <- sd(total_mcc1, na.rm = TRUE)
#   
#   media_pc_a <- mean(real_pc, na.rm = TRUE)
#   sd_pc_a    <- sd(real_pc, na.rm = TRUE)
#   
#   media_pf_a <- mean(real_pf, na.rm = TRUE)
#   sd_pf_a    <- sd(real_pf, na.rm = TRUE)
#   
#   media_mcc_a <- mean(real_mcc, na.rm = TRUE)
#   sd_mcc_a    <- sd(real_mcc, na.rm = TRUE)
#   
#   media_pc_b <- mean(total_pc3, na.rm = TRUE)
#   sd_pc_b    <- sd(total_pc3, na.rm = TRUE)
#   
#   media_pf_b <- mean(total_pf3, na.rm = TRUE)
#   sd_pf_b    <- sd(total_pf3, na.rm = TRUE)
#   
#   media_mcc_b <- mean(total_mcc3, na.rm = TRUE)
#   sd_mcc_b    <- sd(total_mcc3, na.rm = TRUE)
#   
#   print("Funcion alpha")
#   print(paste0("pc: media: ", media_pc, ", sd: ", sd_pc))
#   print(paste0("pf: media: ", media_pf, ", sd: ", sd_pf))
#   print(paste0("mcc: media: ", media_mcc,", sd: ",  sd_mcc))
#   
#   print("Alpha optimo por simulacion")
#   print(paste0("pc: media: ", media_pc_a, ", sd: ", sd_pc_a))
#   print(paste0("pf: media: ", media_pf_a, ", sd: ", sd_pf_a))
#   print(paste0("mcc: media: ", media_mcc_a,", sd: ",  sd_mcc_a))
#   
#   print("MBD")
#   print(paste0("pc: media: ", media_pc_b, ", sd: ", sd_pc_b))
#   print(paste0("pf: media: ", media_pf_b, ", sd: ", sd_pf_b))
#   print(paste0("mcc: media: ", media_mcc_b,", sd: ",  sd_mcc_b))
#   
#   resultados_finales <- list(
#     Mejor_Alpha_Global_Por_Simulacion = df_mejor_alpha_sim,
#     Resultados_Funcion_Alpha_Por_Simulacion = lista_sol_alpha_puntos,
#     Resumen1 = data.frame(
#       Metrica = c("pc", "pf", "MCC"),
#       Media = c(media_pc, media_pf, media_mcc),
#       SD = c(sd_pc, sd_pf, sd_mcc)
#     ),
#     Resumen2 = data.frame(
#       Metrica = c("pc", "pf", "MCC"),
#       Media = c(media_pc_a, media_pf_a, media_mcc_a),
#       SD = c(sd_pc_a, sd_pf_a, sd_mcc_a)
#     ),
#     Resumen3 = data.frame(
#       Metrica = c("pc", "pf", "MCC"),
#       Media = c(media_pc_b, media_pf_b, media_mcc_b),
#       SD = c(sd_pc_b, sd_pf_b, sd_mcc_b)
#     )
#   )
#   
#   return(resultados_finales)
# }

alpha_prof_puntos_totalD <- function(type = c("Modelo2", "Modelo3", "Modelo4", "Modelo5"), n.sim, n.curves, grid, n.outliers, grid_alpha){
  
  modelo <- switch(type,
                   Modelo2 = modelo2,
                   Modelo3 = modelo3,
                   Modelo4 = modelo4,
                   Modelo5 = modelo5)
  
  lista_y <- list()    
  lista_reales <- list()  
  clasif <- list()
  
  for (kk in 1:n.sim) {  
    set.seed(kk)
    m <- modelo(n.curves, grid, n.outliers)
    
    lista_y[[kk]] = m$lista_Res
    lista_reales[[kk]] = m$lista_Outliers
    
    conteo <- conteo_outlier(lista_y[[kk]],grid_alpha = grid_alpha)
    clasif[[kk]] <- as.numeric(rownames(conteo[conteo$Frecuencia > 0, ])) 
  }
  
  total_TP <- numeric(n.sim) 
  total_TN <- numeric(n.sim) 
  total_FP <- numeric(n.sim) 
  total_FN <- numeric(n.sim) 
  total_pc <- numeric(n.sim)
  total_pf <- numeric(n.sim)
  total_mcc <- numeric(n.sim)
  
  mat_pc <- matrix(NA, nrow = n.sim, ncol = length(grid_alpha))
  mat_pf <- matrix(NA, nrow = n.sim, ncol = length(grid_alpha))
  mat_mcc <- matrix(NA, nrow = n.sim, ncol = length(grid_alpha))
  
  for (a in 1:length(grid_alpha)) {
    for (kk in 1:n.sim) {
      a_actual <- grid_alpha[a]
      
      pos_detectadas <- boxplotPOFD_alpha(lista_y[[kk]], depth = "AL",  alpha = a_actual, plot = FALSE)$all.out
      pos_reales <- clasif[[kk]]
      pos_normales <- setdiff(1:n.curves,pos_reales)
      
      TP <- sum(pos_detectadas %in% pos_reales)
      FP <- sum((pos_detectadas %in% pos_normales))
      FN <- length(pos_reales) - TP
      TN <- length(pos_normales) - FP
      
      total_pc[kk] <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
      total_pf[kk] <- ifelse((FP + TN) == 0, NA, FP / (FP + TN))
      
      mcc_num <- (TP * TN) - (FP * FN)
      mcc_den <- sqrt(as.numeric(TP + FP) * as.numeric(TP + FN) * as.numeric(TN + FP) * as.numeric(TN + FN))
      
      total_mcc[kk] <- ifelse(mcc_den == 0, 0, mcc_num / mcc_den)
      
      mat_pc[kk, a] <- total_pc[kk]
      mat_pf[kk, a] <- total_pf[kk]
      mat_mcc[kk, a] <- total_mcc[kk]
    }
  }
  
  mejor_alpha_sim <- numeric(n.sim)
  pc_mejor_alpha_sim <- numeric(n.sim)
  pf_mejor_alpha_sim <- numeric(n.sim)
  mcc_mejor_alpha_sim <- numeric(n.sim)
  
  for (kk in 1:n.sim) {
    posi_sim <- which.max(mat_mcc[kk, ])
    if(length(posi_sim) > 0) {
      mejor_alpha_sim[kk] <- grid_alpha[posi_sim]
      pc_mejor_alpha_sim[kk] <- mat_pc[kk, posi_sim]
      pf_mejor_alpha_sim[kk] <- mat_pf[kk, posi_sim]
      mcc_mejor_alpha_sim[kk] <- mat_mcc[kk, posi_sim]
    } else {
      mejor_alpha_sim[kk] <- NA
      pc_mejor_alpha_sim[kk] <- NA
      pf_mejor_alpha_sim[kk] <- NA
      mcc_mejor_alpha_sim[kk] <- NA
    }
  }
  
  df_mejor_alpha_sim <- data.frame(
    Simulacion = 1:n.sim,
    Alpha_Optimo = mejor_alpha_sim,
    pc = pc_mejor_alpha_sim,
    pf = pf_mejor_alpha_sim,
    MCC = mcc_mejor_alpha_sim
  )
  
  total_TP1 <- numeric(n.sim); total_TN1 <- numeric(n.sim)
  total_FP1 <- numeric(n.sim); total_FN1 <- numeric(n.sim)
  total_pc1 <- numeric(n.sim); total_pf1 <- numeric(n.sim); total_mcc1 <- numeric(n.sim)
  
  real_pc  <- numeric(n.sim)
  real_pf  <- numeric(n.sim)
  real_mcc <- numeric(n.sim)
  
  total_TP3 <- numeric(n.sim); total_TN3 <- numeric(n.sim)
  total_FP3 <- numeric(n.sim); total_FN3 <- numeric(n.sim)
  total_pc3 <- numeric(n.sim); total_pf3 <- numeric(n.sim); total_mcc3 <- numeric(n.sim)
  
  total_TP4 <- numeric(n.sim); total_TN4 <- numeric(n.sim)
  total_FP4 <- numeric(n.sim); total_FN4 <- numeric(n.sim)
  total_pc4 <- numeric(n.sim); total_pf4 <- numeric(n.sim); total_mcc4 <- numeric(n.sim)
  
  lista_sol_alpha_puntos <- list()
  
  for (kk in 1:n.sim) {
    
    sol <- func_alpha_puntos(datos = lista_y[[kk]], grid_alpha = grid_alpha, plot = FALSE)
    
    pos_detectadas <- boxplotPOFD_alpha_puntos(lista_y[[kk]], grid_alpha = sol$mejores_alphas_por_punto, plot = FALSE)$all.out
    pos_detectadas2 <- boxplotPOFD_alpha(lista_y[[kk]], depth = "AL", alpha = mejor_alpha_sim[kk], plot = FALSE)$all.out
    pos_detectadas3 <- boxplotPOFD_alpha(lista_y[[kk]], depth = "MBD", plot = FALSE)$all.out
    pos_detectadas4 <- boxplotPOFD_alpha(lista_y[[kk]], depth = "FMD", plot = FALSE)$all.out
    
    pos_reales <- lista_reales[[kk]]
    pos_normales <- setdiff(1:n.curves,pos_reales)
    
    TP <- sum(pos_detectadas %in% pos_reales)
    FP <- sum((pos_detectadas %in% pos_normales))
    FN <- length(pos_reales) - TP
    TN <- length(pos_normales) - FP
    
    TP2 <- sum(pos_detectadas2 %in% pos_reales)
    FP2 <- sum((pos_detectadas2 %in% pos_normales))
    FN2 <- length(pos_reales) - TP2
    TN2 <- length(pos_normales) - FP2
    
    TP3 <- sum(pos_detectadas3 %in% pos_reales)
    FP3 <- sum((pos_detectadas3 %in% pos_normales))
    FN3 <- length(pos_reales) - TP3
    TN3 <- length(pos_normales) - FP3
    
    TP4 <- sum(pos_detectadas4 %in% pos_reales)
    FP4 <- sum((pos_detectadas4 %in% pos_normales))
    FN4 <- length(pos_reales) - TP4
    TN4 <- length(pos_normales) - FP4
    
    total_TP1[kk] <- TP;  total_TN1[kk] <- TN;  total_FP1[kk] <- FP;  total_FN1[kk] <- FN
    total_TP[kk]  <- TP2; total_TN[kk]  <- TN2; total_FP[kk]  <- FP2; total_FN[kk]  <- FN2
    total_TP3[kk] <- TP3; total_TN3[kk] <- TN3; total_FP3[kk] <- FP3; total_FN3[kk] <- FN3
    total_TP4[kk] <- TP4; total_TN4[kk] <- TN4; total_FP4[kk] <- FP4; total_FN4[kk] <- FN4
    
    total_pc1[kk] <- ifelse((TP + FN) == 0, NA, TP / (TP + FN))
    total_pf1[kk] <- ifelse((FP + TN) == 0, NA, FP / (FP + TN))
    mcc_den <- sqrt(as.numeric(TP + FP) * as.numeric(TP + FN) * as.numeric(TN + FP) * as.numeric(TN + FN))
    total_mcc1[kk] <- ifelse(mcc_den == 0, 0, ((TP * TN) - (FP * FN)) / mcc_den)
    
    real_pc[kk] <- ifelse((TP2 + FN2) == 0, NA, TP2 / (TP2 + FN2))
    real_pf[kk] <- ifelse((FP2 + TN2) == 0, NA, FP2 / (FP2 + TN2))
    mcc_den2 <- sqrt(as.numeric(TP2 + FP2) * as.numeric(TP2 + FN2) * as.numeric(TN2 + FP2) * as.numeric(TN2 + FN2))
    real_mcc[kk] <- ifelse(mcc_den2 == 0, 0, ((TP2 * TN2) - (FP2 * FN2)) / mcc_den2)
    
    total_pc3[kk] <- ifelse((TP3 + FN3) == 0, NA, TP3 / (TP3 + FN3))
    total_pf3[kk] <- ifelse((FP3 + TN3) == 0, NA, FP3 / (FP3 + TN3))
    mcc_den3 <- sqrt(as.numeric(TP3 + FP3) * as.numeric(TP3 + FN3) * as.numeric(TN3 + FP3) * as.numeric(TN3 + FN3))
    total_mcc3[kk] <- ifelse(mcc_den3 == 0, 0, ((TP3 * TN3) - (FP3 * FN3)) / mcc_den3)
    
    total_pc4[kk] <- ifelse((TP4 + FN4) == 0, NA, TP4 / (TP4 + FN4))
    total_pf4[kk] <- ifelse((FP4 + TN4) == 0, NA, FP4 / (FP4 + TN4))
    mcc_den4 <- sqrt(as.numeric(TP4 + FP4) * as.numeric(TP4 + FN4) * as.numeric(TN4 + FP4) * as.numeric(TN4 + FN4))
    total_mcc4[kk] <- ifelse(mcc_den4 == 0, 0, ((TP4 * TN4) - (FP4 * FN4)) / mcc_den4)
    
    lista_sol_alpha_puntos[[kk]] <- list(
      Mejores_Alphas_Puntos = sol$mejores_alphas_por_punto,
      pc = total_pc1[kk],
      pf = total_pf1[kk],
      mcc = total_mcc1[kk]
    )
  }
  
  media_pc <- mean(total_pc1, na.rm = TRUE); sd_pc    <- sd(total_pc1, na.rm = TRUE)
  media_pf <- mean(total_pf1, na.rm = TRUE); sd_pf    <- sd(total_pf1, na.rm = TRUE)
  media_mcc <- mean(total_mcc1, na.rm = TRUE); sd_mcc   <- sd(total_mcc1, na.rm = TRUE)
  
  media_pc_a <- mean(real_pc, na.rm = TRUE); sd_pc_a    <- sd(real_pc, na.rm = TRUE)
  media_pf_a <- mean(real_pf, na.rm = TRUE); sd_pf_a    <- sd(real_pf, na.rm = TRUE)
  media_mcc_a <- mean(real_mcc, na.rm = TRUE); sd_mcc_a   <- sd(real_mcc, na.rm = TRUE)
  
  media_pc_b <- mean(total_pc3, na.rm = TRUE); sd_pc_b    <- sd(total_pc3, na.rm = TRUE)
  media_pf_b <- mean(total_pf3, na.rm = TRUE); sd_pf_b    <- sd(total_pf3, na.rm = TRUE)
  media_mcc_b <- mean(total_mcc3, na.rm = TRUE); sd_mcc_b   <- sd(total_mcc3, na.rm = TRUE)
  
  media_pc_c <- mean(total_pc4, na.rm = TRUE); sd_pc_c    <- sd(total_pc4, na.rm = TRUE)
  media_pf_c <- mean(total_pf4, na.rm = TRUE); sd_pf_c    <- sd(total_pf4, na.rm = TRUE)
  media_mcc_c <- mean(total_mcc4, na.rm = TRUE); sd_mcc_c   <- sd(total_mcc4, na.rm = TRUE)
  
  print("Funcion alpha")
  print(paste0("pc: media: ", media_pc, ", sd: ", sd_pc))
  print(paste0("pf: media: ", media_pf, ", sd: ", sd_pf))
  print(paste0("mcc: media: ", media_mcc,", sd: ",  sd_mcc))
  
  print("Alpha optimo por simulacion")
  print(paste0("pc: media: ", media_pc_a, ", sd: ", sd_pc_a))
  print(paste0("pf: media: ", media_pf_a, ", sd: ", sd_pf_a))
  print(paste0("mcc: media: ", media_mcc_a,", sd: ",  sd_mcc_a))
  
  print("MBD")
  print(paste0("pc: media: ", media_pc_b, ", sd: ", sd_pc_b))
  print(paste0("pf: media: ", media_pf_b, ", sd: ", sd_pf_b))
  print(paste0("mcc: media: ", media_mcc_b,", sd: ",  sd_mcc_b))
  
  print("FMD")
  print(paste0("pc: media: ", media_pc_c, ", sd: ", sd_pc_c))
  print(paste0("pf: media: ", media_pf_c, ", sd: ", sd_pf_c))
  print(paste0("mcc: media: ", media_mcc_c,", sd: ",  sd_mcc_c))
  
  resultados_finales <- list(
    Mejor_Alpha_Global_Por_Simulacion = df_mejor_alpha_sim,
    Resultados_Funcion_Alpha_Por_Simulacion = lista_sol_alpha_puntos,
    Resumen1_Alpha_Puntos = data.frame(
      Metrica = c("pc", "pf", "MCC"),
      Media = c(media_pc, media_pf, media_mcc),
      SD = c(sd_pc, sd_pf, sd_mcc)
    ),
    Resumen2_Alpha_Global = data.frame(
      Metrica = c("pc", "pf", "MCC"),
      Media = c(media_pc_a, media_pf_a, media_mcc_a),
      SD = c(sd_pc_a, sd_pf_a, sd_mcc_a)
    ),
    Resumen3_MBD = data.frame(
      Metrica = c("pc", "pf", "MCC"),
      Media = c(media_pc_b, media_pf_b, media_mcc_b),
      SD = c(sd_pc_b, sd_pf_b, sd_mcc_b)
    ),
    Resumen4_FMD = data.frame(
      Metrica = c("pc", "pf", "MCC"),
      Media = c(media_pc_c, media_pf_c, media_mcc_c),
      SD = c(sd_pc_c, sd_pf_c, sd_mcc_c)
    )
  )
  
  return(resultados_finales)
}


