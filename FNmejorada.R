
library("fdaPOIFD")
library(ggplot2)
library(dplyr)
library(reshape2)

POIFD_alpha <- function(data, phi, alpha){
  
  O_ind <- !is.na(data)
  n <- nrow(data)
  d <- ncol(data)
  
  pFMD <- apply(data, 2, function(x) (1 - (2*abs(1/2 - ecdf(x)(x)))^alpha))
  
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

# Esto no debería de añadirlo pero da error si no está

POIFD_FMD <- function(data, phi){
  
  O_ind <- !is.na(data)
  n <- nrow(data)
  d <- ncol(data)
  
  pFMD <- apply(data, 2, function(x) (1 - abs(2*ecdf(x)(x) - 1)))
  
  if(missing(phi)){
    # Elias et al, 2022, w = Q(t)/int(Q(s))
    
    q = apply(O_ind,2,mean) # estimated Q(t) = P(t in O)
    q_mat = t(matrix(q, nrow=d, ncol=n)) # matrix version of q
    q_mat[O_ind==FALSE] = NA
    
    wPO_pDepth <- q_mat*pFMD
    POIFD <- apply(wPO_pDepth,1,function(x) sum(x,na.rm=TRUE)/d)
    denoms <- apply(q_mat,1,function(x) sum(x,na.rm=TRUE)/d)
    POIFD <- POIFD/denoms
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

POIFD_HD <- function(data, phi){
  
  O_ind <- !is.na(data)
  n <- nrow(data)
  d <- ncol(data)
  
  eps <- min(diff(sort(data)))/10 # Exact computation
  pHD <- apply(data, 2, function(x) pmin(ecdf(x)(x),1-ecdf(x)(x-eps)))
  
  if(missing(phi)){
    # Elias et al, 2022, w = Q(t)/int(Q(s))
    
    q = apply(O_ind,2,mean) # estimated Q(t) = P(t in O)
    q_mat = t(matrix(q, nrow=d, ncol=n)) # matrix version of q
    q_mat[O_ind==FALSE] = NA
    
    wPO_pDepth <- q_mat*pHD
    POIFD <- apply(wPO_pDepth,1,function(x) sum(x,na.rm=TRUE)/d)
    denoms <- apply(q_mat,1,function(x) sum(x,na.rm=TRUE)/d)
    POIFD <- POIFD/denoms
  }else{
    phi_mat <- matrix(rep(phi, n), ncol = d)
    wPO_pDepth <- phi_mat*pHD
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

POIFD_MBD <- function(data, phi){
  
  O_ind <- !is.na(data)
  n <- nrow(data)
  d <- ncol(data)
  
  pMBD <- apply(data, 2, function(x) 2*ecdf(x)(x)*(1-ecdf(x)(x)))
  
  if(missing(phi)){
    # Elias et al, 2022, w = Q(t)/int(Q(s))
    
    q = apply(O_ind,2,mean) # estimated Q(t) = P(t in O)
    q_mat = t(matrix(q, nrow=d, ncol=n)) # matrix version of q
    q_mat[O_ind==FALSE] = NA
    
    wPO_pDepth <- q_mat*pMBD
    POIFD <- apply(wPO_pDepth,1,function(x) sum(x,na.rm=TRUE)/d)
    denoms <- apply(q_mat,1,function(x) sum(x,na.rm=TRUE)/d)
    POIFD <- POIFD/denoms
  }else{
    phi_mat <- matrix(rep(phi, n), ncol = d)
    wPO_pDepth <- phi_mat*pMBD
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

POIFD_MHRD <- function(data, phi){
  
  O_ind <- !is.na(data)
  n <- nrow(data)
  d <- ncol(data)
  
  PO_pRANK <- apply(data, 2,function(x)  rank(x, na.last = "keep" , ties.method = "max"))
  
  PO_pEPI <- apply(PO_pRANK, 2, function(x) (max(x, na.rm = TRUE) - x)/max(x, na.rm = TRUE)) #curves above at p
  
  PO_pHIPO <- apply(PO_pRANK, 2, function(x) (x - 1)/max(x, na.rm = TRUE)) #curves below at p
  
  if(missing(phi)){
    # Elias et al, 2022, w = Q(t)/int(Q(s))
    
    q = apply(O_ind,2,mean) # estimated Q(t) = P(t in O)
    q_mat = t(matrix(q, nrow=d, ncol=n)) # matrix version of q
    q_mat[O_ind==FALSE] = NA
    
    wPO_pEPI <- q_mat*PO_pEPI
    MEPI <- apply(wPO_pEPI, 1, function(x) sum(x,na.rm=TRUE)/d)
    denoms <- apply(q_mat, 1, function(x) sum(x,na.rm=TRUE)/d)
    MEPI <- (MEPI/denoms)
    
    wPO_pHIPO <- q_mat*PO_pHIPO
    MHIPO <- apply(wPO_pHIPO, 1, function(x) sum(x,na.rm=TRUE)/d)
    denoms <- apply(q_mat, 1, function(x) sum(x,na.rm=TRUE)/d)
    MHIPO <- (MHIPO/denoms)
    
  }else{
    
    phi_mat <- matrix(rep(phi, n), ncol = d)
    
    wPO_pEPI <- phi_mat*PO_pEPI
    MEPI <- apply(wPO_pEPI, 1, function(x) sum(x,na.rm=TRUE)/d)
    denoms <- apply(phi_mat,1, function(x) sum(x,na.rm=TRUE)/d)
    MEPI <- (MEPI/denoms)
    
    wPO_pHIPO <- phi_mat*PO_pHIPO
    MHIPO <- apply(wPO_pHIPO, 1, function(x) sum(x,na.rm=TRUE)/d)
    denoms <- apply(phi_mat,1, function(x) sum(x,na.rm=TRUE)/d)
    MHIPO <- (MHIPO/denoms)
  }
  
  MHRD <- apply(cbind(MEPI, MHIPO), 1, min)
  
  if(!is.null(rownames(data))){
    names(MHIPO) <- names(MEPI) <- names(MHRD) <- rownames(data)
  }else{
    names(MHIPO) <- names(MEPI) <- names(MHRD) <- 1:n
  }
  
  return(list(mepi = MEPI, mhipo = MHIPO, hrd = MHRD))
}

estimate_O_interpolate_one <- function(fo_list, x, rho){
  x_o <- fo_list$x
  f_o <- fo_list$y
  
  # get spheres and connection
  centers <- cbind(x_o)
  dist_centers <- as.matrix(dist(centers, method = "euclidean"))
  
  #adjm <- (dist_centers <= rho)*1
  adjm <- (dist_centers <= rho(na.omit(x_o)))*1
  
  diag(adjm) <- 0
  
  # get circles that intersect
  g1 <- graph_from_adjacency_matrix(adjm, mode = "undirected")
  clu <- components(g1)
  O_ind <- groups(clu)
  
  # get the observed intervals
  O_i <- list()
  for(i in 1:length(O_ind)){
    O_i[[i]] <- cbind(x_o[as.numeric(O_ind[[i]])], f_o[as.numeric(O_ind[[i]])])
  }
  
  # interpolation step:
  O_i_inter <- list()
  for(i in 1:length(O_ind)){
    if(nrow(O_i[[i]]) > 1){
      O_i_inter[[i]] <- approx(O_i[[i]][,1], O_i[[i]][,2], x)
    }else{ #asign the point to the closes x value
      aux_y <- rep(NA, length(x))
      aux_y[which.min(abs(x-O_i[[i]][,1]))] <- O_i[[i]][,2]
      
      O_i_inter[[i]] <- list(x = x, y = aux_y)
    }
  }
  
  # return a vector
  f_o_inter <- rep(NA, length = length(x))
  for(i in 1:length(O_i_inter)){
    f_o_inter[which(!is.na(O_i_inter[[i]]$y))] <- na.omit(O_i_inter[[i]]$y)
  }
  
  return(f_o_inter)
}

estimate_O_interpolate <- function(fo_list, x, rho){
  
  f_o_inter <- sapply(fo_list, function(y) estimate_O_interpolate_one(y, x, rho))
  
  return(t(f_o_inter))
}

# Añadimos la funcion POIFD para añadir nuestra nueva función

POIFD_nueva <- function(data, type = c("HD", "FMD", "MBD", "MHRD", "AL"), alpha, phi, t = NULL){
  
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
  
  if(missing(alpha)){alpha <- 1}
  
  depth <- switch(type,
                  HD = POIFD_HD(t(data), phi),
                  FMD = POIFD_FMD(t(data), phi),
                  MBD = POIFD_MBD(t(data), phi),
                  MHRD = POIFD_MHRD(t(data), phi),
                  AL = POIFD_alpha(t(data), phi, alpha = alpha))
  
  return(depth)
}



# Añadimos la funcion boxplotPOFD_alpha, que nos permita hacer el boxplot para diferentes alpha

boxplotPOFD_alpha <- function(data, depth, alpha, centralRegion = 0.5, fmag = 1.5, fdom = 0, plot)
{
  N <- dim(data)[2]
  P <- dim(data)[1]
  w <- (N-rowSums(is.na(data)))/(N)
  
  if(is.null(rownames(data))){rownames(data) <- x <- c(1:P)}else{x <- as.numeric(rownames(data))}
  if(is.null(colnames(data))){colnames(data) <- ids <- c(1:N)}else{ids <- colnames(data)}
  
  if(missing(depth)){depth <- "MBD"}
  if(missing(alpha)){alpha <- 2}
  
  mbd.ordered <- sort(POIFD_nueva(data, type = depth, alpha = alpha), decreasing = TRUE)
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


#Es lo mismo que el anterior pero quitando el valor fmag = 1.5, hay que elegirlo ahora

boxplotPOFD_alpha_bigotes <- function(data, depth, alpha, centralRegion = 0.5, fmag, fdom = 0, plot )
{
  N <- dim(data)[2]
  P <- dim(data)[1]
  w <- (N-rowSums(is.na(data)))/(N)
  
  if(is.null(rownames(data))){rownames(data) <- x <- c(1:P)}else{x <- as.numeric(rownames(data))}
  if(is.null(colnames(data))){colnames(data) <- ids <- c(1:N)}else{ids <- colnames(data)}
  
  if(missing(depth)){depth <- "MBD"}
  if(missing(alpha)){alpha <- 2}
  
  mbd.ordered <- sort(POIFD_nueva(data, type = depth, alpha = alpha), decreasing = TRUE)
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




boxplotPOFD_definitivo <- function(data, depth, alpha, centralRegion = 0.5, fmag, fdom = 0, plot )
{
  N <- dim(data)[2]
  P <- dim(data)[1]
  w <- (N-rowSums(is.na(data)))/(N)
  
  if(is.null(rownames(data))){rownames(data) <- x <- c(1:P)}else{x <- as.numeric(rownames(data))}
  if(is.null(colnames(data))){colnames(data) <- ids <- c(1:N)}else{ids <- colnames(data)}
  
  if(missing(depth)){depth <- "MBD"}
  if(missing(alpha)){alpha <- 2}
  if(missing(fmag)){alpha <- 1.5}
  
  mbd.ordered <- sort(POIFD_nueva(data, type = depth, alpha = alpha), decreasing = TRUE)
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
  
  indices_outliers <- unique(c(mag.out, dom.out))
  
  solucion <- rep(0, N)
  solucion[indices_outliers] <- 1
  names(solucion) <- colnames(data)
  
  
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
                solucion = solucion,
                all.out = colnames(data)[unique(c(mag.out, dom.out))],
                magnitude = colnames(data)[mag.out],
                domain = colnames(data)[dom.out]))
    
  }else{
    return(list(all.out = colnames(data)[unique(c(mag.out, dom.out))],
                solucion = solucion,
                magnitude = colnames(data)[mag.out],
                domain = colnames(data)[dom.out]))
  }
}






# Vamos a implementar el Outliergram para buscar con los alphas, ya que la funcion ya creada solo permite para MBD

# Esta solo lo hace bien para las profundidades alpha

outliergramPOFD_alpha <- function(data, depth, alpha, fshape = 1.5, p1 = 1, p2 = 0, plot = TRUE)
{
  N <- dim(data)[2]
  P <- dim(data)[1]
  
  if(is.null(rownames(data))){rownames(data) <- x <- c(1:P)}else{x <- as.numeric(rownames(data))}
  if(is.null(colnames(data))){colnames(data) <- ids <- c(1:N)}else{ids <- colnames(data)}
  
  if(missing(depth)){depth <- "MBD"}
  if(missing(alpha)){alpha <- 2}
  
  
  mbd.ordered <- sort(POIFD_nueva(data, type = depth, alpha = alpha))
  mbd.ids <- mbd.ordered[ids]
  epi.ids <- POIFD_nueva(data, type = "MHRD")$mepi[ids]
  
  #
  # Shape outlier detection nuevo
  Parabola <- (1 - (2*abs(1/2 - epi.ids))^alpha)
  Ps <- (1 - (2*abs(1/2 - seq(0,1,length.out = 100)))^alpha)
  d <- Parabola - mbd.ids
  limit <- fivenum(d)[4]+fshape*(fivenum(d)[4]-fivenum(d)[2])
  shape.out <- which(as.vector(d>=limit))
  
  #Level variation for further detection of shape outliers
  shape.out.further <- c()
  mbd.final <- mbd.ids
  epi.final <- epi.ids
  d.final <- d
  
  for (i in setdiff(1:N, shape.out)){
    data.aux <- data
    if (epi.ids[i] < 0.5){ #prop. mean curves above
      
      s <- sort(data[,i] - apply(data[, -i, drop = F], 1, function(x) quantile(x, na.rm = TRUE, probs = p1)))  #p1 percentile of each row compared to values in x[,i]
      
      if(max(s) > 0){
        data.aux[,i] <- data[,i] - max(s)
        
        mbd.ids.aux <- POIFD_nueva(data.aux, type = depth, alpha = alpha)[ids]
        epi.ids.aux <- POIFD_nueva(data.aux, type = 'MHRD')$mepi[ids]
        
        if(mbd.ids.aux[i] < (1 - (2*abs(1/2 - epi.ids.aux[i]))^alpha)-limit){ #if now it is an outlier
          shape.out.further <- append(shape.out.further, i)
          
          mbd.final[i] <- mbd.ids.aux[i]
          epi.final[i] <- epi.ids.aux[i]
          d.final[i] <- mbd.ids.aux[i]-(1 - (2*abs(1/2 - epi.ids.aux[i]))^alpha)
        }
      }
    }
    
    if (epi.ids[i] >= 0.5){
      
      s <- sort(data[,i] - apply(data[, -i, drop = F], 1, function(x) quantile(x, na.rm =TRUE, probs = p2)))
      
      if ( min(s) < 0){
        
        data.aux[,i] <- data[,i] - min(s)
        
        mbd.ids.aux <- POIFD_nueva(data.aux, type = depth, alpha = alpha)[ids]
        epi.ids.aux <- POIFD_nueva(data.aux, type = 'MHRD')$mepi[ids]
        
        if(mbd.ids.aux[i] < (1 - (2*abs(1/2 - epi.ids.aux[i]))^alpha)-limit){ #if now it is an outlier
          shape.out.further <- append(shape.out.further, i)
          
          mbd.final[i] <- mbd.ids.aux[i]
          epi.final[i] <- epi.ids.aux[i]
          d.final[i] <- mbd.ids.aux[i]-(1 - (2*abs(1/2 - epi.ids.aux[i]))^alpha)
        }
      }
    }
  }
  
  #plotting outliergram
  
  if(plot){
    outgramParabolaOutliersPartially <- data.frame(id = rep(1, 100), x = seq(0,1,length.out = 100),  y = Ps)
    outgramParabolaEnhancedOutliersPartially <- data.frame(id = rep(1, 100), x = seq(0,1,length.out = 100), y = Ps - limit)
    outgramParabolaEnhancedOutliersPartially <- outgramParabolaEnhancedOutliersPartially[rowSums(outgramParabolaEnhancedOutliersPartially>0) ==3,]
    
    
    auxType <- rep("No-Outlier", N)
    auxType[shape.out.further] <- "Shape-Adjusted"
    auxType[shape.out] <- "Shape"
    
    outliergramDataOutliersPartially <- data.frame(
      id = c(1:N),
      group = factor(auxType),
      mepi = epi.final,
      mbd = mbd.final
    )
    
    outgramOutliersPartially <- outliergramDataOutliersPartially %>%
      ggplot(aes(x = .data$mepi, y = .data$mbd, group = .data$id, col = .data$group)) +
      geom_point(size = 1.5, aes(x = .data$mepi, y = .data$mbd, group = .data$id, color = .data$group)) +
      geom_line(data = outgramParabolaOutliersPartially, aes(.data$x, .data$y), color = "black")+
      geom_line(data = outgramParabolaEnhancedOutliersPartially, aes(.data$x, .data$y), color = "black", linetype = 2)+
      xlab("Partially Observed MEI") +
      ylab("Partially Observed MBD") +
      xlim(0,1)+
      ylim(0,1)+
      theme(legend.position = "bottom",
            legend.key = element_rect(colour = NA, fill = NA),
            legend.key.size = unit(0.75, "cm"),
            legend.title = element_blank(),
            panel.background = element_blank(),
            plot.title = element_text(hjust = 0.5),
            axis.line = element_line(colour = "black",
                                     size = rel(1))
      )
    return(list(outliergram = outgramOutliersPartially, shape = c(shape.out, shape.out.further)))
    
  }else{
    return(list(shape = c(shape.out, shape.out.further)))
  }
}




plotPOFD_C <- function(data){
  
  N <- dim(data)[2]
  P <- dim(data)[1]
  
  if(is.null(rownames(data))){rownames(data) <- x <- c(1:P)}else{x <- as.numeric(rownames(data))}
  if(is.null(colnames(data))){colnames(data) <- c(1:N)}
  
  plotPoFD <- melt(data, id='x') %>%
    ggplot(aes(x = .data$Var1, y = .data$value, col = as.factor(.data$Var2), group = as.factor(.data$Var2))) +
    geom_line(col = "black", size = 0.25, alpha = 1) +
    geom_point(col = "black", size = 0.25, alpha = 0.8) +
    theme(legend.position = "none",
          legend.title = element_blank(),
          panel.background = element_blank(),
          plot.title = element_text(hjust = 0.5),
          axis.title =element_blank(),
          axis.line = element_line(colour = "black",
                                   size = rel(1)))+
    ggtitle("Funcional Data")
  
  # 
  # w <- (N-rowSums(is.na(data)))/N
  # w_dataFrame <- tibble(
  #   X1 = round(w, digits = 2),
  #   X2 = x,
  #   X3 =  c(x[2:P], x[P])
  # )
  # 
  # plotPropPoFD <- ggplot() +
  #   geom_rect(w_dataFrame, mapping = aes(xmin = .data$X2, xmax = .data$X3, ymin = 0, ymax = 1, fill = .data$X1, color = .data$X1)) +
  #   geom_line(data = w_dataFrame, mapping = aes(x = .data$X2, y = .data$X1), col= 'black') +
  #   scale_fill_gradient(low = "white", high = "black", limits = c(0, 1), aesthetics = c("color", "fill")) +
  #   labs(y=expression('q'[n]), x= "") +
  #   scale_y_continuous(expand = expansion(mult = c(0, 0)), breaks = c(0, 0.5, 1) , labels=c("0", "0.5", "1"))+
  #   theme(legend.position = "none",
  #         legend.title = element_blank(),
  #         panel.background = element_blank(),
  #         plot.title = element_text(hjust = 0.5),
  #         axis.line = element_line(colour = "black",
  #                                  size = rel(1))
  #   ) +
  #   ggtitle("Proportion of observed functional data")
  # 
  # 
  # # Annotate if there is a common domain
  # if(sum(w == 1) >0){
  #   plotPropPoFD <- plotPropPoFD +
  #     annotate("segment", x = x[which(w==1)[1]], xend = x[which(w==1)[sum(w==1)]], y = 0.5, yend = 0.5, colour = "white", size = 0.25, alpha=1, arrow=arrow(ends = "both", angle = 5, type = "closed"))+
  #     annotate(geom="text", x = (x[which(w==1)[sum(w==1)]] - x[which(w==1)[1]])/2 + x[which(w==1)[1]], y = 0.7, label="Common Domain", color="white", size = 2.5)
  # }
  # 
  
  # finalPlot <- plotPoFD / plotPropPoFD + patchwork::plot_layout(heights = c(0.85, 0.15))
  
  return(plotPoFD)
}
