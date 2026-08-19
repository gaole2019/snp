#' Calculate the coverage factor between two neurons
#'
#' @param neuron1
#' @param neuron2
#' @param method "kde3d", "convexhull", "kde"
#' @param n Default n = 20
#'
#' @returns
#' @export
#'
#' @examples
snp_cal_coveragefactor <-
  function(neuron1, neuron2, method = c("kde3d", "convexhull", "kde"), n = 20){
    stopifnot(nat::is.neuron(neuron1), nat::is.neuron(neuron2))
    method <- match.arg(method)

    switch(method,
           convexhull = {
             Cf <- tryCatch({
               tmp <- geometry::intersectn(neuron1$d[,3:5], neuron2$d[,3:5])
               tmp$ch$vol / mean(c(tmp$ch1$vol, tmp$ch2$vol))
           },
           error <- function(e){0})
         },
         kde3d = {
           Cf <- tryCatch({
             kde1 <-
               misc3d::kde3d(neuron1$d$X, neuron1$d$Y, neuron1$d$Z,
                             lims=c(range(neuron1$d$X, neuron2$d$X),
                                    range(neuron1$d$Y, neuron2$d$Y),
                                    range(neuron1$d$Z, neuron2$d$Z)), n)
             kde2 <-
               misc3d::kde3d(neuron2$d$X, neuron2$d$Y, neuron2$d$Z,
                             lims=c(range(neuron1$d$X, neuron2$d$X),
                                    range(neuron1$d$Y, neuron2$d$Y),
                                    range(neuron1$d$Z, neuron2$d$Z)), n)
             sum(pmin(kde1$d,kde2$d)*abs(kde1$x[2]-kde1$x[1])*abs(kde1$y[2]-kde1$y[1])*abs(kde1$z[2]-kde1$z[1]))
           },
           error = function(e){NA})
         },
         kde = {
           Cf<-tryCatch({
             kde1<-ks::kde(neuron1$d[,3:5],
                           xmin = c(min(neuron1$d$X,neuron2$d$X),
                                    min(neuron1$d$Y,neuron2$d$Y),
                                    min(neuron1$d$Z,neuron2$d$Z)),
                           xmax=c(max(neuron1$d$X,neuron2$d$X),
                                  max(neuron1$d$Y,neuron2$d$Y),
                                  max(neuron1$d$Z,neuron2$d$Z)),...)
             kde2<-ks::kde(neuron2$d[,3:5],
                           xmin = c(min(neuron1$d$X,neuron2$d$X),
                                    min(neuron1$d$Y,neuron2$d$Y),
                                    min(neuron1$d$Z,neuron2$d$Z)),
                           xmax=c(max(neuron1$d$X,neuron2$d$X),
                                  max(neuron1$d$Y,neuron2$d$Y),
                                  max(neuron1$d$Z,neuron2$d$Z)),...)
             sum(pmin(kde1$estimate,kde2$estimate)*abs(kde1$x$X[2]-kde1$x$X[1])*abs(kde1$x$Y[2]-kde1$x$Y[1])*abs(kde1$x$Z[2]-kde1$x$Z[1]))
           },
           error=function(e){NA})
         })

  return(Cf)
}


#' Title snp_cal_bifurcation_angle
#'
#' @param neuron
#'
#' @returns bifurcation angle for each branch point of a neuron
#' @export
#'
#' @examples
snp_cal_bifurcation_angle <- function(neuron){
  stopifnot(all(class(neuron)==c("neuron","list")))

  bp <- c() #the branch point id
  angle <- c() #the side angle
  id <- which(neuron$d$Label==1)
  if (length(id) != 1) {
    warning("Soma error! Set soma as the first node.")
    id <- 1
  }

  if (length(which(neuron$d$Parent == neuron$d$PointNo[id])) > 1 &
      !(1 %in% neuron$BranchPoints)) {
    branchpoints <- c(1, neuron$BranchPoints)
  } else {
    branchpoints <- neuron$BranchPoints
  }

  for (b in branchpoints) {
    B1 <- neuron$d$X[b]
    B2 <- neuron$d$Y[b]
    B3 <- neuron$d$Z[b]
    V <- c()
    for (d in which(unlist(lapply(neuron$SegList,'[',1))==b)) {
      N1 <- mean(neuron$d$X[neuron$SegList[[d]][2:min(5,length(neuron$SegList[[d]])-1)]])
      N2 <- mean(neuron$d$Y[neuron$SegList[[d]][2:min(5,length(neuron$SegList[[d]])-1)]])
      N3 <- mean(neuron$d$Z[neuron$SegList[[d]][2:min(5,length(neuron$SegList[[d]])-1)]])
      V <- rbind(V, c(N1-B1, N2-B2, N3-B3))
    }

    for(i in 1:(nrow(V)-1)){
      for(j in (i+1):nrow(V)){
        angle <- c(angle,acos(t(V[i,]) %*% V[j,]/sqrt(sum(V[i,]^2)*sum(V[j,]^2)))/pi*180)
        bp <- c(bp,b)
      }
    }
  }
  angle[which(is.na(angle))] <- 0
  angles <- data.frame(angle = angle,
                       branchpoint = bp)
  return(angles)
}
