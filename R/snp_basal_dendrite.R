#' Calculate morphological features for basal dendrites
#'
#' @param neuronlist
#'
#' @returns
#' @export
#'
#' @examples
snp_calculate_feature_basal_dendrite <- function(neuronlist) {
  l = lapply(neuronlist, calculate)
  d = do.call(rbind, l)
}


calculate <- function(neuron) {

  total_length <- cal_total_cable(neuron)

  # Ly = as.numeric(quantile(neuron$d[, 4], 0.95)) -
  #   as.numeric(quantile(neuron$d[, 4], 0.05))
  # Lx = as.numeric(quantile(neuron$d[, 3], 0.95)) -
  #   as.numeric(quantile(neuron$d[, 3], 0.05))
  # Lz = as.numeric(quantile(neuron$d[, 5], 0.95)) -
  #   as.numeric(quantile(neuron$d[, 5], 0.05))
  #
  # Length_PC <- cal_PCA_length(neuron$d[,3:5])
  # Length_PC1 <- Length_PC[[1]]
  # Length_PC2 <- Length_PC[[2]]
  # Length_PC3 <- Length_PC[[3]]

  # Var_PC1 <- cal_PCA(neuron)["Var_PC1"]
  # Var_PC2 <- cal_PCA(neuron)["Var_PC2"]
  # Var_PC3 <- cal_PCA(neuron)["Var_PC3"]



  if(0) {
    barplot(sort(length_subtree / sum(length_subtree), decreasing = T))
    barplot(sort(subtree_max_EucDist / sum(subtree_max_EucDist), decreasing = T))
  }


  data.frame(#root = neuron$StartPoint,
    NumberOfNeurites = cal_NumberOfNeurites(neuron),
    #nodes = nrow(neuron$d),
    segments = neuron$NumSegs,
    branchpoints = length(neuron$BranchPoints),
    endpoints = length(neuron$EndPoints),
    cable.length = cal_total_cable(neuron),
    #Ly = Ly,
    #Lx = Lx,
    #Lz = Lz,
    Mean_Segment_Length = total_length / neuron$NumSegs,
    node_root_maxEucDist = cal_root_EucDist(neuron, "max"),
    node_root_meanEucDist = cal_root_EucDist(neuron, "mean"),
    node_root_maxPathDist = cal_root_PathDist(neuron, "max"),
    node_root_meanPathDist = cal_root_PathDist(neuron, "mean"),
    # terminal_branch_length = cal_terminal_branch_length(neuron),
    tortuosity = cal_tortuosity(neuron),
    # Mean_PA_Degree = as.numeric(Mean_PartitionAsymmetry_Degree),
    # Mean_PA_Length = as.numeric(Mean_PartitionAsymmetry_Length),
    # Ratio_AsymmetryBranch= cal_Ratio_AsymmetryBranch(neuron),
    # Mean_BifurAngle = cal_BifurAngles(neuron, "mean"),
    Volume = cal_volume(neuron),
    Density = total_length / cal_volume(neuron),
    #
    Symmetry = cal_Symmetry(neuron)
    #
    # Var_PC1 = Var_PC1,
    # Var_PC2 = Var_PC2,
    # Var_PC3 = Var_PC3#,
    #
    # Length_PC1 = Length_PC1,
    # Length_PC2 = Length_PC2,
    # Length_PC3 = Length_PC3#,
    #
    #Fractal_Dimension = cal_FractalDimension(neuron)
    #
    # Lx = Lx,
    # Ly = Ly,
    # Lz = Lz#,
    #LzvsLxy = LzvsLxy,
    #LxvsLy = LxvsLy
  )
}


cal_NumberOfNeurites = function(neuron) {
  tmpD = neuron$d
  tmpID_root = tmpD$PointNo[which(tmpD$Parent == -1)]
  return(length(which(tmpD$Parent == tmpID_root)))
}

cal_total_cable <- function(neuron) {
  diffs <-
    neuron$d[, c("X","Y","Z")] - neuron$d[match(neuron$d$Parent, neuron$d$PointNo),
                                          c("X", "Y", "Z")]
  sum(sqrt(rowSums(diffs*diffs)), na.rm = TRUE)
}

cal_root_EucDist <- function(neuron, option) {
  EucDist <- sqrt((neuron$d$X - neuron$d$X[1])^2 +
                  (neuron$d$Y - neuron$d$Y[1])^2 +
                  (neuron$d$Z - neuron$d$Z[1])^2)

  if(option == "max") return(max(EucDist))
  if(option == "mean") return(mean(EucDist))
}

## TODO
cal_root_PathDist = function(neuron, option) {
  PathDist <- nat::get_distance_to_soma(neuron)

  #
  #
  # PathDist<-rep(NA,length(neuron$d$PointNo))
  # #for(j in neuron$d$PointNo){
  # for(j in 1:length(neuron$d$PointNo)){
  #   PathDist[j]<-pathdist2root(neuron, j)
  # }

  if(option == "max") return(max(PathDist))
  if(option == "mean") return(mean(PathDist))
}

cal_terminal_branch_length = function(neuron) {
  tbl<-0
  for(j in neuron$EndPoints){
    tbl<-tbl + nat::segphylength(neuron, seglistindex(neuron,j))
  }
  return(tbl)
}

## TOOD
cal_tortuosity = function(neuron) {
  segl <- nat::seglengths(neuron)
  eucl <- sqrt(rowSums((neuron$d[unlist(lapply(neuron$SegList,function(x)x[length(x)])),3:5]-
                          neuron$d[unlist(lapply(neuron$SegList,function(x)x[1])),3:5])^2))
  return(mean(segl/eucl))
}

cal_Mean_PartitionAsymmetry = function(neuron) {
  arbor.tree=gettree(neuron)
  arbor.tree$endpoints<-(arbor.tree$pointid %in% neuron$EndPoints)
  segLen=nat::seglengths(neuron)
  segtail=unlist(lapply(neuron$SegList, function(x)x[length(x)]))
  pad=rep(NA,length(arbor.tree$pointid[which(arbor.tree$endpoints==F)]))
  pal=rep(NA,length(arbor.tree$pointid[which(arbor.tree$endpoints==F)]))
  ii<-1
  for(b in arbor.tree$pointid[which(arbor.tree$endpoints==F)]){
    n=rep(NA,length(arbor.tree$branchID[which(arbor.tree$parent==b)]))
    ll=rep(NA,length(arbor.tree$branchID[which(arbor.tree$parent==b)]))
    iii<-1
    for(bi in arbor.tree$branchID[which(arbor.tree$parent==b)]){
      n[iii]=length(which(substr(arbor.tree$branchID,1,nchar(bi))==bi&arbor.tree$endpoints==T))
      segi=which(segtail %in% arbor.tree$pointid[which(substr(arbor.tree$branchID,1,nchar(bi))==bi)])
      ll[iii]=sum(segLen[segi])
      iii<-iii+1
    }
    pad[ii]=abs(n[order(n,decreasing = T)[1]]-n[order(n,decreasing = T)[2]])/(n[order(n,decreasing = T)[1]]+n[order(n,decreasing = T)[2]]-2)
    pal[ii]=abs(ll[order(ll,decreasing = T)[1]]-ll[order(ll,decreasing = T)[2]])/(ll[order(ll,decreasing = T)[1]]+ll[order(ll,decreasing = T)[2]])
    ii<-ii+1
  }
  pad[which(is.na(pad))]<-0

  return(list("Degree" = mean(pad), "Length" = mean(pal)))
}


cal_Ratio_AsymmetryBranch = function(neuron) {
  asymmetry=rep(T,length(neuron$BranchPoints)+1)
  for(b in c(1,neuron$BranchPoints)){
    if(all(neuron$d$W[which(neuron$d$Parent==b)]!=neuron$d$W[which(neuron$d$PointNo==b)])){
      asymmetry[which(c(1,neuron$BranchPoints)==b)]<-F
    }
  }
  return(length(which(asymmetry==T))/length(asymmetry))
}


##return bifurcation angles for each branch points in a neuron
##required functions: seglistindex
cal_BifurAngles<-function(neuron, option){
  stopifnot(all(class(neuron)==c("neuron","list")))

  bp=c()#the branch point id
  angle=c()#the side angle
  branchpoints=neuron$BranchPoints
  for(b in branchpoints){
    B1=neuron$d$X[b]
    B2=neuron$d$Y[b]
    B3=neuron$d$Z[b]
    V=c()
    for(d in which(unlist(lapply(neuron$SegList,'[',1))==b)){
      N1=mean(neuron$d$X[neuron$SegList[[d]][2:min(5,length(neuron$SegList[[d]])-1)]])
      N2=mean(neuron$d$Y[neuron$SegList[[d]][2:min(5,length(neuron$SegList[[d]])-1)]])
      N3=mean(neuron$d$Z[neuron$SegList[[d]][2:min(5,length(neuron$SegList[[d]])-1)]])
      V=rbind(V,c(N1-B1,N2-B2,N3-B3))
    }

    for(i in 1:(nrow(V)-1)){
      for(j in (i+1):nrow(V)){
        angle=c(angle,acos(t(V[i,]) %*% V[j,]/sqrt(sum(V[i,]^2)*sum(V[j,]^2)))/pi*180)
        bp=c(bp,b)
      }
    }
  }
  angle[which(is.na(angle))]<-0
  angles=data.frame(angle=angle,branchpoint=bp)
  if(option == "mean")
    return(mean(angles$angle))
}


cal_volume = function(neuron) {
  return(tryCatch(geometry::convhulln(neuron$d[,3:5],options="FA")$vol,
                  error=function(e)0))
}


cal_Symmetry = function(neuron) {
  ch = geometry::convhulln(neuron$d[,3:5], output.options = TRUE)
  coord_centermass = colMeans(neuron$d[,3:5])

  # ch$hull stores the triangle
  index_Vertex = unique(as.vector(ch$hull))

  distance_to_centermass = matrix(nrow = length(index_Vertex), ncol = 1)
  for(iVertex in 1:length(index_Vertex)) {
    distance_to_centermass[iVertex,1] =
      sqrt(sum((ch$p[index_Vertex[iVertex],]-coord_centermass)^2))
  }

  tmpD = neuron$d[,c("X","Y","Z")]
  distance_CM_to_soma = cal_EuclideanDistance(p1 = tmpD[1,], p2 = coord_centermass)

  return(1 - distance_CM_to_soma / max(distance_to_centermass))
}


cal_PCA = function(neuron) {
  tmpD = neuron$d[,c("X","Y","Z")]

  pr = prcomp(x = tmpD, center = TRUE, scale. = FALSE)

  Var_proportion = pr$sdev^2 / sum(pr$sdev^2)

  return(list("Var_PC1" = Var_proportion[1],
              "Var_PC2" = Var_proportion[2],
              "Var_PC3" = Var_proportion[3]))
}


## cal_PCA_length (TODO) ----
cal_PCA_length = function(tmpD) {
  #tmpD = neuron$d
  pr = prcomp(x = tmpD, center = TRUE, scale. = FALSE)

  Length_PC1 = quantile(pr$x[,1], 1) - quantile(pr$x[,1], 0)
  Length_PC2 = quantile(pr$x[,2], 1) - quantile(pr$x[,2], 0)
  Length_PC3 = quantile(pr$x[,3], 1) - quantile(pr$x[,3], 0)

  return(list("Length_PC1" = Length_PC1,
              "Length_PC2" = Length_PC2,
              "Length_PC3" = Length_PC3))
}




cal_FractalDimension = function(neuron) {
  tmpD = neuron$d[,c("X","Y","Z")]
  library(VoxR)
  return(VoxR::box_counting(data = tmpD, store_fit = FALSE, min_vox_size = 10))
}


cal_LxLyLz = function(neuron) {

  #the z axis determined by root and mass center
  segment = d2segment(neuron$d)
  segment=as.data.frame(segment)
  COV = cov.wt(cbind(segment$X, segment$Y, segment$Z),segment$L,cor = T,method = "ML")
  v1 = cbind(COV$center[1]-neuron$d$X[1],COV$center[2]-neuron$d$Y[1],COV$center[3]-neuron$d$Z[1])
  v1 = matrix(v1 / sqrt(sum(v1 ^ 2)), 3, 1)
  v2 = matrix(c(0, 0, 1), 3, 1)#z axis
  theta = acos(t(v1) %*% v2 / sqrt(sum(v1 ^ 2) * sum(v2 ^ 2)))#the angle between v1 and v2
  if(is.na(theta)){
    theta<-0
  }
  v3 = rbind(v1[2]*v2[3]-v1[3]*v2[2], v1[3]*v2[1] - v1[1]*v2[3], v1[1]*v2[2] - v1[2]*v2[1])#the vector normal to v1 and v2
  v3 = v3 / sqrt(sum(v3 ^ 2))
  Rmatx = as.matrix(rbind(c(v3[1] ^ 2 + (1 - v3[1] ^ 2) * cos(theta),
                            v3[1] * v3[2] * (1 - cos(theta)) + v3[3] * sin(theta),
                            v3[1] * v3[3] * (1 - cos(theta)) - v3[2] * sin(theta)),
                          c(v3[1] * v3[2] * (1 - cos(theta)) - v3[3] * sin(theta),
                            v3[2] ^ 2 + (1 - v3[2] ^ 2) * cos(theta),
                            v3[2] * v3[3] * (1 - cos(theta)) + v3[1] * sin(theta)),
                          c(v3[1] * v3[3] * (1 - cos(theta)) + v3[2] * sin(theta),
                            v3[2] * v3[3] * (1 - cos(theta)) - v3[1] * sin(theta),
                            v3[3] ^ 2 + (1 - v3[3] ^ 2) * cos(theta))))#rotate matrix
  segment[,2:4] = cbind(segment$X - COV$center[1],segment$Y - COV$center[2],segment$Z - COV$center[3]) %*% Rmatx

  #rotate the xy plane so that x axis consist with the maximum variation direction
  COV = cov.wt(cbind(segment$X, segment$Y),segment$L,cor = T,method = "ML")
  Ei = eigen(COV$cov)
  segment[,2:3] = cbind(segment$X, segment$Y) %*% Ei$vectors#rotate to make covariance equal to zero

  Lx = sqrt(moment(segment,2,0,0,"normal"))/moment(segment)^(1/2)
  Ly = sqrt(moment(segment,0,2,0,"normal"))/moment(segment)^(1/2)
  Lz = sqrt(moment(segment,0,0,2,"normal"))/moment(segment)^(1/2)
  LzvsLxy = Lz / sqrt(sum((segment$X^2+segment$Y^2)*segment$L))*moment(segment)^(1/2)
  LxvsLy = Lx / Ly

  return(list("Lx"=Lx, "Ly"=Ly, "Lz"=Lz, "LzvsLxy"=LzvsLxy, "LxvsLy"= LxvsLy))
}

##

cal_EuclideanDistance = function(p1, p2) {
  return(sqrt(sum((p1-p2)^2)))
}

###calculate path distance between the pth point and the root of neuron
pathdist2root<-function(neuron,p){
  stopifnot(all(class(neuron)==c("neuron","list")))

  pointlist<-c()
  repeat{
    tmppl<-neuron$SegList[[seglistindex(neuron,p)]]
    pointlist<-c(pointlist,tmppl[1:which(tmppl==p)])
    p<-neuron$SegList[[seglistindex(neuron,p)]][1]
    if(p==1){break}
  }
  pointlist<-unique(pointlist)
  pointlist<-pointlist[which(pointlist!=1)]
  pointlist<-pointlist[order(pointlist)]

  diffs = neuron$d[pointlist, c("X","Y","Z")] -
    neuron$d[match(neuron$d$Parent[pointlist], neuron$d$PointNo), c("X", "Y", "Z")]
  Dist <- sum(sqrt(rowSums(diffs*diffs)), na.rm = TRUE)

  return(Dist)
}

### get Seglist index of a certain point in a neuron(the point is always as the tail point in the segment)
seglistindex<-function(neuron,pointid){
  stopifnot(all(class(neuron)==c("neuron","list")),length(pointid)==1)

  test<-unlist(lapply(neuron$SegList,function(x)isTRUE(pointid %in% x)))
  i<-which(test==T)[1]
  return(i)
}

###get the ith segment physical length of a neuron
segphylength <- function(neuron,i){
  stopifnot(all(class(neuron)==c("neuron","list")),length(i)==1)

  cablel<-0
  if(lengths(neuron$SegList[i])>1){
    cablel<-sum(sqrt(rowSums((neuron$d[neuron$SegList[[i]][1:(lengths(neuron$SegList[i])-1)],3:5]-neuron$d[neuron$SegList[[i]][2:lengths(neuron$SegList[i])],3:5])^2)))
  }
  return(cablel)
}


### get a tree-type neuron
##required functions:seglistindex
gettree <- function(neuron){
  stopifnot(all(class(neuron)==c("neuron","list")))

  if(!("annot" %in% colnames(neuron$d))){neuron$d$annot<-NA}
  neuron$d$Layer<-0#add a new property to neuron
  neuron$d$Layer[1]<--1#set the first object in Layer as -1
  neuron.tr<-data.frame(colnames(c("pointid","layer","length","parent","branchID","annot")))

  nodeindex<-c(1,unlist(lapply(neuron$SegList,function(x)x[length(x)])))
  neuron.tr<-data.frame(pointid=nodeindex,
                        layer=neuron$d$Layer[nodeindex],
                        length=c(0,unlist(lapply(neuron$SegList,length))),
                        parent=c(-1,unlist(lapply(neuron$SegList,function(x)x[1]))),
                        branchID=rep("1",length(nodeindex)),
                        annot=unlist(neuron$d$annot[nodeindex]),stringsAsFactors = F)

  if(nrow(neuron.tr)>=2){
    for (i in 2:nrow(neuron.tr)){
      branch<-match(i,which(neuron.tr$parent==neuron.tr$parent[i]&neuron.tr$layer>-1))
      pa<-match(neuron.tr$parent[i],neuron.tr$pointid)
      neuron.tr$branchID[i]<-paste0(neuron.tr$branchID[pa],as.character(branch))
    }
  }

  neuron.tr <- neuron.tr[order(nchar(neuron.tr[,5])),]
  rownames(neuron.tr) <- 1:nrow(neuron.tr)
  neuron.tr$layer <- nchar(neuron.tr$branchID)

  return (neuron.tr)
}


### get a tree-type neuron
##required functions:seglistindex
gettree <- function(neuron){
  stopifnot(all(class(neuron)==c("neuron","list")))

  if(!("annot" %in% colnames(neuron$d))){neuron$d$annot<-NA}
  neuron$d$Layer<-0#add a new property to neuron
  neuron$d$Layer[1]<--1#set the first object in Layer as -1
  neuron.tr<-data.frame(colnames(c("pointid","layer","length","parent","branchID","annot")))

  nodeindex<-c(1,unlist(lapply(neuron$SegList,function(x)x[length(x)])))
  neuron.tr<-data.frame(pointid=nodeindex,
                        layer=neuron$d$Layer[nodeindex],
                        length=c(0,unlist(lapply(neuron$SegList,length))),
                        parent=c(-1,unlist(lapply(neuron$SegList,function(x)x[1]))),
                        branchID=rep("1",length(nodeindex)),
                        annot=unlist(neuron$d$annot[nodeindex]),stringsAsFactors = F)

  if(nrow(neuron.tr)>=2){
    for (i in 2:nrow(neuron.tr)){
      branch<-match(i,which(neuron.tr$parent==neuron.tr$parent[i]&neuron.tr$layer>-1))
      pa<-match(neuron.tr$parent[i],neuron.tr$pointid)
      neuron.tr$branchID[i]<-paste0(neuron.tr$branchID[pa],as.character(branch))
    }
  }

  neuron.tr <- neuron.tr[order(nchar(neuron.tr[,5])),]
  rownames(neuron.tr) <- 1:nrow(neuron.tr)
  neuron.tr$layer <- nchar(neuron.tr$branchID)

  return (neuron.tr)
}


###transform d(i.e.neuron$d) to segments which can be used to calculate moments
d2segment <-function(d){
  stopifnot(is.data.frame(d),c("PointNo","X","Y","Z","Parent") %in% colnames(d))

  id=match(d$Parent,d$PointNo)
  if(length(which(!is.na(id)))>0){
    segment=list(SegmentNo=NaN,X=NaN,Y=NaN,Z=NaN,Lx=NaN,Ly=NaN,Lz=NaN,L=NaN)
    segment$SegmentNo<-1:length(which(!is.na(id)))
    segment$X<-(d$X[which(!is.na(id))]+d$X[id[which(!is.na(id))]])/2
    segment$Y<-(d$Y[which(!is.na(id))]+d$Y[id[which(!is.na(id))]])/2
    segment$Z<-(d$Z[which(!is.na(id))]+d$Z[id[which(!is.na(id))]])/2
    segment$Lx<-d$X[which(!is.na(id))]-d$X[id[which(!is.na(id))]]
    segment$Ly<-d$Y[which(!is.na(id))]-d$Y[id[which(!is.na(id))]]
    segment$Lz<-d$Z[which(!is.na(id))]-d$Z[id[which(!is.na(id))]]
    segment$L<-sqrt(segment$Lx^2+segment$Ly^2+segment$Lz^2)
  }else{
    segment=list(SegmentNo=1,X=d$X,Y=d$Y,Z=d$Z,Lx=0,Ly=0,Lz=0,L=0)
  }
  return(segment)
}

###calculate (i,j,k)th moments of segments
##Arguments:
#segment: a list generated by function d2segment
#method: "absolute" or "normal", calculate absolute moment or normal moment
moment <- function(segment,i=0,j=0,k=0,method=c("absolute","normal")){
  stopifnot(is.list(segment),c("X","Y","Z","L") %in% names(segment))
  method<-match.arg(method)

  switch(method,
         absolute={m=sum(abs(segment$X^i*segment$Y^j*segment$Z^k)*segment$L)},
         normal={m=sum(segment$X^i*segment$Y^j*segment$Z^k*segment$L)}
  )

  return(m)
}
