#' Calculate the order of segments
#'
#' @param neuron
#' @param method
#'
#' @returns
#' @export
#'
#' @examples
snp_cal_segment_order <-
  function(neuron, method=c("strahler", "centrifugal")) {
  stopifnot(is.neuron(neuron))
  method <- match.arg(method)

  if(missing(method)) {method="strahler"}
  switch(method,
         strahler = {
           neuron$d$strahler <- nat::strahler_order(neuron)$points
         },
         centrifugal = {
           neuron.tr <- snp::snp_gettree(neuron)
           neuron$d$centrifugal <- 0
           for (i in 1:length(neuron$SegList)) {
             neuron$d$centrifugal[neuron$SegList[[i]]] <-
               neuron.tr$layer[which(neuron.tr$pointid == neuron$SegList[[i]][length(neuron$SegList[[i]])])] - 1
           }
         })
  return(neuron)
}



#' Title
#'
#' @param neuron
#'
#' @returns
#' @export
#'
#' @examples
snp_gettree <-
  function(neuron){
  stopifnot(all(class(neuron) == c("neuron","list")))

  if(!("annot" %in% colnames(neuron$d))) {neuron$d$annot<-NA}
  neuron$d$Layer <- 0#add a new property to neuron
  somaid <- which(!neuron$d$Parent %in% neuron$d$PointNo)
  neuron$d$Layer[somaid] <- -1#set the soma layer as -1

  nodeindex <- unlist(lapply(neuron$SegList,function(x)x[length(x)]))
  neuron.tr <-
    data.frame(pointid = c(somaid, nodeindex),
               layer = neuron$d$Layer[c(somaid, nodeindex)],
               length = c(rep(0,length(somaid)), unlist(lapply(neuron$SegList,length))),
               parent = c(rep(-1,length(somaid)), unlist(lapply(neuron$SegList,function(x)x[1]))),
               branchID = c(as.character(1:length(somaid)), rep("NA",length(nodeindex))),
               annot = unlist(neuron$d$annot[c(somaid,nodeindex)]), stringsAsFactors = F)

  if (nrow(neuron.tr)>=2) {
    for (i in which(neuron.tr$parent!=-1)){
      branch <- match(i,which(neuron.tr$parent==neuron.tr$parent[i]&neuron.tr$layer>-1))
      pa <- match(neuron.tr$parent[i],neuron.tr$pointid)
      neuron.tr$branchID[i]<-paste0(neuron.tr$branchID[pa],as.character(ifelse(branch>10,rawToChar(as.raw(54+branch)),branch)))
    }
  }

  neuron.tr <- neuron.tr[order(nchar(neuron.tr[,5])),]
  rownames(neuron.tr) <- 1:nrow(neuron.tr)
  neuron.tr$layer <- nchar(neuron.tr$branchID)

  return (neuron.tr)
}
