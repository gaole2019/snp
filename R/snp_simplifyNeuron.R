#' Simplify the morphology of a neuron using farthest point sampling
#'
#' @param neuron A neuron read by nat::read.neuron
#' @param k Number of nodes to keep, k >= 2. The first node is root node.
#'
#' @returns neuron_new
#' @export
#'
#' @examples
snp_simplifyNeuron <- function(neuron,k) {
  library(rdist)

  stopifnot(k>=2)

  fps <- rdist::farthest_point_sampling(
    mat = neuron$d[,c("X", "Y", "Z")],
    metric = "euclidean",
    k = k,
    initial_point_index = 1,
    return_clusters = T)

  index_fps <- fps[[1]]
  label_sample <- matrix(nrow = nrow(neuron$d), ncol = 1, data = 0)
  for(iFPS in 1:k) {
    index_fps_node <- index_fps[iFPS]

    index_node_current <- index_fps_node
    while(TRUE) {
      parentID <- neuron$d$Parent[index_node_current]
      if(parentID == -1) {
        break
      }
      index_parentNode <- which(neuron$d$PointNo == parentID)
      index_node_current <- index_parentNode

      label_sample[index_parentNode, 1] <- 1
    }
  }

  #
  # rgl::open3d()
  # rgl::points3d(x = neuron$d$X[which(label_sample == 1)],
  #               y = neuron$d$Y[which(label_sample == 1)],
  #               z = neuron$d$Z[which(label_sample == 1)])
  #
  # rgl::points3d(x = neuron$d$X + 10,
  #               y = neuron$d$Y,
  #               z = neuron$d$Z, col = "red")


  swc_new <- neuron$d[c(which(label_sample == 1)),]

  neuron_new <- nat::as.neuron(swc_new)

  return(neuron_new)
}
