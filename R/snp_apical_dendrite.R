#' Calculate morphological features of annotated dendrites
#'
#' @param neuronlist
#'
#' @returns
#' @export
#'
#' @examples
#' neuron <-
#'   read.neuron("~/Documents/YanLab/Task_Local/LocalMorphology/Dendrite/194780/swc_allen_dendrite_apical_annot/077.swc")
#' tmpD <- neuron$d[,3:5]
#' open3d()
#' plot3d(neuron, WithText = T)
#'
snp_calculate_feature_of_annotated_dendrites <-
  function(neuronlist) {
    l <- lapply(neuronlist, calculate)
    d <- do.call(rbind, l)
  }

calculate <-
  function(neuron) {

    # apical dendrite arbor ----
    # arbor.NumOfNodes
    # arbor.Volume
    # arbor.Ly
    # arbor.Lx
    # arbor.Lz
    # arbor.Length
    # arbor.NumOfSegments
    index_node_arbor <- which(neuron$d$Label == 30)
    if(length(index_node_arbor) == 0) {
      arbor_node <- 0
      arbor_volume <- 0
      # arbor_Ly = 0
      # arbor_Lx = 0
      # arbor_Lz = 0
      # arbor_height_Y = 0
      arbor_length <- 0
      arbor_num_segments <- 0
      arbor_density <- 0
      arbor_node_root_MaxEucDist <- 0
      arbor_node_root_MeanEucDist <- 0
      arbor_node_root_MaxPathDist <- 0
      arbor_node_root_MeanPathDist <- 0
      position_bifurcation <- 1 ##

    } else {
      # get bifurcation node ----
      parent_ID <- neuron$d$Parent[index_node_arbor]
      parent_index <- which(neuron$d$PointNo %in% parent_ID)

      index_bifurcation_node <-
        parent_index[which(neuron$d$Label[parent_index] == 20)]

      EucDist <-
        sqrt((neuron$d$X[index_bifurcation_node] - neuron$d$X[index_node_arbor])^2 +
               (neuron$d$Y[index_bifurcation_node] - neuron$d$Y[index_node_arbor])^2 +
               (neuron$d$Z[index_bifurcation_node] - neuron$d$Z[index_node_arbor])^2)

      arbor_node_root_MaxEucDist <- max(EucDist)
      arbor_node_root_MeanEucDist <- mean(EucDist)

      # path length from tuft nodes to bifurcation node ----
      asdf <- neuron$d[c(index_bifurcation_node, index_node_arbor),]
      tmpIndexParent <- match(asdf$Parent, asdf$PointNo)
      tmpIndexParent[which(is.na(tmpIndexParent) == TRUE)] <- -1

      asdf$PointNo <- 1:dim(asdf)[1]
      asdf$Parent <- tmpIndexParent

      neuron_asdf <- nat::as.neuron(asdf)

      path_length_to_bifurcation_node <- nat::get_distance_to_soma(neuron_asdf)

      arbor_node_root_MaxPathDist <- max(path_length_to_bifurcation_node)
      arbor_node_root_MeanPathDist <- mean(path_length_to_bifurcation_node)


      #length_path_bifucation_to_soma <- pathdist2root(neuron, index_bifurcation_node)

      index_node_arbor_end <- intersect(index_node_arbor, neuron$EndPoints)

      path_length <- nat::get_distance_to_soma(neuron)
      length_path_bifucation_to_soma <- path_length[index_bifurcation_node]
      #
      # path_length <- matrix(nrow = length(index_node_arbor_end), ncol = 1)
      # for(iNode in 1:length(index_node_arbor_end)) {
      #   path_length[iNode, 1] <- pathdist2root(neuron, index_node_arbor_end[iNode])
      # }
      #
      position_bifurcation <-
        length_path_bifucation_to_soma / max(path_length[index_node_arbor_end])

      ##
      arbor_node <- length(index_node_arbor)
      arbor_volume <-
        geometry::convhulln(neuron$d[index_node_arbor, 3:5],options="FA")$vol

      # arbor_Ly = as.numeric(quantile(neuron$d[index_node_arbor, 4], 0.95)) -
      #   as.numeric(quantile(neuron$d[index_node_arbor, 4], 0.05))
      # arbor_Lx = as.numeric(quantile(neuron$d[index_node_arbor, 3], 0.95)) -
      #   as.numeric(quantile(neuron$d[index_node_arbor, 3], 0.05))
      # arbor_Lz = as.numeric(quantile(neuron$d[index_node_arbor, 5], 0.95)) -
      #   as.numeric(quantile(neuron$d[index_node_arbor, 5], 0.05))

      # Length_PC <- cal_PCA_length(neuron$d[index_node_arbor,3:5])
      # Length_PC1 <- Length_PC[[1]]
      # Length_PC2 <- Length_PC[[2]]
      # Length_PC3 <- Length_PC[[3]]

      diffs <-
        neuron$d[index_node_arbor, c("X","Y","Z")] -
        neuron$d[match(neuron$d$Parent[index_node_arbor], neuron$d$PointNo),
                 c("X", "Y", "Z")]

      arbor_length <- sum(sqrt(rowSums(diffs*diffs)), na.rm = TRUE)

      arbor_density <- arbor_length / arbor_volume

      vector_segID_apical <- c()
      for(iSeg in 1:neuron$NumSegs) {
        tmpSeg_nodeIndex = neuron$SegList[[iSeg]]
        if(neuron$d$Label[tmpSeg_nodeIndex[length(tmpSeg_nodeIndex)]] == 30) {
          vector_segID_apical = c(vector_segID_apical, iSeg)
        }
      }

      arbor_num_segments <- length(vector_segID_apical)
    }


    # apical dendrite trunk ----
    # trunk.NumOfNodes
    # trunk.Length
    index_node_trunk <- which(neuron$d$Label == 20)
    trunk_node <- length(index_node_trunk)

    diffs <-
      neuron$d[index_node_trunk, c("X","Y","Z")] -
      neuron$d[match(neuron$d$Parent[index_node_trunk], neuron$d$PointNo),
               c("X", "Y", "Z")]

    trunk_length <- sum(sqrt(rowSums(diffs*diffs)), na.rm = TRUE)



    # apical dendrite oblique ----
    # oblique.Num
    # oblique.MeanLength

    vector_segID_start_oblique <- c()
    vector_segID_main_oblique <- c()

    for (iSeg in 1:neuron$NumSegs) {
      tmpSeg_nodeIndex = neuron$SegList[[iSeg]]
      if (neuron$d$Label[tmpSeg_nodeIndex[1]] == 20 &&
          neuron$d$Label[tmpSeg_nodeIndex[length(tmpSeg_nodeIndex)]] == 40) {
        vector_segID_start_oblique = c(vector_segID_start_oblique, iSeg)
      }

      if (neuron$d$Label[tmpSeg_nodeIndex[1]] == 40 &&
          neuron$d$Label[tmpSeg_nodeIndex[length(tmpSeg_nodeIndex)]] == 40) {
        vector_segID_main_oblique = c(vector_segID_main_oblique, iSeg)
      }
    }

    oblique_num <- length(vector_segID_start_oblique)

    if(oblique_num == 0) {
      oblique_mean_length <- 0
      oblique_max_length <- 0
      oblique_min_length <- 0
      oblique_length <- 0
    } else {
      vector_length <- matrix(nrow = oblique_num, ncol = 1, data = 0)
      for(iOblique in 1:oblique_num) {
        index_node_now <-
          neuron$SegList[[vector_segID_start_oblique[iOblique]]][length(neuron$SegList[[vector_segID_start_oblique[iOblique]]])]

        vector_segID_subtree <- c(vector_segID_start_oblique[iOblique])
        while(TRUE) {
          flag_end <- 1
          index_node_next <- c()
          for(iSeg in 1:neuron$NumSegs) {
            tmpSeg_nodeIndex <- neuron$SegList[[iSeg]]

            if(tmpSeg_nodeIndex[1] %in% index_node_now &&
               neuron$d$Label[tmpSeg_nodeIndex[length(tmpSeg_nodeIndex)]] == 40) {
              index_node_next <- c(index_node_next,
                                   tmpSeg_nodeIndex[length(tmpSeg_nodeIndex)])
              vector_segID_subtree <- c(vector_segID_subtree, iSeg)
              flag_end <- 0
            }
          }

          index_node_now <- index_node_next

          if(flag_end == 1) {
            break
          }
        }

        #
        # vector_segID_subtree <- get_subtree_segID(neuron, index_node)
        #
        # vector_segID_subtree <-
        #   intersect(vector_segID_subtree,
        #             c(vector_segID_start_oblique, vector_segID_main_oblique))

        num_seg <- length(vector_segID_subtree)
        for(iseg in 1:num_seg) {
          vector_length[iOblique, 1] <-
            vector_length[iOblique, 1] +
            segphylength(neuron, vector_segID_subtree[iseg])
          #print(segphylength(neuron, vector_segID_subtree[iseg]))
        }

        # print(vector_segID_subtree)

      }

      oblique_mean_length <- mean(vector_length)
      oblique_max_length <- max(vector_length)
      oblique_min_length <- min(vector_length)
      oblique_length <- sum(vector_length)
    }


    # apical dendrite ----
    apical_dendrite <- nat::as.neuron(neuron$d[which(neuron$d$Label %in% c(1, 20, 30, 40)),])

    apical_length <- cal_total_cable(apical_dendrite)
    apical_numOfNeurites <- cal_NumberOfNeurites(apical_dendrite)
    apical_numOfSegments <- apical_dendrite$NumSegs
    apical_branchpoints <- length(apical_dendrite$BranchPoints)
    apical_endpoints <- length(apical_dendrite$EndPoints)
    apical_totalLength <- cal_total_cable(apical_dendrite)
    apical_meanSegmentLength <- apical_totalLength / apical_numOfSegments
    apical_nodeToSomaMaxEucDist <- cal_root_EucDist(apical_dendrite, "max")
    apical_nodeToSomaMeanEucDist <- cal_root_EucDist(apical_dendrite, "mean")
    apical_nodeToSomaMaxPathDist <- cal_root_PathDist(apical_dendrite, "max")
    apical_nodeToSomaMeanPathDist <- cal_root_PathDist(apical_dendrite, "mean")
    # terminal_branch_length = cal_terminal_branch_length(neuron),
    #apical_tortuosity <- cal_tortuosity(apical_dendrite)
    # Mean_PA_Degree = as.numeric(Mean_PartitionAsymmetry_Degree),
    # Mean_PA_Length = as.numeric(Mean_PartitionAsymmetry_Length),
    # Ratio_AsymmetryBranch= cal_Ratio_AsymmetryBranch(neuron),
    # Mean_BifurAngle = cal_BifurAngles(neuron, "mean"),
    apical_volume <- cal_volume(apical_dendrite)
    apical_density <- apical_totalLength / apical_volume




    # basal dendrite ----
    basal_dendrite <- nat::as.neuron(neuron$d[which(neuron$d$Label %in% c(1, 50)),])

    basal_length <- cal_total_cable(basal_dendrite)
    basal_numOfNeurites <- cal_NumberOfNeurites(basal_dendrite)
    basal_numOfSegments <- basal_dendrite$NumSegs
    basal_branchpoints <- length(basal_dendrite$BranchPoints)
    basal_endpoints <- length(basal_dendrite$EndPoints)
    basal_totalLength <- cal_total_cable(basal_dendrite)
    basal_meanSegmentLength <- basal_totalLength / basal_numOfSegments
    basal_nodeToSomaMaxEucDist <- cal_root_EucDist(basal_dendrite, "max")
    basal_nodeToSomaMeanEucDist <- cal_root_EucDist(basal_dendrite, "mean")
    basal_nodeToSomaMaxPathDist <- cal_root_PathDist(basal_dendrite, "max")
    basal_nodeToSomaMeanPathDist <- cal_root_PathDist(basal_dendrite, "mean")
    # terminal_branch_length = cal_terminal_branch_length(neuron),
    #basal_tortuosity <- cal_tortuosity(basal_dendrite)
    # Mean_PA_Degree = as.numeric(Mean_PartitionAsymmetry_Degree),
    # Mean_PA_Length = as.numeric(Mean_PartitionAsymmetry_Length),
    # Ratio_AsymmetryBranch= cal_Ratio_AsymmetryBranch(neuron),
    # Mean_BifurAngle = cal_BifurAngles(neuron, "mean"),
    basal_volume <- cal_volume(basal_dendrite)
    basal_density <- basal_totalLength / basal_volume

    # whole dendrite ----
    whole_length <- cal_total_cable(neuron)
    whole_numOfNeurites <- cal_NumberOfNeurites(neuron)
    whole_numOfSegments <- neuron$NumSegs
    whole_branchpoints <- length(neuron$BranchPoints)
    whole_endpoints <- length(neuron$EndPoints)
    whole_totalLength <- cal_total_cable(neuron)
    whole_meanSegmentLength <- whole_totalLength / whole_numOfSegments
    whole_nodeToSomaMaxEucDist <- cal_root_EucDist(neuron, "max")
    whole_nodeToSomaMeanEucDist <- cal_root_EucDist(neuron, "mean")
    whole_nodeToSomaMaxPathDist <- cal_root_PathDist(neuron, "max")
    whole_nodeToSomaMeanPathDist <- cal_root_PathDist(neuron, "mean")
    #whole_tortuosity <- cal_tortuosity(neuron)
    whole_volume <- cal_volume(neuron)
    whole_density <- whole_totalLength / whole_volume


    data.frame(#arbor.NumOfNodes = arbor_node,
      arbor.Volume = arbor_volume,
      # arbor.Ly = arbor_Ly,
      # arbor.Lx = arbor_Lx,
      # arbor.Lz = arbor_Lz,
      # arbor.Length_PC1 = Length_PC1,
      # arbor.Length_PC2 = Length_PC2,
      # arbor.Length_PC3 = Length_PC3,
      arbor.Length = arbor_length,
      arbor.Density = arbor_density,
      arbor.NumOfSegments = arbor_num_segments,
      arbor.NodeToSomaMaxEucDist = arbor_node_root_MaxEucDist,
      arbor.NodeToSomaMeanEucDist = arbor_node_root_MeanEucDist,
      arbor.NodeToSomaMaxPathDist = arbor_node_root_MaxPathDist,
      arbor.NodeToSomaMeanPathDist = arbor_node_root_MeanPathDist,

      #trunk.NumOfNodes = trunk_node,
      trunk.Length = trunk_length,

      oblique.Num = oblique_num,
      oblique.MeanLength = oblique_mean_length,
      oblique.MaxLength = oblique_max_length,
      oblique.Length = oblique_length,

      #fractal_dimension = cal_FractalDimension(neuron)

      position_bifurcation = position_bifurcation,


      # basal dendrite ----
      basal.Length = basal_length ,
      basal.NumOfNeurites = basal_numOfNeurites,
      basal.NumOfSegments = basal_numOfSegments,
      basal.NumOfBranchPoints = basal_branchpoints,
      basal.NumOfEndPoints = basal_endpoints,
      basal.TotalLength = basal_totalLength,
      basal.MeanSegmentLength = basal_meanSegmentLength,
      basal.NodeToSomaMaxEucDist = basal_nodeToSomaMaxEucDist,
      basal.NodeToSomaMeanEucDist = basal_nodeToSomaMeanEucDist,
      basal.NodeToSomaMaxPathDist = basal_nodeToSomaMaxPathDist,
      basal.NodeToSomaMeanPathDist = basal_nodeToSomaMeanPathDist,
      basal.Volume = basal_volume,
      basal.Density = basal_density,

      # apical dendrite ----
      apical.Length = apical_length ,
      apical.NumOfNeurites = apical_numOfNeurites,
      apical.NumOfSegments = apical_numOfSegments,
      apical.NumOfBranchPoints = apical_branchpoints,
      apical.NumOfEndPoints = apical_endpoints,
      apical.TotalLength = apical_totalLength,
      apical.MeanSegmentLength = apical_meanSegmentLength,
      apical.NodeToSomaMaxEucDist = apical_nodeToSomaMaxEucDist,
      apical.NodeToSomaMeanEucDist = apical_nodeToSomaMeanEucDist,
      apical.NodeToSomaMaxPathDist = apical_nodeToSomaMaxPathDist,
      apical.NodeToSomaMeanPathDist = apical_nodeToSomaMeanPathDist,
      apical.Volume = apical_volume,
      apical.Density = apical_density,

      # whole dendrite ----
      whole.Length = whole_length ,
      whole.NumOfNeurites = whole_numOfNeurites,
      whole.NumOfSegments = whole_numOfSegments,
      whole.NumOfBranchPoints = whole_branchpoints,
      whole.NumOfEndPoints = whole_endpoints,
      whole.TotalLength = whole_totalLength,
      whole.MeanSegmentLength = whole_meanSegmentLength,
      whole.NodeToSomaMaxEucDist = whole_nodeToSomaMaxEucDist,
      whole.NodeToSomaMeanEucDist = whole_nodeToSomaMeanEucDist,
      whole.NodeToSomaMaxPathDist = whole_nodeToSomaMaxPathDist,
      whole.NodeToSomaMeanPathDist = whole_nodeToSomaMeanPathDist,
      whole.Volume = whole_volume,
      whole.Density = whole_density
    )
  }





cal_NumberOfNeurites <-
  function(neuron) {
    tmpD <- neuron$d
    tmpID_root <- tmpD$PointNo[which(tmpD$Parent == -1)]
    return(length(which(tmpD$Parent == tmpID_root)))
}

cal_total_cable <-
  function(neuron) {
    diffs <-
      neuron$d[, c("X","Y","Z")] - neuron$d[match(neuron$d$Parent, neuron$d$PointNo),
                                            c("X", "Y", "Z")]
    return(sum(sqrt(rowSums(diffs*diffs)), na.rm = TRUE))
}

cal_root_EucDist <-
  function(neuron, option) {
  EucDist <- sqrt((neuron$d$X - neuron$d$X[1])^2 +
                    (neuron$d$Y - neuron$d$Y[1])^2 +
                    (neuron$d$Z - neuron$d$Z[1])^2)

  if(option == "max") return(max(EucDist))
  if(option == "mean") return(mean(EucDist))
}

cal_root_PathDist <-
  function(neuron, option) {
    PathDist <- nat::get_distance_to_soma(neuron)
    if(option == "max") return(max(PathDist))
    if(option == "mean") return(mean(PathDist))
}

cal_FractalDimension <-
  function(neuron) {
    tmpD <- neuron$d[,c("X","Y","Z")]
    library(VoxR)
    return(VoxR::box_counting(data = tmpD, store_fit = FALSE, min_vox_size = 10))
  }

# get index of segments starting with index_node
get_subtree_segID <-
  function(neuron, index_node) {
    segID_apical <- c()
    index_node_apical_now <- c(index_node)

    while(TRUE) {
      counter <- 0
      index_node_apical_next = c()

      for(iSeg in 1:neuron$NumSegs) {
        tmpSeg = neuron$SegList[[iSeg]]
        if(tmpSeg[1] %in% index_node_apical_now) {
          counter = counter + 1
          segID_apical = c(segID_apical, iSeg)
          index_node_apical_next = c(index_node_apical_next, tmpSeg[length(tmpSeg)])
          #print(tmpSeg[length(tmpSeg)])
        }
      }

      index_node_apical_now = index_node_apical_next

      if(counter == 0)
        break
    }

    return(segID_apical)
  }


###get the ith segment physical length of a neuron
segphylength <-
  function(neuron,i){
    stopifnot(all(class(neuron)==c("neuron","list")),length(i)==1)

    cablel <- 0
    if(lengths(neuron$SegList[i])>1){
      cablel<-
        sum(sqrt(rowSums((neuron$d[neuron$SegList[[i]][1:(lengths(neuron$SegList[i])-1)],3:5]
                          - neuron$d[neuron$SegList[[i]][2:lengths(neuron$SegList[i])],3:5])^2)),
            na.rm = TRUE)
    }
    return(cablel)
  }

cal_volume <-
  function(neuron) {
    return(tryCatch(geometry::convhulln(neuron$d[,3:5],options="FA")$vol,
                    error=function(e)0))
}
