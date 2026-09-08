#' Align the morphology of two neurons
#'
#' @param nl_neuron1
#' @param nl_neuron2
#'
#' @returns
#' @export
#'
#' @examples
#' nl_neuron1 <- nat::read.neuron("/home/dell/Documents/LeGAO/neuron1.swc")
#' nl_neuron2 <- nat::read.neuron("/home/dell/Documents/LeGAO/neuron2.swc")
#'
#' nl_neuron2$d$X <- nl_neuron2$d$X + 2
#' nl_neuron2$d$Y <- nl_neuron2$d$Y + 2
#'
#' library(rgl)
#' open3d()
#' plot3d(nl_neuron1, color = "red", WithText = T)
#' plot3d(nl_neuron2, color = "blue", WithText = T)
#'
#'
#'
snp_align_neurons <-
  function(nl_neuron1, nl_neuron2) {
    #nl_neuron1 = n1
    #nl_neuron2 = n2

    n1_segment_num <- nl_neuron1$NumSegs
    n2_segment_num <- nl_neuron2$NumSegs

    # neuron 1: for each segment, get their child segment ----
    list_n1_num_child <- list()
    for (iSeg in 1:n1_segment_num) {
      index_node_seg_n1 <- nl_neuron1$SegList[[iSeg]]
      index_seg_child <-
        which(unlist(lapply(nl_neuron1$SegList,
                            function(x) {
                              x[1] == index_node_seg_n1[length(index_node_seg_n1)]
                            })))

      #n1_num_child[iSeg,1] <- length(index_seg_child)
      list_n1_num_child[[iSeg]] <- index_seg_child
    }


    # neuron 2: for each segment, get their child segment ----
    list_n2_num_child <- list()
    for (iSeg in 1:n2_segment_num) {
      index_node_seg_n2 <- nl_neuron2$SegList[[iSeg]]
      index_seg_child <-
        which(unlist(lapply(nl_neuron2$SegList,
                            function(x) {
                              x[1] == index_node_seg_n2[length(index_node_seg_n2)]
                            })))

      #n1_num_child[iSeg,1] <- length(index_seg_child)
      list_n2_num_child[[iSeg]] <- index_seg_child
    }


    matrix_weight <- matrix(nrow = n1_segment_num, ncol = n2_segment_num)
    matrix_alignment <- matrix(nrow = n1_segment_num, ncol = n2_segment_num)

    #iSeg <- 5
    #jSeg <- 11

    for (iSeg in n1_segment_num:1) {
      for (jSeg in n2_segment_num:1) {
        #print(paste0(iSeg, "-", jSeg))
        index_node_seg_n1 <- nl_neuron1$SegList[[iSeg]]
        index_node_seg_n2 <- nl_neuron2$SegList[[jSeg]]

        coord_seg_n1 <- nl_neuron1$d[index_node_seg_n1, c("X","Y","Z")]
        coord_seg_n2 <- nl_neuron2$d[index_node_seg_n2, c("X","Y","Z")]

        distance_between_two_segments <-
          func_cal_distance(coord_seg_n1, coord_seg_n2)

        if (length(list_n1_num_child[[iSeg]]) == 0 &
            length(list_n2_num_child[[jSeg]]) == 0) {
          matrix_weight[iSeg, jSeg] <- distance_between_two_segments
          matrix_alignment[iSeg, jSeg] <- paste0(iSeg, "-", jSeg)
        }


        if (length(list_n1_num_child[[iSeg]]) == 0 &
            length(list_n2_num_child[[jSeg]]) == 2) {
          # 1. localize child of jSeg
          tmp_weight1 <- matrix_weight[iSeg, list_n2_num_child[[jSeg]][1]]
          tmp_align1 <- matrix_alignment[iSeg, list_n2_num_child[[jSeg]][1]]

          tmp_weight2 <- matrix_weight[iSeg, list_n2_num_child[[jSeg]][2]]
          tmp_align2 <- matrix_alignment[iSeg, list_n2_num_child[[jSeg]][2]]

          # 2. calculate weight_iSeg_jSegChild1 and weight_iSeg_jSegChild2
          if (tmp_weight1 < tmp_weight2) {
            matrix_weight[iSeg, jSeg] <- distance_between_two_segments + tmp_weight1
            matrix_alignment[iSeg, jSeg] <- paste0(iSeg, "-", jSeg, ";", tmp_align1)
          } else {
            matrix_weight[iSeg, jSeg] <- distance_between_two_segments + tmp_weight2
            matrix_alignment[iSeg, jSeg] <- paste0(iSeg, "-", jSeg, ";", tmp_align2)
          }
        }


        if (length(list_n1_num_child[[iSeg]]) == 2 &
            length(list_n2_num_child[[jSeg]]) == 0) {
          # 2. calculate weight_iSegChild1_jSeg and weight_iSegChild2_jSeg
          # 1. localize child of iSeg
          tmp_weight1 <- matrix_weight[list_n1_num_child[[iSeg]][1], jSeg]
          tmp_align1 <- matrix_alignment[list_n1_num_child[[iSeg]][1], jSeg]

          tmp_weight2 <- matrix_weight[list_n1_num_child[[iSeg]][2], jSeg]
          tmp_align2 <- matrix_alignment[list_n1_num_child[[iSeg]][2], jSeg]

          # 2. calculate weight_iSeg_jSegChild1 and weight_iSeg_jSegChild2
          if (tmp_weight1 < tmp_weight2) {
            matrix_weight[iSeg, jSeg] <- distance_between_two_segments + tmp_weight1
            matrix_alignment[iSeg, jSeg] <- paste0(iSeg, "-", jSeg, ";", tmp_align1)
          } else {
            matrix_weight[iSeg, jSeg] <- distance_between_two_segments + tmp_weight2
            matrix_alignment[iSeg, jSeg] <- paste0(iSeg, "-", jSeg, ";", tmp_align2)
          }
        }


        if (length(list_n1_num_child[[iSeg]]) == 2 &
            length(list_n2_num_child[[jSeg]]) == 2) {
          # condition 1
          #weight_iSeg_jSegChild1
          #weight_iSeg_jSegChild2

          condition1_tmp_weight1 <- matrix_weight[iSeg, list_n2_num_child[[jSeg]][1]]
          condition1_tmp_align1 <- matrix_alignment[iSeg, list_n2_num_child[[jSeg]][1]]

          condition1_tmp_weight2 <- matrix_weight[iSeg, list_n2_num_child[[jSeg]][2]]
          condition1_tmp_align2 <- matrix_alignment[iSeg, list_n2_num_child[[jSeg]][2]]

          # condition 2
          #weight_iSegChild1_jSeg
          #weight_iSegChild2_jSeg

          condition2_tmp_weight1 <- matrix_weight[list_n1_num_child[[iSeg]][1], jSeg]
          condition2_tmp_align1 <- matrix_alignment[list_n1_num_child[[iSeg]][1], jSeg]

          condition2_tmp_weight2 <- matrix_weight[list_n1_num_child[[iSeg]][2], jSeg]
          condition2_tmp_align2 <- matrix_alignment[list_n1_num_child[[iSeg]][2], jSeg]

          #condition 3
          #weight_iSegChid1_jSegChid1 + weight_iSegChid2_jSegChid2
          #weight_iSegChid1_jSegChid2 + weight_iSegChid2_jSegChid1
          condition3_tmp_weight1 <-
            matrix_weight[list_n1_num_child[[iSeg]][1], list_n2_num_child[[jSeg]][1]] +
            matrix_weight[list_n1_num_child[[iSeg]][2], list_n2_num_child[[jSeg]][2]]

          condition3_tmp_align1 <-
            paste0(matrix_alignment[list_n1_num_child[[iSeg]][1], list_n2_num_child[[jSeg]][1]],
                   ";",
                   matrix_alignment[list_n1_num_child[[iSeg]][2], list_n2_num_child[[jSeg]][2]])

          condition3_tmp_weight2 <-
            matrix_weight[list_n1_num_child[[iSeg]][1], list_n2_num_child[[jSeg]][2]] +
            matrix_weight[list_n1_num_child[[iSeg]][2], list_n2_num_child[[jSeg]][1]]

          condition3_tmp_align2 <-
            paste0(matrix_alignment[list_n1_num_child[[iSeg]][1], list_n2_num_child[[jSeg]][2]],
                   ";",
                   matrix_alignment[list_n1_num_child[[iSeg]][2], list_n2_num_child[[jSeg]][1]])


          df_result <-
            data.frame(weight = c(condition1_tmp_weight1,
                                  condition1_tmp_weight2,
                                  condition2_tmp_weight1,
                                  condition2_tmp_weight2,
                                  condition3_tmp_weight1,
                                  condition3_tmp_weight2),
                       align = c(condition1_tmp_align1,
                                 condition1_tmp_align2,
                                 condition2_tmp_align1,
                                 condition2_tmp_align2,
                                 condition3_tmp_align1,
                                 condition3_tmp_align2))

          # todo > 1 results
          final_weight <- min(df_result$weight)[1]
          final_align <- df_result$align[which(df_result$weight == min(df_result$weight))][1]

          matrix_weight[iSeg, jSeg] <- distance_between_two_segments + final_weight
          matrix_alignment[iSeg, jSeg] <- paste0(iSeg, "-", jSeg, ";", final_align)
        }
      }
    }

    return(list("weight" = matrix_weight,
                "alignment" = matrix_alignment))
  }


# calculate distance (minimal value of all possible pairs of nodes) between two segments ----
func_cal_distance <-
  function(tmp_coord_seg_n1, tmp_coord_seg_n2) {

    #tmp_coord_seg_n1 <- coord_seg_n1
    #tmp_coord_seg_n2 <- coord_seg_n2

    length_seg_n1 <-
      sum(sqrt(rowSums(tmp_coord_seg_n1[2:nrow(tmp_coord_seg_n1),] -
                         tmp_coord_seg_n1[1:(nrow(tmp_coord_seg_n1) - 1),])^2))

    length_seg_n2 <-
      sum(sqrt(rowSums(tmp_coord_seg_n2[2:nrow(tmp_coord_seg_n2),] -
                         tmp_coord_seg_n2[1:(nrow(tmp_coord_seg_n2) - 1),])^2))
    df_coord_seg_n1_n2 <-
      data.frame(NeuronID = c(rep(1, nrow(tmp_coord_seg_n1)),
                              rep(2, nrow(tmp_coord_seg_n2))),
                 rbind(tmp_coord_seg_n1, tmp_coord_seg_n2))
    dis_all <-
      as.matrix(dist(df_coord_seg_n1_n2[,c("X","Y","Z")], method = "euclidean"))
    dis_valid <-
      dis_all[1:nrow(tmp_coord_seg_n1),
              nrow(tmp_coord_seg_n1) + (1:nrow(tmp_coord_seg_n2))]

    #t12 <- apply(X = dis_valid, MARGIN = 1, FUN = function(x) min(x))
    #t21 <- apply(X = dis_valid, MARGIN = 2, FUN = function(x) min(x))

    n1_to_n2 <- max(apply(X = dis_valid, MARGIN = 1, FUN = function(x) min(x)))
    n2_to_n1 <- max(apply(X = dis_valid, MARGIN = 2, FUN = function(x) min(x)))

    #return(mean(dis_valid) * mean(c(length_seg_n1, length_seg_n2)))
    #return(mean(dis_valid))
    #return(min(dis_valid))
    return((n1_to_n2 + n2_to_n1)/2)
  }


