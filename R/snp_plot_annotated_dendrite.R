#' Plot dendrite domains in different colors
#'
#' @param SWCPath_dendrite_annot path of SWC files for annotated dendrites
#'
#' @return
#' @export
#'
#' @examples
snp_plot_annotated_dendrite <- function(SWCPath_dendrite_annot){

  Name_Compartement <- c("Trunk", "Tuft", "Oblique", "Basal")
  Label_Compartment <- c(20, 30, 40, 50)
  Color_Compartment <- c("blue", "red", "green", "black")

  NumNeuron <- length(SWCPath_dendrite_annot)

  for (iNeuron in 1:NumNeuron) {
    dendrite_annot <- read.neuron(SWCPath_dendrite_annot[iNeuron])
    #dendrite_annot <- nat::read.neuron("/tmp/212064_009_dendrite_annotated.swc")

    swc_annot <- dendrite_annot$d

    for (iCompartment in 1:4) {
      vis_index_node_apical <- which(swc_annot$Label == Label_Compartment[iCompartment])
      coord_start <- swc_annot[vis_index_node_apical, c("X", "Y", "Z")]

      vis_index_parent <- match(swc_annot$Parent[vis_index_node_apical], swc_annot$PointNo)
      coord_end <- swc_annot[vis_index_parent, c("X", "Y", "Z")]


      numSeg <- nrow(coord_start)
      if (numSeg == 0) {
        next
      }

      coord_seg <- matrix(nrow = numSeg * 2, ncol = 3)

      coord_seg[seq(1, numSeg * 2, 2), ] <- as.matrix(coord_start)
      coord_seg[seq(2, numSeg * 2, 2), ] <- as.matrix(coord_end)

      rgl::segments3d(x = coord_seg,
                      color = Color_Compartment[iCompartment])
    }
  }
}
