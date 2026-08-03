#' Read label file generated from ITK-SNAP
#'
#' @param label_file
#'
#' @returns
#' @export
#'
#' @examples
snp_read_itksnap_label <- function(label_file) {
  itksnap_label <- read.table(
    file = label_file,
    comment.char = "#",
    col.names = c('IDX','R','G','B','A','VIS','MSH','LABEL')
  )

  return(itksnap_label)
}
