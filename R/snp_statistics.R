#' Effect size: Cohen's D between two samples
#'
#' @param value_group1
#' @param value_group2
#'
#' @return
#' @export
#'
#' @examples
snp_calculate_cohen_d <-
  function(value_group1, value_group2) {
    mean_value_group1 <- mean(value_group1)
    mean_value_group2 <- mean(value_group2)

    sd_value_group12 <- sd(c(value_group1, value_group2))

    cohen_d <-
      (mean_value_group1 - mean_value_group2) / sd_value_group12

    return(cohen_d)
  }
