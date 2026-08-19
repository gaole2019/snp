#' get the raw GFP cube in NRRD format based on the specified coordinate
#'
#' @param coord_x x
#' @param coord_y y
#' @param coord_z z
#' @param ResX image resolution along x-axis, e.g., 0.35, see catalog
#' @param ResY image resolution along y-axis, e.g., 0.35
#' @param ResZ image resolution along z-axis, e.g., 1
#' @param CubeSizeX
#' @param CubeSizeY
#' @param CubeSizeZ
#' @param in_dir 'XXX/ch00webm/'
#' @param format 'webm', 'hevc'
#' @param out_nrrd_dir 'XXX/ch00nrrd/'
#'
#' @returns
#' @export
#'
#' @examples
snp_get_raw_GFP_cube <-
  function(coord_x, coord_y, coord_z,
           ResX, ResY, ResZ,
           CubeSizeX, CubeSizeY, CubeSizeZ,
           in_dir,
           format,
           out_nrrd_dir) {

    IndexX <- floor(coord_x / ResX / CubeSizeX) * CubeSizeX
    IndexY <- floor(coord_y / ResY / CubeSizeY) * CubeSizeY
    IndexZ <- floor(coord_z / ResZ / CubeSizeZ) * CubeSizeZ

    tmpPathCompress <-
      paste0(in_webm_dir,
             'z', stringr::str_pad(IndexZ, width = 8, side = "left", pad = 0),
             '/y', stringr::str_pad(IndexY, width = 8, side = "left", pad = 0),
             '.x', stringr::str_pad(IndexX, width = 8, side = "left", pad = 0),
             ".webm")

    tmpPathNrrd <-
      paste0(out_nrrd_dir,
             'z', stringr::str_pad(IndexZ, width = 8, side = "left", pad = 0),
             '/y', stringr::str_pad(IndexY, width = 8, side = "left", pad = 0),
             '.x', stringr::str_pad(IndexX, width = 8, side = "left", pad = 0),
             ".nrrd")

    if(file.exists(tmpPathCompress) == TRUE &
       file.exists(tmpPathNrrd) == FALSE) {
      command <-
        paste0("fnt-video2cube -i ", tmpPathCompress, " -o ", tmpPathNrrd, " -x 1 -y 1 -z 1")
      system(command, ignore.stdout = TRUE, ignore.stderr = TRUE)
      return(TRUE)
    } else {
      return(FALSE)
    }

  }
