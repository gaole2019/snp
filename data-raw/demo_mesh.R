## code to prepare `demo_mesh` dataset goes here
demo_mesh <-
  rgl::readOBJ(con = "data-raw/997_root.obj")

usethis::use_data(demo_mesh, overwrite = TRUE)

