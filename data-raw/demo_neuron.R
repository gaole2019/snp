## code to prepare `demo_neuron` dataset goes here
demo_neuron_neurite <-
  nat::read.neuron(f = "data-raw/212064-011_neurite.swc")

usethis::use_data(demo_neuron_neurite, overwrite = TRUE)

demo_neuron_dendrite <-
  nat::read.neuron(f = "data-raw/212064-011_dendrite.swc")

usethis::use_data(demo_neuron_dendrite, overwrite = TRUE)

demo_neuron_axon <-
  nat::read.neuron(f = "data-raw/212064-011_axon.swc")

usethis::use_data(demo_neuron_axon, overwrite = TRUE)
