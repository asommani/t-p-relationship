# Color schemes

library(RColorBrewer)
corrcol <- rev((colorRampPalette(c("#67001F", "#B2182B", "#D6604D", "#F4A582",
                                   "#FDDBC7", "#FFFFFF", "#D1E5F0", "#92C5DE",
                                   "#4393C3", "#2166AC", "#053061")))(200))
corr_pal <- c("#67001F", "#B2182B", "#D6604D", "#F4A582",
              "#FDDBC7", "#FFFFFF", "#D1E5F0", "#92C5DE",
              "#4393C3", "#2166AC", "#053061")

###################################### IPCC colors
col_ipcc_precip <- function(n) {
  colorRampPalette(c(rgb(84,48,5,maxColorValue = 255),
                     rgb(140,81,10,maxColorValue = 255),
                     rgb(191,129,45,maxColorValue = 255),
                     rgb(223,194,125,maxColorValue = 255),
                     rgb(246,232,195,maxColorValue = 255),
                     rgb(245,245,245,maxColorValue = 255),
                     rgb(199,234,229,maxColorValue = 255),
                     rgb(128,205,193,maxColorValue = 255),
                     rgb(53,151,143,maxColorValue = 255),
                     rgb(1,102,94,maxColorValue = 255),
                     rgb(0,60,48,maxColorValue = 255)),space="rgb")(n)
}


col_ipcc_temperature <- function(n) {
  rev(colorRampPalette(c(rgb(103,0,31,maxColorValue = 255),rgb(178,24,43,maxColorValue = 255),rgb(214,96,77,maxColorValue = 255),rgb(244,165,130,maxColorValue = 255),rgb(253,219,199,maxColorValue = 255),rgb(247,247,247,maxColorValue = 255),rgb(209,229,240,maxColorValue = 255),rgb(146,197,222,maxColorValue = 255),rgb(67,147,195,maxColorValue = 255),rgb(33,102,172,maxColorValue = 255),rgb(5,48,97,maxColorValue = 255)),space="rgb")(n))
}
col_ipcc_sequential_blue <- function(n) {
  colorRampPalette(c(rgb(237,248,251,maxColorValue = 255),
                     rgb(179,205,227,maxColorValue = 255),
                     rgb(140,150,198,maxColorValue = 255),
                     rgb(136,86,167,maxColorValue = 255),
                     rgb(129,15,124,maxColorValue = 255)),space="rgb")(n)
}

col_ipcc_sequential_green <- function(n) {
  colorRampPalette(c(rgb(255,255,204,maxColorValue = 255),
                     rgb(194,230,153,maxColorValue = 255),
                     rgb(120,198,121,maxColorValue = 255),
                     rgb(49,163,84,maxColorValue = 255),
                     rgb(0,104,55,maxColorValue = 255)),space="rgb")(n)
}

####################

