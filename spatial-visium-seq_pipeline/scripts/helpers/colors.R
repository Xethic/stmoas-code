# Helper for a consistent color usage. Exported as single palettes list.
require(pals)

# List of different color palettes
palettes <- list(
  # Age (single hue palettes from colorbrewer)
  Ages = list(
    Liver = list(Young = "#cccccc", Middle = "#969696", Old = "#525252"),
    Lung = list(Young = "#bdd7e7", Middle = "#6baed6", Old = "#2171b5"),
    Brain = list(Young = "#cbc9e2", Middle = "#9e9ac8", Old = "#6a51a3"),
    Spleen = list(Young = "#bae4b3", Middle = "#74c476", Old = "#238b45"),
    Kidney = list(Young = "#fdbe85", Middle = "#fd8d3c", Old = "#d94701"),
    Heart = list(Young = "#fcae91", Middle = "#fb6a4a", Old = "#cb181d")
  ),
  # Cell type (general: 20 colors, high contrast between colors)
  #Cell_types = kelly()[-c(1,2)], # remove black and white
  Cell_types = c(
    "#222222", "#F3C300", "#875692", "#F38400", "#A1CAF1", "#BE0032", "#C2B280",
    "#848482", "#008856", "#E68FAC", "#0067A5", "#F99379", "#604E97", "#F6A600",
    "#B3446C", "#DCD300", "#882D17", "#8DB600", "#654522", "#E25822", "#2B3D26"),
  # Tissues (in context without age: darkest version)
  Tissues = list(Lung = "#2171b5", Liver = "#525252", Spleen = "#238b45", Kidney = "#d94701", Heart = "#cb181d",
                 Brain = "#6a51a3", Bulb = "#9b54f3", SubcFat="#b15928",
                 # For now use the same for all 5 brain slices (otherwise there may be too many colors)
                 Brain1 = "#6a51a3", Brain2 = "#5f4993", Brain3 = "#554182", Brain4 = "#4a3972", Brain5 = "#403162"),
  Color_generator = grDevices::colors()[grep('gr(a|e)y', grDevices::colors(), invert = T)],
  # More colors (kelly darkened and brightened with colorspace package)
  Clusters = c("#1F1F1F", "#D8AD0B", "#73517C", "#D67724", "#96B3D0", 
            "#AC002C", "#AB9F79", "#767675", "#027A4D", "#C38599", "#065C94", 
            "#D18978", "#55497C", "#DB9408", "#924961", "#C4BC01", "#7A2A18", 
            "#7EA203", "#5E3D13", "#BA5A42", "#21391A", "#F6F7F8", "#5C5C5C", 
            "#FFD461", "#B182BC", "#FFA875", "#B6DBFF", "#F54E65", "#D9C897", 
            "#A7A7A5", "#4CAF7E", "#FFA9C5", "#5793D0", "#FFB3A3", "#8E7EC4", 
            "#FFBF78", "#E17296", "#EBE235", "#C06255", "#A6D042", "#98775B", 
            "#FF8568", "#63735F")
)
