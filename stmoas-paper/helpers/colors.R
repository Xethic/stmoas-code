# Do color mappings: cell types, samples, age,...

require(pals)

# List of different color palettes
palettes <- list(
  # Age (single hue palettes from colorbrewer)
  Ages = list(
    Brain = list(Young = "#cbc9e2", Middle = "#9e9ac8", Old = "#6a51a3"),
    Brain1 = list(Young = "#cbc9e2", Middle = "#9e9ac8", Old = "#6a51a3"),
    Brain2 = list(Young = "#cbc9e2", Middle = "#9e9ac8", Old = "#6a51a3"),
    Brain3 = list(Young = "#cbc9e2", Middle = "#9e9ac8", Old = "#6a51a3"),
    Brain4 = list(Young = "#cbc9e2", Middle = "#9e9ac8", Old = "#6a51a3"),
    Brain5 = list(Young = "#cbc9e2", Middle = "#9e9ac8", Old = "#6a51a3"),
    Bulb = list(Young = "#e0a387", Middle = "#b96a59", Old = "#743a36"),
    Heart = list(Young = "#fcae91", Middle = "#fb6a4a", Old = "#cb181d"),
    Kidney = list(Young = "#fdbe85", Middle = "#fd8d3c", Old = "#d94701"),
    Liver = list(Young = "#fbb4b9", Middle = "#f768a1", Old = "#ae017e"),
    Lung = list(Young = "#bdd7e7", Middle = "#6baed6", Old = "#2171b5"),
    Spleen = list(Young = "#bae4b3", Middle = "#74c476", Old = "#238b45")
  ),
  Groups = list(
    Brain = list(Controls = "#cbc9e2", `Infection Day6` = "#6a51a3"),
    Bulb = list(Controls = "#e0a387", `Infection Day6` = "#743a36"),
    Kidney = list(Controls = "#fdbe85", `Infection Day6` = "#d94701"),
    Liver = list(Controls = "#fbb4b9", `Infection Day6` = "#ae017e"),
    Lung = list(Controls = "#bdd7e7", `Infection Day6` = "#2171b5")
  ),
  # Cell type (general: 20 colors, high contrast between colors)
  Cell_types = c(
    "#222222", "#F3C300", "#875692", "#F38400", "#A1CAF1", "#BE0032", "#C2B280",
    "#848482", "#008856", "#E68FAC", "#0067A5", "#F99379", "#604E97", "#F6A600",
    "#B3446C", "#DCD300", "#882D17", "#8DB600", "#654522", "#E25822", "#2B3D26"),
  # Tissues (in context without age: darkest version)
  Tissues = list(Lung = "#2171b5", Liver = "#525252", Spleen = "#238b45", Kidney = "#d94701", Heart = "#cb181d",
                 Brain = "#6a51a3", Bulb = "#743a36",
                 Brain1 = "#6a51a3", Brain2 = "#5f4993", Brain3 = "#554182", Brain4 = "#4a3972", Brain5 = "#403162"),
  Clusters = c("#1F1F1F", "#D8AD0B", "#73517C", "#D67724", "#96B3D0",
            "#AC002C", "#AB9F79", "#767675", "#027A4D", "#C38599", "#065C94",
            "#D18978", "#55497C", "#DB9408", "#924961", "#C4BC01", "#7A2A18",
            "#7EA203", "#5E3D13", "#BA5A42", "#21391A", "#5C5C5C",
            "#FFD461", "#B182BC", "#FFA875", "#B6DBFF", "#F54E65", "#D9C897",
            "#A7A7A5", "#4CAF7E", "#FFA9C5", "#5793D0", "#FFB3A3", "#8E7EC4",
            "#FFBF78", "#E17296", "#EBE235", "#C06255", "#A6D042", "#98775B",
            "#FF8568", "#63735F"),
  Brain_clusters = list("Amygdala 1" ="#9BC388", "Amygdala 2" = "#D18FB2", "Basolateral amygdalar nucleus" = "#385A82", "Striatum" = "#B5B0B1",
                         "Endopiriform nucleus" = "#804C22", "Entorhinal area" = "#9C382D", "Cortex layer I" = "#F5E085", "Cortex layer II" = "#88B3E3",
                         "Cortex layer III" = "#D73880", "Cortex layer IV" = "#6C468F", "Cortex layer V" = "#EE882D", "Cortex layer VI" = "#6E468E",
                         "Retrospinal area" = "#804C22", "Retrospinal area 1" = "#804C22", "Retrospinal area 2" = "#804C22", "Cortical subplate" = "#FFCF00", "Outer cortical plate" = "#88B3E3", "Inner cortical plate" = "#6C468F",
                         "CA1 & CA3" = "#3E509B", "CA1-3" = "#3E509B", "CA1 & CA2" = "#3E509B", "CA3" = "#3E509B",
                         "Dentate gyrus" = "#33A6C2", "Molecular layer" = "#C6B2CD", "Stratum radiatum" = "#C6B2CD", "Stratum oriens" = "#C6B2CD", "Hypothalamus" = "#01733A",
                         "Thalamic reticular nucleus" = "#73AD4B", "Globus pallidus" = "#FFC676", "Choroid plexus" = "#CEC02D", "Thalamus 1" = "#4072B6",
                         "Thalamus 2 & 3" = "#FBA49B", "Ventricle" = "#878339", "White matter" = "#CB392F",
                         "Piriform area" = "#f46d43", "Midbrain" = "#9426A1", "Substantia nigra" = "#7fbc41",
                         "Pons" = "#80cdc1", "Retrohippocampal region" = "#bf812d", "Immune cells" = "#fb9a99", "Cerebrovasculature" = "#000000",
                         "Cerebellum" = "#ccebc5",
                         "Tissue border" = "#FFFFFF", "Unknown" = "#000000"),
  Bulb_clusters = list("Granule layer" ="#9BC388", "Granule layer border" = "#D18FB2", "Inner plexiform layer" = "#385A82", "Mitral layer" = "#B5B0B1",
                       "Outer plexiform layer" = "#804C22", "Glomerular layer" = "#33A6C2", "Glomerular layer border" = "#FFC676", "Olfactory nerve layer" = "#9426A1",
                       "Anterior commissure" = "#878339", "Tissue border" = "#FFFFFF", "Unknown" = "#000000"),
  Clusters_alt = unname(pals::polychrome(36))
)

get_cluster_colors <- function(lvls) {
  clrs <- palettes$Clusters[1:length(lvls)]
  names(clrs) <- lvls
  return(clrs)
}
