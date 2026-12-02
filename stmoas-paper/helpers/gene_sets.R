GENE_SETS = list(
  ### Early phase
  classical_complement_pathway = c("C1qa", "C2", "C3", "C4a", "C4b", "Hc"), # Classical complement pathway, Hc=C5, Middle + early phase
  lectin_complement_pathway = c("Masp1", "Masp2", "Mbl1", "Mbl2"), # Lectin complement pathway
  alternative_complement_pathway = c("Cfb", "Cfd", "Cfp"), # Alternative complement pathway
  ### Late phase
  complement_pathway_late = c("Hc", "C6", "C7", "C8a", "C8b", "C9"),
  ### Inhibitors
  complement_pathway_inhibitors = c("Serping1", "Cd55", "Cd59a", "Cd59b", "C4bp", "Cfh"), # Serping1 =  C1-inhibitor
  ### Complement receptors
  complement_pathway_receptors = c("Cr1l", "Cr2", "Itgam", "Itgax", "Itgb2", "C3ar1", "C5ar1", "C5ar2") # Itgam = CR3, Itgax + Itgb2 = Integrin alphaXbeta2 (CR4)
  ### Complement proteins upstream of C3a generation (mouse orthologs)
  # Human list:C1QA, C1QB, C1QC, C1R, C1S, C2, C3, C4, C4A, C4B, C4BPA. C4BPB, CFB, CFD, CFH, CFI, MASP1, MASP2, MBL2
  # Taken from: https://www.medrxiv.org/content/10.1101/2021.06.08.21258481v1.full.pdf
)
