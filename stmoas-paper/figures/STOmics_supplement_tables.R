library(openxlsx)
install.packages("openxlsx")


OUTPUT_PATH = "/local/"


save.xlsx <- function(dflst, filename, order_by=NULL, decreasing=F, textstyle=openxlsx::createStyle(numFmt = "@"), textcols=1, ...) {
  if(!is.null(order_by)){
    to_write <- lapply(dflst, function(df) {
      return(df[order(df[,order_by], decreasing=decreasing),])
    })
  }
  else {
    to_write <- dflst
  }
  names(to_write) <- gsub("/", "-", names(to_write), fixed=T) # Replace unusual characters, otherwise Excel will complain about corrupt data sheets.
  wb <- write.xlsx(to_write, filename, ...)
  # Modify workbook to format selected names as TEXT to prevent automatic conversion by Excel!
  for(sheet in names(to_write)){
    openxlsx::addStyle(wb = wb, sheet = sheet,
                       rows = 1:(nrow(to_write[[sheet]])+1), cols = textcols,
                       gridExpand = T,
                       style = textstyle)
  }
  # Overwrite previously saved workbook
  openxlsx::saveWorkbook(wb, filename, overwrite = T)
}


degs_brain1 <- read_csv("/local/")
degs_brain1$diff_pct <- degs_brain1$pct.1 - degs_brain1$pct.2

degs_brain2 <- read_csv("/local/")
degs_brain2$diff_pct <- degs_brain2$pct.1 - degs_brain2$pct.2

degs_brain3 <- read_csv("/local/")
degs_brain3$diff_pct <- degs_brain3$pct.1 - degs_brain3$pct.2

degs_brain4 <- read_csv("/local/")
degs_brain4$diff_pct <- degs_brain4$pct.1 - degs_brain4$pct.2

degs_brain5 <- read_csv("/local/")
degs_brain5$diff_pct <- degs_brain5$pct.1 - degs_brain5$pct.2



degs <- list("Brain1" = degs_brain1,
             "Brain2" = degs_brain2,
             "Brain3" = degs_brain3,
             "Brain4" = degs_brain4,
             "Brain5" = degs_brain5)
 
save.xlsx(degs, paste0(OUTPUT_PATH, "degs.xlsx"))




markers_brain1 <- read_csv("/local/")
markers_brain1$diff_pct <- markers_brain1$pct.1 - markers_brain1$pct.2

markers_brain2 <- read_csv("/local/")
markers_brain2$diff_pct <- markers_brain2$pct.1 - markers_brain2$pct.2

markers_brain3 <- read_csv("/local/")
markers_brain3$diff_pct <- markers_brain3$pct.1 - markers_brain3$pct.2

markers_brain4 <- read_csv("/local/")
markers_brain4$diff_pct <- markers_brain4$pct.1 - markers_brain4$pct.2

markers_brain5 <- read_csv("/local/")
markers_brain5$diff_pct <- markers_brain5$pct.1 - markers_brain5$pct.2

markers <- list("Brain1" = markers_brain1,
             "Brain2" = markers_brain2,
             "Brain3" = markers_brain3,
             "Brain4" = markers_brain4,
             "Brain5" = markers_brain5)

save.xlsx(markers, paste0(OUTPUT_PATH, "markers.xlsx"))













