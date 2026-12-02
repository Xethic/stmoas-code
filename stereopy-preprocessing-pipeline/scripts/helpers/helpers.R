recode_age <- function(ages) {
  return(forcats::fct_recode(forcats::as_factor(ages), Young = "17", Middle = "73", Old = "112"))
}

recode_bregmas <- function(bregmas) {
  return(forcats::fct_recode(forcats::as_factor(bregmas), "1" = "-1.7", "2" = "-2.06", "3" = "-2.7", "4" = "-3.52", "5" = "-4.72"))
}