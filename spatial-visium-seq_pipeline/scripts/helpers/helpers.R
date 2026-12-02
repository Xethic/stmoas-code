# Numeric age to categorical
recode_age <- function(ages) {
  return(fct_recode(as_factor(ages), Young = "17", Middle = "73", Old = "112"))
}
