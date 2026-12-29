# All workers start in the project selected by 00_run.R.
project <- normalizePath(getwd(),winslash="/",mustWork=TRUE)
stopifnot(file.exists(file.path(project,"scripts/00_run.R")))
dir0 <- root <- sub("/$","",dirname(dirname(project)))
# Resolve paths stored by another Windows/WSL installation in copied manifests.
local_inputs <- function(x) {
  z <- chartr("\\", "/", x)
  i <- grepl("/projects/flt_edu/", z, fixed=TRUE)
  z[i] <- file.path(project,sub("^.*/projects/flt_edu/","",z[i]))
  z
}
