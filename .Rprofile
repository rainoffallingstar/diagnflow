# This will set version specific user library paths to overcome
# package conflicts when using different R versions.
#

USERNAME <- Sys.getenv("USER")

# Change R_LIB_ROOT to e.g. /g/<yourgroup>/<username>/R/ to install
# packages on your group share (/home/<username> has a 800MB limit)
R_LIB_ROOT <- paste0("/g/huber/users/", USERNAME, "/R-lib/") # do note the trailing_slash!

match <- gsub(".*easybuild\\/.+?([0-9]\\..+)\\/lib.*\\/R", "\\1", R.home())

if (match != R.home()) {
  r_version <- match
} else {
  r_version <- paste0(R.Version()["major"], ".", R.Version()["minor"])
  # let s check if this is a devel version, if so we inject 'devel' in name to avoid
  # mixing devel installs with releases that will come in a few month
  if (grepl("devel", R.Version()["status"])) {
    r_version <- paste0(r_version, "-devel")
  }
}

R_USER_LIB_PATH <- paste0(R_LIB_ROOT, r_version)
dir.create(R_USER_LIB_PATH, showWarnings = FALSE, recursive = TRUE)

if (!is.element(R_USER_LIB_PATH, .libPaths())) {
  libs <- c(R_USER_LIB_PATH, .libPaths())
} else {
  libs <- .libPaths()
}

options(bitmapType = "cairo")
rm(match, r_version, R_LIB_ROOT, R_USER_LIB_PATH, USERNAME)

source("renv/activate.R")

.libPaths(c(.libPaths()[[1]], libs[[1]], libs[[length(libs)]]),
          include.site = FALSE)
rm(libs)
