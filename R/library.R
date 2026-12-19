local({
  r_minor <- paste(R.version$major, strsplit(R.version$minor, '.', fixed = TRUE)[[1L]][1L], sep = '.')
  lib <- file.path('renv', 'library', R.version$platform, r_minor)
  if (dir.exists(lib)) {
    lib <- normalizePath(lib, winslash = '/')
    Sys.setenv(R_LIBS_USER = lib)
    .libPaths(c(lib, .Library), include.site = FALSE)
  }
  options(repos = c(CRAN = Sys.getenv('TTE_CRAN', 'https://cloud.r-project.org')))
})
