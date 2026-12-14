# Software and package installation

options(repos = c(CRAN = "https://cloud.r-project.org"))

packages <- c(
  "rMVP",
  "data.table",
  "ggplot2",
  "dplyr",
  "bigmemory"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

for (pkg in packages) {
  stopifnot(requireNamespace(pkg, quietly = TRUE))
  cat(pkg, ":", as.character(packageVersion(pkg)), "\n")
}

dir.create("results", showWarnings = FALSE)

writeLines(
  capture.output(sessionInfo()),
  "results/sessionInfo.txt"
)
