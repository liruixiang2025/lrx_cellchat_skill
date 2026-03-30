args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript install_r_packages.R <r_packages.txt> <r_libs_user> <cran_mirror> [cellchat_repo]")
}

r_pkgs_file <- args[[1]]
r_libs_user <- args[[2]]
cran_mirror <- args[[3]]
cellchat_repo <- if (length(args) >= 4) args[[4]] else "jinworks/CellChat"

dir.create(r_libs_user, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(r_libs_user, .libPaths()))
options(repos = c(CRAN = cran_mirror))

read_pkg_list <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- trimws(lines)
  lines <- lines[nchar(lines) > 0]
  lines <- lines[!grepl("^#", lines)]
  unique(lines)
}

is_installed <- function(pkg) {
  suppressWarnings(requireNamespace(pkg, quietly = TRUE))
}

pkg_version_at_least <- function(pkg, min_version) {
  if (!is_installed(pkg)) return(FALSE)
  tryCatch({
    packageVersion(pkg) >= as.package_version(min_version)
  }, error = function(e) FALSE)
}

install_cran_if_missing <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, is_installed, logical(1))]
  if (length(missing) > 0) {
    message("[INFO] Installing CRAN packages: ", paste(missing, collapse = ", "))
    install.packages(missing, dependencies = NA)
  }
}

install_bioc_if_missing <- function(pkgs) {
  if (!is_installed("BiocManager")) {
    install.packages("BiocManager")
  }
  missing <- pkgs[!vapply(pkgs, is_installed, logical(1))]
  if (length(missing) > 0) {
    message("[INFO] Installing Bioconductor packages: ", paste(missing, collapse = ", "))
    BiocManager::install(missing, ask = FALSE, update = FALSE)
  }
}

ensure_cellchat <- function(primary_repo) {
  if (is_installed("CellChat")) {
    message("[INFO] CellChat already installed")
    return(invisible(TRUE))
  }
  if (!is_installed("remotes")) {
    install.packages("remotes")
  }

  # Frequent CellChat deps not always pulled cleanly in minimal envs.
  cran_core <- c("NMF", "ggalluvial", "igraph", "future", "future.apply", "pbapply", "dplyr", "stringr", "ggplot2", "svglite")
  install_cran_if_missing(cran_core)
  bioc_core <- c("BiocGenerics", "Biobase", "ComplexHeatmap", "BiocNeighbors")
  install_bioc_if_missing(bioc_core)

  repos_to_try <- unique(c(primary_repo, "jinworks/CellChat", "sqjin/CellChat"))
  for (repo in repos_to_try) {
    message("[INFO] Trying CellChat install from GitHub: ", repo)
    ok <- tryCatch({
      remotes::install_github(
        repo,
        upgrade = "never",
        dependencies = c("Depends", "Imports", "LinkingTo")
      )
      TRUE
    }, error = function(e) {
      message("[WARN] Install failed for ", repo, ": ", conditionMessage(e))
      FALSE
    })
    if (ok && is_installed("CellChat")) {
      message("[OK] CellChat installed from ", repo)
      return(invisible(TRUE))
    }
  }
  if (is_installed("CellChat")) {
    message("[OK] CellChat is already installed after fallback attempts")
    return(invisible(TRUE))
  }
  stop("Failed to install CellChat from supported repos")
}

if (!file.exists(r_pkgs_file)) {
  stop("r_packages file not found: ", r_pkgs_file)
}

all_pkgs <- read_pkg_list(r_pkgs_file)

# Install non-CellChat packages first.
base_pkgs <- setdiff(all_pkgs, "CellChat")
install_cran_if_missing(base_pkgs)

# CellChat requires newer NMF than some conda builds provide.
if (!pkg_version_at_least("NMF", "0.23.0")) {
  message("[INFO] Upgrading NMF to >= 0.23.0")
  install.packages("NMF", dependencies = NA)
}

# Some packages are bioc-first in many setups.
install_bioc_if_missing(c("ComplexHeatmap", "BiocNeighbors"))

if ("CellChat" %in% all_pkgs) {
  ensure_cellchat(cellchat_repo)
}

# Final verification
missing_after <- all_pkgs[!vapply(all_pkgs, is_installed, logical(1))]
if (length(missing_after) > 0) {
  stop("Missing R packages after install: ", paste(missing_after, collapse = ", "))
}

cat("[OK] R package setup complete\n")
