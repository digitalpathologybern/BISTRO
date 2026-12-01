#!/usr/bin/env Rscript
# ============================================================================
# BISTRO -- R dependency installer
# ----------------------------------------------------------------------------
# Installs the R packages the pipeline needs. Only DIRECT dependencies are
# listed here; CRAN and Bioconductor resolve the transitive ones at their
# current versions. InSituType comes from GitHub and is installed at the commit
# the manuscript results were computed with.
#
# The 345 packages R loaded in the environment that produced the manuscript
# results are listed in R_packages_installed.csv with version, source and, for
# the GitHub packages, commit; install_R_packages_pinned.R installs from that
# list. R_packages.csv records all 371 installations of that environment (26
# packages are present in two libraries) and is a provenance record, not an
# install list.
#
# Usage:
#     Rscript envs/install_R_packages.R            # install what is missing
#     Rscript envs/install_R_packages.R --check    # report only, install nothing
#     Rscript envs/install_R_packages.R --optional # also install optional extras
#
# A GitHub package that is installed at another commit than the pinned one
# counts as missing: --check reports it and the install replaces it.
#
# Requires R >= 4.4 and a working compiler toolchain; several Bioconductor
# packages build from source.
# ============================================================================

args <- commandArgs(trailingOnly = TRUE)
check_only <- "--check" %in% args
with_optional <- "--optional" %in% args

# ---- Dependency sets -------------------------------------------------------
# The packages attached with library() by the scripts that run_BISTRO.nf
# invokes, four of their own dependencies listed by name (sctransform,
# RColorBrewer, limma, scuttle) and reshape2 for the GSVA (gene set variation
# analysis) step. Version numbers are the ones used for the manuscript.

cran_pkgs <- c(
    "data.table",   # 1.18.2.1
    "dplyr",        # 1.2.1
    "future",       # 1.70.0
    "ggplot2",      # 4.0.3
    "Matrix",       # 1.7-5
    "msigdbr",      # 26.1.0
    "Seurat",       # 5.5.0
    "sctransform",  # 0.4.3
    "tibble",       # 3.3.1
    "tidyr",        # 1.3.2
    "XML",          # 3.99-0.23
    "xml2",         # 1.5.2
    "RColorBrewer", # 1.1-3
    "reshape2"      # 1.4.5
)

bioc_pkgs <- c(
    "BiocParallel",         # 1.40.2
    "DESeq2",               # 1.46.0
    "edgeR",                # 4.4.2
    "limma",                # 3.62.2
    "GOfuncR",              # 1.26.0
    "scran",                # 1.34.0
    "scuttle",              # 1.16.0
    "SingleCellExperiment", # 1.28.1
    "SingleR",              # 2.8.0
    "SpatialExperiment",    # 1.16.0
    "SpaNorm"               # 1.0.0
)

# Not on CRAN or Bioconductor: installed from GitHub, each at the commit of the
# manuscript environment, written as "owner/repository@commit". The same
# commits are recorded in R_packages_installed.csv.
#
# InSituType is required for the annotation step (skip_annotation = false, the
# default). Its DESCRIPTION file gives the version 2.0.
github_pkgs <- c(
    InSituType = "Nanostring-Biostats/InSituType@f3ef0dd0814318d74675e6a613fad3ef7f1e23a1"
)

# Only needed for the GSVA (gene set variation analysis) step, whose call is
# commented out in run_BISTRO.nf. Version 0.0.27.
github_optional <- c(
    scGSVA = "guokai8/scGSVA@82959f4a0c693e5689b5db9bb34cc05d77fb66da"
)

# Besides the script of the GSVA step (bin/plotters/gsva_plot.R), five R
# scripts in bin/ are NOT invoked by the pipeline. Three of them
# (reduce_dimensions.R, do_clustering_banksy.R, do_clustering_lou_lei.R)
# additionally need Banksy, clustree, scatterpie, SeuratWrappers and
# SpatialPCA. These packages are deliberately not installed here, and
# R_packages_installed.csv does not list them, so install_R_packages_pinned.R
# does not install them either. bin/plotters/dims_plot.R needs Seurat and
# ggplot2 only.
#
# bin/normalization/scran_norm_unoptimized.R, the fifth, needs peakRAM, a
# GitHub package. It is not installed here: R_packages_installed.csv records
# its commit and install_R_packages_pinned.R installs it.


# ---- Helpers ---------------------------------------------------------------

# "Installed" and "loadable" are different questions, and conflating them sends
# people down the wrong path. Several packages of the dependency tree link
# against system libraries (igraph needs libglpk, magick needs libMagick++,
# curl needs libcurl, openssl needs libssl), and when one of those is absent
# the R package is present on disk but its namespace will not load. Reporting
# that as "missing" would prompt a reinstall that does not help.

is_installed <- function(p) length(find.package(p, quiet = TRUE)) > 0
is_loadable  <- function(p) requireNamespace(p, quietly = TRUE)

load_error <- function(p) {
    msg <- tryCatch({ loadNamespace(p); NULL },
                    error = function(e) conditionMessage(e))
    if (is.null(msg)) return(NA_character_)
    gsub("\\s+", " ", substr(msg, 1, 160))
}

# Commit a GitHub package is pinned to (the part after "@" of its entry) and
# commit of the installed copy, which remotes records in the DESCRIPTION file
# as RemoteSha. NA when the package is absent or was installed another way.
pinned_commit <- function(spec) sub("^.*@", "", spec)

installed_commit <- function(p) {
    if (!is_installed(p)) return(NA_character_)
    sha <- utils::packageDescription(p, fields = "RemoteSha")
    if (is.null(sha) || is.na(sha)) NA_character_ else as.character(sha)
}

at_pinned_commit <- function(p, spec) {
    identical(installed_commit(p), pinned_commit(spec))
}

# Returns only the genuinely absent packages; unloadable ones are reported
# separately because installing them again would not help. `pins` is given for
# the GitHub sets: a package installed at another commit than its pin is
# reported with both commits and returned as missing.
report <- function(pkgs, label, pins = NULL) {
    cat(sprintf("\n%s\n", label))
    missing <- character(0)
    broken <- character(0)
    for (p in pkgs) {
        if (!is_installed(p)) {
            cat(sprintf("  [ ] %-22s not installed\n", p))
            missing <- c(missing, p)
        } else if (!is.null(pins) && !at_pinned_commit(p, pins[[p]])) {
            got <- installed_commit(p)
            cat(sprintf("  [ ] %-22s %s  at %s, pinned to commit %s\n",
                        p, as.character(utils::packageVersion(p)),
                        if (is.na(got)) "an unrecorded commit"
                        else paste("commit", substr(got, 1, 7)),
                        substr(pinned_commit(pins[[p]]), 1, 7)))
            missing <- c(missing, p)
        } else if (!is_loadable(p)) {
            cat(sprintf("  [!] %-22s %s  INSTALLED BUT WILL NOT LOAD\n",
                        p, as.character(utils::packageVersion(p))))
            cat(sprintf("      %s\n", load_error(p)))
            broken <- c(broken, p)
        } else if (!is.null(pins)) {
            cat(sprintf("  [x] %-22s %s  commit %s\n", p,
                        as.character(utils::packageVersion(p)),
                        substr(pinned_commit(pins[[p]]), 1, 7)))
        } else {
            cat(sprintf("  [x] %-22s %s\n", p,
                        as.character(utils::packageVersion(p))))
        }
    }
    list(missing = missing, broken = broken)
}


# ---- Check mode ------------------------------------------------------------

if (check_only) {
    cat("BISTRO R dependency check\n")
    cat(sprintf("R version: %s\n", getRversion()))

    r1 <- report(cran_pkgs, "CRAN")
    r2 <- report(bioc_pkgs, "Bioconductor")
    r3 <- report(names(github_pkgs), "GitHub (required)", pins = github_pkgs)
    invisible(report(names(github_optional), "GitHub (optional, GSVA only)",
                     pins = github_optional))

    missing_required <- c(r1$missing, r2$missing, r3$missing)
    broken_required <- c(r1$broken, r2$broken, r3$broken)

    cat("\n", strrep("=", 60), "\n", sep = "")
    if (length(missing_required) == 0 && length(broken_required) == 0) {
        cat("All required packages are installed and loadable.\n")
        quit(status = 0)
    }
    if (length(missing_required)) {
        cat(sprintf("NOT INSTALLED, OR AT ANOTHER COMMIT (%d): %s\n",
                    length(missing_required),
                    paste(missing_required, collapse = ", ")))
        cat("  Run this script without --check to install them.\n")
    }
    if (length(broken_required)) {
        cat(sprintf("INSTALLED BUT NOT LOADABLE (%d): %s\n",
                    length(broken_required),
                    paste(broken_required, collapse = ", ")))
        cat("  These are a SYSTEM LIBRARY problem, not an R one -- reinstalling\n")
        cat("  the R package will not fix it. See the load errors above and the\n")
        cat("  system library table in docs/installation.md (System libraries).\n")
        cat("  On a cluster with environment modules the usual cause is simply not\n")
        cat("  having loaded the matching modules (GLPK, ImageMagick, libxml2,\n")
        cat("  libcurl, OpenSSL, ICU).\n")
    }
    quit(status = 1)
}


# ---- Install ---------------------------------------------------------------

cat("BISTRO R dependency installation\n")
cat(sprintf("R version: %s\n", getRversion()))
cat(sprintf("Library:   %s\n\n", .libPaths()[1]))

if (getRversion() < "4.4") {
    warning("BISTRO was developed and tested on R 4.4.2. ",
            "Older versions are untested and Bioconductor 3.20 requires R 4.4.")
}

if (!is_installed("BiocManager")) {
    cat("Installing BiocManager...\n")
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
if (!is_installed("remotes")) {
    cat("Installing remotes...\n")
    install.packages("remotes", repos = "https://cloud.r-project.org")
}

# BiocManager::install() handles CRAN and Bioconductor packages alike and keeps
# them consistent with the installed Bioconductor release.
to_install <- c(cran_pkgs, bioc_pkgs)
missing <- to_install[!vapply(to_install, is_installed, logical(1))]

if (length(missing)) {
    cat(sprintf("\nInstalling %d CRAN/Bioconductor package(s):\n  %s\n\n",
                length(missing), paste(missing, collapse = ", ")))
    BiocManager::install(missing, ask = FALSE, update = FALSE)
} else {
    cat("\nAll CRAN/Bioconductor packages already present.\n")
}

# Installs each GitHub package at its pinned commit. Dependencies that are
# still absent are looked up on CRAN and in the installed Bioconductor release.
install_gh <- function(pkgs) {
    for (nm in names(pkgs)) {
        if (at_pinned_commit(nm, pkgs[[nm]])) {
            cat(sprintf("  %s already installed at commit %s\n", nm,
                        substr(pinned_commit(pkgs[[nm]]), 1, 7)))
            next
        }
        cat(sprintf("  installing %s from %s ...\n", nm, pkgs[[nm]]))
        tryCatch(
            remotes::install_github(pkgs[[nm]], upgrade = "never",
                                    repos = BiocManager::repositories()),
            error = function(e)
                message(sprintf("  FAILED to install %s: %s", nm, conditionMessage(e)))
        )
    }
}

cat("\nGitHub packages (required):\n")
install_gh(github_pkgs)

if (with_optional) {
    cat("\nGitHub packages (optional):\n")
    install_gh(github_optional)
} else {
    cat("\nSkipping optional packages (scGSVA). Pass --optional to include them.\n")
}

# ---- Summary ---------------------------------------------------------------

required <- c(cran_pkgs, bioc_pkgs)
still_missing <- c(
    required[!vapply(required, is_installed, logical(1))],
    names(github_pkgs)[!mapply(at_pinned_commit, names(github_pkgs), github_pkgs)]
)

cat("\n", strrep("=", 60), "\n", sep = "")
if (length(still_missing) == 0) {
    cat("All required R packages are installed.\n")
    cat("Verify at any time with:\n")
    cat("    Rscript envs/install_R_packages.R --check\n")
    quit(status = 0)
}

cat(sprintf("%d package(s) still missing or at another commit: %s\n",
            length(still_missing), paste(still_missing, collapse = ", ")))
cat("Check the build log above for compilation errors; several packages need\n")
cat("system libraries (GLPK, ImageMagick, libxml2, libcurl, OpenSSL, ICU).\n")
quit(status = 1)
