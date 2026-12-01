#!/usr/bin/env Rscript
# BISTRO -- pinned R environment installer
#
# envs/install_R_packages.R installs the direct dependencies and lets CRAN and Bioconductor
# resolve everything else at whatever is current. This file installs the versions of the
# environment the manuscript results were computed in.
#
# Source of truth: envs/R_packages_installed.csv, the 345 packages R loaded in that
# environment (R 4.4.2, Bioconductor 3.20). 371 installations were present there: 26
# packages sit both in the library of the R installation and in the user library, and the
# manifest keeps the copy R loads. The column `source` says where a package comes from
# and decides how it is installed:
#
#   base          ships with R, so installing R 4.4.2 is its pin; never installed here.
#   CRAN          installed at the version of the manifest, current or archived.
#   Bioconductor  pinned through the Bioconductor release, which serves one version per
#                 package. `bioc_release` names the release whose repository carries the
#                 version of the manifest. A package recorded at another release than
#                 BIOC_VERSION (GO.db, an annotation package of release 3.18) is taken
#                 from the repositories of that release.
#   GitHub        installed from the repository `github_repo` at the commit
#                 `github_commit` (InSituType, scGSVA, peakRAM). The commit is the pin;
#                 `version` is the string the DESCRIPTION file of the package gives.
#
# Usage:  Rscript envs/install_R_packages_pinned.R [--check]
#         --check reports what is missing, at another version or at another commit, and
#         installs nothing.
#
# Both modes exit with status 0 when the library matches the manifest and 1 otherwise.

BIOC_VERSION <- "3.20"
CRAN_REPO <- "https://cloud.r-project.org"

args <- commandArgs(trailingOnly = TRUE)
check_only <- "--check" %in% args

here <- tryCatch(dirname(normalizePath(sub("^--file=", "",
         grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), error = function(e) "envs")
man_path <- file.path(here, "R_packages_installed.csv")
if (!file.exists(man_path)) stop("manifest not found: ", man_path)
man <- read.csv(man_path, colClasses = "character")
need_cols <- c("package", "version", "source", "bioc_release", "github_repo", "github_commit")
if (!all(need_cols %in% names(man))) {
  stop("manifest lacks the column(s): ", paste(setdiff(need_cols, names(man)), collapse = ", "))
}

# Version and recorded commit of every installed package. A package present in several
# libraries is taken from the first one on .libPaths(), the copy R loads. remotes writes
# the commit of a GitHub install into the DESCRIPTION file as RemoteSha.
installed_state <- function() {
  ip <- as.data.frame(installed.packages(fields = "RemoteSha", noCache = TRUE),
                      stringsAsFactors = FALSE)
  ip$lib_rank <- match(ip$LibPath, .libPaths())
  ip <- ip[order(ip$Package, ip$lib_rank), ]
  ip[!duplicated(ip$Package), c("Package", "Version", "RemoteSha")]
}

short_commit <- function(x) ifelse(is.na(x) | x == "", "no commit", substr(x, 1, 7))

# One row per package of the manifest: wanted and installed version (with the commit for
# the GitHub packages) and the state ok, MISSING, VERSION MISMATCH or COMMIT MISMATCH.
compare <- function(man) {
  ip <- installed_state()
  i <- match(man$package, ip$Package)
  got <- ip$Version[i]
  got_commit <- ip$RemoteSha[i]
  github <- man$source == "GitHub"
  state <- ifelse(is.na(got), "MISSING",
           ifelse(got != man$version, "VERSION MISMATCH", "ok"))
  state[github & state == "ok" &
        (is.na(got_commit) | got_commit != man$github_commit)] <- "COMMIT MISMATCH"
  data.frame(
    package = man$package,
    source  = man$source,
    want    = ifelse(github, sprintf("%s (%s)", man$version, short_commit(man$github_commit)),
                     man$version),
    got     = ifelse(github & !is.na(got), sprintf("%s (%s)", got, short_commit(got_commit)),
                     got),
    state   = state,
    stringsAsFactors = FALSE)
}

# Prints the counts per state and the first 40 packages that are not ok; returns the
# positions of all packages that are not ok.
report <- function(status) {
  print(table(status$state))
  bad <- which(status$state != "ok")
  if (length(bad)) {
    print(status[head(bad, 40), ], row.names = FALSE)
    if (length(bad) > 40) cat(sprintf("... and %d more\n", length(bad) - 40))
  }
  bad
}

cat(sprintf("Bioconductor release pinned to %s\n", BIOC_VERSION))
cat(sprintf("manifest: %d packages\n", nrow(man)))
bad <- report(compare(man))

if (check_only) {
  quit(status = if (length(bad)) 1 else 0)
}
if (!length(bad)) { cat("environment already matches the manifest\n"); quit(status = 0) }

options(repos = c(CRAN = CRAN_REPO))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(version = BIOC_VERSION, ask = FALSE, update = FALSE)
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")

# Where the dependencies of an install are looked up: CRAN first, then the repositories
# of the pinned Bioconductor release (software, annotation, experiment, workflows).
repos_pinned <- BiocManager::repositories()
repos_pinned <- c(repos_pinned[names(repos_pinned) == "CRAN"],
                  repos_pinned[names(repos_pinned) != "CRAN"])

# Repositories of another Bioconductor release, for a package the manifest records there.
bioc_repos_of <- function(release) {
  sprintf("https://bioconductor.org/packages/%s/%s", release,
          c("bioc", "data/annotation", "data/experiment"))
}

install_one <- function(row) {
  p <- row$package; v <- row$version
  if (row$source == "base") {
    message(sprintf("[base] %s %s ships with R %s; this is R %s", p, v, v, getRversion()))
  } else if (row$source == "CRAN") {
    message(sprintf("[cran] %s -> %s", p, v))
    remotes::install_version(p, version = v, repos = repos_pinned, upgrade = "never")
  } else if (row$source == "Bioconductor" && row$bioc_release == BIOC_VERSION) {
    message(sprintf("[bioc %s] %s -> %s", BIOC_VERSION, p, v))
    BiocManager::install(p, ask = FALSE, update = FALSE, force = TRUE)
  } else if (row$source == "Bioconductor") {
    message(sprintf("[bioc %s] %s -> %s", row$bioc_release, p, v))
    remotes::install_version(p, version = v, repos = bioc_repos_of(row$bioc_release),
                             dependencies = FALSE, upgrade = "never")
  } else if (row$source == "GitHub") {
    spec <- sprintf("%s@%s", row$github_repo, row$github_commit)
    message(sprintf("[github] %s -> %s", p, spec))
    remotes::install_github(spec, upgrade = "never", repos = repos_pinned)
  } else {
    stop(sprintf("unknown source '%s'", row$source))
  }
}

# Order of installation: CRAN, the pinned Bioconductor release, other Bioconductor
# releases, GitHub. A later group builds against the pinned versions of the earlier ones.
# BiocManager and remotes do the installing, so their own pins come last.
todo <- man[bad, ]
group <- ifelse(todo$source == "base", 0L,
         ifelse(todo$source == "CRAN", 1L,
         ifelse(todo$source == "Bioconductor" & todo$bioc_release == BIOC_VERSION, 2L,
         ifelse(todo$source == "Bioconductor", 3L, 4L))))
group[todo$package %in% c("BiocManager", "remotes")] <- 5L
todo <- todo[order(group), ]

for (i in seq_len(nrow(todo))) {
  tryCatch(install_one(todo[i, ]),
           error = function(e) message(sprintf("  not installed: %s: %s",
                                               todo$package[i], conditionMessage(e))))
}

cat("\nAfter installation:\n")
bad <- report(compare(man))
if (!length(bad)) cat("environment matches the manifest\n")
quit(status = if (length(bad)) 1 else 0)
