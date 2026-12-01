#' The BRIER public resource: LD panels and worked examples
#'
#' Lists the files of the BRIER public resource (the public LD reference panels
#' and the data of the worked examples), which is shared on Dropbox. The list is
#' shipped with the package, so a script, or an agent, can name the right file
#' without guessing a link.
#'
#' The LD panels are block LD from 1000 Genomes and UK Biobank (the PRS-CSx
#' panels) on HapMap3 SNPs, one archive per ancestry and panel. Each archive holds
#' \code{LD_chr1.rds} to \code{LD_chr22.rds} (sparse matrices, rows and columns
#' named by rsID) and \code{snpinfo_<ancestry>.tsv}, which carries both hg19 and
#' hg38 positions, so one panel serves both genome builds.
#'
#' @param kind Optional: \code{"ld_panel"} or \code{"example"}.
#' @param ancestry Optional: \code{"AFR"}, \code{"EAS"} or \code{"EUR"}.
#'
#' @return A data.frame with one row per resource: \code{resource} (its name),
#'   \code{kind}, \code{ancestry}, \code{panel}, \code{path} (inside the shared
#'   folder), \code{bytes}, \code{md5}, \code{url} (a direct download link, or
#'   \code{NA} when only the shared folder link exists) and \code{description}.
#'   The shared folder link is in the attribute \code{"folder"}.
#'
#' @seealso \code{\link{downloadPublicResource}}, \code{\link{convertLDref}},
#'   \code{\link{getLDB}}
#'
#' @examples
#' res <- publicResources(kind = "ld_panel", ancestry = "AFR")
#' res[, c("resource", "panel", "bytes")]
#' attr(res, "folder")
#'
#' @export
publicResources <- function(kind = NULL, ancestry = NULL) {
  f <- system.file("extdata", "public_resources.tsv", package = "BRIER")
  if (!nzchar(f)) { stop("The list of public resources is missing from the installation.", call. = FALSE) }
  res <- utils::read.delim(f, stringsAsFactors = FALSE, na.strings = c("NA", ""))
  if (!is.null(kind)) {
    kind <- match.arg(kind, c("ld_panel", "example"))
    res <- res[res$kind == kind, , drop = FALSE]
  }
  if (!is.null(ancestry)) {
    ancestry <- match.arg(toupper(ancestry), c("AFR", "EAS", "EUR"))
    res <- res[!is.na(res$ancestry) & res$ancestry == ancestry, , drop = FALSE]
  }
  rownames(res) <- NULL
  attr(res, "folder") <- .public_resource_folder()
  res
}

## The shared folder of the BRIER public resource (Dropbox)
.public_resource_folder <- function() {
  "https://www.dropbox.com/scl/fo/ite9396qhib2dlg68jl65/AAkfLkq1qT-PGeyexfk2LVw?rlkey=m3nurmzmefi5sjjlfstsboqld&dl=0"
}

#' Download a file of the BRIER public resource
#'
#' Downloads one resource listed by \code{\link{publicResources}} and checks its
#' md5 checksum. A resource without a direct link (\code{url} is \code{NA}) is
#' not downloaded: the function stops and names the file and the shared folder
#' to download it from by hand.
#'
#' @param resource The resource name, as in the \code{resource} column of
#'   \code{\link{publicResources}} (for example \code{"LD_AFR_1000G"}).
#' @param destdir The folder to save into. Created if needed.
#' @param overwrite Logical: replace an existing file. Default \code{FALSE}, in
#'   which case an existing file with the right checksum is reused.
#'
#' @return The path of the downloaded (or reused) file, invisibly.
#'
#' @seealso \code{\link{publicResources}}
#'
#' @examples
#' \dontrun{
#' path <- downloadPublicResource("LD_AFR_1000G", destdir = "ld")
#' untar(path, exdir = "ld")
#' }
#'
#' @export
downloadPublicResource <- function(resource, destdir = ".", overwrite = FALSE) {
  res <- publicResources()
  row <- res[res$resource == resource, , drop = FALSE]
  if (nrow(row) != 1L) {
    stop("Unknown resource \"", resource, "\". Known resources: ",
         paste(res$resource, collapse = ", "), ".", call. = FALSE)
  }
  if (is.na(row$url)) {
    stop("No direct download link is recorded for \"", resource, "\". Download `", row$path,
         "` from the BRIER public resource folder: ", attr(res, "folder"), call. = FALSE)
  }
  dir.create(destdir, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(destdir, basename(row$path))
  md5_ok <- function(p) {
    is.na(row$md5) || identical(unname(as.character(tools::md5sum(p))), row$md5)
  }
  if (file.exists(dest) && !overwrite && md5_ok(dest)) {
    message("Reusing ", dest, " (checksum matches).")
    return(invisible(dest))
  }
  old <- options(timeout = max(3600, getOption("timeout")))
  on.exit(options(old), add = TRUE)
  utils::download.file(row$url, dest, mode = "wb", quiet = FALSE)
  if (!md5_ok(dest)) {
    stop("The md5 checksum of ", dest, " does not match the recorded one; the download is incomplete ",
         "or the file has changed.", call. = FALSE)
  }
  invisible(dest)
}
