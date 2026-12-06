# =============================================================================
# run_extract.R -- command-line front end.
#
#   Rscript R/run_extract.R <vcf-dir-or-file> <out.tsv> [options]
#
# Options:
#   --min-qual=N        QUAL threshold, default 30. --min-qual=none keeps all.
#   --meta=NAME:REGEX   repeatable; adds a column from the file NAME by regex.
#   --no-expand         keep "a&b" as one row instead of splitting.
#   --allow-unannotated warn instead of stopping on a VCF with no ANN=.
#   --summary=FILE      also write the consequence counts here.
#
# Example:
#   Rscript R/run_extract.R vcfs/ variants.tsv \
#       --meta=SampleID:^[^_]+ --meta=Type:'(Cellline|Patient)'
#
# Exit 0 wrote the table, 1 refused and said why.
# =============================================================================

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", a, value = TRUE)
  if (length(fa) == 1L) dirname(normalizePath(sub("^--file=", "", fa))) else getwd()
})
source(file.path(here, "extract_consequences.R"))

args <- commandArgs(trailingOnly = TRUE)
pos <- args[!startsWith(args, "--")]
opt <- args[startsWith(args, "--")]

if (length(pos) < 2L) {
  cat("usage: Rscript run_extract.R <vcf-dir-or-file> <out.tsv> [options]\n",
      "       see the header of this file for options\n", sep = "")
  quit(status = 1L, save = "no")
}
input <- pos[1]
out_file <- pos[2]

get_opt <- function(prefix, default = NULL) {
  hit <- grep(paste0("^", prefix, "="), opt, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^", prefix, "="), "", hit[length(hit)])
}

mq <- get_opt("--min-qual", "30")
min_qual <- if (identical(mq, "none")) NULL else suppressWarnings(as.numeric(mq))
if (!is.null(min_qual) && is.na(min_qual)) {
  cat("--min-qual must be a number or 'none'; got: ", mq, "\n", sep = "")
  quit(status = 1L, save = "no")
}

meta_args <- grep("^--meta=", opt, value = TRUE)
filename_metadata <- NULL
if (length(meta_args)) {
  spec <- sub("^--meta=", "", meta_args)
  # Split on the FIRST colon only: a regex may well contain colons.
  keys <- sub(":.*$", "", spec)
  vals <- sub("^[^:]*:", "", spec)
  bad <- which(!nzchar(keys) | !nzchar(vals) | keys == spec)
  if (length(bad)) {
    cat("--meta must be NAME:REGEX; could not read: ",
        paste(spec[bad], collapse = ", "), "\n", sep = "")
    quit(status = 1L, save = "no")
  }
  filename_metadata <- stats::setNames(vals, keys)
}

vcfs <- if (dir.exists(input)) {
  list.files(input, pattern = "[.]vcf([.]gz)?$", recursive = TRUE,
             full.names = TRUE)
} else {
  input
}
if (!length(vcfs)) {
  cat("no .vcf or .vcf.gz files found under: ", input, "\n", sep = "")
  quit(status = 1L, save = "no")
}
cat("found ", length(vcfs), " VCF file(s)\n", sep = "")

res <- tryCatch(
  extract_consequences(
    vcfs,
    min_qual = min_qual,
    filename_metadata = filename_metadata,
    expand_compound = !("--no-expand" %in% opt),
    require_ann = !("--allow-unannotated" %in% opt),
    verbose = TRUE
  ),
  error = function(e) e
)
if (inherits(res, "error")) {
  cat("\nREFUSED:\n", conditionMessage(res), "\n", sep = "")
  quit(status = 1L, save = "no")
}

write.table(res, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nwrote ", nrow(res), " rows to ", out_file, "\n", sep = "")

cat("\nper file:\n")
print(attr(res, "per_file"))

sm <- get_opt("--summary")
if (!is.null(sm)) {
  s <- summarise_consequences(res)
  write.table(s, sm, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\nwrote ", nrow(s), " consequence counts to ", sm, "\n", sep = "")
}
cat("\ntop consequences:\n")
print(utils::head(summarise_consequences(res), 10), row.names = FALSE)
quit(status = 0L, save = "no")
