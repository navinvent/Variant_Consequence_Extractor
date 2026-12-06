# =============================================================================
# run_tests.R
#
# Run as:  Rscript tests/run_tests.R
# Exit 0 all passed, 1 a test failed, 2 the suite could not run -- which is
# NOT a pass, because a suite that set nothing up asserts nothing.
# =============================================================================

suite_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", a, value = TRUE)
  if (length(fa) == 1L) dirname(normalizePath(sub("^--file=", "", fa))) else getwd()
})
REPO <- normalizePath(file.path(suite_dir, ".."), winslash = "/", mustWork = TRUE)
source(file.path(REPO, "R", "extract_consequences.R"))
EX_VCF <- file.path(REPO, "example", "vcfs")

results <- list()
record <- function(n, v, d = "") {
  results[[length(results) + 1L]] <<- list(name = n, verdict = v, detail = d)
}
pass <- function(n, d = "") record(n, "PASS", d)
fail <- function(n, d = "") record(n, "FAIL", d)
broke <- function(n, d = "") record(n, "BROKEN", d)

# Expect a stop() whose message matches `pattern`. Returns TRUE only if it
# both failed AND failed for the stated reason -- "it threw something" is not
# the same claim as "it refused this".
expect_refusal <- function(expr, pattern, nm) {
  got <- tryCatch({
    force(expr)
    NULL
  }, error = function(e) conditionMessage(e))
  if (is.null(got)) {
    fail(nm, "it did not refuse at all")
    return(FALSE)
  }
  if (!grepl(pattern, got)) {
    fail(nm, sprintf("refused, but not for the stated reason.\n  wanted /%s/\n  got: %s",
                     pattern, substr(got, 1, 300)))
    return(FALSE)
  }
  TRUE
}

write_vcf <- function(path, body, header = TRUE) {
  lines <- c(
    if (header) "##fileformat=VCFv4.2",
    if (header) "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    body
  )
  writeLines(lines, path)
  path
}
ANN16 <- paste0(
  "T|missense_variant|MODERATE|TP53|ENSG00000141510|transcript|",
  "ENST00000269305|protein_coding|5/11|c.524G>A|p.Arg175His|700/2579|",
  "524/1182|175/393||"
)

# --- 0. the fixtures the whole suite stands on -----------------------------
if (!dir.exists(EX_VCF) ||
    !length(list.files(EX_VCF, pattern = "[.]vcf$"))) {
  cat("BROKEN: example/vcfs holds no .vcf files; every test below is vacuous\n")
  quit(status = 2L, save = "no")
}
EX <- list.files(EX_VCF, pattern = "[.]vcf$", full.names = TRUE)
BASE <- tryCatch(
  extract_consequences(EX, min_qual = 30,
    filename_metadata = c(SampleID = "^[^_]+",
                          Type = "(Cellline|Patient|Germline)"),
    verbose = FALSE),
  error = function(e) e
)
if (inherits(BASE, "error")) {
  cat("BROKEN: the example itself does not extract:",
      conditionMessage(BASE), "\n")
  quit(status = 2L, save = "no")
}

# --- 1. shape --------------------------------------------------------------
local({
  nm <- "extracts the expected rows and columns"
  want <- c("CHROM", "POS", "REF", "ALT", "QUAL", "Allele", "Consequence",
            "Impact", "Gene_Name", "Gene_ID", "Transcript_ID", "Biotype")
  miss <- setdiff(want, names(BASE))
  if (length(miss)) {
    fail(nm, paste("missing columns:", paste(miss, collapse = ", ")))
  } else if (nrow(BASE) != 10L) {
    fail(nm, sprintf("expected 10 rows, got %d", nrow(BASE)))
  } else {
    pass(nm, sprintf("%d rows, %d columns", nrow(BASE), ncol(BASE)))
  }
})

# --- 2. THE ALLELE TRAP ----------------------------------------------------
# The reason this tool exists in its own right. At a multi-allelic site each
# annotation must carry the single allele it describes, so a later join is
# exact. Joining on CHROM/POS/REF/ALT alone is what multiplies rows.
local({
  nm <- "multi-allelic site: one row per allele, each naming its own"
  m <- BASE[BASE$CHROM == "chr3", ]
  if (nrow(m) != 3L) {
    fail(nm, sprintf("expected 3 annotation rows at chr3, got %d", nrow(m)))
  } else if (!setequal(m$Allele, c("C", "CTT", "CTTT"))) {
    fail(nm, paste("alleles were:", paste(m$Allele, collapse = ", ")))
  } else if (length(unique(m$ALT)) != 1L) {
    fail(nm, "the fixed ALT column should still carry the full list")
  } else {
    pass(nm, "3 alleles, each on its own row, ALT list preserved")
  }
})

local({
  nm <- "joining on Allele does NOT multiply rows; without it, it does"
  m <- BASE[BASE$CHROM == "chr3", ]
  # A downstream table carrying per-allele depths, as any caller would have.
  depths <- data.frame(
    CHROM = "chr3", POS = 300000L, REF = "CT", ALT = "C,CTT,CTTT",
    Allele = c("C", "CTT", "CTTT"), AD = c(10L, 5L, 2L),
    stringsAsFactors = FALSE
  )
  with_allele <- merge(m, depths,
                       by = c("CHROM", "POS", "REF", "ALT", "Allele"))
  without <- merge(m, depths[, setdiff(names(depths), "Allele")],
                   by = c("CHROM", "POS", "REF", "ALT"))
  if (nrow(with_allele) != 3L) {
    fail(nm, sprintf("join on Allele gave %d rows, expected 3",
                     nrow(with_allele)))
  } else if (nrow(without) <= 3L) {
    broke(nm, paste("the control did not inflate, so this test is not",
                    "demonstrating anything:", nrow(without), "rows"))
  } else {
    pass(nm, sprintf("with Allele: 3 rows; without: %d (the bug)",
                     nrow(without)))
  }
})

# --- 3. compound terms -----------------------------------------------------
local({
  nm <- "compound consequence a&b expands to one row per term"
  m <- BASE[BASE$CHROM == "chr2", ]
  if (nrow(m) != 2L) {
    fail(nm, sprintf("expected 2 rows, got %d", nrow(m)))
  } else if (!setequal(m$Consequence,
                       c("missense_variant", "splice_region_variant"))) {
    fail(nm, paste("terms were:", paste(m$Consequence, collapse = ", ")))
  } else if (any(grepl("&", m$Consequence, fixed = TRUE))) {
    fail(nm, "an ampersand survived into a term")
  } else {
    pass(nm, "2 atomic terms from one annotation")
  }
})

local({
  nm <- "expand_compound = FALSE keeps the compound term intact"
  r <- extract_consequences(EX, min_qual = 30, expand_compound = FALSE,
                            filename_metadata = c(SampleID = "^[^_]+"),
                            verbose = FALSE)
  m <- r[r$CHROM == "chr2", ]
  if (nrow(m) != 1L) {
    fail(nm, sprintf("expected 1 row, got %d", nrow(m)))
  } else if (!grepl("&", m$Consequence, fixed = TRUE)) {
    fail(nm, paste("the compound term was split anyway:", m$Consequence))
  } else {
    pass(nm, "one row, term intact")
  }
})

# --- 4. QUAL ---------------------------------------------------------------
local({
  nm <- "QUAL filter drops low-quality variants and is reported"
  st <- attr(BASE, "per_file")
  row <- st["S01_glioma_Patient.vcf", ]
  if (is.na(row["variants"]) || row["variants"] != 5L) {
    fail(nm, paste("expected 5 variants read, got", row["variants"]))
  } else if (row["kept"] != 4L) {
    fail(nm, paste("expected 4 kept at QUAL>=30, got", row["kept"]))
  } else if (any(BASE$QUAL < 30)) {
    fail(nm, "a sub-threshold variant survived into the output")
  } else {
    pass(nm, "5 read, 4 kept, counts reported per file")
  }
})

local({
  nm <- "min_qual = NULL keeps everything, including QUAL '.'"
  d <- tempfile(); dir.create(d)
  write_vcf(file.path(d, "S9_x_Patient.vcf"), c(
    paste0("chr1\t1\t.\tC\tT\t.\tPASS\tANN=", ANN16),
    paste0("chr1\t2\t.\tC\tT\t5.0\tPASS\tANN=", ANN16)
  ))
  r <- extract_consequences(list.files(d, full.names = TRUE), min_qual = NULL,
                            filename_metadata = NULL, verbose = FALSE)
  if (nrow(r) != 2L) {
    fail(nm, sprintf("expected 2 rows, got %d", nrow(r)))
  } else {
    pass(nm, "2 rows including the '.' QUAL")
  }
})

# --- 5. refusals -----------------------------------------------------------
local({
  nm <- "unannotated VCF is refused, not returned empty"
  d <- tempfile(); dir.create(d)
  write_vcf(file.path(d, "S8_x_Patient.vcf"),
            "chr1\t1\t.\tC\tT\t60.0\tPASS\tDP=10")
  if (expect_refusal(
    extract_consequences(list.files(d, full.names = TRUE), verbose = FALSE),
    "has not been annotated", nm)) {
    pass(nm, "refused and said to run SnpEff")
  }
})

local({
  nm <- "ANN with the wrong field count is refused, naming the count"
  d <- tempfile(); dir.create(d)
  write_vcf(file.path(d, "S7_x_Patient.vcf"),
            "chr1\t1\t.\tC\tT\t60.0\tPASS\tANN=T|missense_variant|MODERATE|TP53")
  if (expect_refusal(
    extract_consequences(list.files(d, full.names = TRUE), verbose = FALSE),
    "do not have 16", nm)) {
    pass(nm, "refused rather than reading a positional field from a short record")
  }
})

local({
  nm <- "a filename pattern matching nothing is refused"
  if (expect_refusal(
    extract_consequences(EX, min_qual = 30,
      filename_metadata = c(Cohort = "WILL_NOT_MATCH_ANYTHING"),
      verbose = FALSE),
    "matched\\s+nothing", nm)) {
    pass(nm, "refused rather than returning a column of NA")
  }
})

local({
  nm <- "a malformed data line is refused, naming the line"
  d <- tempfile(); dir.create(d)
  write_vcf(file.path(d, "S6_x_Patient.vcf"),
            c(paste0("chr1\t1\t.\tC\tT\t60.0\tPASS\tANN=", ANN16),
              "chr1\t2\t.\tC"))
  if (expect_refusal(
    extract_consequences(list.files(d, full.names = TRUE), verbose = FALSE),
    "fewer than 8 columns", nm)) {
    pass(nm, "refused and named the offending line")
  }
})

# --- 6. the ANN= key is matched exactly ------------------------------------
local({
  nm <- "CUSTOM_ANN= is not mistaken for ANN="
  d <- tempfile(); dir.create(d)
  write_vcf(file.path(d, "S5_x_Patient.vcf"),
            "chr1\t1\t.\tC\tT\t60.0\tPASS\tCUSTOM_ANN=T|junk|x")
  if (expect_refusal(
    extract_consequences(list.files(d, full.names = TRUE), verbose = FALSE),
    "has not been annotated", nm)) {
    pass(nm, "a key merely ending in ANN was not read as SnpEff's")
  }
})

local({
  nm <- "ANN= is found when it is not the first INFO key"
  d <- tempfile(); dir.create(d)
  write_vcf(file.path(d, "S4_x_Patient.vcf"),
            paste0("chr1\t1\t.\tC\tT\t60.0\tPASS\tDP=10;AF=0.5;ANN=", ANN16,
                   ";SOMETHING=else"))
  r <- extract_consequences(list.files(d, full.names = TRUE),
                            filename_metadata = NULL, verbose = FALSE)
  if (nrow(r) != 1L) {
    fail(nm, sprintf("expected 1 row, got %d", nrow(r)))
  } else if (r$Gene_Name[1] != "TP53") {
    fail(nm, paste("parsed the wrong gene:", r$Gene_Name[1]))
  } else if (!is.na(r$Impact[1]) && r$Impact[1] != "MODERATE") {
    fail(nm, paste("parsed the wrong impact:", r$Impact[1]))
  } else {
    pass(nm, "parsed correctly from the middle of INFO")
  }
})

# --- 7. empty trailing subfields -------------------------------------------
# strsplit drops trailing empty fields. An intron_variant with no HGVS.p is a
# full 16-field record whose last fields are empty, and must not be refused.
local({
  nm <- "trailing empty ANN subfields are kept, not treated as missing fields"
  m <- BASE[BASE$CHROM == "chr4", ]
  if (nrow(m) != 1L) {
    fail(nm, sprintf("expected 1 row at chr4, got %d", nrow(m)))
  } else if (m$Consequence[1] != "intron_variant") {
    fail(nm, paste("wrong consequence:", m$Consequence[1]))
  } else if (!identical(m$HGVS_p[1], "")) {
    fail(nm, paste("expected an empty HGVS_p, got:", m$HGVS_p[1]))
  } else {
    pass(nm, "16 fields counted by separators, not by strsplit length")
  }
})

# --- 8. gzip ---------------------------------------------------------------
local({
  nm <- "a gzipped VCF reads the same as a plain one"
  d <- tempfile(); dir.create(d)
  p <- write_vcf(file.path(d, "S3_x_Patient.vcf"),
                 paste0("chr1\t1\t.\tC\tT\t60.0\tPASS\tANN=", ANN16))
  gz <- file.path(d, "S3_x_Patient.vcf.gz")
  con_in <- file(p, "rb"); raw <- readBin(con_in, "raw", file.size(p)); close(con_in)
  con_out <- gzfile(gz, "wb"); writeBin(raw, con_out); close(con_out)
  file.remove(p)
  r <- extract_consequences(gz, filename_metadata = NULL, verbose = FALSE)
  if (nrow(r) != 1L) {
    fail(nm, sprintf("expected 1 row from the .gz, got %d", nrow(r)))
  } else if (r$Gene_Name[1] != "TP53") {
    fail(nm, paste("wrong gene from the .gz:", r$Gene_Name[1]))
  } else {
    pass(nm, "gzfile() path works")
  }
})

# --- 9. summary ------------------------------------------------------------
local({
  nm <- "summarise_consequences counts and orders by frequency"
  s <- summarise_consequences(BASE)
  if (sum(s$n) != nrow(BASE)) {
    fail(nm, sprintf("counts sum to %d, table has %d rows",
                     sum(s$n), nrow(BASE)))
  } else if (is.unsorted(rev(s$n))) {
    fail(nm, "not ordered by descending count")
  } else if (s$Consequence[1] != "missense_variant") {
    fail(nm, paste("commonest term was", s$Consequence[1]))
  } else {
    pass(nm, sprintf("%d terms, counts sum to the row count", nrow(s)))
  }
})

# --- report ----------------------------------------------------------------
cat("\n", strrep("=", 70), "\n", sep = "")
np <- nf <- nb <- 0L
for (r in results) {
  cat(sprintf("  %-7s %s\n", r$verdict, r$name))
  if (nzchar(r$detail)) cat(sprintf("          %s\n",
                                    gsub("\n", "\n          ", r$detail)))
  if (r$verdict == "PASS") np <- np + 1L
  if (r$verdict == "FAIL") nf <- nf + 1L
  if (r$verdict == "BROKEN") nb <- nb + 1L
}
cat(strrep("=", 70), "\n", sep = "")
cat(sprintf("  %d passed, %d failed, %d broken, %d total\n",
            np, nf, nb, length(results)))

EXPECTED <- 16L
if (length(results) != EXPECTED) {
  cat(sprintf("\nBROKEN: expected %d tests, ran %d. The suite did not run in\n",
              EXPECTED, length(results)),
      "full, so its verdict means nothing.\n", sep = "")
  quit(status = 2L, save = "no")
}
if (nb > 0L) {
  cat("\nBROKEN: a test could not be set up. This is not a pass.\n")
  quit(status = 2L, save = "no")
}
if (nf > 0L) { cat("\nFAILED\n"); quit(status = 1L, save = "no") }
cat("\nAll", np, "tests passed.\n")
quit(status = 0L, save = "no")
