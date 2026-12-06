# =============================================================================
# extract_consequences.R
#
# SnpEff-annotated VCFs in, one long variant table out: one row per
# variant x annotation x consequence term, with the annotation's own ALLELE
# kept so a multi-allelic site stays joinable.
#
# Base R only. No vcfR, no tidyverse, nothing to install -- the eight fixed
# VCF columns are a tab-separated table once the ## header lines are dropped,
# and that is all this needs.
#
# WHAT IT REFUSES
#   - a VCF with no ANN= in any INFO field. Unannotated input otherwise
#     yields zero rows, which reads downstream as "no variants" rather than
#     "you did not run SnpEff". Those are different facts.
#   - an ANN entry whose pipe-field count is not the SnpEff 16. Silently
#     reading field 7 of a 10-field record gives you a plausible wrong
#     transcript id.
#   - a filename metadata pattern that matches nothing, for every file.
#     A pattern that matches nothing yields a column of NA, and an NA
#     sample id groups every sample together.
#
# THE ALLELE TRAP
#   At a multi-allelic site the fixed ALT column is "A,AT,ATT" while each
#   ANN entry names the single allele it describes. Expanding annotations
#   without keeping that allele, and later joining back on CHROM/POS/REF/ALT,
#   multiplies rows by the number of alternates -- in the project this came
#   from, a join like that inflated a table by four orders of magnitude.
#   The Allele column here is what makes the join exact. Keep it.
# =============================================================================

# SnpEff ANN subfield order, as documented in the SnpEff output spec. The
# names are positional: the whole point of asserting the count is that
# position 7 means Feature_ID only when there are 16 of them.
ANN_FIELDS <- c(
  "Allele", "Consequence", "Impact", "Gene_Name", "Gene_ID",
  "Feature_Type", "Transcript_ID", "Biotype", "Rank", "HGVS_c", "HGVS_p",
  "cDNA_pos", "CDS_pos", "AA_pos", "Distance", "Errors"
)

# --- reading ---------------------------------------------------------------

#' Read the fixed columns of a VCF.
#'
#' Returns a data.frame with CHROM POS ID REF ALT QUAL FILTER INFO as
#' character, or NULL with a reason attribute if there are no data lines.
read_vcf_fixed <- function(path) {
  con <- if (grepl("[.]gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)

  body <- lines[!startsWith(lines, "#")]
  if (!length(body)) {
    return(structure(NULL, reason = "no data lines"))
  }
  parts <- strsplit(body, "\t", fixed = TRUE)
  # A VCF data line has at least the 8 fixed columns. Anything shorter is
  # malformed; say which line rather than silently recycling.
  short <- which(lengths(parts) < 8L)
  if (length(short)) {
    stop(sprintf(
      "[extract_consequences] %s: %d data line(s) have fewer than 8 columns (first: line %d)",
      basename(path), length(short), short[1]
    ), call. = FALSE)
  }
  m <- vapply(parts, function(p) p[1:8], character(8))
  out <- as.data.frame(t(m), stringsAsFactors = FALSE)
  names(out) <- c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
  out
}

# --- the ANN field ---------------------------------------------------------

#' Pull the ANN= value out of an INFO string.
#'
#' Anchored to the start of the field so that a key merely ENDING in ANN --
#' a tool writing CUSTOM_ANN=, say -- is not mistaken for SnpEff's.
ann_of <- function(info) {
  m <- regmatches(info, regexpr("(^|;)ANN=[^;]*", info))
  out <- rep(NA_character_, length(info))
  hit <- lengths(regmatches(info, gregexpr("(^|;)ANN=[^;]*", info))) > 0L
  if (any(hit)) {
    v <- m
    v <- sub("^;", "", v)
    v <- sub("^ANN=", "", v)
    out[hit] <- v
  }
  out
}

#' Split one ANN value into its comma-separated annotations, then each of
#' those into its 16 pipe-separated subfields.
#'
#' Returns a character matrix with one row per annotation and
#' length(ANN_FIELDS) columns.
parse_ann <- function(ann_values, expected = length(ANN_FIELDS),
                      source_label = "<input>") {
  entries <- strsplit(ann_values, ",", fixed = TRUE)
  flat <- unlist(entries, use.names = FALSE)
  if (!length(flat)) {
    return(list(
      matrix = matrix(character(0), nrow = 0, ncol = expected,
                      dimnames = list(NULL, ANN_FIELDS[seq_len(expected)])),
      per_variant = integer(0)
    ))
  }

  # strsplit drops trailing empty fields, so count separators instead: an
  # ANN record with an empty ERRORS field is still a 16-field record.
  n_sep <- vapply(gregexpr("|", flat, fixed = TRUE),
                  function(g) if (g[1] == -1L) 0L else length(g), integer(1))
  n_fields <- n_sep + 1L
  bad <- which(n_fields != expected)
  if (length(bad)) {
    seen <- sort(unique(n_fields[bad]))
    stop(sprintf(
      paste0("[extract_consequences] %s: %d ANN entries do not have %d ",
             "pipe-separated fields (saw %s). Reading a positional subfield ",
             "from a record of the wrong width returns a plausible wrong ",
             "value, so this stops rather than guessing.\n  first offender: %s"),
      source_label, length(bad), expected, paste(seen, collapse = ", "),
      substr(flat[bad[1]], 1, 160)
    ), call. = FALSE)
  }

  m <- matrix(character(0), nrow = length(flat), ncol = expected)
  split_fixed <- strsplit(flat, "|", fixed = TRUE)
  for (i in seq_along(split_fixed)) {
    v <- split_fixed[[i]]
    length(v) <- expected          # pads with NA if trailing fields were empty
    v[is.na(v)] <- ""
    m[i, ] <- v
  }
  colnames(m) <- ANN_FIELDS[seq_len(expected)]
  list(matrix = m, per_variant = lengths(entries))
}

# --- filename metadata -----------------------------------------------------

#' Derive per-file metadata columns from the file name by regex.
#'
#' `patterns` is a named character vector: name -> regex. Each is applied to
#' the base name and the FIRST match becomes the value.
metadata_from_name <- function(path, patterns) {
  if (is.null(patterns) || !length(patterns)) {
    return(list())
  }
  nm <- basename(path)
  out <- list()
  for (key in names(patterns)) {
    m <- regmatches(nm, regexpr(patterns[[key]], nm, perl = TRUE))
    out[[key]] <- if (length(m) && nzchar(m[1])) m[1] else NA_character_
  }
  out
}

# --- the extractor ---------------------------------------------------------

#' Extract consequences from one or more SnpEff-annotated VCFs.
#'
#' @param vcf_files character paths.
#' @param min_qual numeric; variants with QUAL below this are dropped. NA
#'   QUAL (a "." in the column) is dropped too. Set NULL to keep everything.
#' @param filename_metadata named character vector of regexes applied to each
#'   file's base name to make extra columns.
#' @param expand_compound split "missense_variant&splice_region_variant" into
#'   one row per term.
#' @param require_ann stop if a file carries no ANN= at all.
#' @param verbose print per-file progress.
extract_consequences <- function(vcf_files,
                                 min_qual = 30,
                                 filename_metadata = NULL,
                                 expand_compound = TRUE,
                                 require_ann = TRUE,
                                 verbose = TRUE) {
  if (!length(vcf_files)) {
    stop("[extract_consequences] no VCF files given.", call. = FALSE)
  }
  missing <- vcf_files[!file.exists(vcf_files)]
  if (length(missing)) {
    stop("[extract_consequences] file(s) not found:\n  ",
         paste(missing, collapse = "\n  "), call. = FALSE)
  }

  pieces <- list()
  stats <- list()
  meta_hits <- stats::setNames(
    rep(0L, length(filename_metadata)), names(filename_metadata)
  )

  for (f in vcf_files) {
    if (verbose) message("reading ", basename(f))
    fx <- read_vcf_fixed(f)
    if (is.null(fx)) {
      stats[[basename(f)]] <- c(variants = 0L, kept = 0L, annotations = 0L)
      warning("[extract_consequences] ", basename(f),
              ": no data lines; skipped.", call. = FALSE)
      next
    }
    n_var <- nrow(fx)

    if (!is.null(min_qual)) {
      q <- suppressWarnings(as.numeric(fx$QUAL))
      fx <- fx[!is.na(q) & q >= min_qual, , drop = FALSE]
    }
    n_kept <- nrow(fx)
    if (!n_kept) {
      stats[[basename(f)]] <- c(variants = n_var, kept = 0L, annotations = 0L)
      warning("[extract_consequences] ", basename(f), ": no variants at or ",
              "above QUAL ", min_qual, "; skipped.", call. = FALSE)
      next
    }

    ann <- ann_of(fx$INFO)
    has <- !is.na(ann)
    if (!any(has)) {
      msg <- paste0(
        "[extract_consequences] ", basename(f), ": no ANN= field in any of ",
        n_kept, " variants. This VCF has not been annotated.\n",
        "  Run SnpEff (or an annotator that writes ANN=) first. Carrying on ",
        "would return zero rows, which downstream reads as 'no variants' ",
        "rather than 'not annotated'."
      )
      if (require_ann) stop(msg, call. = FALSE) else warning(msg, call. = FALSE)
      stats[[basename(f)]] <- c(variants = n_var, kept = n_kept, annotations = 0L)
      next
    }
    fx <- fx[has, , drop = FALSE]
    ann <- ann[has]

    parsed <- parse_ann(ann, source_label = basename(f))
    m <- parsed$matrix
    rep_idx <- rep(seq_len(nrow(fx)), parsed$per_variant)

    meta <- metadata_from_name(f, filename_metadata)
    for (k in names(meta)) {
      if (!is.na(meta[[k]])) meta_hits[[k]] <- meta_hits[[k]] + 1L
    }

    out <- data.frame(
      CHROM = fx$CHROM[rep_idx],
      POS = suppressWarnings(as.integer(fx$POS[rep_idx])),
      REF = fx$REF[rep_idx],
      ALT = fx$ALT[rep_idx],
      QUAL = suppressWarnings(as.numeric(fx$QUAL[rep_idx])),
      FILTER = fx$FILTER[rep_idx],
      stringsAsFactors = FALSE
    )
    if (length(meta)) {
      for (k in names(meta)) out[[k]] <- meta[[k]]
    }
    out$File <- basename(f)
    for (col in c("Allele", "Consequence", "Impact", "Gene_Name", "Gene_ID",
                  "Feature_Type", "Transcript_ID", "Biotype", "HGVS_c",
                  "HGVS_p")) {
      out[[col]] <- m[, col]
    }

    pieces[[length(pieces) + 1L]] <- out
    stats[[basename(f)]] <- c(
      variants = n_var, kept = n_kept, annotations = nrow(out)
    )
  }

  if (!length(pieces)) {
    stop("[extract_consequences] every input file was skipped; nothing to ",
         "return. The warnings above say why for each.", call. = FALSE)
  }
  res <- do.call(rbind, pieces)
  rownames(res) <- NULL

  # A metadata pattern that matched nothing in ANY file is a broken pattern,
  # not an absent value -- and it would otherwise produce a column of NA that
  # silently groups every sample together.
  dead <- names(meta_hits)[meta_hits == 0L]
  if (length(dead)) {
    stop(sprintf(
      paste0("[extract_consequences] filename_metadata pattern(s) %s matched ",
             "nothing in any of the %d file names. An unmatched pattern ",
             "yields a column of NA, and an NA sample id groups every sample ",
             "together.\n  names looked like: %s"),
      paste(sQuote(dead), collapse = ", "), length(vcf_files),
      paste(utils::head(basename(vcf_files), 3), collapse = ", ")
    ), call. = FALSE)
  }

  if (expand_compound) res <- expand_compound_terms(res)

  attr(res, "per_file") <- do.call(rbind, stats)
  res
}

#' Split compound consequences ("a&b") into one row per atomic term.
expand_compound_terms <- function(tbl, column = "Consequence") {
  v <- tbl[[column]]
  parts <- strsplit(v, "&", fixed = TRUE)
  n <- lengths(parts)
  n[n == 0L] <- 1L               # an empty string is still one row
  out <- tbl[rep(seq_len(nrow(tbl)), n), , drop = FALSE]
  flat <- unlist(lapply(parts, function(p) if (!length(p)) "" else p),
                 use.names = FALSE)
  out[[column]] <- trimws(flat)
  rownames(out) <- NULL
  out
}

#' Count consequence terms, commonest first.
summarise_consequences <- function(tbl, column = "Consequence") {
  t <- table(tbl[[column]])
  out <- data.frame(
    Consequence = names(t), n = as.integer(t), stringsAsFactors = FALSE
  )
  out[order(-out$n, out$Consequence), ]
}
