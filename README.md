# Variant_Consequence_Extractor

SnpEff-annotated VCFs in, one long variant table out — one row per
variant × annotation × consequence term, with each annotation's own **allele**
kept so a multi-allelic site stays joinable.

Refuses a VCF that was never annotated, an `ANN` record of the wrong width,
a filename metadata pattern that matches nothing, and a malformed data line.
Base R only: no vcfR, no tidyverse, nothing to install.

Feeds [Oncoprint_Builder](https://github.com/navinvent/Oncoprint_Builder),
which takes "SnpEff VCFs or any long variant table". This produces that table.

---

## The allele trap

This is the reason the tool exists rather than being six lines of `strsplit`.

At a multi-allelic site the fixed `ALT` column holds a list:

```
chr3  300000  CT  C,CTT,CTTT  ...  ANN=C|frameshift_variant|...,CTT|inframe_insertion|...,CTTT|inframe_insertion|...
```

Each `ANN` entry names the **single allele it describes**. If you expand the
annotations and drop that field, then later join back to anything keyed on
`CHROM/POS/REF/ALT`, every annotation matches every per-allele record and your
table multiplies. On the example here that is 3 rows becoming 9; on real data
in the project this came from, a join of that shape inflated a table by four
orders of magnitude.

Keeping `Allele` makes the join exact, and the test suite asserts it both
ways — that joining *with* `Allele` gives 3 rows and joining *without* gives
9, so the test is demonstrating a real difference rather than asserting that
something works.

## What it refuses

| Situation | Why it is not just a warning |
|---|---|
| No `ANN=` in any variant | Returning zero rows reads downstream as *"no variants"*. The actual fact is *"you did not run SnpEff"*. Different facts should not produce the same output |
| An `ANN` record without 16 pipe-fields | Field 7 means `Feature_ID` only in a 16-field record. Reading position 7 of a 10-field one returns a plausible **wrong** transcript id |
| A filename pattern matching nothing in any file | Yields a column of `NA`, and an `NA` sample id groups every sample together |
| A data line with fewer than 8 columns | Names the file and the line rather than recycling |
| Every input skipped | Stops instead of returning an empty table |

`--allow-unannotated` downgrades the first to a warning if you genuinely want
that.

## Install

Clone it. Base R only — there is nothing to install.

```sh
git clone https://github.com/navinvent/Variant_Consequence_Extractor.git
```

## Use

From the shell:

```sh
Rscript R/run_extract.R example/vcfs variants.tsv \
    --meta=SampleID:'^[^_]+' \
    --meta=Type:'(Cellline|Patient|Germline)' \
    --summary=consequence_counts.tsv
```

From R:

```r
source("R/extract_consequences.R")

tbl <- extract_consequences(
  list.files("vcfs", pattern = "[.]vcf$", full.names = TRUE),
  min_qual = 30,
  filename_metadata = c(
    SampleID = "^[^_]+",
    Type     = "(Cellline|Patient|Germline)"
  )
)

summarise_consequences(tbl)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `min_qual` / `--min-qual` | `30` | Drop variants below this. `NULL` / `none` keeps everything, including a `.` QUAL |
| `filename_metadata` / `--meta` | none | `name = regex` applied to each base name, first match becomes the column |
| `expand_compound` / `--no-expand` | expand | Split `missense_variant&splice_region_variant` into one row per term |
| `require_ann` / `--allow-unannotated` | require | Stop on a VCF with no `ANN=` |

### Output columns

`CHROM POS REF ALT QUAL FILTER` — the fixed fields, with `ALT` still holding
the full comma-separated list.

`Allele` — the single allele **this annotation** describes. Join on this.

`Consequence Impact Gene_Name Gene_ID Feature_Type Transcript_ID Biotype
HGVS_c HGVS_p` — from the `ANN` record.

`File`, plus whatever `filename_metadata` produced.

`attr(tbl, "per_file")` carries variants read, variants kept and annotations
emitted, per input file. Check it: a file contributing zero is a fact worth
seeing, and it is the first thing to look at when a count surprises you.

## Why the metadata comes from the file name

Because in practice it does. Sample identity, cohort and sample type are
usually encoded in `S01_glioma_Patient.vcf` and nowhere inside the file. That
is fragile, which is why a pattern matching nothing is an error here rather
than a quiet `NA` — the failure mode is not "the regex was wrong", it is "all
your samples silently became one group".

If your identifiers live in the VCF header or a sample sheet instead, pass
`filename_metadata = NULL` and join your own table on `File`.

## Example

`example/vcfs/` holds two small **synthetic** VCFs — written by hand for this
repository, containing no real sample data. Between them they cover the cases
worth seeing:

- a multi-allelic indel with three alternates and three annotations
- a compound consequence (`missense_variant&splice_region_variant`)
- a variant below the QUAL threshold, which is dropped
- an `intron_variant` whose trailing `ANN` subfields are empty

That last one is subtler than it looks: `strsplit` drops trailing empty
fields, so a perfectly valid 16-field record with an empty `ERRORS` field
looks like a 14-field one. This counts separators instead.

## Tests

```sh
Rscript tests/run_tests.R
```

16 tests. Every refusal above, both directions of the allele join, compound
expansion on and off, the QUAL filter, a gzipped input, `CUSTOM_ANN=` not
being mistaken for `ANN=`, and `ANN=` found in the middle of an `INFO` string.

Three deliberate properties:

- `PASS` / `FAIL` / `BROKEN`, never a bare boolean, so a test whose *setup*
  failed cannot read as one that passed
- a refusal test asserts the error *message*, not merely that something threw
  — "it failed" and "it refused this, for this reason" are different claims
- the suite declares how many tests it expects and exits 2 on a mismatch.
  That guard earned its place immediately: it caught a miscount in this very
  file on the first run

## Scope

This starts at the VCF. Calling and annotation happen upstream —
[SnpEff](https://pcingola.github.io/SnpEff/) or anything else that writes
`ANN=` in the documented 16-field form.

It does no germline filtering and makes no somatic claim. If your samples
have no matched normal, this table is germline-dominated and nothing here
changes that.

That is worth being concrete about, because the usual substitute does not
close the gap. Gating on population allele frequency — dropping anything
common in gnomAD — is necessary and nowhere near sufficient: on an exome set
measured this way it took indels from 72,133 to 40,878 per sample against a
roughly 41-fold excess, which still leaves the spectrum dominated by
inherited variation. It is also easy to under-apply: an unnormalised gnomAD
join matched 0.1% of indels, rising to 45% only once both sides were
decomposed and left-aligned, and a gate that matches nothing reports a clean
pass. Only tumour/normal subtraction actually makes a somatic claim
available. If you have no normal, say so in the output rather than filtering
until the numbers look plausible.

## Licence

MIT — see [LICENSE](LICENSE).
