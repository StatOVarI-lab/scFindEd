reference <- "ACGTACGTAC"

test_that("calculate_HGVSc_codes reports substitutions", {
  codes <- calculate_HGVSc_codes(
    reference,
    pos      = 1L,
    cigar    = "10M",
    nm       = 1L,
    md       = "4A5",
    read_seq = "ACGTTCGTAC"
  )

  expect_equal(codes, "c.5A>T")
})

test_that("calculate_HGVSc_codes skips N no-call bases", {
  codes <- calculate_HGVSc_codes(
    reference,
    pos      = c(1L, 1L),
    cigar    = c("10M", "10M"),
    nm       = c(1L, 2L),
    md       = c("4A5", "4A2T2"),
    read_seq = c("ACGTNCGTAC", "ACGTNCGGAC")
  )

  # An N-only read is WT; other mutations on a read with an N still stand
  expect_equal(codes, c("WT", "c.8T>G"))
})

test_that("summarise_variants handles merged reads (paired = FALSE)", {
  source_dir <- tempfile("summarise_variants_")
  dir.create(source_dir)
  on.exit(unlink(source_dir, recursive = TRUE), add = TRUE)
  output_dir <- file.path(source_dir, "out")
  dir.create(file.path(source_dir, "fragment_mutations"))

  readr::write_csv(
    data.frame(AmpID = "AMP1", amplicon_seq = reference),
    file.path(source_dir, "panel_design_summary_joined.csv")
  )

  readr::write_tsv(
    data.frame(
      sample_id    = "S1",
      cell_barcode = c("CB1", "CB1", "CB1", "CB2"),
      amp_id       = "AMP1",
      pos          = 1L,
      cigar        = "10M",
      nm           = c(0L, 1L, 1L, 1L),
      md           = c("10", "4A5", "4A5", "4A5"),
      seq          = c(reference, "ACGTTCGTAC", "ACGTNCGTAC", "ACGTTCGTAC"),
      n_fragments  = c(2L, 3L, 1L, 4L)
    ),
    file.path(source_dir, "fragment_mutations", "S1_AMP1_fragment_mutations.tsv.gz")
  )

  summarise_variants(
    source_dir   = source_dir,
    sample_name  = "S1",
    panel_ID     = "panel",
    paired       = FALSE,
    output_dir   = output_dir,
    verbose      = FALSE
  )

  result <- readr::read_tsv(
    file.path(output_dir, "S1_AMP1_variant_summary.tsv"),
    show_col_types = FALSE
  ) |>
    dplyr::arrange(cell_barcode, merged_HGVSc)

  # The N read collapses into WT alongside the reference read
  expect_equal(result[["cell_barcode"]], c("CB1", "CB1", "CB2"))
  expect_equal(result[["merged_HGVSc"]], c("WT", "c.5A>T", "c.5A>T"))
  expect_equal(result[["count"]], c(3, 3, 4))
})
