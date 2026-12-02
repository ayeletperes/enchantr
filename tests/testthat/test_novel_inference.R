IMGT_URL <- "https://raw.githubusercontent.com/nf-core/test-datasets/airrflow/database-cache/imgtdb_base.zip"

#TODO: find a testing set
test_that("novel inference 1:1", {
  # Input in one file, output in 1 file.
  # All sequences have sampletype = FNA
  skip_on_cran()
  skip_if_not_installed("ggplot2")
  input <- normalizePath(file.path("..", "data-tests", "novel_genotype", "data_to_test_novel_alleles.tsv"))
  tmp_dir <- file.path(tempdir(), "novel_inference_1_1")
  enchantr_report("novel_allele_inference",
    report_params = list(
                         "input" = input,
                         "imgt_db" = IMGT_URL,
                         "species" = "human",
                         "outdir" = tmp_dir,
                         "pos_range" = "1:318",
                         "nproc" = 1,
                         "log" = "test_allele_inference_command_log")
  )
  
  report_dir <- file.path(tmp_dir, "enchantr")
  novel_alleles <- read.delim(
    file.path(report_dir, "tables", "tigger-novel_novel_report.tsv"),
    sep = "\t"
  )
  expect_equal(nrow(novel_alleles), 6)
})

test_that("tigger_upper_bound reads the V call column it is given", {
  db <- data.frame(v_call = c("IGKV1-5*01", "IGKV1-5*01", "IGKV3-20*01", "IGKV1-5*01,IGKV1-6*01"),
                   v_germline_end = c(300, 310, 290, 312))
  expected <- tigger_upper_bound(db)
  expect_equal(unname(expected), c("IGKV3-20[*]", "IGKV1-5[*]"))
  renamed <- dplyr::rename(db, my_v = v_call)
  expect_identical(tigger_upper_bound(renamed, v_call = "my_v"), expected)
  # a sequence without v_germline_end is left out instead of stopping the report
  expect_identical(tigger_upper_bound(rbind(db, data.frame(v_call = "IGKV1-5*01", v_germline_end = NA))), expected)
})

test_that("light chain groups with no v_germline_start or too few sequences are skipped", {
  db <- data.frame(v_call = rep(c("IGKV1-5*01", "IGKV3-20*01"), each = 3),
                   v_germline_end = 300)
  calls <- list()
  local_mocked_bindings(run_find_novel = function(sub_db, germline_db, pos_range, ...) {
    calls[[length(calls) + 1]] <<- range(pos_range)
    NULL
  })
  # without v_germline_start the range starts at 1 instead of failing on Inf:300
  expect_silent(infer_novel_light_chain(db, NULL, list(v_call = "v_call"), NULL))
  expect_equal(calls, list(c(1, 300)))
  calls <- list()
  db$v_germline_start <- c(NA, 5, 7, NA, NA, NA)
  infer_novel_light_chain(db, NULL, list(v_call = "v_call"), NULL)
  expect_equal(calls, list(c(5, 300)))
})

test_that("too few sequences for findNovelAlleles is a message, not an error", {
  data("ExampleDb", package = "alakazam")
  data("SampleGermlineIGHV", package = "tigger")
  params <- list(v_call = "v_call", j_call = "j_call", seq = "sequence_alignment",
                 junction = "junction", junction_length = "junction_length",
                 nproc = 1, germline_min = 1e6, min_seqs = 50, y_intercept = 0.125,
                 alpha = 0.05, j_max = 0.15, min_frac = 0.75, auto_mutrange = TRUE)
  expect_message(res <- run_find_novel(ExampleDb[1:50, ], SampleGermlineIGHV, 1:312,
                                       params, 1:10), "germline_min")
  expect_null(res)
})
