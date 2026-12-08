test_that("progress tracker logs chunk start and milestones", {
  progress_file <- withr::local_tempfile()
  chunk_seq <- make_chunk_sequence(1:100, chunk_size = 20)
  chunk <- chunk_seq[[2]]

  tracker <- init_progress_tracker(chunk, chunk_seq, progress_file = progress_file)
  expect_named(tracker, c("chunk_idx_str", "milestone_markers"))
  expect_equal(tracker$chunk_idx_str, "2/5")

  for (v in chunk) update_progress_tracker(v, tracker, progress_file = progress_file)

  log <- readLines(progress_file)
  expect_match(log[1], "Processing chunk 2/5")
  expect_equal(sum(grepl("is (25|50|75)% done", log)), 3L)
})

test_that("progress tracker is silent when not verbose", {
  progress_file <- withr::local_tempfile()
  chunk_seq <- make_chunk_sequence(1:10, chunk_size = 5)
  expect_null(init_progress_tracker(chunk_seq[[1]], chunk_seq,
                                    progress_file = progress_file,
                                    verbose = FALSE))
  expect_false(file.exists(progress_file))
})
