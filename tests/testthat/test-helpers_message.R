test_that("cli_round controls the digits shown by {.val}", {
  expect_equal(cli::format_inline("{.val {cli_round(0.5, 3)}}"), "0.500")
  expect_snapshot(vw_message("value: {.val {cli_round(0.25, 3)}}"))
})

