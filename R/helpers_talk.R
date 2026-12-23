# =============================================================================
# Console output: the package cli theme, messages, errors, tables and rounded
# numbers.
#
# Exported:
#   cli_format.cli_round()
# Internal:
#   vw_init_message()
#   vw_message()
#   vw_error()
#   format_cli_message()
#   print_cli_table()
#   pad_filler()
#   cli_round()
# Constants:
#   VW_THEME
# =============================================================================

VW_THEME <- list(
  ".val" = list(color = "blue", "font-weight" = "bold"),
  ".val2" = list(color = "blue"),
  ".val3" = list(color = "cyan"),
  # Same look as `.val` for numbers already formatted into the text: `.val`
  # quotes literal text, see `format_range()`
  ".valnum" = list(color = "blue", "font-weight" = "bold"),

  ".warn" = list(color = "orange"),
  ".err" = list(color = "red"),
  ".time" = list(color = "silver", "font-style" = "italic")
  # '.file' = list() use default
)


#' @title Print pipeline title with verywise version noted
#' @noRd
vw_init_message <- function(model_type, verbose = TRUE) {
  cli::cli_rule(
    left = model_type,
    right = paste0('verywise v', utils::packageVersion('verywise'))
  )
}


#' @title Print a styled message to the console
#' @description
#' Routes each call to the appropriate `cli` alert type based on the
#' conventional leading-character prefixes used in the existing codebase:
#'
#' | Prefix in `msg`    | Rendered as |
#' |--------------------|-------------|
#' | `" * "` / `"* "`   | bullet (`cli_bullets`) |
#' | `" ! "` / `"  !"`  | warning alert |
#' | `"NOTE:"`          | info alert |
#' | anything else      | `cli_text` |
#'
#' Use the explicit typed variants (`vw_step`, `vw_bullet`, …) for new call
#' sites rather than relying on auto-detection.
#'
#' @param ...    Concatenated via `paste0()` to form the message string.
#' @param verbose Logical (default `TRUE`).
#' @param type  Optional override: `"info"`, `"step"`, `"bullet"`,
#'   `"warning"`, `"success"`, `"note"`, `"sub"`.
#' @noRd
vw_message <- function(..., verbose = TRUE, type = NULL) {
  if (!verbose) {
    return(invisible(NULL))
  }

  # caller environment for inline `{}` evaluation
  env <- parent.frame()

  # apply theme around a single message
  div_id <- cli::cli_div(theme = VW_THEME)
  on.exit(cli::cli_end(div_id), add = TRUE)

  # Capture input - preserve named vectors, collapse plain strings
  msg <- c(...)

  # -- msg is a named vector: forward directly to cli_bullets / cli_warn -----
  if (length(msg) > 1 || !is.null(names(msg))) {
    if (!is.null(type)) {
      switch(
        type,
        warning = cli::cli_warn(msg, .envir = env),
        danger = cli::cli_abort(msg, .envir = env),
        note = cli::cli_inform(msg, .envir = env),
        cli::cli_inform(msg, .envir = env)
      )
    } else {
      cli::cli_bullets(msg, .envir = env)
    }
    return(invisible(NULL))
  }

  # -- msg is a single string: -----------------------------------------------
  msg <- gsub("^\n+", "", msg)
  msg <- gsub("\n+$", "", msg)

  if (!is.null(type)) {
    format_cli_message(type, msg, .envir = env)
    return(invisible(NULL))
  }

  # Quick patters for common message types
  if (grepl("^\\s{0,3}[*]\\s", msg)) {
    clean <- trimws(sub("^\\s*[*]\\s*", "", msg))
    format_cli_message("bullet", clean, .envir = env)
  } else if (grepl("^\\s{0,4}[!]\\s", msg)) {
    clean <- trimws(sub("^\\s*[!]\\s*", "", msg))
    format_cli_message("warning", clean, .envir = env)
  } else if (grepl("^NOTE:", msg)) {
    format_cli_message("note", msg, .envir = env)
  } else {
    format_cli_message("info", msg, .envir = env)
  }

  invisible(NULL)
}


#' @title Themed error
#'
#' @description
#' Wrapper around [cli::cli_abort()] that applies `VW_THEME` and
#' reports the call from the correct frame. Accepts the same `msg`
#' conventions as `vw_message()`: a plain string, a named character
#' vector (for bullet-style bodies), or inline cli markup.
#'
#' @param msg  A character string or named character vector passed to
#'   [cli::cli_abort()]. Use names `"i"`, `"x"`, `"v"`, `">"` for bullet
#'   formatting, e.g. `c("Something failed.", "i" = "Check {.arg x}.")`.
#' @param ...  Additional arguments forwarded to [cli::cli_abort()]
#'   (e.g. `class`, `call`, `.internal`).
#' @param call Caller enviroment ([rlang::caller_env()])
#'
#' @author Serena Defina, 2026.
#'
#' @noRd
vw_error <- function(msg, ..., call = rlang::caller_env()) {
  div_id <- cli::cli_div(theme = VW_THEME)
  on.exit(cli::cli_end(div_id), add = TRUE)

  cli::cli_abort(msg, ..., call = call, .envir = rlang::caller_env())
}


# ---------------------------------------------------------------------------
# Internal dispatchers
# ---------------------------------------------------------------------------

#' @keywords internal
format_cli_message <- function(type, msg, .envir) {
  switch(
    type,
    step = {
      cli::cli_text("") # one blank line before the rule
      cli::cli_rule(msg)
    }, # rules don't use inline markup
    success = cli::cli_alert_success(msg, .envir = .envir),
    warning = cli::cli_alert_warning(msg, .envir = .envir),
    danger = cli::cli_alert_danger(msg, .envir = .envir),
    note = cli::cli_alert_info(msg, .envir = .envir),
    table = print_cli_table(msg),
    bullet = cli::cli_bullets(c("*" = msg), .envir = .envir),
    sub = cli::cli_bullets(c(" " = msg), .envir = .envir),
    info = cli::cli_text(msg, .envir = .envir)
  )
  invisible(NULL)
}


#' @keywords internal
print_cli_table <- function(tab, title = NULL) {
  lev <- names(tab)
  cnt <- as.integer(tab)

  # column widths
  w1 <- max(nchar(c("Value", lev)))
  w2 <- max(nchar(c("N", as.character(cnt))))

  if (!is.null(title)) {
    cli::cli_h2(title)
    cli::cli_rule()
  }

  # header (bold)
  cli::cli_text(
    sprintf("{.strong %-*s}  {.strong %*s}", w1, "Value", w2, "N")
  )

  # rows
  for (i in seq_along(lev)) {
    cli::cli_text(
      sprintf("%-*s  %*d", w1, lev[i], w2, cnt[i])
    )
  }

  invisible(tab)
}


#' @title Non-breaking padding that aligns a label to a fixed width
#'
#' @description
#' The console summaries align their values in columns. cli collapses runs of
#' regular spaces, so the padding is made of non-breaking spaces instead.
#'
#' @param x The label (or value) to pad.
#' @param width The width to pad `x` to.
#' @param min The least padding returned, even when `x` is wider than `width`.
#'
#' @returns A string of `max(width - width(x), min)` non-breaking spaces.
#'
#' @noRd
pad_filler <- function(x, width, min = 1L) {
  n_space <- width - cli::ansi_nchar(x, type = 'width')
  strrep('\u00a0', max(n_space, min))
}


# a thin wrapper class that carries the desired decimal count
cli_round <- function(x, digits) {
  structure(x, n_digits = digits, class = c("cli_round", class(x)))
}


# S3 method dispatched automatically by {.val {...}} via cli_format()
#' @exportS3Method cli::cli_format
cli_format.cli_round <- function(x, style = NULL, ...) {
  formatC(unclass(x), digits = attr(x, "n_digits"), format = "f")
}
