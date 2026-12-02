# Log missing input files or observations, then warn or stop

Shared error handling of
[`build_supersubject()`](https://seredef.github.io/verywise/reference/build_supersubject.md)
and
[`subset_supersubject()`](https://seredef.github.io/verywise/reference/subset_supersubject.md):
writes the missing items to the `issues.log` file and then either stops
(when more than `error_cutoff` items are missing, which usually means
something is misspecified) or warns and carries on.

## Usage

``` r
report_missing_inputs(
  missing_items,
  log_file,
  header,
  warn_message,
  error_message = warn_message,
  error_hint = "",
  error_cutoff = 20,
  mangle_spaces = FALSE
)
```

## Arguments

- missing_items:

  Character vector of missing paths / IDs. Nothing happens if it is
  empty.

- log_file:

  Path of the log file to write.

- header:

  Text completing the "Attention: N ..." line of the log file.

- warn_message:

  Text completing the "N ..." warning shown to the user.

- error_message:

  Text completing the "N ..." error, when it differs from `warn_message`
  (defaults to `warn_message`).

- error_hint:

  Extra line appended to the error, hinting at the likely cause.

- error_cutoff:

  Number of missing items tolerated before stopping.

- mangle_spaces:

  Logical, whether to replace spaces with `"^"` in the logged items (to
  keep paths copy-pasteable).

## Value

Invisibly, the number of missing items.

## Author

Serena Defina, 2026.
