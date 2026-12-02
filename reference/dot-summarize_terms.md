# Print one summary line per model term

Shared loop of `vw_summarize_model_est()` and
`vw_summarize_model_clusters()`: it aligns the term names and marks the
first line with `first_note`.

## Usage

``` r
.summarize_terms(term_names, first_note, print_fun, verbose = TRUE)
```

## Arguments

- term_names:

  Character vector of model term names.

- first_note:

  Annotation appended to the first line only.

- print_fun:

  A function of `(idx, name, pad, note)` that prints (and returns) the
  summary of one term.

- verbose:

  Logical.

## Value

Invisibly, a named list with one element per term.
