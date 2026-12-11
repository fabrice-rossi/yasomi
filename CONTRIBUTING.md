# Contributing to yasomi

Thank you for your interest in yasomi. This page explains how to report
a problem and how to propose a change.

## Reporting a bug or asking for a feature

Open an [issue](https://github.com/fabrice-rossi/yasomi/issues). For a
bug, give a minimal reproducible example, ideally made with
[reprex](https://reprex.tidyverse.org/), and the output of
[`sessionInfo()`](https://rdrr.io/r/utils/sessionInfo.html).

## Proposing a change

For anything beyond a small fix (a typo, a broken link), open an issue
first to discuss the change. Then:

1.  Fork the repository and create a branch for the change.
2.  Install the development dependencies with
    [`pak::local_install_dev_deps()`](https://pak.r-lib.org/reference/local_install_dev_deps.html)
    (or `devtools::install_dev_deps()`). The package contains C++ code,
    so a compiler is needed (Rtools on Windows, Xcode command line tools
    on macOS).
3.  Make the change, with tests (testthat, 3rd edition) and
    documentation (roxygen2 with Markdown: edit the comments in `R/`,
    never the files in `man/` or `NAMESPACE`, then run
    `devtools::document()`).
4.  Check the package with `devtools::check()`: it must end with no
    error and no warning.
5.  Describe a user-visible change in `NEWS.md`, under the development
    version heading.
6.  Open a pull request that references the issue.

## Conventions

- Code follows the [tidyverse style
  guide](https://style.tidyverse.org/): run `styler::style_pkg()` and
  check that `lintr::lint_package()` reports no lint. Names are in
  snake_case.
- Messages and errors use [cli](https://cli.r-lib.org/)
  ([`cli::cli_abort()`](https://cli.r-lib.org/reference/cli_abort.html),
  [`cli::cli_warn()`](https://cli.r-lib.org/reference/cli_abort.html)),
  with a class for the conditions a program may want to catch.
- The documentation is written in British English (`Language: en-GB`);
  add new technical words to `inst/WORDLIST`
  ([`spelling::update_wordlist()`](https://docs.ropensci.org/spelling/reference/wordlist.html)).
- `tests/testthat/fixtures/` holds the outputs of the original
  implementation of the package, which the tests compare with the
  current code: never regenerate them. A deliberate change of behaviour
  (a bug fix) needs an explicit, documented exception in the tests.
- If you change `README.Rmd`, knit it with `devtools::build_readme()`
  and commit both `README.Rmd` and `README.md`.
