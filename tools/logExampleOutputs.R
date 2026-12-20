# Run every documented example and log the output.
#
# Uses devtools::run_examples() when devtools is installed, which runs the examples against the source tree.
# Otherwise runs them against the *installed* package, read from its Rd database. devtools is a 100-package,
# 19-system-package dependency -- libxml2-dev and libgit2-dev among them -- which is more than a managed host
# serving only source builds can provide, and more than is needed to check that an installation works.
#
# Optional argument: a regular expression, to run only the topics matching it. Forces the installed-package path.
#
#   Rscript tools/logExampleOutputs.R            # everything
#   Rscript tools/logExampleOutputs.R liftover   # one topic, against the installed package

args <- commandArgs(trailingOnly = TRUE)
pattern <- if (length(args)) args[1] else NULL
pkg <- "GAMBLR.utils"
log_file <- "GAMBLR_examples_output.log"
options(width = 2000)

sink(log_file, split = TRUE)
print(paste("=== STARTED AT", Sys.time(), "==="))

if (requireNamespace("devtools", quietly = TRUE) && is.null(pattern)) {
  old_error <- getOption("error")
  options(error = function() {
    print("=== ERROR TRACEBACK ===")
    traceback(3)
    if (requireNamespace("rlang", quietly = TRUE)) {
      print("=== RLANG TRACE ===")
      print(rlang::last_trace())
    }
    old_error()
  })
  print("=== RUNNING devtools::run_examples() ===")
  devtools::run_examples()
  options(error = old_error)
} else {
  print(sprintf("=== RUNNING examples from installed %s %s (no devtools) ===",
                pkg, as.character(packageVersion(pkg))))
  library(pkg, character.only = TRUE)

  # Keep plotting examples from littering the working directory with Rplots.pdf. Setting the device option as well
  # as opening one covers examples that call dev.off() themselves, after which a plot would otherwise open the
  # default device here.
  options(device = function(...) grDevices::pdf(file = tempfile(fileext = ".pdf")))
  grDevices::pdf(file = tempfile(fileext = ".pdf"))

  db <- tools::Rd_db(pkg)
  if (!is.null(pattern)) db <- db[grepl(pattern, names(db))]

  failed <- character()
  no_examples <- character()
  for (topic in names(db)) {
    ex <- tempfile(fileext = ".R")
    tools::Rd2ex(db[[topic]], out = ex)
    if (!file.exists(ex) || !length(readLines(ex, warn = FALSE))) {
      no_examples <- c(no_examples, topic)
      next
    }
    print(paste("---", topic, "---"))
    # each topic in its own environment, and its own tryCatch, so one failure does not hide the rest
    message_of <- tryCatch({
      source(ex, echo = TRUE, local = new.env(parent = globalenv()), max.deparse.length = Inf)
      NULL
    }, error = function(e) conditionMessage(e))
    unlink(ex)
    if (!is.null(message_of)) {
      failed <- c(failed, topic)
      print(paste("FAILED:", topic, "::", message_of))
    }
  }

  print("=== SUMMARY ===")
  print(sprintf("%d topics ran, %d failed, %d carry no examples",
                length(db) - length(no_examples), length(failed), length(no_examples)))
  if (length(failed)) {
    print("failed topics:")
    print(failed)
  }
}

grDevices::graphics.off()
print(paste("=== COMPLETED AT", Sys.time(), "==="))
sink()
