# Run every documented example, log the output, and time each one.
#
# Two routes. With devtools installed and no arguments it calls devtools::run_examples(), which runs the examples
# against the source tree. Otherwise -- or on --no-devtools, or whenever a topic filter is given -- it runs them
# against the *installed* package, read from its Rd database, which is what you want to know after R CMD INSTALL.
# devtools is a 100-package, 19-system-package dependency (cmake, pandoc, libgit2-dev, libxml2-dev), more than a
# managed host serving only source builds can provide. The Rd route also skips run_examples()' document = TRUE
# default, which regenerates every .Rd through roxygen2 and reloads the package twice before an example runs.
#
# Per-example timings come from the Rd route, written slowest-first to GAMBLR_examples_timing.tsv.
#
#   Rscript tools/logExampleOutputs.R                   # everything
#   Rscript tools/logExampleOutputs.R --no-devtools     # everything, against the installed package, with timings
#   Rscript tools/logExampleOutputs.R --skip-donttest   # faster: \donttest blocks are not run
#   Rscript tools/logExampleOutputs.R <regex>           # matching topics only
#
# A topic filter writes to GAMBLR_examples_output_subset.log and leaves the timing file alone, so a
# one-topic smoke test cannot overwrite the committed outputs of a full run.

run_args <- commandArgs(trailingOnly = TRUE)
flags <- grep("^--", run_args, value = TRUE)
topics_arg <- setdiff(run_args, flags)
pattern <- if (length(topics_arg)) topics_arg[1] else NULL
skip_donttest <- "--skip-donttest" %in% flags
force_rd <- any(c("--no-devtools", "--skip-donttest") %in% flags) || !is.null(pattern)

pkg <- "GAMBLR.utils"
log_file <- if (is.null(pattern)) "GAMBLR_examples_output.log" else "GAMBLR_examples_output_subset.log"
timing_file <- "GAMBLR_examples_timing.tsv"
options(width = 2000)

sink(log_file, split = TRUE)
print(paste("=== STARTED AT", Sys.time(), "==="))
timings <- data.frame(topic = character(0), seconds = numeric(0), status = character(0),
                      stringsAsFactors = FALSE)

if (requireNamespace("devtools", quietly = TRUE) && !force_rd) {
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
  print("(per-example timings need --no-devtools)")
  devtools::run_examples()
  options(error = old_error)
} else {
  print(sprintf("=== RUNNING examples from installed %s %s (no devtools) ===",
                pkg, as.character(packageVersion(pkg))))
  t_load <- system.time(library(pkg, character.only = TRUE))[["elapsed"]]
  cat(sprintf("[TIMING] %-45s %8.2fs\n", "package load", t_load))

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
    tools::Rd2ex(db[[topic]], out = ex, commentDonttest = skip_donttest)
    if (!file.exists(ex) || !length(readLines(ex, warn = FALSE))) {
      no_examples <- c(no_examples, topic)
      next
    }
    print(paste("---", topic, "---"))
    # each topic in its own environment, and its own tryCatch, so one failure does not hide the rest
    started <- Sys.time()
    message_of <- tryCatch({
      source(ex, echo = TRUE, local = new.env(parent = globalenv()), max.deparse.length = Inf)
      NULL
    }, error = function(e) conditionMessage(e))
    elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    unlink(ex)
    status <- "OK"
    if (!is.null(message_of)) {
      failed <- c(failed, topic)
      status <- paste("ERROR:", message_of)
      print(paste("FAILED:", topic, "::", message_of))
    }
    cat(sprintf("[TIMING] %-45s %8.2fs  %s\n", topic, elapsed, status))
    timings <- rbind(timings, data.frame(topic = topic, seconds = elapsed, status = status,
                                         stringsAsFactors = FALSE))
  }

  print("=== SUMMARY ===")
  print(sprintf("%d topics ran, %d failed, %d carry no examples, %.1fs total (package load %.1fs)",
                nrow(timings), length(failed), length(no_examples), sum(timings$seconds), t_load))
  if (length(failed)) {
    print("failed topics:")
    print(failed)
  }
}

grDevices::graphics.off()
print(paste("=== COMPLETED AT", Sys.time(), "==="))
sink()

if (nrow(timings)) {
  timings <- timings[order(-timings$seconds), ]
  timings$seconds <- round(timings$seconds, 2)   # a diffable TSV, not 15 significant digits
  # A filtered run would otherwise overwrite the committed full-run timings with a handful of rows
  if (is.null(pattern)) {
    write.table(timings, timing_file, sep = "\t", quote = FALSE, row.names = FALSE)
    cat(sprintf("Full output: %s\nPer-topic timings: %s\n", log_file, timing_file))
  } else {
    cat(sprintf("Full output: %s\n(timing file left alone: this was a filtered run)\n", log_file))
  }
  cat(sprintf("\nTotal example time: %.1fs across %d topics\nSlowest %d:\n",
              sum(timings$seconds), nrow(timings), min(10L, nrow(timings))))
  print(head(timings, 10), row.names = FALSE)
}
