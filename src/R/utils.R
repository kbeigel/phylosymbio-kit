###############################################################################
# File:           utils.R
# Purpose:        Utility/helper functions for common tasks across Nextflow R scripts
#
# Description:
#   This file defines general-purpose functions used by multiple pipeline steps,
#   such as logging, safe file reading, error handling, etc.
#
# Usage:
#   Include this file in  R scripts via:
#       source(file.path(Sys.getenv("SCRIPT_DIR", "."), "utils.R"))
#
# Notes:
#   - Do not run this R file directly.
#   - Keep functions general and side-effect-free if possible.
#   - If adding new functions, document inline.
###############################################################################

#' Log a message with a timestamp and level
#'
#' Prints a formatted log message to the console including a timestamp and a log level.
#'
#' @param msg A character string containing the message to log.
#' @param level A character string specifying the log level (e.g., "INFO", "ERROR", "DEBUG"). Default is "INFO".
#'
#' @return NULL. Called for side effects (prints to console).
#'
#' @examples
#' log_message("Starting analysis")
#' log_message("File not found", level = "ERROR")
log_message = function(msg, level = "INFO") {
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] [%s] %s\n", timestamp, level, msg))
}

#' Plot a PDF and PNG of the same image
#'
#' Attempts to plot a PDF and PNG. If it fails, logs the error and stops.
#'
#' @param plot A plot object
#' @param filename The name (without file extension) to be used for the output files
#' @param height The height of the plot in inches (cm)
#' @param width The width of the plot in inches (cm)
#' @return NULL (side effect: saves files)
#' @importFrom readr read_csv
plot_pdf_and_png = function(
    plot,
    filename,
    height,
    width
) {
  tryCatch({
    # Write PDF
    pdf_file = paste0(filename, '.pdf')
    grDevices::pdf(pdf_file, height, width)
    print(plot)
    dev.off()

    # Write PNG
    png_file = paste0(filename, '.png')
    grDevices::png(png_file, height, width, res = 600, units = 'in')
    print(plot)
    dev.off()

    log_message(sprintf("Saved plot to %s and %s", pdf_file, png_file), level = "INFO")
  },
    error = function(e) {
      log_message(sprintf("Could not write plot: %s", filename), level = "ERROR")
      log_message(e$message, level = "ERROR")
      stop(e)
    }
  )
}

#' Plot a PDF and PNG from a function
#'
#' Attempts to plot a PDF and PNG. If it fails, logs the error and stops.
#'
#' @param plot_fxn Function to make a plot
#' @param filename The name (without file extension) to be used for the output files
#' @param height The height of the plot in inches (cm)
#' @param width The width of the plot in inches (cm)
#' @return NULL (side effect: saves files)
#' @importFrom readr read_csv
fxn_pdf_and_png = function(
    plot_fxn,
    filename,
    height,
    width
) {
  tryCatch({
    # Write PDF
    pdf_file = paste0(filename, '.pdf')
    grDevices::pdf(pdf_file, height, width)
    plot_fxn()
    dev.off()

    # Write PNG
    png_file = paste0(filename, '.png')
    grDevices::png(png_file, height, width, res = 600, units = 'in')
    plot_fxn()
    dev.off()

    log_message(sprintf("Saved plot to %s and %s", pdf_file, png_file), level = "INFO")
  },
    error = function(e) {
      log_message(sprintf("Could not write plot: %s", filename), level = "ERROR")
      log_message(e$message, level = "ERROR")
      stop(e)
    }
  )
}
