# DEPICT desktop app: run the lab's tissue_plot.R (unchanged) and also save its System / Cells / Tissues multiplot
# as a PNG for display in the app.
# Usage: Rscript tissue_multiplot_png.R <path/to/tissue_plot.R> <tissueenrichment.txt> <output_prefix>
# tissue_plot.R reads commandArgs(trailingOnly=TRUE), so it is called with the last two arguments only.
.wrapper_args <- commandArgs(trailingOnly = TRUE)
.plot_script <- .wrapper_args[1]
# tissue_plot.R starts with rm(list=ls()), so the override lives in an attached environment, not the global one
attach(list(commandArgs = function(trailingOnly = FALSE) .wrapper_args[-1]), name = "depict_app_args", warn.conflicts = FALSE)
source(.plot_script, local = FALSE)
.prefix <- commandArgs()[2]
.png_file <- sprintf("tissue_plot_%s_genenetwork_multiplot.png", .prefix)
png(filename = .png_file, width = 12, height = 5, units = "in", res = 110)
suppressWarnings(multiplot(p.system, p.cells, p.tissues, layout = matrix(c(1, 1, 2, 3), nrow = 2, byrow = TRUE)))
invisible(dev.off())
print(sprintf("Saved PNG %s", .png_file))
