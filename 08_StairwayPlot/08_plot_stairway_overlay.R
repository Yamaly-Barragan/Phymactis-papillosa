################################################################################
# plot_stairway_overlay.R
#
# Generates the four-population overlay figure of historical effective
# population size (Ne) through time from Stairway Plot v2 output, for the
# manuscript on Phymactis papillosa demographic history (eastern Pacific).
#
# INPUT:  the *.final.summary file produced by Stairway Plot v2 for each of the
#         four populations (Blue, Chile, MexSal, Peru). These are tab-delimited
#         tables whose columns include (by position):
#           col 6 = year, col 7 = Ne_median, col 8 = Ne_2.5%, col 9 = Ne_97.5%
#         Columns are read BY POSITION rather than by name, because the Stairway
#         header contains "%" characters that R mangles inconsistently.
#
# OUTPUT: a publication-resolution overlay plot (PDF + PNG) with Ne on a
#         log10 y-axis (the standard for this method) and time (years before
#         present) on a linear x-axis.
#
# USAGE:  Rscript plot_stairway_overlay.R
#         (edit the `base` path in section 1 if the four summary files are not
#          in the current working directory)
#
# Requires: R with the ggplot2 package installed.
################################################################################

library(ggplot2)

# -- 1. Paths to Stairway Plot final summary files -----------------------------
# Projections used (haploid nseq): Blue = 22, Chile = 72, MexSal = 96, Peru = 114
base <- "."

files <- list(
  Blue   = file.path(base, "Blue_4plate__proj_22__final.summary"),
  Chile  = file.path(base, "Chile_4plate__proj_72__final.summary"),
  MexSal = file.path(base, "MexSal_4plate__proj_96__final.summary"),
  Peru   = file.path(base, "Peru_4plate__proj_114__final.summary")
)

# -- 2. Read and combine, selecting columns BY POSITION ------------------------
# col 6 = year, col 7 = Ne_median, col 8 = Ne_2.5%, col 9 = Ne_97.5%
read_summary <- function(path, pop) {
  raw <- read.table(path, header = TRUE, sep = "\t", check.names = FALSE)
  data.frame(
    year      = raw[[6]],
    Ne_median = raw[[7]],
    Ne_lo     = raw[[8]],
    Ne_hi     = raw[[9]],
    pop       = pop
  )
}

df_all <- do.call(rbind, Map(read_summary, files, names(files)))

# Plotting order and intuitive colours
df_all$pop <- factor(df_all$pop, levels = c("Blue", "MexSal", "Peru", "Chile"))
pop_colours <- c(Blue = "#6b99ca", MexSal = "#8e5b9e",
                 Peru = "#f4c430", Chile = "#f26419")

# -- 3. Plot -------------------------------------------------------------------
p <- ggplot(df_all, aes(x = year, y = Ne_median, color = pop)) +
  geom_line(size = 1.5) +
  geom_ribbon(aes(ymin = Ne_lo, ymax = Ne_hi, fill = pop),
              alpha = 0.2, colour = NA) +
  scale_color_manual(values = pop_colours, name = "Population") +
  scale_fill_manual(values = pop_colours, name = "Population") +
  scale_x_continuous(name = "Time (years before present)") +
  scale_y_log10(name = expression(N[e])) +
  theme_bw(base_size = 16) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 18),
    axis.text  = element_text(size = 14),
    legend.text  = element_text(size = 14),
    legend.title = element_text(size = 15)
  )

# -- 4. Save publication-resolution output -------------------------------------
ggsave("Phymactis_stairway_overlay.pdf", p, width = 7, height = 5)
ggsave("Phymactis_stairway_overlay.png", p, width = 7, height = 5, dpi = 600)

cat("Done. Wrote Phymactis_stairway_overlay.pdf and .png to", getwd(), "\n")
