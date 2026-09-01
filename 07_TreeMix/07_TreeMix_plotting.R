# Phymactis papillosa project
# Plot TreeMix trees, covariance matrices, and residuals for m = 0-5.
# The figures use the original TreeMix plotting functions.

source("plotting_funcs.R")

for (m in 0:5) {

  stem <- paste0("treemix_manual_blue_m", m)

  pdf(
    paste0("TreeMix_m", m, "_tree_default.pdf"),
    width = 7,
    height = 5
  )

  plot_tree(stem = stem)

  dev.off()


  pdf(
    paste0("TreeMix_m", m, "_covariance_default.pdf"),
    width = 7,
    height = 7
  )

  plot_cov(
    stem = stem,
    pop_order = "pop#4_order.txt"
  )

  dev.off()


  pdf(
    paste0("TreeMix_m", m, "_residuals_default.pdf"),
    width = 7,
    height = 7
  )

  plot_resid(
    stem = stem,
    pop_order = "pop#4_order.txt"
  )

  dev.off()
}
