# Regenerate all panels from the tabular data and the two-band projection grids.
draw_figures <- function(a, d) {
  suppressPackageStartupMessages(library(ggplot2))
  dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
  save_plot <- function(p, id, width = 8, height = 5.5) {
    ggsave(file.path("output/figures", paste0("Figure", id, ".png")), p,
           width = width, height = height, dpi = 300, bg = "white")
  }
  design <- theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "#f3f5f6"),
          legend.position = "bottom", panel.grid.major = element_line(colour = "#eceff2", linewidth = .2))
  world <- map_data("world")
  base_map <- function() {
    ggplot() + geom_polygon(data = world, aes(long, lat, group = group),
                            fill = "#e1e3e3", colour = "#aaaaaa", linewidth = .12) +
      design + labs(x = "Longitude", y = "Latitude")
  }
  europe <- function() base_map() + coord_quickmap(xlim = c(-15, 45), ylim = c(34, 72), expand = FALSE)
  pres <- a$x[a$x$pa == 1, ]
  dots <- function(dat, colour) {
    geom_point(data = dat, aes(longitude, latitude), size = .35, colour = colour, shape = 16)
  }
  east <- base_map() + coord_quickmap(xlim = c(120, 156), ylim = c(30, 57), expand = FALSE) +
    dots(a$native, "#2166ac") + ggtitle("Native East Asia")
  west <- europe() + dots(pres, "#cb4b16") + ggtitle("Invaded Europe")
  png("output/figures/Figure1.png", width = 3600, height = 1900, res = 300)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
  print(east, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(west, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
  grid::popViewport()
  dev.off()
  scores <- a$scores
  scores$region <- factor(scores$region, levels = c("East Asia", "Europe"), labels = c("Native", "Invaded"))
  pca <- a$niche[1, ]
  p <- ggplot(scores, aes(PC1, PC2, colour = region)) + geom_point(alpha = .24, size = .5) +
    stat_ellipse(linewidth = .8) + scale_colour_manual(values = c("#1A9641", "#D7191C")) +
    labs(x = sprintf("PC1 (%.1f%%)", pca$PC1_pct), y = sprintf("PC2 (%.1f%%)", pca$PC2_pct),
         colour = NULL) + design
  save_plot(p, "2")
  g <- a$grid
  points <- function(z, sz = 1.05) {
    geom_point(data = z, aes(longitude, latitude, colour = value), size = sz, shape = 15, alpha = .98)
  }
  xy <- g[c("longitude", "latitude")]
  save_plot(europe() + points(data.frame(xy, value = g$current)) +
              scale_colour_viridis_c(option = "C", limits = c(0, max(g$current)), name = "Climatic suitability"), "3", 9, 7)
  combined <- function(metric, current = FALSE) {
    z <- lapply(d$maps, function(m) m[[metric]])
    if (current) z <- c(list(Current = as.integer(g$current >= d$threshold)), z)
    bind_rows(lapply(names(z), function(s) {
      data.frame(xy, scenario = factor(s, levels = names(z)), value = z[[s]])
    }))
  }
  delta <- combined("delta")
  lim <- max(.05, unname(quantile(abs(delta$value), .98)))
  p <- europe() + points(delta) + facet_wrap(~scenario, ncol = 2) +
    scale_colour_gradient2(low = "#2166AC", mid = "#F1D76A", high = "#D95F0E",
                           limits = c(-lim, lim), oob = scales::squish, name = "Change in suitability")
  save_plot(p, "4", 11, 9)
  votes <- combined("votes")
  votes$value <- factor(votes$value, levels = -5:5)
  colours <- c("#2166AC", "#4393C3", "#92C5DE", "#BFD9EA", "#DCEAF4", "#F1D76A",
               "#FEE0C5", "#FDBB84", "#FC8D59", "#E66101", "#B35806")
  p <- europe() + points(votes) + facet_wrap(~scenario, ncol = 2) +
    scale_colour_manual(values = colours, drop = FALSE, name = "Signed model agreement",
                        guide = guide_legend(nrow = 1, override.aes = list(size = 4)))
  save_plot(p, "5", 11, 9)
  save_plot(europe() + dots(g, "#3994cc") + dots(pres, "#c44019") +
              labs(caption = "Coastal climate cells in blue and presence cells in red"), "S1", 9, 7)
  v <- d$tables$TableS3_validation_folds
  v$algorithm <- factor(v$algorithm, levels = c("GAM", "GLM", "MAXNET", "RF", "ENSEMBLE"),
                        labels = c("GAM", "GLM", "Maxnet", "Random forest", "Ensemble"))
  p <- ggplot(v, aes(algorithm, auc)) + geom_boxplot(fill = "#e6e8e8", outlier.shape = NA) +
    geom_point(position = position_jitter(width = .05, height = 0, seed = 11)) +
    labs(x = NULL, y = "Held-out AUC") + design
  save_plot(p, "S2")
  p <- ggplot(data.frame(europe = g$current, asia = a$transfer$Native_trained_suitability),
              aes(europe, asia)) + geom_point(size = .18, alpha = .08) +
    geom_abline(slope = 1, intercept = 0, linetype = 2) + coord_fixed(xlim = 0:1, ylim = 0:1) +
    labs(x = "European model", y = "East Asian model") + design
  save_plot(p, "S3", 7, 7)
  imp <- d$tables$TableS6_importance
  imp <- imp[imp$algorithm == "ENSEMBLE", ]
  dictionary <- read_data("predictors.csv")
  imp$name <- dictionary$Variable_name[match(imp$predictor, dictionary$Variable)]
  p <- ggplot(imp, aes(reorder(name, mean_delta_AUC), mean_delta_AUC)) +
    geom_col(fill = "#535f67") + geom_errorbar(aes(ymin = mean_delta_AUC - sd_delta_AUC,
      ymax = mean_delta_AUC + sd_delta_AUC), width = .15) + coord_flip() +
    labs(x = NULL, y = "Mean decrease in held-out AUC (+/- SD)") + design
  save_plot(p, "S4", 9, 5)
  pd <- a$curves
  pd$Variable <- factor(pd$Variable, levels = unique(pd$Variable))
  p <- ggplot(pd, aes(Value, Mean_suitability)) + geom_line(linewidth = .7) +
    facet_wrap(~Variable, scales = "free_x", ncol = 2) +
    labs(y = "Mean climatic suitability", x = "Temperature (°C), precipitation seasonality (%) or growing season (days)") +
    design
  save_plot(p, "S5", 9, 6)
  binary <- combined("binary", TRUE)
  binary$value <- factor(binary$value, levels = 0:1, labels = c("Below threshold", "At or above threshold"))
  p <- europe() + points(binary) + facet_wrap(~scenario, ncol = 3) +
    scale_colour_manual(values = c("#969da5", "#111111"), name = NULL)
  save_plot(p, "S6", 13, 8)
}
