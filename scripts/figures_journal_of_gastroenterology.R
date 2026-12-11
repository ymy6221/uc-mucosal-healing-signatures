# Recreate journal-formatted figures after the analysis scripts have run.
# Run from the project root: Rscript scripts/figures_journal_of_gastroenterology.R
# An optional command-line argument specifies the output folder.
library(data.table)
library(ggplot2)
library(patchwork)
args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[1] else file.path("results", "journal_figures")
dir.create(output, recursive = TRUE, showWarnings = FALSE)

# Prefer fresh analysis results. The code archive also supplies frozen summaries.
data_file <- function(group, name) {
  paths <- file.path(c("results", "reference"), group, name)
  found <- paths[file.exists(paths)]
  if (!length(found)) stop("Run the upstream analysis to create ", paths[1])
  found[1]
}
save_plot <- function(plot, stem, width, height, dpi) {
  ggplot2::ggsave(file.path(output, paste0(stem, ".tif")), plot,
                  device = ragg::agg_tiff, compression = "lzw", bg = "white",
                  width = width, height = height, units = "in", dpi = dpi)
}

# Fig. 1. Active and source-excluded signature associations.
read_summary <- function(name) {
  fread(data_file("overlap_reanalysis", paste0(name, ".csv")))
}
signature_names <- c(
  IFX_ARJS_5 = "Arijs anti-TNF 5-gene", OSM_OSMR = "OSM–OSMR",
  IL22_NEUTROPHIL_6 = "IL-22 chemokines", VDZ_NR_3 = "VDZ nonresponse stromal",
  VDZ_4 = "VDZ 4-gene", ETRO_2 = "Etrolizumab GZMA–ITGAE", VDZ_R_5 = "VDZ crypt-base"
)
signature_factor <- function(id) {
  factor(id, levels = rev(names(signature_names)), labels = rev(unname(signature_names)))
}
forest_style <- theme_classic(base_size = 8.5) +
  theme(
    plot.title = element_text(face = "bold", size = 8.6, hjust = 0),
    axis.text = element_text(colour = "#223940"),
    axis.title.x = element_text(size = 7.7, margin = margin(t = 3)),
    axis.ticks.length = grid::unit(1.4, "pt"),
    axis.line = element_line(colour = "#8A9FA5", linewidth = 0.3),
    axis.ticks = element_line(colour = "#8A9FA5", linewidth = 0.3),
    panel.grid.major.y = element_line(colour = "#E3E9E9", linewidth = 0.22),
    plot.margin = margin(4, 6, 4, 3)
  )
hide_row_labels <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
forest_panel <- function(dat, title, limits, ticks, xlabel, shade = FALSE) {
  # Fix the axis only after checking that every reported confidence interval fits.
  estimable <- dat[is.finite(or)]
  stopifnot(nrow(dat) == length(signature_names),
            setequal(dat$signature_id, names(signature_names)),
            all(is.finite(estimable$ci_low)), all(is.finite(estimable$ci_high)),
            all(estimable$ci_low >= limits[1]), all(estimable$ci_high <= limits[2]))
  p <- ggplot(dat, aes(or, signature_factor(signature_id)))
  if (shade) {
    p <- p + annotate("rect", xmin = 2/3, xmax = 1.5, ymin = -Inf, ymax = Inf,
                      fill = "#E4E9EA")
  }
  p + geom_vline(xintercept = 1, linetype = "dashed", colour = "#536B72", linewidth = 0.33) +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", width = 0.18,
                  linewidth = 0.47, colour = "#19536A", na.rm = TRUE) +
    geom_point(size = 1.75, colour = "#174659", na.rm = TRUE) +
    scale_y_discrete(drop = FALSE) +
    scale_x_log10(limits = limits, breaks = ticks, labels = as.character(ticks),
                  expand = expansion(mult = 0.035)) +
    labs(title = title, x = xlabel, y = NULL) + forest_style
}
active <- read_summary("active_meta")[scenario == "primary"]
external <- read_summary("source_excluded_meta")[scenario == "primary"]
fig1_limits <- c(0.5, 4)
fig1_ticks <- c(0.5, 1, 2, 4)
p1 <- forest_panel(active, "a  Retained active arms", fig1_limits, fig1_ticks, "Odds ratio per 1 SD")
p2 <- forest_panel(external, "b  Source populations excluded", fig1_limits, fig1_ticks, "Odds ratio per 1 SD") +
  geom_text(data = external[cohorts == 1 & !is.finite(or)],
            aes(x = 1.14, y = signature_factor(signature_id)), label = "1 cohort only",
            hjust = 0, size = 2.4, colour = "#4E6268", inherit.aes = FALSE) + hide_row_labels
save_plot(p1 + p2, "Fig1", 6.85, 6.85 * 4 / 9, 1200)

# Fig. 2. Trial-specific interactions, pooled interactions and placebo associations.
trial <- fread(data_file("review_clinical_trials", "trial_models.csv"))[model == "adjusted_complete"]
pools <- fread(data_file("review_clinical_trials", "pooled_models.csv"))[model == "adjusted_complete"]
placebo <- read_summary("placebo_meta")
# Preserve a common log scale for all interaction panels. Give placebo its own
# axis so the main-effect intervals can be read against the null at one.
interaction_limits <- c(0.11, 170)
interaction_ticks <- c(0.125, 1, 8, 32, 128)
interaction_panel <- function(d, title, shade = FALSE) {
  forest_panel(d, title, interaction_limits, interaction_ticks, "Interaction OR per 1 SD", shade)
}
panels <- list(
  interaction_panel(trial[trial == "UNIFI"], "a  UNIFI (499)"),
  interaction_panel(trial[trial == "PURSUIT-SC"], "b  PURSUIT-SC (87)") + hide_row_labels,
  interaction_panel(trial[trial == "ACT-1"], "c  ACT-1 (44)") + hide_row_labels,
  interaction_panel(pools[pool == "anti_TNF"], "d  Anti-TNF trials (131)", TRUE),
  interaction_panel(pools[pool == "all_trials"], "e  All trials (630)", TRUE) + hide_row_labels,
  forest_panel(placebo, "f  Placebo arms (225)", c(0.4, 4), c(0.5, 1, 2, 4),
               "Placebo OR per 1 SD") + hide_row_labels
)
fig2 <- wrap_plots(panels, ncol = 3, byrow = TRUE)
save_plot(fig2, "Fig2", 6.85, 6.85 * 5.6 / 10, 1200)

# Fig. 3. Published pathway estimates for all genes and after exclusion.
figure <- fread(data_file("overlap_pathways", "pathways.csv"))
order_names <- figure[variant == "full"][order(rho), display_name]
draw <- function() {
  par(mar = c(4, 12.5, 2, 1))
  plot(NA, xlim = c(-0.55, 1), ylim = c(0.3, 13), axes = FALSE,
       xlab = "Pooled Spearman correlation with PC1", ylab = "")
  axis(1, at = seq(-0.5, 1, 0.25))
  axis(2, at = seq_along(order_names), labels = order_names, las = 1, tick = FALSE, cex.axis = 0.80)
  abline(v = 0, col = "grey65", lty = 2)
  for (i in 1:2) {
    subset <- figure[variant == c("full", "overlap_excluded")[i]]
    y <- match(subset$display_name, order_names) + c(0.13,-0.13)[i]
    colour <- c("#18557A", "#B25827")[i]
    segments(subset$low, y, subset$high, y, col = colour, lwd = 1.9)
    points(subset$rho, y, pch = c(16,17)[i], col = colour)
  }
  legend("topleft", c("Full pathway", "Signature genes excluded"), pch = c(16,17),
         col = c("#18557A","#B25827"), bty = "n", cex = 0.8)
}
ragg::agg_tiff(file.path(output, "Fig3.tif"), width=8.5, height=6.8,
               units="in", res=1200, compression="lzw")
draw()
invisible(dev.off())

# Fig. 4. Descriptive cell-level UMAP scores and patient-level localization.
seed <- 20260826L
ids4 <- c("IFX_ARJS_5", "OSM_OSMR", "IL22_NEUTROPHIL_6", "VDZ_NR_3")
labels4 <- c("Arijs 5-gene", "OSM–OSMR", "IL-22 chemokines", "VDZ stromal NR")
epithelial_stromal <- c("10-Epithelial", "11-Stromal-fibroblast")

umap <- fread(data_file("cbm_upgrade", "singlecell_fine_umap.csv"))
setnames(umap, c("umap_1", "umap_2"), c("UMAP_1", "UMAP_2"))
stopifnot(all(umap$coarse_annotations_MK %in% epithelial_stromal))
short_labels <- c(
  "10A-Epithelial absorptive colonocyte" = "E: colonocyte",
  "10B-Epithelial ISC" = "E: ISC",
  "10C-Epithelial goblet" = "E: goblet",
  "10D-Epithelial TA" = "E: TA",
  "10E-Epithelial BEST4 OTOP2" = "E: BEST4 OTOP2",
  "10F-Epithelial DCS" = "E: DCS",
  "10G-Epithelial EEC" = "E: EEC",
  "10H-Epithelial Tuft" = "E: tuft",
  "10I-Epithelial-NOS" = "E: NOS",
  "11A-Pericyte" = "Pericyte",
  "11B-Stromal myofibroblasts" = "S: myofibroblasts",
  "11C-Stromal activated fibroblast" = "S: activated fibroblast",
  "11D-Stromal S2" = "S: S2", "11E-Stromal S1" = "S: S1",
  "11F-Stromal-S3" = "S: S3", "11G-Stromal S4" = "S: S4",
  "11H-Stromal-fibroblast NOS" = "S: fibroblast NOS"
)
stopifnot(all(umap$fine_annotations_MK_V4 %in% names(short_labels)))
umap[, cell_label := short_labels[fine_annotations_MK_V4]]
centres <- umap[, .(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2)), by = cell_label]
map_theme <- theme_minimal(base_size = 9) +
  theme(axis.text = element_text(size = 7, colour = "#48565C"),
        axis.title = element_text(size = 8),
        panel.grid = element_blank(),
        axis.line = element_line(colour = "#ACB8BC", linewidth = .26),
        axis.ticks = element_line(colour = "#ACB8BC", linewidth = .26),
        axis.ticks.length = grid::unit(1.5, "pt"),
        plot.title = element_text(face = "bold", size = 9.5),
        plot.margin = margin(4, 4, 3, 4))
xy_range <- function(x) range(x) + c(-1, 1) * diff(range(x)) * .08
x_lims <- xy_range(umap$UMAP_1)
y_lims <- xy_range(umap$UMAP_2)
p4a <- ggplot(umap, aes(UMAP_1, UMAP_2, colour = cell_label)) +
  geom_point(size = .19, alpha = .60) +
  ggrepel::geom_label_repel(data = centres, aes(label = cell_label),
                            size = 2.3, colour = "#172A34", fill = scales::alpha("white", .91),
                            linewidth = .14, label.padding = .10, box.padding = .38,
                            point.padding = .13, min.segment.length = 0,
                            segment.colour = "#637780", segment.size = .22,
                            force = 2.6, force_pull = .50, seed = seed,
                            max.time = Inf, max.iter = 25000, max.overlaps = Inf) +
  coord_fixed(ratio = 1, xlim = x_lims, ylim = y_lims, expand = FALSE) +
  labs(title = "a   Epithelial and stromal states",
       subtitle = "E: epithelial    S: stromal", x = "UMAP 1", y = "UMAP 2") +
  map_theme + theme(legend.position = "none", plot.subtitle = element_text(size = 8))

feature_map <- function(id, letter, label) {
  one <- umap[order(get(id))]
  bounds <- quantile(one[[id]], c(.01, .99), na.rm = TRUE, names = FALSE)
  ggplot(one, aes(UMAP_1, UMAP_2, colour = .data[[id]])) +
    geom_point(size = .19, alpha = .75) +
    scale_colour_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                           midpoint = 0, limits = bounds, oob = scales::squish,
                           breaks = bounds, labels = sprintf("%.2f", bounds)) +
    coord_fixed(ratio = 1, xlim = x_lims, ylim = y_lims, expand = FALSE) +
    labs(title = paste(letter, " ", label), x = NULL, y = NULL, colour = "Module score") +
    guides(colour = guide_colourbar(direction = "horizontal", title.position = "top",
                                      theme = theme(legend.key.width = grid::unit(25, "mm"),
                                                    legend.key.height = grid::unit(2, "mm")))) +
    map_theme +
    theme(legend.position = "bottom", legend.box.spacing = grid::unit(0, "pt"),
          legend.margin = margin(0), legend.title = element_text(size = 7.5),
          legend.text = element_text(size = 7), axis.text = element_blank(),
          axis.ticks = element_blank(), axis.line = element_blank())
}

# Restrict by BOTH annotation columns. Some cells marked as tuft in the fine
# annotation belong to a separate cycling stratum in the patient-level tests.
loc <- fread(data_file("cbm_upgrade", "singlecell_fine_localization_tests.csv"))
loc <- loc[coarse_cell_type %in% epithelial_stromal & grepl("^(10|11)", fine_cell_type) &
             signature_id %in% ids4]
stopifnot(!anyDuplicated(loc[, .(fine_cell_type, signature_id)]))
ranks <- loc[, .(best_fdr = if (any(is.finite(localization_fdr))) min(localization_fdr, na.rm = TRUE) else Inf,
                 max_signal = max(median_centered_score, na.rm = TRUE)),
             by = fine_cell_type][order(best_fdr, -max_signal, fine_cell_type)]
selected <- head(ranks, 14L)
tiles <- loc[fine_cell_type %in% selected$fine_cell_type]
stopifnot(nrow(tiles) == 14L * length(ids4),
          all(tiles[, uniqueN(n_patients), by = fine_cell_type]$V1 == 1L))
type_order <- selected[order(max_signal), fine_cell_type]
axis_labels <- tiles[, .(n = n_patients[1]), by = fine_cell_type]
axis_labels[, label := sprintf("%s (n = %d)", sub("^[0-9]+[A-Z]?-", "", fine_cell_type), n)]
tiles[, type := factor(fine_cell_type, levels = type_order)]
tiles[, sig := factor(signature_id, levels = ids4, labels = labels4)]
tiles[, mark := fcase(is.na(localization_p), "–", localization_fdr < .05, "*", default = "")]
p4f <- ggplot(tiles, aes(sig, type, fill = median_centered_score)) +
  geom_tile(colour = "white", linewidth = .42) +
  geom_text(aes(label = mark), size = 3.3, colour = "#152A35") +
  scale_y_discrete(labels = setNames(axis_labels$label, axis_labels$fine_cell_type),
                   expand = expansion(add = .5)) +
  scale_x_discrete(position = "top", expand = expansion(add = .5)) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  labs(title = "f   Patient-level pseudobulk localization",
       subtitle = "*  BH-adjusted P < 0.05      –  Not tested (<5 patients)",
       x = NULL, y = NULL, fill = "Median\ncentered score") + map_theme +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 8),
        plot.subtitle = element_text(size = 8), legend.title = element_text(size = 8),
        legend.text = element_text(size = 8))

p4b <- feature_map(ids4[1], "b", labels4[1])
p4c <- feature_map(ids4[2], "c", labels4[2])
p4d <- feature_map(ids4[3], "d", labels4[3])
p4e <- feature_map(ids4[4], "e", labels4[4])
top4 <- wrap_plots(p4a, p4b, p4c, p4d, p4e, design = "ABC\nADE", widths = c(1.7, 1, 1))
fig4 <- wrap_plots(wrap_elements(full = top4), wrap_elements(full = p4f), ncol = 1, heights = c(1.04, 1))
save_plot(fig4, "Fig4", 7.6, 7.4, 600)
