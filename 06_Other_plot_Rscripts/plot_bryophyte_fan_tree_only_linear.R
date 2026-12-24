# ============================================================
# Bryophyte-only fan timetree
# Outgroups are pruned before plotting.
# Original branch lengths are retained: no logarithmic/pseudo-log transformation.
# Non-monophyletic Other mosses / Other liverworts are coloured by tip annotation.
# Single-page, single-vector PDF export: tree + fossils + rings + linear time scale
# ============================================================

# Run from the directory containing the input tree and CSV files, or pass that
# directory as the first command-line argument:
# Rscript plot_bryophyte_fan_tree_only_linear.R /path/to/input_directory
args_cli <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args_cli) >= 1) args_cli[1] else "."
setwd(normalizePath(input_dir, mustWork = TRUE))

library(ape)
library(readr)
library(dplyr)

# ----------------------------
# Inputs
# ----------------------------
tree_file    <- "bry_allgene_allfossil_time_rename.median.tre"
anchor_file  <- "clade_anchor.csv"      # columns: clade, color, tip1, tip2
fossil_file  <- "fossil_points.csv"     # columns: id, tip1, tip2, optional size
tip_ann_file <- "tip_annotation.csv"    # columns: label, ring1, ring2, ring3

# ----------------------------
# Export
# ----------------------------
pdf_w <- 6
pdf_h <- 6

combined_pdf_file <- "bryophyte_fan_tree_only_linear.pdf"

# ----------------------------
# Global display controls
# ----------------------------
open_angle <- 180
rotate_tree_deg <- 0
invert_circular_order <- TRUE
do_ladderize <- TRUE
ladderize_right <- FALSE

# ----------------------------
# Branch display controls
# ----------------------------
branch_lwd_base  <- 0.1 #0.1
default_edge_col <- "#000000"

# ----------------------------
# Clade colour controls
# ----------------------------
# 单色 clade 上色，轻微提亮
lighten_to <- 0

# ----------------------------
# Taxon filtering
# ----------------------------
drop_outgroups <- TRUE
outgroup_group_name <- "outgroup"

# ----------------------------
# Fossil point controls
# ----------------------------
show_fossils <- TRUE
default_fossil_cex <- 0.225 #0.225
fossil_pch <- 16
fossil_col <- "#1F1F1F"

# ----------------------------
# Internal tree scale controls
# ----------------------------
show_internal_scale <- TRUE
axis_breaks_ma <- c(0, 100, 200, 300, 400, 500)
baseline_y_ratio <- -0.025
tick_len_ratio   <- 0.010
axis_cex         <- 0.2
axis_lwd         <- 0.3
axis_title_cex   <- 0.2
axis_title       <- "Time before present (Ma)"
axis_col         <- "#4A4A4A"
label_col        <- "#3F3F3F"

# ----------------------------
# Outer annotation ring controls
# ----------------------------
show_outer_rings <- TRUE

n_outer_rings <- 1
ring_gap <- 2
ring_width <- 4.5
ring_spacing <- 0.5

ring_sep_mode <- "line"   # "line" or "gap"
ring_sep_lwd <- 0.35
ring_gap_deg <- 0.18

ring_cols <- c("#C3C3C3")

ring_border <- "white"
ring_lwd <- 0.025

# ----------------------------
# Equal-width decorative rings (inside tree)
# ----------------------------
show_equal_width_rings <- TRUE
ring_unit_age_inner <- 100
ring_unit_age_outer <- 50
n_equal_rings <- 8

equal_ring_base_col <- "grey35"
equal_ring_alpha <- c(0.005, 0.1, 0.01, 0.05)
equal_ring_border <- NA
equal_ring_n <- 1400

# ============================================================
# Helpers
# ============================================================

clean_label <- function(x){
  x <- trimws(x)
  x <- gsub("\r", "", x)
  x
}

descendant_nodes <- function(tr, node){
  kids <- c(node)
  repeat{
    newkids <- tr$edge[tr$edge[,1] %in% kids, 2]
    newkids <- setdiff(newkids, kids)
    if(length(newkids) == 0) break
    kids <- c(kids, newkids)
  }
  kids
}

descendant_tip_labels <- function(tr, node){
  nodes <- descendant_nodes(tr, node)
  tip_nodes <- nodes[nodes <= ape::Ntip(tr)]
  tr$tip.label[tip_nodes]
}

# Linear mapping from divergence age (Ma) to radial distance.
# Present-day tips are at radius root_age; the ingroup root is at radius zero.
make_linear_age_to_radius <- function(root_age){
  function(age_ma){
    root_age - age_ma
  }
}

invert_tip_order <- function(tr){
  ape::rotateConstr(tr, rev(tr$tip.label))
}

lighten_color <- function(col, amount = 0.08){
  col <- as.character(col)[1]
  if(!startsWith(col, "#")) col <- paste0("#", col)
  rgbv <- grDevices::col2rgb(col) / 255
  rgb_new <- rgbv + (1 - rgbv) * amount
  rgb_new[rgb_new < 0] <- 0
  rgb_new[rgb_new > 1] <- 1
  grDevices::rgb(rgb_new[1], rgb_new[2], rgb_new[3])
}

draw_fan_ring_grey_groups <- function(pp, tree_obj, ann_df,
                                      r_inner, r_outer,
                                      fill_col = "#BDBDBD",
                                      sep_mode = c("line", "gap"),
                                      sep_col = "white",
                                      sep_lwd = 0.6,
                                      gap_deg = 0.18,
                                      border = NA,
                                      lwd = 0.2,
                                      draw_missing = FALSE) {
  
  sep_mode <- match.arg(sep_mode)
  
  ann_df$label <- clean_label(as.character(ann_df$label))
  ann_df$classify <- as.character(ann_df$classify)
  ann_df$classify[ann_df$classify %in% c("", "NA", "NaN")] <- NA
  
  ann_df <- ann_df[ann_df$label %in% tree_obj$tip.label, , drop = FALSE]
  ann_df <- ann_df[!duplicated(ann_df$label), , drop = FALSE]
  
  ann_match <- ann_df[match(tree_obj$tip.label, ann_df$label), , drop = FALSE]
  cls <- ann_match$classify
  
  ntip <- length(tree_obj$tip.label)
  x <- pp$xx[1:ntip]
  y <- pp$yy[1:ntip]
  
  theta <- atan2(y, x)
  theta[theta < 0] <- theta[theta < 0] + 2*pi
  
  ord <- order(theta)
  theta_ord <- theta[ord]
  cls_ord   <- cls[ord]
  
  mids <- numeric(length(theta_ord) - 1)
  if(length(mids) > 0){
    mids <- (theta_ord[-1] + theta_ord[-length(theta_ord)]) / 2
  }
  
  left  <- numeric(length(theta_ord))
  right <- numeric(length(theta_ord))
  
  if(length(theta_ord) == 1){
    left  <- theta_ord - pi
    right <- theta_ord + pi
  } else {
    left[1] <- theta_ord[1] - (theta_ord[2] - theta_ord[1]) / 2
    right[length(theta_ord)] <- theta_ord[length(theta_ord)] +
      (theta_ord[length(theta_ord)] - theta_ord[length(theta_ord)-1]) / 2
    
    if(length(theta_ord) > 2){
      left[2:length(theta_ord)] <- mids
      right[1:(length(theta_ord)-1)] <- mids
    } else {
      left[2]  <- mids[1]
      right[1] <- mids[1]
    }
    
    if(length(theta_ord) > 2){
      left[1] <- theta_ord[1] - (mids[1] - theta_ord[1])
      right[length(theta_ord)] <- theta_ord[length(theta_ord)] +
        (theta_ord[length(theta_ord)] - mids[length(mids)])
    }
  }
  
  runs <- rle(ifelse(is.na(cls_ord), "__NA__", cls_ord))
  ends <- cumsum(runs$lengths)
  starts <- c(1, head(ends, -1) + 1)
  
  gap_rad <- gap_deg * pi / 180
  
  for(i in seq_along(starts)){
    i1 <- starts[i]
    i2 <- ends[i]
    g  <- runs$values[i]
    
    if(g == "__NA__" && !draw_missing) next
    
    lft <- left[i1]
    rgt <- right[i2]
    
    if(sep_mode == "gap"){
      lft <- lft + gap_rad
      rgt <- rgt - gap_rad
      if(rgt <= lft) next
    }
    
    th_seq <- seq(lft, rgt, length.out = 80)
    
    x_outer <- r_outer * cos(th_seq)
    y_outer <- r_outer * sin(th_seq)
    x_inner <- r_inner * cos(rev(th_seq))
    y_inner <- r_inner * sin(rev(th_seq))
    
    polygon(
      x = c(x_outer, x_inner),
      y = c(y_outer, y_inner),
      col = fill_col,
      border = border,
      lwd = lwd
    )
    
    if(sep_mode == "line"){
      if(i > 1){
        thb <- lft
        segments(
          x0 = r_inner * cos(thb),
          y0 = r_inner * sin(thb),
          x1 = r_outer * cos(thb),
          y1 = r_outer * sin(thb),
          col = sep_col,
          lwd = sep_lwd
        )
      }
    }
  }
}

draw_fan_age_band_simple <- function(r_inner, r_outer,
                                     rotate_tree_deg = 0,
                                     open_angle = 0,
                                     col = grDevices::adjustcolor("grey70", alpha.f = 0.05),
                                     border = NA,
                                     n = 1200,
                                     offset_deg = 0){
  
  # fan 图实际保留的角度区间
  th <- seq(open_angle / 2,
            360 - open_angle / 2,
            length.out = n)
  
  # 再整体旋转
  th <- (th + rotate_tree_deg + offset_deg - 90) * pi / 180
  
  x_outer <- r_outer * cos(th)
  y_outer <- r_outer * sin(th)
  x_inner <- r_inner * cos(rev(th))
  y_inner <- r_inner * sin(rev(th))
  
  polygon(
    x = c(x_outer, x_inner),
    y = c(y_outer, y_inner),
    col = col,
    border = border
  )
}

# ============================================================
# 1) Read tree and tip annotations
# ============================================================

tree <- ape::read.tree(tree_file)
tree$tip.label <- clean_label(tree$tip.label)

tip_ann <- read_csv(tip_ann_file, show_col_types = FALSE)
need_cols <- c("label", "ring1", "ring2", "ring3")
miss_cols <- setdiff(need_cols, names(tip_ann))
if(length(miss_cols) > 0){
  stop("tip_annotation.csv is missing columns: ", paste(miss_cols, collapse = ", "))
}
tip_ann$label <- clean_label(as.character(tip_ann$label))
tip_ann$ring1 <- trimws(as.character(tip_ann$ring1))
tip_ann$ring1[tip_ann$ring1 %in% c("", "NA", "NaN")] <- NA_character_

if(anyDuplicated(tip_ann$label)){
  stop("Duplicated tip labels found in tip_annotation.csv")
}

# ============================================================
# 2) Prune outgroups and retain original branch lengths
# ============================================================

if(drop_outgroups){
  outgroup_tips <- tip_ann$label[
    !is.na(tip_ann$ring1) &
    tolower(tip_ann$ring1) == tolower(outgroup_group_name)
  ]

  if(length(outgroup_tips) == 0){
    stop("No outgroup tips were identified in tip_annotation.csv.")
  }

  missing_outgroups <- setdiff(outgroup_tips, tree$tip.label)
  if(length(missing_outgroups) > 0){
    stop("Outgroup labels absent from tree: ",
         paste(head(missing_outgroups, 20), collapse = ", "))
  }

  tree_plot <- ape::drop.tip(
    tree,
    tip = outgroup_tips,
    trim.internal = TRUE,
    rooted = TRUE,
    collapse.singles = TRUE
  )

  # Exclude any residual stem above the MRCA of retained bryophyte tips.
  tree_plot$root.edge <- NULL

  cat("Pruned outgroup tips:", length(outgroup_tips), "\n")
  cat("Retained bryophyte tips:", ape::Ntip(tree_plot), "\n")
} else {
  tree_plot <- tree
}

# Do not transform edge lengths: use the original median-tree branch lengths.
tree_plot$root.edge <- NULL
depth <- ape::node.depth.edgelength(tree_plot)
root_age <- max(depth, na.rm = TRUE)

if(any(!is.finite(tree_plot$edge.length)) || any(tree_plot$edge.length < 0)){
  stop("Tree contains missing, non-finite, or negative branch lengths.")
}

tip_depth <- depth[seq_len(ape::Ntip(tree_plot))]
if(diff(range(tip_depth)) > 1e-5){
  warning("The pruned tree is not strictly ultrametric; radial tip distances will differ.")
}

cat("Ingroup root age (Ma):", sprintf("%.6f", root_age), "\n")
cat("Branch lengths transformed: NO (original branch lengths retained)\n")

# ============================================================
# 3) Optional reordering
# ============================================================

if(invert_circular_order){
  tree_plot <- invert_tip_order(tree_plot)
}

if(do_ladderize){
  tree_plot <- ape::ladderize(tree_plot, right = ladderize_right)
}

# ============================================================
# 4) Read anchor clades and assign clade-wise single colours
#    Non-monophyletic categories are coloured only on branches whose
#    descendant tips all belong to that category.
# ============================================================

anc <- read_csv(anchor_file, show_col_types = FALSE)
stopifnot(all(c("clade","color","tip1","tip2") %in% names(anc)))

anc$clade <- trimws(as.character(anc$clade))
anc$color <- trimws(as.character(anc$color))
anc$tip1 <- clean_label(anc$tip1)
anc$tip2 <- clean_label(anc$tip2)

ann_match <- tip_ann[match(tree_plot$tip.label, tip_ann$label), , drop = FALSE]
if(anyNA(ann_match$ring1)){
  missing_labels <- tree_plot$tip.label[is.na(ann_match$ring1)]
  stop("Missing ring1 classification for tree tips: ",
       paste(head(missing_labels, 20), collapse = ", "))
}
if(any(!tree_plot$tip.label %in% tip_ann$label)){
  missing_labels <- setdiff(tree_plot$tip.label, tip_ann$label)
  stop("Tree tips absent from tip_annotation.csv: ",
       paste(head(missing_labels, 20), collapse = ", "))
}

# Match annotation group names to the colour definitions in clade_anchor.csv.
anchor_groups <- unique(anc$clade)
annotation_groups <- unique(ann_match$ring1)
missing_colours <- setdiff(annotation_groups, anchor_groups)
if(length(missing_colours) > 0){
  stop("No colour defined in clade_anchor.csv for ring1 group(s): ",
       paste(missing_colours, collapse = ", "))
}

edge_col <- rep(default_edge_col, nrow(tree_plot$edge))
edge_assigned <- rep(FALSE, nrow(tree_plot$edge))

# First colour the explicitly anchored clades. The two 'Other' groups are
# deliberately skipped here because their full tip sets are not monophyletic.
nonmonophyletic_groups <- c("Other mosses", "Other liverworts")
for(i in seq_len(nrow(anc))){

  clade_name <- anc$clade[i]
  if(clade_name %in% c(nonmonophyletic_groups, outgroup_group_name)) next

  a <- anc$tip1[i]
  b <- anc$tip2[i]
  base_col <- anc$color[i]

  if(!(a %in% tree_plot$tip.label) || !(b %in% tree_plot$tip.label)){
    warning(paste("Anchor tips not in tree:", a, b))
    next
  }

  m <- ape::getMRCA(tree_plot, c(a, b))
  if(is.na(m)){
    warning(paste("MRCA not found for:", a, b))
    next
  }

  desc_labels <- descendant_tip_labels(tree_plot, m)
  desc_groups <- unique(ann_match$ring1[match(desc_labels, ann_match$label)])
  if(length(desc_groups) != 1 || desc_groups[1] != clade_name){
    warning("Anchor for '", clade_name,
            "' does not define a pure ring1 group; this anchor was skipped.")
    next
  }

  kids <- descendant_nodes(tree_plot, m)
  idx <- which(tree_plot$edge[,2] %in% kids)
  if(length(idx) == 0) next

  clade_col <- lighten_color(base_col, amount = lighten_to)
  edge_col[idx] <- clade_col
  edge_assigned[idx] <- TRUE
}

# Then colour any still-unassigned branch whose complete descendant set
# belongs to a single ring1 group. This recovers the scattered lineages of
# Other mosses and Other liverworts without colouring mixed ancestral branches.
# It also colours any additional pure descendant subclades represented in the annotations.
for(i in seq_len(nrow(tree_plot$edge))){
  if(edge_assigned[i]) next

  child_node <- tree_plot$edge[i, 2]
  desc_labels <- descendant_tip_labels(tree_plot, child_node)
  desc_groups <- unique(ann_match$ring1[match(desc_labels, ann_match$label)])

  if(length(desc_groups) == 1 && !is.na(desc_groups[1]) &&
     desc_groups[1] %in% anchor_groups){
    group_name <- desc_groups[1]
    base_col <- anc$color[match(group_name, anc$clade)]
    edge_col[i] <- lighten_color(base_col, amount = lighten_to)
    edge_assigned[i] <- TRUE
  }
}

cat("\n========== BRANCH COLOURING SUMMARY ==========\n")
for(g in annotation_groups){
  n_tips <- sum(ann_match$ring1 == g)
  g_col <- lighten_color(anc$color[match(g, anc$clade)], amount = lighten_to)
  n_edges <- sum(edge_assigned & edge_col == g_col)
  cat(sprintf("%-20s tips=%3d  coloured_edges=%3d  colour=%s\n",
              g, n_tips, n_edges, g_col))
}
cat("Unassigned/mixed-descendant edges retained in default colour:",
    sum(!edge_assigned), "\n")

# ============================================================
# 5) Fossil points
# ============================================================

fossil_pts <- NULL
if(show_fossils && file.exists(fossil_file)){
  
  fossil_df <- read_csv(fossil_file, show_col_types = FALSE) %>%
    mutate(
      tip1 = clean_label(tip1),
      tip2 = clean_label(tip2)
    )

  fossil_missing <- setdiff(unique(c(fossil_df$tip1, fossil_df$tip2)), tree_plot$tip.label)
  if(length(fossil_missing) > 0){
    stop("Fossil-point tip(s) are absent after outgroup pruning: ",
         paste(head(fossil_missing, 20), collapse = ", "))
  }
  
  if(!("id" %in% names(fossil_df))){
    fossil_df$id <- paste0("F", seq_len(nrow(fossil_df)))
  }
  if(!("size" %in% names(fossil_df))){
    fossil_df$size <- default_fossil_cex
  }
  
  fossil_df <- fossil_df %>%
    rowwise() %>%
    mutate(node = ape::getMRCA(tree_plot, c(tip1, tip2))) %>%
    ungroup()
  
  bad_fossil <- fossil_df %>% filter(is.na(node))
  if(nrow(bad_fossil) > 0){
    warning("Fossil MRCA not found for ids: ", paste(bad_fossil$id, collapse = ", "))
  }
  
  fossil_pts <- fossil_df %>% filter(!is.na(node))
}

# ============================================================
# 6) Geometry prep
# ============================================================

tip_radius <- max(ape::node.depth.edgelength(tree_plot), na.rm = TRUE)
age_to_radius <- make_linear_age_to_radius(root_age = root_age)

ring_unit_width <- abs(age_to_radius(ring_unit_age_outer) - age_to_radius(ring_unit_age_inner))

if(length(equal_ring_alpha) < n_equal_rings){
  equal_ring_alpha <- c(
    equal_ring_alpha,
    rep(tail(equal_ring_alpha, 1), n_equal_rings - length(equal_ring_alpha))
  )
}
if(length(equal_ring_alpha) > n_equal_rings){
  equal_ring_alpha <- equal_ring_alpha[1:n_equal_rings]
}

max_ring_radius <- tip_radius + ring_gap + n_outer_rings * ring_width + (n_outer_rings - 1) * ring_spacing
xlim_all <- c(-max_ring_radius * 1.05, max_ring_radius * 1.05)
ylim_all <- c(-max_ring_radius * 1.05, max_ring_radius * 1.05)

# ============================================================
# 7) Temporary device to get exact plot coordinates
# ============================================================

tmp_pdf <- tempfile(fileext = ".pdf")
cairo_pdf(tmp_pdf, width = pdf_w, height = pdf_h, bg = "transparent")

par(
  mar   = c(0, 0, 0, 0),
  bg    = NA,
  lend  = "round",
  ljoin = "mitre"
)

ape::plot.phylo(
  tree_plot,
  type            = "fan",
  use.edge.length = TRUE,
  show.tip.label  = FALSE,
  edge.color      = NA,
  edge.width      = 0,
  no.margin       = TRUE,
  open.angle      = open_angle,
  rotate.tree     = rotate_tree_deg,
  cex             = 0.2,
  x.lim           = xlim_all,
  y.lim           = ylim_all
)

pp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
dev.off()
unlink(tmp_pdf)

r_tip_outer <- max(sqrt(pp$xx[1:Ntip(tree_plot)]^2 + pp$yy[1:Ntip(tree_plot)]^2))

# ============================================================
# 8) SINGLE-PDF EXPORT
#    Draw the tree first, then add the annotation overlays on the same
#    graphics device. This reproduces the intended stacking order of the
#    former two-PDF workflow while keeping everything in one vector PDF.
# ============================================================

cairo_pdf(
  filename = combined_pdf_file,
  width    = pdf_w,
  height   = pdf_h,
  bg       = "transparent"
)

par(
  mar   = c(0, 0, 0, 0),
  bg    = NA,
  lend  = "round",
  ljoin = "round"
)

# ------------------------------------------------------------
# 8a) Tree branches
# ------------------------------------------------------------
ape::plot.phylo(
  tree_plot,
  type            = "fan",
  use.edge.length = TRUE,
  show.tip.label  = FALSE,
  edge.color      = edge_col,
  edge.width      = branch_lwd_base,
  no.margin       = TRUE,
  open.angle      = open_angle,
  rotate.tree     = rotate_tree_deg,
  cex             = 0.2,
  x.lim            = xlim_all,
  y.lim            = ylim_all
)

pp_tree <- get("last_plot.phylo", envir = .PlotPhyloEnv)

# ------------------------------------------------------------
# 8b) Fossil points
# ------------------------------------------------------------
if(!is.null(fossil_pts) && nrow(fossil_pts) > 0){
  points(
    pp_tree$xx[fossil_pts$node],
    pp_tree$yy[fossil_pts$node],
    pch = fossil_pch,
    col = fossil_col,
    cex = fossil_pts$size
  )
}

# ------------------------------------------------------------
# 8c) Equal-width decorative rings inside the tree
# ------------------------------------------------------------
if(show_equal_width_rings){
  for(i in seq_len(n_equal_rings)){

    r_outer_i <- tip_radius - (i - 1) * ring_unit_width
    r_inner_i <- tip_radius - i * ring_unit_width

    if(r_outer_i <= 0) next
    if(r_inner_i < 0) r_inner_i <- 0

    draw_fan_age_band_simple(
      r_inner         = r_inner_i,
      r_outer         = r_outer_i,
      rotate_tree_deg = rotate_tree_deg,
      open_angle      = open_angle,
      col             = grDevices::adjustcolor(equal_ring_base_col, alpha.f = equal_ring_alpha[i]),
      border          = equal_ring_border,
      n               = equal_ring_n
    )
  }
}

# ------------------------------------------------------------
# 8d) White 0-Ma boundary
# ------------------------------------------------------------
symbols(
  0, 0,
  circles = r_tip_outer * 1.003,
  inches  = FALSE,
  add     = TRUE,
  fg      = "white",
  lwd     = 0.35,
  bg      = NA
)

# ------------------------------------------------------------
# 8e) Outer annotation ring(s)
# ------------------------------------------------------------
if(show_outer_rings && file.exists(tip_ann_file)){

  tip_ann[tip_ann == ""] <- NA

  ring_list <- list(
    tip_ann %>% select(label, classify = ring1),
    tip_ann %>% select(label, classify = ring2),
    tip_ann %>% select(label, classify = ring3)
  )

  for(i in seq_len(n_outer_rings)){

    r_inner_i <- tip_radius + ring_gap + (i - 1) * (ring_width + ring_spacing)
    r_outer_i <- r_inner_i + ring_width

    draw_fan_ring_grey_groups(
      pp           = pp_tree,
      tree_obj     = tree_plot,
      ann_df       = ring_list[[i]],
      r_inner      = r_inner_i,
      r_outer      = r_outer_i,
      fill_col     = ring_cols[i],
      sep_mode     = ring_sep_mode,
      sep_col      = "white",
      sep_lwd      = ring_sep_lwd,
      gap_deg      = ring_gap_deg,
      border       = ring_border,
      lwd          = ring_lwd,
      draw_missing = FALSE
    )
  }
}

# ------------------------------------------------------------
# 8f) Internal time scale
# ------------------------------------------------------------
if(show_internal_scale){

  axis_breaks_ma <- axis_breaks_ma[axis_breaks_ma >= 0 & axis_breaks_ma <= root_age]
  if(!0 %in% axis_breaks_ma){
    axis_breaks_ma <- sort(unique(c(0, axis_breaks_ma)))
  }

  r_break <- age_to_radius(axis_breaks_ma)

  baseline_y <- tip_radius * baseline_y_ratio
  tick_len   <- tip_radius * tick_len_ratio

  segments(
    x0 = min(r_break),
    y0 = baseline_y,
    x1 = max(r_break),
    y1 = baseline_y,
    lwd = axis_lwd,
    col = axis_col
  )

  segments(
    x0 = r_break,
    y0 = baseline_y,
    x1 = r_break,
    y1 = baseline_y + tick_len,
    lwd = axis_lwd,
    col = axis_col
  )

  text(
    x = r_break,
    y = baseline_y - tick_len * 0.9,
    labels = axis_breaks_ma,
    cex = axis_cex,
    xpd = TRUE,
    col = label_col
  )

  text(
    x = mean(range(r_break)),
    y = baseline_y - tick_len * 2.2,
    labels = axis_title,
    cex = axis_title_cex,
    xpd = TRUE,
    col = label_col
  )
}

dev.off()
cat("Saved combined vector PDF:", combined_pdf_file, "\n")
cat("Tips plotted:", ape::Ntip(tree_plot), "\n")
cat("Time scale: linear; original branch lengths retained.\n")
