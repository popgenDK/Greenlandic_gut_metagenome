# ====================================
# ====== base R lightning Plot functions
# ====================================

colpal <- rev(c("#b2182b","#ef8a62","#fddbc7","#d1e5f0","#67a9cf","#2166ac")) # blue is low, red is high

empty_plot <- function(...) {
    plot(1,1,col='transparent', axes=F, xlab='', ylab='', ...)
}

draw_circle <- function(center = c(0,0), radius = 1, npoints = 100, ...) {
  theta <- seq(0, 2*pi, length.out = npoints)
  x_range <- center[1] + radius * cos(theta)
  y <- center[2] + radius * sin(theta)
  lines(x_range, y, ...)  # or use polygon(x_range, y, border = ..., col = NA) for just the outline
}

adjust_label_pos <- function(label_data, offset_x = 0.05, offset_y = 0.05, inner=FALSE, text_pad = 0.01){
  if (nrow(label_data) == 0) return(label_data)
  if (! all(c("node_x", "node_y", "label_text_width", "label_text_height") %in% colnames(label_data))){
    print(paste0("Please check your input data. Required columns are: ", paste(c("node_x", "node_y", "label_text_width", "label_text_height"), collapse=", ")), quote=FALSE)
    return(label_data)
  }
  txt_direct <- ifelse(inner, -1, 1)
  label_data$side_x <- ifelse(label_data$node_x >= 0, 1, -1)
  label_data$side_y <- ifelse(label_data$node_y >= 0, 1, -1)

  label_data <- label_data[order(label_data$side_x, label_data$side_y, label_data$side_y * label_data$node_y, decreasing = FALSE), ]
  label_data$label_x <- label_data$node_x + txt_direct * label_data$side_x * (label_data$label_text_width/2 + offset_x)
  # adjust the label y for x_range-positive (right side) and x_range-negative (left side) of the plot separately
  label_data <- do.call("rbind", lapply(c(-1, 1), function(sidex){
    label_data_s <- label_data[label_data$side_x == sidex, ]
    if(nrow(label_data_s) > 0){
      label_data_s$label_y <- label_data_s$node_y - txt_direct * label_data_s$side_y * offset_y
      if(nrow(label_data_s) > 1){
        # move label y to make sure there is no overlap on y axis
        for(i in 2:nrow(label_data_s)){
          side_diff <- label_data_s$label_y[i] - label_data_s$side_y[i] * (label_data_s$label_text_height[i]/2 + text_pad) - label_data_s$label_y[i-1] - label_data_s$side_y[i-1] * (label_data_s$label_text_height[i-1]/2 + text_pad)
          if ((side_diff * label_data_s$side_y[i]) < 0){
            label_data_s$label_y[i] <- label_data_s$label_y[i] - side_diff
          }
        }
      }
    }
    label_data_s
  }))
  label_data
  # additional output columns: side_x, side_y, label_x, label_y
}

draw_label <- function(label_data, offset_x = 0.05, offset_y = 0.05, text_cex=2, box_pad = 0.01, inner = FALSE, connect_lwd = 1, connect_lty = 1, rect_lty = NA, rect_lwd = 1, label_font=1, label_bg_col = NA){
  if (nrow(label_data) == 0) return(NULL)
  if (! all(c("node_x", "node_y", "label_text_width", "label_text_height", "label_text") %in% colnames(label_data))){
    print(paste0("Please check your input data. Required columns are: ", paste(c("node_x", "node_y", "label_text_width", "label_text_height", "label_text"), collapse=", ")), quote=FALSE)
    return(NULL)
  }
  label_data <- adjust_label_pos(label_data, offset_x = offset_x, offset_y = offset_y, inner=inner, text_pad = box_pad) # additional output columns: side_x, side_y, label_x, label_y
  label_direct <- ifelse(inner, -1, 1)
  
  b_xleft <- label_data$label_x - label_data$label_text_width/2 - box_pad
  b_xright <- label_data$label_x + label_data$label_text_width/2 + box_pad
  b_ytop <- label_data$label_y + label_data$label_text_height/2 + box_pad
  b_ybottom <- label_data$label_y - label_data$label_text_height/2 - box_pad
  b_xanchor <- ifelse(label_data$side_x * label_direct ==1, b_xleft, b_xright)
  b_yanchor <- (b_ytop + b_ybottom) / 2#ifelse(label_data$side_y * label_direct ==1, b_ytop, b_ybottom) + label_data$label_text_height/2
  segments(label_data$node_x, label_data$node_y, b_xanchor, b_yanchor, lwd = connect_lwd, lty = connect_lty, col="black")
  if (!is.na(rect_lty)){
    rect(b_xleft, b_ybottom, b_xright, b_ytop, border = "black", col=label_bg_col, lwd = rect_lwd, lty = rect_lty, xpd=TRUE)
  }
  text(label_data$label_x, label_data$label_y, label_data$label_text, cex=text_cex, font=label_font, xpd=TRUE)
}

draw_circle_tree <- function(treedata, margin=1, 
  circle_col="#6d6d6d", circle_lty=2, circle_lwd=1, plot_circle = TRUE,
  edge_col = "black", edge_width = 1,
  node_pch = 16, node_col = "black", node_size = 1, radius_scale = 1
  ){
  if(! all(c("rank", "node", "parent", "node_x", "node_y") %in% colnames(treedata))){
    print(paste0("Please check your input data. Required columns are: ", paste(c("rank", "node", "parent", "node_x", "node_y"), collapse=", ")), quote=FALSE)
    return(NULL)
  }
  if(! all(treedata$parent %in% treedata$node)){
    print(paste0("Missing \"parent\" node. Not all \"parent\" are in \"node\" data."), quote=FALSE)
    return(NULL)
  }
  if(! is.numeric(treedata$rank)) {
    print(paste0("\"rank\" should be numberic."), quote=FALSE)
    return(NULL)
  }
  if(! any(treedata$rank==0)){
    print(paste0("Missing root rank (rank 0)."), quote=FALSE)
    return(NULL)
  }
  # Set plot limits: add a margin beyond the maximum rank.
  rmax <- max(treedata$rank)
  coord_lim <- rmax + margin

  # Start with an empty plot.
  plot(NA, NA, xlim = c(-coord_lim, coord_lim), ylim = c(-coord_lim, coord_lim), asp = 1,
        axes = FALSE, xlab = "", ylab = "", main = "")
  # draw circular rank line
  if (plot_circle){
  for(r in 1:rmax) {
    draw_circle(center = c(0, 0), radius = r * radius_scale, lty = circle_lty, lwd = circle_lwd, col = circle_col)
  }
  }
  # ====== Draw edges
  # For every node (except the root) draw a line from its parent to the node.
  children <- treedata[treedata$rank!=0, c("node", "parent", "node_x", "node_y")]
  if(length(edge_col) == nrow(treedata)){ edge_col <- edge_col[treedata$rank!=0] }
  if(length(edge_width) == nrow(treedata)){ edge_width <- edge_width[treedata$rank!=0] }

  parents <- treedata[match(children$parent, treedata$node), c("node_x", "node_y")]
  segments(x0=parents$node_x, y0=parents$node_y, x1=children$node_x, y1=children$node_y, lwd = edge_width, col = edge_col)

#  for(i in 1:nrow(treedata)) {
#
#    if(treedata$rank[i] != 0) {
#      parent_node <- treedata$parent[i]
#      parent_row <- treedata[treedata$node == parent_node, ]
#      segments(x0 = parent_row$node_x, y0 = parent_row$node_y,
#                x1 = treedata$node_x[i], y1 = treedata$node_y[i],
#                lwd = treedata$ewidth[i]*edge_width_scale, col = edge_col)
#    }
#  }
  # ====== Draw nodes
  # Here we scale the point size by nsize (adjust divisor as needed).
  points(treedata$node_x, treedata$node_y, pch = node_pch, col = node_col, cex = node_size)
}


tree_node_position <- function(indf, rotate = 0, coord_scale=1, save_node_pos = FALSE, node_pos_file = "tree_node_positions.tsv", load_node_pos = FALSE){
  if(! all(c("rank", "node", "parent") %in% colnames(indf))){
    cat(paste0("[ERROR] Please check your input data. Required columns are: ", paste(c("rank", "node", "parent"), collapse=", "), ".\n"))
    return(indf)
  }
  if(! all(indf$parent %in% indf$node)){
    cat(paste0("[ERROR] Missing \"parent\" node. Not all \"parent\" are in \"node\" data.\n"))
    return(indf)
  }
  if(! is.numeric(indf$rank)) {
    cat(paste0("[ERROR] \"rank\" should be numberic.\n"))
    return(indf)
  }
  if(! any(indf$rank==0)){
    cat(paste0("[ERROR] Missing root rank (rank==0).\n"))
    return(indf)
  }
  # Build a children list: for each parent, list its children.
  # (This list maps a parent's name to the vector of its child node names.)
  df_tree <- indf[indf$node != indf$parent, ]
  children <- split(df_tree$node, df_tree$parent)

  # Global variables to hold the DFS order and node order ranges.
  order_counter <- 1
  node_range <- list()

  # To avoid edge crossings we use a depth-first search (DFS) so that all leaves (rank 3 nodes)
  # get an order index. Then, for every non-leaf node, we assign an angle based on the
  # average (midpoint) of the order indices of all descendant leaves.
  #
  # Input dataframe contains columns: node, parent nsize, ewidth, rank, labeled 
  #
  # Note: We must remove the self-loop for the root node (its parent is "root").

  # Create a subset that excludes the self-loop row (node==parent)

  # DFS function that recursively processes the tree.
  dfs <- function(node, indf_bak) {
    # If the node has no children, it is a leaf:
    if (!(node %in% names(children))) {
      node_range[[node]] <<- c(order_counter, order_counter)
      order_counter <<- order_counter + 1
      return(node_range[[node]])
    } else {
      # Order children consistently (here, alphabetical order)
      #child_nodes <- sort(children[[node]])
      child_nodes <- children[[node]][order(indf_bak$estimate[match(children[[node]], indf_bak$node)])]
      orders <- c()
      for (child in child_nodes) {
        child_range <- dfs(child, indf_bak)
        orders <- c(orders, child_range)
      }
      # The node's range is the min and max of its descendant leaves.
      node_range[[node]] <<- c(min(orders), max(orders))
      return(node_range[[node]])
    }
  }
 
  if (!load_node_pos) {
  # Start DFS at the root node.
  dfs(indf$node[indf$rank==0], indf_bak=indf)

  # Total number of leaves (rank 3 nodes)
  total_leaves <- order_counter - 1
  # Compute angle for each node from its DFS order range.
  # We map the midpoint of a node's [min, max] leaf order to an angle.
  angle_vec <- sapply(names(node_range), function(nm) {
    rng <- node_range[[nm]]
    avg_order <- (rng[1] + rng[2]) / 2
    # Map to angle between 0 and 2*pi
    (avg_order - 0.5) / total_leaves * 2 * pi
  })
  } else {
        angle_vec <- readRDS(node_pos_file)
  }
  if (save_node_pos) {
    saveRDS(angle_vec, file = node_pos_file)
  }
  # Merge computed angles into df (for nodes not in our DFS tree, use NA)
  indf$angle <- angle_vec[as.character(indf$node)]
  # ====== Compute Cartesian Coordinates
  # The radial distance is set equal to the node rank (you can adjust scaling as needed).
  indf$node_x <- indf$rank * cos(indf$angle + rotate) * coord_scale
  indf$node_y <- indf$rank * sin(indf$angle + rotate) * coord_scale
  indf
  # addition columns in output dataframe: node_x, node_y
}

scale_size_continuous <- function(values, vrange = c(0, 1)){
  vrange[1] + (values-min(values))/(max(values) - min(values))*(vrange[2] - vrange[1])
}

trunc_cut <- function(values, breaks = c(-1, 0, 1)) {
  breaks <- breaks[order(breaks, decreasing = FALSE)]
  values[values<breaks[1]] <- breaks[1]
  values[values>breaks[length(breaks)]] <- breaks[length(breaks)]
  cut(values, breaks=breaks, include.lowest=TRUE)
}


draw_col_legend <- function(color_values, color_ticks=c(0, 1), title="Colors", horiz=TRUE, title_cex=3, tick_cex=3, tick_srt=0, tick_xoffset=0, tick_yoffset=0) {
  n_color <- length(color_values)
  if(length(color_ticks) == n_color){
    tick_coord <- 1:n_color - 0.5
  } else{
    tick_coord <- n_color * seq(0, 1, 1/(length(color_ticks)-1))
  }

  if (horiz) {
    ylim <- c(0, 1.1)
    xlim <- c(0, n_color)
    plot(1,1,col='transparent', axes=F, xlab='', ylab='', xlim=xlim, ylim=ylim)

    rect(0, 0.3, n_color, 1, col=NA, border="black")
    rect(seq(0, n_color-1, length.out = n_color), 0.3,
        seq(1, n_color, length.out = n_color), 1,
        col = color_values, border = NA)
    #segments(tick_coord, 0.3, tick_coord,0+tick_yoffset*0.8, lwd=1)
    text(tick_coord+tick_xoffset, 0+tick_yoffset+0.1,
        labels = color_ticks, adj = c(0.5, 1), cex=tick_cex, srt=tick_srt, xpd=TRUE)
    mtext(title, 3, line=-0.1, cex=title_cex, xpd=TRUE)
  } else {
    xlim <- c(0, 1.1)
    ylim <- c(0, n_color)
    plot(1,1,col='transparent', axes=F, xlab='', ylab='', xlim=xlim, ylim=ylim)

    rect(0, 0, 1, n_color, col=NA, border="black")
    rect(0, seq(0, n_color-1, length.out = n_color),
        1, seq(1, n_color, length.out = n_color),
        col = color_values, border = NA)
    segments(1, tick_coord, 1+tick_xoffset*0.8, tick_coord, lwd=1)
    text(1+tick_xoffset, tick_coord+tick_yoffset, labels = color_ticks, adj = c(0, 0.5), cex=tick_cex, srt=tick_srt, xpd=TRUE)
    mtext(title, 3, line=-0.1, cex=title_cex, xpd = TRUE)
  }
}


draw_size_legend <- function(size_legend, size_label=c(), title="Size", horiz=TRUE, title_cex=3, label_cex=3, label_srt=0, label_xoffset = 0, label_yoffset = 0){
  #size_label <- c(0.0005, 0.005, 0.05, 0.5, 1)
  #size_legend <- scale_size_continuous(size_label, vrange = c(1, 4))
  if (length(size_label) != length(size_legend)){
    print("size label doesn't match the number of size_legend")
    return(NULL)
  }
  # Number of items
  n_size <- length(size_legend)
  
  if (horiz) {
    x <- seq(1, n_size)
    y <- rep(0.5, n_size)
    xlim <- range(x) + c(-0.5, 0.5)
    ylim <- c(0, 1) 
  } else {
    x <- rep(0.5, n_size)
    y <- seq(n_size, 1)
    ylim <- range(y) + c(-0.5, 0.5)
    xlim <- c(0, 1)
  }
  plot(1,1,col='transparent', axes=F, xlab='', ylab='', xlim = xlim, ylim = ylim)
  points(x, y, cex = size_legend, pch = 19)
  if(horiz){
    text(x + label_xoffset, y + label_yoffset, labels = size_label, adj = c(0.5, 0), cex=label_cex, xpd=TRUE, srt=label_srt)
  } else{
    text(x + label_xoffset, y + label_yoffset, labels = size_label, adj = c(0, 0.5), cex=label_cex, xpd=TRUE, srt=label_srt)
  }
  mtext(title, side=3, line=-0.1, cex=title_cex, xpd=TRUE)
}

create_interpolated_color_list <- function(colors, n = 100) {
  # Validate input
  if (!is.character(colors) || length(colors) < 2) {
    stop("Input 'colors' must be a character vector with at least two colors.")
  }
  if (!is.numeric(n) || n <= 0 || n != as.integer(n)) {
    stop("'n' must be a positive integer specifying number of colors to generate.")
  }
  # Create color interpolation function
  palette_func <- grDevices::colorRampPalette(colors)
  # Generate interpolated colors
  interpolated_colors <- palette_func(n)
  # Return as named list (optional naming: color1, color2, ...)
  interpolated_colors
}

tree_df_lightning_plot <- function(tree_df, p_term_threshold=0.05, p_term="p.value", plot_rank = c("Phylum", "Family", "Genus", "Species"), label_rank=c("Phylum", "Family", "Species"), plot_label=c(), added_label = c(), assoc_lgd_title="Association", logp_lgd_break=c(-Inf, -8, -4, -2, 2, 4, 8, Inf), logp_lgd_ticks=c(8, 4, 2, 0, 2, 4, 8), lgd_cex = 1.5,   lgd_txt_srt = 15, lgd_height_ratio = 0.1, lgd_txt_xoffset = 0, lgd_txt_yoffset = -0.5, figpath="circular_tree.png", fig_width=1280, fig_height=1080, fig_res=120, label_innode_cex = 1.2, label_innode_inward = FALSE, label_tip_cex = 1.5, tip_offset_x = 0.1, tip_offset_y = 0, innode_offset_y = 0, radius_scale=1, rotate_degree=0, plot_circle = TRUE, edge_color_vec = c(), no_sig_col = "#e9e9e9c0", par_bg="white", annot_dat=c(), mark_fdr_significant=FALSE, assoc_lgd_labels = c("Positive", "Negative"), assoc_lgd_pos = "top", assoc_lgd_inset = -0.3, save_node_pos = FALSE, node_pos_file = "tree_node_positions.tsv", load_node_pos = FALSE, shorten_species_name = FALSE){
  
  if(length(edge_color_vec) == 0) {edge_color_vec = c("#2166ac", "#67a9cf", "#d1e5f0", no_sig_col, "#fddbc7", "#ef8a62", "#b2182b")}
  if(length(edge_color_vec) < 2) {stop("[ERROR] edge color vector should be empty or have at least 2 options")}

  edge_color_vec <- c(edge_color_vec[1:(length(edge_color_vec)/2)], no_sig_col, edge_color_vec[(length(edge_color_vec)/2+1):length(edge_color_vec)])

  if(! all( c("node", "label", "parent", "rank", "mean_abun", "estimate", p_term) %in% colnames(tree_df) )){
    stop(paste0("[ERROR] Missing information for tree plots. Required columns: \"node\", \"parent\", \"rank\", \"mean_abun\", \"estimate\", \"", p_term, "\" ."))
  }
  if(! length(logp_lgd_break) == (length(logp_lgd_ticks)+1) ) {
    warning("[WARN] The best way for displaying pvalue legend (log) is setting N breaks with -Inf and Inf, and then setting N+1 ticks for each of the break cut sequentially.")
  }
  if(mark_fdr_significant & !("fdr" %in% colnames(tree_df))){
    warning("[WARN] fdr doesn't exists in tree_df. mark_fdr_significant will be turned off.")
    mark_fdr_significant <- FALSE
  }
  
  taxlvl_idx <- list("root"=0, "Kingdom"=1, "Phylum"=2, "Class"=3, "Order"=4, "Family"=5, "Genus"=6, "Species"=7)
  tree_df$node_lvl <- tree_df$rank

  #rank_num <- setNames(seq_along(sort(unlist(taxlvl_idx[unique(c("root", tree_df$node_lvl))]))) - 1, names(sort(unlist(taxlvl_idx[unique(c("root", tree_df$node_lvl))]))))
  rank_num <- setNames(as.list(seq_along(unique(c("root", plot_rank)))-1), unique(c("root", plot_rank)))
  tree_df$rank <- unlist(rank_num[tree_df$node_lvl])

  trunc_abun_up <- 0.5
  tree_df$mean_abun <- ifelse(tree_df$mean_abun > trunc_abun_up, trunc_abun_up, tree_df$mean_abun)
  tree_df$ewidth <- scale_size_continuous( log10(tree_df$mean_abun + tree_df$mean_abun[tree_df$mean_abun > 0] / 10), vrange = c(1, 4))
  tree_df$nsize <- scale_size_continuous( log10(tree_df$mean_abun + tree_df$mean_abun[tree_df$mean_abun > 0] / 10), vrange = c(1, 4))
  # legend dots on the same scale as the tree (originally scaled 0.001-0.5 on their own, so tree dots looked larger)
  logab_range <- range(log10(tree_df$mean_abun + tree_df$mean_abun[tree_df$mean_abun > 0] / 10))
  size_legend <- 1 + 3 * (log10(c(0.001, 0.005, 0.05, 0.5) * 1.1) - logab_range[1]) / diff(logab_range)
  sizelabels <- c(0.001, 0.005, 0.05, ">0.5")

  tree_df$logP_signed <- ifelse(tree_df$estimate >= 0, abs(log10(tree_df[[p_term]])), -abs(log10(tree_df[[p_term]])))
  tree_df$logP_signed[tree_df[p_term] > p_term_threshold] <- 0

  tree_df$labeled <- (tree_df$logP_signed!=0) & (tree_df$node_lvl %in% label_rank)
  tree_df$labeled[tree_df$label %in% added_label] <- TRUE
  if(length(plot_label)>0) tree_df$labeled[ !tree_df$label %in% plot_label] <- FALSE

  tree_df$ecolor <- edge_color_vec[as.numeric(trunc_cut(tree_df$logP_signed, breaks=logp_lgd_break))]
  tree_df$ecolor[tree_df$logP_signed==0] <- no_sig_col

  # ====== plotting
  #label_innode_cex  <- 1.2   # text size
  #label_tip_cex <- 1.5
  label_inner_pad  <- 0.03   # small padding around text (in user units)
  label_tip_pad  <- 0.05
  #offset_x   <- 0.1  # minimal vertical gap between adjacent labels
  #offset_y   <- 0.1  # minimal horizontal gap between adjacent labels

  tree_df <- tree_node_position(tree_df, rotate = rotate_degree/180*pi, coord_scale = radius_scale, save_node_pos = save_node_pos, node_pos_file = node_pos_file, load_node_pos = load_node_pos) # get the node_x, node_y for plotting
  if(! all(c("rank", "node", "parent", "node_x", "node_y") %in% colnames(tree_df))){
    stop("[ERROR] Fail to generate the x and y coordinate of tree nodes. Please see ERROR message above.")
  }

  if(!is.na(figpath)){png(figpath, width=fig_width, height=fig_height, res = fig_res)}
  layout(matrix(c(1,1,1,1,1,5,4,2,3,6), nrow=2, byrow=TRUE), heights = c(10, 10*lgd_height_ratio), widths = c(1,3,3,3,1))
  par(mar=c(0.1, 0.1, 0.1, 0.1), bg=par_bg)

  size_factor = 1
  draw_circle_tree(tree_df[, c("rank", "node", "parent", "node_x", "node_y")], margin=1, 
    circle_col="#555555", circle_lty=2, circle_lwd=1, plot_circle = plot_circle,
    edge_col = tree_df$ecolor, edge_width = tree_df$ewidth * size_factor,
    node_pch = 16, node_col = tree_df$ecolor, node_size = tree_df$nsize * size_factor, radius_scale = radius_scale)
  ofig <- par("fig")
  
  innode_label <- tree_df[tree_df$rank<max(tree_df$rank) & tree_df$labeled, ]
  tip_label <- tree_df[tree_df$rank==max(tree_df$rank) & tree_df$labeled, ]

  innode_label$label_text <- gsub("^[dkpcofgst]__", "", tree_df$label[match(innode_label$node, tree_df$node)], ignore.case = TRUE)
  tip_label$label_text <- gsub("^[dkpcofgst]__", "", tree_df$label[match(tip_label$node, tree_df$node)], ignore.case = TRUE)
  if(mark_fdr_significant){
    innode_label$label_text <- ifelse(tree_df$fdr[match(innode_label$node, tree_df$node)]<0.05, paste0(innode_label$label_text, "*"), innode_label$label_text)
    tip_label$label_text <- ifelse(tree_df$fdr[match(tip_label$node, tree_df$node)]<0.05, paste0(tip_label$label_text, "*"), innode_label$label_text)
  }

  # Compute text dimensions for each label:
  tip_label$label_text <- sub("\\(.*", "", tip_label$label_text)
  if(shorten_species_name){
    tip_label$label_text <- ifelse(tip_label$rank == unlist(rank_num["Species"]), sub("(\\[?)(\\w)\\w+", "\\1\\2.", sub("^[kpcofgs]__", "", tip_label$label_text)), tip_label$label_text)
  }
  innode_label$label_text_width  <- sapply(innode_label$label_text, function(txt) strwidth(txt)*label_innode_cex)
  innode_label$label_text_height <- sapply(innode_label$label_text, function(txt) strheight(txt) * 0.8 * label_innode_cex)
  tip_label$label_text_width  <- sapply(tip_label$label_text, function(txt) strwidth(txt)*label_tip_cex)
  tip_label$label_text_height <- sapply(tip_label$label_text, function(txt) strheight(txt) * 0.8 * label_tip_cex)

  draw_label(innode_label[ , c("node_x", "node_y", "label_text_width", "label_text_height", "label_text")], offset_x = 0.2, offset_y = 0 + innode_offset_y, text_cex=label_innode_cex, inner = label_innode_inward, box_pad = label_inner_pad, label_font=3, label_bg_col = "#ffffffa8")
  draw_label(tip_label[ , c("node_x", "node_y", "label_text_width", "label_text_height", "label_text")], offset_x = tip_offset_x + 0.2, offset_y = tip_offset_y + 0, text_cex=label_tip_cex, inner = FALSE, box_pad = label_tip_pad, label_font=3, label_bg_col = "#ffffffa8", connect_lwd = 2)

  title_cex <- 1.6
  par(mar=c(2, 1, 1, 1))
  draw_size_legend(size_legend, size_label = sizelabels, title="Relative abundance", horiz=TRUE, title_cex = title_cex, label_cex = lgd_cex, label_srt=lgd_txt_srt, label_xoffset = lgd_txt_xoffset, label_yoffset = lgd_txt_yoffset)
  par(mar=c(3, 1, 1, 1))
  draw_col_legend(edge_color_vec, color_ticks = logp_lgd_ticks, title=p_term, title_cex=title_cex, tick_cex=lgd_cex, tick_srt=lgd_txt_srt, horiz=TRUE, tick_xoffset = lgd_txt_xoffset, tick_yoffset = lgd_txt_yoffset)
  par(mar=c(5, 1, 0.2, 2))
  empty_plot()
  mtext(assoc_lgd_title, cex=title_cex, line=-1)
  legend(assoc_lgd_pos, legend=assoc_lgd_labels, col=c(colpal[6], colpal[1]), pch=15, pt.cex=3, cex=2, xpd=TRUE, border=NA, bty="n", x.intersp = 0.8, y.intersp = 0.7, inset=assoc_lgd_inset, title=" ") #, title="SINP Association", title.cex = title_cex * 1.2)
  empty_plot()
  empty_plot()


  if(length(annot_dat)>0){
    par(fig=ofig)
    inner_coord <- c((par("fig")[2] - par("fig")[1])*c(0.8, 1)+par("fig")[1], (par("fig")[4] - par("fig")[3])*c(0.8, 1)+par("fig")[3])
    par(fig=inner_coord, mar=c(1,1,2.5,1), mgp=c(1,1,0), new=TRUE)
    hist(annot_dat, main="target hist", xlab="", ylab="", cex.axis=1.5, cex.main=3, breaks=50)
    box()
  }
  dev.off()
}

form_tree_dataframe <- function(treestats, treenodes, target_term){
  if(! all(c("node", "parent", "rank", "mean_abun") %in% colnames(treenodes))){
    stop(paste0("[ERROR] <treenodes> have missing columns. Required columns: ", "\"node\", ", "\"parent\", ", "\"rank\", ", "\"mean_abun\"."))
  }
  if(! all(c("node", "term", "label", "estimate", "p.value", "fdr", "pve") %in% colnames(treestats))){
    stop(paste0("[ERROR] <treenodes> have missing columns. Required columns: ", "\"node\", ", "\"parent\", ", "\"rank\", ", "\"mean_abun\"."))
  }
  if(! 0 %in% treenodes$node){
    warning("[WARN] Missing root node. Will be appended automatically.")
    treenodes <- rbind(treenodes[, c("node", "parent", "rank", "mean_abun")], setNames(as.data.frame(list(0, 0, "root", 1)), c("node", "parent", "rank", "mean_abun")))
  }
  if(! 0 %in% treestats$node){
    warning("[WARN] Missing stats for root node. Will be appended automatically.")
    treestats <- rbind(treestats[, c("node", "term", "label", "estimate", "p.value", "fdr", "pve")], setNames(as.data.frame(data.table::rbindlist(lapply(unique(treestats$term), function(term) list(0, term, "root", 0, 1, 1, 0)))), c("node", "term", "label", "estimate", "p.value", "fdr", "pve")))
  }
  if(any(is.na(treenodes$parent) | (!treenodes$parent %in% treenodes$node))){
    warning("[WARN] Missing parent node. There is NA in \"parent\", or some \"parent\" are NOT in \"node\" column. Will be filtered.")
  }

  merge(treenodes[!is.na(treenodes$parent) & treenodes$parent %in% treenodes$node, c("node", "parent", "rank", "mean_abun")], treestats[treestats$term == target_term, c("node", "label", "estimate", "p.value", "fdr", "pve")], by="node", all.x=TRUE, all.y=FALSE)
}


base_lightning_plot <- function(treestats, treenodes, target_term, ...){
  if(! all(c("node", "parent", "rank", "mean_abun") %in% colnames(treenodes))){
    stop(paste0("[ERROR] <treenodes> have missing columns. Required columns: ", "\"node\", ", "\"parent\", ", "\"rank\", ", "\"mean_abun\"."))
  }
  if(! all(c("node", "term", "label", "estimate", "p.value", "fdr", "pve") %in% colnames(treestats))){
    stop(paste0("[ERROR] <treenodes> have missing columns. Required columns: ", "\"node\", ", "\"parent\", ", "\"rank\", ", "\"mean_abun\"."))
  }
  if(! 0 %in% treenodes$node){
    warning("[WARN] Missing root node. Will be appended automatically.")
    treenodes <- rbind(treenodes[, c("node", "parent", "rank", "mean_abun")], setNames(as.data.frame(list(0, 0, "root", 1)), c("node", "parent", "rank", "mean_abun")))
  }
  if(! 0 %in% treestats$node){
    warning("[WARN] Missing stats for root node. Will be appended automatically.")
    treestats <- rbind(treestats[, c("node", "term", "label", "estimate", "p.value", "fdr", "pve")], setNames(as.data.frame(data.table::rbindlist(lapply(unique(treestats$term), function(term) list(0, term, "root", 0, 1, 1, 0)))), c("node", "term", "label", "estimate", "p.value", "fdr", "pve")))
  }
  if(any(is.na(treenodes$parent) | (!treenodes$parent %in% treenodes$node))){
    warning("[WARN] Missing parent node. There is NA in \"parent\", or some \"parent\" are NOT in \"node\" column. Will be filtered.")
  }

  if(! all(plot_rank %in% treenodes$rank)){
    stop(paste0("[ERROR] Missing these taxonomy ranks in input treenodes: ", plot_rank[!plot_rank %in% treenodes$rank]))
  }
  if(length(logp_lgd_break) != length(logp_lgd_ticks)) {
    warning("[WARN] p_term legend break (logp_lgd_break) has different number than p_term legend ticks (logp_lgd_ticks).")
  }

  tree_df <- form_tree_dataframe(treestats[, c("node", "term", "label", "estimate", "p.value", "fdr", "pve")], treenodes, target_term)
  #tree_df <- merge(treenodes[!is.na(treenodes$parent) & treenodes$parent %in% treenodes$node, c("node", "parent", "rank", "mean_abun")], treestats[treestats$term == target_term, c("node", "label", "estimate", "p.value", "fdr", "pve")], by="node", all.x=TRUE, all.y=FALSE)
  tree_df_lightning_plot(tree_df, ...)
}

fix_tree_df <- function(tree_df, node_rank, parent_rank, grandpar_rank, idmap_all){
  if(!all(c("TAXID", "TAXPATH", "TAXIDPATH", "TAXNAME") %in% colnames(idmap_all))){
      cat("[ERROR] Missing information in idmap_all. Required column: \"TAXID\", \"TAXPATH\", \"TAXNAME\".\n")
      return(tree_df)
  }
  if(! node_rank %in% tree_df$rank){
    cat("[ERROR] node_rank doesn't exist in tree_df.\n")
    return(tree_df)
  }

  taxlvl_idx <- list("root"=0, "Kingdom"=1, "Phylum"=2, "Class"=3, "Order"=4, "Family"=5, "Genus"=6, "Species"=7)
  lost_parent <- unique(tree_df$parent[!is.na(tree_df$parent) & !(tree_df$parent %in% tree_df$node) & (tree_df$rank == node_rank)])
  parent_tree <- setNames(as.data.frame(cbind("root", do.call("rbind", strsplit(idmap_all$TAXPATH[match(lost_parent, idmap_all$TAXID)], "\\|"))))[, unlist(taxlvl_idx[c(grandpar_rank, parent_rank)])+1], c(grandpar_rank, parent_rank))
  parent_idtree <- setNames(as.data.frame(cbind(0, do.call("rbind", strsplit(idmap_all$TAXIDPATH[match(lost_parent, idmap_all$TAXID)], "\\|"))))[, unlist(taxlvl_idx[c(grandpar_rank, parent_rank)])+1], c(grandpar_rank, parent_rank))
  tree_df <- rbind(tree_df,
      data.frame(
      node=lost_parent,
      parent=parent_idtree[[grandpar_rank]][match(lost_parent, parent_idtree[[parent_rank]])],
      rank=parent_rank,
      mean_abun=tapply(tree_df$mean_abun[tree_df$parent %in% lost_parent], tree_df$parent[tree_df$parent %in% lost_parent], sum)[lost_parent],
      label=idmap_all$TAXNAME[match(lost_parent, idmap_all$TAXID)],
      estimate=rep(0, length(lost_parent)),
      p.value=rep(1, length(lost_parent)),
      fdr=rep(1, length(lost_parent)),
      pve=rep(0, length(lost_parent))
      ))
  tree_df
}



# ====================================
# ====== plotting examples
# ====================================

