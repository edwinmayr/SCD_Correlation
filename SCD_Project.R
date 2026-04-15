library(readxl)

# Resolve input file robustly when script is sourced from any working directory.
input_file_name <- "Dados.atualizados.1.29.2026.xlsx"

script_dir <- tryCatch({
	if (!is.null(sys.frame(1)$ofile)) {
		dirname(normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE))
	} else {
		getwd()
	}
}, error = function(e) {
	getwd()
})

candidate_paths <- c(
	file.path(script_dir, input_file_name),
	file.path(getwd(), input_file_name),
	input_file_name
)

file_path <- candidate_paths[file.exists(candidate_paths)][1]

if (is.na(file_path)) {
	available_xlsx <- list.files(script_dir, pattern = "\\.xlsx$", full.names = FALSE)
	stop(
		paste0(
			"Input file not found: ", input_file_name,
			"\nChecked paths:\n- ", paste(candidate_paths, collapse = "\n- "),
			if (length(available_xlsx) > 0) {
				paste0("\n.xlsx files in script directory (", script_dir, "): ", paste(available_xlsx, collapse = ", "))
			} else {
				paste0("\nNo .xlsx files found in script directory: ", script_dir)
			}
		)
	)
}

cat("Using input file:", normalizePath(file_path, winslash = "/", mustWork = TRUE), "\n")

output_dir <- script_dir

# Read all rows and mark common empty markers as missing values.
data_raw <- read_excel(
	path = file_path,
	na = c("", "NA", "N/A", "na", "n/a", "NULL", "null", "-")
)

clean_data <- data_raw

# Trim whitespace and keep truly empty text cells as NA.
char_cols <- vapply(clean_data, is.character, logical(1))
if (any(char_cols)) {
	clean_data[char_cols] <- lapply(clean_data[char_cols], function(x) {
		x <- trimws(x)
		x[x == ""] <- NA_character_
		x
	})
}

# Convert character columns that are mostly numeric-looking into numeric.
as_numeric_if_possible <- function(x, threshold = 0.8) {
	x_chr <- as.character(x)
	x_chr <- gsub(",", ".", x_chr, fixed = TRUE)
	x_chr <- gsub("[^0-9.+-]", "", x_chr)
	suppressWarnings(x_num <- as.numeric(x_chr))

	non_missing <- !is.na(x)
	if (!any(non_missing)) {
		return(x)
	}

	convertible_ratio <- mean(!is.na(x_num[non_missing]))
	if (convertible_ratio >= threshold) {
		return(x_num)
	}

	x
}

if (any(char_cols)) {
	clean_data[char_cols] <- lapply(clean_data[char_cols], as_numeric_if_possible)
}

# Keep all rows; no complete-case filtering is applied.
cat("Rows kept:", nrow(clean_data), "of", nrow(data_raw), "\n")
cat("Columns:", ncol(clean_data), "\n\n")

cat("Head of cleaned data:\n")
print(utils::head(clean_data))

cat("\nMissing values per column (top 20):\n")
na_counts <- sort(colSums(is.na(clean_data)), decreasing = TRUE)
print(utils::head(na_counts, 20))

# Save cleaned dataset for analysis.
saveRDS(clean_data, file.path(output_dir, "clean_data.rds"))
write.csv(clean_data, file.path(output_dir, "clean_data.csv"), row.names = FALSE, na = "")

cat("\nSaved files: clean_data.rds and clean_data.csv\n")

# Example Spearman correlation setup for later use:
# cor(clean_data[["Age"]], clean_data[["LDH"]], method = "spearman", use = "pairwise.complete.obs")

# ---------------------------
# Spearman correlation block
# ---------------------------

# Requested parameters mapped to dataset column names.
param_map <- c(
	"C5" = "C5",
	"C5a" = "C5a",
	"C9" = "C9",
	"sC5b9" = "sC5-b9",
	"MBL" = "MBL",
	"LDH" = "LDH",
	"Indirect Bilirubin" = "Bilirrubina Indireta",
	"VCM" = "VCM",
	"RDW" = "RDW",
	"Hb" = "Hb",
	"Lymph" = "Lymph",
	"Eos" = "Eos",
	"Plat" = "Plat",
	"Retc" = "Retc",
	"DD" = "DD multiplex",
	"VWF Ag" = "FVW:Ag",
	"VWF:At" = "FVW Activity (%)",
	"P-Selectin" = "P-Selectin (ELISA) ng/ml",
	"Thrombomodulin" = "Thrombomodulin pg/ml",
	"CC_Avg" = "CCMedia",
	"CC_Peak" = "CCPico",
	"CC_Time" = "CCTempo",
	"CC_Maxvel" = "CCvelmax",
	"TGT_Lagtime" = "TGT_Lagtime",
	"TGT_Peak" = "TGT_Peak",
	"TGT_tt_Peak" = "TGT_tt_Peak"
)

selected_cols <- unname(param_map)
missing_cols <- setdiff(selected_cols, names(clean_data))
if (length(missing_cols) > 0) {
	stop(
		paste(
			"Missing required columns in clean_data:",
			paste(missing_cols, collapse = ", ")
		)
	)
}

analysis_data <- clean_data[selected_cols]
names(analysis_data) <- names(param_map)

# Ensure numeric type for the selected analysis columns.
analysis_data[] <- lapply(analysis_data, function(x) {
	if (inherits(x, "POSIXct") || inherits(x, "Date")) {
		return(as.numeric(x))
	}
	if (is.factor(x)) {
		x <- as.character(x)
	}
	if (is.character(x)) {
		x <- gsub(",", ".", x, fixed = TRUE)
		x <- gsub("[^0-9.+-]", "", x)
	}
	suppressWarnings(as.numeric(x))
})

spearman_cor <- suppressWarnings(cor(
	analysis_data,
	method = "spearman",
	use = "pairwise.complete.obs"
))

# Pairwise p-value matrix for Spearman correlations.
calc_spearman_p <- function(df) {
	p_mat <- matrix(NA_real_, ncol(df), ncol(df))
	colnames(p_mat) <- colnames(df)
	rownames(p_mat) <- colnames(df)

	for (i in seq_len(ncol(df))) {
		for (j in seq_len(ncol(df))) {
			x <- df[[i]]
			y <- df[[j]]
			ok <- complete.cases(x, y)

			if (sum(ok) >= 3) {
				p_mat[i, j] <- suppressWarnings(cor.test(
					x[ok],
					y[ok],
					method = "spearman",
					exact = FALSE
				)$p.value)
			}
		}
	}

	p_mat
}

spearman_p <- calc_spearman_p(analysis_data)

write.csv(spearman_cor, file.path(output_dir, "spearman_correlation_coefficients.csv"), row.names = TRUE)
write.csv(spearman_p, file.path(output_dir, "spearman_correlation_pvalues.csv"), row.names = TRUE)

cat("\nSaved correlation outputs:\n")
cat("- spearman_correlation_coefficients.csv\n")
cat("- spearman_correlation_pvalues.csv\n")

# Heatmap with both correlation coefficients and p-values.
if (!requireNamespace("ggplot2", quietly = TRUE)) {
	install.packages("ggplot2", repos = "https://cloud.r-project.org")
}

library(ggplot2)

save_plot_png <- function(plot, filename, width, height, dpi = 300) {
	output_dirname <- dirname(filename)
	if (!dir.exists(output_dirname)) {
		dir.create(output_dirname, recursive = TRUE, showWarnings = FALSE)
	}

	temp_filename <- tempfile(fileext = ".png")
	if (requireNamespace("ragg", quietly = TRUE)) {
		ragg::agg_png(
			filename = temp_filename,
			width = width,
			height = height,
			units = "in",
			res = dpi
		)
	} else {
		grDevices::png(
			filename = temp_filename,
			width = width,
			height = height,
			units = "in",
			res = dpi,
			type = "cairo"
		)
	}

	print(plot)
	grDevices::dev.off()

	if (file.exists(filename)) {
		file.remove(filename)
	}
	file.copy(temp_filename, filename, overwrite = TRUE)
	unlink(temp_filename)
}

cor_long <- as.data.frame(as.table(spearman_cor), stringsAsFactors = FALSE)
names(cor_long) <- c("Var1", "Var2", "rho")

p_long <- as.data.frame(as.table(spearman_p), stringsAsFactors = FALSE)
names(p_long) <- c("Var1", "Var2", "p_value")

plot_df <- merge(cor_long, p_long, by = c("Var1", "Var2"), all = TRUE)

format_p <- function(p) {
	ifelse(
		is.na(p),
		"",
		ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
	)
}

plot_df$label <- ifelse(
	is.na(plot_df$p_value),
	"",
	format_p(plot_df$p_value)
)
plot_df$text_color <- ifelse(abs(plot_df$rho) >= 0.45, "white", "black")

# Show only lower triangle plus diagonal to reduce duplication.
var_levels <- colnames(spearman_cor)
plot_df$Var1 <- factor(plot_df$Var1, levels = var_levels)
plot_df$Var2 <- factor(plot_df$Var2, levels = var_levels)
plot_df$i <- as.integer(plot_df$Var1)
plot_df$j <- as.integer(plot_df$Var2)
plot_df <- plot_df[plot_df$i >= plot_df$j, ]

heatmap_plot <- ggplot(plot_df, aes(x = Var2, y = Var1, fill = rho)) +
	geom_tile(color = "white") +
	geom_text(aes(label = label, color = text_color), size = 4.2, na.rm = TRUE, fontface = "bold", show.legend = FALSE) +
	scale_color_identity() +
	scale_fill_gradient2(
		low = "#2166AC",
		mid = "#F7F7F7",
		high = "#B2182B",
		midpoint = 0,
		limits = c(-1, 1),
		na.value = "grey90"
	) +
	coord_fixed() +
	labs(
		title = "Spearman Correlation Heatmap",
		subtitle = "Lower triangle only; each cell label is the p-value",
		x = NULL,
		y = NULL,
		fill = "Spearman r"
	) +
	theme_minimal(base_size = 12) +
	guides(fill = guide_colorbar(
		barheight = grid::unit(18, "cm"),
		barwidth = grid::unit(1.8, "cm")
	)) +
	theme(
		axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 14),
		axis.text.y = element_text(size = 14),
		plot.title = element_text(hjust = 0.5, size = 42, face = "bold"),
		plot.subtitle = element_text(hjust = 0.5, size = 22),
		legend.title = element_text(size = 26, face = "bold"),
		legend.text = element_text(size = 20),
		plot.margin = margin(20, 20, 20, 20),
		panel.grid = element_blank()
	)

save_plot_png(
	plot = heatmap_plot,
	filename = file.path(output_dir, "spearman_correlation_heatmap.png"),
	width = 28,
	height = 28,
	dpi = 300
)

cat("- spearman_correlation_heatmap.png\n")

sig_threshold <- 0.05
plot_df_sig <- plot_df
plot_df_sig$rho_sig <- ifelse(
	!is.na(plot_df_sig$p_value) & plot_df_sig$p_value < sig_threshold,
	plot_df_sig$rho,
	NA_real_
)
plot_df_sig$label_sig <- ifelse(
	!is.na(plot_df_sig$p_value) & plot_df_sig$p_value < sig_threshold,
	sprintf("p=%.3g", plot_df_sig$p_value),
	""
)

heatmap_sig_plot <- ggplot(plot_df_sig, aes(x = Var2, y = Var1, fill = rho_sig)) +
	geom_tile(color = "white") +
	geom_text(aes(label = label_sig), size = 3.4, na.rm = TRUE) +
	scale_fill_gradient2(
		low = "#2166AC",
		mid = "#F7F7F7",
		high = "#B2182B",
		midpoint = 0,
		limits = c(-1, 1),
		na.value = "grey90"
	) +
	coord_fixed() +
	labs(
		title = "Spearman Correlation Heatmap (Significant Cells)",
		subtitle = "Only cells with p < 0.05 are shown and labeled",
		x = NULL,
		y = NULL,
		fill = "Spearman r"
	) +
	theme_minimal(base_size = 12) +
	guides(fill = guide_colorbar(
		barheight = grid::unit(18, "cm"),
		barwidth = grid::unit(1.8, "cm")
	)) +
	theme(
		axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
		axis.text.y = element_text(size = 10),
		plot.title = element_text(hjust = 0.5, size = 42, face = "bold"),
		plot.subtitle = element_text(hjust = 0.5, size = 22),
		legend.title = element_text(size = 26, face = "bold"),
		legend.text = element_text(size = 20),
		panel.grid = element_blank()
	)

save_plot_png(
	plot = heatmap_sig_plot,
	filename = file.path(output_dir, "spearman_correlation_heatmap_significant_p_lt_0_05.png"),
	width = 40,
	height = 40,
	dpi = 300
)

cat("- spearman_correlation_heatmap_significant_p_lt_0_05.png\n")

# -------------------------------------------------
# Clustered publication-quality correlation heatmap
# -------------------------------------------------

# Standardized display labels mapped to dataset columns.
cluster_param_map <- c(
	"C5" = "C5",
	"C5a" = "C5a",
	"C9" = "C9",
	"sC5-b9" = "sC5-b9",
	"MBL" = "MBL",
	"LDH" = "LDH",
	"Indirect Bilirubin" = "Bilirrubina Indireta",
	"Hb" = "Hb",
	"Retic" = "Retc",
	"RDW" = "RDW",
	"MCV" = "VCM",
	"Lymph" = "Lymph",
	"Eos" = "Eos",
	"Platelets" = "Plat",
	"D-Dimer" = "DD multiplex",
	"vWF:Ag" = "FVW:Ag",
	"vWF Activity" = "FVW Activity (%)",
	"P-Selectin" = "P-Selectin (ELISA) ng/ml",
	"Thrombomodulin" = "Thrombomodulin pg/ml",
	"CAT Mean" = "CCMedia",
	"CAT Peak" = "CCPico",
	"CAT Time" = "CCTempo",
	"CAT Velocity" = "CCvelmax",
	"TGT Lagtime" = "TGT_Lagtime",
	"TGT Peak" = "TGT_Peak",
	"TGT ttPeak" = "TGT_tt_Peak"
)

cluster_selected_cols <- unname(cluster_param_map)
cluster_missing_cols <- setdiff(cluster_selected_cols, names(clean_data))
if (length(cluster_missing_cols) > 0) {
	stop(
		paste(
			"Missing required columns for clustered heatmap:",
			paste(cluster_missing_cols, collapse = ", ")
		)
	)
}

cluster_data <- clean_data[cluster_selected_cols]
names(cluster_data) <- names(cluster_param_map)

# Ensure numeric conversion before correlation calculation.
cluster_data[] <- lapply(cluster_data, function(x) {
	if (inherits(x, "POSIXct") || inherits(x, "Date")) {
		return(as.numeric(x))
	}
	if (is.factor(x)) {
		x <- as.character(x)
	}
	if (is.character(x)) {
		x <- gsub(",", ".", x, fixed = TRUE)
		x <- gsub("[^0-9.+-]", "", x)
	}
	suppressWarnings(as.numeric(x))
})

cluster_cor <- suppressWarnings(cor(
	cluster_data,
	method = "spearman",
	use = "pairwise.complete.obs"
))

cluster_p <- calc_spearman_p(cluster_data)

if (!all(dim(cluster_cor) == c(26, 26))) {
	stop("Clustered heatmap matrix is not 26x26. Please check selected variables.")
}

# Biological groups with strict top-level ordering.
group_levels <- c(
	"Complement",
	"Hemolysis/Hematology",
	"Immune cells",
	"Platelet/Coagulation",
	"Endothelial",
	"Cell-based assays"
)

group_map <- c(
	"C5" = "Complement",
	"C5a" = "Complement",
	"C9" = "Complement",
	"sC5-b9" = "Complement",
	"MBL" = "Complement",
	"LDH" = "Hemolysis/Hematology",
	"Indirect Bilirubin" = "Hemolysis/Hematology",
	"Hb" = "Hemolysis/Hematology",
	"Retic" = "Hemolysis/Hematology",
	"RDW" = "Hemolysis/Hematology",
	"MCV" = "Hemolysis/Hematology",
	"Lymph" = "Immune cells",
	"Eos" = "Immune cells",
	"Platelets" = "Platelet/Coagulation",
	"D-Dimer" = "Platelet/Coagulation",
	"vWF:Ag" = "Platelet/Coagulation",
	"vWF Activity" = "Platelet/Coagulation",
	"P-Selectin" = "Endothelial",
	"Thrombomodulin" = "Endothelial",
	"CAT Mean" = "Cell-based assays",
	"CAT Peak" = "Cell-based assays",
	"CAT Time" = "Cell-based assays",
	"CAT Velocity" = "Cell-based assays",
	"TGT Lagtime" = "Cell-based assays",
	"TGT Peak" = "Cell-based assays",
	"TGT ttPeak" = "Cell-based assays"
)

# Keep requested group sequence and apply complete-linkage clustering within each group only.
group_members <- list(
	"Complement" = c("C5", "C5a", "C9", "sC5-b9", "MBL"),
	"Hemolysis/Hematology" = c("LDH", "Indirect Bilirubin", "Hb", "Retic", "RDW", "MCV"),
	"Immune cells" = c("Lymph", "Eos"),
	"Platelet/Coagulation" = c("Platelets", "D-Dimer", "vWF:Ag", "vWF Activity"),
	"Endothelial" = c("P-Selectin", "Thrombomodulin"),
	"Cell-based assays" = c("CAT Mean", "CAT Peak", "CAT Time", "CAT Velocity", "TGT Lagtime", "TGT Peak", "TGT ttPeak")
)

order_within_group <- function(cor_mat, vars_in_group) {
	if (length(vars_in_group) <= 1) {
		return(vars_in_group)
	}

	sub_cor <- cor_mat[vars_in_group, vars_in_group, drop = FALSE]
	sub_cor[is.na(sub_cor)] <- 0
	diag(sub_cor) <- 1
	sub_dist <- as.dist(1 - sub_cor)
	hc <- hclust(sub_dist, method = "complete")
	vars_in_group[hc$order]
}

ordered_vars <- unlist(lapply(group_levels, function(g) {
	order_within_group(cluster_cor, group_members[[g]])
}), use.names = FALSE)

cluster_cor <- cluster_cor[ordered_vars, ordered_vars]
cluster_p <- cluster_p[ordered_vars, ordered_vars]

# Significance symbols for overlay: only * and ** to reduce visual clutter.
cluster_sig_symbols <- matrix("", nrow = nrow(cluster_p), ncol = ncol(cluster_p))
rownames(cluster_sig_symbols) <- rownames(cluster_p)
colnames(cluster_sig_symbols) <- colnames(cluster_p)
cluster_sig_symbols[!is.na(cluster_p) & cluster_p < 0.05] <- "*"
cluster_sig_symbols[!is.na(cluster_p) & cluster_p < 0.01] <- "**"
diag(cluster_sig_symbols) <- ""

# De-emphasize diagonal by rendering it as neutral NA color.
diag(cluster_cor) <- NA_real_

group_factor <- factor(group_map[ordered_vars], levels = group_levels)
ann_df <- data.frame(
	Group = group_factor,
	row.names = ordered_vars
)

ann_colors <- list(
	Group = c(
		"Complement" = "#2C7FB8",
		"Hemolysis/Hematology" = "#FDD835",
		"Immune cells" = "#33A02C",
		"Platelet/Coagulation" = "#FB9A06",
		"Endothelial" = "#8E44AD",
		"Cell-based assays" = "#D73027"
	)
)

if (!requireNamespace("pheatmap", quietly = TRUE)) {
	install.packages("pheatmap", repos = "https://cloud.r-project.org")
}

library(pheatmap)

# Add visible separators between biological groups.
group_sizes <- vapply(group_members[group_levels], length, integer(1))
group_gaps <- cumsum(group_sizes)
group_gaps <- group_gaps[-length(group_gaps)]
group_palette <- ann_colors$Group[group_levels]

cluster_plot <- pheatmap(
	mat = cluster_cor,
	cluster_rows = FALSE,
	cluster_cols = FALSE,
	color = colorRampPalette(c("#2166AC", "#FFFFFF", "#B2182B"))(200),
	breaks = seq(-1, 1, length.out = 201),
	na_col = "grey90",
	display_numbers = cluster_sig_symbols,
	number_color = "black",
	fontsize_number = 11,
	annotation_row = ann_df,
	annotation_col = ann_df,
	annotation_colors = ann_colors,
	annotation_names_row = FALSE,
	annotation_names_col = FALSE,
	annotation_legend = FALSE,
	legend = FALSE,
	gaps_row = group_gaps,
	gaps_col = group_gaps,
	fontsize = 15,
	fontsize_row = 13,
	fontsize_col = 13,
	angle_col = 45,
	cellwidth = NA,
	cellheight = NA,
	border_color = "grey90",
	main = "A. Clustered Correlation Heatmap\nSpearman correlation (R) with hierarchical clustering",
	silent = TRUE
)

cluster_png_file <- file.path(output_dir, "Clustered.png")
cluster_width_px <- 8000L
cluster_height_px <- 8000L
cluster_res_dpi <- 300L

if (requireNamespace("ragg", quietly = TRUE)) {
	ragg::agg_png(
		filename = cluster_png_file,
		width = cluster_width_px,
		height = cluster_height_px,
		units = "px",
		res = cluster_res_dpi,
		scaling = 1.8
	)
} else {
	grDevices::png(
		filename = cluster_png_file,
		width = cluster_width_px,
		height = cluster_height_px,
		units = "px",
		res = cluster_res_dpi,
		pointsize = 38,
		type = "cairo"
	)
}

cat(
	"Exporting Clustered.png at ",
	cluster_width_px,
	"x",
	cluster_height_px,
	" px (",
	cluster_res_dpi,
	" DPI)\n",
	sep = ""
)

grid::grid.newpage()
heat_center_x <- 0.58
heat_width <- 0.76
heat_vp <- grid::viewport(x = heat_center_x, y = 0.57, width = heat_width, height = 0.76, just = c("center", "center"), clip = "off")
grid::pushViewport(heat_vp)
grid::grid.draw(cluster_plot$gtable)
grid::popViewport()

# Left-side group titles for clearer biological blocks.
row_centers <- (cumsum(group_sizes) - group_sizes / 2)
row_centers_npc <- 1 - (row_centers - 0.5) / sum(group_sizes)
grid::pushViewport(grid::viewport(x = 0.11, y = 0.57, width = 0.14, height = 0.70, just = c("center", "center"), clip = "off"))
for (i in seq_along(group_levels)) {
	grid::grid.text(
		label = group_levels[i],
		x = 1,
		y = row_centers_npc[i],
		just = c("right", "center"),
		gp = grid::gpar(fontsize = 28, fontface = "bold", col = group_palette[i])
	)
}
grid::popViewport()

# Top group labels only (brackets removed).
group_start <- c(1, head(cumsum(group_sizes), -1) + 1)
group_end <- cumsum(group_sizes)
grid::pushViewport(grid::viewport(x = heat_center_x, y = 0.945, width = heat_width, height = 0.085, just = c("center", "bottom"), clip = "off"))
for (i in seq_along(group_levels)) {
	x0 <- (group_start[i] - 1) / sum(group_sizes)
	x1 <- group_end[i] / sum(group_sizes)
	xm <- (x0 + x1) / 2
	grid::grid.text(label = group_levels[i], x = xm, y = 0.84, gp = grid::gpar(fontsize = 18, fontface = "bold", col = group_palette[i]))
}
grid::popViewport()

# Horizontal Spearman R scale at the bottom with legend and significance note.
legend_cols <- grDevices::colorRampPalette(c("#2166AC", "#FFFFFF", "#B2182B"))(256)
legend_raster <- matrix(legend_cols, nrow = 1)

# Bottom layout controls.
# Change these values to move the whole bottom section left/right or up/down.
# x controls horizontal position, y controls vertical position.
bottom_section_x <- heat_center_x
bottom_section_width <- heat_width
spearman_title_y <- 1.12
spearman_significance_y <- 1.00
spearman_scale_y <- 0.75
spearman_tick_top_y <- 0.61
spearman_tick_bottom_y <- 0.53
spearman_tick_label_y <- 0.46
spearman_neg_pos_y <- 0.30
spearman_scale_left_npc <- 0.03
spearman_scale_width_npc <- 0.90

grid::pushViewport(grid::viewport(x = bottom_section_x, y = 0.11, width = bottom_section_width, height = 0.12, just = c("center", "center"), clip = "off"))
# Title
grid::grid.text(label = "Spearman R", x = 0.5, y = spearman_title_y, gp = grid::gpar(fontsize = 30, fontface = "bold"))
# Significance legend directly below the title.
grid::grid.text(
	label = "Significance: p < 0.05 *   p < 0.01 **",
	x = 0.5,
	y = spearman_significance_y,
	gp = grid::gpar(fontsize = 20, fontface = "bold")
)
# Color raster
grid::grid.raster(
	legend_raster,
	x = spearman_scale_left_npc + spearman_scale_width_npc / 2,
	y = spearman_scale_y,
	width = grid::unit(spearman_scale_width_npc, "npc"),
	height = grid::unit(0.24, "npc"),
	interpolate = TRUE
)
# Tick marks directly under the scale.
tick_vals <- c(-1, 0, 1)
for (v in tick_vals) {
	xv <- spearman_scale_left_npc + (v + 1) / 2 * spearman_scale_width_npc
	grid::grid.segments(x0 = xv, y0 = spearman_tick_top_y, x1 = xv, y1 = spearman_tick_bottom_y, gp = grid::gpar(lwd = 3))
}
# Number legend under the ticks.
for (v in tick_vals) {
	xv <- spearman_scale_left_npc + (v + 1) / 2 * spearman_scale_width_npc
	label_v <- if (v == 1) "+1" else as.character(v)
	grid::grid.text(label = label_v, x = xv, y = spearman_tick_label_y, gp = grid::gpar(fontsize = 16, fontface = "bold"))
}
# Legend below the scale
grid::grid.text(label = "Negative", x = spearman_scale_left_npc, y = spearman_neg_pos_y, gp = grid::gpar(fontsize = 14, fontface = "bold", col = "#2166AC"), just = c("left", "center"))
grid::grid.text(label = "Positive", x = spearman_scale_left_npc + spearman_scale_width_npc, y = spearman_neg_pos_y, gp = grid::gpar(fontsize = 14, fontface = "bold", col = "#B2182B"), just = c("right", "center"))
grid::popViewport()

dev.off()

cat("- Clustered.png\n")

# -------------------------------------------------
# B. Correlation Network
# -------------------------------------------------

if (!requireNamespace("igraph", quietly = TRUE)) {
	install.packages("igraph", repos = "https://cloud.r-project.org")
}

library(igraph)

network_r_threshold <- 0.35
network_p_threshold <- 0.05

# Keep only meaningful edges and preserve the exact displayed labels.
network_edge_idx <- which(
	upper.tri(cluster_cor) &
	!is.na(cluster_cor) &
	abs(cluster_cor) >= network_r_threshold &
	!is.na(cluster_p) &
	cluster_p < network_p_threshold,
	arr.ind = TRUE
)

network_edge_df <- data.frame(
	from = character(0),
	to = character(0),
	r = numeric(0),
	p = numeric(0),
	abs_r = numeric(0),
	stringsAsFactors = FALSE
)

if (nrow(network_edge_idx) > 0) {
	network_edge_df <- data.frame(
		from = rownames(cluster_cor)[network_edge_idx[, 1]],
		to = colnames(cluster_cor)[network_edge_idx[, 2]],
		r = cluster_cor[network_edge_idx],
		p = cluster_p[network_edge_idx],
		abs_r = abs(cluster_cor[network_edge_idx]),
		stringsAsFactors = FALSE
	)

	# Keep only relationships between different biological groups.
	network_edge_df <- network_edge_df[
		group_map[network_edge_df$from] != group_map[network_edge_df$to],
		,
		drop = FALSE
	]
}

network_vertex_df <- data.frame(
	name = ordered_vars,
	group = factor(group_map[ordered_vars], levels = group_levels),
	stringsAsFactors = FALSE
)
network_vertex_df$label_display <- ifelse(
	grepl(" ", network_vertex_df$name),
	gsub(" ", "\n", network_vertex_df$name, fixed = TRUE),
	network_vertex_df$name
)
network_vertex_df$label_display[network_vertex_df$name == "Thrombomodulin"] <- "Thrombo-\nmodulin"
network_vertex_df$label_color <- ifelse(
	network_vertex_df$group %in% c("Complement", "Endothelial", "Cell-based assays"),
	"white",
	"black"
)
network_vertex_df$color <- unname(group_palette[as.character(network_vertex_df$group)])

network_graph <- graph_from_data_frame(
	d = network_edge_df,
	directed = FALSE,
	vertices = network_vertex_df
)

set.seed(123)
group_counts <- vapply(group_members[group_levels], length, integer(1))
group_gap_angle <- 0.22
usable_angle <- 2 * pi - length(group_levels) * group_gap_angle
angle_cursor <- pi / 2
node_angles <- numeric(length(ordered_vars))
names(node_angles) <- ordered_vars

for (g in group_levels) {
	group_nodes <- group_members[[g]]
	group_sector <- usable_angle * length(group_nodes) / length(ordered_vars)
	sector_start <- angle_cursor
	sector_end <- angle_cursor - group_sector
	if (length(group_nodes) == 1) {
		node_angles[group_nodes] <- (sector_start + sector_end) / 2
	} else {
		pad <- 0.12 * group_sector
		node_angles[group_nodes] <- seq(
			from = sector_start - pad,
			to = sector_end + pad,
			length.out = length(group_nodes)
		)
	}
	angle_cursor <- sector_end - group_gap_angle
}

outer_radius <- 1.0
network_layout <- cbind(
	x = outer_radius * cos(node_angles),
	y = outer_radius * sin(node_angles)
)
rownames(network_layout) <- names(node_angles)

network_png_file <- file.path(output_dir, "network.png")
network_temp_file <- tempfile(fileext = ".png")
network_width_px <- 4200L
network_height_px <- 3600L
network_res_dpi <- 300L

if (requireNamespace("ragg", quietly = TRUE)) {
	ragg::agg_png(
		filename = network_temp_file,
		width = network_width_px,
		height = network_height_px,
		units = "px",
		res = network_res_dpi,
		scaling = 1.4
	)
} else {
	grDevices::png(
		filename = network_temp_file,
		width = network_width_px,
		height = network_height_px,
		units = "px",
		res = network_res_dpi,
		pointsize = 18,
		type = "cairo"
	)
}

cat(
	"Exporting network.png at ",
	network_width_px,
	"x",
	network_height_px,
	" px (",
	network_res_dpi,
	" DPI)\n",
	sep = ""
)

edge_strength <- abs(E(network_graph)$r)
edge_strength_max <- max(edge_strength, na.rm = TRUE)
if (!is.finite(edge_strength_max) || edge_strength_max <= 0) {
	edge_strength_max <- 1
}
edge_strength_scaled <- edge_strength / edge_strength_max
edge_alpha <- 0.45 + 0.40 * edge_strength_scaled
edge_cols <- character(length(edge_alpha))
edge_pos <- E(network_graph)$r > 0
edge_cols[edge_pos] <- grDevices::rgb(220, 60, 60, alpha = round(255 * edge_alpha[edge_pos]), maxColorValue = 255)
edge_cols[!edge_pos] <- grDevices::rgb(55, 110, 210, alpha = round(255 * edge_alpha[!edge_pos]), maxColorValue = 255)

# Nonlinear thickness mapping: very small near threshold, very large for strong R.
width_from_r <- function(r_abs) {
	r_rel <- (r_abs - network_r_threshold) / (1 - network_r_threshold)
	r_rel <- pmax(0, pmin(1, r_rel))
	4 * (0.2 + 16.0 * (r_rel ^ 2.8))
}

edge_widths <- width_from_r(edge_strength)
edge_widths[is.na(edge_widths)] <- 0.2

vertex_sizes <- rep(17.25, vcount(network_graph))
vertex_sizes[V(network_graph)$group == "Endothelial"] <- 17.25 * 1.2

network_layout_plot <- network_layout * 1.02

graphics::par(mar = c(1, 1, 4, 15), xpd = NA)
plot(
	network_graph,
	layout = network_layout_plot,
	vertex.size = vertex_sizes,
	vertex.color = V(network_graph)$color,
	vertex.frame.color = "grey30",
	vertex.label = V(network_graph)$label_display,
	vertex.label.cex = 0.62,
	vertex.label.color = V(network_graph)$label_color,
	vertex.label.family = "sans",
	vertex.label.dist = 0,
	vertex.label.degree = 0,
	edge.color = edge_cols,
	edge.width = edge_widths,
	edge.curved = 0.10,
	main = "B. Correlation Network (|R| \u2265 0.35, p < 0.05)",
	vertex.label.font = 2
)

graphics::mtext(
	text = "Nodes represent parameters; edges represent significant correlations.",
	side = 3,
	line = 0.35,
	cex = 0.85,
	font = 2
)

graphics::legend(
	"topright",
	inset = c(-0.26, 0.02),
	legend = group_levels,
	col = group_palette,
	pch = 16,
	pt.cex = 1.3,
	bty = "o",
	cex = 0.75,
	bg = "white",
	ncol = 1,
	title = "Node groups"
)

graphics::legend(
	"bottomright",
	inset = c(-0.26, 0.02),
	legend = c("Positive", "Negative"),
	col = c("#D43F3A", "#3770D2"),
	lty = 1,
	lwd = 10,
	bty = "o",
	cex = 0.75,
	bg = "white",
	title = "Edge color"
)

graphics::legend(
	"right",
	inset = c(-0.26, 0.20),
	legend = c("0.35", "0.50", "0.70"),
	lwd = width_from_r(c(0.35, 0.50, 0.70)),
	bty = "o",
	cex = 0.75,
	bg = "white",
	title = "|R| thickness"
)

grDevices::dev.off()

if (file.exists(network_png_file)) {
	file.remove(network_png_file)
}
file.copy(network_temp_file, network_png_file, overwrite = TRUE)
unlink(network_temp_file)

cat("- network.png\n")
