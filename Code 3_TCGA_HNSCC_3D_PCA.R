


# TCGA-HNSCC 3D PCA
# Plot a high-resolution 3D PCA figure using the original PC1, PC2, and PC3 coordinates
# Do not recalculate PCA or modify the original coordinates
# ============================================================

# ============================================================
# 1. Install and load R packages
# ============================================================

setwd("/Users/wendw/Desktop/HNSCC/HNSC_2/PCA/")

options(rgl.useNULL = TRUE)

Sys.setenv(RGL_USE_NULL = "TRUE")

library(rgl)

# Run on first use
# install.packages(c("rgl", "dplyr", "magick"))

library(rgl)
library(dplyr)
library(magick)

library(rgl)

open3d(useNULL = TRUE)

plot3d(
  x = rnorm(100),
  y = rnorm(100),
  z = rnorm(100),
  col = "blue",
  type = "spheres",
  radius = 0.1
)

rglwidget()

# ============================================================
# 2. Set the working directory
# ===========================================================

outdir <- "TCGA_HNSCC_3D_PCA"

dir.create(
  outdir,
  showWarnings = FALSE,
  recursive = TRUE
)


# ============================================================
# 3. Read the original PCA coordinates
# ============================================================

pca_data <- read.csv(
  "pca_scores_PC1-3.csv",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Inspect the data
head(pca_data)

dim(pca_data)

table(pca_data$group)


# ============================================================
# 4. Check the original data
# ============================================================

stopifnot(
  all(c(
    "PC1", "PC2", "PC3",
    "sample", "group"
  ) %in% colnames(pca_data)),
  
  nrow(pca_data) == 558,
  
  !anyDuplicated(pca_data$sample),
  
  all(complete.cases(pca_data)),
  
  all(is.finite(pca_data$PC1)),
  
  all(is.finite(pca_data$PC2)),
  
  all(is.finite(pca_data$PC3))
)

pca_data$group <- factor(
  pca_data$group,
  levels = c("Normal", "Tumor")
)

stopifnot(
  sum(pca_data$group == "Normal") == 44,
  sum(pca_data$group == "Tumor") == 514
)


# ============================================================
# 5. Set plotting colors
# ============================================================

group_colors <- c(
  "Normal" = "#E9AD20",
  "Tumor"  = "#0078C8"
)

pca_data$Color <- unname(
  group_colors[as.character(pca_data$group)]
)


# ============================================================
# 6. Calculate the centroid coordinates of the two groups
# ============================================================

pca_centers <- pca_data %>%
  group_by(group) %>%
  summarise(
    
    PC1 = mean(PC1),
    
    PC2 = mean(PC2),
    
    PC3 = mean(PC3),
    
    N = n(),
    
    .groups = "drop"
  )

print(pca_centers)

write.csv(
  pca_centers,
  file.path(outdir, "PCA_Group_Centers.csv"),
  row.names = FALSE
)


# ============================================================
# 7. Set the 3D coordinate ranges
# ============================================================

x_range <- range(c(0, pca_data$PC1))
y_range <- range(c(0, pca_data$PC2))
z_range <- range(c(0, pca_data$PC3))

axis_length <- max(
  abs(as.matrix(
    pca_data[, c("PC1", "PC2", "PC3")]
  ))
) * 1.15

# Scatter point size
point_radius <- axis_length * 0.009

# Group centroid size
center_radius <- axis_length * 0.020

# Axis thickness
axis_radius <- axis_length * 0.0018


# ============================================================
# 8. Create a 3D plotting window
# ============================================================

open3d(
  windowRect = c(0, 0, 1800, 1500)
)

bg3d(color = "white")

par3d(
  FOV = 0,
  zoom = 0.8
)


# ============================================================
# 9. Create an empty 3D coordinate space
# ============================================================

plot3d(
  
  x = pca_data$PC1,
  
  y = pca_data$PC2,
  
  z = pca_data$PC3,
  
  type = "n",
  
  axes = FALSE,
  
  box = FALSE,
  
  xlab = "",
  
  ylab = "",
  
  zlab = "",
  
  xlim = c(-axis_length, axis_length),
  
  ylim = c(-axis_length, axis_length),
  
  zlim = c(-axis_length, axis_length),
  
  aspect = c(1, 1, 1)
)


# ============================================================
# 10. Draw a semi-transparent gray reference plane
#     PC2 = 0, i.e., the PC1-PC3 plane
# ============================================================

quads3d(
  
  x = c(
    -axis_length,
    axis_length,
    axis_length,
    -axis_length
  ),
  
  y = c(0, 0, 0, 0),
  
  z = c(
    -axis_length,
    -axis_length,
    axis_length,
    axis_length
  ),
  
  color = "#BDBDBD",
  
  alpha = 0.35,
  
  lit = FALSE
)


# ============================================================
# 11. Draw the 3D coordinate axes
# ============================================================

axis_color <- "#555555"

# PC1 axis
segments3d(
  
  x = c(-axis_length, axis_length),
  
  y = c(0, 0),
  
  z = c(0, 0),
  
  color = axis_color,
  
  lwd = 3
)

# PC2 axis
segments3d(
  
  x = c(0, 0),
  
  y = c(-axis_length, axis_length),
  
  z = c(0, 0),
  
  color = axis_color,
  
  lwd = 3
)

# PC3 axis
segments3d(
  
  x = c(0, 0),
  
  y = c(0, 0),
  
  z = c(-axis_length, axis_length),
  
  color = axis_color,
  
  lwd = 3
)


# ============================================================
# 12. Add axis arrows
# ============================================================

arrow3d(
  
  p0 = c(axis_length * 0.85, 0, 0),
  
  p1 = c(axis_length, 0, 0),
  
  type = "extrusion",
  
  color = axis_color
)

arrow3d(
  
  p0 = c(0, axis_length * 0.85, 0),
  
  p1 = c(0, axis_length, 0),
  
  type = "extrusion",
  
  color = axis_color
)

arrow3d(
  
  p0 = c(0, 0, axis_length * 0.85),
  
  p1 = c(0, 0, axis_length),
  
  type = "extrusion",
  
  color = axis_color
)


# ============================================================
# 13. Draw lines connecting samples to their group centroids
# ============================================================

for (g in levels(pca_data$group)) {
  
  group_data <- pca_data[
    pca_data$group == g,
  ]
  
  center <- pca_centers[
    pca_centers$group == g,
  ]
  
  for (i in seq_len(nrow(group_data))) {
    
    segments3d(
      
      x = c(
        center$PC1,
        group_data$PC1[i]
      ),
      
      y = c(
        center$PC2,
        group_data$PC2[i]
      ),
      
      z = c(
        center$PC3,
        group_data$PC3[i]
      ),
      
      color = group_colors[g],
      
      alpha = 0.65,
      
      lwd = 1.8
    )
  }
}


# ============================================================
# 14. Plot all original samples as 3D scatter points
# ============================================================

spheres3d(
  
  x = pca_data$PC1,
  
  y = pca_data$PC2,
  
  z = pca_data$PC3,
  
  radius = point_radius,
  
  color = pca_data$Color,
  
  alpha = 1,
  
  lit = TRUE,
  
  shininess = 40
)


# ============================================================
# 15. Plot the Normal and Tumor group centroids
# ============================================================

spheres3d(
  
  x = pca_centers$PC1,
  
  y = pca_centers$PC2,
  
  z = pca_centers$PC3,
  
  radius = center_radius,
  
  color = unname(
    group_colors[as.character(pca_centers$group)]
  ),
  
  lit = TRUE,
  
  shininess = 60
)


# ============================================================
# 16. Add bold axis labels
# ============================================================

text3d(
  
  x = axis_length * 1.08,
  
  y = 0,
  
  z = 0,
  
  texts = "PC 1",
  
  color = "black",
  
  cex = 1.8,
  
  font = 2
)

text3d(
  
  x = 0,
  
  y = axis_length * 1.08,
  
  z = 0,
  
  texts = "PC 2",
  
  color = "black",
  
  cex = 1.8,
  
  font = 2
)

text3d(
  
  x = 0,
  
  y = 0,
  
  z = axis_length * 1.08,
  
  texts = "PC 3",
  
  color = "black",
  
  cex = 1.8,
  
  font = 2
)


# ============================================================
# 17. Add the group legend
# ============================================================

legend3d(
  
  "topright",
  
  legend = c(
    "Normal",
    "Tumor"
  ),
  
  pch = 16,
  
  col = unname(group_colors),
  
  cex = 1.5,
  
  text.col = "black",
  
  inset = c(0.04, 0.15),
  
  bty = "n"
)


# ============================================================
# 18. Set the 3D viewing angle
# ============================================================

view3d(
  
  theta = 45,
  
  phi = 5,
  
  fov = 0,
  
  zoom = 0.8
)

# Rotate the 3D window using the mouse
# Adjust the viewing angle to resemble the original PCA plot before saving


# ============================================================
# 19. Save the current 3D scene and viewing angle
# ============================================================

saveRDS(
  
  list(
    
    PCA_data = pca_data,
    
    Group_centers = pca_centers,
    
    Colors = group_colors,
    
    View_matrix = par3d("userMatrix"),
    
    Scene = scene3d()
    
  ),
  
  file.path(
    outdir,
    "TCGA_HNSCC_3D_PCA_Scene.rds"
  )
)


# ============================================================
# 20. Save a high-resolution PNG
# ============================================================

png_file <- file.path(
  outdir,
  "TCGA_HNSCC_3D_PCA_HD.png"
)

rgl.snapshot(
  filename = png_file,
  fmt = "png"
)


# ============================================================
# 21. Save a 600 dpi TIFF
# ============================================================

pca_image <- magick::image_read(
  png_file
)

# Set the output width to 4200 pixels
pca_image_hd <- magick::image_resize(
  pca_image,
  "4200x"
)

magick::image_write(
  
  pca_image_hd,
  
  path = file.path(
    outdir,
    "TCGA_HNSCC_3D_PCA_600dpi.tiff"
  ),
  
  format = "tiff",
  
  density = "600x600",
  
  compression = "lzw"
)


# ============================================================
# 22. Save the original plotting data
# ============================================================

write.csv(
  
  pca_data,
  
  file.path(
    outdir,
    "TCGA_HNSCC_3D_PCA_Plot_Data.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 23. Check the final results
# ============================================================

cat("\n==============================\n")

cat("3D PCA plotting completed!\n")

cat("Total number of samples: ", nrow(pca_data), "\n")

print(table(pca_data$group))

cat("\nGroup centroids:\n")

print(pca_centers)

cat("\nOutput directory:\n")

cat(normalizePath(outdir), "\n")

cat("==============================\n")

# ============================================================
# Fix the black PCA image export issue in macOS without OpenGL
# Use WebGL for rendering and high-resolution export
# ============================================================

outdir <- "TCGA_HNSCC_3D_PCA"

dir.create(
  outdir,
  showWarnings = FALSE,
  recursive = TRUE
)

# ============================================================
# 1. Check the current 3D scene
# ============================================================

print(rgl::rgl.ids())

# ============================================================
# 2. Create a high-resolution WebGL 3D PCA plot
# ============================================================

pca_widget <- rgl::rglwidget(
  width = 1400,
  height = 1200
)

# Display in the Viewer
pca_widget

# ============================================================
# 3. Save interactive HTML
# ============================================================

html_file <- file.path(
  outdir,
  "TCGA_HNSCC_3D_PCA.html"
)

htmlwidgets::saveWidget(
  pca_widget,
  file = html_file,
  selfcontained = FALSE
)

# ============================================================
# 4. Render in the browser and export a high-resolution PNG
# ============================================================

png_file <- file.path(
  outdir,
  "TCGA_HNSCC_3D_PCA_WebGL_HD.png"
)

webshot2::webshot(
  url = normalizePath(html_file),
  file = png_file,
  vwidth = 1400,
  vheight = 1200,
  delay = 5,
  zoom = 3,
  cliprect = "viewport"
)

# ============================================================
# 5. Read and inspect the PNG
# ============================================================

pca_image <- magick::image_read(png_file)

print(magick::image_info(pca_image))

# Check whether the image is still a blank, solid-color image
pixel_data <- magick::image_data(
  pca_image,
  channels = "rgb"
)

stopifnot(
  length(unique(as.integer(pixel_data))) > 1
)

# Display the image
print(pca_image)

# ============================================================
# 6. Save a 600 dpi TIFF
# ============================================================

tiff_file <- file.path(
  outdir,
  "TCGA_HNSCC_3D_PCA_WebGL_600dpi.tiff"
)

magick::image_write(
  pca_image,
  path = tiff_file,
  format = "tiff",
  density = "600x600",
  compression = "lzw"
)

# ============================================================
# 7. Save the original PCA plotting data
# ============================================================

write.csv(
  pca_data,
  file.path(
    outdir,
    "TCGA_HNSCC_3D_PCA_Plot_Data.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 8. Save the group centroids
# ============================================================

write.csv(
  pca_centers,
  file.path(
    outdir,
    "PCA_Group_Centers.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 9. Check the output results
# ============================================================

cat("\nPCA image export completed!\n")

cat("Total number of samples: ", nrow(pca_data), "\n")

print(table(pca_data$group))

cat("\nImage information:\n")

print(magick::image_info(pca_image))

cat("\nOutput directory:\n")

cat(normalizePath(outdir), "\n")

library(rgl)
library(htmlwidgets)
library(webshot2)
library(magick)

# ============================================================
# Fix the black PCA image export issue in macOS without OpenGL
# Use WebGL for rendering and high-resolution export
# ============================================================

outdir <- "TCGA_HNSCC_3D_PCA"

dir.create(
  outdir,
  showWarnings = FALSE,
  recursive = TRUE
)

# ============================================================
# 1. Check the current 3D scene
# ============================================================

print(rgl::rgl.ids())

# ============================================================
# 2. Create a high-resolution WebGL 3D PCA plot
# ============================================================

pca_widget <- rgl::rglwidget(
  width = 1400,
  height = 1200
)

# Display in the Viewer
pca_widget

# ============================================================
# 3. Save interactive HTML
# ============================================================

html_file <- file.path(
  outdir,
  "TCGA_HNSCC_3D_PCA.html"
)

htmlwidgets::saveWidget(
  pca_widget,
  file = html_file,
  selfcontained = FALSE
)

# ============================================================
# 4. Render in the browser and export a high-resolution PNG
# ============================================================

png_file <- file.path(
  outdir,
  "TCGA_HNSCC_3D_PCA_WebGL_HD.png"
)

webshot2::webshot(
  url = normalizePath(html_file),
  file = png_file,
  vwidth = 1400,
  vheight = 1200,
  delay = 5,
  zoom = 3,
  cliprect = "viewport"
)

# ============================================================
# 5. Read and inspect the PNG
# ============================================================

pca_image <- magick::image_read(png_file)

print(magick::image_info(pca_image))

# Check whether the image is still a blank, solid-color image
pixel_data <- magick::image_data(
  pca_image,
  channels = "rgb"
)

stopifnot(
  length(unique(as.integer(pixel_data))) > 1
)

# Display the image
print(pca_image)

# ============================================================
# 6. Save a 600 dpi TIFF
# ============================================================

tiff_file <- file.path(
  outdir,
  "TCGA_HNSCC_3D_PCA_WebGL_600dpi.tiff"
)

magick::image_write(
  pca_image,
  path = tiff_file,
  format = "tiff",
  density = "600x600",
  compression = "lzw"
)

# ============================================================
# 7. Save the original PCA plotting data
# ============================================================

write.csv(
  pca_data,
  file.path(
    outdir,
    "TCGA_HNSCC_3D_PCA_Plot_Data.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 8. Save the group centroids
# ============================================================

write.csv(
  pca_centers,
  file.path(
    outdir,
    "PCA_Group_Centers.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 9. Check the output results
# ============================================================

cat("\nPCA image export completed!\n")

cat("Total number of samples: ", nrow(pca_data), "\n")

print(table(pca_data$group))

cat("\nImage information:\n")

print(magick::image_info(pca_image))

cat("\nOutput directory:\n")

cat(normalizePath(outdir), "\n")


####Improve plot aesthetics


