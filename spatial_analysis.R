# --- 1. LIBRARY LOADING ---
# Core utilities for data manipulation and visualization
library(tidyverse)
library(ggplot2)

# Spatial analysis (spatstat split into sub-packages for efficiency)
library(spatstat.geom)    # Objects: ppp (point patterns), owin (observation windows)
library(spatstat.explore) # Statistical tests: quadrat.test, cdf.test, density estimation

# Statistical and plotting tools
library(plotrix)          # Drawing geometric shapes (planned zone ellipses)
library(vegan)            # PERMANOVA (adonis2) for multivariate spatial variance
library(FSA)              # Post-hoc Dunn test for non-parametric comparisons
library(dbscan)           # Density-based spatial clustering of applications with noise
library(pairwiseAdonis)   # Pairwise PERMANOVA for inter-zone comparisons

# --- 2. DATA IMPORT & PREPARATION ---
# Import processed landing data and digitized planned zones
df_drops <- read.table("./data/drops.txt", header = TRUE)
df_PZ <- read.table("./data/PZ.txt", header = TRUE)

# Load theoretical target centroids (ground truth) for both divisions
centroids_82 <- read.csv2("./data/centroids_82.csv", header = FALSE)
centroids_82$Zone <- c("T","N","O","A","C","D")
colnames(centroids_82) <- c("x", "y", "Zone")

centroids_101 <- read.csv2("./data/centroids_101.csv", header = FALSE)
centroids_101$Zone <- c("T","N","O","A","C","D")
colnames(centroids_101) <- c("x", "y", "Zone")

# Ensure categorical variables are treated as factors
df_drops$Zone <- factor(df_drops$Zone)
df_drops$Division <- factor(df_drops$Division)

# Define a global observation window with a 5% buffer margin to avoid edge effects
x_range <- range(df_drops$x)
y_range <- range(df_drops$y)
margin <- 0.05
global_win <- spatstat.geom::owin(
  c(x_range[1] - diff(x_range) * margin, x_range[2] + diff(x_range) * margin),
  c(y_range[1] - diff(y_range) * margin, y_range[2] + diff(y_range) * margin)
)

# --- 3. SPATIAL RANDOMNESS TESTS (CSR) ---

# Function to evaluate Complete Spatial Randomness (CSR) per Drop Zone
analyze_zone_randomness <- function(zone_name, data) {
  sub_df <- data %>% filter(Zone == zone_name)
  win <- global_win
  p <- ppp(sub_df$x, sub_df$y, window = win)
  
  # Data cleaning: remove exact duplicates and apply tiny jitter to handle ties
  p <- unique(p)
  p <- spatstat.geom::rjitter(p, retry = TRUE)
  
  # Quadrant Test (evaluates spatial uniformity/intensity)
  q_test <- quadrat.test(p, nx = 3, ny = 3) 
  # Kolmogorov-Smirnov Test (evaluates distribution along the X-coordinate)
  ks_test <- cdf.test(p, "x")                
  
  data.frame(
    Zone = zone_name,
    n_sticks = npoints(p),
    p_value_quadrat = q_test$p.value,
    p_value_ks = ks_test$p.value,
    is_random_quadrat = ifelse(q_test$p.value > 0.05, "YES", "NO"),
    is_random_ks = ifelse(ks_test$p.value > 0.05, "YES", "NO")
  )
}

# Run randomness diagnostics across all zones
randomness_results <- lapply(levels(df_drops$Zone), function(z) {
  analyze_zone_randomness(z, df_drops)
}) %>% bind_rows()

print(randomness_results)

# --- 4. KERNEL DENSITY ESTIMATION (KDE) ---

# Define a focused map window for visualization
map_win <- spatstat.geom::owin(c(-15, 3), c(-15, 7))

# Generate standardized density surfaces (sigma = 1 mile) for inter-zone comparison
comparable_densities <- lapply(levels(df_drops$Zone), function(z) {
  sub_df <- subset(df_drops, Zone == z)
  p <- spatstat.geom::ppp(sub_df$x, sub_df$y, window = map_win)
  den <- spatstat.explore::density.ppp(p, sigma = 1)  
  return(list(zone = z, density = den))
})

# Normalize color scale to the global maximum density for accurate visual comparison
max_den <- max(sapply(comparable_densities, function(x) max(x$density)))

# Plotting output grid
par(mfrow = c(2, 3), mar = c(3, 3, 5, 2))
for(res in comparable_densities) {
  plot(res$density, 
       main = paste("Zone", res$zone), 
       zlim = c(0, max_den), 
       col = rainbow(100))
  
  # Overlay theoretical target centroid and tactical ellipse (1 x 0.5 miles)
  centro <- centroids_82[centroids_82$Zone == res$zone, ]
  if(nrow(centro) > 0) {
    draw.ellipse(x = centro$x, y = centro$y, a = 1, b = 0.5, 
                 border = "black", lwd = 2, lty = 2)
    points(centro$x, centro$y, pch = 3, col = "black", cex = 1.2)
  }
}
dev.off()

# --- 5. DISTANCE-TO-CENTROID & MULTIVARIATE ANALYSIS ---

# Calculate Euclidean distance (error) between actual landing and planned centroid
df_analysis <- df_drops %>%
  left_join(centroids_82, by = "Zone") %>%
  rename(x_actual = x.x, y_actual = y.x, x_target = x.y, y_target = y.y) %>%
  mutate(dist_to_centroid = sqrt((x_actual - x_target)^2 + (y_actual - y_target)^2))

# Multivariate analysis of variance (PERMANOVA) to test spatial landing differences
coords <- df_analysis[, c("x_actual", "y_actual")]
permanova_res <- adonis2(coords ~ Zone, data = df_analysis, 
                         method = "euclidean", permutations = 999)
print(permanova_res)

# Pairwise PERMANOVA for post-hoc zone-to-zone identification
post_hoc_permanova <- pairwise.adonis(coords, factors = df_analysis$Zone, sim.method = "euclidean")
print(post_hoc_permanova)

# Non-parametric Kruskal-Wallis test for landing error variance
kruskal_res <- kruskal.test(dist_to_centroid ~ Zone, data = df_analysis)
print(kruskal_res)

# Dunn Post-hoc test with Benjamini-Hochberg p-adjustment
dunn_res <- dunnTest(df_analysis$dist_to_centroid, g = df_analysis$Zone, method = "bh")
print(dunn_res$res[dunn_res$res$P.adj < 0.05, ])

# Figure 4: Violin plot of error distribution by Division and Zone
ggplot(df_analysis, aes(x = Zone, y = dist_to_centroid, fill = Division)) +
  geom_violin(alpha = 0.5, trim = FALSE) +
  geom_boxplot(width = 0.1, color = "black", outlier.shape = NA) +
  theme_minimal() +
  labs(title = "Landing Error Distribution", 
       y = "Distance to Centroid (miles)", x = "Drop Zone") +
  scale_fill_manual(values = c("82nd" = "#E41A1C", "101st" = "#377EB8"))

# --- 6. LANDING SUCCESS RATE (GEOMETRIC CRITERIA) ---
library(sp)

# Function to determine if a point (stick) is located within the Planned Zone polygon
calculate_pz_success <- function(sticks, pz_points) {
  # Calculate convex hull to define the closed perimeter of the digitized DZ
  hull_idx <- chull(pz_points$x, pz_points$y)
  perimeter_x <- pz_points$x[hull_idx]
  perimeter_y <- pz_points$y[hull_idx]
  
  # Return binary vector (1 = Inside, 0 = Outside)
  as.integer(point.in.polygon(sticks$x, sticks$y, perimeter_x, perimeter_y) > 0)
}

# Apply success logic per zone
df_logic <- df_drops %>%
  group_by(Zone) %>%
  group_modify(~ {
    current_pz <- df_PZ %>% filter(Zone == .y$Zone)
    if(nrow(current_pz) > 0) {
      .x$success <- calculate_pz_success(.x, current_pz)
    } else {
      .x$success <- NA
    }
    return(.x)
  }) %>%
  ungroup()

# Generate success metrics table
success_summary <- df_logic %>%
  filter(!is.na(success)) %>%
  group_by(Zone, Division) %>%
  summarise(
    n_sticks = n(), 
    n_success = sum(success), 
    success_rate = (n_success / n_sticks) * 100,
    .groups = "drop"
  ) %>%
  arrange(desc(success_rate))

print(success_summary)

# Chi-squared test for independence between Zone and Landing Success
chisq_res <- chisq.test(table(df_logic$Zone, df_logic$success))
print(chisq_res)

# --- 7. CLUSTER ANALYSIS (DBSCAN) ---


# Run DBSCAN (eps = 0.5 miles, minPts = 20)
# eps: 0.5 miles radius for tactical unit cohesion
# minPts: Minimum stick count to be considered a functional cluster
dbscan_res <- dbscan(coords, eps = 0.5, minPts = 40)
df_analysis$cluster_db <- as.factor(dbscan_res$cluster)
df_analysis$cluster_db <- ifelse(df_analysis$cluster_db == 0, "Noise", paste("Cluster", df_analysis$cluster_db))

dbcv_score <- dbscan::dbcv(coords, dbscan_res$cluster)
dbcv_score$score

# Visualization of detected tactical clusters vs. spatial noise
ggplot(df_analysis, aes(x = x_actual, y = y_actual, color = cluster_db)) +
  geom_point(alpha = 0.7, size = 1) +
  scale_color_brewer(palette = "Paired") + 
  theme_minimal() +
  labs(title = "Tactical Cohesion: DBSCAN Clustering", color = "Tactical Unit",
       x = "Relative Easting (miles)", y = "Relative Northing (miles)")

# --- 8. UNIT COHESION METRICS ---

# Cross-tabulate Drop Zones vs. Clusters to evaluate unit fragmentation/cohesion
cohesion_matrix <- table(df_analysis$Zone, df_analysis$cluster_db)
addmargins(cohesion_matrix)

cluster_distribution <- prop.table(cohesion_matrix, margin = 2) * 100
round(cluster_distribution, 1)

# Calculate percentage of unit distribution across detected clusters
# (Purity and fragmentation metrics)
unit_fragmentation <- prop.table(cohesion_matrix, margin = 1) * 100
round(unit_fragmentation, 1)
