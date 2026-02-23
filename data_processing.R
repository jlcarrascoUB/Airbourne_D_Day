# Load necessary libraries
library(tidyverse)
library(ggplot2)

# Disable scientific notation for clearer coordinate viewing
options(scipen = 999) 

# --- 1. LOAD AND PREPARE 82nd AIRBORNE DATA ---

# Load individual drop zone datasets for the 82nd Division
df_T <- read.csv2("T drops.csv", header = FALSE)
colnames(df_T) <- c("x", "y")
df_T$Zone <- "T"

df_O <- read.csv2("O drops.csv", header = FALSE)
colnames(df_O) <- c("x", "y")
df_O$Zone <- "O"

df_N <- read.csv2("N drops.csv", header = FALSE)
colnames(df_N) <- c("x", "y")
df_N$Zone <- "N"

# Combine 82nd zones into a single dataframe
df_82 <- rbind(df_T, df_O, df_N)


# --- 2. LOAD AND PREPARE 101st AIRBORNE DATA ---

# Load individual drop zone datasets for the 101st Division
df_A <- read.csv2("A drops.csv", header = FALSE)
colnames(df_A) <- c("x", "y")
df_A$Zone <- "A"

df_C <- read.csv2("C drops.csv", header = FALSE)
colnames(df_C) <- c("x", "y")
df_C$Zone <- "C"

df_D <- read.csv2("D drops.csv", header = FALSE)
colnames(df_D) <- c("x", "y")
df_D$Zone <- "D"

# Combine 101st zones into a single dataframe
df_101 <- rbind(df_A, df_C, df_D)


# --- 3. COORDINATE TRANSFORMATION & MAP UNIFICATION ---

# Load control points (centroids) used to align two different map sources
centroids_82 <- read.csv2("centroids.csv", header = FALSE)
colnames(centroids_82) <- c("x", "y", "Zone")

centroids_101 <- read.csv2("centroids_2.csv", header = FALSE)
colnames(centroids_101) <- c("x", "y", "Zone")

# Create a reference table of control points from both map systems
punts_control <- data.frame(
  mapa1_x = centroids_82[,1],
  mapa1_y = centroids_82[,2],
  mapa2_x = centroids_101[,1],
  mapa2_y = centroids_101[,2]
)

# Build linear regression models to transform Map 2 coordinates into Map 1 system
model_x <- lm(mapa1_x ~ mapa2_x + mapa2_y, data = punts_control)
model_y <- lm(mapa1_y ~ mapa2_x + mapa2_y, data = punts_control)

# Apply the transformation to the 101st data to unify it with the 82nd map system
df_101_b <- df_101 %>%
  mutate(
    x_unificada = predict(model_x, newdata = data.frame(mapa2_x = x, mapa2_y = y)),
    y_unificada = predict(model_y, newdata = data.frame(mapa2_x = x, mapa2_y = y))
  )

# Reconstruct 101st dataframe with unified coordinates
df_101_c <- data.frame(x = df_101_b$x_unificada, y = df_101_b$y_unificada,
                       Zone = df_101_b$Zone, Division = "101st")

df_82$Division <- "82nd"

# Final merge of all airborne drops into a single master dataset
df_drops <- rbind(df_82, df_101_c)


# --- 4. DATA CLEANING: DUPLICATE DETECTION ---

# Identify coordinates that appear in more than one zone (overlap errors)
punts_duplicats <- df_drops %>%
  group_by(x, y) %>%
  filter(n() > 1) %>%
  ungroup()

if(nrow(punts_duplicats) > 0) {
  print("Conflict detected: Points assigned to multiple zones:")
  print(punts_duplicats)
} else {
  print("No exact duplicate coordinates found.")
}

# Visual verification of conflicting points in Zones O and N
df_conflictives <- df_drops %>% 
  filter(Zone %in% c("O", "N"))

df_conflictives$is_conflict <- (df_conflictives$x == punts_duplicats$x[1] & 
                                  df_conflictives$y == punts_duplicats$y[1])

# Plotting the conflict zone for manual review
ggplot(df_conflictives, aes(x = x, y = y, color = is_conflict)) +
  geom_point(aes(shape = is_conflict, size = is_conflict)) +
  scale_shape_manual(values = c("TRUE" = 17, "FALSE" = 16)) + 
  scale_size_manual(values = c("TRUE" = 4, "FALSE" = 1.5)) +
  theme_bw() +
  labs(title = "Detailed View of Zones O and N",
       subtitle = "Triangle indicates the detected duplicate point")


# --- 5. FINAL EXPORT ---

# Remove the duplicate entry from Zone N to maintain data integrity
df_drops <- df_drops %>%
  filter(!(x == punts_duplicats$x[1] & y == punts_duplicats$y[1] & Zone == "N"))

# Final check for duplicates
anyDuplicated(df_drops[, c("x", "y")])

# Export the clean dataset for spatial analysis in SPPA and DBSCAN
write.table(df_drops, file = "drops.txt", sep = "\t", quote = FALSE, row.names = FALSE)
