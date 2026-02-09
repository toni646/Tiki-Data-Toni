# ==============================================================================
# ==============================================================================
#                               MVA - Project
#                           LaLiga EASports 24/25
#                 Toni Lopera, Oriol Parera & Pau Martínez
# ==============================================================================
# ==============================================================================

# ==============================================================================
# 0. LIBRARIES & SETUP
# ==============================================================================

# Clear environment and previous plots
if(!is.null(dev.list())) dev.off()
rm(list = ls())

# Data Manipulation & General
library(readr)
library(dplyr)
library(stringr)

# Visualization
library(ggplot2)
library(gridExtra)
library(corrplot)
library(ggrepel)

# Multivariate Analysis & Imputation
library(missMDA)
library(FactoMineR)
library(factoextra)
library(caret)

# Clustering & Distances
library(cluster)
library(stats)

# Statistics & Transformations
library(MASS)
library(EnvStats)
library(biotools)
library(klaR)

# ==============================================================================
# ==============================================================================
#                       1. DATA PREPROCESSING & CLEANING
# ==============================================================================
# ==============================================================================

# Load dataset and convert key variables to factors
laliga2425_player_stats <- read_csv("laliga2425_player_stats.csv")

laliga2425_player_stats$Nation <- factor(laliga2425_player_stats$Nation)
laliga2425_player_stats$Pos <- factor(laliga2425_player_stats$Pos)
laliga2425_player_stats$Squad <- factor(laliga2425_player_stats$Squad)

# Create per 90-minute metrics
laliga2425_player_stats$xG.90 <- laliga2425_player_stats$xG/laliga2425_player_stats$Min * 90
laliga2425_player_stats$xA.90 <- laliga2425_player_stats$xA/laliga2425_player_stats$Min * 90

# Filter out goalkeepers (GK) and clean position variable
laliga2425_player_stats <- laliga2425_player_stats[laliga2425_player_stats$Pos != "GK", ]
laliga2425_player_stats$Pos <- substr(laliga2425_player_stats$Pos, 1, 2)
laliga2425_player_stats$Pos <- factor(laliga2425_player_stats$Pos)

# --- Handling Duplicates (Player Aggregation) ---
df <- laliga2425_player_stats

df_combined <- df %>%
  group_by(Player) %>%
  summarise(
    # Keep identity from the row with the most minutes played
    Nation = Nation[which.max(Min)],
    Pos    = Pos[which.max(Min)],
    Squad  = Squad[which.max(Min)],
    Age    = Age[which.max(Min)],
    
    # Sum cumulative statistics
    MP        = sum(MP, na.rm=TRUE),
    Starts    = sum(Starts, na.rm=TRUE),
    Min       = sum(Min, na.rm=TRUE),
    Gls       = sum(Gls, na.rm=TRUE),
    Ast       = sum(Ast, na.rm=TRUE),
    `G+A`     = sum(`G+A`, na.rm=TRUE),
    xG        = sum(xG, na.rm=TRUE),
    Sh        = sum(Sh, na.rm=TRUE),
    SoT       = sum(SoT, na.rm=TRUE),
    FK        = sum(FK, na.rm=TRUE),
    PK        = sum(PK, na.rm=TRUE),
    G.Sh      = sum(G.Sh, na.rm=TRUE),
    G.SoT     = sum(G.SoT, na.rm=TRUE),
    Cmp       = sum(Cmp, na.rm=TRUE),
    xA        = sum(xA, na.rm=TRUE),
    Tkl       = sum(Tkl, na.rm=TRUE),
    TklW      = sum(TklW, na.rm=TRUE),
    Blocks    = sum(Blocks, na.rm=TRUE),
    Int       = sum(Int, na.rm=TRUE),
    Clr       = sum(Clr, na.rm=TRUE),
    Err       = sum(Err, na.rm=TRUE),
    Touches   = sum(Touches, na.rm=TRUE),
    `Def.3rd` = sum(`Def.3rd`, na.rm=TRUE),
    `Mid.3rd` = sum(`Mid.3rd`, na.rm=TRUE),
    `Att.3rd` = sum(`Att.3rd`, na.rm=TRUE),
    Carries   = sum(Carries, na.rm=TRUE),
    TotDist   = sum(TotDist, na.rm=TRUE),
    Subs      = sum(Subs, na.rm=TRUE),
    YCrd      = sum(YCrd, na.rm=TRUE),
    RCrd      = sum(RCrd, na.rm=TRUE),
    `2YCrd`   = sum(`2YCrd`, na.rm=TRUE),
    Fls       = sum(Fls, na.rm=TRUE),
    
    # Simple mean for wages
    `Annual Wages` = mean(`Annual Wages`, na.rm=TRUE),
    
    # Recalculate per 90 min variables
    `Sh.90`  = Sh / Min * 90,
    `SoT.90` = SoT / Min * 90,
    `xG.90`  = xG / Min * 90,
    `xA.90`  = xA / Min * 90,
    
    # Weighted combination for percentages and other metrics
    `Cmp%`   = sum(Cmp * `Cmp%`, na.rm=TRUE) / sum(Cmp, na.rm=TRUE),
    `ShCmp%` = sum(Cmp * `ShCmp%`, na.rm=TRUE) / sum(Cmp, na.rm=TRUE),
    `MdCmp%` = sum(Cmp * `MdCmp%`, na.rm=TRUE) / sum(Cmp, na.rm=TRUE),
    `LgCmp%` = sum(Cmp * `LgCmp%`, na.rm=TRUE) / sum(Cmp, na.rm=TRUE),
    PPM      = sum(MP * PPM, na.rm = TRUE) / sum(MP, na.rm=TRUE),
    
    # Shot accuracy and dribbling
    `SoT.r` = SoT / Sh,
    Drib    = sum(Drib * Min, na.rm=TRUE) / sum(Min, na.rm=TRUE),
    `SDrib%` = sum(`SDrib%` * Min, na.rm=TRUE) / sum(Min, na.rm=TRUE)
  ) %>%
  ungroup()

laliga2425_player_stats <- df_combined
rm(df, df_combined)

# --- Data Filtering and Imputation ---

# Filter players with less than 500 minutes to ensure statistical stability
rel.obs <- which(laliga2425_player_stats$Min >= 500)
df <- laliga2425_player_stats[rel.obs, ]

# PCA imputation for missing values (missMDA)
df$log_wages <- log1p(df$`Annual Wages`)
num_vars <- sapply(df, is.numeric)
res.comp <- estim_ncpPCA(df[, num_vars], ncp.max = 5)
imput <- imputePCA(df[, num_vars], ncp = res.comp$ncp)

# Assign imputed values and revert logarithmic transformation
df_imput <- as.data.frame(imput$completeObs)
df_imput$`Annual Wages` <- expm1(df_imput$log_wages)
df[, names(df_imput)] <- df_imput
df$log_wages <- NULL

rm(df_imput, imput, res.comp)

# --- Correlation Analysis and Variable Selection ---

# Initial correlation matrix to identify redundant variables
df_num <- df[, sapply(df, is.numeric)]
M <- cor(df_num, use = "complete.obs")

corrplot(M, method = "circle", order = "hclust", tl.col = "red", tl.cex = 0.7, addCoef.col = NULL)  

# Remove uncorrelated or uninformative variables
# !!! CORRECCIÓN AQUÍ: Usamos dplyr::select explícitamente !!!
excluded.vars <- c("FK", "G.Sh", "G.SoT", "SoT.r", "Err", "RCrd", "2YCrd", "YCrd", "SDrib%", "LgCmp%", "PPM", "Subs")
df <- as.data.frame(df %>% dplyr::select(-all_of(excluded.vars)))

# Set row names and remove Player column
players <- df$Player
rownames(df) <- players
df$Player <- NULL

corrplot(M, method = "circle", order = "hclust", tl.col = "red", tl.cex = 0.7, addCoef.col = NULL)  

# --- Categorical Variables Creation ---

# Categorize wages
df$f.wage <- cut(df$`Annual Wages`, 
                 breaks = c(0, 620000, 2000000, 7000000, 100000000),
                 labels = c("<620K", "[620K, 2M)", "[2M, 7M]", ">7M"),
                 include.lowest = T)

# Categorize age (Developing, Peak, Veteran)
df$f.age <- cut(df$Age, 
                breaks = c(0, 23, 28, 32, 100),
                labels = c("Developing (17-23)", "Peak (24-28)", "Experienced (29-32)", "Veteran (33+)"),
                include.lowest = TRUE)

# Create binary variable for foreigners
df$Foreigner <- ifelse(df$Nation == "ESP", "Foreigner.No", "Foreigner.Yes")
df$Foreigner <- as.factor(df$Foreigner)

# --- High Correlation Visualization ---

# Recalculate correlations with the clean dataset
df_num <- df[, sapply(df, is.numeric)]
M <- cor(df_num, use = "pairwise.complete.obs")

# Identify pairs with high correlation (> 0.8)
M_temp <- M
M_temp[lower.tri(M_temp, diag = TRUE)] <- 0
indices_altos <- which(abs(M_temp) > 0.8, arr.ind = TRUE)

# Generate list of scatter plots
lista_plots <- list()
for (i in 1:nrow(indices_altos)) {
  var_x <- rownames(M)[indices_altos[i, 1]]
  var_y <- colnames(M)[indices_altos[i, 2]]
  val_cor <- round(M[indices_altos[i, 1], indices_altos[i, 2]], 2)
  
  p <- ggplot(df, aes(x = .data[[var_x]], y = .data[[var_y]])) + 
    geom_point(alpha = 0.5, color = "steelblue") +
    geom_smooth(method = "lm", color = "darkred", se = FALSE) +
    labs(subtitle = paste("Corr:", val_cor), x = var_x, y = var_y) +
    theme_bw() +
    theme(plot.subtitle = element_text(size = 9, face = "bold"))
  
  lista_plots[[i]] <- p
}

# Print plots in a paginated grid
plots_por_pagina <- 6
total_plots <- length(lista_plots)
num_paginas <- ceiling(total_plots / plots_por_pagina)
cat("Generating", num_paginas, "pages with plots.\n")
for (i in 1:num_paginas) {
  inicio <- (i - 1) * plots_por_pagina + 1
  fin <- min(i * plots_por_pagina, total_plots)
  paquete_actual <- lista_plots[inicio:fin]
  grid.arrange(grobs = paquete_actual, ncol = 3, nrow = 2)
}

# ==============================================================================
# ==============================================================================
#                   2. PRINCIPAL COMPONENT ANALYSIS (PCA)
# ==============================================================================
# ==============================================================================

# --- Data Preparation ---
# Select active variables and scale numeric data
# !!! CORRECCIÓN AQUÍ: Usamos dplyr::select explícitamente !!!
df_scaled <- df %>% dplyr::select(-c("xG.90", "xA.90", "SoT.90", "Sh.90", "Nation"))

df_scaled[, sapply(df_scaled, is.numeric)] <- scale(df_scaled[, sapply(df_scaled, is.numeric)])
rownames(df_scaled) <- rownames(df)

# Define supplementary variables
vars.aux.num <- c("Min", "Starts", "MP", "Gls", "Ast", "G+A", 
                  "TklW", "SoT", "PK", "Age", "Annual Wages")
vars.aux.cat <- c("Pos", "Squad", "f.age", "f.wage", "Foreigner")

# --- Execute PCA ---
res.pca <- PCA(df_scaled,
               scale.unit = F,
               graph = F,
               quanti.sup = vars.aux.num,
               quali.sup = vars.aux.cat)

# --- Dimensionality Analysis (Scree Plot) ---
plot(res.pca$eig[, 1], 
     type = "b",
     xlab = "Principal Component",
     ylab = "Eigenvalue",
     main = "Scree Plot\n Kaiser's Rule",
     pch = 19,
     col = "blue",
     ylim = c(0, max(res.pca$eig[, 1]) + 0.5))

abline(h = 1, col = "red", lty = 2, lwd = 2)
legend("topright", legend = c("Eigenvalues", "Kaiser (eigenvalue = 1)"),
       col = c("blue", "red"), lty = c(1, 2), lwd = 2, pch = c(19, NA), cex = 0.7)
points(res.pca$eig[1:4, 1], col = 'red', pch = 16, cex = 1.5)

plot(res.pca$eig[, 3],
     type = 'b',
     xlab = "Principal Component",
     ylab = "%",
     main = "Scree Plot\n Cumulative % variance",
     pch = 19,
     col = "darkgreen",
     ylim = c(35, 105))
grid()

# --- Visualization of Variables ---
p1var <- fviz_pca_var(res.pca,
                      col.var = "contrib",
                      gradient.cols = c("grey60", "black"), 
                      repel = TRUE,
                      labelsize = 3.5,
                      col.quanti.sup = "blue",
                      title = ""
) + theme(legend.position = "none")

p2var <- fviz_pca_var(res.pca,
                      col.var = "contrib",
                      axes = c(1,3),
                      gradient.cols = c("grey60", "black"), 
                      repel = TRUE,
                      labelsize = 3.5,
                      col.quanti.sup = "blue",
                      title = ""
)
grid.arrange(p1var, p2var, nrow = 1, ncol = 2)

# --- Visualization of Individuals ---
p1ind <- fviz_pca_ind(
  res.pca, 
  axes = c(1, 2),
  habillage = df_scaled$Pos,
  palette = "aaas",
  title = "",
  xlab = "Dim 1: Participation (41.2%)",
  ylab = "Dim 2: Offensiveness (23.7%)"
) + xlim(-8, 10) + ylim(-7, 15) + theme(legend.position = "none")

p2ind <- fviz_pca_ind(
  res.pca, 
  axes = c(1, 3),
  habillage = df_scaled$Pos,
  palette = "aaas",
  title = "",
  xlab = "Dim 1: Participation (41.2%)",
  ylab = "Dim 3: Control vs Disruption (13.3%)"
) + xlim(-10, 12) + ylim(-5, 10)

grid.arrange(p1ind, p2ind, ncol = 2)

# --- Extreme Individuals Analysis ---
coords <- as.data.frame(res.pca$ind$coord)
get_extremes <- function(df, dim_name) {
  top_4 <- head(df[order(df[[dim_name]], decreasing = TRUE), ], 4)
  bottom_4 <- head(df[order(df[[dim_name]], decreasing = FALSE), ], 4)
  cat("\n=== ANALYSIS OF", dim_name, "===\n")
  cat("--- TOP 4 PLAYERS ---\n"); print(rownames(top_4))
  cat("--- BOTTOM 4 PLAYERS ---\n"); print(rownames(bottom_4))
}
for(i in 1:3) { get_extremes(coords, paste0("Dim.", i)) }

# ==============================================================================
# ==============================================================================
#                   3. MULTIDIMENSIONAL SCALING (MDS)
# ==============================================================================
# ==============================================================================

# Calculate Gower distances
df_dist <- daisy(df, metric = "gower")

# Apply MDS keeping 3 dimensions
res.mds <- cmdscale(df_dist, eig=TRUE, k = 3)
print(res.mds$GOF)

# --- Eigenvalues and Variance ---
eig <- res.mds$eig
plot(eig, type="b", main="Eigenvalues (Scree Plot)")
abline(h=mean(eig), col='red')

pos_eig <- eig[eig > 0]
var_expl <- pos_eig / sum(pos_eig)
cum_var  <- cumsum(var_expl)

plot(var_expl, type="b", pch=16, col='darkgreen',
     xlab="Dimension", ylab="Proportion of variance",
     ylim=c(0, max(cum_var) * 1.1)) 
lines(cum_var, col='blue', type="b", pch=16, lty=2)
legend("topright", legend = c("Individual variance", "Cumulative variance"),
       pch = c(16, 16), lty = c(1, 2), col = c("darkgreen", "blue"), bg = "white", cex = 0.8)

# --- Coordinate Visualization ---
x <- res.mds$points[,1]; y <- res.mds$points[,2]; z <- res.mds$points[,3]

plot(x, y, xlab="Coordinate 1", ylab="Coordinate 2", type="n") 
text(x, y, labels = row.names(df), cex=.5)

plot(x, z, xlab="Coordinate 1", ylab="Coordinate 3", type="n") 
text(x, z, labels = row.names(df), cex=.5)

# --- Interpretation (Correlations) ---
S <- cor(res.mds$points, df[,sapply(df,is.numeric)])
corrplot(S)

# --- Cluster Visualization by Categories ---
# By Position
cols <- as.numeric(df$Pos)
plot(x, y, xlab="Coordinate 1", ylab="Coordinate 2", type="n", main="MDS by Position")
text(x, y, labels = row.names(df), cex=.5, col = cols)
legend("topright", legend = levels(df$Pos), col = seq_along(levels(df$Pos)), pch = 16, cex = .8)

# By Wage (Dim 1 vs 3)
cols <- as.numeric(df$f.wage)
plot(x, z, xlab="Coordinate 1", ylab="Coordinate 3", type="n", main="MDS by Wage (Dim 1-3)")
text(x, z, labels = row.names(df), cex=.5, col = cols)
legend("topright", legend = levels(df$f.wage), col = seq_along(levels(df$f.wage)), pch = 16, cex = .8)

# By Squad (Top 3)
cols <- rep("black", nrow(df)) 
cols[df$Squad == "Barcelona"] <- "red"
cols[df$Squad == "Atlético Madrid"] <- "blue"
cols[df$Squad == "Real Madrid"] <- "gold"
plot(x, y, xlab="Coordinate 1", ylab="Coordinate 2", type="n", main="MDS by Top 3 Teams")
text(x, y, labels = row.names(df), cex=.5, col = cols)
legend("topright", legend = c("Barcelona", "Atlético Madrid", "Real Madrid", "Other teams"),
       col = c("red", "blue", "gold", "black"), pch = 16, cex = .8)

# By Age
cols <- as.numeric(df$f.age)
plot(x, z, xlab="Coordinate 1", ylab="Coordinate 3", type="n", main="MDS by Age (Dim 1-3)")
text(x, z, labels = row.names(df), cex=.5, col = cols)
legend("topright", legend = levels(df$f.age), col = seq_along(levels(df$f.age)), pch = 16, cex = .8)


# ==============================================================================
# ==============================================================================
#                   4. MULTIPLE CORRESPONDENCE ANALYSIS (MCA)
# ==============================================================================
# ==============================================================================

# ==============================================================================
# 4.1 DATA PREPARATION (DISCRETIZATION)
# ==============================================================================

# Create a subset for MCA excluding specific continuous or redundant variables
# Note: We exclude 'Nation' due to imbalance (High cardinality of non-Spanish)
df_mca <- df %>% dplyr::select(-c("xG.90", "xA.90", "SoT.90", "Sh.90", "TklW", "SoT", "Nation", "Age", "Annual Wages"))

# Identify numeric variables to convert into binary factors
num_vars <- names(df_mca)[sapply(df_mca, is.numeric)]

# Loop to binarize numerical variables ("Above Average" vs "Below Average")
for (v in num_vars) {
  avg <- mean(df_mca[[v]], na.rm = TRUE)
  
  df_mca[[v]] <- ifelse(df_mca[[v]] >= avg,
                        paste0(v, ".above_avg"),
                        paste0(v, ".below_avg"))
  
  df_mca[[v]] <- factor(df_mca[[v]])
}

summary(df_mca)

# ==============================================================================
# 4.2 EXECUTE MCA
# ==============================================================================

# Run MCA using FactoMineR
# Qualitative supplementary variables: Goals, Assists, G+A, Squad, Foreigner, Starts
res.mca <- MCA(
  df_mca,
  graph = F,
  quali.sup = which(names(df_mca) %in% c("Gls", "Ast", "G+A", "Squad", "Foreigner", "Starts"))
)

# ==============================================================================
# 4.3 DIMENSIONALITY ASSESSMENT (SCREE PLOT)
# ==============================================================================

# Calculate number of dimensions exceeding the average eigenvalue
avg_eigen <- mean(res.mca$eig[,2])
n_dims_kept <- length(res.mca$eig[ res.mca$eig[,2] > avg_eigen, 1])

cat("Average Eigenvalue Threshold (%):", round(avg_eigen, 2), "%\n")
cat("Dimensions to keep:", n_dims_kept, "\n")

# Plot Scree Plot
plot(res.mca$eig[, 2], 
     type = "b",
     xlab = "Dimension",
     ylab = "% of variance",
     main = "MCA Scree Plot",
     pch = 19,
     col = "darkgreen",
     ylim = c(0, max(res.mca$eig[, 2]) + 0.5))

# ==============================================================================
# 4.4 VARIABLE VISUALIZATION (BASIC)
# ==============================================================================

# Quick inspection of variable correlations with dimensions
p1mca <- plot(res.mca, choix = 'var', axes = c(1, 2), title = "Dims 1-2") 
p2mca <- plot(res.mca, choix = 'var', axes = c(3, 4), title = "Dims 3-4") 

grid.arrange(p1mca, p2mca, ncol = 2)

# Check higher dimensions
plot(res.mca, choix = 'var', axes = c(4, 5), title = "Dims 4-5") 
plot(res.mca, choix = 'var', axes = c(3, 5), title = "Dims 3-5")

# ==============================================================================
# 4.5 ADVANCED VISUALIZATION: DIMENSIONS 1 & 2
# ==============================================================================

# Define categories for coloring
levels_squad   <- unique(df_mca$Squad)
levels_pos     <- unique(df_mca$Pos)
levels_age     <- unique(df_mca$f.age)
levels_wage    <- unique(df_mca$f.wage)
vars_perf      <- c("Gls", "Ast", "G\\+A", "Starts") 
regex_perf     <- paste0("^(", paste(vars_perf, collapse="|"), ")\\.")

# Define Custom Palette
my_vibrant_colors <- c(
  "BelowAvg"     = "orange",
  "AboveAvg"     = "purple",
  "Squad"        = "blue",
  "Performance"  = "darkgreen",
  "Position"     = "red",
  "Wage"         = "brown",
  "Other"        = "grey40"
)

# Labeling Function
get_label <- function(names) {
  case_when(
    names %in% levels_squad    ~ "Squad",
    names %in% levels_pos      ~ "Position",
    names %in% levels_wage     ~ "Wage",
    str_detect(names, regex_perf) ~ "Performance",
    str_detect(names, "\\.above_avg$") ~ "AboveAvg",
    str_detect(names, "\\.below_avg$") ~ "BelowAvg",
    TRUE ~ "Other"
  )
}

# Extract Coordinates (Active & Supplementary)
coords_active <- as.data.frame(res.mca$var$coord)
coords_active$name <- rownames(coords_active); coords_active$type <- "Active"

if (!is.null(res.mca$quali.sup)) {
  coords_sup <- as.data.frame(res.mca$quali.sup$coord)
  coords_sup$name <- rownames(coords_sup); coords_sup$type <- "Supplementary"
  all_coords <- rbind(coords_active, coords_sup)
} else {
  all_coords <- coords_active
}

# Assign groups and styles
all_coords$group <- get_label(all_coords$name)
all_coords$color <- my_vibrant_colors[all_coords$group]
all_coords$shape <- ifelse(all_coords$type == "Active", 17, 15)

# Filter for Plot 1 (Dim 1-2): Keep main structural variables
all_coords_p1 <- all_coords %>%
  filter(
    str_detect(name, "\\.above_avg$|\\.below_avg$") | 
      name %in% c(levels_squad, levels_pos, levels_wage)
  )

# Plot Dim 1 vs Dim 2
ggplot(all_coords_p1, aes(x = `Dim 1`, y = `Dim 2`)) +
  geom_point(aes(color = group, shape = shape), size = 3) +
  geom_text(aes(label = name, color = group), size = 4, vjust = -0.5) +
  scale_color_manual(values = my_vibrant_colors) +
  scale_shape_identity() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  labs(
    title = "MCA: Dimensions 1 & 2",
    x = paste0("Dim1 (", round(res.mca$eig[1, 2], 1), "%)"),
    y = paste0("Dim2 (", round(res.mca$eig[2, 2], 1), "%)")
  ) +
  theme_minimal() + theme(legend.position = "right")

# ==============================================================================
# 4.6 ADVANCED VISUALIZATION: DIMENSIONS 3 & 4
# ==============================================================================

# Extended Palette for Dim 3-4 specific vars
levels_foreign <- unique(df_mca$Foreigner)
my_vibrant_colors["Foreigner"] <- "#39FF14"
my_vibrant_colors["Age"] <- "#FF1493"

# Update Label Function for Dim 3-4
get_label_34 <- function(names) {
  case_when(
    names %in% levels_squad    ~ "Squad",
    names %in% levels_pos      ~ "Position",
    names %in% levels_foreign  ~ "Foreigner",
    names %in% levels_age      ~ "Age",
    names %in% levels_wage     ~ "Wage",
    TRUE ~ "Other"
  )
}

# Prepare Coordinates for Dim 3-4
# Note: Re-using the coordinate extraction logic but for columns 3 and 4
coords_active_34 <- as.data.frame(res.mca$var$coord)
coords_active_34$name <- rownames(coords_active_34); coords_active_34$type <- "Active"

if (!is.null(res.mca$quali.sup)) {
  coords_sup_34 <- as.data.frame(res.mca$quali.sup$coord)
  coords_sup_34$name <- rownames(coords_sup_34); coords_sup_34$type <- "Supplementary"
  all_coords_34 <- rbind(coords_active_34, coords_sup_34)
} else {
  all_coords_34 <- coords_active_34
}

all_coords_34$group <- get_label_34(all_coords_34$name)
all_coords_34$shape <- ifelse(all_coords_34$type == "Active", 17, 15)

# Filter: Exclude Performance variables to focus on Demographics/Status
all_coords_filtrado <- all_coords_34 %>%
  filter(!str_detect(name, "\\.above_avg$|\\.below_avg$"))

# Plot Dim 3 vs Dim 4
ggplot(all_coords_filtrado, aes(x = `Dim 3`, y = `Dim 4`)) +
  geom_point(aes(color = group, shape = shape), size = 3) +
  geom_text(aes(label = name, color = group), size = 5, vjust = -0.5) +
  scale_color_manual(values = my_vibrant_colors) +
  scale_shape_identity() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  labs(
    title = "MCA: Dimensions 3 & 4",
    x = paste0("Dim 3 (", round(res.mca$eig[3, 2], 1), "%)"),
    y = paste0("Dim 4 (", round(res.mca$eig[4, 2], 1), "%)")
  ) +
  theme_minimal() +
  theme(legend.position = "right") +
  ylim(-1, 1.7) + xlim(-0.85, 2)

# ==============================================================================
# 4.7 INDIVIDUALS VISUALIZATION
# ==============================================================================

# Individuals Map: Dim 1 vs 2
fviz_mca_ind(res.mca, axes = c(1,2)) + ylim(-0.8,1.1)

# Individuals Map: Dim 3 vs 4
fviz_mca_ind(res.mca, axes = c(3,4)) + ylim(-0.68, 0.8)

# ==============================================================================
# 4.8 "AVERAGE INDIVIDUAL" ANALYSIS (CLOSEST TO CENTROID)
# ==============================================================================

# Extract individual coordinates
ind_coords <- res.mca$ind$coord

# --- Find average player for Dims 1 & 2 ---
dist_12 <- sqrt(ind_coords[, 1]^2 + ind_coords[, 2]^2)
idx_12 <- which.min(dist_12)

cat("\n=== AVERAGE PLAYER (DIMS 1 & 2) ===\n")
cat("Player:", rownames(ind_coords)[idx_12], "\n")
cat("Distance to Origin:", round(dist_12[idx_12], 4), "\n")

# --- Find average player for Dims 3 & 4 ---
dist_34 <- sqrt(ind_coords[, 3]^2 + ind_coords[, 4]^2)
idx_34 <- which.min(dist_34)

cat("\n=== AVERAGE PLAYER (DIMS 3 & 4) ===\n")
cat("Player:", rownames(ind_coords)[idx_34], "\n")
cat("Distance to Origin:", round(dist_34[idx_34], 4), "\n")

# View details of these specific players in original dataset
# (df is NOT modified in this section, only read)
# print(df[rownames(df) %in% c(rownames(ind_coords)[idx_12], rownames(ind_coords)[idx_34]), ])


# ==============================================================================
# ==============================================================================
#                   5. CLUSTER ANALYSIS (HCA & K-MEANS)
# ==============================================================================
# ==============================================================================

# Define scouting variables for clustering
vars_scouting <- c(
  "Gls", "Sh", "SoT", "Drib", "Ast", 
  "Touches", "Cmp", "Cmp%", "Carries", "TotDist", 
  "Tkl", "TklW", "Int", "Blocks", "Clr", 
  "Fls", "Def.3rd", "Mid.3rd", "Att.3rd"
)

# Scale data
df_scouting <- df[, vars_scouting]
df_scaled <- scale(df_scouting)

# --- Hierarchical Clustering (Dendrogram) ---
set.seed(123)
d <- dist(df_scaled, method = "euclidean")
hc_fit <- hclust(d, method = "ward.D2")

fviz_dend(hc_fit, show_labels = FALSE, rect = TRUE, k = 3, main = "Hierarchical Clustering Dendrogram")
groups <- cutree(hc_fit, k = 3)

# --- Validation Metrics ---
# Elbow Method
wss <- c()
for (i in 2:10) {
  set.seed(123) 
  k_temp <- kmeans(df_scaled, centers = i, nstart = 25)
  wss[i - 1] <- k_temp$tot.withinss
}
plot(2:10, wss, type = "b", pch = 19, frame = FALSE,
     xlab = "Number of Clusters (k)", ylab = "TWSS", main = "Elbow Method")

# Silhouette Method
par(mfrow = c(1, 3)) 
for (k in 2:6) {
  set.seed(123)
  km_res <- kmeans(df_scaled, centers = k, nstart = 25)
  sil <- silhouette(km_res$cluster, dist(df_scaled))
  plot(sil, main = paste("Silhouette for k =", k), border = NA, col = "gray")
}
par(mfrow = c(1, 1)) 

# Pseudo F Index
pseudo_f <- numeric()
n <- nrow(df_scaled) 
for (i in 2:10) {
  set.seed(123)
  k_temp <- kmeans(df_scaled, centers = i, nstart = 25)
  bss <- k_temp$betweenss
  wss <- k_temp$tot.withinss
  k <- i
  pseudo_f[i - 1] <- (bss * (n - k)) / (wss * (k - 1))
}
plot(2:10, pseudo_f, type = "b", pch = 19, frame = FALSE,
     xlab = "Number of Clusters (k)", ylab = "Pseudo F Index", main = "Pseudo F Index")

# --- K-Means Clustering ---
set.seed(123)
km_res <- kmeans(df_scaled, centers = 3, nstart = 25)

df_complet <- df
df_complet$cluster <- km_res$cluster
cluster_1 <- df_complet[df_complet$cluster == 1, ]
cluster_2 <- df_complet[df_complet$cluster == 2, ]
cluster_3 <- df_complet[df_complet$cluster == 3, ]

cat("Cluster 1 Sample:\n"); print(head(rownames(cluster_1), 15))
cat("Cluster 2 Sample:\n"); print(head(rownames(cluster_2), 15))
cat("Cluster 3 Sample:\n"); print(head(rownames(cluster_3), 15))

# --- Cluster Profiling ---
profiling_table <- aggregate(df[, vars_scouting], by = list(Cluster = km_res$cluster), FUN = mean)
global_mean <- colMeans(df[, vars_scouting])
profiling_table <- rbind(profiling_table, c("Global", global_mean))
profiling_table[, -1] <- lapply(profiling_table[, -1], function(x) round(as.numeric(x), 1))
print(profiling_table)

# --- Alternative Clustering (MCA + HCPC) ---
df_bin <- as.data.frame(lapply(df[, vars_scouting], function(x) {
  ifelse(x > mean(x, na.rm = TRUE), "High", "Low")
}))
res.mca <- MCA(df_bin, graph = FALSE)
hcpc_mca <- HCPC(res.mca, nb.clust = 3, graph = FALSE)

# --- Visualization: Clusters vs Salary (PCA) ---
df_pca_final <- df[, c(vars_scouting, "Annual Wages")]
colnames(df_pca_final)[colnames(df_pca_final) == "Annual Wages"] <- "Annual_Wages"
df_pca_final$Annual_Wages <- as.numeric(as.character(df_pca_final$Annual_Wages))
df_pca_final$Cluster <- as.factor(km_res$cluster)

res.pca <- PCA(df_pca_final[, -which(names(df_pca_final) == "Cluster")], 
               quanti.sup = which(names(df_pca_final[, -which(names(df_pca_final) == "Cluster")]) == "Annual_Wages"), 
               graph = FALSE)

ind_coords <- as.data.frame(res.pca$ind$coord)
ind_coords$Salario <- df_pca_final$Annual_Wages
ind_coords$Cluster <- df_pca_final$Cluster
ind_coords$Player  <- rownames(df)

ggplot(ind_coords, aes(x = Dim.1, y = Dim.2, color = Salario, shape = Cluster)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray", alpha = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray", alpha = 0.5) +
  geom_point(size = 3.5, alpha = 0.8, stroke = 0.5) +
  scale_color_gradientn(
    colors = c("#4575b4", "#fee08b", "#d73027"),
    trans = "log10",
    breaks = c(100000, 620000, 1250000, 5000000, 33000000),
    labels = c("100k", "620k (Q1)", "1.25M (Med)", "5M", "33M"),
    name = "Annual Wages (€)"
  ) +
  theme_minimal() +
  labs(title = "", x = "Dim 1: Defensive/Playmaking", y = "Dim 2: Offensive/Finishing") +
  geom_text_repel(
    aes(label = ifelse(((Dim.1 > 6 | Dim.2 > 7) & Salario <= 1250000) | (Dim.1 > 10 | Dim.2 > 10), Player, "")),
    size = 3.5, fontface = "bold", color = "black", box.padding = 0.6, 
    max.overlaps = Inf, min.segment.length = 1
  )

# --- Identifying Bargains ---
bargains <- ind_coords[((ind_coords$Dim.1 > 4.5 | ind_coords$Dim.2 > 4.5) & ind_coords$Salario <= 2000000), ]
bargains$Efficiency <- sqrt(pmax(0, bargains$Dim.1)^2 + pmax(0, bargains$Dim.2)^2) / (bargains$Salario / 1000000)
final_bargains <- bargains[order(-bargains$Efficiency), c("Dim.1", "Dim.2", "Salario", "Cluster", "Efficiency")]
head(final_bargains, 10)

# ==============================================================================
# ==============================================================================
#                   6. DISCRIMINANT ANALYSIS (LDA)
# ==============================================================================
# ==============================================================================

# --- Normality Diagnostics ---
df$f.wage2 <- cut(df$'Annual Wages', 
                  breaks = quantile(df$`Annual Wages`),
                  labels = c("q1", "q2", "q3", "q4"),
                  include.lowest = T)

for (i in 1:ncol(df_num)){
  hist(df_num[,i], main = paste(colnames(df_num)[i]))
  qqnorm(df_num[,i], main = paste(colnames(df_num)[i]) )
  qqline(df_num[,i])
  print(colnames(df_num)[i])
  print(shapiro.test(df_num[,i]))
  print(ks.test(df_num[,i], "pnorm", mean=mean(df_num[,i]), sd=sd(df_num[,i])))
}

# --- Data Transformation (Box-Cox) ---
idx_normal_test <- which(names(df_num) %in% c("Age", "MP", "Starts", "Cmp", "Tkl", "Blocks", "Touches", "Mid.3rd", "Att.3rd", "Carries", "TotDist", "Fls"))

for (i in seq_along(idx_normal_test)) {
  var_name <- names(df_num)[idx_normal_test[i]]
  var <- df_num[, idx_normal_test[i]]
  
  if (any(var <= 0)) {
    shift <- abs(min(var)) + 1
    var_pos <- var + shift
  } else {
    shift <- 0
    var_pos <- var
  }
  
  b <- MASS::boxcox(var_pos ~ 1, plotit = F)
  lambda <- b$x[which.max(b$y)]
  new_var <- (var_pos ^ lambda - 1) / lambda
  new_name <- paste0("new", var_name)
  df[[new_name]] <- new_var # Modifies df!
  
  cat("\n=== Variable:", var_name, "===\n")
  hist(new_var, main = paste("BoxCox", new_name))
  qqnorm(new_var, pch = 1, frame = FALSE); qqline(new_var, col = "steelblue", lwd = 2)
  cat("Shapiro p-value:", shapiro.test(new_var)$p.value, "\n")
  cat("KS p-value:      ", ks.test(new_var, "pnorm", mean = mean(new_var), sd = sd(new_var))$p.value, "\n")
}

# --- Homogeneity of Covariance Matrices (Box's M) ---
df_norm <- df[,which(names(df) %in% c("newAge", "newCmp", "newTkl", "newBlocks", "newTouches", "newMid.3rd", "newAtt.3rd", "newCarries", "newTotDist", "newFls"))]
if("f.wage2" %in% names(df)) { boxM(df_norm, df$f.wage2) }

# --- Significance Testing (MANOVA & ANOVA) ---
res.manova <- manova(cbind(newAge,newCmp,newTkl,newBlocks,newTouches,newMid.3rd,newAtt.3rd,newCarries,newTotDist,newFls) ~ f.wage2, data=df)
summary.aov(res.manova)

# --- Post-Hoc Analysis (Tukey HSD) & Selection ---
vars_da <- c("newAge", "newCmp", "newTouches", "newMid.3rd", "newAtt.3rd", "newCarries", "newTotDist", "f.wage", "f.wage2")
df_da <- df[, vars_da]
boxM(df_da[,1:7], df_da$f.wage)

TukeyHSD(aov(newAge ~ f.wage, data=df_da), "f.wage")
TukeyHSD(aov(newCmp ~ f.wage, data=df_da), "f.wage")
TukeyHSD(aov(newTouches ~ f.wage, data=df_da), "f.wage")
TukeyHSD(aov(newMid.3rd ~ f.wage, data=df_da), "f.wage")
TukeyHSD(aov(newAtt.3rd ~ f.wage, data=df_da), "f.wage")
TukeyHSD(aov(newCarries ~ f.wage, data=df_da), "f.wage")
TukeyHSD(aov(newTotDist ~ f.wage, data=df_da), "f.wage")

# --- Linear Discriminant Analysis (Model 1) ---
res.lda1 <- lda(f.wage ~ . - f.wage2, data = df_da)

lda.class <- predict(res.lda1) 
tab_lda <- table(Predicted = lda.class$class, Actual = df_da$f.wage)
print(tab_lda)

ccr_lda <- sum(diag(tab_lda)) / sum(tab_lda)
print(paste("LDA CCR:", round(ccr_lda, 4)))

individual_ccr <- diag(tab_lda) / colSums(tab_lda)
print(individual_ccr * 100)
print(prop.table(table(df_da$f.wage)) * 100)

ccr_random <- sum(prop.table(table(df_da$f.wage))^2)
print(paste("Random Chance Criterion:", round(ccr_random, 4)))

n_total <- sum(tab_lda); n_correct <- sum(diag(tab_lda)); k_groups <- ncol(tab_lda)            
press_q <- ((n_total - (n_correct * k_groups))^2) / (n_total * (k_groups - 1))
p_val_q <- 1 - pchisq(press_q, df = k_groups - 1)
print(paste("Press's Q Statistic:", round(press_q, 4)))
print(paste("P-value:", p_val_q))

# --- Variable Selection (Stepwise) ---
S_da <- cor(df_da[,1:7])
corrplot(S_da)

res.lda.step <- stepclass(df_da[,1:7], df_da$f.wage, method="lda", direction="backward", criterion="AC") 
print(res.lda.step$formula)

# --- Linear Discriminant Analysis (Optimized Model 2) ---
res.lda2 <- lda(f.wage ~ newAge + newCmp + newTouches + newAtt.3rd + newCarries, data = df_da)

lda.class2 <- predict(res.lda2)
tab_lda2 <- table(Predicted = lda.class2$class, Actual = df_da$f.wage)
print(tab_lda2)

ccr_lda2 <- sum(diag(tab_lda2)) / sum(tab_lda2)
print(paste("LDA CCR 2:", round(ccr_lda2, 4)))

n_correct2 <- sum(diag(tab_lda2))      
press_q2 <- ((n_total - (n_correct2 * k_groups))^2) / (n_total * (k_groups - 1))
p_val_q2 <- 1 - pchisq(press_q2, df = k_groups - 1) 

print(paste("Press's Q Statistic (Model 2):", round(press_q2, 4)))
print(paste("P-value (Model 2):", p_val_q2))