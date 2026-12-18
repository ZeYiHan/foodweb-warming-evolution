# load packages ----
# MASS goes first so dplyr::select() masks MASS::select() and not the other way around
suppressPackageStartupMessages({
  library(MASS)  
  library(doBy) 
  library(lme4)
  library(readr)
  library(ggpubr)
  library(car)
  library(ggplot2)
  library(data.table)
  library(nlme)
  library(tidyverse)
  library(moments)  
  library(emmeans)
  library(deSolve); library(patchwork) # Appendix I simulation
  library(emdist)
  library(glmmTMB)
  library(DHARMa)
})

# paths ----

PATHS <- list(data = here::here("data"))
data_file <- function(f) file.path(PATHS$data, f)

# experiment constants ----
EXCLUDED_JARS <- c(25, 91)     # chlamy population crashed
Z_TRIM <- 2                    # |z| cutoff on log FSC-H
SAMPLE_VOL_UL <- 30            # flow sample volume, ul
SAMPLE_VOL_ML <- 0.03
INIT_DENS_TOTAL <- 4000         # cells/ml at inoculation, both strains
INIT_DENS_STRAIN <- 2000       # cells/ml per strain
R_DAY <- 5                     # day used for initial growth rate
PRED_INIT_DENS <- c(Tetra = 5, Glauc = 5, P.cau = 0.5) # ind/ml
JITTER_SEED <- 1

# factor levels ----
TRT_LEVELS <- c("Control", "Tetra", "Glauc", "P.cau", "TetraP.cau", "GlaucP.cau")
PREDCOMP_LEVELS <- c("Control", "No", "Yes")
SPECIES_LEVELS <- c("Tetra", "Glauc", "P.cau")
STRAIN_LEVELS <- c("WT-mNG", "VFL1-1")

# colors and labels ----
# strains
strain_col <- c("WT-mNG" = "#add0af", "VFL1-1" = "#f4ca76") # named so colors follow the strain, not factor order

# temperature colors and names
temp_col <- c("#79bdf9","#fedb8a","#f3ac7f")   # fill
temp_col2 <- c("#6aa7db","#e7b74a","#e09466")  # lines
temp_name <- c(expression(paste("19 ",degree,"C")), expression(paste("22 ",degree,"C")), expression(paste("25 ",degree,"C")))
TEMP_SHAPE <- c("19" = 1, "22" = 2, "25" = 0)

# treatment colors and names
trt_cols <- c("#a3c586", "#7ab8ee", "#f4a982", "#c6a8f0", "#708090", "#8b4452")
trt_labs <- c(Control = "Control", Tetra = "Tetrahymena", Glauc = "Glaucoma",
              P.cau = "Paramecium", TetraP.cau = "Tetra+Param", GlaucP.cau = "Glauc+Param")

# themes ----
fig_theme <- theme_bw() +
  theme(panel.border = element_rect(colour = NA, fill = NA),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        strip.background = element_rect(colour = "white", fill = "#f0f0f0"),
        plot.title = element_text(color = "black", size = 14, face = "bold", hjust = 0.5),
        axis.ticks.length = unit(-0.15, "cm"),
        axis.text.x = element_text(margin = margin(0.5, 0.5, 0.5, 0.5, "cm")),
        axis.text.y = element_text(margin = margin(0.5, 0.5, 0.5, 0.5, "cm")))

# tighter tick labels, used for the simulation fig (Appendix I)
theme_sim <- theme_bw() +
  theme(panel.border = element_blank(),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        strip.background = element_rect(colour = "white", fill = "#f0f0f0"),
        axis.ticks.length = unit(-0.14, "cm"),
        axis.text.x = element_text(margin = margin(0.1, 0.1, 0.1, 0.1, "cm")),
        axis.text.y = element_text(margin = margin(0.1, 0.1, 0.1, 0.1, "cm")),
        axis.title = element_text(size = 13))

set.seed(JITTER_SEED)
