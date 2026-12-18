
# chlamy flow data -----------------------------------------
# days 5/10/15 are split into 3 csv files for upload -- merge them back
chlamy_cells_raw <- bind_rows(fread(data_file("Chlamy_data_1.csv")),
                fread(data_file("Chlamy_data_2.csv")),
                fread(data_file("Chlamy_data_3.csv"))) %>%
  dplyr::select(-any_of("V1"))

chlamy_cells_day0 <- fread(data_file("Chlamy_day0_data.csv")) %>% dplyr::select(-V1)

# set data type and factor levels
chlamy_cells <- bind_rows(chlamy_cells_day0, chlamy_cells_raw) %>%
  filter(!Jar %in% EXCLUDED_JARS) %>%
  mutate(Day = as.numeric(Day), Day_f = factor(Day),
         Temp = as.numeric(Temp), Temp_f = as.factor(Temp),
         Jar = factor(Jar), 
         Block = factor(Block),
         Strain = factor(Strain),
         Trt = factor(Trt, levels = TRT_LEVELS),
         PredComp = factor(PredComp, levels = PREDCOMP_LEVELS),
         Rep = as.character(Rep),
         Strain_day = paste(Strain, Day, sep = "_"), Temp_Day = paste(Temp, Day, sep = "_")) %>%
  mutate(lgFSC_H = log(FSC_H), lgFSC_A = log(FSC_A))

# size outliers: z-score of log FSC-H within Day x Strain x Temp x Trt, keep |z| < 2
# this data is then used to calculate population density and strain frequencies
chlamy_cells_z <- chlamy_cells %>% group_by(Day, Strain, Temp, Trt) %>%
  dplyr::mutate(mlgFSC_H = mean(lgFSC_H), sdlgFSC_H = sd(lgFSC_H),
                z_lgFSC_H = (lgFSC_H - mlgFSC_H)/sdlgFSC_H)
chlamy_cells_trim <- chlamy_cells_z %>% filter(z_lgFSC_H > -Z_TRIM & z_lgFSC_H < Z_TRIM)

# check
trim_retained <-length(chlamy_cells_trim$FSC_H)/length(chlamy_cells_z$FSC_H)



# protists -----------------------------------------
# All_protists_density.csv already has the day-0 inoculation rows
pred_dens_raw <- fread(data_file("All_protists_density.csv"))

pred_dens <- pred_dens_raw %>% na.omit() %>% 
  filter(!Jar %in% EXCLUDED_JARS) %>%
  mutate(Day = as.numeric(Day), Day_f = as.factor(Day_f),
         Temp = as.numeric(Temp), Temp_f = as.factor(Temp),
         Jar = factor(Jar), 
         Block = factor(Block),
         Trt = factor(Trt, levels = TRT_LEVELS[-1]),
         Species = factor(Species, levels = SPECIES_LEVELS),
         PredComp = factor(PredComp, levels = PREDCOMP_LEVELS),
         Rep = as.character(Rep),
         Sp_temp = paste(Species, Temp, sep = "_"),
         SpTempTD = paste(Species, Temp, Day, Trt, sep = "_"),
         lnDens = log(Dens + 1))



# math model output (Fig 2a-b) --------------------------------------------
read_model_output <- function(file, trt) {
  read.csv(data_file(file), header = FALSE) %>% mutate(Trt = trt) %>%
    setNames(c("t", "WT-mNG", "VFL1-1", "Predator", "WT-freq", "VFL-freq", "Trt"))
}
# add treatment names for ploting
model_pred_raw <- rbind(read_model_output("model_Control.csv", "Control"),
                 read_model_output("model_Tetra.csv", "Tetra"),
                 read_model_output("model_Glauc.csv", "Glauc"),
                 read_model_output("model_Pcaud.csv", "P.cau"))

# pivot
model_pred_dens <- model_pred_raw %>% dplyr::select(-c(Predator, `WT-freq`, `VFL-freq`)) %>%
  pivot_longer(`WT-mNG`:`VFL1-1`, names_to = "Strain", values_to = "Dens")

model_pred_freq <- model_pred_raw %>% dplyr::select(-c(Predator, `WT-mNG`, `VFL1-1`)) %>%
  pivot_longer(`WT-freq`:`VFL-freq`, names_to = "Strain", values_to = "Freq") %>%
  mutate(Strain = case_when(Strain == "WT-freq" ~ "WT-mNG", Strain == "VFL-freq" ~ "VFL1-1"))

# merge model predicted density and frequencies
model_pred <- full_join(model_pred_dens, model_pred_freq, by = c("t", "Trt", "Strain")) %>%
  mutate(Strain = factor(Strain, levels = STRAIN_LEVELS),
         Trt = factor(Trt, levels = c("Control", "Tetra", "Glauc", "P.cau")))
