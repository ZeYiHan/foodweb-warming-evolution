# columns that identify one jar on one day
JAR_DAY_KEYS <- c("Day","Day_f","Jar","Temp","Temp_f","Trt","Rep","PredComp","Temp_Day","Block")

# 1. prey density + strain frequency -----------------------
# counts are per 30ul sample -> cells/ml. day 0 = nominal inoculation density

# total algae count per jar-day
chlamy_counts <- chlamy_cells_trim %>%
  group_by(Day, Day_f, Jar, Temp, Temp_f, Trt, Rep, Strain, PredComp, Strain_day, Temp_Day, Block) %>%
  dplyr::summarise(Count = length(FSC_H)) %>%
  mutate(Count = ifelse(Day == 0, INIT_DENS_STRAIN*SAMPLE_VOL_ML, Count),
         Dens = Count*1000/SAMPLE_VOL_UL, lnDens = log(Dens + 1),
         Day_idx = Day/5)

# count per strain per jar-day
chlamy_counts <- chlamy_cells_trim %>%
  group_by(Day, Day_f, Jar, Temp, Temp_f, Trt, Rep, Strain, PredComp, Strain_day, Temp_Day, Block) %>%
  dplyr::summarise(Count = length(FSC_H)) %>%
  mutate(Count = ifelse(Day == 0, INIT_DENS_STRAIN*SAMPLE_VOL_ML, Count),
         Dens = Count*1000/SAMPLE_VOL_UL, lnDens = log(Dens + 1),
         Day_idx = Day/5) # sampling occasion 1,2,3 (days 5,10,15) for time-series correlation terms

# frequency = strain count / total count
chlamy_freq <- chlamy_counts %>%
  group_by(across(all_of(JAR_DAY_KEYS))) %>%
  mutate(Count_tr = sum(Count), Freq = Count/Count_tr) %>%
  ungroup() 

vfl_freq <- chlamy_freq %>% filter(Strain == "VFL1-1")
wt_freq <- chlamy_freq %>% filter(Strain == "WT-mNG")

# treatment means across replicate jars
chlamy_freq_trtmean <- chlamy_freq %>% 
  group_by(Day, Day_f, Temp, Temp_f, PredComp, Trt, Strain, Strain_day) %>%
  summarise(mCount = mean(Count, na.rm = TRUE), sdCount = sd(Count, na.rm = TRUE),
            mlnDens = mean(lnDens, na.rm = TRUE),
            mDens = mean(Dens, na.rm = TRUE), sdDens = sd(Dens, na.rm = TRUE),
            mFreq = mean(Freq, na.rm = TRUE), sdFreq = sd(Freq, na.rm = TRUE))


# no-competition treatments (control + single predators)
chlamy_freq_single <- chlamy_freq %>% dplyr::filter(!PredComp == "Yes") %>% mutate(Strain = factor(Strain, levels = STRAIN_LEVELS))

# 2. single-predator and competition subsets ------------------------------
vfl_freq_single <- vfl_freq %>% filter(PredComp != "Yes", Day != 0)
wt_freq_single <- wt_freq %>% filter(PredComp != "Yes", Day != 0)

add_focal_sp <- function(df) {
  df %>% filter(!Trt %in% c("Control", "P.cau"), Day != 0) %>% ungroup() %>%
    mutate(FocalSp = ifelse(Trt %in% c("Tetra", "TetraP.cau"), "Tetra", "Glauc"))
}
vfl_freq_comp <- add_focal_sp(vfl_freq)
wt_freq_comp <- add_focal_sp(wt_freq)


# 3. delta vfl1-1 freq using 19C as baseline------------------------------------------
# each 22/25C replicate minus the 19C mean of the same Trt and Day

delta_from_19 <- function(df) {
  m19 <- df %>% filter(Temp == 19) %>% group_by(Temp, Trt, Day) %>%
    summarize(m19Freq = mean(Freq)) %>% ungroup() %>% dplyr::select(-Temp)
  df %>% filter(!Temp == 19) %>% left_join(m19, by = c("Trt", "Day")) %>%
    mutate(dlt_Freq_T = Freq - m19Freq)
}
vfl_dfreq19_single <- delta_from_19(vfl_freq_single)
vfl_dfreq19_comp <- delta_from_19(vfl_freq_comp)

# 4. delta vfl1-1 freq vs control -----------------------------------------------
vfl_freq_ctrlmean <- vfl_freq %>% filter(Trt == "Control" & !Day == 0) %>% group_by(Temp, Day) %>%
  summarize(mCtrlFreq = mean(Freq)) %>% ungroup()

vfl_dfreqctrl <- vfl_freq %>% filter(!Trt == "Control" & !Day == 0) %>%
  left_join(vfl_freq_ctrlmean, by = c("Temp", "Day")) %>%
  mutate(dlt_Freq_ctrl = Freq - mCtrlFreq)

# 5. protist density + prey frequency ----------------------------------------------
pred_dens_single <- pred_dens %>% 
  filter(Trt %in% c("Tetra","Glauc","P.cau") & !Day == 0) %>% 
  ungroup() %>%
  dplyr::select(Jar, Block, Day, Day_f, Temp, Species, Dens, lnDens) %>%
  mutate(Temp_f = as.factor(Temp)) %>%
  rename(PtSpecies = Species, PtDens = Dens, PtlnDens = lnDens)

vfl_pred_single <- left_join(vfl_freq_single, pred_dens_single, by = c("Jar", "Block", "Day", "Day_f", "Temp", "Temp_f"))
vfl_pred_pcau <- vfl_pred_single %>% filter(Trt == "P.cau")

# competition treatments
pred_dens_comp <- pred_dens %>% filter(PredComp == "Yes") %>% orderBy(~ + Trt+Day+Species+Temp, .)
pred_dens_comp_pcau <- pred_dens_comp %>% filter(Species == "P.cau", !Day == 0)
pred_dens_comp_small <- pred_dens_comp %>% filter(!Species == "P.cau", !Day == 0)
vfl_freq_combo <- vfl_freq %>% filter(Trt %in% c("TetraP.cau", "GlaucP.cau"), !Day == 0)

# 6. prey size --------------------------------------------------
chlamy_cells_single <- chlamy_cells_trim %>% filter(!Trt %in% c("TetraP.cau", "GlaucP.cau"))
wt_cells_pcau <- chlamy_cells_trim %>% filter(Strain == "WT-mNG", Trt == "P.cau", Day != 0)
wt_cells_comp <- chlamy_cells_trim %>% filter(Strain == "WT-mNG", PredComp == "Yes", Day != 0)

# per-jar size summaries
chlamy_size <- chlamy_cells_trim %>%
  group_by(Day, Day_f, Block, Jar, Temp, Temp_f, Trt, Rep, Strain) %>%
  summarise(count = length(FSC_H),
            mFSC_H = mean(FSC_H), medFSC_H = median(FSC_H), sdFSC_H = sd(FSC_H),
            maxFSC_H = max(FSC_H), minFSC_H = min(FSC_H), rangeFSC_H = maxFSC_H - minFSC_H,
            mLgFSC_H = mean(lgFSC_H), medLgFSC_H = median(lgFSC_H), sdLgFSC_H = sd(lgFSC_H),
            skewLgFSC_H = skewness(lgFSC_H), kurtoLgFSC_H = kurtosis(lgFSC_H),
            mLgFSC_A = mean(lgFSC_A)) %>%
  mutate(Day_idx = Day/5)

# model data for size: days 5-15 only (day 0 = common starting culture, no treatment effect yet)
vfl_size_single <- chlamy_size %>% filter(Strain == "VFL1-1", Trt %in% c("Control","Tetra","Glauc","P.cau"), Day != 0)
wt_size_single <- chlamy_size %>% filter(Strain == "WT-mNG", Trt %in% c("Control","Tetra","Glauc","P.cau"), Day != 0)

add_comp_factors <- function(df) {
  df %>% filter(Trt %in% c("Tetra", "Glauc", "TetraP.cau", "GlaucP.cau")) %>%
    mutate(FocalSp = ifelse(Trt %in% c("Tetra", "TetraP.cau"), "Tetra", "Glauc"),
           PredComp = ifelse(Trt %in% c("Tetra", "Glauc"), "No", "Yes"))
}
vfl_size_comp <- chlamy_size %>% filter(Strain == "VFL1-1", Day != 0) %>% add_comp_factors()
wt_size_comp <- chlamy_size %>% filter(Strain == "WT-mNG", Day != 0) %>% add_comp_factors()

# fold change in max FSC-H vs control mean (same Block, Day, Temp, Strain)
baseline_keys <- c("Block", "Day", "Day_f", "Temp", "Strain") # no Jar: the baseline averages over control jars

chlamy_size_ctrlbase <- chlamy_size %>% ungroup() %>% filter(Trt == "Control") %>%
  group_by(across(all_of(baseline_keys))) %>%
  summarise(ctrl_maxFSC_H = mean(maxFSC_H, na.rm = TRUE), n_ctrl = sum(!is.na(maxFSC_H)), .groups = "drop")

chlamy_size_fc_all <- chlamy_size %>% ungroup() %>%
  left_join(chlamy_size_ctrlbase, by = baseline_keys) %>%
  filter(Day != 0) %>%
  mutate(FC_maxFSC_H = maxFSC_H/ctrl_maxFSC_H, Trt = factor(Trt, levels = TRT_LEVELS))

chlamy_size_fc <- filter(chlamy_size_fc_all, Trt != "Control")

# mean and t-based 95% CI
chlamy_size_fc_mean <- chlamy_size_fc %>% filter(!is.na(FC_maxFSC_H)) %>%
  group_by(Day_f, Trt, Strain, Temp_f) %>%
  summarise(n = n(), mean_FC = mean(FC_maxFSC_H),
            ci = qt(0.975, pmax(n - 1, 1))*sd(FC_maxFSC_H)/sqrt(n), .groups = "drop")

# Check that every sample has a baseline
stopifnot(!anyNA(chlamy_size_fc_all$ctrl_maxFSC_H))
chlamy_size_fc_all %>%
  filter(Trt == "Control") %>%
  group_by(across(all_of(baseline_keys))) %>%
  summarise(mean_FC = mean(FC_maxFSC_H, na.rm = TRUE), .groups = "drop")
count(chlamy_size_ctrlbase, n_ctrl)

chlamy_size_fc_mean %>% group_by(Strain) %>% summarise(max_FC = max(mean_FC))

# 7. growth rate (r) and max density (K proxy) --------------------------------------------------
# prey r from day 0 to day 5
chlamy_r <- chlamy_freq %>% filter(Day == R_DAY, !Dens == 0) %>% ungroup() %>%
  dplyr::select(Day_f, Temp, Temp_f, Trt, Rep, Strain, PredComp, Dens) %>%
  mutate(D0 = INIT_DENS_STRAIN, r = log(Dens/D0)/R_DAY)

# prey max density = the day with the highest treatment-mean ln density
chlamy_nmax_day <- chlamy_freq_trtmean %>% group_by(Temp, Strain, Trt, PredComp) %>%
  arrange(desc(mlnDens)) %>% slice(1) %>%
  mutate(StrTempTD = paste(Strain, Temp, Day, Trt, sep = "_"))

chlamy_freq$StrTempTD <- paste(chlamy_freq$Strain, chlamy_freq$Temp, chlamy_freq$Day, chlamy_freq$Trt, sep = "_")
chlamy_nmax <- chlamy_freq %>% filter(StrTempTD %in% chlamy_nmax_day$StrTempTD)

# protist r and max density
pred_r <- pred_dens %>% filter(Day == R_DAY, !Dens == 0) %>%
  mutate(D0 = unname(PRED_INIT_DENS[as.character(Species)]), r = log(Dens/D0)/R_DAY)

pred_dens_mean <- pred_dens %>% group_by(Day, Day_f, Block, Temp, Temp_f, Trt, Species, PredComp) %>%
  dplyr::summarise(mDens = mean(Dens), mlnDens = mean(lnDens))
pred_nmax_val <- pred_dens_mean %>% group_by(Temp, Species, PredComp, Trt) %>% dplyr::summarise(max = max(mlnDens))
pred_nmax_day <- pred_dens_mean[which(pred_dens_mean$mlnDens %in% pred_nmax_val$max), ] %>%
  mutate(SpTempTD = paste(Species, Temp, Day, Trt, sep = "_"))
pred_nmax <- pred_dens %>% filter(SpTempTD %in% pred_nmax_day$SpTempTD)

# 8. EMD  -----------------------------------------------------
# vfl1-1 freq over time for one treatment at one temperature, as one sample

vfl_traj <- function(trt, temp) vfl_freq %>% filter(Temp == temp, Trt == trt) %>% ungroup() %>% dplyr::select(Day, Freq) %>% as.matrix()
emd_by_temp <- function(trt_a, trt_b, temps = c(19, 22, 25)) sapply(temps, function(tp) emd(vfl_traj(trt_a, tp), vfl_traj(trt_b, tp)))

# relative contribution of Tetrahymena vs P. caudatum: 1) Tetra vs Tetra+P.cau, 2) P.cau vs Tetra+P.cau, 3) Tetra vs P.cau
emd_tetra_pcau <- tibble(Temp = c("19","22","25"),
                         T_comp = emd_by_temp("Tetra", "TetraP.cau"),
                         P_comp = emd_by_temp("P.cau", "TetraP.cau"),
                         T_P = emd_by_temp("Tetra", "P.cau")) %>%
  pivot_longer(T_comp:T_P, names_to = "pairs", values_to = "EMD") %>%
  mutate(pairs = factor(pairs, levels = c("P_comp","T_comp","T_P")))

# same for Glaucoma vs P. caudatum
emd_glauc_pcau <- tibble(Temp = c("19","22","25"),
                         G_comp = emd_by_temp("Glauc", "GlaucP.cau"),
                         P_comp = emd_by_temp("P.cau", "GlaucP.cau"),
                         G_P = emd_by_temp("Glauc", "P.cau")) %>%
  pivot_longer(G_comp:G_P, names_to = "pairs", values_to = "EMD") %>%
  mutate(pairs = factor(pairs, levels = c("P_comp","G_comp","G_P")))
