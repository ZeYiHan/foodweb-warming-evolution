# Food-web context determines prey evolutionary responses to temperature

## Authors

Ze-Yi Han, Yaning Yuan, Katrina DeWitt, Andrea Yammine, Daniel J. Wieczynski, Masayuki Onishi, Jean P. Gibert

Department of Biology, Duke University, Durham, NC, USA
EOF


Summary:
Climate warming is reshaping food webs globally. Rapid evolution has been proposed as a buffer against climate warming, but how simultaneous shifts in biotic and abiotic environments may influence evolution remains unknown. Using experimental evolution and mathematical modeling in microbial food webs of prey algae and ciliate predators, we tested 1) how temperature affects prey genotypic frequencies, and 2) how the food-web context––i.e., predator identity, abundance, and competition among predators–– mediates these evolutionary dynamics. We found that temperature effects on prey genotypic frequencies are mediated by predation, and broader food-web context influences how that occurs. These seemingly complex evolutionary responses are predictable from the joint effects of temperature-dependent, but predator-specific, predation rates, and the emergence of temperature-dependent prey plasticity. We reveal that change in prey genotypic frequencies under warming is shaped by the broader food web context such that the same species in different food webs may exhibit different evolutionary responses under novel climates.

## Data

| File | Contents |
|---|---|
| `All_protist_density.csv` | Ciliate predator densities |
| `Chlamy_day0_data.csv` | Day 0 flow cytometry of the *C. reinhardtii* stock culture used to start all treatments |
| `Chlamy_data_1.csv` – `Chlamy_data_3.csv` | Flow cytometry of *C. reinhardtii* on days 5, 10 and 15 (881,857 rows × 10 variables, split into three files for upload) |
| `model_Control.csv`, `model_Tetra.csv`, `model_Glauc.csv`, `model_Pcaud.csv` | Mathematical model output for Fig. 2a–b |

Each row in the flow cytometry files is one particle measurement.

**Columns shared across files**

| Column | Description |
|---|---|
| `Day` | Sampling day (0, 5, 10, 15); `Day_f` is the factor version |
| `Temp` | Temperature, °C (19, 22, 25); `Temp_f` is the factor version |
| `Trt` | Food-web treatment: `Control` (no predator; flow cytometry files only), single predator (`Tetra`, `Glauc`, `P.cau`) or predator competition (`TetraP.cau`, `GlaucP.cau`) |
| `PredComp` | Second, competing predator present (`Yes`, `No`) |
| `Block` | Experimental block (`A`, `B`); random effect in all mixed models |
| `Jar` | Microcosm ID |
| `Rep` | Replicate within treatment (1–6) |

Predators: `Tetra` = *Tetrahymena pyriformis*; `Glauc` = *Glaucoma* sp.; `P.cau` = *Paramecium caudatum*.

**File-specific columns**

| Column | File | Description |
|---|---|---|
| `Species` | density | Predator species (`Tetra`, `Glauc`, `P.cau`) |
| `Dens` | density | Density, individuals ml⁻¹ |
| `Strain` | flow cytometry | `WT-mNG` (fluorescent wild type) or `VFL1-1` (flagella-deficient mutant) |
| `FSC_H` | flow cytometry | Forward scatter height; proxy for particle (cell or clump) size |
| `FSC_A` | flow cytometry | Forward scatter area; used with `FSC_H` to detect clumping |

## Code

Open `Clean_code_Temp_Pred_Evo.Rproj`, then render `Clean_code_Temp_Pred_Evo.qmd`, which sources the scripts in `R/`.

| File | Purpose |
|---|---|
| `R/00_setup.R` | Packages, paths, constants, colors, themes |
| `R/01_cleanup.R` | Read and merge data; exclude crashed jars; trim size outliers |
| `R/02_transform.R` | Densities, frequencies, Δ frequencies, growth rates, size summaries, EMD |
| `R/model_simulation.R` | ODE model and simulations for Supplementary Note 1 |
| `Temp_Pred_Evo_figures_tables.qmd` | All figures and statistical models (main text and Supplementary Information) |
| `Temp_Pred_Evo_figures_tables.html` | Rendered report |

## Supplementary videos

Swimming of *C. reinhardtii* at 10× magnification:

- `Supplementary_Video_1_WT.mov`: wild type
- `Supplementary_Video_2_vfl1-1.mov`: *vfl1-1* mutant
