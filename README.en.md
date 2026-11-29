# 🌲 Biomass and Carbon Stock: Forest Inventory + Remote Sensing

[🇧🇷 Português](README.md) · 🇺🇸 English

Calculation of the **carbon stock (tCO₂e)** of a forest area in the Amazon from **45 inventory plots** (5,000 trees), with uncertainty by stratum. It also includes the **validation and calibration of a satellite biomass map**: the kind of analysis behind forest carbon projects (REDD+, ARR) and emissions reports.

![Biomass maps](outputs/mapa_biomassa.png)

## 🖥️ Interactive demo
**[Open the demo →](https://ailtoncastro22.github.io/demos/carbono.html?lang=en)** (in English, with a PT/EN switch): biomass map with pixel readout on click, inventory plots and a stock calculator with a 90% confidence interval.

To build it locally: `python src/painel_web.py` creates [`outputs/painel_carbono.html`](outputs/painel_carbono.html), a self-contained HTML file that opens straight in the browser.

## 🎯 Challenge
Global satellite biomass maps cover everything, but **they are systematically wrong**: they overestimate low-biomass areas and "saturate" in dense forests. The field inventory is accurate, but only measures points. The question is: **how much carbon is in the area, with what uncertainty, and how far can the map be trusted?**

## ⚙️ Method
1. **Heights.** Only ~35% of the trees have a measured height, as happens in the field. The others are estimated with a **height–diameter model** (Weibull) fitted per stratum with `scipy.optimize.curve_fit`.
2. **Biomass per tree.** Uses the pantropical equation from **Chave et al. (2014)**: `AGB = 0.0673 × (ρ · DBH² · H)^0.976`. Wood density (ρ) comes from the species and, when missing, from the plot average.
3. **From the field to CO₂e.** Root biomass from a root-to-shoot ratio of 0.37, carbon fraction of 0.47 (both IPCC 2006) and C → CO₂ conversion by 44/12.
4. **Statistics.** Per stratum: mean, **90% confidence interval** (Student's t) and uncertainty in %. The stratified total combines the error of the strata. A **conservative stock** (lower bound of the interval) is also reported, since carbon standards discount uncertainty.
5. **Remote sensing** (`rasterio`):
   - extraction of the map value at each plot;
   - bias and RMSE;
   - linear calibration with **leave-one-out cross-validation**;
   - stratum averages using the strata raster (`rasterize`);
   - export of the calibrated GeoTIFF.

## 🔍 Results
| Stratum | Plots | Biomass (Mg/ha) | tCO₂e/ha | Uncertainty (90% CI) | Area (ha) | Stock (Mt CO₂e) |
|---|---|---|---|---|---|---|
| Dense forest | 20 | 330 | 778 | ±4.8% | 29,641 | 23.1 |
| Open forest | 15 | 227 | 537 | ±7.5% | 20,496 | 11.0 |
| Secondary vegetation | 10 | 87 | 206 | ±6.6% | 13,132 | 2.7 |
| **Total** | **45** | | | **±3.6%** | **63,269** | **36.8** (conservative: 35.5) |

- The **raw satellite map underestimates dense forest by 18%** and **overestimates secondary vegetation by 51%**, exactly the saturation effect described in the literature.
- Calibrated with the plots, the error per stratum drops to **−8% and +17%**. The map helps show *where* the carbon is, but **the official number should come from the inventory**.
- The total uncertainty of **3.6%** shows that 45 plots well distributed across strata already give a robust estimate.

![Validation and stocks](outputs/validacao_estoques.png)

Full tables in [`outputs/`](outputs/): `estoques_por_estrato.csv`, `parcelas_resultado.csv`, `inventario_x_mapa.csv` and the raster `agb_calibrado.tif`.

## 📐 Reference methodologies
The calculation follows the stock quantification logic used in forest carbon projects:
- **Verra (VCS):** [VM0048 v1.0 — Reducing Emissions from Deforestation and Forest Degradation](https://verra.org/documents/methodology-for-reducing-emissions-from-deforestation-and-forest-degradation) and [VMD0055 v1.1 — Estimation of Emission Reductions from Avoiding Unplanned Deforestation](https://verra.org/documents/vmd0055-estimation-emission-reductions-from-avoiding-unplanned-deforestation-v1-1), to turn conserved forest area into avoided emissions (tCO₂e/ha per stratum); and [VM0047 v1.1 — Afforestation, Reforestation and Revegetation](https://verra.org/methodologies/vm0047), for removals in restoration projects. In both, the inventory **uncertainty** enters the calculation, which is why the project reports the 90% CI and a conservative stock (lower bound).
- **[Cercarbono](https://www.cercarbono.com/):** the **M/LU-REDD+** and **ARR (CM-LU-002)** methodologies use the same carbon pools (above- and below-ground biomass) and allometric equations from the literature, such as Chave et al. (2014).

> This repository is a **teaching simplification** with synthetic data: it shows the logic behind these steps, but does not replace the full application of the methodologies, the official tools or third-party validation/verification.

## 🗂️ Data
| File | Content |
|---|---|
| `data/inventario/parcelas.csv` | 45 plots of 0.25 ha (UTM 21S coordinates, stratum) |
| `data/inventario/arvores.csv` | DBH, species and height (when measured) of each tree |
| `data/densidade_madeira.csv` | Basic wood density by species |
| `data/estratos.geojson` | Vegetation strata |
| `data/agb_sensoriamento.tif` | Satellite biomass map, 100 m |

> ⚠️ **Synthetic data** (`src/gerar_dados.py`). Densities are approximate values from the Global Wood Density Database. For real data:
> [ESA CCI Biomass](https://climate.esa.int/en/projects/biomass/) or GEDI L4B maps · density from the [Global Wood Density Database](https://datadryad.org/stash/dataset/doi:10.5061/dryad.234) · the [BIOMASS (R)](https://cran.r-project.org/package=BIOMASS) package, a reference for this analysis.

## ▶️ How to run
```bash
pip install -r requirements.txt
python src/gerar_dados.py
python src/calcular.py
```

## 📚 References
- Chave, J. et al. (2014). *Improved allometric models to estimate the aboveground biomass of tropical trees.* Global Change Biology, 20(10).
- Feldpausch, T. R. et al. (2012). *Tree height integrated into pantropical forest biomass estimates.* Biogeosciences, 9.
- IPCC (2006). *Guidelines for National Greenhouse Gas Inventories*, vol. 4 (AFOLU).

## 🛠️ Technologies
Python · rasterio · GeoPandas · SciPy (model fitting, statistics) · NumPy · Matplotlib · forest inventory · remote sensing

> The code and the static charts and maps are in Portuguese, the language of the original audience; the interactive demo can be switched to English, and this page summarizes the project in English.
