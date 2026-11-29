# 🌲 Biomassa e Estoque de Carbono: Inventário Florestal + Sensoriamento Remoto

🇧🇷 Português · [🇺🇸 English](README.en.md)

Cálculo do **estoque de carbono (tCO₂e)** de uma área florestal na Amazônia a partir de **45 parcelas de inventário** (5 mil árvores), com incerteza por estrato. Inclui também a **validação e calibração de um mapa de biomassa de satélite**: o tipo de análise que embasa projetos de carbono florestal (REDD+, ARR) e relatórios de emissões.

![Mapas de biomassa](outputs/mapa_biomassa.png)

## 🖥️ Demo interativa
**[Abrir a demo →](https://ailtoncastro22.github.io/demos/carbono.html)**: mapa de biomassa com leitura de pixel por clique, parcelas do inventário e calculadora de estoque com IC de 90%.

Para gerar localmente: `python src/painel_web.py` cria [`outputs/painel_carbono.html`](outputs/painel_carbono.html), um HTML autocontido que abre direto no navegador.

## 🎯 Desafio
Mapas globais de biomassa feitos por satélite cobrem tudo, mas **erram de forma sistemática**: superestimam áreas de pouca biomassa e "saturam" em florestas densas. O inventário de campo é preciso, mas só mede pontos. A pergunta é: **quanto carbono existe na área, com que incerteza, e quanto dá para confiar no mapa?**

## ⚙️ Método
1. **Alturas.** Só ~35% das árvores têm altura medida, como acontece em campo. As demais são estimadas por um **modelo hipsométrico** (Weibull) ajustado por estrato com `scipy.optimize.curve_fit`.
2. **Biomassa por árvore.** Usa a equação pantropical de **Chave et al. (2014)**:  `AGB = 0,0673 × (ρ · DAP² · H)^0,976`. A densidade da madeira (ρ) vem da espécie e, quando falta, da média da parcela.
3. **Do campo ao CO₂e.** Biomassa de raiz pela razão raiz:parte aérea de 0,37, fração de carbono de 0,47 (ambas IPCC 2006) e conversão C → CO₂ por 44/12.
4. **Estatística.** Por estrato: média, **IC de 90%** (t de Student) e incerteza em %. O total estratificado combina o erro dos estratos. Também é reportado o **estoque conservador** (limite inferior do IC), já que padrões de carbono descontam incerteza.
5. **Sensoriamento remoto** (`rasterio`):
   - extração do valor do mapa em cada parcela;
   - viés e RMSE;
   - calibração linear com **validação cruzada leave-one-out**;
   - médias por estrato com o raster de estratos (`rasterize`);
   - exportação do GeoTIFF calibrado.

## 🔍 Resultados
| Estrato | Parcelas | Biomassa (Mg/ha) | tCO₂e/ha | Incerteza (IC 90%) | Área (ha) | Estoque (Mt CO₂e) |
|---|---|---|---|---|---|---|
| Floresta densa | 20 | 330 | 778 | ±4,8% | 29.641 | 23,1 |
| Floresta aberta | 15 | 227 | 537 | ±7,5% | 20.496 | 11,0 |
| Vegetação secundária | 10 | 87 | 206 | ±6,6% | 13.132 | 2,7 |
| **Total** | **45** | | | **±3,6%** | **63.269** | **36,8** (conservador: 35,5) |

- O **mapa de satélite bruto subestima a floresta densa em 18%** e **superestima a vegetação secundária em 51%**, exatamente o efeito de saturação descrito na literatura.
- Calibrado com as parcelas, o erro por estrato cai para **−8% e +17%**. O mapa ajuda a mostrar *onde* está o carbono, mas **o número oficial deve vir do inventário**.
- A incerteza total de **3,6%** mostra que 45 parcelas bem distribuídas por estrato já dão uma estimativa robusta.

![Validação e estoques](outputs/validacao_estoques.png)

Tabelas completas em [`outputs/`](outputs/): `estoques_por_estrato.csv`, `parcelas_resultado.csv`, `inventario_x_mapa.csv` e o raster `agb_calibrado.tif`.

## 📐 Metodologias de referência
O cálculo segue a lógica de quantificação de estoques usada em projetos de carbono florestal:
- **Verra (VCS):** [VM0048 v1.0 — Reducing Emissions from Deforestation and Forest Degradation](https://verra.org/documents/methodology-for-reducing-emissions-from-deforestation-and-forest-degradation) e [VMD0055 v1.1 — Estimation of Emission Reductions from Avoiding Unplanned Deforestation](https://verra.org/documents/vmd0055-estimation-emission-reductions-from-avoiding-unplanned-deforestation-v1-1), para converter área de floresta mantida em emissões evitadas (tCO₂e/ha por estrato); e [VM0047 v1.1 — Afforestation, Reforestation and Revegetation](https://verra.org/methodologies/vm0047), para remoções em projetos de restauração. Nas duas, a **incerteza** do inventário entra no cálculo, por isso o projeto reporta o IC de 90% e um estoque conservador (limite inferior).
- **[Cercarbono](https://www.cercarbono.com/):** as metodologias **M/LU-REDD+** e **ARR (CM-LU-002)** usam os mesmos compartimentos de carbono (biomassa acima e abaixo do solo) e equações alométricas de literatura, como Chave et al. (2014).

> Este repositório é uma **simplificação didática** com dados sintéticos: mostra a lógica geoespacial por trás dessas etapas, mas não substitui a aplicação integral das metodologias, das ferramentas oficiais nem da validação/verificação por terceiros.

## 🗂️ Dados
| Arquivo | Conteúdo |
|---|---|
| `data/inventario/parcelas.csv` | 45 parcelas de 0,25 ha (coordenadas UTM 21S, estrato) |
| `data/inventario/arvores.csv` | DAP, espécie e altura (quando medida) de cada árvore |
| `data/densidade_madeira.csv` | Densidade básica da madeira por espécie |
| `data/estratos.geojson` | Estratos de vegetação |
| `data/agb_sensoriamento.tif` | Mapa de biomassa de satélite, 100 m |

> ⚠️ **Dados sintéticos** (`src/gerar_dados.py`). As densidades são valores aproximados do Global Wood Density Database. Para dados reais:
> mapas [ESA CCI Biomass](https://climate.esa.int/en/projects/biomass/) ou GEDI L4B · densidade [Global Wood Density Database](https://datadryad.org/stash/dataset/doi:10.5061/dryad.234) · pacote [BIOMASS (R)](https://cran.r-project.org/package=BIOMASS), referência para esta análise.

## ▶️ Como rodar
```bash
pip install -r requirements.txt
python src/gerar_dados.py
python src/calcular.py
```

## 📚 Referências
- Chave, J. et al. (2014). *Improved allometric models to estimate the aboveground biomass of tropical trees.* Global Change Biology, 20(10).
- Feldpausch, T. R. et al. (2012). *Tree height integrated into pantropical forest biomass estimates.* Biogeosciences, 9.
- IPCC (2006). *Guidelines for National Greenhouse Gas Inventories*, vol. 4 (AFOLU).

## 🛠️ Tecnologias
Python · rasterio · GeoPandas · SciPy (ajuste de modelos, estatística) · NumPy · Matplotlib · inventário florestal · sensoriamento remoto
