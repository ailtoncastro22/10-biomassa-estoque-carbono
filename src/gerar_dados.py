"""Gera dados sintéticos de uma área florestal fictícia na Amazônia:

- data/estratos.geojson            estratos de vegetação (vetorizados de um raster)
- data/agb_sensoriamento.tif       mapa de biomassa "de satélite" (100 m), com os vícios típicos:
                                   superestima áreas de pouca biomassa e satura nas de muita
- data/inventario/parcelas.csv     45 parcelas de 0,25 ha (amostragem estratificada)
- data/inventario/arvores.csv      árvores com DAP >= 10 cm; altura medida só em parte delas
- data/densidade_madeira.csv       densidade básica da madeira por espécie (g/cm³)

As densidades são valores de referência aproximados do Global Wood Density Database."""
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import shapes
from rasterio.transform import from_origin
from scipy.ndimage import gaussian_filter
from shapely.geometry import shape

RNG = np.random.default_rng(1010)
BASE = Path(__file__).resolve().parents[1] / "data"
UTM = "EPSG:31981"  # SIRGAS 2000 / UTM 21S
PIXEL, NL, NC = 100, 250, 320  # 25 x 32 km
ORIGEM = (610_000, 9_420_000)  # canto superior esquerdo (~ -5,2° / -56,0°)
ESTRATOS = {1: ("Floresta densa", 330), 2: ("Floresta aberta", 220), 3: ("Vegetação secundária", 85), 4: ("Não floresta", 6)}
PARCELAS_POR_ESTRATO = {1: 20, 2: 15, 3: 10}
AREA_PARCELA = 0.25  # ha

ESPECIES = pd.DataFrame([
    ("Manilkara huberi", 0.89), ("Dinizia excelsa", 0.86), ("Hymenaea courbaril", 0.80),
    ("Eschweilera coriacea", 0.79), ("Pouteria guianensis", 0.75), ("Goupia glabra", 0.71),
    ("Bertholletia excelsa", 0.59), ("Protium apiculatum", 0.58), ("Inga alba", 0.58),
    ("Carapa guianensis", 0.55), ("Jacaranda copaia", 0.33), ("Vismia guianensis", 0.45),
    ("Cecropia sciadophylla", 0.36), ("Pourouma guianensis", 0.40),
], columns=["especie", "densidade"])
PIONEIRAS = ["Cecropia sciadophylla", "Vismia guianensis", "Pourouma guianensis", "Jacaranda copaia", "Inga alba"]


def campo(sigma):
    z = gaussian_filter(RNG.normal(size=(NL, NC)), sigma)
    return (z - z.mean()) / z.std()


def altura(dap):
    """Relação hipsométrica tipo Weibull (como em Feldpausch et al. 2012) + ruído."""
    return 45 * (1 - np.exp(-0.045 * dap ** 0.85)) * RNG.lognormal(0, 0.12, size=np.shape(dap))


def gerar_arvores(id_parcela, estrato, alvo_mg_ha):
    """Sorteia árvores até a biomassa da parcela chegar perto do valor 'verdadeiro' do local."""
    secundaria = estrato == 3
    pesos = np.where(ESPECIES["especie"].isin(PIONEIRAS), 6 if secundaria else 0.4, 0.3 if secundaria else 1.0)
    linhas, total = [], 0.0
    while total < alvo_mg_ha * AREA_PARCELA * 1000:  # kg
        dap = 10 + RNG.exponential(8 if secundaria else 13)
        esp = RNG.choice(ESPECIES.index, p=pesos / pesos.sum())
        h = float(altura(dap)) * (0.75 if secundaria else 1)
        total += 0.0673 * (ESPECIES.loc[esp, "densidade"] * dap ** 2 * h) ** 0.976
        linhas.append([id_parcela, len(linhas) + 1, ESPECIES.loc[esp, "especie"], round(dap, 1),
                       round(h, 1) if RNG.random() < 0.35 else np.nan])  # só ~35% das alturas medidas
    return linhas


def main() -> None:
    (BASE / "inventario").mkdir(parents=True, exist_ok=True)
    transform = from_origin(*ORIGEM, PIXEL, PIXEL)

    # estratos a partir de um gradiente (desmatamento vindo do sul) + manchas aleatórias
    gradiente = np.linspace(1.6, -1.4, NL)[:, None]
    z = campo(14) + gradiente
    estrato = np.select([z > 0.55, z > -0.35, z > -1.2], [1, 2, 3], 4).astype("uint8")
    agb_real = np.vectorize(lambda e: ESTRATOS[e][1])(estrato) * (1 + 0.15 * campo(4))
    agb_real = np.clip(agb_real, 2, None)

    # mapa "de satélite": superestima abaixo de ~150 Mg/ha, satura acima de ~250 e tem ruído espacial
    sat = 300 * (1 - np.exp(-agb_real / 190)) + 25
    agb_sat = (sat * (1 + 0.12 * campo(2)) + RNG.normal(0, 12, size=sat.shape)).astype("float32")
    perfil = {"driver": "GTiff", "height": NL, "width": NC, "count": 1, "dtype": "float32", "crs": UTM,
              "transform": transform, "nodata": -9999, "compress": "lzw"}
    with rasterio.open(BASE / "agb_sensoriamento.tif", "w", **perfil) as dst:
        dst.write(agb_sat, 1)

    polis = [{"estrato_id": int(v), "estrato": ESTRATOS[int(v)][0], "geometry": shape(g)}
             for g, v in shapes(estrato, transform=transform)]
    gpd.GeoDataFrame(polis, crs=UTM).dissolve("estrato_id").reset_index().to_file(BASE / "estratos.geojson")

    parcelas, arvores = [], []
    for e, n in PARCELAS_POR_ESTRATO.items():
        linhas, colunas = np.where(estrato == e)
        for i in RNG.choice(len(linhas), n, replace=False):
            pid = f"P{len(parcelas) + 1:02d}"
            x, y = rasterio.transform.xy(transform, linhas[i], colunas[i])
            parcelas.append([pid, ESTRATOS[e][0], round(x), round(y), AREA_PARCELA])
            arvores += gerar_arvores(pid, e, agb_real[linhas[i], colunas[i]])
    pd.DataFrame(parcelas, columns=["parcela", "estrato", "x_utm", "y_utm", "area_ha"]).to_csv(BASE / "inventario" / "parcelas.csv", index=False)
    pd.DataFrame(arvores, columns=["parcela", "arvore", "especie", "dap_cm", "altura_m"]).to_csv(BASE / "inventario" / "arvores.csv", index=False)
    ESPECIES.to_csv(BASE / "densidade_madeira.csv", index=False)
    print(f"{len(parcelas)} parcelas, {len(arvores)} árvores; raster {NC}x{NL} px de {PIXEL} m")


if __name__ == "__main__":
    main()
