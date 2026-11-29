"""Estimativa de biomassa e estoque de carbono a partir de inventário florestal + validação e
calibração de um mapa de biomassa de sensoriamento remoto.

Etapas:
 1. Completa as alturas não medidas com um modelo hipsométrico ajustado por estrato
 2. Biomassa acima do solo por árvore (Chave et al. 2014, eq. 4) e por parcela (Mg/ha)
 3. Raiz, carbono e CO2e; média, IC de 90% e incerteza por estrato; total estratificado
 4. Compara o mapa de satélite com as parcelas (viés, RMSE), calibra e valida (leave-one-out)

Uso:  python src/calcular.py
"""
from pathlib import Path

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from scipy import stats
from scipy.optimize import curve_fit

import cartografia as carto
import estilo

RAIZ = Path(__file__).resolve().parents[1]
DATA, OUT = RAIZ / "data", RAIZ / "outputs"
RAZAO_RAIZ = 0.37        # raiz:parte aérea, floresta tropical úmida (IPCC 2006, vol. 4, tab. 4.4)
FRACAO_C = 0.47          # fração de carbono da biomassa seca (IPCC 2006)
C_PARA_CO2 = 44 / 12
CONFIANCA = 0.90         # nível de confiança usual em padrões de carbono
CORES = {"Floresta densa": "#1b5e20", "Floresta aberta": "#66bb6a", "Vegetação secundária": "#c0ca33"}


def weibull(d, a, b, c):
    return a * (1 - np.exp(-b * d ** c))


# ------------------------------------------------------------ 1. alturas
def completar_alturas(arv: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    modelos = {}
    for estrato, g in arv.dropna(subset=["altura_m"]).groupby("estrato"):
        (a, b, c), _ = curve_fit(weibull, g["dap_cm"], g["altura_m"], p0=(40, 0.05, 0.8), maxfev=10_000)
        modelos[estrato] = (a, b, c)
    estimada = arv.apply(lambda r: weibull(r["dap_cm"], *modelos[r["estrato"]]), axis=1)
    arv["altura_origem"] = np.where(arv["altura_m"].isna(), "estimada", "medida")
    arv["altura_m"] = arv["altura_m"].fillna(estimada)
    return arv, modelos


# ---------------------------------------------------------- 2-3. biomassa
def biomassa_parcelas(arv: pd.DataFrame, parcelas: pd.DataFrame) -> pd.DataFrame:
    dens = pd.read_csv(DATA / "densidade_madeira.csv")
    arv = arv.merge(dens, on="especie", how="left")
    arv["densidade"] = arv["densidade"].fillna(arv.groupby("parcela")["densidade"].transform("mean"))  # sem dado: média da parcela
    arv["agb_kg"] = 0.0673 * (arv["densidade"] * arv["dap_cm"] ** 2 * arv["altura_m"]) ** 0.976
    p = arv.groupby("parcela").agg(n_arvores=("arvore", "size"), agb_kg=("agb_kg", "sum")).reset_index()
    p = parcelas.merge(p, on="parcela")
    p["arvores_ha"] = p["n_arvores"] / p["area_ha"]
    p["agb_mg_ha"] = p["agb_kg"] / 1000 / p["area_ha"]
    p["bgb_mg_ha"] = p["agb_mg_ha"] * RAZAO_RAIZ
    p["co2e_t_ha"] = (p["agb_mg_ha"] + p["bgb_mg_ha"]) * FRACAO_C * C_PARA_CO2
    return p.drop(columns="agb_kg")


def estoques(p: pd.DataFrame, area_estrato: pd.Series) -> pd.DataFrame:
    g = p.groupby("estrato")["co2e_t_ha"]
    t = pd.DataFrame({"n_parcelas": g.size(), "agb_mg_ha": p.groupby("estrato")["agb_mg_ha"].mean(),
                      "co2e_t_ha": g.mean(), "desvio": g.std()})
    t["semi_ic"] = stats.t.ppf(0.5 + CONFIANCA / 2, t["n_parcelas"] - 1) * t["desvio"] / np.sqrt(t["n_parcelas"])
    t["incerteza_pct"] = 100 * t["semi_ic"] / t["co2e_t_ha"]
    t["area_ha"] = area_estrato.reindex(t.index)
    t["estoque_mt_co2e"] = t["co2e_t_ha"] * t["area_ha"] / 1e6
    t["estoque_conservador_mt"] = (t["co2e_t_ha"] - t["semi_ic"]) * t["area_ha"] / 1e6
    # total estratificado: erro padrão combinado dos estratos
    total = t["estoque_mt_co2e"].sum()
    ep_total = np.sqrt(((t["area_ha"] * t["desvio"]) ** 2 / t["n_parcelas"]).sum()) / 1e6
    semi_total = stats.norm.ppf(0.5 + CONFIANCA / 2) * ep_total
    t.loc["Total"] = {"n_parcelas": t["n_parcelas"].sum(), "area_ha": t["area_ha"].sum(), "estoque_mt_co2e": total,
                      "incerteza_pct": 100 * semi_total / total, "estoque_conservador_mt": total - semi_total}
    return t.loc[[*CORES, "Total"]]


# --------------------------------------------------- 4. mapa de satélite
def validar_mapa(p: pd.DataFrame, estratos: gpd.GeoDataFrame):
    with rasterio.open(DATA / "agb_sensoriamento.tif") as src:
        mapa, perfil = src.read(1, masked=True), src.profile
        p["agb_mapa"] = [v[0] for v in src.sample(zip(p["x_utm"], p["y_utm"]))]
    grade_estratos = rasterize(zip(estratos.geometry, estratos.index), out_shape=mapa.shape,
                               transform=perfil["transform"], fill=-1)

    obs, prev = p["agb_mg_ha"].to_numpy(), p["agb_mapa"].to_numpy()
    b, a = np.polyfit(prev, obs, 1)  # calibração linear: campo = a + b * mapa
    loo = np.empty_like(obs)  # validação cruzada leave-one-out: cada parcela é prevista sem participar do ajuste
    for i in range(len(obs)):
        m = np.arange(len(obs)) != i
        bi, ai = np.polyfit(prev[m], obs[m], 1)
        loo[i] = ai + bi * prev[i]
    p["agb_calibrado_loo"] = loo

    def metricas(est):
        return {"vies": float(np.mean(est - obs)), "rmse": float(np.sqrt(np.mean((est - obs) ** 2))),
                "r2": float(1 - np.sum((obs - est) ** 2) / np.sum((obs - obs.mean()) ** 2))}

    calibrado = np.clip(a + b * mapa, 0, None)
    perfil.update(dtype="float32")
    with rasterio.open(OUT / "agb_calibrado.tif", "w", **perfil) as dst:
        dst.write(calibrado.filled(perfil["nodata"]).astype("float32"), 1)
    medias = pd.DataFrame({nome: {e["estrato"]: float(arr[grade_estratos == i].mean()) for i, e in estratos.iterrows()}
                           for nome, arr in [("mapa_bruto", mapa), ("mapa_calibrado", calibrado)]})
    return {"bruto": metricas(prev), "calibrado": metricas(loo), "coef": (a, b), "medias": medias}, mapa, calibrado, perfil


# ------------------------------------------------------------- gráficos
def figuras(arv, modelos, p, tab, val, mapa, calibrado, perfil, estratos):
    t = perfil["transform"]
    ext = [t.c, t.c + t.a * perfil["width"], t.f + t.e * perfil["height"], t.f]
    fig, axs = plt.subplots(1, 2, figsize=(13, 5.6))
    for ax, dado, titulo in [(axs[0], mapa, "Mapa de satélite (bruto)"), (axs[1], calibrado, "Mapa calibrado com o inventário")]:
        im = ax.imshow(dado, extent=ext, cmap="YlGn", vmin=0, vmax=420)
        estratos.boundary.plot(ax=ax, color="#333", linewidth=0.4)
        ax.scatter(p["x_utm"], p["y_utm"], c=p["agb_mg_ha"], cmap="YlGn", vmin=0, vmax=420, edgecolor="#c0392b",
                   s=38, linewidth=1.2, label="Parcelas (cor = biomassa medida)")
        ax.set_title(titulo, loc="left")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.grid(False)
        for lado in ax.spines.values():
            lado.set_visible(True)
            lado.set_color(carto.TINTA)
        carto.barra_escala(ax)
    axs[0].legend(loc="upper left", fontsize=8, frameon=True, framealpha=0.9)
    fig.colorbar(im, ax=axs, shrink=0.8, label="Biomassa acima do solo (Mg/ha)")
    fig.text(0.01, -0.02, "SIRGAS 2000 / UTM · contornos: estratos florestais · dados sintéticos para portfólio",
             fontsize=8, color="#666")
    fig.canvas.draw()
    for ax in axs:
        carto.norte(fig, ax, 0.11)
    fig.savefig(OUT / "mapa_biomassa.png", dpi=130, bbox_inches="tight")
    plt.close(fig)

    estilo.aplicar()
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.8))
    d = np.linspace(10, arv["dap_cm"].max(), 200)
    medidas = arv[arv["altura_origem"] == "medida"]
    for estrato, cor in CORES.items():
        g = medidas[medidas["estrato"] == estrato]
        axs[0].scatter(g["dap_cm"], g["altura_m"], s=6, alpha=0.35, color=cor)
        axs[0].plot(d, weibull(d, *modelos[estrato]), color=cor, lw=2.2, label=estrato)
    axs[0].set(title="Modelo hipsométrico (alturas medidas)", xlabel="DAP (cm)", ylabel="Altura (m)")
    axs[0].legend(fontsize=8)

    lim = [0, max(p["agb_mg_ha"].max(), p["agb_mapa"].max()) * 1.08]
    axs[1].plot(lim, lim, color="#999", ls="--", lw=1, label="1:1")
    axs[1].scatter(p["agb_mapa"], p["agb_mg_ha"], color="#e67e22", s=22,
                   label=f"Bruto · RMSE {val['bruto']['rmse']:.0f} · viés {val['bruto']['vies']:+.0f}", edgecolor="white", linewidth=0.4)
    axs[1].scatter(p["agb_calibrado_loo"], p["agb_mg_ha"], color="#1b5e20", s=22,
                   label=f"Calibrado (LOO) · RMSE {val['calibrado']['rmse']:.0f} · viés {val['calibrado']['vies']:+.0f}")
    axs[1].set(xlim=lim, ylim=lim, title="Mapa × parcelas (Mg/ha)", xlabel="Estimado pelo mapa", ylabel="Medido em campo")
    axs[1].legend(fontsize=8, loc="upper left")

    est = tab.drop(index="Total")
    axs[2].bar(est.index, est["co2e_t_ha"], yerr=est["semi_ic"], capsize=6, color=[CORES[e] for e in est.index])
    for i, (v, inc) in enumerate(zip(est["co2e_t_ha"], est["incerteza_pct"])):
        axs[2].text(i, v * 0.5, f"{v:.0f}\n±{estilo.numero(inc, 1)}%", ha="center", color="white", fontweight="bold")
    axs[2].set(title=f"Estoque por hectare (tCO₂e/ha, IC {CONFIANCA:.0%})", ylabel="tCO₂e/ha")
    axs[2].tick_params(axis="x", labelsize=8)
    axs[2].grid(axis="x", visible=False)
    fig.tight_layout()
    fig.savefig(OUT / "validacao_estoques.png", dpi=130)
    plt.close(fig)


def main() -> None:
    OUT.mkdir(exist_ok=True)
    parcelas = pd.read_csv(DATA / "inventario" / "parcelas.csv")
    arv = pd.read_csv(DATA / "inventario" / "arvores.csv").merge(parcelas[["parcela", "estrato"]], on="parcela")
    estratos = gpd.read_file(DATA / "estratos.geojson")
    area_estrato = estratos.set_index("estrato").area / 1e4

    arv, modelos = completar_alturas(arv)
    p = biomassa_parcelas(arv, parcelas)
    tab = estoques(p, area_estrato)
    val, mapa, calibrado, perfil = validar_mapa(p, estratos)
    figuras(arv, modelos, p, tab, val, mapa, calibrado, perfil, estratos)

    p.round(2).to_csv(OUT / "parcelas_resultado.csv", index=False)
    tab.round(2).to_csv(OUT / "estoques_por_estrato.csv")
    comp = val["medias"].reindex(CORES).assign(inventario=tab["agb_mg_ha"].drop("Total"))
    for col in ["mapa_bruto", "mapa_calibrado"]:
        comp[f"dif_{col}_pct"] = 100 * (comp[col] / comp["inventario"] - 1)
    comp.round(1).to_csv(OUT / "inventario_x_mapa.csv")

    n_med = (arv["altura_origem"] == "medida").sum()
    print(f"Árvores: {len(arv)} ({n_med} alturas medidas, {len(arv) - n_med} estimadas pelo modelo)")
    print(tab[["n_parcelas", "agb_mg_ha", "co2e_t_ha", "incerteza_pct", "area_ha", "estoque_mt_co2e", "estoque_conservador_mt"]].round(2).to_string())
    print("\nBiomassa média por estrato (Mg/ha), inventário × mapa:\n" + comp.round(1).to_string())
    a, b = val["coef"]
    print(f"\nMapa bruto: viés {val['bruto']['vies']:+.1f} Mg/ha, RMSE {val['bruto']['rmse']:.1f}, R² {val['bruto']['r2']:.2f}")
    print(f"Calibrado (campo = {a:.1f} + {b:.2f}·mapa), validação LOO: viés {val['calibrado']['vies']:+.1f}, "
          f"RMSE {val['calibrado']['rmse']:.1f}, R² {val['calibrado']['r2']:.2f}")


if __name__ == "__main__":
    main()
