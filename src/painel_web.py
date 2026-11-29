"""Gera o mapa interativo de biomassa e carbono (outputs/painel_carbono.html).

- Mapa de biomassa calibrado (raster) sobre o mapa base; clique em qualquer ponto para ler o pixel
- Parcelas do inventário com a biomassa medida e a estimada pelo satélite
- Estoque por estrato com intervalo de confiança de 90% e uma calculadora de estoque para uma área

Uso:  python src/painel_web.py   (depois de src/calcular.py)
"""
import base64
import io
import json
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from PIL import Image
from rasterio.warp import Resampling, calculate_default_transform, reproject

from painel import gerar

RAIZ = Path(__file__).resolve().parents[1]
RAMPA = ["#edf8e9", "#bae4b3", "#74c476", "#31a354", "#006d2c", "#00441b"]  # verde sequencial: mais biomassa = mais escuro
VMAX = 450


def raster_wgs84(caminho):
    with rasterio.open(caminho) as src:
        tr, w, h = calculate_default_transform(src.crs, "EPSG:4326", src.width, src.height, *src.bounds)
        dst = np.full((h, w), np.nan, dtype="float32")
        reproject(rasterio.band(src, 1), dst, dst_transform=tr, dst_crs="EPSG:4326",
                  src_nodata=src.nodata, dst_nodata=np.nan, resampling=Resampling.nearest)
    cores = np.array([[int(c[i:i + 2], 16) for i in (1, 3, 5)] for c in RAMPA])
    v = np.clip(np.nan_to_num(dst, nan=0), 0, VMAX)
    pos = np.linspace(0, VMAX, len(RAMPA))
    rgb = np.stack([np.interp(v, pos, cores[:, k]) for k in range(3)], axis=-1).astype("uint8")
    alfa = np.where(np.isnan(dst), 0, 230).astype("uint8")
    buf = io.BytesIO()
    Image.fromarray(np.dstack([rgb, alfa]), "RGBA").save(buf, "PNG", optimize=True)
    oeste, norte = tr * (0, 0)
    leste, sul = tr * (w, h)
    valores = np.where(np.isnan(dst), -1, np.round(dst)).astype(int).ravel().tolist()
    return {"png": base64.b64encode(buf.getvalue()).decode(), "limites": [[sul, oeste], [norte, leste]],
            "w": w, "h": h, "valores": valores}


def main():
    D, OUT = RAIZ / "data", RAIZ / "outputs"
    estratos = gpd.read_file(D / "estratos.geojson")
    parcelas = pd.read_csv(OUT / "parcelas_resultado.csv")
    pts = gpd.GeoDataFrame(parcelas, geometry=gpd.points_from_xy(parcelas.x_utm, parcelas.y_utm), crs=estratos.crs).to_crs("EPSG:4326")
    parcelas["lat"], parcelas["lon"] = pts.geometry.y.round(6), pts.geometry.x.round(6)
    est = pd.read_csv(OUT / "estoques_por_estrato.csv")
    comp = pd.read_csv(OUT / "inventario_x_mapa.csv", index_col=0).reset_index(names="estrato")

    dados = {
        "raster": raster_wgs84(OUT / "agb_calibrado.tif"), "rampa": RAMPA, "vmax": VMAX,
        "estratos": json.loads(estratos.assign(geometry=estratos.geometry.simplify(60)).to_crs("EPSG:4326").to_json(drop_id=True, to_wgs84=False)),
        "parcelas": parcelas[["parcela", "estrato", "lat", "lon", "n_arvores", "agb_mg_ha", "co2e_t_ha", "agb_mapa", "agb_calibrado_loo"]].to_dict("records"),
        "estoques": est.fillna(0).to_dict("records"), "comparacao": comp.to_dict("records"),
    }

    css = """
.layout{display:grid;grid-template-columns:1fr minmax(300px,380px);gap:14px}
@media (max-width:980px){.layout{grid-template-columns:1fr}}
#mapa{height:600px}
.barra-cor{height:10px;border-radius:5px;width:170px;display:inline-block;vertical-align:middle;margin:0 6px}
.pixel{font-size:.95rem;line-height:1.6}
.pixel b{font-size:1.25rem}
.calc input,.calc select{width:100%}
.calc label{display:block;font-size:.78rem;color:var(--text2);margin:8px 0 3px}
"""
    corpo = """
<section class="kpis" id="kpis"></section>
<div class="layout">
  <div class="cartao" style="min-width:0"><div id="mapa" class="mapa"></div>
    <div class="legenda"><span>Biomassa acima do solo (Mg/ha): 0<span class="barra-cor" id="barra"></span><span id="vmax"></span>+</span>
      <span><i style="background:#fff;border:2px solid #1f1f1f;border-radius:50%"></i>Parcela de inventário</span>
      <span><i style="border:2px solid var(--s1)"></i>Floresta densa</span><span><i style="border:2px solid var(--s2)"></i>Floresta aberta</span><span><i style="border:2px solid var(--s3)"></i>Vegetação secundária</span>
      <label style="display:inline-flex;gap:5px;align-items:center"><input type="checkbox" id="f-raster" checked>raster</label>
      <label style="display:inline-flex;gap:5px;align-items:center"><input type="checkbox" id="f-estratos" checked>estratos</label></div></div>
  <div style="display:flex;flex-direction:column;gap:14px">
    <div class="cartao"><h2>Clique no mapa</h2><p class="nota">Leitura do pixel do mapa de biomassa calibrado (100 m)</p><div class="pixel" id="pixel">–</div></div>
    <div class="cartao calc"><h2>Calculadora de estoque</h2><p class="nota">Estoque de carbono para uma área, com o IC de 90% do inventário</p>
      <label>Estrato<select id="c-estrato"></select></label>
      <label>Área (ha)<input type="number" id="c-area" value="1000" min="0" step="100"></label>
      <div id="c-res" style="margin-top:10px"></div></div>
  </div>
</div>
<div class="grade" style="margin-top:14px">
  <div class="cartao"><h2>Estoque por estrato (tCO₂e/ha)</h2><p class="nota">Média do inventário e intervalo de confiança de 90%</p><div class="area-grafico"><canvas id="g-estoque"></canvas></div></div>
  <div class="cartao"><h2>Satélite × inventário (Mg/ha)</h2><p class="nota">O mapa bruto subestima a floresta densa e superestima a secundária; a calibração reduz o viés</p><div class="area-grafico"><canvas id="g-comp"></canvas></div></div>
  <div class="cartao largo"><h2>Parcelas do inventário</h2><p class="nota">Clique para localizar no mapa</p><div class="tabela-wrap" id="t-parc"></div></div>
</div>"""

    script = r"""
const R = D.raster, s = SERIES();
$("#barra").style.background = `linear-gradient(90deg, ${D.rampa.join(",")})`; $("#vmax").textContent = D.vmax;
const total = D.estoques.find((e) => e.estrato === "Total"), estratos = D.estoques.filter((e) => e.estrato !== "Total");
kpis("#kpis", [
  { rotulo: "Estoque total", valor: nf(total.estoque_mt_co2e, 1) + " Mt CO₂e", nota: `±${nf(total.incerteza_pct, 1)}% (IC 90%)` },
  { rotulo: "Estoque conservador", valor: nf(total.estoque_conservador_mt, 1) + " Mt CO₂e", nota: "limite inferior do IC" },
  { rotulo: "Área florestal", valor: nf(total.area_ha) + " ha" },
  { rotulo: "Parcelas de inventário", valor: nf(D.parcelas.length), nota: nf(soma(D.parcelas, (p) => p.n_arvores)) + " árvores medidas" },
]);

const mapa = mapaBase("mapa");
const raster = L.imageOverlay("data:image/png;base64," + R.png, R.limites, { opacity: 0.9 }).addTo(mapa);
const corEstrato = { "Floresta densa": s[0], "Floresta aberta": s[1], "Vegetação secundária": s[2], "Não floresta": cor("--axis") };
const camEstratos = L.geoJSON(D.estratos, { style: (f) => ({ color: corEstrato[f.properties.estrato] || cor("--axis"), weight: 1.5, fill: false }), interactive: false }).addTo(mapa);
const marcadores = {};
const camParc = L.layerGroup(D.parcelas.map((p) => (marcadores[p.parcela] = L.circleMarker([p.lat, p.lon], { radius: 6, color: "#1f1f1f", weight: 2, fillColor: "#fff", fillOpacity: 1 })
  .bindPopup(`<b>${p.parcela}</b> · ${esc(p.estrato)}<br>${p.n_arvores} árvores na parcela de 0,25 ha<br>Inventário: <b>${nf(p.agb_mg_ha)} Mg/ha</b> (${nf(p.co2e_t_ha)} tCO₂e/ha)<br>Satélite bruto: ${nf(p.agb_mapa)} · calibrado: ${nf(p.agb_calibrado_loo)} Mg/ha`)))).addTo(mapa);
mapa.fitBounds(R.limites);
$("#f-raster").addEventListener("change", (e) => (e.target.checked ? raster.addTo(mapa) : raster.remove()));
$("#f-estratos").addEventListener("change", (e) => (e.target.checked ? camEstratos.addTo(mapa) : camEstratos.remove()));

let marcaPixel = null;
mapa.on("click", (e) => {
  const [[sul, oeste], [norte, leste]] = R.limites;
  const col = Math.floor((e.latlng.lng - oeste) / (leste - oeste) * R.w), lin = Math.floor((norte - e.latlng.lat) / (norte - sul) * R.h);
  const v = col >= 0 && col < R.w && lin >= 0 && lin < R.h ? R.valores[lin * R.w + col] : -1;
  marcaPixel?.remove(); marcaPixel = L.circleMarker(e.latlng, { radius: 5, color: cor("--crit"), weight: 2, fill: false }).addTo(mapa);
  if (v < 0) { $("#pixel").innerHTML = "Fora da área do mapa."; return; }
  const co2 = v * 1.37 * 0.47 * 44 / 12;
  $("#pixel").innerHTML = `<b>${nf(v)} Mg/ha</b> de biomassa acima do solo<br>≈ ${nf(co2)} tCO₂e/ha (com raízes)<br><span class="dica">${e.latlng.lat.toFixed(5)}, ${e.latlng.lng.toFixed(5)}</span>`;
});

opcoes("#c-estrato", estratos.map((e) => e.estrato), null);
function calcular() {
  const e = estratos.find((x) => x.estrato === $("#c-estrato").value), a = Math.max(0, +$("#c-area").value || 0);
  const med = a * e.co2e_t_ha, lo = a * (e.co2e_t_ha - e.semi_ic), hi = a * (e.co2e_t_ha + e.semi_ic);
  $("#c-res").innerHTML = `<div class="kpi" style="padding:10px 12px"><span>Estoque estimado</span><strong>${nf(med)} tCO₂e</strong>
    <small>IC 90%: ${nf(lo)} a ${nf(hi)}</small></div><div class="kpi" style="padding:10px 12px;margin-top:8px"><span>Valor conservador (limite inferior)</span><strong>${nf(lo)} tCO₂e</strong>
    <small>${nf(e.co2e_t_ha, 0)} ± ${nf(e.semi_ic, 1)} tCO₂e/ha · ${e.n_parcelas} parcelas</small></div>`;
}
$$("#c-estrato, #c-area").forEach((x) => x.addEventListener("input", calcular)); calcular();

grafico("g-estoque", { data: { labels: estratos.map((e) => e.estrato), datasets: [
    { type: "bar", label: "IC 90%", data: estratos.map((e) => [e.co2e_t_ha - e.semi_ic, e.co2e_t_ha + e.semi_ic]), backgroundColor: cor("--seq2"), barPercentage: 0.35, order: 2 },
    { type: "line", label: "média", data: estratos.map((e) => e.co2e_t_ha), showLine: false, pointRadius: 6, pointStyle: "rectRot", backgroundColor: cor("--seq5"), borderColor: cor("--seq5"), order: 1 }] },
  options: { scales: { y: { beginAtZero: true, title: { display: true, text: "tCO₂e/ha" } }, x: { grid: { display: false } } },
    plugins: { tooltip: { callbacks: { label: (c) => (Array.isArray(c.raw) ? `IC 90%: ${nf(c.raw[0])} a ${nf(c.raw[1])}` : `média: ${nf(c.raw)} tCO₂e/ha`) } } } } });

grafico("g-comp", { type: "bar", data: { labels: D.comparacao.map((c) => c.estrato), datasets: [
    { label: "Satélite bruto", data: D.comparacao.map((c) => c.mapa_bruto), backgroundColor: s[1] },
    { label: "Satélite calibrado", data: D.comparacao.map((c) => c.mapa_calibrado), backgroundColor: s[0] },
    { label: "Inventário (referência)", data: D.comparacao.map((c) => c.inventario), backgroundColor: cor("--text") }] },
  options: { scales: { y: { beginAtZero: true }, x: { grid: { display: false } } },
    plugins: { tooltip: { callbacks: { label: (c) => `${c.dataset.label}: ${nf(c.raw)} Mg/ha`, footer: (it) => { const r = D.comparacao[it[0].dataIndex];
      return `Viés bruto ${r.dif_mapa_bruto_pct > 0 ? "+" : ""}${nf(r.dif_mapa_bruto_pct, 1)}% · calibrado ${r.dif_mapa_calibrado_pct > 0 ? "+" : ""}${nf(r.dif_mapa_calibrado_pct, 1)}%`; } } } } } });

tabela("#t-parc", [{ chave: "parcela", rotulo: "Parcela" }, { chave: "estrato", rotulo: "Estrato" }, { chave: "n_arvores", rotulo: "Árvores", num: true },
  { chave: "agb_mg_ha", rotulo: "Inventário (Mg/ha)", num: true, fmt: (v) => nf(v) }, { chave: "agb_mapa", rotulo: "Satélite bruto", num: true, fmt: (v) => nf(v) },
  { chave: "agb_calibrado_loo", rotulo: "Calibrado (LOO)", num: true, fmt: (v) => nf(v) }, { chave: "co2e_t_ha", rotulo: "tCO₂e/ha", num: true, fmt: (v) => nf(v) }],
  D.parcelas, { aoClicar: (p) => { mapa.setView([p.lat, p.lon], 13); marcadores[p.parcela].openPopup(); scrollTo({ top: 0, behavior: "smooth" }); } });
"""
    destino = gerar(OUT / "painel_carbono.html", "Biomassa e estoque de carbono",
                    "Mapa de biomassa calibrado com 45 parcelas de inventário. Clique no mapa para ler um pixel, "
                    "consulte as parcelas e calcule o estoque de carbono de uma área com o intervalo de confiança.",
                    dados, corpo, script, libs=("chart", "leaflet"), repo="10-biomassa-estoque-carbono", css_extra=css)
    print(f"Painel salvo em {destino} ({destino.stat().st_size / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
