# Step 7: figures. Drawn only from the fixed panel, the kit summary and the results folder; no new fitting. Colour.
import os, json, numpy as np, pandas as pd, geopandas as gpd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.ticker
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from scipy.stats import kendalltau, spearmanr
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
D = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"; O = D; K = O + "runs/K_main/"; os.makedirs(D + "figs", exist_ok=True)
def tif(fig, name, dpi):
    fig.savefig(D + "figs/_tmp.png", dpi=dpi, bbox_inches="tight"); Image.open(D + "figs/_tmp.png").convert("RGB").save(D + name, dpi=(dpi, dpi), compression="tiff_lzw"); os.remove(D + "figs/_tmp.png")
plt.rcParams.update({"font.family": "Arial", "font.size": 15, "axes.spines.top": False, "axes.spines.right": False})
P = pd.read_csv(O + "panel/panel_full_3206.csv", dtype={"sigungu_cd": str}); P = P[P.excluded == 0].copy(); P["exam"] = P.exam_m + P.exam_f; P["sir"] = P.cases / P.E_std
A = pd.read_csv(K + "area_map_229.csv", dtype={"sigungu_cd": str}); P = P.merge(A[["sigungu_cd", "area"]], on="sigungu_cd", validate="many_to_one"); assert len(P) == 3200
ST = {}
# Figure 1: A national flag percentage (Wilson 95% CI), B district SIR p90/p10 (district bootstrap 95% CI)
y = P.groupby("year")[["cases", "exam"]].sum(); p = y.cases / y.exam; n = y.exam; z = 1.959963984540054
c = (p + z * z / (2 * n)) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
rng = np.random.default_rng(30); W = P.pivot(index="area", columns="year", values="sir"); r = lambda m: np.nanquantile(m, .9, axis=0) / np.nanquantile(m, .1, axis=0)
pr = r(W.values); bs = np.array([r(W.values[rng.integers(0, len(W), len(W))]) for _ in range(2000)])
T = pd.DataFrame(dict(pct=100 * p, lo=100 * (c - h), hi=100 * (c + h), disp=pr, disp_lo=np.quantile(bs, .025, 0), disp_hi=np.quantile(bs, .975, 0)), index=y.index); T.to_csv(D + "figs/fig1_data.csv")
for nm, col in (("pct", "pct"), ("disp", "disp")):
    for a, b in ((2011, 2024), (2011, 2015), (2016, 2024)):
        s = T.loc[a:b, col]; t = kendalltau(s.index, s.values); ST["%s_%d_%d" % (nm, a, b)] = dict(tau=round(float(t.statistic), 3), p=float(t.pvalue))
fig, ax = plt.subplots(1, 2, figsize=(14, 5.2))
x = ax[0]; x.axvspan(2012.5, 2016.5, color="#fdd0a2", alpha=.5, lw=0); x.errorbar(T.index, T.pct, yerr=[T.pct - T.lo, T.hi - T.pct], color="#cb181d", marker="o", ms=5, lw=2, capsize=3); x.set_ylabel("Anaemia flags (% of examinees)"); x.set_xlabel("Year")
x = ax[1]; x.axvspan(2012.5, 2016.5, color="#fdd0a2", alpha=.5, lw=0); x.fill_between(T.index, T.disp_lo, T.disp_hi, color="#9ecae1", alpha=.7, lw=0); x.plot(T.index, T.disp, color="#08519c", marker="s", ms=5, lw=2); x.set_ylabel("District ratio, 90th/10th percentile"); x.set_xlabel("Year")
for k, x in zip("AB", ax): x.set_xticks(T.index); x.tick_params(axis="x", rotation=45); x.text(-.14, 1.04, k, transform=x.transAxes, fontsize=30, fontweight="bold", va="bottom")
fig.tight_layout(); fig.savefig(D + "figs/fig1_trend.png", dpi=300, bbox_inches="tight"); tif(fig, "figs/Figure1.tif", 600); plt.close(fig)
# Figure 2: SIR maps by period
g = gpd.read_file(D + "data/map/final.shp"); assert len(g) == 229; g["area"] = range(1, 230)
assert (g.region.str.normalize("NFC").values == A.sort_values("area").map_region.str.normalize("NFC").values).all(); g["geometry"] = g.geometry.simplify(200)
WN = [("A", 2011, 2015), ("B", 2016, 2019), ("C", 2020, 2024)]; out = []
for k, a, b in WN:
    s = P[P.year.between(a, b)].groupby("area")[["cases", "E_std"]].sum(); zz = (s.cases / s.E_std).rename("ratio").reset_index(); zz["panel"] = k; zz["window"] = "%d-%d" % (a, b); out.append(zz)
Z = pd.concat(out); Z.to_csv(D + "figs/fig2_data.csv", index=False)
plt.rcParams.update({"font.size": 17}); fig, ax = plt.subplots(1, 3, figsize=(13, 6.2)); lo, hi = np.floor(Z.ratio.min() * 20) / 20, np.ceil(Z.ratio.max() * 20) / 20; nm = TwoSlopeNorm(1, lo, hi)
for x, (k, a, b) in zip(ax, WN):
    g.merge(Z[Z.panel == k], on="area", validate="one_to_one").plot(column="ratio", cmap="RdYlBu_r", norm=nm, linewidth=.15, edgecolor="#555555", ax=x); x.set_axis_off()
    x.text(.02, .98, k, transform=x.transAxes, fontsize=40, fontweight="bold", va="top"); x.set_title("%d–%d" % (a, b), fontsize=20)
x = ax[0]; x.annotate("", xy=(.93, 1.02), xytext=(.93, .80), xycoords="axes fraction", arrowprops=dict(arrowstyle="-|>", mutation_scale=50, lw=5, color="black")); x.text(.93, .72, "N", transform=x.transAxes, ha="center", va="center", fontsize=50, fontweight="bold")
x0, y0 = g.total_bounds[0], g.total_bounds[1]; s0 = x0 + .58 * (g.total_bounds[2] - x0); x.plot([s0, s0 + 100000], [y0 + 5000] * 2, color="black", lw=3); x.text(s0 + 50000, y0 + 26000, "100 km", ha="center", fontsize=17)
cb = fig.colorbar(plt.cm.ScalarMappable(norm=nm, cmap="RdYlBu_r"), ax=ax, orientation="horizontal", fraction=.045, pad=.03, aspect=45); cb.set_label("Standardised flag ratio (observed/expected)")
fig.savefig(D + "figs/fig2_maps.png", dpi=300, bbox_inches="tight"); tif(fig, "figs/Figure2.tif", 600); plt.close(fig)
# Figure 3: A W1 vs W3 SIR, B main-model IRR (hypothesis and forced variables) and negative controls
plt.rcParams.update({"font.size": 14}); S = Z.pivot(index="area", columns="panel", values="ratio"); rho = spearmanr(S.A, S.C); ST["rho_W1_W3"] = dict(rho=round(float(rho.statistic), 3), p=float(rho.pvalue))
LB = dict(walking_rate="Walking", moderate_pa_rate="Moderate physical activity", public_sport_fac_per100k="Public sports facilities", village_sport_fac_per100k="Village sports facilities", obesity_rate="Obesity", smoking_rate="Current smoking", high_risk_drinking="High-risk drinking", university_graduate_share="University graduates", general_recipient_rate="General livelihood recipients", screening_uptake="Health screening uptake", urban_population_share="Urban population", physicians_per_1000="Physicians", sex_ratio="Sex ratio", fiscal_autonomy="Fiscal autonomy", pop80_share="Population aged 80 years or older", traffic_culture_index="Negative control: traffic culture index", hit_and_run_rate="Negative control: hit-and-run rate", fires_per_10000="Negative control: fires")
B = pd.read_csv(K + "summary/model_coefficients.csv"); M0 = B[B.id == "M00_main"]; NC = B[B.id.str.startswith("N7") & B.variable.isin(["z_" + v for v in ("traffic_culture_index", "hit_and_run_rate", "fires_per_10000")])]
F = pd.concat([M0, NC]); F["lab"] = F.variable.str[2:].map(LB); assert F.lab.notna().all() and len(F) == 18
fig, ax = plt.subplots(1, 2, figsize=(15, 7.2), gridspec_kw=dict(width_ratios=[1, 1.25]))
x = ax[0]; x.scatter(S.A, S.C, s=22, color="#2171b5", alpha=.75, edgecolor="none"); m = [min(S.A.min(), S.C.min()) * .95, max(S.A.max(), S.C.max()) * 1.05]; x.plot(m, m, color="#888888", lw=1, ls="--"); x.set_xscale("log"); x.set_yscale("log"); tk=[0.5,0.75,1,1.5,2,3]
for ax_ in (x.xaxis,x.yaxis): ax_.set_major_locator(matplotlib.ticker.FixedLocator(tk)); ax_.set_major_formatter(matplotlib.ticker.FixedFormatter([str(t) for t in tk])); ax_.set_minor_locator(matplotlib.ticker.NullLocator())
x.set_xlabel("Standardised flag ratio, 2011–2015"); x.set_ylabel("Standardised flag ratio, 2020–2024")
F = F.iloc[::-1]; yy = np.arange(len(F)); cr = F.credible == 1; e = F.irr; x = ax[1]
x.errorbar(e, yy, xerr=[e - F.irr_lo, F.irr_hi - e], fmt="none", ecolor="#555555", lw=1.4, capsize=2); x.scatter(e[cr], yy[cr.values], color="#cb181d", zorder=3, s=36, label="95% CrI excludes 1"); x.scatter(e[~cr], yy[~cr.values], color="white", edgecolor="#333333", zorder=3, s=36, label="95% CrI includes 1")
x.axvline(1, color="#666666", lw=1); x.set_yticks(yy); x.set_yticklabels(F.lab); x.set_xlabel("Rate ratio per 1 SD (95% credible interval)"); x.legend(frameon=False, loc="upper center", bbox_to_anchor=(.5, -.09), ncol=2, fontsize=12)
for k, x in zip("AB", ax): x.text(-.12 if k == "A" else -.02, 1.03, k, transform=x.transAxes, fontsize=30, fontweight="bold", va="bottom", ha="right" if k == "B" else "left")
fig.tight_layout(); fig.savefig(D + "figs/fig3_persist_forest.png", dpi=300, bbox_inches="tight"); tif(fig, "figs/Figure3.tif", 600); plt.close(fig)
json.dump(ST, open(D + "figs/fig_stats.json", "w"), indent=1); print(json.dumps(ST, indent=0)); print(T.round(3))
