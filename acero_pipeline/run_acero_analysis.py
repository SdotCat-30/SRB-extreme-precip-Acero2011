#!/usr/bin/env python3
"""Salt River Basin extreme-rainfall analysis with the Acero et al. (2011) non-stationary POT
method. Produces the figures, tables and quoted numbers of manuscript Sections 2-3:
  results/results.json        every number quoted in the text
  results/Table1_frequency.csv, Table2_magnitude.csv
  results/Fig1-Fig6_*.png     Figs 1-6 (Table 3 comes from sensitivity_acero.py)
Run:  python3 run_acero_analysis.py        (~1 min)
"""
import json, os, warnings
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from acero_core import *

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results"); os.makedirs(OUT, exist_ok=True)

WET = 1.0          # rain-day definition (mm); Acero et al. used DR > 0 -> tested in sensitivity
REF_PCT = 95.0     # reference percentile that fixes the number of exceedances (Acero et al.)
COVERAGE = 0.10    # basin-event criterion: >= 10% of cells exceed their local threshold
R = {}             # all reported numbers

D = load(); V = D["V"]; NCELL = D["ncell"]; years = D["years"]; NY = len(years)
year, sidx, sy = D["year"], D["sidx"], D["sy"]
print(f"grid cells={NCELL}, days={len(year)}, {years[0]}-{years[-1]}")

# ============================================================ threshold (Sect. 2.1)
A = acero_threshold(D, wet=WET, ref_pct=REF_PCT)


# ===================================== declustering & basin events (Sect. 2.2, 2.3)
def basin_analysis(u):
    E = (V > u)                                        # (time, cell) exceedances
    X = np.where(E, V - u, np.nan)                     # excess above threshold
    frac = E.sum(1) / NCELL
    evd = np.where(frac >= COVERAGE)[0]                # basin event days
    theta, r, clusters, pk = ferro_segers_decluster(evd, frac[evd])
    peak = evd[pk]                                     # day with the largest exceedance area
    with np.errstate(invalid="ignore"):
        day_mean_excess = np.nanmean(X, axis=1)        # mean excess over exceeding cells
    ev_year, ev_sy, ev_s = year[peak], sy[peak], sidx[peak]
    ann = np.array([(ev_year == y).sum() for y in years])
    seas = {S: np.array([((ev_sy == y) & (ev_s == k)).sum() for y in years]) for k, S in enumerate(SEASONS)}
    # event magnitude: mean excess over exceeding cells on each event's peak day
    mag = day_mean_excess[peak]
    mag_ann = np.array([np.nanmean(mag[ev_year == y]) if (ev_year == y).any() else np.nan for y in years])
    mag_seas = {S: np.array([np.nanmean(mag[(ev_sy == y) & (ev_s == k)]) if ((ev_sy == y) & (ev_s == k)).any()
                             else np.nan for y in years]) for k, S in enumerate(SEASONS)}
    return dict(E=E, X=X, frac=frac, evd=evd, theta=theta, run=int(r), peak=peak, ann=ann, seas=seas,
                mag=mag, mag_ann=mag_ann, mag_seas=mag_seas)


ba = basin_analysis(A["u"])


def trend_row(x):
    m = mk_test(x, years)
    return dict(mean=float(np.nanmean(x)), z=m["z"], p=m["p"], sen_dec=m["slope"] * 10,
                lo_dec=m["lo"] * 10, hi_dec=m["hi"] * 10, n=m["n"])


R["setup"] = dict(ncell=NCELL, years=[int(years[0]), int(years[-1])], wet=WET, ref_pct=REF_PCT,
                  coverage=COVERAGE)
R["threshold_params"] = dict(
    alpha_pct_min=float(A["alpha_pct"].min()), alpha_pct_max=float(A["alpha_pct"].max()),
    **{f"{S}_alpha_mm_median": float(np.median(A["alpha"][k])) for k, S in enumerate(SEASONS)},
    nexc_equal_n95=bool(np.all(A["nexc"] == A["n95"])))

# Table 1: event frequency
R["frequency"] = {"Annual": trend_row(ba["ann"]), **{S: trend_row(ba["seas"][S]) for S in SEASONS}}
R["frequency"].update(n_event_days=int(len(ba["evd"])), n_events=int(len(ba["peak"])),
                      theta=float(ba["theta"]), run_length=ba["run"])
fa = R["frequency"]["Annual"]
print(f"events {R['frequency']['n_events']}, theta {ba['theta']:.3f}, run {ba['run']} d; "
      f"annual mean {fa['mean']:.2f}/yr  Sen {fa['sen_dec']:+.2f}/dec  p={fa['p']:.4f}")

# Table 2: event magnitude (mean excess per event)
R["magnitude"] = {"Annual": trend_row(ba["mag_ann"]), **{S: trend_row(ba["mag_seas"][S]) for S in SEASONS}}

# ============================================= Sect. 3.1: background climatology
basin_daily = V.mean(1)
annual_total = np.array([basin_daily[year == y].sum() for y in years])
m = mk_test(annual_total, years)
R["annual_precip"] = dict(mean=float(annual_total.mean()), min=float(annual_total.min()),
                          min_year=int(years[annual_total.argmin()]), max=float(annual_total.max()),
                          max_year=int(years[annual_total.argmax()]), z=m["z"], p=m["p"],
                          sen=m["slope"], lo=m["lo"], hi=m["hi"])

# trend b of m_s(t) per cell and season (Fig. 2)
p_b = np.array([[mk_test(A["mbar"][k, :, c], years)["p"] for c in range(NCELL)] for k in range(4)])
R["ms_trend"] = {S: dict(b_median_dec=float(np.median(A["b"][k]) * 10),
                         b_min_dec=float(A["b"][k].min() * 10), b_max_dec=float(A["b"][k].max() * 10),
                         b_pos=int((A["b"][k] > 0).sum()),
                         b_sig5_pos=int(((p_b[k] < .05) & (A["b"][k] > 0)).sum()),
                         b_sig5_neg=int(((p_b[k] < .05) & (A["b"][k] < 0)).sum()))
                 for k, S in enumerate(SEASONS)}

# mean threshold and mean excess maps (Figs. 3-4)
thrA = np.nanmean(A["u"], axis=0)
mexA = np.nanmean(ba["X"], axis=0)
R["threshold_maps"] = dict(threshold_min=float(thrA.min()), threshold_max=float(thrA.max()),
                           threshold_basin=float(thrA.mean()), meanexcess_min=float(mexA.min()),
                           meanexcess_max=float(mexA.max()), meanexcess_basin=float(mexA.mean()))
seas_mex = {}
for k, S in enumerate(SEASONS):
    seas_mex[S] = np.nanmean(ba["X"][sidx == k], axis=0)
    R["threshold_maps"][f"{S}_meanexcess_basin"] = float(seas_mex[S].mean())
    R["threshold_maps"][f"{S}_meanexcess_max"] = float(seas_mex[S].max())

# ===================================== Sect. 3.3: per-cell exceedance-frequency trends
cnt = np.array([ba["E"][year == y].sum(0) for y in years])        # (year, cell)
cell_slope = np.full(NCELL, np.nan); cell_p = np.full(NCELL, np.nan)
for c in range(NCELL):
    mm = mk_test(cnt[:, c], years); cell_slope[c] = mm["slope"] * 10; cell_p[c] = mm["p"]
cell_sig = cell_p < 0.05
R["cell_trend"] = dict(n_sig=int(cell_sig.sum()), n_sig_pos=int((cell_sig & (cell_slope > 0)).sum()),
                       n_sig_neg=int((cell_sig & (cell_slope < 0)).sum()),
                       median_slope=float(np.nanmedian(cell_slope)),
                       p90_slope=float(np.nanpercentile(cell_slope, 90)),
                       p10_slope=float(np.nanpercentile(cell_slope, 10)),
                       max_slope=float(np.nanmax(cell_slope)))

# ================================================================== tables (CSV)
rows = []
for s in ["Annual"] + SEASONS:
    r = R["frequency"][s]
    rows.append(dict(Scale=s, Mean_events_yr=round(r["mean"], 2), Z=round(r["z"], 3),
                     Sen_per_decade=round(r["sen_dec"], 3), p=r["p"], Significant=r["p"] < 0.05))
pd.DataFrame(rows).to_csv(f"{OUT}/Table1_frequency.csv", index=False)
rows = []
for s in ["Annual"] + SEASONS:
    a = R["magnitude"][s]
    rows.append(dict(Scale=s, Mean_excess_mm=round(a["mean"], 2), Trend_mm_dec=round(a["sen_dec"], 2),
                     p=round(a["p"], 4), Significant=a["p"] < 0.05))
pd.DataFrame(rows).to_csv(f"{OUT}/Table2_magnitude.csv", index=False)

# ======================================================================= figures
lat, lon, cm = D["lat"], D["lon"], D["cellmask"]
try:
    import geopandas as gpd
    WS = gpd.read_file(WATERSHED).to_crs("epsg:4269")
except Exception:
    WS = None
plt.rcParams.update({"font.size": 10, "axes.titleweight": "bold"})
lab = {"DJF": "(a) Winter (DJF)", "MAM": "(b) Spring (MAM)", "JJA": "(c) Summer (JJA)", "SON": "(d) Fall (SON)"}


def basemap(ax, field, cmap, label=None, vmin=None, vmax=None, norm_=None, stip=None, fig=None, cbar=True):
    g = to_grid(field, cm)
    im = ax.pcolormesh(lon, lat, np.ma.masked_invalid(g), cmap=cmap, shading="auto",
                       vmin=None if norm_ else vmin, vmax=None if norm_ else vmax, norm=norm_)
    if WS is not None: WS.boundary.plot(ax=ax, color="k", lw=0.8)
    if stip is not None:
        gs = to_grid(stip.astype(float), cm); la2, lo2 = np.where(gs == 1)
        ax.scatter(lon[lo2], lat[la2], s=9, c="k", marker="o", lw=0, alpha=0.7)
    ax.set_xlabel("Longitude"); ax.set_ylabel("Latitude"); ax.set_aspect(1 / np.cos(np.deg2rad(37.9)))
    ax.annotate("N", xy=(0.93, 0.93), xytext=(0.93, 0.80), xycoords="axes fraction", ha="center",
                fontweight="bold", arrowprops=dict(arrowstyle="-|>", color="k", lw=1.3))
    if cbar and fig is not None: fig.colorbar(im, ax=ax, label=label, fraction=0.046, pad=0.03, extend="neither" if norm_ is None else "both")
    return im


# Fig 1: annual basin-average precipitation
ap = R["annual_precip"]
fig, ax = plt.subplots(figsize=(10.5, 4.5))
ax.plot(years, annual_total, "-o", color="#3b6ea5", ms=4, label="Annual basin-average total")
ax.axhline(ap["mean"], ls="--", color="#b2182b", label=f"1981–2024 mean ({ap['mean']:.0f} mm)")
xi = years - years.mean(); ic = np.median(annual_total - ap["sen"] * xi)
ax.plot(years, ic + ap["sen"] * xi, color="#e08214", lw=2.5, label=f"Sen's slope (+{ap['sen']:.2f} mm yr$^{{-1}}$)")
ax.set_xlabel("Year"); ax.set_ylabel("Annual precipitation (mm)"); ax.legend(loc="upper left", frameon=False)
ax.text(0.99, 0.03, f"Mann–Kendall Z = {ap['z']:.2f}, p = {ap['p']:.4f}", transform=ax.transAxes, ha="right")
fig.tight_layout(); fig.savefig(f"{OUT}/Fig1_annual_precip.png", dpi=200); plt.close(fig)

# Fig 2: trend b of m_s(t) per season
lim = np.max(np.abs(A["b"]))
fig, axs = plt.subplots(2, 2, figsize=(11, 9.5))
for k, (a_, S) in enumerate(zip(axs.flat, SEASONS)):
    im = basemap(a_, A["b"][k] * 10, "BrBG", norm_=TwoSlopeNorm(0, -lim * 10, lim * 10),
                 stip=p_b[k] < 0.05, cbar=False); a_.set_title(lab[S])
fig.subplots_adjust(right=0.87, hspace=0.25, wspace=0.25)
fig.colorbar(im, cax=fig.add_axes([0.9, 0.15, 0.02, 0.7]), label="Trend in $m_s(t)$, slope $b$ (mm decade$^{-1}$)")
fig.savefig(f"{OUT}/Fig2_ms_trend_b.png", dpi=200); plt.close(fig)

# Fig 3: mean Acero threshold & mean excess
fig, ax = plt.subplots(1, 2, figsize=(12.5, 5))
basemap(ax[0], thrA, "Purples", "Threshold (mm day$^{-1}$)", fig=fig)
ax[0].set_title("(a) Mean Acero et al. (2011) threshold $u_s(t)$")
basemap(ax[1], mexA, "Blues", "Mean excess (mm)", fig=fig)
ax[1].set_title("(b) Mean excess above threshold")
fig.tight_layout(); fig.savefig(f"{OUT}/Fig3_threshold_meanexcess.png", dpi=200); plt.close(fig)

# Fig 4: seasonal mean excess
vmin = min(seas_mex[S].min() for S in SEASONS); vmax = max(seas_mex[S].max() for S in SEASONS)
fig, axs = plt.subplots(2, 2, figsize=(11, 9.5))
for a_, S in zip(axs.flat, SEASONS):
    im = basemap(a_, seas_mex[S], "Blues", vmin=vmin, vmax=vmax, cbar=False); a_.set_title(lab[S])
fig.subplots_adjust(right=0.87, hspace=0.25, wspace=0.25)
fig.colorbar(im, cax=fig.add_axes([0.9, 0.15, 0.02, 0.7]), label="Mean excess (mm)")
fig.savefig(f"{OUT}/Fig4_seasonal_meanexcess.png", dpi=200); plt.close(fig)

# Fig 5: annual event frequency
fig, ax = plt.subplots(figsize=(10.5, 4.5))
ax.bar(years, ba["ann"], color="#6baed6", edgecolor="k", lw=0.5, label="Independent basin events")
ax.axhline(fa["mean"], ls="--", color="#b2182b", label=f"Mean ({fa['mean']:.1f} events yr$^{{-1}}$)")
ic = np.median(ba["ann"] - fa["sen_dec"] / 10 * xi)
ax.plot(years, ic + fa["sen_dec"] / 10 * xi, color="#e08214", lw=2.5,
        label=f"Sen's slope ({fa['sen_dec']:+.2f} events decade$^{{-1}}$)")
ax.set_xlabel("Year"); ax.set_ylabel("Independent events"); ax.legend(loc="upper left", frameon=False)
ax.text(0.99, 0.93, f"Mann–Kendall Z = {fa['z']:.2f}, p = {fa['p']:.4f}", transform=ax.transAxes, ha="right")
fig.tight_layout(); fig.savefig(f"{OUT}/Fig5_annual_frequency.png", dpi=200); plt.close(fig)

# Fig 6: per-cell exceedance trend
lim = np.nanmax(np.abs(cell_slope))
fig, ax = plt.subplots(figsize=(7, 5.5))
if np.nanmin(cell_slope) >= 0:    # no decreasing cells: one-sided ramp, no empty blue half
    basemap(ax, cell_slope, "Reds", "Increase in exceedances (days decade$^{-1}$)",
            vmin=0, vmax=lim, stip=cell_sig, fig=fig)
else:
    basemap(ax, cell_slope, "RdBu_r", "Trend (exceedance days decade$^{-1}$)",
            norm_=TwoSlopeNorm(0, -lim, lim), stip=cell_sig, fig=fig)
ax.set_title("Per-cell trend in annual exceedances of $u_s(t)$")
fig.tight_layout(); fig.savefig(f"{OUT}/Fig6_cell_exceedance_trend.png", dpi=200); plt.close(fig)


# ====================================================================== save json
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)): return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o
json.dump(clean(R), open(f"{OUT}/results.json", "w"), indent=1)
print("done ->", OUT)
