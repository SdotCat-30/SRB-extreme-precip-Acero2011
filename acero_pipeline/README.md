# Acero et al. (2011) pipeline — Salt River Basin extreme rainfall

Implements the non-stationary POT method of Acero, García & Gallego (2011, *J. Climate* 24, 1089–1105,
doi:10.1175/2010JCLI3627.1) on PRISM daily precipitation (`../PRCP_clipped_watershed.nc`). It produces
the figures and tables of manuscript Sections 2–3.

| File | Purpose |
|---|---|
| `acero_core.py` | threshold u_s(t)=m_s(t)+α_s (Sect. 2.1), Ferro–Segers declustering (2.2), Mann–Kendall/Sen (2.3) |
| `run_acero_analysis.py` | Figs 1–6, Tables 1–2, `results/results.json` (all numbers quoted in the text) |
| `sensitivity_acero.py` | Table 3: rain day (> 0, ≥ 1.0 mm) × reference percentile (95, 99) × coverage (5/10/20%) |

Run order: `python3 run_acero_analysis.py && python3 sensitivity_acero.py`

Departures from Acero et al. (Sect. 2.1): summer (JJA) is included, and a rain day is ≥ 1.0 mm (Acero used
> 0; tested in Table 3). The basin-event layer (≥ 10% of cells, Sect. 2.2) extends their station-based
method to the basin scale.
