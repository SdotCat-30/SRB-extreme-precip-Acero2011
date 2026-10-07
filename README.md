# Extreme precipitation trends in the Salt River Basin (Acero et al., 2011 method)

Code and results for the Data and Methods (Section 2) and Results and Discussion (Section 3) of the
manuscript on extreme rainfall in the Salt River Basin (SRB), Kentucky. The analysis uses PRISM 4-km
daily precipitation for 1981–2024 (426 grid cells) and the non-stationary peaks-over-threshold (POT)
method of

> Acero, F. J., J. A. García, and M. C. Gallego, 2011: Peaks-over-threshold study of trends in extreme
> rainfall over the Iberian Peninsula. *J. Climate*, **24**, 1089–1105,
> [doi:10.1175/2010JCLI3627.1](https://doi.org/10.1175/2010JCLI3627.1)

## Data and Methods (Section 2)

**2.1 Non-stationary threshold.** Each grid cell and season *s* gets a time-varying threshold
u<sub>s</sub>(t) = m<sub>s</sub>(t) + α<sub>s</sub>, where m<sub>s</sub>(t) = a + bt is the regression
of seasonal mean rainfall per rain day on year. α<sub>s</sub> is chosen so that the number of exceedances
equals the number above the 95th percentile of rain-day precipitation. This differs from Acero et al. in
two ways: summer (JJA) is retained, and a rain day is DR ≥ 1.0 mm rather than DR > 0.

**2.2 Declustering.** Exceedances are declustered with the Ferro & Segers (2003) intervals estimator.
A basin event day is one on which at least 10% of grid cells exceed their local u<sub>s</sub>(t), and
each cluster is represented by the day with the largest exceedance area.

**2.3 Metrics and trend tests.** Annual and seasonal event counts measure frequency, and the mean excess
DR(t) − u<sub>s</sub>(t) on each event's peak day measures magnitude. Trends use the Mann–Kendall test and
Sen slope with 95% confidence intervals, plus per-cell trends in exceedance days and a sensitivity analysis.

## Results and Discussion (Section 3)

| Section | Output | File |
|---|---|---|
| 3.1 Background climatology | Fig. 1: annual basin-average precipitation | [`Fig1_annual_precip.png`](acero_pipeline/results/Fig1_annual_precip.png) |
| | Fig. 2: trend in seasonal mean rainfall per rain day (slope *b* of m<sub>s</sub>(t)) | [`Fig2_ms_trend_b.png`](acero_pipeline/results/Fig2_ms_trend_b.png) |
| | Fig. 3: mean threshold u<sub>s</sub>(t) and mean excess | [`Fig3_threshold_meanexcess.png`](acero_pipeline/results/Fig3_threshold_meanexcess.png) |
| | Fig. 4: seasonal mean excess | [`Fig4_seasonal_meanexcess.png`](acero_pipeline/results/Fig4_seasonal_meanexcess.png) |
| 3.2 Frequency and magnitude trends | Fig. 5: annual independent extreme events | [`Fig5_annual_frequency.png`](acero_pipeline/results/Fig5_annual_frequency.png) |
| | Table 1: event frequency | [`Table1_frequency.csv`](acero_pipeline/results/Table1_frequency.csv) |
| | Table 2: event magnitude (mean excess) | [`Table2_magnitude.csv`](acero_pipeline/results/Table2_magnitude.csv) |
| 3.3 Spatial structure | Fig. 6: per-cell trend in exceedance days | [`Fig6_cell_exceedance_trend.png`](acero_pipeline/results/Fig6_cell_exceedance_trend.png) |
| 3.4 Sensitivity | Table 3: rain day × reference percentile × coverage | [`Table3_sensitivity.csv`](acero_pipeline/results/Table3_sensitivity.csv) |

Every other number quoted in the text, such as the α<sub>s</sub> range, θ, the run length and the
map ranges, is in [`results.json`](acero_pipeline/results/results.json).

### Key results, 1981–2024

**Table 1: Frequency of independent extreme events**

| Scale | Events/yr | Sen trend (events/decade) | MK p |
|---|---|---|---|
| Annual | 9.70 | +1.20 | 0.006 |
| DJF | 2.07 | 0.00 | 0.19 |
| MAM | 2.55 | +0.26 | 0.10 |
| JJA | 3.16 | +0.52 | 0.007 |
| SON | 1.93 | 0.00 | 0.31 |

**Table 2: Magnitude (mean excess per event)**

| Scale | Mean excess (mm) | Trend (mm/decade) | MK p |
|---|---|---|---|
| Annual | 11.5 | +1.11 | 0.002 |
| DJF | 10.4 | +1.13 | 0.019 |
| MAM | 9.4 | +0.83 | 0.16 |
| JJA | 11.7 | +1.17 | 0.007 |
| SON | 14.6 | +2.39 | 0.010 |

- **Annual precipitation** averages 1263 mm and increases by +7.70 mm yr⁻¹ (Z = 3.29, p = 0.001).
- **Event frequency** increases significantly only at the annual scale and in summer (JJA).
- **Event magnitude** increases significantly in every season except spring (MAM).
- **Grid cells:** 150 of 426 (35%) show a significant increase in exceedance days, and none decrease.
- **Sensitivity:** the annual frequency trend is positive and significant in 11 of 12 configurations.
  The exception is the strictest one (≥ 1.0 mm, 95th percentile, 20% coverage; p = 0.059).

| | |
|---|---|
| ![Fig. 5](acero_pipeline/results/Fig5_annual_frequency.png) | ![Fig. 6](acero_pipeline/results/Fig6_cell_exceedance_trend.png) |

## Repository layout

```
acero_pipeline/
  acero_core.py            threshold (2.1), Ferro-Segers declustering (2.2), Mann-Kendall/Sen (2.3)
  run_acero_analysis.py    Figs 1-6, Tables 1-2, results.json
  sensitivity_acero.py     Table 3
  results/                 figures (PNG), tables (CSV), results.json
```

## Reproducing

The input data are **not** included in this repository. You need:

| File | Contents |
|---|---|
| `PRCP_clipped_watershed.nc` | PRISM daily precipitation clipped to the SRB, variable `data` (time, lat, lon) |
| `watershed.gpkg` | SRB boundary, used only to outline the maps |

Put both files in the repository root, or point to them with environment variables:

```bash
export SRB_PRCP_NC=/path/to/PRCP_clipped_watershed.nc
export SRB_WATERSHED=/path/to/watershed.gpkg
```

Then run:

```bash
pip install -r requirements.txt
cd acero_pipeline
python3 run_acero_analysis.py && python3 sensitivity_acero.py
```

Both scripts together take about 10 seconds.
