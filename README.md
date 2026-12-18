# FCSplankton
A R package for analyzing phytoplankton population from discrete flow cytometry data. The script allows you to do gate population of interest, save gating parameters, and perform aggregate statistics. The FCSplankton repo includes also a data curation pipeline formatted to produce an excel spreadsheet that meets the standards for data submission into Simons Collaborative Marine Atlas Project (CMAP), an open source data portal of oceanographic datasets. 

Visit our ![Wikipage](https://github.com/fribalet/FCSplankton/wiki) to get started.

## Cell size and carbon quota

Forward scatter normalized to 1 µm beads is converted to equivalent spherical diameter and carbon quota with degree-3 polynomials fitted to Mie theory (`log10(y) = a0 + a1·x + a2·x² + a3·x³`, `x = log10(scatter)`):

```r
scatter_to_diameter(norm_scatter, instrument = "Penny", index = "mid")  # µm
scatter_to_qc(norm_scatter, instrument = "Penny", index = "mid")        # pgC cell-1
scatter_to_qc_by_pop(norm_scatter, pop, instrument = "Penny")           # index (REFRAC_INDEX) and carbon:volume (CARBON_VOLUME) per population
```

`PSD.R` uses a refractive index per population, `REFRAC_INDEX`: `upr` for Prochlorococcus and heterotrophic bacteria, `mid` for all other populations (Synechococcus, Crocosphaera, picoeukaryotes). This choice harmonizes Influx with SeaFlow, which uses `lwr` for cyanobacteria and `mid` for picoeukaryotes (popcycle). On SeaFlow-Influx field matchups (16 cruises), the median SeaFlow/Influx diameter ratio is then 0.96 for Prochlorococcus and 1.10 for Synechococcus and picoeukaryotes (median Influx diameters 0.58, 0.73 and 2.01 µm). It is not a measurement of the refractive index of each population: in the lab, Influx at `mid` reproduces culture diameters. SeaFlow does not measure heterotrophic bacteria; they follow Prochlorococcus (same size range, same samples).

Carbon quota follows the carbon-to-volume relationship of each population, `CARBON_VOLUME`: Menden-Deuer & Lessard (2000), `Qc = 0.261 × V^0.860` pgC, for phytoplankton, and Norland (1993), `Qc = 120 × V^0.72` fgC, for heterotrophic bacteria. On 1454 archived field samples (Gradients 2016–2023), bacteria then have a median diameter of 0.41 µm and a median carbon quota of 10.9 fgC per cell (0.33 µm and 8.5 fgC with `mid` and Menden-Deuer & Lessard). `diameter_to_qc()` and `qc_to_diameter()` convert between the two for each population.

To use one index for all populations, set `refracindex <- "mid"` in `PSD.R`; to use Menden-Deuer & Lessard for all populations, set `carbonvolume <- CARBON_VOLUME["default"]`. For the bacteria correction, Prochlorococcus is also binned with the index and carbon-to-volume relationship of bacteria before it is subtracted from the stained bacteria gate.

The coefficients are in `inst/scatter/polynomial_coefficients.csv` (`read_scatter_calib()`). `index` is the refractive index of cells: `mid` = 1.38, `lwr` = 1.41, `upr` = 1.36. The Influx calibration (488 nm, numerical aperture 0.42, `c` and `b` fitted on beads and cultures in the flow cytometry intercalibration study, "Influx 2") is fitted on Mie diameters of 0.2–10 µm. Scatter outside the valid range (`scatter_min`, `scatter_max`) is extrapolated (all polynomials increase monotonically over any scatter), with a warning giving the number of particles whose diameter or Qc is not validated. Carbon quota follows Menden-Deuer & Lessard (2000): `Qc = 0.261 × V^0.860`. `instrument = "Leo"` (first-generation UW Influx) is fitted to the Leo columns of the former Mie lookup table `inst/scatter/calibrated-mieINFLUX.csv` (beads-only `c` and `b`; within ±4 % of the table, column `source`). To regenerate the table, run `Rscript data-raw/make_scatter_calibration.R`. The former lookup table is kept for reference and as the source of the Leo rows.
