# -----------------------------------------------------------------------------
# Polynomial conversion of Influx forward scatter to cell diameter and carbon
# quota. Writes inst/scatter/polynomial_coefficients.csv.
#
# Run from the repository root:  Rscript data-raw/make_scatter_calibration.R
#
# Calibration of the UW Influx ("Penny"; "Influx 2" in the flow cytometry
# intercalibration study, ScatterCalibration.R / 3.Harmonization.R):
#   forward scatter normalized to 1 um beads  s = (I / c)^b
#   I: Mie intensity (FiniteAngleCalc, AvgIpara) at 488 nm, numerical aperture
#   0.42, seawater refractive index 1.3371. c and b were fitted on beads and
#   cultures in the intercalibration study.
# Diameter: log10(d) = a0 + a1*x + a2*x^2 + a3*x^3, x = log10(s), fitted to the
# Mie curve for cells of refractive index 1.36 (upr), 1.38 (mid) and
# 1.41 (lwr). Diameters 0.2-10 um. The intercalibration study fitted
# 0.3-10 um for n = 1.38 only (Table 2). Extending to 0.2 um covers normalized
# scatter down to ~1e-4, like the former lookup table, and stays within
# about -3 to +9 % of the Table 2 polynomial over its range. Above 10 um the
# Influx Mie curve isn't monotonic.
# Carbon quota: Qc = 0.261 * V^0.860 (Menden-Deuer & Lessard 2000), V the
# volume of a sphere of diameter d. log10(Qc) is an exact affine transform of
# log10(d), so the Qc polynomial follows from the diameter polynomial.
#
# Leo (first-generation UW Influx) is not in the intercalibration study. Its
# polynomials are fitted to the Leo columns of the legacy Mie lookup table
# (inst/scatter/calibrated-mieINFLUX.csv, made by mie-theory/old_code/
# Mie-influx_V2.R: c and b fitted on Leo beads only, Mie curve smoothed with a
# spline). Same diameter range (0.2-10 um) where the table covers it. The
# table's Qc columns are exactly 0.261 * V^0.860 of its diameter columns, so
# the same affine transform gives the Leo Qc polynomials.
# -----------------------------------------------------------------------------
source("data-raw/mie_theory.R")

MIE <- list(wl = 488, na = 0.42, nm = 1.3371)
INFLUX <- list(Penny = c(c = 786.634759264333, b = 0.710948152))   # "Influx 2"
NP_CELLS <- c(lwr = 1.41, mid = 1.38, upr = 1.36)
D_RANGE <- c(0.2, 10)   # um
QC <- c(a = 0.261, b = 0.860)

d <- 10^seq(log10(D_RANGE[1]), log10(D_RANGE[2]), length.out = 2000)

rows <- list()
for (inst in names(INFLUX)) {
  for (index in names(NP_CELLS)) {
    I <- FiniteAngleCalc(NP_CELLS[[index]], MIE$nm, MIE$wl, MIE$na, d, fsc = TRUE)$AvgIpara
    s <- (I / INFLUX[[inst]][["c"]])^INFLUX[[inst]][["b"]]
    # n = 1.36 has tiny Mie wiggles between 4.5 and 10 um (< 0.001 log10 units)
    if (any(diff(log10(s)) < -1e-3)) stop("Mie scatter is not monotonic for ", inst, " ", index)
    fit <- lm(log10(d) ~ poly(log10(s), 3, raw = TRUE))
    a_d <- unname(coef(fit))
    x <- seq(log10(min(s)), log10(max(s)), length.out = 1000)
    if (any(a_d[2] + 2 * a_d[3] * x + 3 * a_d[4] * x^2 <= 0)) stop("polynomial not increasing for ", inst, " ", index)
    # log10(Qc) = log10(a) + b * (log10(pi / 6) + 3 * log10(d))
    a_q <- 3 * QC[["b"]] * a_d
    a_q[1] <- a_q[1] + log10(QC[["a"]]) + QC[["b"]] * log10(pi / 6)
    for (variable in c("diameter", "Qc")) {
      a <- if (variable == "diameter") a_d else a_q
      rows[[length(rows) + 1]] <- data.frame(
        instrument = inst, index = index, np = NP_CELLS[[index]],
        variable = variable, unit = ifelse(variable == "diameter", "um", "pgC/cell"),
        rmse_log10 = sqrt(mean(residuals(fit)^2)) * ifelse(variable == "diameter", 1, 3 * QC[["b"]]),
        scatter_min = min(s), scatter_max = max(s), degree = 3,
        a0 = a[1], a1 = a[2], a2 = a[3], a3 = a[4],
        wavelength_nm = MIE$wl, na = MIE$na, c = INFLUX[[inst]][["c"]], b = INFLUX[[inst]][["b"]],
        source = "Mie theory; c and b from the intercalibration study")
    }
  }
}

# ---- Leo, from the legacy Mie lookup table ----
lookup <- read.csv("inst/scatter/calibrated-mieINFLUX.csv")
for (index in names(NP_CELLS)) {
  s <- lookup$scatter
  d <- lookup[[paste0("diam_Leo_", index)]]
  q <- lookup[[paste0("Qc_Leo_", index)]]
  if (max(abs(log10(q / (QC[["a"]] * (pi / 6 * d^3)^QC[["b"]]))) > 1e-4)) stop("Leo lookup Qc is not 0.261 * V^0.860 of diameter")
  k <- d >= D_RANGE[1] & d <= D_RANGE[2]
  s <- s[k]; d <- d[k]
  if (any(diff(d[order(s)]) < 0)) stop("Leo lookup is not monotonic for ", index)
  fit <- lm(log10(d) ~ poly(log10(s), 3, raw = TRUE))
  a_d <- unname(coef(fit))
  x <- seq(log10(min(s)), log10(max(s)), length.out = 1000)
  if (any(a_d[2] + 2 * a_d[3] * x + 3 * a_d[4] * x^2 <= 0)) stop("polynomial not increasing for Leo ", index)
  a_q <- 3 * QC[["b"]] * a_d
  a_q[1] <- a_q[1] + log10(QC[["a"]]) + QC[["b"]] * log10(pi / 6)
  for (variable in c("diameter", "Qc")) {
    a <- if (variable == "diameter") a_d else a_q
    rows[[length(rows) + 1]] <- data.frame(
      instrument = "Leo", index = index, np = NP_CELLS[[index]],
      variable = variable, unit = ifelse(variable == "diameter", "um", "pgC/cell"),
      rmse_log10 = sqrt(mean(residuals(fit)^2)) * ifelse(variable == "diameter", 1, 3 * QC[["b"]]),
      scatter_min = min(s), scatter_max = max(s), degree = 3,
      a0 = a[1], a1 = a[2], a2 = a[3], a3 = a[4],
      wavelength_nm = MIE$wl, na = NA, c = NA, b = NA,
      source = "legacy Mie lookup table (calibrated-mieINFLUX.csv)")
  }
}
out <- do.call(rbind, rows)
write.csv(out, "inst/scatter/polynomial_coefficients.csv", row.names = FALSE)
print(out[, c("instrument", "index", "variable", "scatter_min", "scatter_max", "rmse_log10", "a0", "a1", "a2", "a3")])
