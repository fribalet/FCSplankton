context("Scatter to diameter and carbon quota conversion")

test_that("Calibration table has all indices and variables for Penny and Leo", {
  calib <- read_scatter_calib()
  for (inst in c("Penny", "Leo")) {
    for (index in c("lwr", "mid", "upr")) {
      for (variable in c("diameter", "Qc")) {
        expect_equal(sum(calib$instrument == inst & calib$index == index & calib$variable == variable), 1)
      }
    }
  }
})

test_that("Leo polynomial reproduces the legacy Mie lookup table", {
  lookup <- read.csv(system.file("scatter", "calibrated-mieINFLUX.csv", package = "FCSplankton"))
  for (index in c("lwr", "mid", "upr")) {
    d <- lookup[[paste0("diam_Leo_", index)]]
    k <- d >= 0.2 & d <= 10
    r <- scatter_to_diameter(lookup$scatter[k], "Leo", index) / d[k]
    expect_true(all(r > 0.90 & r < 1.10))
    expect_lt(abs(median(log10(r))), 0.01)
    q <- lookup[[paste0("Qc_Leo_", index)]][k]
    expect_equal(median(scatter_to_qc(lookup$scatter[k], "Leo", index) / q), 1, tolerance = 0.03)
  }
})

test_that("n = 1.38 polynomial agrees with the published Influx 2 polynomial (Table 2)", {
  # log10(ESD) = 0.386 + 0.496 x + 0.145 x^2 + 0.0251 x^3, valid for 0.0006 <= s <= 8.85
  s <- 10^seq(log10(0.0006), log10(8.85), length.out = 200)
  x <- log10(s)
  table2 <- 10^(0.386 + 0.496 * x + 0.145 * x^2 + 0.0251 * x^3)
  r <- scatter_to_diameter(s) / table2
  expect_true(all(r > 0.96 & r < 1.10))
})

test_that("Reference values", {
  s <- c(0.001, 0.01, 0.1, 1, 5)
  expect_equal(round(scatter_to_diameter(s), 3), c(0.353, 0.577, 1.010, 2.470, 6.450), tolerance = 0.002)
})

test_that("Indices are ordered and the conversion is monotonic", {
  s <- 10^seq(-5, log10(50), length.out = 2000)
  lwr <- suppressWarnings(scatter_to_diameter(s, index = "lwr"))
  mid <- suppressWarnings(scatter_to_diameter(s, index = "mid"))
  upr <- suppressWarnings(scatter_to_diameter(s, index = "upr"))
  # ordered within the calibrated range of all three indices
  calib <- read_scatter_calib()
  calib <- calib[calib$instrument == "Penny" & calib$variable == "diameter", ]
  inside <- s >= max(calib$scatter_min) & s <= min(calib$scatter_max)
  expect_true(all(lwr[inside] < mid[inside] & mid[inside] < upr[inside]))
  for (d in list(lwr, mid, upr)) expect_true(all(diff(d) > 0))
})

test_that("Qc follows from diameter (0.261 * V^0.860)", {
  s <- 10^seq(-4, 1, length.out = 100)
  for (inst in c("Penny", "Leo")) {
    for (index in c("lwr", "mid", "upr")) {
      d <- suppressWarnings(scatter_to_diameter(s, inst, index))
      expect_equal(suppressWarnings(scatter_to_qc(s, inst, index)), 0.261 * (pi / 6 * d^3)^0.860, tolerance = 1e-8)
    }
  }
})

test_that("Scatter outside the calibrated range is extrapolated with a warning", {
  calib <- read_scatter_calib()
  for (i in seq_len(nrow(calib))) {
    r <- calib[i, ]
    s <- 10^seq(-8, 4, length.out = 500)
    y <- suppressWarnings(scatter_poly(s, r$instrument, r$index, r$variable, calib))
    expect_true(all(is.finite(y) & y > 0))
    expect_true(all(diff(y) > 0))
  }
  row <- calib[calib$instrument == "Penny" & calib$index == "mid" & calib$variable == "diameter", ]
  expect_silent(scatter_to_diameter(c(row$scatter_min, 1, row$scatter_max)))
  expect_warning(d <- scatter_to_diameter(c(row$scatter_min / 10, 1, row$scatter_max * 10, row$scatter_max * 20)),
                 "3 of 4 particles \\(1 below, 2 above\\)")
  expect_true(d[1] < scatter_to_diameter(row$scatter_min))
  expect_true(d[3] > 10 & d[4] > d[3])
  expect_warning(z <- scatter_to_diameter(c(0, -1, 1)), "2 particles have non-positive scatter")
  expect_true(all(is.na(z[1:2])) && !is.na(z[3]))
  expect_true(is.na(scatter_to_diameter(NA)))
  expect_error(scatter_to_diameter(1, instrument = "Influx 3"))
})

test_that("Default refractive index: upr for Prochlorococcus and bacteria, mid for other populations", {
  expect_equal(REFRAC_INDEX[["prochloro"]], "upr")
  expect_equal(REFRAC_INDEX[["bacteria"]], "upr")
  expect_true(all(REFRAC_INDEX[!names(REFRAC_INDEX) %in% c("prochloro", "bacteria")] == "mid"))
  expect_equal(unname(refrac_index_for_pops(pops = c("prochloro", "synecho", "picoeuk", "bacteria"))), c("upr", "mid", "mid", "upr"))
  expect_equal(unname(refrac_index_for_pops("lwr", c("prochloro", "picoeuk"))), c("lwr", "lwr"))
  expect_error(refrac_index_for_pops(pops = "diatom"), "no refractive index")
  expect_error(refrac_index_for_pops(c(prochloro = "high"), "prochloro"), "must be lwr, mid or upr")
  expect_error(refrac_index_for_pops(c("mid", "upr"), "prochloro"), "named by population")
})

test_that("Carbon-to-volume: Norland 1993 for bacteria, Menden-Deuer and Lessard otherwise", {
  expect_equal(carbon_volume_for_pops("bacteria")[[1]], c(a = 0.120, b = 0.72))
  expect_equal(carbon_volume_for_pops("synecho")[[1]], c(a = 0.261, b = 0.860))
  d <- c(0.3, 0.5, 2)
  V <- pi / 6 * d^3
  expect_equal(diameter_to_qc(d, "bacteria"), 0.120 * V^0.72)
  expect_equal(diameter_to_qc(d, c("picoeuk", "prochloro", "bacteria")), c(0.261 * V[1:2]^0.860, 0.120 * V[3]^0.72))
  # 1 um3 bacterium = 120 fgC (Norland 1993)
  expect_equal(diameter_to_qc((6 / pi)^(1 / 3), "bacteria"), 0.120)
  for (p in c("bacteria", "prochloro")) expect_equal(qc_to_diameter(diameter_to_qc(d, p), p), d)
  expect_equal(diameter_to_qc(d, "bacteria", carbonvolume = CARBON_VOLUME["default"]), 0.261 * V^0.860)
  expect_error(diameter_to_qc(d, c("bacteria", "picoeuk")), "length 1 or the same length")
  expect_error(carbon_volume_for_pops("bacteria", list(bacteria = c(a = 1, b = 1))), "default")
})

test_that("Conversion by population uses the index and carbon-to-volume of each population", {
  s <- c(0.004, 0.03, 0.6, 0.001, NA)
  pop <- c("prochloro", "synecho", "picoeuk", "bacteria", "prochloro")
  d <- scatter_to_diameter_by_pop(s, pop)
  expect_equal(d[1], scatter_to_diameter(0.004, index = "upr"))
  expect_equal(d[2:3], scatter_to_diameter(s[2:3], index = "mid"))
  expect_equal(d[4], scatter_to_diameter(0.001, index = "upr"))
  expect_true(is.na(d[5]))
  q <- scatter_to_qc_by_pop(s, pop)
  expect_equal(q[1], scatter_to_qc(s[1], index = "upr"), tolerance = 1e-8)
  expect_equal(q[2:3], scatter_to_qc(s[2:3], index = "mid"), tolerance = 1e-8)
  expect_equal(q[4], 0.120 * (pi / 6 * d[4]^3)^0.72)
  expect_true(is.na(q[5]))
  expect_equal(scatter_to_qc_by_pop(s[1:3], pop[1:3], refracindex = "mid"), scatter_to_qc(s[1:3], index = "mid"), tolerance = 1e-8)
  expect_equal(scatter_to_qc_by_pop(s, pop, instrument = "Leo")[1], scatter_to_qc(0.004, "Leo", "upr"), tolerance = 1e-8)
  expect_warning(scatter_to_diameter_by_pop(c(1e-6, 1), c("prochloro", "synecho")), "^prochloro: 1 of 1 particles")
  expect_error(scatter_to_qc_by_pop(1, c("prochloro", "synecho")), "same length")
})
