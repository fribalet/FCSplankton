# Figure data-raw/influx_calibration_check.png: Influx (Penny) scatter-to-diameter
# polynomials against the published Mie curve, Influx 2 cultures, Table 2 of the
# intercalibration study and the former Mie lookup table.
# Run from the package root after installing the package:
#   Rscript data-raw/plot_influx_calibration_check.R
# Needs the intercalibration study data (path P below).

suppressMessages({
  library(FCSplankton); library(dplyr); library(ggplot2)
})
P <- "~/Documents/Projects/Instrument_Intercalibration/"

pub <- c(0.386, 0.496, 0.145, 0.0251) # Table 2, Influx 2, n = 1.38
pv <- function(a, s) 10^(a[1] + a[2] * log10(s) + a[3] * log10(s)^2 + a[4] * log10(s)^3)

mie <- read.csv(paste0(P, "mie_calibration.csv")) |>
  filter(Instrument == "Influx 2", channel == "fsc", particle_type == "Cultures")
ag <- read.csv(paste0(P, "data/aggregate_all.csv")) |>
  filter(Instrument == "Influx 2", channel == "fsc", Experiment == "Cultures",
         pop != "beads", diameter > 0.2, geom > 0) |>
  group_by(Description, pop) |>
  summarise(diameter = mean(diameter), geom = mean(geom), .groups = "drop")
old <- read.csv("inst/scatter/calibrated-mieINFLUX.csv")

# curves over the full scatter range, extrapolated outside the calibrated range
sg <- 10^seq(-5, log10(50), length.out = 500)
s2 <- 10^seq(log10(6.07e-4), log10(8.85), length.out = 400) # Table 2 range
sd <- function(s, index) suppressWarnings(scatter_to_diameter(s, index = index))
lev <- c("new polynomial, n = 1.38", "new polynomial, n = 1.41", "new polynomial, n = 1.36",
         "Table 2 (Influx 2), n = 1.38", "former Mie lookup table Penny, n = 1.41")
cur <- bind_rows(
  tibble(s = sg, d = sd(sg, "mid"), what = lev[1]),
  tibble(s = sg, d = sd(sg, "lwr"), what = lev[2]),
  tibble(s = sg, d = sd(sg, "upr"), what = lev[3]),
  tibble(s = s2, d = pv(pub, s2), what = lev[4]),
  tibble(s = old$scatter, d = old$diam_Penny_lwr, what = lev[5])) |>
  mutate(what = factor(what, levels = lev))

g <- ggplot(cur, aes(s, d, colour = what, linetype = what)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = 0.01, ymax = 0.2, fill = "grey85", alpha = .6) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = 10, ymax = 100, fill = "grey85", alpha = .6) +
  annotate("text", x = 1e-5, y = c(0.14, 14), hjust = 0, size = 3, colour = "grey30",
           label = "extrapolated, not validated (< 0.2 or > 10 µm)") +
  geom_line(linewidth = .8) +
  geom_point(data = mie[seq(1, nrow(mie), 8), ], aes(norm_Scatter, Diameter), inherit.aes = FALSE,
             shape = 1, colour = "black") +
  geom_point(data = ag, aes(geom, diameter), inherit.aes = FALSE, shape = 17, size = 2.5, colour = "firebrick") +
  scale_x_log10(breaks = 10^(-5:1), labels = scales::label_log()) + scale_y_log10(breaks = c(0.1, 0.3, 1, 3, 10, 30)) + annotation_logticks() +
  coord_cartesian(ylim = c(0.1, 30), expand = FALSE) +
  scale_colour_manual(values = c("#1b9e77", "#66c2a5", "#66c2a5", "#d95f02", "black")) +
  scale_linetype_manual(values = c(1, 2, 3, 2, 1)) +
  labs(x = "Forward scatter normalized to 1 µm beads", y = "Equivalent spherical diameter (µm)",
       colour = NULL, linetype = NULL,
       title = "Influx (Penny / Influx 2) scatter calibration",
       subtitle = "open circles: published Mie curve (n = 1.38); triangles: Influx 2 cultures") +
  theme_bw() + theme(legend.position = "bottom", legend.direction = "vertical")
ggsave("data-raw/influx_calibration_check.png", g, width = 7, height = 7, dpi = 150)
