# ============================================================
# fig_colour_arrows.R
# Figure 6: land-use effects on the specific colours of bird
# assemblages, drawn after Fig. 4 of Delhey et al. (2023, PNAS).
#
# One panel per land-use type (contrast with primary vegetation),
# one line per biome, one arrow per colour class. Arrows point up
# (more of the colour) or down (less), with length proportional to
# the square root of the standardised effect, as in Delhey et al.
# Credible contrasts (95% CI excluding zero) are drawn in full colour
# and marked *; the others are faded. Contrasts for rufous, red,
# green and blue whose direction reverses in the presence model
# are marked with a dagger instead (not robust).
#
# Input:  results/cooney/A3b_colours_contrasts.csv
#         results/cooney/A3b_colours_presence_contrasts.csv
# Output: figures/pub/cooney/Figure_7_A3b_colour_arrows.{png,pdf}
# Run from repo root: Rscript scripts/cooney/fig_colour_arrows.R
# ============================================================
suppressMessages({library(dplyr); library(ggplot2); library(patchwork)})

OUT <- "figures/pub/cooney"
cols <- c("Red", "Blue", "Green", "Yellow", "Rufous", "Brown", "Grey", "Black", "White")
hue  <- c(Red = "#D62D20", Blue = "#2F6FD0", Green = "#4DAA2E", Yellow = "#EBCB4B",
          Rufous = "#C0561B", Brown = "#6B4A2B", Grey = "#9A9A9A", Black = "#151515",
          White = "#F4F4F0")
lus    <- c("Secondary", "Plantation", "Cropland", "Pasture")
lu_lab <- c(Secondary = "Secondary vegetation", Plantation = "Plantation",
            Cropland = "Cropland", Pasture = "Pasture")
biomes <- c("Tropical closed", "Tropical open", "Temperate closed")
GAP <- 1.35   # spacing between biome lines

d <- read.csv("results/cooney/A3b_colours_contrasts.csv") |>
  filter(grepl(" - Primary vegetation$", contrast)) |>
  mutate(lu = sub(" - Primary vegetation$", "", contrast))
stopifnot(nrow(d) == length(cols) * length(biomes) * length(lus),
          setequal(d$colour, cols), setequal(d$lu, lus), setequal(d$biome, biomes))
pr <- read.csv("results/cooney/A3b_colours_presence_contrasts.csv") |>
  filter(grepl(" - Primary vegetation$", contrast), credible_gaussian, !same_direction) |>
  mutate(lu = sub(" - Primary vegetation$", "", contrast), flip = TRUE) |>
  select(colour, biome, lu, flip)
stopifnot(nrow(pr) == 3)
d <- left_join(d, pr, by = c("colour", "biome", "lu")) |>
  mutate(flip = !is.na(flip),
         x = match(colour, cols),
         y = GAP * (length(biomes) + 1 - match(biome, biomes)),
         lu = factor(lu, levels = lus, labels = lu_lab[lus]))

# Arrow outline: a shaft and a head, pointing up from the baseline for
# positive effects and down for negative ones. Length on a square-root
# scale; very small effects keep a minimum triangle so the sign shows.
S <- 0.75; SHAFT <- 0.08; HEAD <- 0.21; HEADLEN <- 0.17; MINLEN <- 0.09
arrow_poly <- function(x, y, est) {
  L <- max(sqrt(abs(est)) * S, MINLEN); s <- sign(est); h <- min(HEADLEN, L)
  px <- c(x - SHAFT, x - SHAFT, x - HEAD, x, x + HEAD, x + SHAFT, x + SHAFT)
  py <- y + s * c(0, L - h, L - h, L, L - h, L - h, 0)
  if (L <= HEADLEN) { px <- c(x - HEAD, x, x + HEAD); py <- y + s * c(0, L, 0) }
  data.frame(px, py)
}
poly <- bind_rows(lapply(seq_len(nrow(d)), function(i)
  cbind(arrow_poly(d$x[i], d$y[i], d$estimate[i]),
        id = i, colour = d$colour[i], lu = d$lu[i], credible = d$credible[i])))
mark <- d |> filter(credible) |>
  mutate(lab = ifelse(flip, "†", "*"),
         # beside the arrowhead, so the mark cannot be read against the next line
         tx = x + HEAD + 0.03,
         ty = y + sign(estimate) * (pmax(sqrt(abs(estimate)) * S, MINLEN) - 0.06))

base <- data.frame(y = GAP * seq_along(biomes))
p <- ggplot() +
  geom_hline(data = base, aes(yintercept = y), colour = "grey45", linewidth = 0.3) +
  geom_polygon(data = poly, aes(px, py, group = id, fill = colour, alpha = credible),
               colour = "grey20", linewidth = 0.2) +
  geom_text(data = mark, aes(tx, ty, label = lab), size = 3.2, hjust = 0, vjust = 0.75) +
  scale_fill_manual(values = hue, guide = "none") +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.28), guide = "none") +
  scale_y_continuous(breaks = GAP * rev(seq_along(biomes)), labels = biomes,
                     expand = expansion(add = 0.75)) +
  scale_x_continuous(limits = c(0.5, length(cols) + 0.5), expand = c(0, 0)) +
  facet_wrap(~ lu, ncol = 1, strip.position = "left") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8) +
  theme(panel.grid = element_blank(), axis.text.x = element_blank(),
        axis.text.y = element_text(size = 6.5, colour = "grey15"),
        panel.background = element_rect(fill = "#E6ECEA", colour = NA),
        strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = 7.5),
        panel.spacing.y = unit(2.5, "mm"), plot.margin = margin(2, 4, 0, 2))

# Colour key, one labelled cell per colour as in Delhey et al.
key <- ggplot(data.frame(x = seq_along(cols), colour = cols)) +
  geom_tile(aes(x, 0, fill = colour), colour = "grey40", linewidth = 0.2, height = 1) +
  geom_text(aes(x, 0, label = tolower(colour),
                colour = colour %in% c("Yellow", "White", "Grey")),
            angle = 90, size = 2.5, fontface = "bold") +
  scale_fill_manual(values = hue, guide = "none") +
  scale_colour_manual(values = c("TRUE" = "grey10", "FALSE" = "white"), guide = "none") +
  scale_x_continuous(limits = c(0.5, length(cols) + 0.5), expand = c(0, 0)) +
  labs(x = "Colour class", y = NULL) + theme_void(base_size = 8) +
  theme(axis.title.x = element_text(size = 8, face = "bold", margin = margin(t = 3)),
        plot.margin = margin(0, 4, 2, 2))

# Size key in the same x and y units as the panels: same x range, and a
# panel height proportional to its y range (patchwork heights below).
ks <- c(0.02, 0.1, 0.25, 0.5, 1)
kx <- 4 + seq_along(ks)
kp <- bind_rows(lapply(seq_along(ks), function(i) cbind(arrow_poly(kx[i], 0, ks[i]), id = i)))
KY <- c(-0.35, 0.95)
skey <- ggplot(kp) +
  geom_polygon(aes(px, py, group = id), fill = "grey75", colour = "grey20", linewidth = 0.2) +
  geom_hline(yintercept = 0, colour = "grey45", linewidth = 0.3) +
  annotate("text", x = kx, y = -0.07, label = ks, size = 2.3, vjust = 1) +
  annotate("text", x = 4.3, y = 0.3, label = "Standardised effect (SD)", size = 2.6,
           fontface = "bold", hjust = 1) +
  scale_x_continuous(limits = c(0.5, length(cols) + 0.5), expand = c(0, 0)) +
  scale_y_continuous(limits = KY, expand = c(0, 0)) +
  theme_void() + theme(plot.margin = margin(4, 4, 2, 2))

# Panel heights in y units: four panels of the main plot, then the keys.
yr <- diff(c(GAP - 0.75, GAP * length(biomes) + 0.75))
fig <- wrap_plots(p, key, skey, ncol = 1,
                  heights = c(length(lus) * yr, 0.40 * yr, diff(KY)))
ggsave(file.path(OUT, "Figure_7_A3b_colour_arrows.png"), fig, width = 6.3, height = 7.4,
       dpi = 400, bg = "white")
ggsave(file.path(OUT, "Figure_7_A3b_colour_arrows.pdf"), fig, width = 6.3, height = 7.4,
       device = cairo_pdf)
message("Saved Figure_7_A3b_colour_arrows")
