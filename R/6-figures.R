# Prepare workspace -------------------------------------------------------

## Load functions
source("R/_bayes.R")

## Load data and results
load("data/climacteric.RData")
associations <- fread("output/associations.csv")
associations[, evidence := factor(evidence, levels = evidence_levels)]

## Colors: the stronger the evidence, the darker the blue
blue <- "#2a78d6"
red <- "#e34948"
ink <- "#0b0b0b"

## One color per evidence label, from gray (undetermined) to dark blue
evidence_colors <- setNames(
  c("#b5b4ad", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"),
  evidence_levels
)

# Figure 1: associations with ACE-R total ---------------------------------

## Show the women with data next to each measure, and keep the order of the table
total <- associations[outcome == "ace_total"]
total[, label_n := sprintf("%s (%d)", label, n_observed)]
total[, label_n := factor(label_n, levels = rev(label_n))]

## Effect and interval of each measure, over the band of negligible effects.
## The pd is truncated, as in figure 2
figure_1 <- ggplot(total, aes(x = beta, y = label_n, colour = evidence)) +
  annotate(
    "rect",
    xmin = -0.1, xmax = 0.1, ymin = -Inf, ymax = Inf,
    fill = "#f0efec"
  ) +
  geom_vline(xintercept = 0, colour = "#8a8984", linewidth = 0.4) +
  geom_linerange(aes(xmin = beta_low, xmax = beta_high), linewidth = 0.8) +
  geom_point(size = 2.8) +
  geom_text(
    aes(x = 0.72, label = sprintf("%.2f", floor(pd * 100) / 100)),
    colour = ink,
    size   = 3
  ) +
  facet_grid(rows = vars(block), scales = "free_y", space = "free_y") +
  scale_colour_manual(name = "Evidence", values = evidence_colors) +
  coord_cartesian(xlim = c(-0.6, 0.75)) +
  labs(
    x = "Effect on ACE-R total (SD) and pd (right)",
    y = "Measure (women with observed data)"
  ) +
  theme_study()

# Figure 2: associations with ACE-R domains -------------------------------

## Domains and measures in the order of the tables
domains <- associations[outcome != "ace_total"]
domains[, domain := factor(outcomes[outcome], levels = outcomes[-1])]
domains[, label := factor(label, levels = rev(predictors$label))]

## Adding 0 turns "-0.00" into "0.00". The pd is truncated, not rounded, so
## that it never reads as 1.00 or crosses a cut it did not reach
domains[, cell_text := sprintf("%.2f\npd %.2f", round(beta, 2) + 0, floor(pd * 100) / 100)]

## The color shows the size and sign of the effect, and bold a pd of 0.95 or more
figure_2 <- ggplot(domains, aes(x = domain, y = label, fill = beta)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(
    aes(label = cell_text, fontface = fifelse(pd >= 0.95, "bold", "plain")),
    size       = 2.7,
    lineheight = 0.9,
    colour     = ink
  ) +
  facet_grid(rows = vars(block), scales = "free_y", space = "free_y") +
  scale_fill_gradient2(
    name   = "Effect (SD)",
    low    = red,
    mid    = "#f0efec",
    high   = blue,
    limits = c(-0.6, 0.6)
  ) +
  scale_x_discrete(labels = scales::label_wrap(12)) +
  labs(x = NULL, y = NULL) +
  theme_study() +
  theme(panel.grid = element_blank())

# Figure 3: ELISA markers and ACE-R total, observed data ------------------

## The first six measures are the ELISA markers
elisa <- predictors[1:6]

## One row per woman and marker, to draw one panel per marker
elisa_long <- melt(
  climacteric,
  id.vars       = c("id", "ace_total"),
  measure.vars  = elisa$predictor,
  variable.name = "predictor",
  value.name    = "value",
  na.rm         = TRUE
)

## Show skewed markers on the log scale, as in the models
elisa_long <- merge(elisa_long, elisa, by = "predictor")
elisa_long[log_scale == TRUE, value := log(value)]
elisa_long[, panel := fifelse(log_scale, paste("log", label), label)]

## Scores against each marker, without adjustment
figure_3 <- ggplot(elisa_long, aes(x = value, y = ace_total)) +
  geom_point(colour = blue, alpha = 0.6, size = 1.8) +
  geom_smooth(
    method    = "lm",
    formula   = y ~ x,
    colour    = ink,
    fill      = "#c3c2b7",
    linewidth = 0.7
  ) +
  facet_wrap(vars(panel), scales = "free_x") +
  scale_x_continuous(n.breaks = 4) +
  labs(x = "Marker value (assay units)", y = "ACE-R total") +
  theme_study()

# Figure 4: distribution of ACE-R total by assessment battery -------------

## One bar per score, to make repeated values visible
figure_4 <- ggplot(climacteric, aes(x = ace_total)) +
  geom_histogram(binwidth = 1, fill = blue, colour = "white", linewidth = 0.3) +
  facet_grid(rows = vars(battery)) +
  labs(x = "ACE-R total", y = "Women") +
  theme_study()

# Export ------------------------------------------------------------------

## Sizes in inches, at a resolution fit for print
ggsave("figures/fig4-ace-by-battery.png", figure_4, width = 7, height = 4, dpi = 300)
ggsave("figures/fig1-ace-total.png", figure_1, width = 7, height = 5.5, dpi = 300)
ggsave("figures/fig2-ace-domains.png", figure_2, width = 7, height = 8, dpi = 300)
ggsave("figures/fig3-elisa-scatter.png", figure_3, width = 7, height = 5, dpi = 300)
