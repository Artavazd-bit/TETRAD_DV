library(ggplot2)

# plots the rejection rates of the 7 methods
# expects results/results_14_12_2026/resag.rds from assess.R

dir.create("outputs/plots", recursive = TRUE, showWarnings = FALSE)

OUTDIR <- "outputs/plots/rejrate"

NOMINAL_HLINE <- 5 # nominal rejection rate for phi = 1
PRACTICAL_HLINE <- 80 # practical-significance reference for phi < 1
y_breaks <- seq(0, 100, by = 20)

size_scale_line <- 0.55
size_scale_point <- 0.8
# colour-blind-safe palette (Okabe-Ito), in factor order of method2:
# Tetrad, CFA-ML, CFA-MLR, HTMT, HTMT2, Con. Phi-ML, Con. Phi-MLR
method_colours <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#D55E00", "#CC79A7", "#0072B2")
# the default shapes of ggplot2 only cover 6 methods
method_shapes <- c(16, 17, 15, 3, 7, 8, 18)

method_labels <- c(tetrad = "Tetrad", cfa_ml = "CFA-ML", cfa_mlr = "CFA-MLR",
                   htmt = "HTMT", htmt2 = "HTMT2",
                   con_phi_ml = "Con. Phi-ML", con_phi_mlr = "Con. Phi-MLR")

dtype_labeller <- c(normal = "Normal",
                    vita   = "Non-Normal")

resag <- readRDS("results/results_14_12_2026/resag.rds")

resag$method2 <- factor(resag$method, levels = names(method_labels), labels = method_labels)
resag$dtype2 <- factor(resag$dtype,
                       levels = c("normal", "vita"))

d <- resag
d$hline <- ifelse(d$correlation == 1,
                  NOMINAL_HLINE, PRACTICAL_HLINE)
d$correlation <- paste0("phi == '", format(d$correlation, nsmall = 2), "'")

p <- ggplot(d, aes(x = as.factor(n), y = rejrate, group = method2)) +
  geom_line(aes(linetype = method2, colour = method2), linewidth = size_scale_line) +
  geom_point(aes(shape = method2, colour = method2), size = size_scale_point) +
  facet_grid(rows = vars(dtype2), cols = vars(correlation),
             labeller = labeller(dtype2 = dtype_labeller, correlation = label_parsed)) +
  geom_hline(data = d, aes(yintercept = hline)) +
  theme_minimal() +
  scale_y_continuous(breaks = y_breaks, limits = c(0, 100), name = "Rejection Rate (%)") +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample Size") +
  scale_linetype_discrete(name = "Method:") +
  scale_shape_manual(name = "Method:", values = method_shapes) +
  scale_colour_manual(name = "Method:", values = method_colours) +
  guides(linetype = guide_legend(nrow = 1),
         shape    = guide_legend(nrow = 1),
         colour   = guide_legend(nrow = 1))

ggsave(sprintf("%s.png", OUTDIR),
       plot = p, width = 8.4, height = 5.2, dpi = 300, bg = "white")
