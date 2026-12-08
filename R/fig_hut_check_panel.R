# Figures of the check panel (R/check_hut_model.R panel) of the final model,
# from its results (temporary/hut_model/results/check_panel.csv): grids of the
# tests' Kolmogorov-Smirnov p-values, printed in square cells; cells of a grid
# with no test are outlined in light grey.
#   check_panel_primary.png: the primary tests, one grid per model component
#     (rows the test's grouping, columns the outcomes).
#   check_panel_grid.png: the exploratory tests, one grid per family (rows the
#     grouping variable and level, columns the outcomes the family has; feeding
#     success labelled "Success").
#   Rscript R/fig_hut_check_panel.R
suppressMessages(library(tidyverse))
source("R/hut_model_functions.R")
# the tests and the familywise threshold of the primary tests; the order of the
# families and outcomes, and the labels of the grouping variables
tests <- read_csv(step_file("check_panel.csv"), show_col_types = FALSE)
thr_adj <- tests$thr_adj[1]
family_order <- c(
  "Counts left out",
  "Arm",
  "Against control",
  "Between nets",
  "Aged vs new"
)
outcome_order <- c(
  "Mortality",
  "24 h share",
  "Feeding",
  "Entering",
  "Feeding success"
)
var_labels <- c(
  untreated_hut = "Untreated, hut design",
  type = "Net type / pair",
  region = "Region",
  hut = "Hut design",
  era = "Era",
  species = "Species",
  source = "Source",
  pyrethroid = "Pyrethroid",
  age = "Net age",
  reported = "Mortality reported",
  kband = "Bioassay k"
)
# p printed in four characters (3e-3 for p < 0.01), the text sized to fill a
# square cell of side `cell` cm
p_label <- function(p) {
  if_else(
    p < 0.01,
    sub("e-0", "e-", formatC(p, format = "e", digits = 0)),
    sprintf("%.2f", p)
  )
}
# mm: four characters of about 0.56 em across 80% of the cell
text_size <- function(cell) 0.8 * cell * 10 / (4 * 0.56)
empty_outline <- grey(0.82) # outline of a cell with no test
# passing cells, by shade (0 to 1 in steps of 0.01)
pass_blues <- colorRampPalette(c("#F2F5F9", "#3E6E9E"))(101)
# the figure's size (inches) from its fixed panel sizes
fig_size <- function(plot) {
  pdf(NULL)
  on.exit(dev.off())
  grob <- ggplotGrob(plot)
  c(
    grid::convertWidth(sum(grob$widths), "in", TRUE),
    grid::convertHeight(sum(grob$heights), "in", TRUE)
  )
}
# saves a grid at the size of its fixed panels
save_grid <- function(plot, name) {
  size <- fig_size(plot)
  ggsave(
    fig_file(name),
    plot,
    width = size[1],
    height = size[2],
    dpi = 200,
    bg = "white"
  )
}
# each cell's p-value, in white on red, orange and dark blue cells
cell_text <- function(cell) {
  geom_text(
    aes(
      label = p_label(p),
      colour = if_else(cls != "pass" | shade > 0.6, "white", "grey25")
    ),
    size = text_size(cell)
  )
}
# the grids' theme
theme_grid <- theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(size = 11, face = "bold"),
    strip.placement = "outside",
    plot.margin = margin(6, 6, 6, 12),
    axis.text = element_text(size = 9),
    axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5)
  )
# each grid's columns and rows in a fixed order (free scales otherwise take them
# in the order the layers meet them)
in_order <- function(wanted) function(present) intersect(wanted, present)

# cell colour red if p < the familywise threshold, orange if p < the test's
# calibrated 0.05 threshold, otherwise blue deepening as p falls from 1 towards
# 0.05
test_cells <- tests %>%
  mutate(
    family = factor(family, family_order),
    outcome = factor(outcome, outcome_order),
    row = if_else(
      var == "All",
      "All sites",
      paste0(var_labels[var], ": ", level)
    ),
    cls = case_when(
      primary & p < thr_adj ~ "adj",
      p < thr05 ~ "c05",
      TRUE ~ "pass"
    ),
    shade = pmin(-log10(pmax(p, 0.05)) / -log10(0.05), 1)
  )

# primary tests: one grid per model component, rows the test's grouping, columns
# the outcomes. Grids with fewer rows are padded below with unlabelled rows (not
# outlined), so that every cell is the same size
cell <- 1 # the side of a cell (cm)
primary_cells <- test_cells %>%
  filter(primary) %>%
  mutate(
    component = factor(
      component,
      c("Error model", "Baseline", "Exposure", "Net structure")
    ),
    prow = case_when(
      component == "Baseline" & var == "type" ~ "All sites",
      component == "Baseline" ~ paste("Hut design:", level),
      family == "Aged vs new" ~ "Aged vs new",
      var == "era" ~ paste("Era:", level),
      TRUE ~ level
    ),
    outcome = fct_drop(outcome),
    fillc = case_when(
      cls == "adj" ~ "#C03A2B",
      cls == "c05" ~ "#E8952F",
      TRUE ~ pass_blues[round(100 * shade) + 1]
    )
  )
# each component's grid: its columns (nc), rows (nr) and padding rows (npad)
grid_dims <- primary_cells %>%
  group_by(component) %>%
  summarise(nc = n_distinct(outcome), nr = n_distinct(prow)) %>%
  mutate(npad = max(nr) - nr)
padding <- grid_dims %>%
  mutate(off = cumsum(npad) - npad) %>%
  filter(npad > 0) %>%
  reframe(prow = strrep(" ", off + seq_len(npad)), .by = component) %>%
  # a label of blanks unique to each padding row
  mutate(outcome = factor("Mortality", levels(primary_cells$outcome)))
# rows top down: the net types in their order, then the other rows in reverse
# alphabetical order; bottom up, the padding first
net_types <- c("Untreated", "Pyrethroid-only", "PBO", "Dual-AI")
row_levels <- c(
  sort(unique(padding$prow)),
  rev(c(
    intersect(net_types, primary_cells$prow),
    sort(setdiff(unique(primary_cells$prow), net_types), decreasing = TRUE)
  ))
)
# the cells of each grid with no test, outlined
empty_cells <- primary_cells %>%
  distinct(component, outcome) %>%
  inner_join(
    distinct(primary_cells, component, prow),
    by = "component",
    relationship = "many-to-many"
  ) %>%
  anti_join(primary_cells, by = c("component", "outcome", "prow"))
# the rows as a factor in that order
order_rows <- function(cells) mutate(cells, prow = factor(prow, row_levels))
# the grids: outlined empty cells, then the tests' cells with their p-values,
# one panel per component
fig_primary <- ggplot(order_rows(primary_cells), aes(outcome, prow)) +
  geom_blank(data = order_rows(padding)) +
  geom_tile(
    data = order_rows(empty_cells),
    width = 0.92,
    height = 0.92,
    fill = NA,
    colour = empty_outline,
    linewidth = 0.4
  ) +
  geom_tile(aes(fill = fillc), colour = "white", linewidth = 0.8) +
  scale_fill_identity() +
  cell_text(cell) +
  scale_colour_identity() +
  facet_wrap(~component, nrow = 1, scales = "free") +
  scale_x_discrete(
    position = "top",
    limits = in_order(levels(primary_cells$outcome))
  ) +
  scale_y_discrete(limits = in_order(row_levels)) +
  labs(x = NULL, y = NULL) +
  theme_grid +
  theme(
    panel.spacing.x = unit(1.2, "lines"),
    panel.widths = unit(grid_dims$nc * cell, "cm"),
    panel.heights = unit(max(grid_dims$nr) * cell, "cm")
  )
save_grid(fig_primary, "check_panel_primary.png")

# exploratory tests: one grid per family, rows the grouping variable and level,
# columns the outcomes the family has (feeding success as "Success"). Cells
# failing the calibrated 0.05: orange at that threshold deepening to red at the
# familywise threshold of the primary tests (log scale), shown for scale only
cell <- 0.75 # the side of a cell (cm)
exploratory_cells <- test_cells %>%
  filter(!primary) %>%
  mutate(outcome = fct_recode(fct_drop(outcome), Success = "Feeding success"))
# the rows: all sites, then the levels of each grouping variable in the order of
# var_labels
row_order <- exploratory_cells %>%
  distinct(var, row) %>%
  mutate(var = factor(var, c("All", names(var_labels)))) %>%
  arrange(var, row) %>%
  pull(row) %>%
  unique()
# failing cells, by heat (0 to 1 in steps of 0.01)
fail_heat <- colorRampPalette(c("#E8952F", "#C03A2B"))(101)
exploratory_cells <- exploratory_cells %>%
  mutate(
    row = factor(row, rev(row_order)),
    heat = pmin(
      pmax((log(p) - log(thr05)) / (log(thr_adj) - log(thr05)), 0),
      1
    ),
    fillc = case_when(
      cls != "pass" ~ fail_heat[round(100 * heat) + 1],
      TRUE ~ pass_blues[round(100 * shade) + 1]
    )
  )
# the cells of each family's grid with no test, outlined
empty_cells <- exploratory_cells %>%
  distinct(family, outcome) %>%
  cross_join(tibble(row = factor(row_order, levels(exploratory_cells$row)))) %>%
  anti_join(exploratory_cells, by = c("family", "outcome", "row"))
# the grids, one panel per family
fig_grid <- ggplot(exploratory_cells, aes(outcome, row)) +
  geom_tile(
    data = empty_cells,
    width = 0.92,
    height = 0.92,
    fill = NA,
    colour = empty_outline,
    linewidth = 0.3
  ) +
  geom_tile(aes(fill = fillc), colour = "white", linewidth = 0.6) +
  scale_fill_identity() +
  cell_text(cell) +
  scale_colour_identity() +
  facet_grid(
    ~family,
    scales = "free_x",
    space = "free_x",
    labeller = labeller(family = label_wrap_gen(9))
  ) +
  scale_x_discrete(
    position = "top",
    limits = in_order(levels(exploratory_cells$outcome))
  ) +
  scale_y_discrete(limits = in_order(levels(exploratory_cells$row))) +
  labs(x = NULL, y = NULL) +
  theme_grid +
  theme(
    strip.text = element_text(size = 9.5, face = "bold"),
    panel.spacing.x = unit(1, "lines"),
    panel.widths = unit(
      count(distinct(exploratory_cells, family, outcome), family)$n * cell,
      "cm"
    ),
    panel.heights = unit(length(row_order) * cell, "cm")
  )
save_grid(fig_grid, "check_panel_grid.png")
