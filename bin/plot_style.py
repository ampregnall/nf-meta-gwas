"""Shared style for the pipeline's plotnine charts.

Nextflow doesn't track imported modules for -resume. After changing this file,
also change the scripts that import it, or rerun without -resume.
"""

import warnings

import plotnine as p9

BLUE = "#2370cd"        # main color
BLUE_LIGHT = "#84b9f3"  # second chromosome color, light fills
RED = "#dc3c3d"         # genome-wide significant variants only
INK = "#191919"
MUTED = "#666666"
GRID = "#e6e6e6"
# Light to dark, for ordered steps
BLUE_STEPS = ["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]

FIG_WIDTH = 9
FIG_HEIGHT = 5
DPI = 200

POP_ORDER = ["all", "eur", "afr", "amr", "eas", "csa", "mid"]


def pop_sort_key(pop):
    pop = str(pop).lower()
    return (POP_ORDER.index(pop) if pop in POP_ORDER else len(POP_ORDER), pop)


def count_labels(values):
    """Axis labels such as 500K and 20M."""
    def fmt(v):
        for size, unit in ((1e9, "B"), (1e6, "M"), (1e3, "K")):
            if abs(v) >= size:
                return f"{v / size:g}{unit}"
        return f"{v:g}"
    return [fmt(v) for v in values]


def theme_report(width=FIG_WIDTH, height=FIG_HEIGHT, grid="y"):
    """Light theme with large text. grid is "x", "y", "both", or "none"."""
    line = p9.element_line(color=GRID, size=0.6)
    blank = p9.element_blank()
    return p9.theme_minimal(base_size=14) + p9.theme(
        figure_size=(width, height),
        plot_background=p9.element_rect(fill="white", color="white"),
        panel_grid_minor=blank,
        panel_grid_major_x=line if grid in ("x", "both") else blank,
        panel_grid_major_y=line if grid in ("y", "both") else blank,
        axis_line_x=p9.element_line(color="#b3b3b3", size=0.8),
        axis_ticks_major_y=blank,
        axis_ticks_major_x=p9.element_line(color="#b3b3b3", size=0.8),
        axis_ticks_minor=blank,
        axis_ticks_length=5,
        axis_text=p9.element_text(color=MUTED, size=12),
        axis_title=p9.element_text(color=INK, size=13),
        strip_text=p9.element_text(color=INK, size=13, fontweight="bold"),
        legend_title=p9.element_text(color=INK, size=12),
        legend_text=p9.element_text(color=MUTED, size=11),
        legend_position="top",
    )


def save_plot(plot, prefix, suffix, width=FIG_WIDTH, height=FIG_HEIGHT):
    for ext in ("png", "pdf"):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            p9.ggsave(
                plot, filename=f"{prefix}.{suffix}.{ext}",
                dpi=DPI, width=width, height=height,
            )
