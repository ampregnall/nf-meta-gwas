"""Shared helpers for the QC and results reports."""

import base64
from html import escape
from pathlib import Path

import pandas as pd
from IPython.display import HTML, Markdown, display

POP_ORDER = ["all", "eur", "afr", "amr", "eas", "csa", "mid"]

LABELS = {
    "LOCUS": "Locus", "CHR": "Chr", "POS": "Position", "BETA": "Beta",
    "POPULATIONS": "Populations", "POPULATION_SPECIFIC": "Population-specific",
    "NEAREST_GENE": "Nearest gene", "PRIORITIZED_GENE": "Prioritized gene",
    "PRIORITIZATION_METHOD": "Method", "FLAMES_SCORE": "FLAMES score",
    "FLAMES_POPULATION": "FLAMES population", "BF_PIP": "PIP", "SNPID": "Variant",
    "VEP_SYMBOL": "VEP gene", "VEP_Consequence": "Consequence",
    "VEP_IMPACT": "Impact", "VEP_VARIANT_CLASS": "Variant class",
    "cohort": "Cohort", "population": "Population",
    "n_initial": "Input", "n_after_basic_check": "After basic check",
    "n_after_liftover": "After liftover", "n_after_indels": "After indels",
    "n_after_palindromic": "After palindromic", "n_after_reference": "After reference check",
    "n_after_duplicates": "After duplicates",
    "n_after_mac_filter": "After MAC",
}
GENE_COLS = {"NEAREST_GENE", "PRIORITIZED_GENE", "VEP_SYMBOL", "eqtl_gene"}
METHODS = {
    "FLAMES": '<span class="badge-flames">FLAMES</span>',
    "NEAREST_GENE": '<span class="badge-nearest">Nearest gene</span>',
}


def pop_sort_key(pop):
    pop = str(pop).lower()
    return (POP_ORDER.index(pop) if pop in POP_ORDER else len(POP_ORDER), pop)


def show(html):
    display(HTML(html))


def note(text):
    show(f'<div class="note">{escape(text)}</div>')


def _cell(col, value):
    if col == "PRIORITIZATION_METHOD":
        return METHODS.get(value, escape(str(value)))
    if isinstance(value, (list, tuple)) or pd.isna(value):
        return "–"
    if col in ("POPULATIONS", "FLAMES_POPULATION", "population"):
        return escape(str(value).upper().replace(";", ", "))
    if isinstance(value, bool) or str(value) in ("True", "False"):
        return "Yes" if str(value) == "True" else "No"
    if col in ("P", "pval"):
        return f"{float(value):.2e}"
    if col in ("BF_PIP", "FLAMES_SCORE", "posterior_prob"):
        return f"{float(value):.3f}"
    if col in ("CHR", "LOCUS"):
        return escape(str(value))
    if isinstance(value, (int, float)) or hasattr(value, "dtype"):
        value = float(value)
        return f"{value:,.0f}" if value.is_integer() and abs(value) >= 1 else f"{value:.4g}"
    return escape(str(value))


def table(df, columns=None, search=True):
    """HTML table with a fixed header and, for longer tables, a search box."""
    cols = [c for c in (columns or df.columns) if c in df.columns]
    numeric = {c for c in cols if pd.api.types.is_numeric_dtype(df[c])
               and not pd.api.types.is_bool_dtype(df[c]) and c not in ("CHR", "LOCUS")}

    def cls(c):
        names = (["num"] if c in numeric else []) + (["gene"] if c in GENE_COLS else [])
        return f' class="{" ".join(names)}"' if names else ""

    head = "".join(f"<th{cls(c)}>{escape(LABELS.get(c, c))}</th>" for c in cols)
    body = "".join(
        "<tr>" + "".join(f"<td{cls(c)}>{_cell(c, v)}</td>" for c, v in zip(cols, row)) + "</tr>"
        for row in df[cols].itertuples(index=False, name=None)
    )
    tools = ""
    if search and len(df) > 10:
        tools = ('<div class="table-tools"><input type="search" placeholder="Search" '
                 f'aria-label="Search table"><span class="row-count">{len(df)} rows</span></div>')
    # data-quarto-disable-processing keeps Quarto from restyling the table
    return (f'<div class="table-block">{tools}<div class="table-wrap">'
            f'<table class="report-table" data-quarto-disable-processing="true">'
            f"<thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div></div>")


def figure(path, caption="", narrow=False):
    """Embedded PNG as HTML, or an empty string if the file doesn't exist."""
    path = Path(path)
    if not path.exists():
        return ""
    data = base64.b64encode(path.read_bytes()).decode()
    cap = f"<figcaption>{escape(caption)}</figcaption>" if caption else ""
    cls = "plot narrow" if narrow else "plot"
    return (f'<figure class="{cls}">{cap}'
            f'<img alt="{escape(caption or path.stem)}" src="data:image/png;base64,{data}"></figure>')


def grid(figures):
    return '<div class="plot-grid">' + "".join(figures) + "</div>"


def tabs(items):
    """Show [(title, html), ...] as tabs. Use in cells with `output: asis`."""
    md = "::: {.panel-tabset}\n\n"
    for title, html in items:
        md += f"#### {title}\n\n```{{=html}}\n{html}\n```\n\n"
    display(Markdown(md + ":::\n"))


def viewer(items):
    """Show one of [(label, html), ...] at a time, chosen from a menu."""
    options = "".join(f"<option>{escape(label)}</option>" for label, _ in items)
    body = "".join(
        f'<div class="viewer-item"{"" if i == 0 else " hidden"}>{html}</div>'
        for i, (_, html) in enumerate(items)
    )
    return ('<div class="viewer"><div class="viewer-tools">'
            '<button type="button" class="prev">Previous</button>'
            f'<select aria-label="Choose a plot">{options}</select>'
            f'<button type="button" class="next">Next</button></div>{body}</div>')


def tiles(items):
    return '<div class="tiles">' + "".join(
        f'<div class="tile"><div class="tile-value">{value}</div>'
        f'<div class="tile-label">{escape(label)}</div></div>'
        for value, label in items
    ) + "</div>"
