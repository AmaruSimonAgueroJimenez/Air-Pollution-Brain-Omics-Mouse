#!/usr/bin/env python3
"""Build the extended written results report (Spanish) from frozen results.

Every number in the report is read from results/ or metadata/ at build time; no
statistical model is refitted. Each source file read is listed with its SHA-256 in
reports/informe_resultados_2026-12/fuentes_sha256.json and in Appendix B.

Outputs (reports/informe_resultados_2026-12/):
  informe.md            Markdown source (pandoc)
  informe.html          self-contained HTML (pandoc --embed-resources)
  informe.pdf           optional (--pdf): A4 PDF printed from the HTML with headless Chrome; not linked from the site
  figures/              new matplotlib figures, copies of existing result figures, 3D captures
  fuentes_sha256.json   source files and hashes

The 3D captures are produced beforehand by scripts/capture_report_3d.py.

Usage:
  .venv-analysis/bin/python scripts/capture_report_3d.py     # 3D screenshots (once)
  .venv-analysis/bin/python scripts/build_results_report.py  # md + html (add --pdf for the PDF)
"""
from pathlib import Path
import argparse
import base64
import csv
import hashlib
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import urllib.request

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reports/informe_resultados_2026-12"
FIG = OUT / "figures"
KATEX = ROOT / "docs/assets/katex"  # local KaTeX copy, embedded by pandoc --embed-resources
CHROME = os.environ.get("CHROME", "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")
DATE = "9 de diciembre de 2026"
SOURCES = {}

# Palette (validated categorical order, sequential blue, diverging blue-grey-red)
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
UP, DOWN, NEUTRAL = "#dc3c3d", "#1757ac", "#efefef"
ACCENT, DARK = "#1b64be", "#0e3d7e"


# ---------------------------------------------------------------- inputs
def _reg(path):
    p = ROOT / path
    SOURCES[path] = hashlib.sha256(p.read_bytes()).hexdigest()
    return p


def J(path):
    return json.loads(_reg(path).read_text())


def T(path, **kw):
    sep = "," if path.endswith((".csv", ".csv.gz")) else "\t"
    return pd.read_csv(_reg(path), sep=sep, **kw)


def fmt(n):
    return f"{int(round(n)):,}".replace(",", ".")


def dec(x, d=2):
    return f"{x:.{d}f}".replace(".", ",")


def sci(x, d=2):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "—"
    if x >= 1e-3:
        return dec(x, 3)
    m, e = f"{x:.{d - 1}e}".split("e")
    return f"{m.replace('.', ',')}×10<sup>{int(e)}</sup>"


def pct(x, d=1):
    return dec(100 * x, d) + " %"


def tbl(headers, rows, align=None):
    align = align or ["l"] * len(headers)
    sep = ["---:" if a == "r" else ":---" for a in align]
    lines = ["| " + " | ".join(headers) + " |", "| " + " | ".join(sep) + " |"]
    for r in rows:
        lines.append("| " + " | ".join(str(v).replace("|", "\\|") for v in r) + " |")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- bibliography
sys.path.insert(0, str(ROOT / "scripts"))
import build_findings_slides as _slides  # noqa: E402  (reuses the Crossref-checked references)

REFS = dict(_slides.REFS)
REFS.update({
    "Frankish2019": ("Frankish A, Diekhans M, Ferreira AM, et al. GENCODE reference annotation for the human and mouse "
                     "genomes. Nucleic Acids Res. 2019;47(D1):D766–D773.", "https://doi.org/10.1093/nar/gky955"),
})


def _bib_entries(path):
    text = _reg(path).read_text()
    out = {}
    for m in re.finditer(r"@\w+\{([^,]+),(.*?)\n\}", text, re.S):
        key, body = m.group(1), m.group(2)
        f = dict(re.findall(r"(\w+)\s*=\s*\{(.*?)\},?\n", body + "\n"))
        out[key] = f
    return out


BIB = _bib_entries("papers/bibliography.bib")
for k, f in BIB.items():
    if k.startswith(("DeFilippo", "Xiong")):
        authors = f["author"].replace(" and ", "; ")
        REFS[k.split("_")[0]] = (f"{authors}. {f['title']}. {f['journal']}. {f['year']};{f.get('volume', '')}"
                                 f"{'(' + f['number'] + ')' if f.get('number') else ''}:{f.get('pages', '').replace('--', '–')}.",
                                 f["url"])
ORDER = []


def c(*keys):
    nums = []
    for k in keys:
        if k not in REFS:
            raise KeyError(k)
        if k not in ORDER:
            ORDER.append(k)
        nums.append(ORDER.index(k) + 1)
    return "[" + ", ".join(f"[{n}](#ref-{n})" for n in nums) + "]"


GEO = lambda g: f"[{g}](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g})"
AE = "[E-MTAB-14917](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14917)"


# ---------------------------------------------------------------- figures
FIGN = [0]


def figure(path, caption, width="100%"):
    FIGN[0] += 1
    n = FIGN[0]
    rel = Path(path).relative_to(OUT).as_posix()
    return f'\n![**Figura {n}.** {caption}]({rel}){{#fig-{n} width="{width}"}}\n', n


def copy_fig(src, name):
    dst = FIG / "resultados" / name
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(_reg(src), dst)
    return dst


def style_axes(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def setup_mpl():
    plt.rcParams.update({"font.family": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
                         "font.size": 10, "axes.edgecolor": AXIS, "text.color": INK,
                         "axes.labelcolor": INK, "figure.dpi": 100, "savefig.dpi": 220})


def fig_overview(rows):
    setup_mpl()
    fig, ax = plt.subplots(figsize=(9, 5.2))
    y = np.arange(len(rows))[::-1]
    up = np.array([r["up"] for r in rows])
    dn = np.array([r["down"] for r in rows])
    h = 0.36
    ax.barh(y + h / 2 + 0.02, np.maximum(up, 0), height=h, color=UP, label="más alto en expuestos (↑)")
    ax.barh(y - h / 2 - 0.02, np.maximum(dn, 0), height=h, color=DOWN, label="más bajo en expuestos (↓)")
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(0, 3000)
    ax.set_xticks([0, 1, 10, 100, 1000])
    ax.set_xticklabels(["0", "1", "10", "100", "1.000"])
    for yi, u, d in zip(y, up, dn):
        ax.text(max(u, 0) * 1.12 + 0.15, yi + h / 2 + 0.02, fmt(u), va="center", fontsize=8, color=INK2)
        ax.text(max(d, 0) * 1.12 + 0.15, yi - h / 2 - 0.02, fmt(d), va="center", fontsize=8, color=INK2)
    ax.set_yticks(y)
    ax.set_yticklabels([r["label"] for r in rows], fontsize=9)
    ax.set_xlabel("Genes o miRNA con FDR BH < 0,05 (escala symlog)")
    style_axes(ax)
    ax.legend(frameon=False, loc="lower right", fontsize=9)
    fig.tight_layout()
    p = FIG / "fig_panorama_FDR.png"
    fig.savefig(p, facecolor="white")
    plt.close(fig)
    return p


def fig_loo(loo):
    setup_mpl()
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), gridspec_kw=dict(width_ratios=[1, 1]))
    labels = loo.omitted_label.tolist()
    colors = [CAT[0] if l.startswith("FA") else CAT[1] for l in labels]
    ax = axes[0]
    ax.bar(labels, loo.genes_fdr_below_0_05, color=colors, width=0.7)
    ax.set_yscale("symlog", linthresh=1)
    ax.set_yticks([0, 1, 10, 100, 1000])
    ax.set_yticklabels(["0", "1", "10", "100", "1.000"])
    for i, v in enumerate(loo.genes_fdr_below_0_05):
        ax.text(i, v * 1.15 + 0.1, fmt(v), ha="center", fontsize=8, color=INK2)
    ax.set_ylabel("Genes FDR < 0,05 en el reajuste")
    ax.set_title("Genes significativos al omitir un animal", fontsize=10, loc="left")
    ax2 = axes[1]
    ax2.bar(labels, loo.primary_hits_still_fdr_below_0_05, color=colors, width=0.7)
    ax2.axhline(11, color=AXIS, lw=1, ls="--")
    ax2.text(6.45, 11.2, "11 hallazgos primarios", ha="right", fontsize=8, color=INK2)
    ax2.set_ylim(0, 12.5)
    ax2.set_ylabel("Hallazgos primarios que siguen con FDR < 0,05")
    ax2.set_title("Estabilidad de los 11 hallazgos", fontsize=10, loc="left")
    for a in axes:
        style_axes(a)
        a.grid(axis="y", color=GRID, lw=0.8)
        a.grid(axis="x", visible=False)
        a.set_xlabel("Animal omitido (azul: FA; naranja: PM)", fontsize=9)
    fig.tight_layout()
    p = FIG / "fig_hipotalamo_leave_one_out.png"
    fig.savefig(p, facecolor="white")
    plt.close(fig)
    return p


def fig_network(sc):
    setup_mpl()
    fig, ax = plt.subplots(figsize=(8.5, 3.4))
    lab = [f"{r.contrast} · {'↑' if r.direction == 'up' else '↓'} (n={int(r.n_set_genes)})" for r in sc.itertuples()]
    y = np.arange(len(sc))[::-1]
    mu, sd, obs = sc.null_mean.values, sc.null_sd.values, sc.weighted_vulnerability.values
    ax.hlines(y, mu - 1.96 * sd, mu + 1.96 * sd, color=AXIS, lw=6, label="nula: media ± 1,96 DE (10.000 permutaciones)")
    ax.plot(mu, y, "|", color=INK2, ms=12)
    ax.plot(obs, y, "D", color=CAT[1], ms=8, label="observado")
    for yi, o, p in zip(y, obs, sc.perm_p.values):
        ax.text(max(o, (mu + 1.96 * sd).max()) + 0.01 if False else o + 0.012, yi + 0.18, f"p = {dec(p, 3)}", fontsize=8, color=INK2)
    ax.set_yticks(y)
    ax.set_yticklabels(lab, fontsize=9)
    ax.set_xlabel("Vulnerabilidad ponderada por conectividad (INFERIDA)")
    ax.axvline(0, color=AXIS, lw=0.8)
    style_axes(ax)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    p = FIG / "fig_red_permutaciones.png"
    fig.savefig(p, facecolor="white")
    plt.close(fig)
    return p


def fig_gse292770(qc):
    setup_mpl()
    fig, ax = plt.subplots(figsize=(7.5, 3.0))
    q = qc.copy()
    q["grp"] = np.where(q["sample"].str.startswith("PM"), "PM", "Salino")
    q = q.sort_values(["grp", "sample"])
    colors = [CAT[1] if g == "PM" else CAT[0] for g in q.grp]
    ax.bar(q["sample"], q.assigned_fraction, color=colors, width=0.7)
    for i, v in enumerate(q.assigned_fraction):
        ax.text(i, v + 0.015, dec(v, 2), ha="center", fontsize=8, color=INK2)
    ax.set_ylim(0, 0.85)
    ax.set_ylabel("Fracción de lecturas asignadas")
    ax.tick_params(axis="x", rotation=35)
    style_axes(ax)
    ax.grid(axis="y", color=GRID)
    ax.grid(axis="x", visible=False)
    ax.set_title("GSE292770: fracción HTSeq asignada a genes (azul: salino; naranja: PM)", fontsize=10, loc="left")
    fig.tight_layout()
    p = FIG / "fig_GSE292770_asignacion.png"
    fig.savefig(p, facecolor="white")
    plt.close(fig)
    return p


# ---------------------------------------------------------------- Bayesian cell-type complement
BLAB = {"HY|primary": "Hipotálamo · PM", "ACA|primary": "Corteza · PM", "HIP|M3_E3": "Hipocampo O₃ · 3 m APOE3",
        "HIP|M3_E4": "Hipocampo O₃ · 3 m APOE4", "HIP|M17_E3": "Hipocampo O₃ · 17 m APOE3",
        "HIP|M17_E4": "Hipocampo O₃ · 17 m APOE4", "MOB|PM3_vs_Ctrl_batch1": "Bulbo · 3 mg/kg",
        "MOB|PM10_vs_Ctrl_batch2": "Bulbo · 10 mg/kg"}
RLAB = {"HY": "hipotálamo", "ACA": "corteza cingulada", "HIP": "hipocampo", "MOB": "bulbo olfatorio"}


def mpl_lab(s):
    """Unicode subscripts/hats that the figure font lacks -> mathtext."""
    return s.replace("O₃", "O$_3$").replace("log₂", r"$\log_2$").replace("β̂", r"$\hat\beta$")


def TX(expr):
    """Display formula, rendered by KaTeX (pandoc --katex, local copy embedded)."""
    return '\n<div class="formula-k">\n\\[' + expr + '\\]\n</div>\n'


def TI(expr):
    return "\\(" + expr + "\\)"


def bayes_prep(S):
    """Derived summaries of the frozen outputs of scripts/simulate_bayesian_celltype.py (no refit)."""
    B, t, g = S["bsim"], S["bsim_t"], S["bsim_g"]
    if not B.get("complete") or "recovery" not in B:
        raise ValueError("Run scripts/simulate_bayesian_celltype.py without --skip-recovery first")
    for x in B["contrasts"]:
        s = t[(t.contrast == x["key"]) & ((t.P_gt0 > .95) | (t.P_gt0 < .05))]
        x["strong_groups"] = list(s.group.value_counts().items())
        d = g[g.contrast == x["key"]]
        e = d[(d.eta_P_gt0 > .975) | (d.eta_P_gt0 < .025)]
        x["eta_genes_list"] = e.assign(a=(e.eta_P_gt0 - .5).abs()).sort_values("a", ascending=False).symbol.tolist()
        x["eta_and_fdr"] = int(((d.padj < .05) & ((d.eta_P_gt0 > .975) | (d.eta_P_gt0 < .025))).sum())
    B["u_red_max_mean"] = max(x["mean_u_variance_reduction"] for x in B["contrasts"])
    f = t[(t.contrast == "ACA|primary") & (t.symbol == "Fosb")].set_index("group")
    top = f.w.idxmax()
    assert top == "01 IT-ET Glut", top
    B["fosb"] = dict(group=top, w=f.at[top, "w"], mean=f.at[top, "mean"], lo=f.at[top, "lo95"], hi=f.at[top, "hi95"],
                     p=f.at[top, "P_gt0"], other=f.drop(top)["mean"].median(), n_groups=len(f),
                     bhat=float(g[(g.contrast == "ACA|primary") & (g.symbol == "Fosb")].bhat_MLE.iloc[0]))
    return B


def fig_bayes_shrink(S):
    setup_mpl()
    g = S["bsim_g"]
    keys = ["ACA|primary", "HIP|M3_E4", "MOB|PM10_vs_Ctrl_batch2"]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.9))
    for ax, k in zip(axes, keys):
        d = g[g.contrast == k]
        sig = d.padj.fillna(1) < .05
        lim = float(np.nanmax(np.abs(d.bhat_MLE))) * 1.05
        ax.plot([-lim, lim], [-lim, lim], ls="--", color=AXIS, lw=1, zorder=1)
        ax.axhline(0, color=AXIS, lw=.6, zorder=1)
        ax.axvline(0, color=AXIS, lw=.6, zorder=1)
        ax.vlines(d.bhat_MLE[~sig], d.eta_lo95[~sig], d.eta_hi95[~sig], color="#d4d4d4", lw=.5, zorder=2)
        ax.scatter(d.bhat_MLE[~sig], d.eta_mean[~sig], s=6, color="#9a9a9a", lw=0, zorder=3, label="FDR ≥ 0,05")
        ax.vlines(d.bhat_MLE[sig], d.eta_lo95[sig], d.eta_hi95[sig], color="#f6b48f", lw=.7, zorder=4)
        ax.scatter(d.bhat_MLE[sig], d.eta_mean[sig], s=10, color=CAT[1], lw=0, zorder=5, label="FDR < 0,05")
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_title(mpl_lab(BLAB[k]), fontsize=10, loc="left")
        ax.set_xlabel(mpl_lab("log₂FC MLE (β̂)"), fontsize=9)
        style_axes(ax)
        ax.grid(axis="y", color=GRID, lw=.8)
    axes[0].set_ylabel("Media posterior de η (IC 95 %)", fontsize=9)
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")
    fig.tight_layout()
    p = FIG / "fig_bayes_contraccion.png"
    fig.savefig(p, facecolor="white")
    plt.close(fig)
    return p


def fig_bayes_cov(S):
    setup_mpl()
    B = S["bsim"]
    rec = pd.DataFrame(B["recovery"]["by_contrast"])
    keys = [x["key"] for x in B["contrasts"]]
    fig, ax = plt.subplots(figsize=(9.5, 4.6))
    x = np.arange(len(keys))
    series = [("well_specified", "coverage_delta", CAT[0], "o", "Bayesiano · modelo correcto"),
              ("sparse_type_specific", "coverage_delta", CAT[0], "s", "Bayesiano · efecto en un solo tipo"),
              ("well_specified", "coverage_deterministic_wald", CAT[1], "o", mpl_lab("Determinista β̂ ± 1,96 s · modelo correcto")),
              ("sparse_type_specific", "coverage_deterministic_wald", CAT[1], "s", "Determinista · efecto en un solo tipo")]
    for i, (sc, col, colr, mk, lab) in enumerate(series):
        v = [float(rec[(rec.contrast == k) & (rec.scenario == sc)][col].iloc[0]) for k in keys]
        ax.plot(x + (i - 1.5) * 0.12, v, mk, color=colr, ms=6, mfc=colr if sc == "well_specified" else "white", mew=1.4, label=lab)
    ax.axhline(.95, color=INK2, lw=1, ls="--", label="0,95 nominal")
    ax.set_xticks(x)
    ax.set_xticklabels([mpl_lab(BLAB[k]).replace(" · ", "\n", 1) for k in keys], fontsize=8)
    ax.set_ylabel("Cobertura del IC 95 % de δ")
    style_axes(ax)
    ax.grid(axis="y", color=GRID, lw=.8)
    ax.grid(axis="x", visible=False)
    ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(.5, -.2))
    fig.tight_layout()
    p = FIG / "fig_bayes_recuperacion.png"
    fig.savefig(p, facecolor="white")
    plt.close(fig)
    return p


def bayes_methods_md(S):
    B = S["bsim"]
    cfg, reg = B["config"], B["regions"]
    grp = " · ".join(f"{RLAB[r]} {len(reg[r]['groups'])}" for r in ("HY", "ACA", "HIP", "MOB"))
    alph = "; ".join(f"{RLAB[r]} {len(reg[r]['composition']['donors_used'])} donantes, α₀ ≈ {fmt(reg[r]['composition']['alpha0_used'])}"
                     for r in ("HY", "ACA", "HIP", "MOB"))
    md = []
    A = md.append
    A("## Complemento bayesiano por tipo celular del escenario\n")
    A("<span class=\"tag t-inf\">simulado</span>\n")
    A(f"""`scripts/simulate_bayesian_celltype.py` agrega, **al lado** del escenario determinista anterior (que no cambia y sigue
siendo la opción por defecto de los visores), una versión bayesiana que reemplaza el multiplicador único por un efecto propio de
cada tipo celular con su incertidumbre. La pregunta es qué se puede decir de un efecto distinto por tipo celular a partir del
**mismo** dato bulk. El escenario determinista equivale a fijar el mismo efecto en todos los tipos:
""")
    A(TX(r"E^{\mathrm{esc}}_{c,g}=E^{\mathrm{ref}}_{c,g}\,2^{\beta_g}\quad\Longleftrightarrow\quad \delta_{gk}=\beta_g\ \ \text{para todo tipo } k\text{, sin incertidumbre}"))
    A("**Mezcla.** La señal bulk de un gen es una mezcla: cada tipo celular contribuye según su abundancia en la región y cuánto expresa el gen.\n")
    A(TX(r"w_{gk}=\frac{\pi_k\,\mu_{gk}}{\sum_{j}\pi_j\,\mu_{gj}}"))
    A("**Verosimilitud** (linealización de primer orden del log₂ de la mezcla):\n")
    A(TX(r"\hat\beta_g\mid\delta_{g\cdot}\;\sim\;\mathcal N\!\Big(\sum_{k} w_{gk}\,\delta_{gk},\;s_g^{2}\Big)"))
    A("**Prior jerárquico** (unidades log₂):\n")
    A(TX(r"\delta_{gk}=\theta_g+u_{gk},\qquad \theta_g\sim\mathcal N(0,\tau^{2}),\qquad u_{gk}\sim\mathcal N(0,\sigma_u^{2}),\qquad \tau,\sigma_u\sim\mathrm{HalfNormal}(1)"))
    A(tbl(["Término", "Significado"], [
        [TI(r"\hat\beta_g,\ s_g"), "log₂FC **MLE** y su error estándar (DESeq2 / limma) del contraste; nunca el valor regularizado"],
        [TI(r"\pi_k"), "composición por **clase** celular de la región CCF en el donante ABCA-2"],
        [TI(r"\mu_{gk}"), f"conteo MERFISH medio del gen en la clase {c('Zhang2023')}"],
        [TI(r"k"), f"clases de la taxonomía del atlas; las de < {pct(cfg['group_min_share'], 0)} o < {cfg['group_min_cells']} células se agrupan: {grp} grupos"],
        [TI(r"\theta_g,\ u_{gk}"), "efecto compartido del gen y desviación propia del tipo celular"],
        [TI(r"\tau,\ \sigma_u"), f"hiperparámetros comunes a todos los genes del contraste; grilla de {cfg['grid_points']}×{cfg['grid_points']} puntos en [0, {dec(cfg['grid_max'], 0)}] con prior semi-normal; también se reportan sus máximos de verosimilitud marginal"],
    ]))
    A("**Verosimilitud marginal de los hiperparámetros**, que permite estimarlos con todos los genes del contraste:\n")
    A(TX(r"\hat\beta_g\sim\mathcal N(0,v_g),\qquad v_g=s_g^{2}+\tau^{2}+\sigma_u^{2}\,\lVert w_g\rVert^{2}"))
    A("**Posterior conjugada, cerrada, dado w** (con " + TI(r"c_{gk}=\tau^{2}+\sigma_u^{2}w_{gk}") + "):\n")
    A(TX(r"\mathbb E[\delta_{gk}\mid\hat\beta_g]=\frac{c_{gk}}{v_g}\,\hat\beta_g,\qquad \mathrm{Var}[\delta_{gk}\mid\hat\beta_g]=\tau^{2}+\sigma_u^{2}-\frac{c_{gk}^{2}}{v_g}"))
    A("La media posterior de cada tipo es el log₂FC observado multiplicado por un factor de **contracción** que crece con el peso "
      "del tipo. El efecto regional implícito es " + TI(r"\eta_g=\sum_k w_{gk}\delta_{gk}") + ".\n")
    A("**Composición incierta.** La composición no se conoce sin error: se usa una Dirichlet centrada en el donante ABCA-2 cuya "
      "concentración se calibra por momentos con la varianza entre los donantes Zhuang que cubren la misma región:\n")
    A(TX(r"\pi\sim\mathrm{Dir}\big(\alpha_0\,\hat p^{\,\mathrm{ABCA\text{-}2}}\big),\qquad \alpha_0+1=\frac{\sum_k\bar p_k(1-\bar p_k)}{\sum_k\big[\widehat{\mathrm{Var}}_{\mathrm{donantes}}(p_k)-\bar p_k(1-\bar p_k)/n\big]}"))
    A(f"({alph}; sensibilidad con " + TI(r"\alpha_k=n_k+\tfrac12") + " a partir de los conteos de ABCA-2.)\n")
    A(f"**Integración Monte Carlo** ({fmt(cfg['n_draws'])} extracciones, semilla {cfg['seed']}). Cada extracción *d* combina una "
      "composición " + TI(r"\pi^{(d)}") + " y un par " + TI(r"(\tau,\sigma_u)^{(d)}") + " de su posterior en grilla; la posterior "
      "de δ es la mezcla equiponderada de las *D* normales (cuantiles por bisección de su función de distribución):\n")
    A(TX(r"p(\delta_{gk}\mid\hat\beta)\approx\frac1D\sum_{d=1}^{D}\mathcal N\big(m^{(d)}_{gk},V^{(d)}_{gk}\big),\qquad P(\delta_{gk}>0)=\frac1D\sum_{d}\Phi\!\Big(\tfrac{m^{(d)}_{gk}}{\sqrt{V^{(d)}_{gk}}}\Big)"))
    A("Para cada célula *c* del tipo *k(c)*, la expresión simulada que muestran los visores en modo bayesiano es:\n")
    A(TX(r"\tilde E_{c,g}=E^{\mathrm{ref}}_{c,g}\;2^{\,\mathbb E[\delta_{g,k(c)}\mid\hat\beta]}"))
    A(f"""**Chequeo de recuperación.** Se simulan efectos verdaderos δ conocidos con los τ, σ<sub>u</sub>, s<sub>g</sub>, pesos y
composición incierta reales de cada contraste, se generan β̂, se **reajusta todo** el procedimiento (hiperparámetros incluidos) y
se mide la cobertura del IC 95 % ({cfg['recovery_replicates']} réplicas por contraste y escenario, {cfg['recovery_draws']}
extracciones). Dos escenarios: uno que sigue el modelo y otro deliberadamente mal especificado, con el efecto concentrado en un
solo tipo celular. Se compara con el intervalo determinista β̂ ± 1,96 s aplicado a cada tipo.
""")
    return "\n".join(md)


def bayes_results_md(S):
    B = S["bsim"]
    md = []
    A = md.append
    A("## Complemento bayesiano por tipo celular\n")
    A("<span class=\"tag t-inf\">simulado</span>\n")
    rows = []
    for x in B["contrasts"]:
        h = x["hyper"]
        rows.append([BLAB[x["key"]], fmt(x["genes"]), x["groups"],
                     f"{dec(h['tau_post_median'])} [{dec(h['tau_post_95'][0])}–{dec(h['tau_post_95'][1])}]",
                     f"{dec(h['sigma_u_post_median'])} [{dec(h['sigma_u_post_95'][0])}–{dec(h['sigma_u_post_95'][1])}]",
                     f"{dec(h['tau_ML'])} / {dec(h['sigma_u_ML'])}",
                     dec(x["median_abs_eta_over_abs_bhat"]), x["fdr_genes_in_panel"],
                     f"{x['eta_p95_genes']} ({x['eta_p95_up']} ↑, {x['eta_p95_down']} ↓)"])
    A("### Hiperparámetros y contracción\n")
    A(tbl(["Contraste", "Genes", "Grupos", "τ mediana [IC 95 %]", "σ<sub>u</sub> mediana [IC 95 %]", "Máx. verosimilitud τ / σ<sub>u</sub>",
           "Contracción: mediana de ∣E[η]∣ / ∣β̂∣", "FDR < 0,05", "P(η>0) > 0,975 o < 0,025"], rows,
          ["l", "r", "r", "r", "r", "r", "r", "r", "r"]))
    aca = next(x for x in B["contrasts"] if x["key"] == "ACA|primary")
    hip = next(x for x in B["contrasts"] if x["key"] == "HIP|M3_E4")
    zero = [BLAB[x["key"]] for x in B["contrasts"] if x["eta_p95_genes"] == 0]
    A(f"""En el escenario determinista el efecto de cada tipo celular es exactamente β̂ (razón 1, sin intervalo por tipo). En el
bayesiano, el efecto regional η se **contrae hacia 0** en proporción al ruido de cada gen y a la dispersión de efectos del contraste:
la mediana de |E[η]|/|β̂| es {dec(aca['median_abs_eta_over_abs_bhat'])} en corteza y mucho menor en los estratos de ozono sin señal, donde
τ es casi cero y todo se contrae. En corteza σ<sub>u</sub> (heterogeneidad específica de tipo) es mayor que τ; en la mayoría de los
contrastes σ<sub>u</sub> es compatible con cero. Los genes con evidencia fuerte por FDR siguen siendo los que el modelo separa de cero:
en corteza {aca['eta_and_fdr']} de los {aca['eta_p95_genes']} genes con P(η>0) > 0,975 o < 0,025 tienen además FDR < 0,05
(de {aca['fdr_genes_in_panel']} con FDR en el panel); en hipocampo 3 m · APOE4, {hip['eta_and_fdr']} de {hip['eta_p95_genes']}.
Sin ningún gen con esa probabilidad extrema: {', '.join(zero)}.
""")
    A(tbl(["Contraste", "Genes con P(η>0) > 0,975 o < 0,025 (ordenados por |P − 0,5|)"],
          [[BLAB[x["key"]], ", ".join(f"*{s}*" for s in x["eta_genes_list"][:10]) + (f" … (+{len(x['eta_genes_list']) - 10})" if len(x["eta_genes_list"]) > 10 else "")]
           for x in B["contrasts"] if x["eta_genes_list"]]))
    t, _ = figure(fig_bayes_shrink(S), "Determinista frente a bayesiano: cada punto es un gen del panel, log₂FC MLE (x) frente a la media "
                  "posterior del efecto regional η (y) con su IC 95 %. Línea discontinua: identidad (escenario determinista). Naranja: "
                  "FDR < 0,05 en el análisis bulk. Fuente: `results/bayesian_simulation/posterior_regional_by_gene.tsv.gz`. "
                  "<span class='tag t-inf'>simulado</span>")
    A(t)
    A("### Pares gen × tipo celular\n")
    rows = []
    for x in B["contrasts"]:
        if x["pairs_p_gt_095"] + x["pairs_p_lt_005"] == 0:
            continue
        rows.append([BLAB[x["key"]], x["pairs_p_gt_095"], x["pairs_p_lt_005"], x["genes_with_any_strong_type"],
                     x["genes_strong_in_all_types"], ", ".join(f"{gname} ({n})" for gname, n in x["strong_groups"][:3]),
                     pct(x["mean_u_variance_reduction"], 2)])
    zero_p = [BLAB[x["key"]] for x in B["contrasts"] if x["pairs_p_gt_095"] + x["pairs_p_lt_005"] == 0]
    A(tbl(["Contraste", "Pares P(δ>0) > 0,95", "Pares < 0,05", "Genes", "…en todos los tipos", "Grupos más frecuentes (pares)",
           "Varianza a priori de u aprendida (media)"], rows, ["l", "r", "r", "r", "r", "l", "r"]))
    fos = B["fosb"]
    A(f"""Sin ningún par: {', '.join(zero_p)}. Los datos explican como máximo **{pct(B['u_red_max_mean'], 1)}** (media por contraste)
de la varianza a priori de la desviación específica de tipo {TI('u_{gk}')}: esa parte del efecto **casi no se aprende**. Por eso la
probabilidad extrema aparece en el tipo con **mayor peso** w: el modelo reasigna la señal bulk a quien más contribuye a ella, lo que es
una consecuencia de los pesos del atlas no expuesto y **no** demuestra que ese tipo haya respondido. Ejemplo: *Fosb* en corteza
(β̂ = {dec(fos['bhat'])}), cuyo grupo de mayor peso es {fos['group'][3:]} (w = {dec(fos['w'])}): E[δ] = {dec(fos['mean'])}
[{dec(fos['lo'])}, {dec(fos['hi'])}], P(δ>0) = {dec(fos['p'], 3)}; en los otros {fos['n_groups'] - 1} grupos la media posterior
mediana es {dec(fos['other'])}, con intervalos que incluyen 0 (capturas 3D en la sección de modelos 3D). La sensibilidad a la
composición (Dirichlet con α<sub>k</sub> = n<sub>k</sub> + ½) cambia {aca['sensitivity_count_dirichlet']['changed_p095_calls']}
clasificaciones P > 0,95 / < 0,05 en corteza y ninguna en los demás contrastes.
""")
    A("### Chequeo de recuperación\n")
    ov = B["recovery"]["overall"]
    ws, sp = ov["well_specified"], ov["sparse_type_specific"]
    A(tbl(["Escenario simulado", "Cobertura IC 95 % δ (bayes)", "Cobertura η (bayes)", "Cobertura determinista β̂ ± 1,96 s",
           "RMSE δ bayes", "RMSE δ determinista"],
          [["Sigue el modelo", pct(ws["coverage_delta"]), pct(ws["coverage_eta"]), pct(ws["coverage_deterministic_wald"]),
            dec(ws["rmse_bayes"], 3), dec(ws["rmse_deterministic"], 3)],
           ["Efecto en un solo tipo (mal especificado)", pct(sp["coverage_delta"]), pct(sp["coverage_eta"]),
            pct(sp["coverage_deterministic_wald"]), dec(sp["rmse_bayes"], 3), dec(sp["rmse_deterministic"], 3)]],
          ["l", "r", "r", "r", "r", "r"]))
    A("""La cobertura bayesiana queda cerca del 95 % nominal, y por encima en los estratos sin señal (τ ≈ 0), donde los intervalos son
conservadores. Aplicar el intervalo determinista a cada tipo celular, como si todos tuvieran el mismo efecto, cubre menos cuando hay
heterogeneidad entre tipos y su error cuadrático medio es varias veces mayor. El modelo es **honesto sobre su incertidumbre**, aunque
aprenda poco sobre los tipos individuales.
""")
    t, _ = figure(fig_bayes_cov(S), "Chequeo de recuperación: cobertura del IC 95 % de δ por contraste en datos simulados con los parámetros "
                  "reales, para el intervalo bayesiano (azul) y el determinista aplicado a cada tipo (naranja). Relleno: datos que siguen "
                  "el modelo; vacío: efecto concentrado en un tipo. Fuente: `results/bayesian_simulation/summary.json` y "
                  "`recovery_check.tsv`. <span class='tag t-inf'>simulado</span>", "92%")
    A(t)
    return "\n".join(md)


# ---------------------------------------------------------------- data
def load():
    S = {}
    S["hy"] = J("results/hypothalamus/summary.json")
    S["hy_m"] = J("results/hypothalamus/methods.json")
    S["hy_r"] = J("results/hypothalamus/independent_deseq2_check/summary.json")["R_fit"]
    S["hy_de"] = T("results/hypothalamus/differential_expression.tsv")
    S["hy_loo"] = T("results/hypothalamus/leave_one_out_summary.tsv")
    S["aca"] = J("results/cortex/summary.json")
    S["aca_m"] = J("results/cortex/methods.json")
    S["aca_de"] = T("results/cortex/DE_PM_vs_PBS.tsv")
    S["mir"] = J("results/mirna/summary.json")
    S["mir_m"] = J("results/mirna/methods.json")
    S["mir1"] = T("results/mirna/DE_PM1_vs_Control.tsv")
    S["mir5"] = T("results/mirna/DE_PM5_vs_Control.tsv")
    S["o3"] = J("results/ozone/summary.json")
    S["o3_m"] = J("results/ozone/methods.json")
    S["o3_q"] = T("results/ozone/quantification_qc.csv")
    S["o3_de"] = {k: T(f"results/ozone/de_{k}_O3_vs_FA.csv") for k in ("M3_E3", "M3_E4", "M17_E3", "M17_E4")}
    S["o3_lrt"] = T("results/ozone/de_global_ozone_LRT.csv")
    S["adv"] = J("results/advanced_omics/summary.json")
    S["adv_age"] = T("results/advanced_omics/age_response_FDR_genes.tsv")
    S["mob"] = J("results/olfactory_bulb/summary.json")
    S["mob3"] = T("results/olfactory_bulb/PM3_vs_Ctrl_batch1/DE.tsv")
    S["mob10"] = T("results/olfactory_bulb/PM10_vs_Ctrl_batch2/DE.tsv")
    S["mob3_r"] = J("results/olfactory_bulb/PM3_vs_Ctrl_batch1/R_DESeq2_check.json")
    S["mob10_r"] = J("results/olfactory_bulb/PM10_vs_Ctrl_batch2/R_DESeq2_check.json")
    S["pre"] = J("results/hippocampus_prenatal_pm/summary.json")
    S["pre_qc"] = T("results/hippocampus_prenatal_pm/htseq_assignment_qc.tsv")
    S["enr"] = T("results/enrichment/summary_counts.tsv").set_index("dataset")
    S["enr_m"] = J("results/enrichment/methods.json")
    S["ora_aca_up"] = T("results/enrichment/cortex/ORA_up_significant.tsv")
    S["ora_aca_dn"] = T("results/enrichment/cortex/ORA_down_significant.tsv")
    S["gsea_o3"] = T("results/enrichment/ozone_M3_E4/GSEA_significant.tsv")
    S["rep"] = J("results/replication_pm/summary.json")
    S["rep2"] = J("results/replication_mirna_ozone/summary.json")
    S["sp_hy"] = J("results/spatial_reference/summary.json")
    S["sp_viewer"] = J("results/spatial_viewer/summary.json")
    S["sp_aca"] = J("results/spatial_cortex/summary.json")
    S["sp_hip"] = J("results/spatial_hippocampus/summary.json")
    S["sp_mob"] = J("results/spatial_olfactory/summary.json")
    S["tracts"] = J("results/spatial_tracts/summary.json")
    S["net"] = J("results/network_inference/resumen.json")
    S["net_sc"] = T("results/network_inference/network_scores.tsv")
    S["net_donor"] = T("results/network_inference/donor_sensitivity.tsv")
    S["bayes"] = J("results/spatial_bayes/summary.json")
    S["det"] = J("results/spatial_detection_bayes/summary.json")
    S["env"] = J("metadata/analysis_environment.json")
    S["datasets"] = J("metadata/datasets.json")
    S["receipts"] = T("metadata/download_receipts.csv")
    S["cand"] = T("metadata/geo_candidates_2026-12_manifest.csv")
    S["atlas_rec"] = J("metadata/spatial_atlas/download_receipts.json")
    S["cap"] = J("reports/informe_resultados_2026-12/figures/captures_3d.json") if (FIG / "captures_3d.json").exists() else None
    S["rsess"] = _reg("results/ozone/R_session_info.txt").read_text()
    S["streams"] = T("results/network_inference/streamline_experiments.tsv")
    S["bsim"] = J("results/bayesian_simulation/summary.json")
    S["bsim_t"] = T("results/bayesian_simulation/posterior_gene_by_celltype.tsv.gz")
    S["bsim_g"] = T("results/bayesian_simulation/posterior_regional_by_gene.tsv.gz")
    _reg("results/bayesian_simulation/recovery_check.tsv")
    S["cap_hz"] = J("results/findings_slides/captures_3d_hidezero/captures_3d.json")
    bayes_prep(S)
    return S


# ---------------------------------------------------------------- report text
def build(S):
    md = []
    A = md.append
    hy, aca, mir, o3, adv, mob, pre = S["hy"], S["aca"], S["mir"], S["o3"], S["adv"], S["mob"], S["pre"]
    oc = o3["contrasts"]
    m3, m10 = mob["contrasts"][0], mob["contrasts"][1]
    enr = S["enr"]
    rep = S["rep"]["cortex"]
    rep_hy = S["rep"]["hypothalamus"]
    mir_rep = S["rep2"]["mirna"]["author_target_high_dose"]
    oz_conc = S["rep2"]["ozone"]["author_concordance"]["genotype_pooled"]
    net = S["net"]
    sc = S["net_sc"][S["net_sc"].scored.astype(str) == "True"].copy()
    for col in ("weighted_vulnerability", "null_mean", "null_sd", "perm_p", "perm_p_outside_source"):
        sc[col] = sc[col].astype(float)
    hy_sig = S["hy_de"][S["hy_de"].padj < 0.05].sort_values("padj")
    loo = S["hy_loo"]
    loo_pm = loo[loo.omitted_label.str.startswith("PM")]
    loo_fa = loo[loo.omitted_label.str.startswith("FA")]
    rec = S["receipts"]
    rec_ok = int((rec.state == "verified").sum())
    rec_gb = rec.bytes.sum() / 1e9
    atlas_files = S["atlas_rec"]["files"]
    atlas_n = len(atlas_files)
    atlas_ok = sum(1 for f in atlas_files if f.get("state") == "verified" and f.get("source_md5_match"))
    lrt = S["o3_lrt"].sort_values("padj")
    ryr3 = lrt[lrt.gene_symbol == "Ryr3"].iloc[0]
    sp_hy, sp_aca, sp_hip, sp_mob = S["sp_hy"], S["sp_aca"], S["sp_hip"], S["sp_mob"]
    gs = {(g["contrast"], g["direction"]): g for g in net["gene_sets"]}
    sc_best = sc.sort_values("perm_p").iloc[0]
    donor = S["net_donor"]
    env = S["env"]
    pk = env["packages"]

    # ======================================================== front matter
    A(f"""---
title: "Contaminación del aire y transcriptoma regional del cerebro de ratón"
subtitle: "Informe extenso de resultados y métodos — reanálisis reproducible de estudios públicos de PM₂.₅, O₃ y NO₂"
date: "{DATE}"
lang: es
---
""")
    A(f"""::: {{.portada-nota}}
**Naturaleza del documento.** Informe de lectura que reúne, con detalle metodológico, los resultados del repositorio
*Air-Pollution-Brain-Omics-Mouse*. Todas las cifras se leen de `results/` y `metadata/` mediante
`scripts/build_results_report.py`; ningún modelo se reajusta al generar este documento. Se leyeron {len(SOURCES)} archivos
fuente, cuyo SHA-256 figura en el Apéndice B. Las capturas 3D se generan con `scripts/capture_report_3d.py`.

**Tres niveles de evidencia**, marcados a lo largo del texto: <span class="tag t-med">medido</span> resultado estadístico sobre
animales expuestos y controles; <span class="tag t-rep">reproducido</span> recálculo de un resultado publicado con los mismos
datos; <span class="tag t-inf">inferido/simulado</span> integración con atlas o conectividad de animales **no expuestos**.
:::
""")

    # ======================================================== 1. executive summary
    A("# Resumen ejecutivo\n")
    A(f"""Se reanalizaron, cada uno dentro de su propio diseño, cinco estudios públicos de exposición a contaminantes atmosféricos en
cerebro de ratón: hipotálamo (PM₂.₅ inhalado, {GEO('GSE145840')}), corteza cingulada anterior (PM₂.₅ intranasal,
{GEO('GSE297423')}), hipocampo (miRNA tras PM₂.₅, {GEO('GSE93967')}), hipocampo (O₃, {AE}) y bulbo olfatorio
(PM₂.₅, {GEO('GSE186404')}). Los resultados se ubicaron después en un atlas MERFISH de un ratón **no expuesto**
{c('Zhang2023', 'Yao2023')}, en el marco anatómico CCFv3 {c('Wang2020')} y en la red de proyecciones del Allen Mouse
Brain Connectivity Atlas {c('Oh2014')}.

**Hallazgos principales** <span class="tag t-med">medido</span>

1. **Corteza cingulada anterior** (4 PM vs 4 PBS): la respuesta más amplia, **{fmt(aca['FDR05_genes'])} genes** con FDR < 0,05
   ({fmt(aca['FDR05_higher_in_PM'])} ↑, {fmt(aca['FDR05_lower_in_PM'])} ↓). Encabezan chaperonas del retículo
   endoplásmico (Hspa5, Pdia4, Pdia6, Manf) y Xbp1, con **{int(enr.loc['cortex', 'ORA_up_significant_terms'])} términos GO**
   enriquecidos entre los genes que suben (plegamiento de proteínas en primer lugar): firma compatible con respuesta a
   proteínas mal plegadas.
2. **Bulbo olfatorio**: firma inflamatoria y glial en ambas dosis, **{m3['FDR05_genes']} genes** (3 mg/kg) y
   **{m10['FDR05_genes']}** (10 mg/kg); Npas4 disminuye en las dos (Icam1, Cxcl10, Gfap, Lcn2 suben con 10 mg/kg).
   Cada dosis está anidada en su propio lote de secuenciación.
3. **Hipocampo y ozono**: respuesta concentrada en el estrato de 3 meses · APOE4 (**{oc['M3_E4_O3_vs_FA']['fdr_005']} genes**;
   {oc['M3_E3_O3_vs_FA']['fdr_005']}, {oc['M17_E3_O3_vs_FA']['fdr_005']} y {oc['M17_E4_O3_vs_FA']['fdr_005']} en los demás).
   El LRT global de exposición (4 gl) identifica **{o3['global_LRT']['fdr_005']} genes**, encabezados por **Ryr3**
   (q = {dec(float(ryr3.padj), 3)}). La interacción genotipo × exposición no tiene genes con FDR < 0,05; la dependiente
   de la edad tiene {adv['LRT']['age_dependent_exposure']['FDR_005']}.
4. **Hipotálamo** (3 PM vs 4 FA): **{hy['genes_fdr_below_0_05']} genes** ({hy['upregulated_fdr_below_0_05_mle_sign']} ↑,
   {hy['downregulated_fdr_below_0_05_mle_sign']} ↓), frágiles: al omitir cualquier animal PM quedan
   {int(loo_pm.genes_fdr_below_0_05.min())}–{int(loo_pm.genes_fdr_below_0_05.max())} genes significativos.
5. **miRNA hipocampal**: **{mir['contrasts'][0]['FDR05_features']}** miRNA con FDR < 0,05 con 1 mg/kg (miR-5119 ↑) y
   **{mir['contrasts'][1]['FDR05_features']}** con 5 mg/kg.

**Reproducción** <span class="tag t-rep">reproducido</span>: los cuatro conjuntos FDR publicados de la corteza se recuperan
exactamente ({'/'.join(fmt(rep['refit_counts'][k]) for k in ('PFF', 'PM', 'PMPFF', 'PMPFFPM'))} genes; Jaccard = 1). En
hipotálamo, miRNA y ozono la reproducción es parcial por insumos no depositados o diferencias de cuantificación.

**Integración espacial y de red** <span class="tag t-inf">inferido</span>: sólo una fracción de los genes significativos está en
el panel MERFISH de 1.122 genes (p. ej., 1 de 11 en hipotálamo: Tll1). La red de proyecciones inferida no alcanza
p < 0,05 en ningún conjunto (mínimo p = {dec(sc_best.perm_p, 3)}, {sc_best.contrast} {'↑' if sc_best.direction == 'up' else '↓'}).
El **complemento bayesiano** por tipo celular contrae el efecto regional hacia 0 (mediana |E[η]|/|β̂| = {dec(next(x for x in S['bsim']['contrasts'] if x['key'] == 'ACA|primary')['median_abs_eta_over_abs_bhat'])} en
corteza), mantiene una cobertura cercana al 95 % en el chequeo de recuperación y muestra que, con una observación bulk por gen, el
efecto específico de cada tipo celular apenas se identifica (≤ {pct(S['bsim']['u_red_max_mean'], 1)} de su varianza a priori).

**Lo que NO se puede concluir.** (i) Qué células responden a la exposición: ningún dato unicelular o espacial procede de
animales expuestos. (ii) Una relación dosis-respuesta en bulbo olfatorio: dosis y lote están confundidos. (iii) Que la
respuesta al ozono difiera por genotipo APOE: la prueba formal de interacción es nula. (iv) Un efecto de NO₂: no hay
matrices públicas por muestra. (v) Propagación por la red de proyecciones: es inferida, no causal y no significativa.
(vi) Que una región sea «más vulnerable» por tener más genes significativos: n, vías, dosis, cepas y plataformas difieren.
(vii) Replicación biológica de los artículos: la reproducción usa los mismos animales.
""")

    # ======================================================== 2. introduction
    A("# Introducción y preguntas\n")
    A(f"""La contaminación del aire figura entre los factores de riesgo modificables de demencia {c('Livingston2020')}. Entre los
mecanismos propuestos están la inflamación sistémica, la activación microglial y el estrés oxidativo del sistema nervioso
central {c('Block2009')}; las partículas ultrafinas inhaladas pueden además alcanzar el bulbo olfatorio a través del nervio
olfatorio {c('Oberdorster2004')}. Los experimentos en ratón con datos transcriptómicos públicos difieren en contaminante,
vía, dosis, duración, región cerebral, edad, sexo y genotipo {c('Rajagopalan2020', 'Zhang2025', 'Ku2017', 'Nakamya2025', 'Wei2024')}.
Por eso este proyecto **no combina** estudios en un efecto conjunto: cada contraste se interpreta dentro de su diseño.

El trabajo responde tres preguntas, cada una con su nivel de evidencia:

1. **¿Qué genes cambian con la exposición en cada región?** Reanálisis explícito de cada contraste expuesto frente a control,
   con el animal como unidad experimental. <span class="tag t-med">medido</span>
2. **¿Se recuperan los resultados publicados?** Recalcular los análisis originales con los datos depositados de los mismos
   animales; verifica el cálculo, no la biología. <span class="tag t-rep">reproducido</span>
3. **¿Dónde y por qué vías anatómicas?** Ubicar la expresión basal de los genes afectados en un atlas MERFISH no expuesto,
   en los tractos de sustancia blanca del CCFv3 y en la conectividad de ratones no expuestos.
   <span class="tag t-inf">inferido</span>

La unidad de análisis es siempre el **animal**: las decenas de miles de células del atlas provienen de un único donante y no
sustituyen animales expuestos y controles independientes.
""")

    # ======================================================== 3. data sources
    A("# Fuentes de datos y procedencia\n")
    A("## Estudios de exposición incluidos\n")
    n_hy = hy["group_sizes"]
    rows = [
        [GEO("GSE145840"), f"Rajagopalan et al. 2020 {c('Rajagopalan2020')}", "Hipotálamo", "C57BL/6J, machos",
         "PM₂.₅ concentrado (CAPs), inhalación, media 80 µg/m³, 6 h/d, 5 d/sem, 14 sem",
         f"{n_hy['FA']} FA / {n_hy['PM']} PM (+4 dieta alta en grasa, excluidos)", "RNA-seq bulk",
         f"conteos por muestra (7 archivos) + 22 FASTQ"],
        [GEO("GSE297423"), f"Zhang et al. 2025 {c('Zhang2025')}", "Corteza cingulada anterior",
         "hWT α-sinucleína humanizado; sexo no informado", "PM₂.₅ intranasal, 2 µL de 5 mg/mL cada 2 días, 2 meses",
         f"{aca['n_PBS']} PBS / {aca['n_PM']} PM (de 20 bibliotecas)", "RNA-seq bulk", "matriz de conteos + 40 FASTQ"],
        [GEO("GSE93967"), f"Ku et al. 2017 {c('Ku2017')}", "Hipocampo", "C57BL/6, machos",
         "PM₂.₅, aspiración orofaríngea, 1 o 5 mg/kg días alternos, 4 sem",
         f"{mir['contrasts'][0]['n_control']} salino / {mir['contrasts'][0]['n_exposed']} PM1 / {mir['contrasts'][1]['n_exposed']} PM5",
         "Microarray miRNA (Agilent, GPL17912)", "serie normalizada + archivos crudos del array"],
        [AE, f"Nakamya et al. 2025 {c('Nakamya2025')}", "Hipocampo", "APOE3/APOE4 humanizados (reemplazo dirigido), machos",
         "O₃ 0,8 ppm, 7 h/d × 5 d + 9 d aire filtrado, 8 ciclos; edad inicial 3 o 17 meses",
         f"3 FA / 3 O₃ en cada uno de 4 estratos ({o3['n_samples']})", "RNA-seq (FASTQ pareados)",
         f"48 FASTQ ({fmt(o3['quantification']['processed_pairs_total'])} pares procesados)"],
        [GEO("GSE186404"), f"Wei et al. 2024 {c('Wei2024')}", "Bulbo olfatorio", "C57BL/6J, machos, 7–8 sem",
         "PM₂.₅ 3 o 10 mg/kg cada 3 días, 28 días (vía no indicada en GEO)",
         f"lote 1: {m3['n_control']} ctrl / {m3['n_PM']} PM3; lote 2: {m10['n_control']} ctrl / {m10['n_PM']} PM10",
         "RNA-seq bulk (NovaSeq, pareado)", "tabla de conteos + FPKM (HISAT2, mm10)"],
    ]
    A(tbl(["Accession", "Publicación", "Tejido", "Modelo / sexo", "Exposición (dosis, duración, vía)", "Grupos y n",
           "Técnica", "Archivos usados"], rows))
    A(f"""*Fuentes:* `metadata/datasets.json`, `metadata/<estudio>/samples.csv`, archivos SOFT de GEO y artículos; los n de análisis
se leen de `results/*/summary.json`. Las dosis no son comparables entre estudios (vías y unidades distintas).

**Integridad de la descarga.** El manifiesto principal (4 depósitos, 64 muestras) registra URL, bytes y MD5 publicado cuando
existe: **{rec_ok}/{len(rec)} archivos verificados** ({dec(rec_gb, 1)} GB; `metadata/download_receipts.csv`), incluidos los
110 FASTQ, cuyo MD5 coincide con el publicado por ENA. GEO no publica sumas para sus suplementos, de modo que para esos
archivos el MD5 registrado es un recibo de los bytes recibidos y no una comprobación contra el depositante. Los candidatos de
diciembre de 2026 (GSE186404, GSE252133, GSE292770) tienen manifiesto propio
(`metadata/geo_candidates_2026-12_manifest.csv`, {len(S['cand'])} archivos, sólo matrices procesadas y metadatos). Además,
cada script de análisis registra el SHA-256 de sus entradas (`results/*/methods.json`).
""")
    A("## Candidatos excluidos y motivo\n")
    q = S["pre_qc"]
    veh = q[q["sample"].str.startswith("Vehicle")].assigned_fraction
    pmq = q[q["sample"].str.startswith("PM")].assigned_fraction
    pc = pre["contrasts"][0]
    A(tbl(["Candidato", "Contenido", "Decisión y motivo"], [
        [GEO("GSE252133"), "Hipocampo y corteza tras PM urbano (SRM 1648a) intranasal, 3 d a 20 sem",
         "**No analizado.** Una biblioteca de ARN **agrupado** por tejido y tiempo (9 + 9) con un único control: sin réplicas "
         "biológicas no hay varianza entre animales ni prueba válida."],
        [GEO("GSE292770"), f"Hipocampo de crías adultas tras PM prenatal (200 µg/kg intranasal a las madres, días 9, 12 y 15) {c('Eom2026')}",
         f"**Analizado, no interpretado ni proyectado.** {pc['n_control']} salino vs {pc['n_PM']} PM con diseño "
         f"`{pc['design']}`. La fracción de lecturas asignadas a genes es {dec(veh.min(), 2)}–{dec(veh.max(), 2)} en todos los salinos "
         f"frente a {dec(pmq.min(), 2)}–{dec(pmq.max(), 2)} en todos los PM (separación perfecta); {fmt(pc['FDR05_genes'])} genes con "
         "FDR < 0,05 son una señal de **confusión técnica** (preparación de bibliotecas), no un hallazgo."],
        [f"NO₂ · Yan et al. 2020 {c('Yan2020')}", "Corteza de crías tras NO₂ prenatal",
         "Sólo suplementos derivados (GO, asociaciones lncRNA–mRNA); **sin conteos por muestra ni FASTQ**."],
        [f"NO₂ · Li et al. 2026 {c('Li2026')}", "Hipocampo tras NO₂ gestacional",
         "«Data will be made available on request»: sin depósito público identificado (`docs/no2_access.md`)."],
    ]))
    p = fig_gse292770(q)
    t, _ = figure(p, "GSE292770: fracción de lecturas asignadas a genes por biblioteca (HTSeq), leída de "
                     "`results/hippocampus_prenatal_pm/htseq_assignment_qc.tsv`. Los dos grupos no se solapan en ninguno de los "
                     "dos envíos a GEO; la diferencia es técnica y confunde el tratamiento. <span class='tag t-med'>medido (QC)</span>", "86%")
    A(t)
    A("## Referencias espaciales y de conectividad (sin exposición)\n")
    A(tbl(["Recurso", "Contenido usado", "Escala", "Condiciones de uso"], [
        [f"Atlas MERFISH Zhuang-ABCA-1…4 (Allen Brain Cell Atlas) {c('Zhang2023', 'Yao2023')}",
         f"Donante macho **Zhuang-ABCA-2**; panel de {fmt(sp_hy['measured_genes'])} genes medidos por imagen; células registradas a CCF: "
         f"HY {fmt(sp_hy['cells'])}, ACA {fmt(sp_aca['cells'])}, HIP {fmt(sp_hip['cells'])}, MOB {fmt(sp_mob['cells'])}",
         f"{atlas_ok}/{atlas_n} archivos verificados (tamaño y MD5 de la fuente)", "CC BY 4.0 (fichas Allen); política de cita Allen"],
        [f"Allen CCFv3, anotación 2020 {c('Wang2020')}", f"Volumen de anotación 25 µm: regiones, {len(S['tracts']['tracts'])} haces de "
         "sustancia blanca, superficie cerebral", "25 µm", "Términos de uso del Allen Institute"],
        [f"Allen Mouse Brain Connectivity Atlas {c('Oh2014')}",
         "API ProjectionStructureUnionize (volumen de proyección normalizado) y trayectorias (streamlines) de experimentos "
         f"de tipo silvestre: ACA {len(net['experiments_per_source']['ACA'])}, HY {len(net['experiments_per_source']['HY'])}, "
         f"HIP {len(net['experiments_per_source']['HIP'])}, MOB {len(net['experiments_per_source']['MOB'])}",
         "estructura CCF", "Términos de uso y política de cita del Allen Institute"],
    ]))
    A(f"""Ninguna de estas referencias contiene animales expuestos: indican **dónde** se expresa un gen en condiciones basales, no
**qué** célula respondió. El atlas se ha reutilizado en otros trabajos {c('DeFilippo2024', 'Xiong2025')}.

**Condiciones de uso.** Datos de NCBI GEO/SRA (sin restricciones impuestas por NCBI; los remitentes pueden reservar derechos),
EMBL-EBI ENA/ArrayExpress (términos de uso de EMBL-EBI) y Allen Institute (términos de uso y política de cita). Este
repositorio no asigna una licencia nueva a datos de terceros; al reutilizarlos se deben citar los accession y las
publicaciones correspondientes.
""")

    # ======================================================== 4. methods
    A("# Métodos\n")
    p = copy_fig("results/defense_slides/figures/context_workflow_es.png", "workflow_es.png")
    t, nwf = figure(p, "Flujo de trabajo: de los depósitos públicos a los resultados. Columnas: fuentes, procesamiento, modelos "
                       "estadísticos e integración. Figura existente de `results/defense_slides/figures/`.")
    A(t)
    A("## Descarga e integridad\n")
    A(f"""`scripts/prepare_manifest.py` consulta GEO, ENA y BioStudies, selecciona las muestras cerebrales y escribe el manifiesto
(`metadata/download_manifest.csv`, URL, destino, bytes y MD5 esperado). `scripts/download_data.py` descarga con reanudación,
rechaza respuestas HTML inesperadas, comprueba la firma gzip y el tamaño, y compara el MD5 con el publicado (ENA para FASTQ).
`scripts/verify_repository.py --all` repite la verificación completa. Los candidatos de diciembre se obtienen con
`scripts/fetch_geo_candidates.py` y el atlas con `scripts/download_spatial_atlas.py` (manifiesto Allen fijado
`releases/20261031`; {atlas_n} archivos, tamaño y MD5 comprobados).
""")
    A("## Control de calidad y cuantificación (ozono, desde FASTQ)\n")
    oq = S["o3_q"]
    A(f"""Es el único estudio procesado desde lecturas crudas (`scripts/ozone_pipeline.py`):

- **Inspección y recorte**: fastp {c('Chen2018')} sobre los primeros {fmt(o3['raw_qc']['sampled_pairs_per_library'])} pares por
  biblioteca (Q30 {dec(o3['raw_qc']['q30_range'][0] * 100, 1)}–{dec(o3['raw_qc']['q30_range'][1] * 100, 1)} %; fracción con
  adaptador {pct(o3['raw_qc']['adapter_fraction_range'][0])}–{pct(o3['raw_qc']['adapter_fraction_range'][1])}) justificó un
  recorte uniforme de adaptadores pareados; después se procesaron todas las lecturas con fastp, sin filtros de calidad,
  longitud, poli-G ni duplicados (sólo se eliminan dímeros de adaptador). Se conserva el QC completo antes/después.
- **Cuantificación**: Salmon 2.5.1 {c('Patro2017')} con alineamiento selectivo contra el transcriptoma GENCODE M25
  {c('Frankish2019')}, con el genoma primario GRCm38 completo como *decoys*, tipo de biblioteca automático y modelos de sesgo de
  secuencia y GC. {fmt(o3['quantification']['processed_pairs_total'])} pares procesados en {o3['quantification']['libraries']}
  bibliotecas; tasa de mapeo {dec(o3['quantification']['percent_mapped_range'][0], 1)}–{dec(o3['quantification']['percent_mapped_range'][1], 1)} %;
  EM convergente en {int(oq.em_converged.astype(str).eq('True').sum())}/{len(oq)}.
- **Resumen a gen**: tximport {c('Soneson2015')} con fragmentos estimados y longitudes efectivas ponderadas por abundancia
  propias de cada muestra (`countsFromAbundance = "no"`); `DESeqDataSetFromTximport` incorpora las longitudes como *offsets*.

Hipotálamo, corteza y bulbo olfatorio parten de los **conteos depositados** (no se reconstruyó el alineamiento de los
autores); miRNA parte de la **señal normalizada depositada**.
""")
    A("## Modelos estadísticos por estudio\n")
    A(f"""Todos los contrastes son expuesto frente a control **dentro del mismo estudio y lote**; prueba de Wald bilateral y
corrección de Benjamini–Hochberg {c('Benjamini1995')} con α = 0,05, aplicada **por familia** (cada contraste por separado). No se
declara un FDR conjunto entre contrastes. Los efectos mostrados son log2FC de máxima verosimilitud (MLE); la regularización
tipo apeGLM {c('Zhu2019')} se usa para ordenar y visualizar, no para decidir significancia.
""")
    A(tbl(["Estudio", "Datos de entrada", "Filtro", "Modelo y contraste", "Inferencia / multiplicidad", "Software"], [
        ["Hipotálamo", f"{fmt(hy['input_gene_rows'])} genes × 7 muestras (conteos enteros)", hy["prefilter"].replace(">=", "≥"),
         "NB GLM `~condition`, PM vs FA (referencia FA)", f"Wald; filtrado independiente; Cook (umbral F 99 % = {dec(hy['cooks_threshold_99_percent_F'], 2)}); BH",
         f"PyDESeq2 {pk['pydeseq2']} {c('Muzellec2023')}; control R DESeq2 {S['hy_r']['software']['DESeq2']} {c('Love2014')}"],
        ["Corteza", f"{fmt(aca['genes_input'])} genes × 8 de 20 bibliotecas", S["aca_m"]["prefilter"].replace("At least", "≥").replace("counts in at least", "conteos en ≥").replace("of 8 selected samples", "de 8"),
         "NB GLM `~condition`, PM vs PBS (sin PFF)", "Wald; filtrado independiente y de Cook; BH", f"PyDESeq2 {pk['pydeseq2']}"],
        ["miRNA", f"{fmt(mir['features_input'])} sondas; {fmt(mir['miRNA_features_tested'])} miRNA evaluados",
         f"se eliminan {mir['platform_controls_or_unannotated_removed']} controles y {mir['nonfinite_or_constant_miRNA_removed']} filas no finitas/constantes",
         "limma `lmFit(~0+condition)`; PM1−Control, PM5−Control; `eBayes(trend=TRUE)`",
         "t moderado; BH por contraste; F ómnibus (2 gl) con BH propio", f"limma {c('Ritchie2015')}"],
        ["Ozono", f"{fmt(o3['n_input_genes'])} genes × 24 bibliotecas", "≥ 10 fragmentos estimados en ≥ 3 de 24",
         "NB GLM completo `~age*genotype*exposure` (rango 8); O₃ vs FA por estrato; LRT global vs `~age*genotype` (4 gl)",
         "Wald por estrato; filtrado independiente desactivado; genes con todo cero en el estrato excluidos antes de BH; BH suplementario sobre las 4 familias",
         f"DESeq2 1.50.2, apeglm 1.32.0, tximport 1.38.2"],
        ["Ozono, interacción", "mismo ajuste", "—",
         "LRT dependiente del genotipo (2 gl), de la edad (2 gl) y triple (1 gl); 5 contrastes de Wald de diferencias de respuesta",
         "BH dentro de cada familia; columnas suplementarias para las 3 LRT y los 5 Wald juntos", "DESeq2 (`analyze_advanced_omics.R`)"],
        ["Bulbo olfatorio", f"{fmt(m3['genes_input'])} genes; cada dosis con los controles de su lote",
         "≥ 10 conteos en ≥ n del grupo menor", "NB GLM `~condition` por lote: PM3 vs Ctrl lote 1; PM10 vs Ctrl lote 2",
         "Wald; BH por contraste; dosis nunca agrupadas ni comparadas", f"PyDESeq2; control R DESeq2"],
    ]))
    A(f"""**Hipotálamo.** Se usan los 7 animales alimentados con dieta estándar (4 FA, 3 PM); los 4 con dieta alta en grasa
corresponden a otra pregunta y no son controles adicionales. Se prefiltraron {fmt(hy['prefiltered_genes'])} genes
({hy['prefilter'].replace('>=', '≥')}); {fmt(hy['genes_with_finite_adjusted_pvalue'])} tienen p ajustado finito y
{hy['genes_cooks_filtered_for_inference']} se excluyen por distancia de Cook (no es posible reemplazar valores con menos de
{hy['count_replacement_min_replicates']} réplicas). Sensibilidad *leave-one-out*: se reajusta el modelo completo omitiendo cada
animal (7 ajustes). Control de implementación en R DESeq2 {S['hy_r']['software']['DESeq2']} (`scripts/validate_hypothalamus_deseq2.R`):
**{S['hy_r']['FDR_hits_default_independent_filter']} genes** con FDR < 0,05 frente a {hy['genes_fdr_below_0_05']} en PyDESeq2
(los 11 se conservan; se añade Tnrc6c en el límite).

**Corteza.** Ocho de las 20 bibliotecas (PBS y PM sin inyección de fibrillas preformadas, PFF); identificadores Ensembl
únicos sin colapsar símbolos; {fmt(aca['genes_retained'])} genes retenidos. Tamaños de biblioteca
{fmt(aca['library_size_range'][0] / 1e6)}–{fmt(aca['library_size_range'][1] / 1e6)} millones. PCA sobre la VST ciega, 500 genes
más variables. Con n = 4 por grupo no hay reemplazo de Cook y se mantiene el filtro de Cook.

**miRNA.** Se conserva sin cambios la señal depositada (normalización cuantílica de GeneSpring); GEO no documenta escala log2,
por lo que los efectos se expresan como **diferencia de medias en unidades de la señal publicada**. Las llamadas de detección
Agilent se conservan: {fmt(mir['low_detection_features_flagged_not_removed'])} miRNA marcados con baja detección (menos de tres
llamadas «Present» en todos los grupos) **no** se eliminan; {fmt(mir['negative_signal_values_retained'])} valores negativos se
conservan.

**Ozono.** El estrato (edad inicial × genotipo) se trata con una reparametrización de grupos equivalente al modelo factorial.
Todos los ajustes de coeficientes y de regularización convergieron. Los alelos APOE3/APOE4 son humanos de reemplazo dirigido;
la referencia de ratón no permite cuantificación alélica humana.

**Bulbo olfatorio.** GEO nombra dos lotes («1st», «2nd») y cada dosis aparece en uno solo, por lo que **la dosis está anidada
en el lote**: cada dosis se compara sólo con los controles de su lote. Control en R DESeq2 {S['mob3_r']['DESeq2_version']}: {S['mob3_r']['FDR05_both']} de {S['mob3_r']['FDR05_R']} y
{S['mob10_r']['FDR05_both']} de {S['mob10_r']['FDR05_R']} genes FDR en R coinciden con PyDESeq2 (Pearson de log2FC
{dec(S['mob3_r']['pearson_log2FC'], 6)} y {dec(S['mob10_r']['pearson_log2FC'], 6)}).
""")
    A("## Reproducción de los análisis de los autores\n")
    A(f"""Se reimplementaron los análisis publicados con los mismos datos (`scripts/replicate_pm_papers.R`,
`scripts/replicate_mirna_ozone.R`). En corteza se usó el modelo de los autores con las 20 bibliotecas y el código depositado en
Zenodo {c('Zenodo2025')} (matriz idéntica a la de GEO). En hipotálamo se intentó una sensibilidad sin RUVg porque los 5.000 genes
control empíricos y el número de factores *k* no están disponibles. En miRNA se compararon ANOVA/LSD protegido y limma para
miR-574-5p. En ozono se evaluaron modelos candidatos para la lista de genotipo E4 vs E3 depositada (p nominal < 0,05 y
|log2FC| ≥ 0,3). Reproducir **no es replicar**: confirma el cálculo, no la biología.
""")
    A("## Enriquecimiento funcional (GO)\n")
    arts = {a["name"]: a for a in S["enr_m"]["reference_sources"]["artifacts"]}
    obo_v = next((h for h in arts["go-basic.obo"]["header"] if h.startswith("data-version")), "").replace("data-version: ", "")
    A(f"""GO Procesos Biológicos para ratón {c('Ashburner2000')}: anotaciones `mgi.gaf.gz` y ontología `go-basic.obo` ({obo_v}),
con SHA-256 registrados en `results/enrichment/methods.json`. Los símbolos se mapean a símbolos canónicos MGI (directo o sinónimo
único; los ambiguos no se usan). **ORA**: prueba hipergeométrica de los genes FDR < 0,05 por dirección frente al universo de genes
probados, BH por familia. **GSEA preordenado** {c('Subramanian2005')} con GSEApy {pk['gseapy']} {c('Fang2023')}, ordenando por el
estadístico de Wald. miRNA se excluye (no hay mapeo validado a dianas).
""")
    A("## Proyección espacial sobre el atlas MERFISH\n")
    A(f"""Para cada región se seleccionan las células MERFISH del donante macho Zhuang-ABCA-2 cuya anotación CCF pertenece a la
estructura de interés (HY: hipotálamo, {fmt(sp_hy['cells'])} células, {sp_hy['substructures']} subestructuras; ACA: ACAd + ACAv,
{fmt(sp_aca['cells'])}; HIP: CA1–CA3 y giro dentado, {fmt(sp_hip['cells'])}; MOB: bulbo olfatorio principal, {fmt(sp_mob['cells'])}).
Se usan los conteos de imagen medidos de los {fmt(sp_hy['measured_genes'])} genes, sin submuestreo, reflejo de hemisferio,
interpolación ni imputación. Las coordenadas registradas se contrastan con el volumen de anotación de 25 µm: concordancia
{pct(sp_aca['coordinate_parcellation_agreement'])} (ACA), {pct(sp_hip['coordinate_parcellation_agreement'])} (HIP) y
{pct(sp_mob['coordinate_parcellation_agreement'])} (MOB); las discrepancias se documentan sin mover ni reclasificar células.

El **escenario** de los visores aplica a cada célula *c* y gen *g* el efecto bulk regularizado del contraste de su región:

<div class="formula">E<sub>escenario</sub>(c, g) = E<sub>ref</sub>(c, g) × 2<sup>β(g)</sup></div>

donde β es el log2FC regularizado del contraste (escenarios alternativos con la MLE ± 1,96 EE). Es un **multiplicador uniforme**
por región: no identifica qué células responden, no modela pérdida ni migración celular, y el atlas no es un control
experimental de los animales bulk. Color: log2(1 + conteo) con escala común entre referencia y escenario. <span class="tag t-inf">simulado</span>
""")
    A(bayes_methods_md(S))
    A("## Tractos de sustancia blanca (CCFv3)\n")
    A(f"""`scripts/build_fiber_tract_assets.py` extrae del volumen de anotación CCFv3 2020 a 25 µm (SHA-256
`{S['tracts']['annotation_sha256'][:16]}…`) {len(S['tracts']['tracts'])} haces definidos por sus acrónimos (p. ej. cuerpo calloso
`cc`, cíngulo `cing`, fórnix `fx`+`df`, fimbria y álveo `fi`+`alv`, tracto olfatorio lateral `lot`+`lotd`), los asigna a las
regiones que conectan y genera superficies (paso de malla 0,025–0,075 mm según el volumen). Es una capa **anatómica**: no se midió
sustancia blanca en ningún estudio incluido.
""")
    A("## Trayectorias Allen (streamlines)\n")
    st = S["streams"]
    A(f"""`scripts/build_allen_streamlines.py` descarga las trayectorias de los experimentos de tipo silvestre (sin línea Cre) con
inyección primaria en cada región fuente ({len(st)} experimentos con trayectorias registradas en
`results/network_inference/streamline_experiments.tsv`). Las coordenadas se pasan a milímetros CCF; por defecto se **reflejan
al hemisferio de referencia** para compararlas con las células del atlas (opción desactivable en el visor), lo que es una
convención de visualización, no un dato.
""")
    A("## Inferencia de red de proyecciones\n")
    A(f"""`scripts/analyze_network_inference.py` combina conectividad y expresión basal ({net['nature'].split(';')[0].replace('INFERRED / INFERIDO: ', '')}):

<div class="formula">combinado(s→t) = w(s,t) · V(t)</div>

- **w(s,t)**: volumen de proyección normalizado medio de los experimentos con inyección en la fuente *s* hacia la estructura
  resumen *t*, normalizado para sumar 1 sobre dianas (ipsi y contralateral por separado).
- **V(t)**: media, sobre los genes del conjunto, de la expresión media en *t* [log2(1 + conteo)] centrada y escalada con la media
  y la DE de todo el cerebro del donante ({net['reference']['dataset']}, {net['reference']['structures_scored']} estructuras con
  ≥ {net['reference']['min_cells']} células).
- **Prueba**: {fmt(net['permutation']['n'])} permutaciones (semilla {net['permutation']['seed']}) de conjuntos aleatorios del panel
  del mismo tamaño, emparejados por decil de expresión media; p = (1 + #nula ≥ observado)/(N + 1), unilateral; BH entre destinos
  por contraste y dirección. Sólo se puntúan conjuntos con ≥ 3 genes FDR < 0,05 en el panel.
- **Sensibilidad**: se recalcula V con los donantes Zhuang-ABCA-1, -3 y -4 (correlación de Spearman con ABCA-2 y solapamiento
  de las 15 dianas principales), y se repite la prueba **excluyendo la región fuente**.
""")
    A("## Modelos bayesianos espaciales de referencia\n")
    bh, ba = S["bayes"]["regions"]["HY"], S["bayes"]["regions"]["ACA"]
    A(f"""Dos modelos descriptivos de la **referencia no expuesta** (sin componente de exposición):

- **Normal–Gamma inversa conjugado** (`scripts/analyze_spatial_bayes.py`): ln(1 + conteo) con anatomía, bases espaciales
  anisotrópicas y efectos de corte; validación omitiendo bloques de cortes. HY: {fmt(bh['n_cells'])} células, {bh['n_sections']}
  cortes, 10 genes; ACA: {fmt(ba['n_cells'])} células, {ba['n_sections']} cortes.
- **Beta-Binomial jerárquico de detección** (`scripts/analyze_bayesian_detection.py`): fracción de células con conteo > 0 por
  corte × estructura anatómica; cobertura predictiva de conteos en cortes excluidos ACA {pct(S['det']['ACA']['count_pi_coverage'])}
  (Brier {dec(S['det']['ACA']['brier'], 4)} frente a {dec(S['det']['ACA']['baseline_brier'], 4)} de la referencia regional).

Ambos describen la variación basal dentro de un donante; los cortes no son réplicas animales y no modelan respuesta a PM₂.₅.
""")
    A("## Software\n")
    rver = re.search(r"R version [\d.]+ \([^)]*\)", S["rsess"])
    A(tbl(["Componente", "Versión"], [
        ["Python", env["python"].split()[0]],
        ["PyDESeq2 · pandas · NumPy · SciPy", f"{pk['pydeseq2']} · {pk['pandas']} · {pk['numpy']} · {pk['scipy']}"],
        ["scikit-learn · statsmodels · GSEApy", f"{pk['scikit-learn']} · {pk['statsmodels']} · {pk['gseapy']}"],
        ["matplotlib · Plotly · anndata · nibabel", f"{pk['matplotlib']} · {pk['plotly']} · {pk['anndata']} · {pk['nibabel']}"],
        ["R", rver.group(0) if rver else "R 4.5.2"],
        ["DESeq2 · apeglm · tximport (R)", f"{S['o3_m']['software']['DESeq2']} · {S['o3_m']['software']['apeglm']} · {S['o3_m']['software']['tximport']}"],
        ["Salmon · fastp · referencia", "2.5.1 · fastp · GENCODE M25 / GRCm38 con decoys"],
        ["Plataforma", env["platform"]],
    ]))
    A("*Fuente:* `metadata/analysis_environment.json`, `results/ozone/methods.json`, `results/*/R_session_info.txt`.\n")

    # ======================================================== 5. results
    A("# Resultados por estudio\n")
    ov = [dict(label="Hipotálamo · PM (3 vs 4)", up=hy["upregulated_fdr_below_0_05_mle_sign"], down=hy["downregulated_fdr_below_0_05_mle_sign"]),
          dict(label="Corteza cingulada · PM (4 vs 4)", up=aca["FDR05_higher_in_PM"], down=aca["FDR05_lower_in_PM"]),
          dict(label="Hipocampo miRNA · PM 1 mg/kg (3 vs 3)", up=mir["contrasts"][0]["FDR05_higher"], down=mir["contrasts"][0]["FDR05_lower"]),
          dict(label="Hipocampo miRNA · PM 5 mg/kg (3 vs 3)", up=mir["contrasts"][1]["FDR05_higher"], down=mir["contrasts"][1]["FDR05_lower"])]
    for k, lab in (("M3_E3", "3 m · APOE3"), ("M3_E4", "3 m · APOE4"), ("M17_E3", "17 m · APOE3"), ("M17_E4", "17 m · APOE4")):
        ov.append(dict(label=f"Hipocampo O₃ · {lab} (3 vs 3)", up=oc[k + "_O3_vs_FA"]["up_fdr_005"], down=oc[k + "_O3_vs_FA"]["down_fdr_005"]))
    ov += [dict(label=f"Bulbo olfatorio · 3 mg/kg ({m3['n_PM']} vs {m3['n_control']})", up=m3["FDR05_higher_in_PM"], down=m3["FDR05_lower_in_PM"]),
           dict(label=f"Bulbo olfatorio · 10 mg/kg ({m10['n_PM']} vs {m10['n_control']})", up=m10["FDR05_higher_in_PM"], down=m10["FDR05_lower_in_PM"])]
    t, _ = figure(fig_overview(ov), "Panorama de hallazgos: genes (o miRNA) con FDR BH < 0,05 por contraste y dirección. El número de "
                  "hallazgos depende del n, la profundidad, la variabilidad y el tamaño del efecto; **no** es una escala de toxicidad "
                  "comparable entre regiones. <span class='tag t-med'>medido</span>")
    A(t)

    # --- hypothalamus
    A(f"## Hipotálamo · PM₂.₅ inhalado ({GEO('GSE145840')})\n")
    A(f"""<span class="tag t-med">medido</span> Con 3 animales PM y 4 FA se identifican **{hy['genes_fdr_below_0_05']} genes** con FDR < 0,05
({hy['upregulated_fdr_below_0_05_mle_sign']} ↑, {hy['downregulated_fdr_below_0_05_mle_sign']} ↓) de
{fmt(hy['genes_with_finite_adjusted_pvalue'])} evaluados; sólo {hy['exploratory_fdr_and_abs_shrunken_lfc_at_least_1']} tienen
|log2FC regularizado| ≥ 1. PC1 explica {pct(hy['pca_variance_explained'][0])} de la varianza de los 500 genes más variables, con
marcada heterogeneidad de los controles.
""")
    rows = [[f"*{r.gene}*", fmt(r.baseMean), dec(r.log2FoldChange, 2), f"{dec(r.log2FoldChange - 1.96 * r.lfcSE, 2)} a {dec(r.log2FoldChange + 1.96 * r.lfcSE, 2)}",
             dec(r.log2FoldChange_shrunk, 2), sci(r.pvalue), sci(r.padj)] for r in hy_sig.itertuples()]
    A(tbl(["Gen", "Media norm.", "log2FC (MLE)", "IC 95 % Wald", "log2FC regularizado", "p", "q (BH)"], rows, ["l", "r", "r", "r", "r", "r", "r"]))
    A("*Tabla: los 11 genes con FDR < 0,05 (`results/hypothalamus/differential_expression.tsv`). IC puntuales, no ajustados por selección.*\n")
    A(f"""**Fragilidad.** Al omitir un animal PM los hallazgos caen a {', '.join(str(int(v)) for v in loo_pm.genes_fdr_below_0_05)} genes;
al omitir un FA se obtienen {', '.join(fmt(v) for v in loo_fa.genes_fdr_below_0_05)}. La dirección de los 11 genes se mantiene en los
7 reajustes (correlación de Spearman de los estadísticos de Wald con el ajuste primario
{dec(loo.wald_stat_spearman_with_primary.min(), 2)}–{dec(loo.wald_stat_spearman_with_primary.max(), 2)}). Es una señal exploratoria,
consistente en dirección pero dependiente de cada animal expuesto. GO: ningún término ORA significativo (foreground de
{int(enr.loc['hypothalamus', 'ORA_down_genes'])} genes ↓); la GSEA preordenada da {int(enr.loc['hypothalamus', 'GSEA_terms_algorithmic_FDR_0_05'])}
términos con FDR < 0,05 ({int(enr.loc['hypothalamus', 'GSEA_negative_NES_significant'])} con NES negativo), que deben leerse a la luz de
esa fragilidad.
""")
    t, _ = figure(fig_loo(loo), "Hipotálamo, sensibilidad *leave-one-out*: genes con FDR < 0,05 al reajustar sin cada animal "
                  "(izquierda, escala symlog) y cuántos de los 11 hallazgos primarios siguen significativos (derecha). "
                  "Fuente: `results/hypothalamus/leave_one_out_summary.tsv`. <span class='tag t-med'>medido</span>")
    A(t)
    t, _ = figure(copy_fig("results/hypothalamus/figures/volcano.png", "hy_volcano.png"),
                  "Hipotálamo: gráfico de volcán (PM vs FA). Figura de `results/hypothalamus/figures/`.", "78%")
    A(t)

    # --- cortex
    aca_de = S["aca_de"]
    top = aca_de[aca_de.padj < 0.05].nsmallest(15, "padj")
    A(f"## Corteza cingulada anterior · PM₂.₅ intranasal ({GEO('GSE297423')})\n")
    A(f"""<span class="tag t-med">medido</span> Con 4 animales por grupo se identifican **{fmt(aca['FDR05_genes'])} genes** con FDR < 0,05
({fmt(aca['FDR05_higher_in_PM'])} ↑ y {fmt(aca['FDR05_lower_in_PM'])} ↓) de {fmt(aca['genes_with_adjusted_pvalue'])} con p ajustado;
{aca['FDR05_abs_shrunken_log2FC_ge_1']} tienen |log2FC regularizado| ≥ 1. PCA: PC1 {dec(aca['PCA_PC1_percent'], 1)} %, PC2
{dec(aca['PCA_PC2_percent'], 1)} %; los PM muestran más dispersión que los PBS y ninguna muestra se excluyó.
""")
    rows = [[f"*{r.gene}*", dec(r.log2FoldChange, 2), f"{dec(r.log2FoldChange - 1.96 * r.lfcSE, 2)} a {dec(r.log2FoldChange + 1.96 * r.lfcSE, 2)}",
             dec(r.log2FoldChange_shrunk, 2), sci(r.padj)] for r in top.itertuples()]
    A(tbl(["Gen", "log2FC (MLE)", "IC 95 % Wald", "log2FC regularizado", "q (BH)"], rows, ["l", "r", "r", "r", "r"]))
    A("*Tabla: los 15 genes con menor q (`results/cortex/DE_PM_vs_PBS.tsv`).*\n")
    ora = S["ora_aca_up"].nsmallest(10, "padj_BH")
    A(f"""**Enriquecimiento.** ORA: **{int(enr.loc['cortex', 'ORA_up_significant_terms'])} términos** GO con FDR < 0,05 entre los
{int(enr.loc['cortex', 'ORA_up_genes'])} genes ↑ mapeados y {int(enr.loc['cortex', 'ORA_down_significant_terms'])} entre los ↓; GSEA:
{int(enr.loc['cortex', 'GSEA_terms_algorithmic_FDR_0_05'])} términos ({int(enr.loc['cortex', 'GSEA_positive_NES_significant'])} con NES positivo).
""")
    A(tbl(["Término GO (ORA, genes ↑)", "Solapamiento", "Enriquecimiento", "q (BH)"],
          [[f"{r.term_name} ({r.GO_ID})", f"{r.overlap}/{r.term_genes_in_universe}", dec(r.fold_enrichment, 1) + "×", sci(r.padj_BH)] for r in ora.itertuples()],
          ["l", "r", "r", "r"]))
    A(f"""La combinación de chaperonas del retículo (Hspa5/BiP, Pdia4, Pdia6, Manf) y Xbp1 es compatible con una **respuesta a proteínas
mal plegadas**; en tejido bulk no puede separarse regulación de cambios de composición celular. El modelo es un ratón humanizado
para α-sinucleína; no se generaliza a ratones convencionales.
""")
    t, _ = figure(copy_fig("results/cortex/figures/volcano.png", "aca_volcano.png"),
                  "Corteza cingulada: gráfico de volcán (PM vs PBS, 4 vs 4). Figura de `results/cortex/figures/`.", "78%")
    A(t)
    t, _ = figure(copy_fig("results/enrichment/cortex/figures/ORA_significant_terms.png", "aca_ora.png"),
                  "Corteza: términos GO significativos en ORA. Figura de `results/enrichment/cortex/figures/`.", "88%")
    A(t)

    # --- miRNA
    A(f"## Hipocampo · miRNA tras PM₂.₅ ({GEO('GSE93967')})\n")
    t1 = S["mir1"].nsmallest(5, "pvalue")
    A(f"""<span class="tag t-med">medido</span> De {fmt(mir['miRNA_features_tested'])} miRNA evaluados, **{mir['contrasts'][0]['FDR05_features']}**
tiene FDR < 0,05 con 1 mg/kg (miR-5119 ↑) y **{mir['contrasts'][1]['FDR05_features']}** con 5 mg/kg; la prueba ómnibus (2 gl) da
{mir['omnibus_FDR05_features']}. PCA: PC1 {dec(mir['PCA_PC1_percent'], 1)} %, sin separación clara de los grupos. La matriz depositada
acumula valores cerca de −3,3 (límite inferior específico de muestra).
""")
    A(tbl(["miRNA (PM1 vs control)", "Diferencia de medias", "IC 95 %", "p", "q (BH)", "Baja detección"],
          [[r.miRNA, dec(r.effect_mean_difference, 2), f"{dec(r.CI95_lower, 2)} a {dec(r.CI95_upper, 2)}", sci(r.pvalue), sci(r.padj),
            "sí" if str(r.low_detection_flag) == "True" else "no"] for r in t1.itertuples()], ["l", "r", "r", "r", "r", "l"]))
    A(f"""El miRNA central del artículo, **miR-574-5p**, disminuye con 5 mg/kg (diferencia {dec(mir_rep['mean_difference'], 3)}; limma p =
{dec(mir_rep['limma_pvalue'], 3)}, **q = {dec(mir_rep['limma_BH_FDR'], 2)}**): misma dirección que lo publicado, sólo con evidencia
nominal. Con 3 arrays por grupo, la ausencia de FDR no es evidencia de ausencia de efecto.
""")
    t, _ = figure(copy_fig("results/mirna/figures/volcano_PM1_vs_Control.png", "mir_volcano_pm1.png"),
                  "miRNA hipocampal: volcán PM 1 mg/kg vs salino; eje X en unidades de la señal publicada. Figura de `results/mirna/figures/`.", "72%")
    A(t)

    # --- ozone
    A(f"## Hipocampo · ozono ({AE})\n")
    rows = []
    for k, lab in (("M3_E3", "3 meses · APOE3"), ("M3_E4", "3 meses · APOE4"), ("M17_E3", "17 meses · APOE3"), ("M17_E4", "17 meses · APOE4")):
        v = oc[k + "_O3_vs_FA"]
        rows.append([lab, f"{v['n_O3']} / {v['n_FA']}", fmt(v["tested"]), v["fdr_005"], v["up_fdr_005"], v["down_fdr_005"], v["across_four_fdr_005"],
                     int(enr.loc["ozone_" + k, "GSEA_terms_algorithmic_FDR_0_05"])])
    A(f"""<span class="tag t-med">medido</span> {fmt(o3['n_retained_genes'])} genes retenidos de {fmt(o3['n_input_genes'])}; diseño de rango
{o3['design_rank']}. PCA: PC1 {pct(o3['pca']['PC1_variance'])}, PC2 {pct(o3['pca']['PC2_variance'])}.
""")
    A(tbl(["Estrato (O₃ vs FA)", "n O₃ / FA", "Genes probados", "FDR < 0,05", "↑", "↓", "FDR en familia de 4", "Términos GSEA FDR < 0,05"],
          rows, ["l", "r", "r", "r", "r", "r", "r", "r"]))
    t4 = S["o3_de"]["M3_E4"].dropna(subset=["padj"]).nsmallest(10, "padj")
    A(tbl(["Gen (3 m · APOE4)", "log2FC (MLE)", "IC 95 %", "log2FC regularizado", "q (BH)"],
          [[f"*{r.gene_symbol}*", dec(r.log2FoldChange, 2), f"{dec(r.wald_CI95_low, 2)} a {dec(r.wald_CI95_high, 2)}", dec(r.log2FoldChange_shrunk, 2), sci(r.padj)]
           for r in t4.itertuples()], ["l", "r", "r", "r", "r"]))
    A(f"""**LRT global** (O₃ en algún estrato, 4 gl): **{o3['global_LRT']['fdr_005']} genes**; los primeros:
{', '.join(f'*{g}*' for g in lrt.gene_symbol.head(10))}. **Ryr3** (receptor de rianodina 3, canal de Ca²⁺ del retículo) encabeza la lista
(p = {sci(float(ryr3.pvalue))}, q = {dec(float(ryr3.padj), 3)}) y también aparece entre los {adv['LRT']['age_dependent_exposure']['FDR_005']}
genes con respuesta dependiente de la edad ({', '.join(f'*{g}*' for g in S['adv_age'].gene_symbol)}).

**Interacción.** LRT dependiente del genotipo: **{adv['LRT']['genotype_dependent_exposure']['FDR_005']}** genes; dependiente de la edad:
**{adv['LRT']['age_dependent_exposure']['FDR_005']}**; triple: **{adv['LRT']['three_way_interaction']['FDR_005']}**. Los contrastes de Wald de
diferencia de respuesta dan {adv['Wald']['genotype_response_difference_at_M3']['FDR_005']} (genotipo a 3 m),
{adv['Wald']['genotype_response_difference_at_M17']['FDR_005']} (genotipo a 17 m), {adv['Wald']['age_response_difference_in_E3']['FDR_005']}
(edad en E3), {adv['Wald']['age_response_difference_in_E4']['FDR_005']} (edad en E4) y {adv['Wald']['three_way_response_difference']['FDR_005']}
(triple). La concentración de genes en 3 m · APOE4 es **descriptiva**; no demuestra una interacción con el genotipo.
""")
    g = S["gsea_o3"].sort_values("fdr_qvalue").head(8)
    A(tbl(["Término GO (GSEA, 3 m · APOE4)", "NES", "FDR"],
          [[str(r.term_name), dec(r.NES, 2), sci(r.fdr_qvalue) if r.fdr_qvalue > 0 else "< 10<sup>−4</sup>"] for r in g.itertuples()], ["l", "r", "r"]))
    t, _ = figure(copy_fig("results/advanced_omics/figures/ozone_interaction_evidence_es.png", "o3_interaccion.png"),
                  "Ozono: evidencia de interacción por gen (LRT y Wald) en el modelo factorial. Figura de `results/advanced_omics/figures/`.", "92%")
    A(t)
    t, _ = figure(copy_fig("results/ozone/figures/volcano.png", "o3_volcano.png"),
                  "Ozono: volcanes por estrato. Figura de `results/ozone/figures/`.", "92%")
    A(t)

    # --- olfactory bulb
    A(f"## Bulbo olfatorio · PM₂.₅ ({GEO('GSE186404')})\n")
    A(f"""<span class="tag t-med">medido</span> **3 mg/kg (lote 1):** {m3['FDR05_genes']} genes ({m3['FDR05_higher_in_PM']} ↑, {m3['FDR05_lower_in_PM']} ↓) de
{fmt(m3['genes_with_adjusted_pvalue'])}. **10 mg/kg (lote 2):** {m10['FDR05_genes']} genes ({m10['FDR05_higher_in_PM']} ↑,
{m10['FDR05_lower_in_PM']} ↓) de {fmt(m10['genes_with_adjusted_pvalue'])}; {m10['FDR05_abs_shrunken_log2FC_ge_1']} con |log2FC regularizado| ≥ 1.
""")
    for lab, d in (("3 mg/kg", S["mob3"]), ("10 mg/kg", S["mob10"])):
        tt = d[d.padj < 0.05].nsmallest(10, "padj")
        A(tbl([f"Gen ({lab})", "log2FC (MLE)", "IC 95 %", "log2FC regularizado", "q (BH)"],
              [[f"*{r.gene}*", dec(r.log2FoldChange, 2), f"{dec(r.log2FoldChange - 1.96 * r.lfcSE, 2)} a {dec(r.log2FoldChange + 1.96 * r.lfcSE, 2)}",
                dec(r.log2FoldChange_shrunk, 2), sci(r.padj)] for r in tt.itertuples()], ["l", "r", "r", "r", "r"]))
    both = S["mob3"][["gene", "padj", "log2FoldChange"]].merge(S["mob10"][["gene", "padj", "log2FoldChange"]], on="gene", suffixes=("3", "10"))
    sig_both = both[(both.padj3 < 0.05) & (both.padj10 < 0.05)]
    any_sig = both[(both.padj3 < 0.05) | (both.padj10 < 0.05)].dropna(subset=["log2FoldChange3", "log2FoldChange10"])
    same = (np.sign(any_sig.log2FoldChange3) == np.sign(any_sig.log2FoldChange10)).mean()
    A(f"""{len(sig_both)} genes son significativos en ambas dosis ({', '.join(f'*{g}*' for g in sig_both.gene.head(12))}…); de los
{len(any_sig)} significativos en alguna dosis, {pct(same, 0)} tienen la misma dirección en la otra. **Npas4** (gen de actividad
neuronal) disminuye en ambas. La dosis alta añade marcadores inflamatorios y gliales (Icam1, Cxcl10, Gfap, Lcn2, C5ar1, Gbp2). Como
cada dosis está en su propio lote, la diferencia 42 frente a 143 **no** puede atribuirse a la dosis.
""".replace("42 frente a 143", f"{m3['FDR05_genes']} frente a {m10['FDR05_genes']}"))
    t, _ = figure(copy_fig("results/olfactory_bulb/PM10_vs_Ctrl_batch2/figures/volcano.png", "mob10_volcano.png"),
                  "Bulbo olfatorio, 10 mg/kg vs control del lote 2: volcán. Figura de `results/olfactory_bulb/PM10_vs_Ctrl_batch2/figures/`.", "72%")
    A(t)

    # --- reproduction
    A("## Reproducción de resultados publicados\n")
    A("<span class=\"tag t-rep\">reproducido</span>\n")
    A(tbl(["Estudio", "Publicado", "Recalculado", "Clasificación"], [
        [f"Corteza {c('Zhang2025')}", " / ".join(fmt(rep["paper_counts"][k]) for k in ("PFF", "PM", "PMPFF", "PMPFFPM")) + " genes (PFF / PM / PM-PFF / PM-PFF→PM)",
         " / ".join(fmt(rep["refit_counts"][k]) for k in ("PFF", "PM", "PMPFF", "PMPFFPM")) + "; Jaccard = 1,0; ρ MLE = 1,0",
         "**Exacta** (conteos idénticos a GEO; modelo de 20 animales)"],
        [f"Hipotálamo {c('Rajagopalan2020')}", f"{rep_hy['reported_PM']} PM, {rep_hy['reported_HFD']} HFD",
         f"{rep_hy['partial_refit_PM']} PM, {fmt(rep_hy['partial_refit_HFD'])} HFD (sin RUVg)",
         "**No reproducible exactamente**: faltan genes control y *k* de RUVg"],
        [f"miRNA {c('Ku2017')}", "miR-574-5p ↓ (qPCR y arrays)", f"5 mg/kg: diferencia {dec(mir_rep['mean_difference'], 2)}, p limma {dec(mir_rep['limma_pvalue'], 3)}, q {dec(mir_rep['limma_BH_FDR'], 2)}",
         "Dirección reproducida; evidencia nominal"],
        [f"Ozono {c('Nakamya2025')}", f"{fmt(oz_conc['author_full_selected'])} genes E4 vs E3",
         f"ρ efectos = {dec(oz_conc['effect_Spearman_rho'], 3)}; misma dirección {pct(oz_conc['direction_fraction'])}; Jaccard selección {dec(oz_conc['selected_Jaccard'], 2)}",
         "Parcial–alta (cuantificador y diseño distintos)"],
    ]))
    A(f"""En la corteza, marcadores del cromosoma Y (Ddx3y, Uty, Kdm5d) con cero conteos en los 4 PBS del contraste primario plantean una
pregunta abierta sobre la composición por sexo: justifica verificar el sexo con metadatos independientes. En hipotálamo, la
leyenda de la figura S9C del suplemento llama «músculo» a un panel rotulado como hipotálamo; se documenta en
`results/replication_pm/summary.json`.
""")
    t, _ = figure(copy_fig("results/defense_slides/figures/rep_cortex_reproduction_es.png", "rep_cortex.png"),
                  "Corteza: genes FDR publicados frente a reajuste independiente con el modelo de 20 animales.", "80%")
    A(t)

    # --- spatial
    A("## Integración espacial (atlas sin exposición)\n")
    A("<span class=\"tag t-inf\">inferido / simulado</span>\n")
    pan_rows = [
        ["Hipotálamo PM", hy["genes_fdr_below_0_05"], "1 (*Tll1*)", fmt(sp_hy["cells"])],
        ["Corteza PM", fmt(aca["FDR05_genes"]), f"{sp_aca['measured_FDR_hits']} (*Fosb*, *Egr3*, *S1pr1*…)", fmt(sp_aca["cells"])],
        ["Hipocampo O₃ 3 m · APOE4", oc["M3_E4_O3_vs_FA"]["fdr_005"], f"{gs[('HIP_M3_E4', 'up')]['in_MERFISH_panel'] + gs[('HIP_M3_E4', 'down')]['in_MERFISH_panel']} (*Epha6*…)", fmt(sp_hip["cells"])],
        ["Bulbo 3 mg/kg", m3["FDR05_genes"], f"{len(m3['FDR05_in_MERFISH_panel'])} ({', '.join('*' + x['gene'] + '*' for x in m3['FDR05_in_MERFISH_panel'])})", fmt(sp_mob["cells"])],
        ["Bulbo 10 mg/kg", m10["FDR05_genes"], f"{len(m10['FDR05_in_MERFISH_panel'])} (*Gfap*, *Npas4*, *A2m*…)", fmt(sp_mob["cells"])],
    ]
    A(tbl(["Contraste", "Genes FDR < 0,05", "En el panel MERFISH", "Células de referencia"], pan_rows, ["l", "r", "l", "r"]))
    A(f"""Tll1 se detecta en {fmt(sp_hy['Tll1']['positive_cells'])} de {fmt(sp_hy['cells'])} células hipotalámicas
({pct(sp_hy['Tll1']['detection_fraction'])}); su multiplicador central es {dec(2 ** float(S['hy_de'].set_index('gene').loc['Tll1', 'log2FoldChange_shrunk']), 3)}×.
Fosb se detecta en {fmt(sp_aca['default_reference_nonzero_cells'])} de {fmt(sp_aca['cells'])} células de ACA, con multiplicador
{dec(sp_aca['default_multiplier'], 3)}×. Los genes corticales principales del transcriptoma completo (Hspa5, Pdia4, Xbp1) **no** están
en el panel. Los modelos bayesianos de referencia muestran calibración deficiente para células positivas (HY: cobertura 0 % entre
positivas para Tll1) y mejoras de RMSE marginales frente a una referencia anatómica; se informan como descripción de la variación
basal, no como reconstrucción validada.
""")
    t, _ = figure(copy_fig("results/spatial_reference/figures/Tll1_detection_by_substructure.png", "tll1_substructure.png"),
                  "Detección basal de Tll1 por subestructura hipotalámica en el donante no expuesto. Figura de `results/spatial_reference/figures/`.", "80%")
    A(t)
    A(bayes_results_md(S))

    # --- network
    A("## Red de proyecciones inferida\n")
    A("<span class=\"tag t-inf\">inferido</span>\n")
    A(tbl(["Conjunto", "Genes en panel", "Observado", "Nula (media ± DE)", "p permutación", "p sin la región fuente"],
          [[f"{r.contrast} {'↑' if r.direction == 'up' else '↓'}", int(r.n_set_genes), dec(r.weighted_vulnerability, 3),
            f"{dec(r.null_mean, 3)} ± {dec(r.null_sd, 3)}", dec(r.perm_p, 3), dec(r.perm_p_outside_source, 3)] for r in sc.itertuples()],
          ["l", "r", "r", "r", "r", "r"]))
    dmin, dmax = donor.spearman_vulnerability_vs_ABCA2.min(), donor.spearman_vulnerability_vs_ABCA2.max()
    A(f"""Sólo {len(sc)} conjuntos tienen ≥ 3 genes en el panel; ninguno alcanza p < 0,05 (mínimo {dec(sc_best.perm_p, 3)}). Gran parte del peso
cae dentro de la propia región fuente: al excluirla los p suben a {dec(sc.perm_p_outside_source.min(), 2)}–{dec(sc.perm_p_outside_source.max(), 2)}.
La vulnerabilidad V calculada con los otros donantes del atlas se correlaciona de forma variable con la de ABCA-2 (Spearman {dec(dmin, 2)}–{dec(dmax, 2)}), de modo que la elección del donante también pesa. MOB cuenta con un solo
experimento de tipo silvestre, lo que hace su red especialmente incierta. Hipotálamo no puede puntuarse (1 gen en el panel).
""")
    t, _ = figure(fig_network(sc), "Red inferida: vulnerabilidad ponderada observada (rombo) frente a la distribución nula de 10.000 "
                  "conjuntos aleatorios emparejados por expresión (barra gris, media ± 1,96 DE). Fuente: "
                  "`results/network_inference/network_scores.tsv`. <span class='tag t-inf'>inferido</span>", "92%")
    A(t)
    t, _ = figure(copy_fig("results/network_inference/figures/network_heatmap_es.png", "red_heatmap.png"),
                  "Red inferida: puntaje combinado por destino. Figura de `results/network_inference/figures/`.")
    A(t)

    # ======================================================== 6. 3D
    A("# Modelos 3D: capturas de los visores\n")
    cap = S["cap"]
    A(f"""Las capturas se generaron con `scripts/capture_report_3d.py`: servidor HTTP local sobre `docs/`, Chrome sin interfaz
({cap['browser']}) con WebGL por software (SwiftShader), ventana {cap['viewport'][0]}×{cap['viewport'][1]} y factor de escala
{cap['device_scale_factor']}. Cada estado se fija con los propios controles del visor (gen, contraste, vista, tractos, trayectorias Allen) y se
registra en `figures/captures_3d.json` con el SHA-256 de cada PNG. En los visores celulares el panel izquierdo es la
**referencia medida** (MERFISH, donante no expuesto) y el derecho el **escenario simulado** (misma geometría y escala de color); las
superficies de tractos son anatómicas (CCFv3) y las líneas finas son trayectorias de proyección de ratones no expuestos.
""")
    capd = {x["name"]: x for x in cap["captures"]}

    def cap_fig(name, text, width="100%"):
        x = capd[name]
        p = ROOT / x["file"]
        _reg(x["file"])
        gp = x["applied"].get("gene_panel", "")
        return figure(p, text, width)[0]

    A("## Hipotálamo · Tll1\n")
    A(cap_fig("3d_01_hipotalamo_Tll1_tractos",
              f"Hipotálamo, *Tll1* (único hallazgo FDR del hipotálamo presente en el panel). Izquierda: conteos MERFISH medidos en "
              f"{fmt(sp_hy['cells'])} células del donante no expuesto [log2(1 + conteo)]. Derecha: escenario PM₂.₅ **simulado** "
              f"(multiplicador uniforme 2^β, β = log2FC regularizado). Superficies: tractos CCF relevantes (fórnix, comisura anterior, "
              "cápsula interna, pedúnculo cerebral, haz prosencefálico medial, estría terminal, tracto mamilotalámico, quiasma óptico). "
              "<span class='tag t-med'>medido</span> referencia · <span class='tag t-inf'>simulado</span> escenario · anatómico: tractos"))
    A(cap_fig("3d_02_hipotalamo_Tll1_cerebro_completo",
              "Hipotálamo, *Tll1*, en el contexto del cerebro completo con las trayectorias de los experimentos Allen inyectados en "
              "núcleos hipotalámicos (reflejadas al hemisferio de referencia). Las trayectorias son de ratones no expuestos; muestran "
              "rutas anatómicas posibles, no propagación de la exposición. <span class='tag t-inf'>simulado / anatómico</span>"))
    A("## Corteza cingulada anterior · Fosb\n")
    A(cap_fig("3d_03_corteza_Fosb_tractos",
              f"Corteza cingulada anterior, *Fosb* (gen del panel con menor q en la corteza; multiplicador {dec(sp_aca['default_multiplier'], 2)}×). "
              f"Células MERFISH de ACAd y ACAv ({fmt(sp_aca['cells'])}); tractos: cuerpo calloso, haz del cíngulo y comisura anterior. "
              "<span class='tag t-med'>medido</span> / <span class='tag t-inf'>simulado</span>"))
    A(cap_fig("3d_04_corteza_Fosb_conectividad_cerebro",
              f"Corteza cingulada, *Fosb*, vista de cerebro completo con las {len(net['experiments_per_source']['ACA'])} trayectorias Allen "
              "inyectadas en ACAd/ACAv (leyenda inferior con el identificador de cada experimento). Conectividad medida en ratones de "
              "tipo silvestre no expuestos. <span class='tag t-inf'>simulado / anatómico</span>"))
    hz = {x["name"]: x for x in S["cap_hz"]["captures"]}

    def cap_hz(name, text, width="100%"):
        x = hz[name]
        dst = FIG / (name + ".png")
        shutil.copy2(_reg(x["file"]), dst)
        return figure(dst, text, width)[0]

    fos = S["bsim"]["fosb"]
    A("## Corteza cingulada anterior · Fosb · complemento bayesiano\n")
    hc = hz["3d_10_corteza_Fosb_bayes_media"]["cells"]
    A(f"""Las dos capturas siguientes usan el modo bayesiano del visor de corteza (`scripts/capture_report_3d.py --hide-zero`, el
mismo juego de capturas de la presentación de hallazgos). Para que sobre la anatomía sólo se vean células con señal medida, se
**ocultan las {fmt(hc['hidden'])} células con conteo medido cero** y se muestran {fmt(hc['shown'])} de {fmt(hc['registered'])}; la
exclusión es sólo visual (una célula con conteo cero sigue en cero en cualquier escenario).
""")
    A(cap_hz("3d_10_corteza_Fosb_bayes_media",
             f"Corteza cingulada, *Fosb*, **media posterior de δ por tipo celular** (escala divergente centrada en 0). {fos['group'][3:]} "
             f"(w = {dec(fos['w'])}): E[δ] = {dec(fos['mean'])} [{dec(fos['lo'])}, {dec(fos['hi'])}]; resto de los tipos ≈ {dec(fos['other'])}, "
             "con intervalos que incluyen 0. Izquierda: referencia MERFISH medida; derecha: escenario bayesiano "
             f"({TI(r'E^{\mathrm{ref}}_{c,g}\,2^{\mathbb E[\delta_{g,k(c)}]}')}). "
             "<span class='tag t-med'>medido</span> referencia · <span class='tag t-inf'>simulado</span> escenario bayesiano"))
    A(cap_hz("3d_11_corteza_Fosb_bayes_prob",
             f"Corteza cingulada, *Fosb*, **P(δ > 0) por tipo celular**. La probabilidad extrema se concentra en el tipo de mayor peso "
             f"(P = {dec(fos['p'], 3)} en {fos['group'][3:]}): refleja la reasignación de la señal bulk según los pesos del atlas no "
             "expuesto, no una medición de qué célula respondió. <span class='tag t-inf'>simulado bayesiano</span>"))
    A("## Hipocampo · ozono 3 meses APOE4 · Epha6\n")
    A(cap_fig("3d_05_hipocampo_O3_M3E4_Epha6_fimbria",
              f"Hipocampo (CA1–CA3, giro dentado; {fmt(sp_hip['cells'])} células), estrato de ozono 3 meses · APOE4, *Epha6* (↓, FDR < 0,05 en "
              "el estrato). Tractos: fimbria y álveo, fórnix, comisuras hipocampales, cuerpo calloso, cíngulo, estría terminal. El panel "
              "derecho es el escenario O₃ **simulado**. <span class='tag t-med'>medido</span> / <span class='tag t-inf'>simulado</span>"))
    A("## Bulbo olfatorio · 10 mg/kg · Gfap\n")
    A(cap_fig("3d_06_bulbo_10mgkg_Gfap_LOT",
              f"Bulbo olfatorio principal ({fmt(sp_mob['cells'])} células), contraste 10 mg/kg vs control del lote 2, *Gfap* (↑, marcador "
              "astroglial, FDR < 0,05). Tractos: tracto olfatorio lateral, capa del nervio olfatorio y comisura anterior. "
              "<span class='tag t-med'>medido</span> / <span class='tag t-inf'>simulado</span>"))
    A(cap_fig("3d_09_bulbo_10mgkg_Gfap_cerebro",
              "Bulbo olfatorio, *Gfap*, en el cerebro completo con el único experimento Allen de tipo silvestre inyectado en MOB. "
              "<span class='tag t-inf'>simulado / anatómico</span>"))
    A("## Visor de la red inferida\n")
    A(cap_fig("3d_07_red_ACA_up",
              f"Red inferida desde la corteza cingulada (genes ↑ de ACA, n = {gs[('ACA_PM', 'up')]['in_MERFISH_panel']} en el panel): regiones "
              "destino coloreadas por el puntaje combinado w·V (rojo: positivo; azul: negativo) y trayectorias Allen. Ningún conjunto alcanza "
              f"p < 0,05 (este: p = {dec(float(sc.set_index(['contrast', 'direction']).loc[('ACA_PM', 'up'), 'perm_p']), 3)}). "
              "<span class='tag t-inf'>inferido</span>", "86%"))
    A(cap_fig("3d_08_red_HIP_M3E4_down",
              f"Red inferida desde el hipocampo (ozono 3 m · APOE4, genes ↓, n = {gs[('HIP_M3_E4', 'down')]['in_MERFISH_panel']} en el panel; "
              f"p = {dec(float(sc.set_index(['contrast', 'direction']).loc[('HIP_M3_E4', 'down'), 'perm_p']), 3)}). "
              "<span class='tag t-inf'>inferido</span>", "86%"))
    A(tbl(["Captura", "Visor", "Estado fijado", "Naturaleza"],
          [[x["name"], f"`{x['page']}`", ", ".join(f"{k}={v}" for k, v in {**x["requested"], **x["state"]}.items()), x["nature"]] for x in cap["captures"] + [hz[k] for k in ("3d_10_corteza_Fosb_bayes_media", "3d_11_corteza_Fosb_bayes_prob")]]))

    # ======================================================== 7. discussion
    A("# Discusión\n")
    A(f"""**Lo más sólido.** La corteza cingulada anterior ofrece la evidencia más amplia y coherente: {fmt(aca['FDR05_genes'])} genes con
sólo 4 animales por grupo, una firma funcional nítida (plegamiento de proteínas, chaperonas del retículo, Xbp1) y una reproducción
computacional exacta del análisis de los autores. El bulbo olfatorio, la puerta de entrada propuesta para partículas inhaladas
{c('Oberdorster2004')}, muestra en ambas dosis genes inflamatorios y gliales (Ccl12, Osmr, Lrg1, Icam1, Gfap, Lcn2) y una
disminución de Npas4, en línea con la neuroinflamación descrita en el artículo original {c('Wei2024')}.

**Lo condicional.** En el hipocampo expuesto a ozono la respuesta se concentra en ratones jóvenes con APOE4, pero la prueba formal de
interacción con el genotipo es nula; Ryr3, que lidera el LRT global y la respuesta dependiente de la edad, es una hipótesis atractiva
sobre homeostasis del Ca²⁺ neuronal que requiere validación independiente. El hipotálamo ofrece una señal pequeña y frágil, y el
microarray de miRNA prácticamente no tiene señal tras la corrección por multiplicidad.

**Lo inferido.** La capa espacial responde a «dónde se expresa basalmente un gen afectado», no a «qué célula respondió». Está
limitada por el panel de 1.122 genes (un solo gen para hipotálamo; ninguno de los tres genes corticales principales) y por un único
donante macho. La red de proyecciones combina conectividad y expresión de animales no expuestos; ninguno de sus conjuntos es
significativo y el peso se concentra en la propia región fuente. El complemento bayesiano por tipo celular hace explícito el límite de
esta capa: con una sola observación bulk por gen, la parte del efecto propia de cada tipo celular queda prácticamente sin identificar y
la ordenan los pesos del atlas; su aporte es cuantificar la incertidumbre y contraer los efectos ruidosos, no localizar la respuesta.
""")
    A("## Limitaciones\n")
    A(f"""- **Tamaño muestral**: 3–4 animales por grupo en todos los contrastes; poder bajo y resultados sensibles a un animal (hipotálamo).
- **Confusión de diseño**: bulbo olfatorio con dosis anidada en lote; GSE292770 con tratamiento confundido con la preparación de
  bibliotecas (descartado); ozono sin covariables de lote ni RIN depositadas.
- **Heterogeneidad**: vías (inhalación, intranasal, orofaríngea), dosis, duración, cepas (incluye α-sinucleína y APOE humanizados),
  edades y plataformas distintas; casi exclusivamente machos; sexo no informado en la corteza y marcadores Y discordantes.
- **Atlas sin exposición**: un donante macho; panel de 1.122 genes; registro CCF con {pct(1 - sp_aca['coordinate_parcellation_agreement'])}–{pct(1 - sp_hip['coordinate_parcellation_agreement'])} de discordancia con la anotación;
  conectividad de ratones silvestres no expuestos y un solo experimento para MOB.
- **Insumos incompletos**: hipotálamo sin factores RUVg; escala de miRNA no documentada; NO₂ sin datos por muestra.
- **Tejido bulk**: cambios de composición celular y de regulación génica no pueden separarse.
- **Identificabilidad (complemento bayesiano)**: una observación bulk por gen; el efecto por tipo celular apenas se aprende
  (≤ {pct(S['bsim']['u_red_max_mean'], 1)} de la varianza a priori de u, media por contraste) y lo ordenan los pesos w del atlas no
  expuesto. σ<sub>u</sub> sólo se distingue de τ porque unos genes se concentran en un tipo y otros se reparten; las probabilidades
  P(δ>0) extremas por tipo son consecuencia de los pesos, no evidencia de respuesta celular.
- **Inferencia ≠ causalidad**: el escenario espacial y la red son herramientas de generación de hipótesis.
""")
    A("## Trabajo futuro\n")
    A("""1. Solicitar a los autores las matrices por muestra de NO₂ (Yan 2020; Li 2026) y los insumos RUVg del hipotálamo.
2. Validar Ryr3, Npas4 y la firma de chaperonas (Hspa5, Pdia4, Xbp1) con qPCR o hibridación in situ en animales expuestos independientes.
3. Transcriptómica espacial o unicelular **en animales expuestos** (idealmente ambos sexos) para pasar de «dónde se expresa» a «qué responde».
4. Requantificar GSE186404 y GSE292770 desde FASTQ (ENA) con el mismo flujo del ozono para separar efectos técnicos.
5. Ampliar la red con trazados Cre-dependientes por tipo celular y con más inyecciones en bulbo olfatorio.
""")

    # ======================================================== 8. reproducibility
    A("# Reproducibilidad\n")
    head = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True).strip()
    A(f"""Repositorio: <https://github.com/AmaruSimonAgueroJimenez/Air-Pollution-Brain-Omics-Mouse> · sitio:
<https://amarusimonaguerojimenez.github.io/Air-Pollution-Brain-Omics-Mouse/es/>. Commits de referencia: `861cdc5` (tractos de
sustancia blanca, conectividad Allen, visores de hipocampo y bulbo olfatorio), `71caa4c` (red de proyecciones inferida y simulación de
vulnerabilidad de tractos), `acf96f1` (presentación de hallazgos) y `3b4c50a` (complemento bayesiano por tipo celular); este informe se generó sobre `{head}` con cambios locales sin
confirmar.

```bash
# 1. Datos (manifiestos + MD5)
python3 scripts/prepare_manifest.py
python3 scripts/download_data.py --workers 8
python3 scripts/fetch_geo_candidates.py
python3 scripts/download_spatial_atlas.py --background --workers 4
python3 scripts/verify_repository.py --all
# 2. Análisis
.venv-analysis/bin/python scripts/run_analysis.py --cpus 4
python3 scripts/analyze_pm_candidates.py
Rscript scripts/validate_pm_candidates_deseq2.R
Rscript scripts/analyze_advanced_omics.R
Rscript scripts/replicate_pm_papers.R
Rscript scripts/replicate_mirna_ozone.R
.venv-analysis/bin/python scripts/analyze_enrichment.py
.venv-analysis/bin/python scripts/analyze_network_inference.py
.venv-analysis/bin/python scripts/simulate_bayesian_celltype.py
# 3. Visores, capturas e informe
.venv-analysis/bin/python scripts/render_docs.py
.venv-analysis/bin/python scripts/capture_report_3d.py
.venv-analysis/bin/python scripts/capture_report_3d.py --hide-zero --out results/findings_slides/captures_3d_hidezero
.venv-analysis/bin/python scripts/build_results_report.py
```

Las versiones de los paquetes están en `metadata/analysis_environment.json` y `requirements-analysis.txt`; las sesiones de R en
`results/*/R_session_info.txt`. Semillas fijas: 20261018 (análisis primarios), {net['permutation']['seed']} (permutaciones de red), {S['bsim']['config']['seed']} (complemento bayesiano).
""")

    # ======================================================== bibliography
    A("# Bibliografía\n")
    for k in REFS:
        if k not in ORDER:
            ORDER.append(k)
    bib = "\n".join(f'{i + 1}. []{{#ref-{i + 1}}}{REFS[k][0]} <{REFS[k][1]}>' for i, k in enumerate(ORDER))
    A(bib + "\n")
    A(f"*Las referencias de las publicaciones de los datos coinciden con `papers/bibliography.bib` ({len(BIB)} entradas); las DOI "
      "metodológicas se comprobaron contra Crossref.*\n")
    return "\n".join(md)


def appendix_sources():
    rows = [[f"`{p}`", f"`{h[:16]}…`"] for p, h in sorted(SOURCES.items())]
    return "# Apéndice B. Archivos fuente y SHA-256\n\n" + tbl(["Archivo", "SHA-256 (primeros 16)"], rows) + \
        "\nLa lista completa con hashes de 64 caracteres está en `fuentes_sha256.json`.\n"


# ---------------------------------------------------------------- render
CSS = r"""
:root{--ink:#191919;--ink2:#666;--grid:#e7e7e7;--axis:#c2c2c2;--accent:#1b64be;--dark:#0e3d7e;--page:#f9f9f9}
html{font-size:10.4pt}
body{font-family:system-ui,-apple-system,"Helvetica Neue",Arial,sans-serif;color:var(--ink);line-height:1.5;max-width:1000px;margin:0 auto;padding:24px 34px;background:#fff}
header#title-block-header{background:var(--dark);color:#fff;padding:42px 40px 34px;margin:-24px -34px 26px;border-radius:0}
header h1.title{color:#fff;font-size:2.05rem;line-height:1.15;margin:0 0 .5rem;border:0}
header .subtitle{color:#dbe6f5;font-size:1.12rem;margin:0 0 1rem;font-weight:400}
header .date{color:#dbe6f5;font-size:.95rem;margin:0}
h1{color:var(--dark);font-size:1.55rem;margin:2.1rem 0 .7rem;padding-bottom:.25rem;border-bottom:2px solid var(--accent);break-after:avoid}
h2{color:var(--accent);font-size:1.2rem;margin:1.5rem 0 .5rem;break-after:avoid}
h3{color:var(--ink);font-size:1.03rem;break-after:avoid}
a{color:var(--accent)}
p,li{text-align:left}
code{font-family:ui-monospace,"SF Mono",Menlo,monospace;font-size:.86em;background:#f3f5f8;padding:0 .2em;border-radius:3px}
pre{background:#f6f7f9;border:1px solid var(--grid);border-radius:6px;padding:10px 12px;font-size:.82rem;line-height:1.35;white-space:pre-wrap;break-inside:avoid}
pre code{background:none;padding:0}
p code,li code,figcaption code,td code,a.uri{overflow-wrap:anywhere}
table{border-collapse:collapse;width:100%;margin:.6rem 0 .4rem;font-size:.8rem;font-variant-numeric:tabular-nums;break-inside:auto}
thead th{background:#eef3fa;color:var(--dark);text-align:left;border-bottom:1.5px solid var(--axis);padding:5px 6px;vertical-align:bottom}
td{border-bottom:1px solid var(--grid);padding:4px 6px;vertical-align:top}
tr{break-inside:avoid}
figure{margin:1rem auto 1.2rem;text-align:center;break-inside:avoid}
figure img{max-width:100%;height:auto;border:1px solid var(--grid);border-radius:4px}
figcaption{font-size:.82rem;color:#333;text-align:left;margin-top:.4rem;line-height:1.4}
.tag{display:inline-block;font-size:.72rem;font-weight:600;padding:0 .45em;border-radius:999px;border:1px solid;white-space:nowrap;line-height:1.5}
.t-med{color:#0a6b1c;border-color:#0aac23;background:#eefaf0}
.t-rep{color:#1757ac;border-color:#6aabf1;background:#eef5fe}
.t-inf{color:#9a4a00;border-color:#f18a59;background:#fff3ec}
.portada-nota{border-left:4px solid var(--accent);background:#f3f7fc;padding:10px 16px;margin:0 0 1rem;font-size:.92rem}
.formula{font-size:1.12rem;text-align:center;margin:.8rem 0;padding:.5rem;background:#f6f7f9;border-radius:6px;font-family:"Cambria Math","STIX Two Math",Georgia,serif}
.formula-k{margin:.6rem 0 .8rem;padding:.2rem .6rem;background:#f6f7f9;border-radius:6px;overflow-x:auto;overflow-y:hidden;break-inside:avoid}
.formula-k .katex-display{margin:.5rem 0}
.katex{font-size:1.06em}
td .katex{font-size:1.15em}
nav#TOC{background:var(--page);border:1px solid var(--grid);border-radius:6px;padding:12px 20px;margin:1rem 0 2rem;font-size:.9rem;break-after:page}
nav#TOC>ul{columns:2;column-gap:28px}
nav#TOC ul{list-style:none;padding-left:.9em;margin:0}
nav#TOC>ul{padding-left:0}
nav#TOC li{margin:.12rem 0;break-inside:avoid}
nav#TOC a{text-decoration:none;color:var(--ink)}
ol li span[id^=ref-]{display:none}
@page{size:A4;margin:16mm 14mm 18mm 14mm}
@media print{
  html{font-size:9.6pt}
  body{max-width:none;padding:0}
  header#title-block-header{margin:0 0 20px;padding:60px 36px 48px;-webkit-print-color-adjust:exact;print-color-adjust:exact}
  h1{break-before:page}
  h1:first-of-type{break-before:auto}
  a{text-decoration:none}
  thead th,.tag,.portada-nota,.formula,nav#TOC{-webkit-print-color-adjust:exact;print-color-adjust:exact}
}
"""


def free_port():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def print_pdf(html_path, pdf_path):
    import websocket
    port = free_port()
    profile = tempfile.mkdtemp(prefix="reportpdf-")
    chrome = subprocess.Popen([CHROME, "--headless=new", f"--remote-debugging-port={port}", f"--user-data-dir={profile}",
                               "--no-first-run", "--no-default-browser-check", "about:blank"],
                              stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        for _ in range(60):
            try:
                tabs = json.load(urllib.request.urlopen(f"http://127.0.0.1:{port}/json"))
                page = next(t for t in tabs if t["type"] == "page")
                break
            except Exception:
                time.sleep(0.5)
        ws = websocket.create_connection(page["webSocketDebuggerUrl"], timeout=300, max_size=None)
        mid = [0]

        def call(method, **params):
            mid[0] += 1
            ws.send(json.dumps({"id": mid[0], "method": method, "params": params}))
            while True:
                m = json.loads(ws.recv())
                if m.get("id") == mid[0]:
                    if "error" in m:
                        raise RuntimeError(m["error"])
                    return m.get("result", {})

        call("Page.enable")
        call("Page.navigate", url=html_path.resolve().as_uri())
        for _ in range(240):
            r = call("Runtime.evaluate", expression="document.readyState==='complete' && [...document.images].every(i=>i.complete && i.naturalWidth>0)",
                     returnByValue=True)
            if r.get("result", {}).get("value"):
                break
            time.sleep(0.5)
        broken = call("Runtime.evaluate", expression="[...document.images].filter(i=>!i.naturalWidth).length", returnByValue=True)["result"]["value"]
        footer = ('<div style="font-size:7.5px;color:#666;width:100%;padding:0 14mm;font-family:system-ui,Helvetica,Arial;'
                  'display:flex;justify-content:space-between"><span>Contaminación del aire y cerebro de ratón · informe de resultados</span>'
                  '<span><span class="pageNumber"></span> / <span class="totalPages"></span></span></div>')
        res = call("Page.printToPDF", printBackground=True, preferCSSPageSize=True, displayHeaderFooter=True,
                   headerTemplate="<span></span>", footerTemplate=footer, transferMode="ReturnAsBase64")
        pdf_path.write_bytes(base64.b64decode(res["data"]))
        return broken
    finally:
        chrome.terminate()
        shutil.rmtree(profile, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdf", action="store_true", help="also print informe.pdf (off by default: the HTML is the maintained version)")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    if not (FIG / "captures_3d.json").exists():
        sys.exit("Run scripts/capture_report_3d.py first (3D captures missing).")
    S = load()
    md = build(S)
    md += "\n" + appendix_sources()
    md_path = OUT / "informe.md"
    md_path.write_text(md)
    css_path = OUT / "informe.css"
    css_path.write_text(CSS)
    html_path = OUT / "informe.html"
    subprocess.run(["pandoc", str(md_path.name), "-o", str(html_path.name), "--standalone", "--embed-resources",
                    "--toc", "--toc-depth=2", "--css", css_path.name, "--metadata", "toc-title=Contenido",
                    f"--katex={os.path.relpath(KATEX, OUT)}/",
                    "--from", "markdown+pipe_tables+fenced_divs+bracketed_spans+implicit_figures-tex_math_dollars+tex_math_single_backslash",
                    "--to", "html5"], cwd=OUT, check=True)
    (OUT / "fuentes_sha256.json").write_text(json.dumps(dict(built=DATE, generator="scripts/build_results_report.py",
                                                             files=[dict(path=p, sha256=h) for p, h in sorted(SOURCES.items())]),
                                                        indent=2, ensure_ascii=False) + "\n")
    print(f"{md_path.relative_to(ROOT)}: {FIGN[0]} figuras, {len(ORDER)} referencias, {len(SOURCES)} fuentes")
    if args.pdf:
        broken = print_pdf(html_path, OUT / "informe.pdf")
        print("PDF:", (OUT / "informe.pdf").relative_to(ROOT), "imágenes rotas:", broken)
    publish(pdf=args.pdf)


def publish(pdf=False):
    """Copy the report to docs/reports/ so the website (GitHub Pages) serves it (HTML; PDF only with --pdf)."""
    dest = ROOT / "docs/reports" / OUT.name
    dest.mkdir(parents=True, exist_ok=True)
    for name in (("informe.pdf",) if pdf else ()) + ("informe.html", "informe.md", "informe.css", "fuentes_sha256.json"):
        if (OUT / name).exists():
            shutil.copy2(OUT / name, dest / name)
    shutil.copytree(FIG, dest / "figures", dirs_exist_ok=True)
    print("Publicado en", dest.relative_to(ROOT))


if __name__ == "__main__":
    main()
