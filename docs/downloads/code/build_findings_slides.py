#!/usr/bin/env python3
"""Build the interactive "main findings" Reveal.js deck (Spanish) from frozen results.

Reproducible: every number shown is read from results/ or metadata/ at build time.
No statistical model is refitted here. Outputs:

  docs/es/findings.qmd                         Quarto/Reveal.js source (Spanish)
  docs/assets/findings-slides/findings-data.js chart data, workflow graph, bibliography
  results/findings_slides/manifest.json        slide IDs, source files and hashes

Render with:  python3 scripts/build_findings_slides.py --render
(runs `quarto render findings.qmd` in docs/es and copies the HTML to docs/es/).
"""
from pathlib import Path
import argparse
import hashlib
import html
import json
import re
import shutil
import subprocess

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
ASSETS = DOCS / "assets/findings-slides"
OUT = ROOT / "results/findings_slides"
GH = "https://github.com/AmaruSimonAgueroJimenez/Air-Pollution-Brain-Omics-Mouse/blob/main/"
REPO = "https://github.com/AmaruSimonAgueroJimenez/Air-Pollution-Brain-Omics-Mouse"
SITE = "https://amarusimonaguerojimenez.github.io/Air-Pollution-Brain-Omics-Mouse/"
DATE = "2026-12-09"
SEED = 20261209
SOURCES = set()


# ---------------------------------------------------------------- inputs
def J(path):
    SOURCES.add(path)
    return json.loads((ROOT / path).read_text())


def T(path, **kw):
    SOURCES.add(path)
    sep = "," if path.endswith((".csv", ".csv.gz")) else "\t"
    return pd.read_csv(ROOT / path, sep=sep, **kw)


# ---------------------------------------------------------------- bibliography
# Every DOI below was checked against Crossref (title/first author/year) on 2026-12-09
# or is already recorded in docs/references.bib / docs/datasets_candidates_2026-12.md.
REFS = {
    "Block2009": ("Block ML, Calderón-Garcidueñas L. Air pollution: mechanisms of neuroinflammation and CNS disease. "
                  "Trends Neurosci. 2009;32(9):506–516.", "https://doi.org/10.1016/j.tins.2009.05.009"),
    "Livingston2020": ("Livingston G, Huntley J, Sommerlad A, et al. Dementia prevention, intervention, and care: 2020 report "
                       "of the Lancet Commission. Lancet. 2020;396(10248):413–446.", "https://doi.org/10.1016/S0140-6736(20)30367-6"),
    "Oberdorster2004": ("Oberdörster G, Sharp Z, Atudorei V, et al. Translocation of inhaled ultrafine particles to the brain. "
                        "Inhal Toxicol. 2004;16(6–7):437–445.", "https://doi.org/10.1080/08958370490439597"),
    "Rajagopalan2020": ("Rajagopalan S, Park B, Palanivel R, et al. Metabolic effects of air pollution exposure and "
                        "reversibility. J Clin Invest. 2020;130(11):6034–6040.", "https://doi.org/10.1172/JCI137315"),
    "Zhang2025": ("Zhang X, Liu H, Wu X, et al. Lewy body dementia promotion by air pollutants. Science. "
                  "2025;389(6764):eadu4132.", "https://doi.org/10.1126/science.adu4132"),
    "Ku2017": ("Ku T, Li B, Gao R, et al. NF-κB-regulated microRNA-574-5p underlies synaptic and cognitive impairment "
               "in response to atmospheric PM2.5 aspiration. Part Fibre Toxicol. 2017;14(1):34.",
               "https://doi.org/10.1186/s12989-017-0215-3"),
    "Nakamya2025": ("Nakamya MF, Hu K, Jiang C, Chong Z, Liu RM. Age- and ApoE genotype-dependent transcriptomic responses "
                    "to O3 in the hippocampus of mice. Int J Mol Sci. 2025;26(6):2407.", "https://doi.org/10.3390/ijms26062407"),
    "Wei2024": ("Wei S, Xu T, Sang N, et al. Mixed metal components in PM2.5 contribute to chemokine receptor CCR5-mediated "
                "neuroinflammation and neuropathological changes in the mouse olfactory bulb. Environ Sci Technol. "
                "2024;58:4914–4925.", "https://doi.org/10.1021/acs.est.3c08506"),
    "Eom2026": ("Eom Y, Lee HK, Kim YK, et al. Prenatal exposure to particulate matter impairs offspring behavior via "
                "hippocampal NMDA receptor reduction: an in vivo and ex vivo study. Environ Int. 2026;211:110270.",
                "https://doi.org/10.1016/j.envint.2026.110270"),
    "Yan2020": ("Yan W, Yue H, Ji X, Li G, Sang N. Prenatal NO2 exposure and neurodevelopmental disorders in offspring "
                "mice: transcriptomics reveals sex-dependent changes in cerebral gene expression. Environ Int. "
                "2020;138:105659.", "https://doi.org/10.1016/j.envint.2020.105659"),
    "Li2026": ("Li W, Wang X, Tang S, et al. Gestational NO₂ exposure induces anxiety- and depression-like behaviors in "
               "mice via hippocampal PTGDS-PGD2 activation and tryptophan metabolism reprogramming. Neurotoxicology. "
               "2026;116:103527.", "https://doi.org/10.1016/j.neuro.2026.103527"),
    "Zhang2023": ("Zhang M, Pan X, Jung W, et al. Molecularly defined and spatially resolved cell atlas of the whole mouse "
                  "brain. Nature. 2023;624:343–354.", "https://doi.org/10.1038/s41586-023-06808-9"),
    "Yao2023": ("Yao Z, van Velthoven CTJ, Kunst M, et al. A high-resolution transcriptomic and spatial atlas of cell "
                "types in the whole mouse brain. Nature. 2023;624:317–332.", "https://doi.org/10.1038/s41586-023-06812-z"),
    "Wang2020": ("Wang Q, Ding SL, Li Y, et al. The Allen Mouse Brain Common Coordinate Framework: a 3D reference atlas. "
                 "Cell. 2020;181(4):936–953.e20.", "https://doi.org/10.1016/j.cell.2020.04.007"),
    "Oh2014": ("Oh SW, Harris JA, Ng L, et al. A mesoscale connectome of the mouse brain. Nature. 2014;508:207–214.",
               "https://doi.org/10.1038/nature13186"),
    "Love2014": ("Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with "
                 "DESeq2. Genome Biol. 2014;15:550.", "https://doi.org/10.1186/s13059-014-0550-8"),
    "Muzellec2023": ("Muzellec B, Teleńczuk M, Cabeli V, Andreux M. PyDESeq2: a python package for bulk RNA-seq "
                     "differential expression analysis. Bioinformatics. 2023;39(9):btad547.",
                     "https://doi.org/10.1093/bioinformatics/btad547"),
    "Zhu2019": ("Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data: removing the noise "
                "and preserving large differences. Bioinformatics. 2019;35(12):2084–2092.",
                "https://doi.org/10.1093/bioinformatics/bty895"),
    "Ritchie2015": ("Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing "
                    "and microarray studies. Nucleic Acids Res. 2015;43(7):e47.", "https://doi.org/10.1093/nar/gkv007"),
    "Patro2017": ("Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. Salmon provides fast and bias-aware quantification "
                  "of transcript expression. Nat Methods. 2017;14(4):417–419.", "https://doi.org/10.1038/nmeth.4197"),
    "Soneson2015": ("Soneson C, Love MI, Robinson MD. Differential analyses for RNA-seq: transcript-level estimates improve "
                    "gene-level inferences. F1000Research. 2015;4:1521.", "https://doi.org/10.12688/f1000research.7563.2"),
    "Chen2018": ("Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics. "
                 "2018;34(17):i884–i890.", "https://doi.org/10.1093/bioinformatics/bty560"),
    "Benjamini1995": ("Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to "
                      "multiple testing. J R Stat Soc B. 1995;57(1):289–300.",
                      "https://doi.org/10.1111/j.2517-6161.1995.tb02031.x"),
    "Subramanian2005": ("Subramanian A, Tamayo P, Mootha VK, et al. Gene set enrichment analysis: a knowledge-based approach "
                        "for interpreting genome-wide expression profiles. PNAS. 2005;102(43):15545–15550.",
                        "https://doi.org/10.1073/pnas.0506580102"),
    "Ashburner2000": ("Ashburner M, Ball CA, Blake JA, et al. Gene Ontology: tool for the unification of biology. "
                      "Nat Genet. 2000;25(1):25–29.", "https://doi.org/10.1038/75556"),
    "Fang2023": ("Fang Z, Liu X, Peltz G. GSEApy: a comprehensive package for performing gene set enrichment analysis in "
                 "Python. Bioinformatics. 2023;39(1):btac757.", "https://doi.org/10.1093/bioinformatics/btac757"),
    "Zenodo2025": ("Zhang X, et al. Código y datos depositados de «Lewy body dementia promotion by air pollutants». "
                   "Zenodo. 2025.", "https://doi.org/10.5281/zenodo.15374632"),
}
ORDER = []  # citation order of first appearance -> numbering


def num(key):
    if key not in REFS:
        raise KeyError(key)
    if key not in ORDER:
        ORDER.append(key)
    return ORDER.index(key) + 1


def cite(*keys):
    parts = []
    for k in keys:
        n = num(k)
        text, url = REFS[k]
        parts.append(f'<a class="cite" href="{url}" target="_blank" rel="noopener" '
                     f'data-full="{html.escape(text, quote=True)}">{n}</a>')
    return '<span class="cite-group">[' + ",".join(parts) + "]</span>"


def acc(code, url, label=None):
    return f'<a class="acc" href="{url}" target="_blank" rel="noopener">{label or code}</a>'


GEO = lambda g: acc(g, f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}")
AE = acc("E-MTAB-14917", "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14917")


def script(*names):
    return " ".join(f'<a class="script" href="{GH}scripts/{n}" target="_blank" rel="noopener"><code>{n}</code></a>'
                    for n in names)


def fmt(n):
    """Spanish thousands separator (point) for integers."""
    return f"{int(n):,}".replace(",", ".")


def dec(x, d=2):
    return f"{x:.{d}f}".replace(".", ",")


# ---------------------------------------------------------------- chart data
def volcano(df, gene, x, p, padj, label, xlab, n_bg=1600, n_top=400):
    # Genes with no measured counts carry no information and only add noise to the plot:
    # drop them before sampling and report how many were dropped (the analysis keeps them).
    zero = pd.Series(False, index=df.index)
    for col in ("baseMean", "stratum_total_count"):
        if col in df.columns:
            zero |= pd.to_numeric(df[col], errors="coerce").fillna(0) <= 0
    n_zero = int(zero.sum())
    d = df.loc[~zero, [gene, x, p, padj]].dropna(subset=[x, p]).copy()
    d.columns = ["g", "x", "p", "q"]
    d["y"] = -np.log10(d["p"].clip(lower=1e-300))
    d["s"] = d["q"] < 0.05
    sig = d[d.s]
    top = d[~d.s].nsmallest(n_top, "p")
    rest = d[~d.s].drop(top.index)
    bg = rest.sample(min(n_bg, len(rest)), random_state=SEED)
    keep = pd.concat([sig, top, bg])
    return {"label": label, "xlab": xlab, "n_total": int(len(d)), "n_sig": int(d.s.sum()),
            "n_shown": int(len(keep)), "n_zero": n_zero,
            "g": keep.g.astype(str).tolist(), "x": keep.x.round(4).tolist(), "y": keep.y.round(3).tolist(),
            "s": keep.s.astype(int).tolist(), "q": keep.q.fillna(1).map(lambda v: float(f"{v:.3g}")).tolist()}


def chart_data():
    hy = T("results/hypothalamus/differential_expression.tsv")
    aca = T("results/cortex/DE_PM_vs_PBS.tsv")
    mob3 = T("results/olfactory_bulb/PM3_vs_Ctrl_batch1/DE.tsv")
    mob10 = T("results/olfactory_bulb/PM10_vs_Ctrl_batch2/DE.tsv")
    mir1 = T("results/mirna/DE_PM1_vs_Control.tsv")
    mir5 = T("results/mirna/DE_PM5_vs_Control.tsv")
    lfc = "log2FC (MLE)"
    vol = {
        "HY": volcano(hy, "gene", "log2FoldChange", "pvalue", "padj", "Hipotálamo · PM₂.₅ vs aire filtrado (GSE145840, 3 vs 4)", lfc),
        "ACA": volcano(aca, "gene", "log2FoldChange", "pvalue", "padj", "Corteza cingulada · PM vs PBS (GSE297423, 4 vs 4)", lfc),
        "MOB3": volcano(mob3, "gene", "log2FoldChange", "pvalue", "padj", "Bulbo olfatorio · 3 mg/kg vs control lote 1 (GSE186404, 3 vs 4)", lfc),
        "MOB10": volcano(mob10, "gene", "log2FoldChange", "pvalue", "padj", "Bulbo olfatorio · 10 mg/kg vs control lote 2 (GSE186404, 3 vs 3)", lfc),
        "MIR1": volcano(mir1, "miRNA", "effect_mean_difference", "pvalue", "padj", "Hipocampo miRNA · PM 1 mg/kg vs salino (GSE93967, 3 vs 3)", "Diferencia de medias (señal publicada)"),
        "MIR5": volcano(mir5, "miRNA", "effect_mean_difference", "pvalue", "padj", "Hipocampo miRNA · PM 5 mg/kg vs salino (GSE93967, 3 vs 3)", "Diferencia de medias (señal publicada)"),
    }
    oz_labels = {"M3_E3": "3 meses · APOE3", "M3_E4": "3 meses · APOE4", "M17_E3": "17 meses · APOE3", "M17_E4": "17 meses · APOE4"}
    for k, lab in oz_labels.items():
        d = T(f"results/ozone/de_{k}_O3_vs_FA.csv")
        vol["O3_" + k] = volcano(d, "gene_symbol", "log2FoldChange", "pvalue", "padj",
                                 f"Hipocampo · O₃ vs aire filtrado, {lab} (E-MTAB-14917, 3 vs 3)", lfc)

    # Hypothalamus forest plot (11 FDR genes)
    h = hy[hy.padj < 0.05].sort_values("log2FoldChange")
    forest = {"g": h.gene.tolist(), "x": h.log2FoldChange.round(3).tolist(),
              "lo": (h.log2FoldChange - 1.96 * h.lfcSE).round(3).tolist(),
              "hi": (h.log2FoldChange + 1.96 * h.lfcSE).round(3).tolist(),
              "q": h.padj.map(lambda v: float(f"{v:.3g}")).tolist()}

    # Cortex: 15 most significant genes
    a = aca[aca.padj < 0.05].nsmallest(15, "padj").sort_values("log2FoldChange")
    aca_top = {"g": a.gene.tolist(), "x": a.log2FoldChange.round(3).tolist(),
               "lo": (a.log2FoldChange - 1.96 * a.lfcSE).round(3).tolist(),
               "hi": (a.log2FoldChange + 1.96 * a.lfcSE).round(3).tolist(),
               "q": a.padj.map(lambda v: float(f"{v:.3g}")).tolist()}

    # Ryr3 by animal
    nc = T("results/ozone/normalized_counts.csv.gz")
    smp = T("results/ozone/samples.csv")
    row = nc[nc.gene_id.str.startswith("ENSMUSG00000057378")].iloc[0]
    lrt = T("results/ozone/de_global_ozone_LRT.csv")
    rq = lrt[lrt.gene_symbol == "Ryr3"].iloc[0]
    ryr3 = {"sample": smp.sample_id.tolist(), "group": smp.group.tolist(),
            "age": smp.age.tolist(), "genotype": smp.genotype.tolist(), "exposure": smp.exposure.tolist(),
            "y": [round(float(np.log2(1 + row[s])), 3) for s in smp.sample_id],
            "lrt_padj": float(rq.padj), "lrt_p": float(rq.pvalue)}

    # Olfactory bulb: both doses
    m = mob3[["gene", "log2FoldChange", "padj"]].merge(mob10[["gene", "log2FoldChange", "padj"]], on="gene",
                                                         suffixes=("_3", "_10"))
    m = m[(m.padj_3 < 0.05) | (m.padj_10 < 0.05)].dropna(subset=["log2FoldChange_3", "log2FoldChange_10"])
    cat = np.where((m.padj_3 < 0.05) & (m.padj_10 < 0.05), "ambas",
                   np.where(m.padj_3 < 0.05, "solo 3 mg/kg", "solo 10 mg/kg"))
    mob = {"g": m.gene.tolist(), "x": m.log2FoldChange_3.round(3).tolist(), "y": m.log2FoldChange_10.round(3).tolist(),
           "c": cat.tolist()}

    qc = T("results/hippocampus_prenatal_pm/htseq_assignment_qc.tsv")
    gse292770 = {"sample": qc["sample"].tolist(), "f": qc.assigned_fraction.round(3).tolist()}
    net = T("results/network_inference/network_scores.tsv")
    net = net[net.scored.astype(str) == "True"]
    network = {"label": [f"{r.contrast} · {'↑' if r.direction == 'up' else '↓'} (n={int(r.n_set_genes)})" for r in net.itertuples()],
               "obs": net.weighted_vulnerability.round(4).tolist(), "mu": net.null_mean.round(4).tolist(),
               "sd": net.null_sd.round(4).tolist(), "p": net.perm_p.round(4).tolist()}
    return vol, forest, ryr3, mob, gse292770, network, aca_top


# ---------------------------------------------------------------- workflow graph
def workflow(S):
    """Nodes (x, y in SVG units), kind, and the detail card shown on click."""
    geo_terms = '<a href="https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html" target="_blank" rel="noopener">política de uso de NCBI GEO</a>: sin restricciones impuestas por NCBI; los remitentes pueden reservar derechos'
    ebi_terms = '<a href="https://www.ebi.ac.uk/about/terms-of-use/" target="_blank" rel="noopener">términos de uso de EMBL-EBI</a>'
    allen_terms = ('<a href="https://alleninstitute.org/terms-of-use/" target="_blank" rel="noopener">términos de uso del Allen Institute</a> '
                   'y <a href="https://alleninstitute.org/citation-policy/" target="_blank" rel="noopener">política de cita</a>')
    N = []

    def node(i, x, y, kind, title, sub, rows, to=()):
        N.append(dict(id=i, x=x, y=y, kind=kind, title=title, sub=sub,
                      rows=[[k, v] for k, v in rows], to=list(to)))

    hy, aca, mir, o3, mob = S["hy"], S["aca"], S["mir"], S["o3"], S["mob"]
    X = [8, 214, 420, 626, 832, 1038]
    node("hy", X[0], 6, "fuente", "GSE145840", "Hipotálamo · PM₂.₅ inhalado", [
        ("Fuente", "NCBI GEO / SRA, Rajagopalan et al. 2020 " + cite("Rajagopalan2020")),
        ("Accession", GEO("GSE145840")),
        ("Muestras", "11 depositadas (4 FA, 3 PM, 4 dieta alta en grasa); análisis principal 4 FA vs 3 PM, machos C57BL/6J"),
        ("Exposición", "Aerosol ambiental concentrado, media 80 µg/m³, 6 h/d, 5 d/sem, 14 semanas"),
        ("Material", "Conteos génicos por muestra depositados (FASTQ también descargados)"),
        ("Condiciones", geo_terms),
        ("Scripts", script("download_data.py", "analyze_hypothalamus.py", "validate_hypothalamus_deseq2.R")),
    ], ["dl", "counts"])
    node("aca", X[0], 64, "fuente", "GSE297423", "Corteza cingulada · PM₂.₅ intranasal", [
        ("Fuente", "NCBI GEO / SRA, Zhang et al. 2025 " + cite("Zhang2025") + "; código de autores en Zenodo " + cite("Zenodo2025")),
        ("Accession", GEO("GSE297423")),
        ("Muestras", "20 bibliotecas (5 condiciones × 4); análisis principal 4 PBS vs 4 PM, ratones hWT α-sinucleína, sexo no informado"),
        ("Exposición", "2 µL de 5 mg/mL intranasal cada 2 días durante 2 meses"),
        ("Material", "Matriz de conteos depositada (idéntica a la de los autores en Zenodo)"),
        ("Condiciones", geo_terms + "; Zenodo: ver licencia del registro"),
        ("Scripts", script("download_data.py", "analyze_cortex.py", "replicate_pm_papers.R")),
    ], ["dl", "counts"])
    node("mir", X[0], 122, "fuente", "GSE93967", "Hipocampo · miRNA · PM₂.₅", [
        ("Fuente", "NCBI GEO, Ku et al. 2017 " + cite("Ku2017")),
        ("Accession", GEO("GSE93967")),
        ("Muestras", "9 microarrays Agilent miRNA V19 (3 salino, 3 PM 1 mg/kg, 3 PM 5 mg/kg), machos C57BL/6"),
        ("Exposición", "Aspiración orofaríngea, días alternos por 4 semanas"),
        ("Material", "Señal depositada con normalización cuantílica (GPL17912)"),
        ("Condiciones", geo_terms),
        ("Scripts", script("download_data.py", "analyze_mirna.py", "analyze_mirna.R", "replicate_mirna_ozone.R")),
    ], ["dl", "array"])
    node("o3", X[0], 180, "fuente", "E-MTAB-14917", "Hipocampo · ozono", [
        ("Fuente", "ArrayExpress / ENA, Nakamya et al. 2025 " + cite("Nakamya2025")),
        ("Accession", AE),
        ("Muestras", "24 ratones machos APOE3/APOE4 humanizados: 2 edades × 2 genotipos × 2 exposiciones, 3 por estrato"),
        ("Exposición", "0,8 ppm O₃, 7 h/d × 5 d + 9 d de aire filtrado; 8 ciclos"),
        ("Material", "48 FASTQ pareados originales (el CSV depositado es un resultado, no una matriz)"),
        ("Condiciones", ebi_terms),
        ("Scripts", script("download_data.py", "ozone_pipeline.py", "analyze_ozone.R")),
    ], ["dl", "salmon"])
    node("mob", X[0], 238, "fuente", "GSE186404", "Bulbo olfatorio · PM₂.₅", [
        ("Fuente", "NCBI GEO / SRA, Wei et al. 2024 " + cite("Wei2024")),
        ("Accession", GEO("GSE186404")),
        ("Muestras", "13 machos C57BL/6J: lote 1 = 4 control + 3 PM 3 mg/kg; lote 2 = 3 control + 3 PM 10 mg/kg"),
        ("Exposición", "PM₂.₅ cada 3 días por 28 días (vía no indicada en GEO)"),
        ("Material", "Tabla de conteos y FPKM depositada (HISAT2, mm10)"),
        ("Condiciones", geo_terms),
        ("Scripts", script("fetch_geo_candidates.py", "analyze_pm_candidates.py", "validate_pm_candidates_deseq2.R")),
    ], ["dl", "counts"])
    node("excl", X[0], 296, "excluido", "GSE252133 · GSE292770", "Candidatos descartados", [
        ("GSE252133", GEO("GSE252133") + ": hipocampo y corteza, PM urbano intranasal. <b>Una biblioteca de ARN agrupado por tiempo</b>: sin réplicas biológicas, no admite inferencia."),
        ("GSE292770", GEO("GSE292770") + ": hipocampo de crías tras PM prenatal " + cite("Eom2026") + ". 5 salino + 6 PM. <b>Fracción de lecturas asignadas 0,33–0,34 (salino) vs 0,58–0,71 (PM)</b>, PC1 = 86 %: confusión técnica; analizado pero no interpretado ni proyectado."),
        ("Condiciones", geo_terms),
        ("Scripts", script("fetch_geo_candidates.py", "analyze_pm_candidates.py")),
    ], [])
    node("no2", X[0], 354, "excluido", "NO₂ (Yan 2020; Li 2026)", "Sin matriz pública por muestra", [
        ("Yan et al. 2020", cite("Yan2020") + " Suplementos oficiales (DOC/XLS): GO y asociaciones lncRNA–mRNA; <b>sin conteos por muestra ni FASTQ</b>."),
        ("Li et al. 2026", cite("Li2026") + " «Data will be made available on request»; sin depósito público identificado."),
        ("Consecuencia", "Ningún análisis de expresión de NO₂ entra en los resultados."),
        ("Registro", f'<a href="{GH}docs/no2_access.md" target="_blank" rel="noopener">docs/no2_access.md</a>'),
    ], [])
    node("merfish", X[0], 434, "referencia", "Atlas MERFISH", "Zhang et al. 2023 · Allen ABC", [
        ("Fuente", "Allen Brain Cell Atlas: conjuntos Zhuang-ABCA-1…4 " + cite("Zhang2023", "Yao2023")),
        ("Enlace", acc("Zhuang-ABCA-2", "https://alleninstitute.github.io/abc_atlas_access/descriptions/Zhuang-ABCA-2.html")),
        ("Uso", f"Donante macho Zhuang-ABCA-2, <b>sin exposición</b>; panel de {fmt(1122)} genes medidos; células por región: HY {fmt(S['sp_hy'])}, ACA {fmt(S['sp_aca'])}, HIP {fmt(S['sp_hip'])}, MOB {fmt(S['sp_mob'])}"),
        ("Condiciones", allen_terms),
        ("Scripts", script("download_spatial_atlas.py", "analyze_spatial_reference.py")),
    ], ["atl"])
    node("ccf", X[0], 492, "referencia", "Allen CCFv3 (2020)", "Atlas anatómico 3D", [
        ("Fuente", "Allen Mouse Brain Common Coordinate Framework v3, anotación 2020 " + cite("Wang2020")),
        ("Enlace", acc("Allen-CCF-2020", "https://alleninstitute.github.io/abc_atlas_access/descriptions/Allen-CCF-2020.html")),
        ("Uso", "Volumen de anotación 25 µm: regiones, tractos de sustancia blanca y superficie cerebral"),
        ("Condiciones", allen_terms),
        ("Scripts", script("download_spatial_atlas.py", "build_fiber_tract_assets.py")),
    ], ["atl", "tracts"])
    node("conn", X[0], 550, "referencia", "Allen Connectivity", "Trazado de proyecciones", [
        ("Fuente", "Allen Mouse Brain Connectivity Atlas " + cite("Oh2014") + " (API ProjectionStructureUnionize)"),
        ("Enlace", acc("connectivity.brain-map.org", "https://connectivity.brain-map.org/")),
        ("Uso", f"Solo experimentos de tipo silvestre (sin línea Cre): ACA {S['exp_aca']}, HY {S['exp_hy']}, HIP {S['exp_hip']}, MOB {S['exp_mob']} inyecciones"),
        ("Condiciones", allen_terms),
        ("Scripts", script("analyze_network_inference.py", "build_allen_streamlines.py")),
    ], ["net", "tracts"])
    node("dl", X[1], 90, "proceso", "Descarga verificada", "Manifiesto + MD5/SHA-256", [
        ("Qué hace", f"Descarga desde GEO/ENA, registra URL, bytes y MD5 por archivo ({S['manifest_files']} archivos, {dec(S['manifest_gb'],1)} GB en el manifiesto principal; 64 muestras de 4 depósitos) y recibos SHA-256 de cada entrada usada"),
        ("Registro", f'<a href="{GH}metadata/download_manifest.csv" target="_blank" rel="noopener">metadata/download_manifest.csv</a>'),
        ("Scripts", script("download_data.py", "prepare_manifest.py", "fetch_geo_candidates.py", "verify_repository.py")),
    ], ["counts", "array", "salmon"])
    node("counts", X[2], 40, "proceso", "Conteos depositados", "HY · ACA · MOB", [
        ("Qué hace", "Lee conteos crudos por muestra; no se colapsan símbolos; filtro ≥ 10 conteos en ≥ n del grupo menor"),
        ("Nota", "El alineamiento original de los autores no se reconstruyó para estos tres estudios"),
    ], ["deseq", "repro"])
    node("array", X[2], 122, "proceso", "Señal miRNA", "Sin re-normalizar", [
        ("Qué hace", "Conserva la señal cuantílica depositada (con valores negativos); sin log adicional ni modelo de conteos"),
        ("Nota", f"{fmt(mir['features'])} miRNA evaluados; {fmt(mir['lowdet'])} marcados con baja detección (no eliminados)"),
    ], ["limma"])
    node("salmon", X[2], 204, "proceso", "fastp → Salmon → tximport", "Ozono desde FASTQ", [
        ("Qué hace", "fastp (adaptadores) " + cite("Chen2018") + "; Salmon 2.5.1 contra GENCODE M25 con decoys " + cite("Patro2017") + "; tximport con offsets de longitud " + cite("Soneson2015")),
        ("Scripts", script("ozone_pipeline.py")),
    ], ["glm"])
    node("deseq", X[3], 6, "modelo", "PyDESeq2 / DESeq2", "Wald, BH, apeGLM", [
        ("Modelo", "Binomial negativa, contraste expuesto vs control, Wald bilateral, FDR BH < 0,05 " + cite("Love2014", "Muzellec2023", "Benjamini1995") + "; efectos regularizados " + cite("Zhu2019")),
        ("Control", "Reajuste independiente en R DESeq2 1.50.2 (MOB: 42/44 y 142/146 genes coincidentes)"),
        ("Scripts", script("analyze_hypothalamus.py", "analyze_cortex.py", "analyze_pm_candidates.py", "validate_pm_candidates_deseq2.R")),
    ], ["enrich", "panel"])
    node("limma", X[3], 122, "modelo", "limma", "Bayes empírico", [
        ("Modelo", "lmFit ~0+condición, eBayes(trend=TRUE), BH por contraste " + cite("Ritchie2015")),
        ("Scripts", script("analyze_mirna.R")),
    ], ["repro"])
    node("glm", X[3], 204, "modelo", "DESeq2 factorial + LRT", "edad × genotipo × exposición", [
        ("Modelo", "GLM completo ~edad×genotipo×O₃; 4 contrastes por estrato; LRT global de 4 gl; LRT de interacción " + cite("Love2014")),
        ("Scripts", script("analyze_ozone.R", "analyze_advanced_omics.R")),
    ], ["enrich", "panel", "repro"])
    node("repro", X[3], 286, "modelo", "Reproducción de autores", "Mismos animales", [
        ("Qué hace", "Reimplementa los análisis publicados para verificar el cálculo (no es replicación biológica)"),
        ("Scripts", script("replicate_pm_papers.R", "replicate_pm_papers.py", "replicate_mirna_ozone.R")),
    ], ["report"])
    node("enrich", X[4], 40, "modelo", "Enriquecimiento GO", "ORA + GSEA preordenado", [
        ("Método", "GO procesos biológicos; ORA hipergeométrico y GSEA " + cite("Ashburner2000", "Subramanian2005", "Fang2023")),
        ("Scripts", script("analyze_enrichment.py")),
    ], ["report"])
    node("atl", X[2], 462, "proceso", "Registro celular en CCF", "Células medidas por región", [
        ("Qué hace", "Selecciona células MERFISH por estructura CCF y resume detección/expresión basal de los 1.122 genes"),
        ("Scripts", script("analyze_spatial_reference.py", "build_spatial_sections.py")),
    ], ["panel"])
    node("panel", X[4], 300, "integracion", "Proyección espacial", "Genes FDR ∩ panel MERFISH", [
        ("Qué hace", "Muestra dónde se detectan, en el cerebro de referencia no expuesto, los genes con FDR < 0,05; el «escenario» multiplica la expresión basal por el efecto bulk"),
        ("Naturaleza", "<b>Ilustrativo/inferido</b>: no mide respuesta celular a la exposición"),
        ("Scripts", script("build_spatial_viewer.py", "build_cortex_spatial_viewer.py", "build_hippocampus_spatial_viewer.py", "build_olfactory_spatial_viewer.py")),
    ], ["viewers", "net"])
    node("tracts", X[3], 462, "integracion", "Tractos de sustancia blanca", "CCFv3 + streamlines", [
        ("Qué hace", f"Superficies de {len(S['tracts'])} haces de sustancia blanca del CCFv3 (cuerpo calloso, cíngulo, fórnix, fimbria, comisuras, tracto olfatorio lateral, cápsula interna, haz prosencefálico medial, estría terminal…) y líneas de proyección Allen"),
        ("Scripts", script("build_fiber_tract_assets.py", "build_allen_streamlines.py")),
    ], ["viewers"])
    node("net", X[4], 520, "integracion", "Inferencia de red", "Conectividad × vulnerabilidad", [
        ("Fórmula", "combinado(s→t) = w(s,t) · V(t); w = volumen de proyección normalizado; V = expresión basal estandarizada del conjunto de genes"),
        ("Prueba", "10.000 permutaciones de conjuntos emparejados por decil de expresión; BH por contraste"),
        ("Naturaleza", "<b>Inferido</b>, no causal: conectividad de ratones no expuestos × atlas no expuesto"),
        ("Scripts", script("analyze_network_inference.py", "build_network_viewer.py")),
    ], ["viewers"])
    node("viewers", X[5], 420, "producto", "Visores 3D", "5 visores interactivos", [
        ("Contenido", "Hipotálamo, corteza, hipocampo, bulbo olfatorio y red de proyecciones; navegables en la diapositiva «Visores 3D»"),
        ("Ruta", "<code>docs/assets/viewer*/index-es.html</code>"),
    ], [])
    node("report", X[5], 150, "producto", "Informe + diapositivas", "Quarto, ES/EN", [
        ("Contenido", "Sitio Quarto bilingüe, defensa de 100 diapositivas y esta presentación de hallazgos"),
        ("Enlace", f'<a href="{SITE}" target="_blank" rel="noopener">sitio publicado</a> · <a href="{REPO}" target="_blank" rel="noopener">repositorio</a>'),
        ("Scripts", script("render_docs.py", "build_defense_slides.py", "build_findings_slides.py")),
    ], [])
    # Logical (non-drawn) links: which processing branch each source feeds. The highlight
    # closure follows these instead of fanning out through the shared download node.
    via = {"hy": "counts", "aca": "counts", "mob": "counts", "mir": "array", "o3": "salmon"}
    for n in N:
        n["via"] = [via[n["id"]]] if n["id"] in via else []
    # edges from DESeq2 / panel to report too
    for n in N:
        if n["id"] in ("deseq", "limma", "glm", "panel", "net"):
            n["to"].append("report")
    return N


# ---------------------------------------------------------------- slides
SLIDES = []


def slide(sid, title, body, notes, cls="", attrs=""):
    SLIDES.append(dict(id=sid, title=title, body=body.strip(), notes=notes.strip(), cls=cls, attrs=attrs))


def eyebrow(t):
    return f'<div class="fx-eyebrow">{t}</div>'


def build(S):
    c = cite
    # 1 ----------------------------------------------------------------
    slide("guia", "Cómo leer esta presentación", f"""
{eyebrow("00 · Guía")}
<div class="fx-grid3">
 <div class="fx-card"><h3>Qué contiene</h3><p>Los <b>principales hallazgos</b> del reanálisis de cinco estudios públicos de exposición a contaminantes en cerebro de ratón, de dónde vienen los datos y qué se puede (y no se puede) concluir.</p></div>
 <div class="fx-card"><h3>Qué es interactivo</h3><ul class="fx-tight"><li>Diagrama del <b>workflow</b>: clic en cada nodo</li><li>Gráficos Plotly: pasar el cursor, zoom, buscar genes</li><li><b>Visores 3D</b> embebidos (abren sin células de conteo 0)</li><li>Citas <span class="cite-group">[<a class="cite" href="#" data-full="Pase el cursor sobre cualquier número para ver la referencia completa; clic para abrir el DOI.">n</a>]</span> con referencia completa</li></ul></div>
 <div class="fx-card"><h3>Teclado</h3><ul class="fx-tight"><li><kbd>→</kbd>/<kbd>←</kbd> avanzar / retroceder</li><li><kbd>Esc</kbd> vista general</li><li><kbd>S</kbd> ventana del presentador</li><li>Botón <b>Notas</b>: guion detallado</li><li>Clic fuera de un visor para recuperar el teclado</li></ul></div>
</div>
<p class="fx-legend"><span class="tag t-measured">medido</span> resultado estadístico sobre animales expuestos · <span class="tag t-repro">reproducido</span> recálculo de un resultado publicado con los mismos datos · <span class="tag t-simulated">simulado</span> escenario construido: expresión basal del atlas × efecto medido · <span class="tag t-inferred">inferido</span> integración con atlas o conectividad de animales no expuestos</p>
""", f"""Esta presentación resume los hallazgos principales del proyecto. Cada número procede de archivos de results/ leídos por scripts/build_findings_slides.py en el momento de generar las diapositivas; no se reajusta ningún modelo. La versión extensa (100 diapositivas, defensa metodológica) está en docs/es/defense.html. Las etiquetas de color separan tres niveles de evidencia que no deben mezclarse: resultados medidos en animales expuestos, reproducciones computacionales de cálculos publicados y resultados inferidos a partir de atlas y conectividad de animales no expuestos.""")

    # 2 ----------------------------------------------------------------
    slide("contexto", "Contaminación del aire y cerebro: por qué mirar la expresión génica regional", f"""
{eyebrow("01 · Contexto")}
<div class="fx-two">
<div>
<ul>
<li>La contaminación atmosférica figura entre los factores de riesgo modificables de demencia {c("Livingston2020")}.</li>
<li>Mecanismos propuestos: inflamación sistémica, activación microglial y estrés oxidativo en el sistema nervioso central {c("Block2009")}.</li>
<li>Las partículas ultrafinas inhaladas pueden llegar al bulbo olfatorio por el nervio olfatorio {c("Oberdorster2004")}.</li>
<li>Los experimentos en ratón difieren en contaminante, vía, dosis, región, edad y genotipo {c("Rajagopalan2020","Zhang2025","Ku2017","Nakamya2025","Wei2024")}.</li>
</ul>
</div>
<div class="fx-pollutants">
 <div class="fx-pol"><b>PM₂.₅</b><span>partículas ≤ 2,5 µm</span><em>4 estudios analizados</em></div>
 <div class="fx-pol"><b>O₃</b><span>ozono, oxidante gaseoso</span><em>1 estudio analizado</em></div>
 <div class="fx-pol muted"><b>NO₂</b><span>dióxido de nitrógeno</span><em>sin matriz pública por muestra</em></div>
</div>
</div>
""", """El contexto es deliberadamente breve. La evidencia epidemiológica (Comisión Lancet 2020) y los mecanismos propuestos (Block y Calderón-Garcidueñas 2009) motivan estudiar la respuesta molecular regional del cerebro. La ruta olfatoria (Oberdörster 2004) justifica incluir el bulbo olfatorio. La heterogeneidad de diseños es la razón por la que este proyecto NO combina estudios en un efecto conjunto: cada contraste se interpreta dentro de su propio diseño. Para NO₂ se encontraron publicaciones pero no matrices por muestra públicas, así que no hay resultado de expresión de NO₂.""")

    # 3 ----------------------------------------------------------------
    slide("pregunta", "Tres preguntas y tres niveles de evidencia", f"""
{eyebrow("01 · Pregunta")}
<div class="fx-grid3">
 <div class="fx-card q"><div class="fx-qn">1</div><h3>¿Qué genes cambian?</h3><p>Reanálisis explícito de cada contraste expuesto vs control, por región, con el animal como unidad.</p><span class="tag t-measured">medido</span></div>
 <div class="fx-card q"><div class="fx-qn">2</div><h3>¿Se recupera lo publicado?</h3><p>Reproducción de los cálculos originales con los datos depositados de los mismos animales.</p><span class="tag t-repro">reproducido</span></div>
 <div class="fx-card q"><div class="fx-qn">3</div><h3>¿Dónde y por qué vías?</h3><p>Ubicación basal de los genes en un atlas MERFISH, tractos de sustancia blanca y red de proyecciones.</p><span class="tag t-inferred">inferido</span></div>
</div>
<p class="fx-foot">Unidad de análisis: el <b>animal</b>. Miles de células del atlas no reemplazan animales expuestos y controles independientes.</p>
""", """Las tres preguntas corresponden a tres niveles de evidencia. La primera usa los animales expuestos de cada estudio (bulk RNA-seq o microarrays). La segunda recalcula resultados publicados con los mismos animales: confirma el cálculo, no replica la biología. La tercera combina resultados bulk con un atlas espacial de un donante no expuesto y con conectividad de ratones no expuestos: sirve para orientar hipótesis anatómicas, no para medir respuesta celular a la exposición.""")

    # 4 ----------------------------------------------------------------
    slide("sec-datos", "Datos y workflow", f"""<p class="fx-section-sub">De los repositorios públicos a cada número de esta presentación</p>""",
          "Sección: origen de los datos y flujo de procesamiento.", cls="section-slide", attrs='data-background-color="#0e3d7e"')

    # 5 workflow -------------------------------------------------------
    S["workflow"] = workflow(S)
    slide("workflow", "Workflow de datos: haga clic en cada nodo", f"""
<div class="wf-wrap">
 <div class="wf-diagram" id="wf-diagram" aria-label="Diagrama del flujo de datos"></div>
 <div class="wf-panel" id="wf-panel" aria-live="polite">
  <div class="wf-empty"><b>Seleccione un nodo</b> (clic o Tab + Enter) para ver la fuente, el accession, el número de muestras, las condiciones de uso, el script del repositorio y la cita.<br><br>Al seleccionar se resaltan los pasos anteriores y posteriores.</div>
 </div>
</div>
<div class="wf-legend"><span class="k fuente">fuente de exposición</span><span class="k excluido">descartado</span><span class="k referencia">referencia no expuesta</span><span class="k proceso">procesamiento</span><span class="k modelo">modelo estadístico</span><span class="k integracion">integración inferida</span><span class="k producto">producto</span></div>
""", """Este diagrama es el mapa de procedencia. Columna izquierda: los cinco estudios de exposición incluidos (cuatro de NCBI GEO y uno de ArrayExpress/ENA), los candidatos descartados y la situación de NO₂; abajo, las tres referencias no expuestas (atlas MERFISH del Allen Brain Cell Atlas, CCFv3 2020 y Allen Connectivity). Cada flecha es un paso de procesamiento, no una relación causal biológica. Al hacer clic en un nodo se ve el accession con enlace, número de animales, condiciones de uso, scripts del repositorio y la cita. Importante: la rama de ozono parte de FASTQ originales (fastp, Salmon, tximport), mientras que hipotálamo, corteza y bulbo olfatorio parten de conteos depositados, y miRNA de señal normalizada depositada. Todas las descargas tienen MD5 y SHA-256 registrados.""", cls="fx-wide")

    # 6 study table ----------------------------------------------------
    rows = [
        ("Hipotálamo", "PM₂.₅, aerosol concentrado inhalado", "80 µg/m³ · 6 h/d, 5 d/sem · 14 sem", "4 FA / 3 PM", "♂", "RNA-seq bulk", GEO("GSE145840"), c("Rajagopalan2020")),
        ("Corteza cingulada anterior", "PM₂.₅ intranasal", "2 µL de 5 mg/mL · c/2 días · 2 meses", "4 PBS / 4 PM (de 20)", "no informado", "RNA-seq bulk", GEO("GSE297423"), c("Zhang2025")),
        ("Hipocampo", "PM₂.₅ aspiración orofaríngea", "1 o 5 mg/kg · días alternos · 4 sem", "3 / 3 / 3", "♂", "Microarray miRNA", GEO("GSE93967"), c("Ku2017")),
        ("Hipocampo", "O₃ inhalado", "0,8 ppm · 7 h/d × 5 d + 9 d aire · 8 ciclos", "3 FA / 3 O₃ × 4 estratos (24)", "♂", "RNA-seq (FASTQ)", AE, c("Nakamya2025")),
        ("Bulbo olfatorio", "PM₂.₅ (vía no indicada en GEO)", "3 o 10 mg/kg · c/3 días · 28 días", "4/3 (lote 1) · 3/3 (lote 2)", "♂", "RNA-seq bulk", GEO("GSE186404"), c("Wei2024")),
    ]
    trs = "".join("<tr>" + "".join(f"<td>{v}</td>" for v in r) + "</tr>" for r in rows)
    slide("estudios", "Cinco estudios incluidos", f"""
{eyebrow("02 · Datos")}
<table class="fx-table">
<thead><tr><th>Región</th><th>Exposición</th><th>Dosis / duración</th><th>n por grupo</th><th>Sexo</th><th>Técnica</th><th>Accession</th><th>Cita</th></tr></thead>
<tbody>{trs}</tbody></table>
<p class="fx-foot">Todos los estudios son en <i>Mus musculus</i>. Las dosis no son comparables entre estudios (vías y unidades distintas): <b>no se estima un efecto conjunto</b>.</p>
""", """La tabla resume diseño y procedencia. Hipotálamo: los 4 animales con dieta alta en grasa del depósito no son controles adicionales y no entran en el contraste principal. Corteza: se usan 8 de 20 bibliotecas (PBS y PM sin PFF); el modelo de los autores con los 20 animales se reproduce por separado. Ozono: el número total de animales del artículo (14–16 por grupo) no es el n transcriptómico; sólo tres ratones secuenciados por estrato. Bulbo olfatorio: cada dosis está anidada en su propio lote de secuenciación con sus controles; por eso dosis y lote están confundidos y las dosis no se comparan entre sí.""")

    # 7 excluded -------------------------------------------------------
    slide("descartados", "Lo que se buscó y no se incluyó", f"""
{eyebrow("02 · Datos")}
<div class="fx-two">
<div>
<div class="fx-excl"><h3>{GEO("GSE252133")} · PM urbano, hipocampo y corteza</h3><p>Una biblioteca de <b>ARN agrupado</b> por tejido y tiempo (9 + 9), un solo control: <b>sin réplicas biológicas</b> → no admite prueba estadística.</p></div>
<div class="fx-excl"><h3>{GEO("GSE292770")} · PM prenatal, hipocampo de crías {c("Eom2026")}</h3><p>Analizado (5 vs 6), pero la fracción de lecturas asignadas a genes separa perfectamente los grupos y PC1 explica el 86 %: <b>confusión técnica</b>. Sus {fmt(S['gse292770_fdr'])} genes FDR &lt; 0,05 no se interpretan ni se proyectan.</p></div>
<div class="fx-excl"><h3>NO₂ · Yan 2020 {c("Yan2020")}; Li 2026 {c("Li2026")}</h3><p>Sólo resultados derivados (GO, lncRNA–mRNA) o «datos a solicitud». Sin matriz por muestra → <b>sin análisis de NO₂</b>.</p></div>
</div>
<div><div class="fx-plot" id="plot-gse292770" style="height:520px"></div><p class="fx-cap">GSE292770: fracción de lecturas HTSeq asignadas a genes por biblioteca. Ningún solapamiento entre salino y PM, en ambos envíos.</p></div>
</div>
""", """Esta diapositiva documenta decisiones de exclusión con motivos verificables. GSE252133 agrupa el ARN de varios animales en una sola biblioteca por condición: no hay varianza entre animales, así que DESeq2 u otra prueba no es válida, y volver a secuenciar no cambia eso. GSE292770 sí se analizó, pero la fracción de lecturas asignadas (0,33–0,34 en todos los salinos frente a 0,58–0,71 en todos los PM) indica una diferencia de preparación de bibliotecas o de fracción de ARN confundida con el tratamiento; los 10.356 genes significativos son una señal de alarma, no un hallazgo. Para NO₂, no confirmar acceso no demuestra que los datos no existan; el siguiente paso sería solicitarlos a los autores.""")

    # 8 references -----------------------------------------------------
    slide("referencias-espaciales", "Referencias espaciales y de conectividad (no expuestas)", f"""
{eyebrow("02 · Datos")}
<div class="fx-grid3">
 <div class="fx-card"><h3>Atlas MERFISH {c("Zhang2023","Yao2023")}</h3><p>Allen Brain Cell Atlas, donante macho <b>Zhuang-ABCA-2</b>; panel de <b>1.122 genes</b> medidos por célula.</p>
 <table class="fx-mini"><tr><td>Hipotálamo</td><td>{fmt(S['sp_hy'])} células</td></tr><tr><td>Corteza cingulada</td><td>{fmt(S['sp_aca'])}</td></tr><tr><td>Hipocampo</td><td>{fmt(S['sp_hip'])}</td></tr><tr><td>Bulbo olfatorio</td><td>{fmt(S['sp_mob'])}</td></tr></table></div>
 <div class="fx-card"><h3>Allen CCFv3 2020 {c("Wang2020")}</h3><p>Coordenadas y anotación anatómica 3D (25 µm). Define regiones, <b>{len(S['tracts'])} haces de sustancia blanca</b> y la superficie cerebral de los visores.</p></div>
 <div class="fx-card"><h3>Allen Connectivity {c("Oh2014")}</h3><p>Volúmenes de proyección normalizados de inyecciones en ratones <b>de tipo silvestre</b>: ACA {S['exp_aca']}, HY {S['exp_hy']}, HIP {S['exp_hip']}, MOB {S['exp_mob']} experimentos.</p></div>
</div>
<p class="fx-foot warn">Ninguna de estas referencias contiene animales expuestos: indican <b>dónde</b> se expresa un gen en condiciones basales, no <b>qué</b> célula respondió.</p>
""", """Las referencias espaciales provienen del Allen Institute y se usan bajo sus términos de uso y política de cita. El atlas MERFISH de Zhang et al. 2023 (integrado en el Allen Brain Cell Atlas con Yao et al. 2023) mide 1.122 genes por célula; sólo los genes significativos que están en ese panel pueden ubicarse. El donante es único, macho y no expuesto. CCFv3 2020 (Wang et al. 2020) aporta el sistema de coordenadas común. Allen Connectivity (Oh et al. 2014) aporta cuánto proyecta cada región a las demás; MOB tiene un solo experimento de tipo silvestre, lo que hace su red especialmente incierta.""")

    # 9 methods --------------------------------------------------------
    slide("metodos", "Modelos estadísticos en una diapositiva", f"""
{eyebrow("02 · Métodos")}
<table class="fx-table">
<thead><tr><th>Datos</th><th>Modelo</th><th>Prueba / multiplicidad</th><th>Software</th></tr></thead>
<tbody>
<tr><td>Conteos RNA-seq (HY, ACA, MOB)</td><td>Binomial negativa, <code>~condición</code></td><td>Wald bilateral, BH FDR &lt; 0,05 {c("Benjamini1995")}</td><td>PyDESeq2 0.5.4 {c("Muzellec2023")}; R DESeq2 1.50.2 {c("Love2014")}</td></tr>
<tr><td>Ozono (FASTQ)</td><td>Binomial negativa <code>~edad×genotipo×exposición</code> con offsets tximport</td><td>Wald por estrato; LRT global 4 gl; LRT de interacción</td><td>fastp {c("Chen2018")}, Salmon 2.5.1 {c("Patro2017")}, tximport {c("Soneson2015")}, DESeq2</td></tr>
<tr><td>miRNA (array)</td><td>Lineal, <code>~0+condición</code></td><td>t moderado, BH por contraste</td><td>limma {c("Ritchie2015")}</td></tr>
<tr><td>Efectos mostrados</td><td colspan="2">log2FC MLE; regularización apeGLM sólo para ordenar/visualizar {c("Zhu2019")}</td><td>—</td></tr>
<tr><td>Funcional</td><td colspan="2">GO-BP: ORA hipergeométrico y GSEA preordenado {c("Ashburner2000","Subramanian2005")}</td><td>GSEApy 1.3.1 {c("Fang2023")}</td></tr>
</tbody></table>
""", """Todos los contrastes son expuesto frente a control dentro del mismo estudio y lote. La corrección BH se aplica por familia de pruebas (cada contraste por separado); no se declara un FDR conjunto entre contrastes. En bulbo olfatorio cada dosis se compara sólo con los controles de su lote. En ozono el modelo factorial completo permite contrastes por estrato y pruebas de interacción. Los efectos que se muestran en los gráficos son las estimaciones MLE; la regularización apeGLM se usa como resumen robusto, no para decidir significancia.""")

    # 10 section --------------------------------------------------------
    slide("sec-hallazgos", "Hallazgos principales", """<p class="fx-section-sub">Región por región, con su tamaño muestral y sus límites</p>""",
          "Sección: resultados.", cls="section-slide", attrs='data-background-color="#0e3d7e"')

    # 11 overview --------------------------------------------------------
    slide("panorama", "Panorama: genes con FDR < 0,05 por contraste", f"""
{eyebrow("03 · Hallazgos")}
<div class="fx-plot" id="plot-overview" style="height:600px"></div>
<p class="fx-cap">Barras apiladas: más alto (↑) y más bajo (↓) en expuestos. Eje logarítmico conmutable. El n por grupo aparece al pasar el cursor. <span class="tag t-measured">medido</span></p>
""", """El número de genes significativos depende del tamaño muestral, la profundidad, la variabilidad y el tamaño de efecto: no es una medida de toxicidad comparable entre regiones. Corteza cingulada (1.167) y el estrato de ozono de 3 meses con APOE4 (399) dominan; hipotálamo tiene 11; miRNA prácticamente ninguno. En bulbo olfatorio la dosis alta da más genes (143 frente a 42), pero dosis y lote están confundidos. El LRT global de ozono (24 genes) responde a otra pregunta: si la exposición tiene algún efecto en cualquiera de los cuatro estratos.""")

    # 12 volcano --------------------------------------------------------
    slide("volcan", "Explorador de efectos (volcán)", f"""
<div class="fx-controls">
 <label>Contraste <select id="volcano-select"></select></label>
 <label>Buscar gen <input id="volcano-gene" type="text" placeholder="p. ej. Hspa5, Npas4, Ryr3" autocomplete="off"></label>
 <span id="volcano-info" class="fx-info"></span>
</div>
<div class="fx-plot" id="plot-volcano" style="height:640px"></div>
<p class="fx-cap">Cada punto es un gen (o miRNA). Rojo / azul: FDR &lt; 0,05 más alto / más bajo en expuestos; gris: no significativo. Se muestran todos los significativos, los 400 no significativos con menor p y una muestra aleatoria fija del resto (semilla {SEED}). Los genes <b>sin conteo medido</b> (baseMean o conteo del estrato = 0) se excluyen del gráfico, no del análisis; el contador indica cuántos. Las tablas completas están en <code>results/</code>.</p>
""", """El explorador permite revisar en vivo cualquier contraste. Antes de dibujar se excluyen los genes sin conteo medido en el contraste (baseMean cero, o suma cero en el estrato de ozono): no aportan información y sólo añaden una columna de ruido en el centro del volcán; siguen en las tablas y en la corrección por multiplicidad. El submuestreo de genes no significativos es sólo para que el archivo sea liviano; los genes significativos se muestran todos. En miRNA el eje X es una diferencia de medias en la señal publicada, no un log2FC, porque la escala depositada no está documentada como log2. Una sugerencia para la discusión: buscar Hspa5 en corteza, Npas4 en bulbo olfatorio y Ryr3 en los estratos de ozono.""")

    # 13 hypothalamus ---------------------------------------------------
    hy = S["hy"]
    slide("hipotalamo", "Hipotálamo: 11 genes, casi todos disminuidos, y frágiles", f"""
{eyebrow("03 · Hallazgos · " + GEO("GSE145840") + " " + c("Rajagopalan2020"))}
<div class="fx-two wide-right">
<div>
<div class="fx-stat"><b>{hy['fdr']}</b><span>genes FDR &lt; 0,05<br>({hy['up']} ↑ · {hy['down']} ↓) de {fmt(hy['tested'])}</span></div>
<ul class="fx-tight">
<li>Hipk3, Ksr2, Tll1, Pcnx, Fzd3 encabezan la lista.</li>
<li>Sólo 4 con |log2FC regularizado| ≥ 1.</li>
<li><b>Dejar fuera un animal PM</b> reduce los hallazgos a 0–1 genes; dejar fuera un FA los mantiene (12–825).</li>
<li>Tll1 está en el panel MERFISH: se ubica en el visor 3D.</li>
</ul>
<span class="tag t-measured">medido</span>
</div>
<div><div class="fx-plot" id="plot-hy" style="height:560px"></div><p class="fx-cap">log2FC (MLE) con IC 95 % de Wald puntual; los intervalos no están ajustados por selección.</p></div>
</div>
""", """Con 3 animales PM y 4 FA, el contraste es frágil: el análisis leave-one-out muestra que al quitar cualquier animal PM los hallazgos caen a 0 o 1 gen, aunque las direcciones de los 11 se mantienen. Esto se presenta como una señal exploratoria, consistente en dirección, pero dependiente de cada animal expuesto. Los intervalos de la figura son puntuales y no corrigen por haber seleccionado los genes por su FDR. Tll1 es el único gen en el panel MERFISH; por eso la red inferida no puede calcularse para hipotálamo (requiere al menos 3 genes en el panel).""")

    # 14 cortex ---------------------------------------------------------
    aca = S["aca"]
    slide("corteza", "Corteza cingulada: la respuesta más amplia, con firma de plegamiento proteico", f"""
{eyebrow("03 · Hallazgos · " + GEO("GSE297423") + " " + c("Zhang2025"))}
<div class="fx-two">
<div>
<div class="fx-stat"><b>{fmt(aca['fdr'])}</b><span>genes FDR &lt; 0,05<br>({aca['up']} ↑ · {aca['down']} ↓), 4 vs 4</span></div>
<ul class="fx-tight">
<li>Más significativos: <b>Hspa5, Pdia4, Xbp1</b>, Fosb, Homer1, Pdia6, Egr3, Manf.</li>
<li>ORA GO: <b>{S['aca_ora_up']} términos</b> en genes ↑ (plegamiento de proteínas, activación leucocitaria, señalización por citocinas); {S['aca_ora_down']} en ↓.</li>
<li>{aca['big']} genes con |log2FC regularizado| ≥ 1.</li>
<li>Modelo: ratones con α-sinucleína humana; no generalizar a ratón convencional.</li>
</ul>
<span class="tag t-measured">medido</span>
</div>
<div><div class="fx-plot" id="plot-aca" style="height:430px"></div><p class="fx-cap">15 genes con menor q: log2FC (MLE) con IC 95 % puntual.</p>
<div class="fx-callout"><p>Chaperonas del retículo (Hspa5/BiP, Pdia4, Pdia6, Manf) y Xbp1 ↑: compatible con una <b>respuesta a proteínas mal plegadas</b>. Asociación en tejido bulk (regulación y/o composición). <span class="fx-small">PCA: PC1 {dec(aca['pc1'],1)} %, PC2 {dec(aca['pc2'],1)} %; ninguna muestra excluida.</span></p></div></div>
</div>
""", """La corteza cingulada anterior es el contraste con más evidencia: 1.167 genes con FDR < 0,05 con sólo 4 animales por grupo. La firma de chaperonas del retículo y Xbp1 sugiere estrés del retículo endoplásmico, pero esta es una interpretación funcional basada en enriquecimiento, no una medición de la vía. El contexto es un ratón humanizado de α-sinucleína a los 2 meses y una vía intranasal; los resultados no se extrapolan a otros modelos. Los 1.167 no deben compararse con los 1.205 del artículo: allí el modelo usa 20 animales para estimar dispersiones (ver siguiente diapositiva).""")

    # 15 reproduction ---------------------------------------------------
    slide("reproduccion", "Reproducción de resultados publicados (mismos animales)", f"""
{eyebrow("03 · Hallazgos · reproducción")}
<div class="fx-two">
<div><div class="fx-plot" id="plot-repro" style="height:470px"></div><p class="fx-cap">Corteza: genes FDR &lt; 0,05 publicados vs reajuste independiente con el modelo de 20 animales del código depositado {c("Zenodo2025")}.</p></div>
<div>
<table class="fx-table compact">
<thead><tr><th>Estudio</th><th>Resultado</th></tr></thead>
<tbody>
<tr><td>Corteza {c("Zhang2025")}</td><td><b>Exacta</b>: 109 / 1.205 / 1.222 / 639 genes; Jaccard = 1,0 en los 4 contrastes</td></tr>
<tr><td>Hipotálamo {c("Rajagopalan2020")}</td><td><b>No reproducible exactamente</b>: faltan controles RUVg y k; sensibilidad sin RUVg → 0 PM (publicado 17) y 3.600 HFD (publicado 761)</td></tr>
<tr><td>miRNA {c("Ku2017")}</td><td>miR-574-5p ↓ con ambas dosis; 5 mg/kg p nominal 0,025 (limma), <b>q = 0,31</b></td></tr>
<tr><td>Ozono {c("Nakamya2025")}</td><td>Lista de genotipo recuperada exacta (1.490 ↑ / 1.011 ↓); modelo candidato ρ = 0,865; E4/E3 17 m bajo O₃ ρ = 0,962, 98,8 % misma dirección</td></tr>
</tbody></table>
<span class="tag t-repro">reproducido</span>
</div>
</div>
""", """Reproducir no es replicar: se usan los mismos animales y se verifica el cálculo. En corteza la reproducción es exacta con el código de los autores en Zenodo. En hipotálamo faltan insumos (genes de control empíricos, número de factores RUVg), y la diferencia es de sensibilidad metodológica, no evidencia de falta de replicación biológica. En miRNA la dirección y la evidencia nominal concuerdan con el artículo, pero no superan una corrección por multiplicidad. En ozono la selección publicada se recupera exactamente y los modelos candidatos concuerdan de forma parcial a alta. Una advertencia de la corteza: marcadores del cromosoma Y (Ddx3y, Uty, Kdm5d) con cero conteos en los 4 PBS justifican verificar sexo con metadatos independientes.""")

    # 16 miRNA ----------------------------------------------------------
    slide("mirna", "miRNA en hipocampo: prácticamente sin señal tras corrección", f"""
{eyebrow("03 · Hallazgos · " + GEO("GSE93967") + " " + c("Ku2017"))}
<div class="fx-grid3">
 <div class="fx-stat big"><b>1</b><span>miRNA FDR &lt; 0,05 con PM 1 mg/kg<br>(miR-5119 ↑) de {fmt(S['mir']['features'])}</span></div>
 <div class="fx-stat big"><b>0</b><span>con PM 5 mg/kg</span></div>
 <div class="fx-stat big"><b>1</b><span>en la prueba ómnibus (2 gl)</span></div>
</div>
<ul class="fx-tight">
<li>La PCA no separa los tres grupos; {fmt(S['mir']['lowdet'])} miRNA con baja detección se conservan y se marcan.</li>
<li>miR-574-5p, el miRNA central del artículo, disminuye en la dirección publicada, pero sólo con evidencia nominal.</li>
<li>3 animales por grupo: ausencia de FDR no es evidencia de ausencia de efecto.</li>
</ul>
<span class="tag t-measured">medido</span>
""", """El microarray de miRNA es el estudio con menos señal. Con tres arrays por grupo, una escala de señal sin log2 documentado y una acumulación de valores en el límite inferior (~−3,3), el poder es bajo. El único hallazgo FDR (miR-5119 con la dosis baja) no aparece con la dosis alta, por lo que no se interpreta como dosis-respuesta. El artículo original apoyó miR-574-5p con qPCR, ChIP y ensayos de rescate que estos datos no reproducen.""")

    # 17 ozone ----------------------------------------------------------
    o3 = S["o3"]
    slide("ozono", "Ozono en hipocampo: respuesta concentrada en 3 meses · APOE4", f"""
{eyebrow("03 · Hallazgos · " + AE + " " + c("Nakamya2025"))}
<div class="fx-two">
<div><div class="fx-plot" id="plot-ozone" style="height:520px"></div><p class="fx-cap">Genes FDR &lt; 0,05 de O₃ vs aire filtrado por estrato (3 vs 3 en cada uno).</p></div>
<div>
<ul class="fx-tight">
<li><b>3 meses · APOE4: {o3['M3_E4']} genes</b> ({o3['M3_E4_up']} ↑ · {o3['M3_E4_down']} ↓); los otros estratos: {o3['M3_E3']}, {o3['M17_E3']} y {o3['M17_E4']}.</li>
<li>LRT global (efecto de O₃ en algún estrato, 4 gl): <b>{o3['lrt']} genes</b>; el primero es <b>Ryr3</b>.</li>
<li>Interacción: dependiente de edad <b>{o3['lrt_age']}</b>, de genotipo <b>{o3['lrt_geno']}</b>, triple <b>{o3['lrt_three']}</b> genes FDR &lt; 0,05.</li>
<li>GSEA en APOE4-3 m: {S['o3_gsea']} términos GO con FDR &lt; 0,05.</li>
</ul>
<span class="tag t-measured">medido</span>
</div>
</div>
""", """El ozono es el único estudio procesado desde lecturas crudas. La respuesta se concentra en animales jóvenes con APOE4, pero la prueba formal de que la respuesta difiere por genotipo (LRT de interacción genotipo × exposición) no encuentra genes con FDR < 0,05: la concentración en un estrato es descriptiva, no una interacción demostrada. Sí hay 8 genes con respuesta dependiente de la edad. Con tres animales por estrato, los contrastes con 0–3 genes pueden reflejar falta de poder. APOE3/APOE4 son alelos humanos de reemplazo dirigido; la cuantificación con referencia de ratón no mide expresión alélica humana.""")

    # 18 Ryr3 ------------------------------------------------------------
    slide("ryr3", "Ryr3: el gen con evidencia más fuerte de efecto del ozono", f"""
{eyebrow("03 · Hallazgos · ozono")}
<div class="fx-two wide-left">
<div><div class="fx-plot" id="plot-ryr3" style="height:560px"></div></div>
<div>
<div class="fx-stat"><b>q = {dec(S['ryr3_q'],3)}</b><span>LRT global de O₃ (4 gl)<br>p = {S['ryr3_p']:.1e}</span></div>
<ul class="fx-tight">
<li>Receptor de rianodina 3: canal de liberación de Ca²⁺ del retículo.</li>
<li>Entre los 8 genes con respuesta dependiente de la edad.</li>
<li>Cada punto es un animal; 24 en total.</li>
</ul>
<span class="tag t-measured">medido</span>
</div>
</div>
""", """Cada punto es un animal: log2(1 + conteo normalizado DESeq2). Las líneas horizontales son medias descriptivas; la evidencia estadística viene del modelo binomial negativo, no de la separación visual. Ryr3 es el gen con menor valor q en el LRT global y también aparece en el conjunto de respuesta dependiente de edad y en términos de señalización de calcio del enriquecimiento. Es una hipótesis atractiva (homeostasis de Ca²⁺ neuronal), pero con tres animales por estrato requiere validación independiente.""")

    # 19 olfactory -------------------------------------------------------
    mob = S["mob"]
    slide("bulbo", "Bulbo olfatorio: firma inflamatoria y glial en ambas dosis", f"""
{eyebrow("03 · Hallazgos · " + GEO("GSE186404") + " " + c("Wei2024"))}
<div class="fx-two wide-right">
<div>
<div class="fx-stat"><b>{mob['fdr3']} / {mob['fdr10']}</b><span>genes FDR &lt; 0,05<br>3 mg/kg ({mob['up3']}↑ {mob['down3']}↓) · 10 mg/kg ({mob['up10']}↑ {mob['down10']}↓)</span></div>
<ul class="fx-tight">
<li><b>Npas4 ↓ en ambas dosis</b> (gen de actividad neuronal).</li>
<li>3 mg/kg: Ccl12, Osmr, Lrg1, Il1r1, C3, <b>Ccr5</b> (receptor central del artículo).</li>
<li>10 mg/kg: Icam1, Cxcl10, <b>Gfap</b>, Lcn2, C5ar1, Gbp2.</li>
<li class="warn"><b>Dosis = lote</b>: no se comparan dosis entre sí.</li>
</ul>
<span class="tag t-measured">medido</span>
</div>
<div><div class="fx-plot" id="plot-mob" style="height:540px"></div><p class="fx-cap">log2FC en 3 mg/kg (x) vs 10 mg/kg (y) para genes FDR &lt; 0,05 en alguna dosis; cada dosis frente a sus propios controles.</p></div>
</div>
""", """El bulbo olfatorio es relevante por la ruta olfatoria de entrada de partículas. Ambas dosis muestran genes inflamatorios y de respuesta glial, y Npas4 disminuye en ambas. La mayoría de los genes cae en el cuadrante de igual dirección, lo que sugiere coherencia, pero como cada dosis está en su propio lote de secuenciación, la diferencia en número de genes (42 frente a 143) no puede atribuirse a la dosis. El reajuste en R DESeq2 confirma 42 de 44 y 142 de 146 genes. Con 3 animales PM por lote, estos resultados son exploratorios.""")

    # 20 spatial ---------------------------------------------------------
    slide("espacial", "Integración espacial: dónde se expresan los genes afectados", f"""
{eyebrow("04 · Integración")}
<div class="fx-two">
<div>
<table class="fx-table compact">
<thead><tr><th>Contraste</th><th>Genes FDR</th><th>En panel MERFISH</th></tr></thead>
<tbody>
<tr><td>Hipotálamo PM</td><td>11</td><td>1 (Tll1)</td></tr>
<tr><td>Corteza PM</td><td>1.167</td><td>{S['panel_aca']} ({S['panel_aca_up']}↑ · {S['panel_aca_down']}↓)</td></tr>
<tr><td>Hipocampo O₃ 3 m · APOE4</td><td>{o3['M3_E4']}</td><td>{S['panel_hip']}</td></tr>
<tr><td>Bulbo 3 mg/kg</td><td>{mob['fdr3']}</td><td>3 (Npas4, Ccnd2, Aqp1)</td></tr>
<tr><td>Bulbo 10 mg/kg</td><td>{mob['fdr10']}</td><td>22 (Gfap, Ptprc, Ctss, Serpina3n…)</td></tr>
</tbody></table>
</div>
<div class="fx-callout"><h3>Qué muestra y qué no</h3>
<p><b>Sí:</b> en qué estructuras y tipos celulares del cerebro de referencia se detecta cada gen en condiciones basales {c("Zhang2023")}.</p>
<p><b>No:</b> qué células respondieron. El «escenario PM₂.₅» de los visores multiplica la expresión basal por el efecto bulk: es una ilustración.</p>
<span class="tag t-inferred">inferido</span></div>
</div>
""", """La integración espacial está limitada por el panel MERFISH de 1.122 genes: sólo una fracción pequeña de los genes significativos puede ubicarse. Para hipotálamo es un solo gen. El atlas procede de un donante macho no expuesto, así que la proyección es una hipótesis anatómica sobre dónde podría ocurrir el cambio, nunca una medición de respuesta celular.""")

    # 21 tracts -----------------------------------------------------------
    trs2 = "".join(f"<tr><td>{t['es']}</td><td>{', '.join(t['regions']) or '—'}</td><td>{dec(t['vol'],2)}</td></tr>" for t in S["tracts"])
    slide("tractos", "Tractos de sustancia blanca que conectan las regiones estudiadas", f"""
{eyebrow("04 · Integración · CCFv3 " + c("Wang2020"))}
<div class="fx-two">
<table class="fx-table compact tracts"><thead><tr><th>Haz (CCFv3 2020)</th><th>Regiones</th><th>Volumen (mm³)</th></tr></thead><tbody>{trs2}</tbody></table>
<div class="fx-callout"><h3>Para qué sirve</h3><p>Da contexto anatómico a la idea de propagación entre regiones (p. ej., bulbo olfatorio → tracto olfatorio lateral; hipocampo ↔ hipotálamo por el fórnix).</p><p>Las líneas de proyección del visor provienen de experimentos de trazado Allen {c("Oh2014")}.</p><p class="warn">No se midió daño de sustancia blanca en ningún estudio incluido.</p><span class="tag t-inferred">inferido</span></div>
</div>
""", """Los tractos se extraen del volumen de anotación CCFv3 2020 a 25 µm y se muestran como superficies en los visores. No hay datos de sustancia blanca expuesta: esta capa es anatómica y sirve para conectar visualmente las regiones con resultados. La «simulación de vulnerabilidad de tractos» del visor es ilustrativa.""")

    # 22 network ---------------------------------------------------------
    slide("red", "Red de proyecciones inferida: ningún conjunto supera p < 0,05", f"""
{eyebrow("04 · Integración · Allen Connectivity " + c("Oh2014") + " × MERFISH " + c("Zhang2023"))}
<div class="fx-two wide-left">
<div><div class="fx-plot" id="plot-network" style="height:520px"></div><p class="fx-cap">Vulnerabilidad ponderada observada (◆) frente a la nula de 10.000 conjuntos aleatorios emparejados (media ± 1,96 DE). p de permutación al pasar el cursor.</p></div>
<div>
<p class="fx-formula">combinado(s→t) = w(s,t) · V(t)</p>
<ul class="fx-tight">
<li><i>w</i>: fracción de proyección de la región fuente s a la diana t.</li>
<li><i>V</i>: expresión basal estandarizada de los genes FDR del contraste en t.</li>
<li>Sólo {S['net_scored']} conjuntos con ≥ 3 genes en el panel; p mínimo = {dec(S['net_pmin'],3)}.</li>
</ul>
<span class="tag t-inferred">inferido</span>
</div>
</div>
""", """La pregunta es si las dianas a las que proyecta cada región expresan, de forma basal, más de lo esperado los genes afectados por la exposición. La respuesta es no a nivel de p < 0,05: los valores más bajos son 0,055 (corteza, genes ↑) y 0,059 (bulbo 10 mg/kg, genes ↓). Además, gran parte del peso queda dentro de la propia región fuente, y al excluirla los p suben a ~0,4. Es una herramienta de generación de hipótesis, explícitamente no causal: combina conectividad de ratones no expuestos con un atlas no expuesto.""")

    # 21-29 models: what was done with the data -----------------------------
    cap = S["captures"]
    pm = S["panel_match"]
    ex = S["examples"]
    M = '<span class="tag t-measured">medido</span>'
    R = '<span class="tag t-repro">reproducido</span>'
    SIM = '<span class="tag t-simulated">simulado</span>'
    INF = '<span class="tag t-inferred">inferido</span>'

    def plain(markup):
        return html.escape(re.sub("<[^>]+>", "", markup), quote=True)

    def zeros(name):
        """Caption line stating how many measured-zero cells the capture leaves out."""
        x = cap[name]["cells"]
        if not x:
            return ""
        return (f'<span class="fx-zero">Células con conteo medido 0 excluidas de la visualización '
                f'(n = {fmt(x["hidden"])} de {fmt(x["registered"])}; se dibujan {fmt(x["shown"])}), '
                f'no del análisis.</span>')

    def shot(name, title, text, tags, cls=""):
        x = cap[name]
        return (f'<figure class="fx-shot {cls}"><img src="{x["img"]}" alt="{plain(title)}" loading="lazy">'
                f'<figcaption><b>{title}</b> {text} {zeros(name)} {tags}</figcaption></figure>')

    def srcline(*items):
        return '<p class="fx-src"><span>Fuente y código</span> ' + " · ".join(items) + "</p>"

    def step(n, total=7):
        return ('<span class="fx-steps" aria-label="Paso ' + str(n) + f' de {total}">'
                + "".join("<i" + (' class="on"' if i == n else (' class="done"' if i < n else "")) + "></i>"
                          for i in range(1, total + 1)) + "</span>")

    slide("sec-modelos", "Modelos: qué se hizo con los datos",
          """<p class="fx-section-sub">Siete pasos, de la descarga verificada a la simulación y la red inferida</p>""",
          "Sección: cómo se construyó cada capa del trabajo, paso a paso, con su nivel de evidencia.",
          cls="section-slide", attrs='data-background-color="#0e3d7e"')

    road = [("1", "Datos públicos verificados", "GEO · ENA · MD5 y SHA-256", M, "download_data.py"),
            ("2", "Reanálisis reproducible", "DESeq2 · limma · reproducción", M + " " + R, "run_analysis.py"),
            ("3", "Del efecto bulk al atlas", "Ensembl ID · CCF · E × 2<sup>β</sup>", SIM, "build_cortex_spatial_viewer.py"),
            ("4", "Medido vs simulado", "mismas células, dos paneles", M + " " + SIM, "capture_report_3d.py"),
            ("5", "Tractos de sustancia blanca", f"{len(S['tracts'])} haces del CCFv3", INF, "build_fiber_tract_assets.py"),
            ("6", "Conectividad Allen", "trayectorias · reflejo de hemisferio", INF, "build_allen_streamlines.py"),
            ("7", "Red inferida", "w × V · 10.000 permutaciones", INF, "analyze_network_inference.py")]
    cards = "".join(f'<div class="fx-road-step"><div class="fx-road-n">{n}</div><h3>{t}</h3><p>{d}</p>'
                    f'<div class="fx-road-tag">{tg}</div><p class="fx-road-script">{script(sc)}</p></div>'
                    for n, t, d, tg, sc in road)
    slide("modelos-ruta", "Hoja de ruta: de lo reproducible a la simulación", f"""
{eyebrow("05 · Modelos · hoja de ruta")}
<div class="fx-road">{cards}</div>
<div class="fx-levels">
 <div>{M}<p>Estadística sobre los <b>animales expuestos y control</b> de cada estudio.</p></div>
 <div>{R}<p>Recalcula un resultado <b>publicado</b> con los mismos animales: verifica el cálculo.</p></div>
 <div>{SIM}<p>Escenario <b>construido</b>: expresión basal del atlas × efecto bulk. No es una medición.</p></div>
 <div>{INF}<p>Integración con <b>anatomía y conectividad de ratones no expuestos</b>: genera hipótesis.</p></div>
</div>
""", """Esta hoja de ruta ordena lo que se hizo con los datos. Los pasos 1 y 2 trabajan con los animales de cada estudio y producen resultados medidos y reproducidos. Desde el paso 3 empieza la parte construida: el efecto estimado en animales se proyecta sobre un atlas espacial de un ratón no expuesto, lo que da un escenario simulado, y después se combina con anatomía de sustancia blanca y conectividad de ratones silvestres, lo que da resultados inferidos. La etiqueta de color aparece en cada diapositiva siguiente para que quede claro en qué nivel estamos. Cada tarjeta nombra el script del repositorio que ejecuta ese paso.""", cls="fx-wide")

    slide("modelos-1-datos", "Paso 1 · Datos públicos, descargados y verificados", f"""
{eyebrow("05 · Modelos · paso 1 de 7")}{step(1)}
<div class="fx-two wide-left">
<div>
<div class="fx-flow">
 <div class="fx-node src"><b>Repositorios</b><span>NCBI GEO / SRA · ArrayExpress / ENA</span><span class="fx-accs">{GEO("GSE145840")} {GEO("GSE297423")} {GEO("GSE93967")} {AE} {GEO("GSE186404")}</span></div>
 <div class="fx-arrow">→</div>
 <div class="fx-node"><b>Descarga</b><span>URL, bytes y MD5 del servidor</span><span>{script("download_data.py", "fetch_geo_candidates.py")}</span></div>
 <div class="fx-arrow">→</div>
 <div class="fx-node"><b>Manifiesto</b><span>{S['manifest_files']} archivos · {dec(S['manifest_gb'],1)} GB</span><span><a href="{GH}metadata/download_manifest.csv" target="_blank" rel="noopener"><code>download_manifest.csv</code></a></span></div>
 <div class="fx-arrow">→</div>
 <div class="fx-node ok"><b>Recibos</b><span>SHA-256 de cada entrada usada: {S['receipts']} registros</span><span>{script("verify_repository.py")}</span></div>
</div>
<ul class="fx-tight">
<li>Se analiza lo que cada autor depositó: <b>conteos</b> (hipotálamo, corteza, bulbo), <b>señal normalizada</b> (miRNA) o <b>FASTQ crudos</b> (ozono).</li>
<li>Si una huella digital no coincide, el análisis se detiene; ningún archivo se edita a mano.</li>
<li>Los candidatos sin réplicas o con confusión técnica quedan registrados como descartados, no silenciados.</li>
</ul>
</div>
<div class="fx-callout"><h3>Qué garantiza este paso</h3><p>Que cualquier persona obtenga <b>exactamente los mismos archivos</b> y pueda comprobarlo por su huella digital.</p><p>Todavía no dice nada sobre biología: es la base de todo lo demás.</p>{M}</div>
</div>
{srcline("depósitos de " + c("Rajagopalan2020", "Zhang2025", "Ku2017", "Nakamya2025", "Wei2024"), f'<a href="{GH}metadata/download_receipts.csv" target="_blank" rel="noopener"><code>metadata/download_receipts.csv</code></a>')}
""", f"""Primer paso: obtener los datos de forma verificable. Los cinco estudios vienen de NCBI GEO/SRA y de ArrayExpress/ENA. Los scripts download_data.py y fetch_geo_candidates.py descargan cada archivo y registran URL, tamaño y MD5 en metadata/download_manifest.csv: {S['manifest_files']} archivos y {dec(S['manifest_gb'],1)} GB. verify_repository.py recalcula la huella SHA-256 de cada entrada usada, {S['receipts']} registros. Qué se analiza depende de lo que el autor depositó: conteos por muestra en hipotálamo, corteza y bulbo olfatorio; señal de microarray normalizada en miRNA; y FASTQ crudos en ozono, el único estudio que se reprocesa desde lecturas. Si una huella no coincide, el análisis se detiene.""", cls="fx-wide")

    hy, aca, o3, mob = S["hy"], S["aca"], S["o3"], S["mob"]
    slide("modelos-2-reanalisis", "Paso 2 · Reanálisis reproducible: control de calidad, modelo y reproducción", f"""
{eyebrow("05 · Modelos · paso 2 de 7")}{step(2)}
<div class="fx-branches">
 <div class="fx-branch"><h3>Conteos depositados</h3><p class="fx-small">hipotálamo · corteza · bulbo</p><ol><li>Filtro: ≥ 10 conteos en ≥ n del grupo menor</li><li>Binomial negativa <code>~condición</code>; Wald y BH {c("Love2014","Muzellec2023","Benjamini1995")}</li><li>Reajuste independiente en R DESeq2 1.50.2</li></ol><p class="fx-out">HY {hy['fdr']} · ACA {fmt(aca['fdr'])} · MOB {mob['fdr3']} y {mob['fdr10']} genes FDR</p>{script("analyze_hypothalamus.py", "analyze_cortex.py", "analyze_pm_candidates.py")}</div>
 <div class="fx-branch"><h3>FASTQ crudos</h3><p class="fx-small">hipocampo · ozono</p><ol><li>fastp {c("Chen2018")} → Salmon {c("Patro2017")} → tximport {c("Soneson2015")}</li><li>GLM <code>~edad×genotipo×O₃</code>: Wald por estrato, LRT global y de interacción</li></ol><p class="fx-out">3 m · APOE4 {o3['M3_E4']} genes · LRT global {o3['lrt']}</p>{script("ozone_pipeline.py", "analyze_ozone.R")}</div>
 <div class="fx-branch"><h3>Señal de microarray</h3><p class="fx-small">hipocampo · miRNA</p><ol><li>Se conserva la señal cuantílica depositada, sin re-normalizar</li><li>limma <code>~0+condición</code>, t moderado {c("Ritchie2015")}</li></ol><p class="fx-out">1 miRNA FDR con 1 mg/kg · 0 con 5 mg/kg</p>{script("analyze_mirna.R")}</div>
 <div class="fx-branch repro"><h3>Reproducción de autores</h3><p class="fx-small">los mismos animales</p><ol><li>Corteza: código de Zenodo {c("Zenodo2025")}, <b>Jaccard = 1,0</b> en los 4 contrastes</li><li>Bulbo: R confirma 42/44 y 142/146 genes</li><li>Ozono: lista publicada recuperada exacta</li></ol>{script("replicate_pm_papers.R", "replicate_mirna_ozone.R")}</div>
</div>
<div class="fx-levels two"><div>{M}<p>Las tres primeras columnas: contrastes expuesto vs control con el <b>animal</b> como unidad.</p></div><div>{R}<p>La cuarta: verifica el cálculo publicado. <b>No</b> es replicación biológica.</p></div></div>
""", """Segundo paso: el reanálisis, con tres ramas según el tipo de dato. Para conteos depositados se filtran genes poco expresados y se ajusta un modelo binomial negativo con PyDESeq2, con corrección de Benjamini-Hochberg, y cada resultado se vuelve a ajustar de forma independiente en R con DESeq2. El ozono parte de FASTQ: recorte con fastp, cuantificación con Salmon contra GENCODE M25 con decoys, tximport con offsets de longitud, y después un modelo factorial completo de edad por genotipo por exposición. El microarray de miRNA conserva la señal depositada y usa limma, porque la escala no está documentada como log2. La cuarta columna es de otra naturaleza: recalcula los resultados publicados con los mismos animales. En corteza la coincidencia con el código de los autores es exacta. Estos son los resultados que ya vimos en la sección de hallazgos.""", cls="fx-wide")

    rows_c = "".join(f"<tr><td>{r}</td><td>{d}</td><td>{fmt(n)}</td><td>{fmt(m)} <span class='fx-small'>({k})</span></td><td>{f}</td></tr>"
                     for r, d, n, m, k, f in (
                         ("Hipotálamo", "división HY", S["sp_hy"], pm["HY"], "símbolo", "1 (Tll1)"),
                         ("Corteza cingulada", "ACAd + ACAv", S["sp_aca"], pm["ACA"], "Ensembl ID", str(S["panel_aca"])),
                         ("Hipocampo", "CA1–CA3 + giro dentado", S["sp_hip"], pm["HIP"], "Ensembl ID", f"{S['panel_hip']} (3 m · APOE4)"),
                         ("Bulbo olfatorio", "MOB", S["sp_mob"], pm["MOB"], "Ensembl ID", "3 (3 mg/kg) y 22 (10 mg/kg)")))
    slide("modelos-3-atlas", "Paso 3 · Del efecto bulk al atlas: cómo se construye el escenario", f"""
{eyebrow("05 · Modelos · paso 3 de 7")}{step(3)}
<div class="fx-two wide-left">
<div>
<table class="fx-table compact">
<thead><tr><th>Región</th><th>Selección en el CCF</th><th>Células MERFISH</th><th>Genes del panel emparejados</th><th>De ellos, FDR &lt; 0,05</th></tr></thead>
<tbody>{rows_c}</tbody></table>
<ol class="fx-tight fx-numbered">
<li><b>Emparejar</b> los {fmt(1122)} genes del panel MERFISH {c("Zhang2023")} con la tabla bulk por <b>Ensembl ID exacto</b>; en hipotálamo por símbolo, porque la matriz depositada sólo trae símbolos.</li>
<li><b>Seleccionar células</b> del donante Zhuang-ABCA-2 según su estructura en el CCFv3 {c("Wang2020")}.</li>
<li><b>Multiplicar</b> el conteo medido de cada célula por el cambio bulk estimado de la región.</li>
</ol>
</div>
<div class="fx-callout">
<p class="fx-formula big">E<sub>escenario</sub>(c,g) = E<sub>ref</sub>(c,g) × 2<sup>β<sub>g</sub></sup></p>
<table class="fx-mini"><tr><td><b>Central</b></td><td>β = log2FC regularizado, apeGLM {c("Zhu2019")}</td></tr>
<tr><td><b>Límite inferior</b></td><td>β = log2FC<sub>MLE</sub> − 1,96 · EE</td></tr>
<tr><td><b>Límite superior</b></td><td>β = log2FC<sub>MLE</sub> + 1,96 · EE</td></tr></table>
<p class="fx-small">Un solo β por gen y región: el <b>mismo factor en todas las células</b>. Una célula con conteo medido 0 permanece en 0, por eso puede ocultarse sin alterar el escenario.</p>
{SIM}</div>
</div>
{srcline(script("build_spatial_viewer.py", "build_cortex_spatial_viewer.py", "build_hippocampus_spatial_viewer.py", "build_olfactory_spatial_viewer.py"))}
""", f"""Tercer paso: el puente entre animales y atlas, y el punto donde el trabajo pasa de medir a construir. El atlas MERFISH mide {fmt(1122)} genes por célula en un ratón macho no expuesto. Cada gen del panel se empareja con el resultado bulk por identificador Ensembl exacto, salvo en hipotálamo, donde la matriz depositada sólo trae símbolos. Las células se eligen por su estructura anatómica en el CCFv3: división hipotalámica; ACAd y ACAv; CA1 a CA3 y giro dentado; bulbo olfatorio principal. Después el escenario multiplica el conteo medido de cada célula por dos elevado a beta, el cambio bulk del gen: central con el log2FC regularizado, y los dos límites con el intervalo de Wald del 95 por ciento de la estimación MLE. El supuesto es fuerte y explícito: el mismo cambio en todas las células de la región, que es precisamente lo que un dato bulk no puede distinguir. Nótese que una célula con conteo cero sigue en cero en el escenario; por eso ocultarlas en la figura no cambia nada del cálculo.""", cls="fx-wide")

    slide("modelos-4-medido-simulado", "Paso 4 · Referencia medida frente a escenario simulado", f"""
{eyebrow("05 · Modelos · paso 4 de 7")}{step(4)}
<div class="fx-shots">
{shot("3d_03_corteza_Fosb_tractos", "Corteza cingulada · <i>Fosb</i> ↑", f"Izquierda, conteos medidos; derecha, × {dec(ex['Fosb']['mult'])} (central; IC del 95 % {dec(ex['Fosb']['lo'])}–{dec(ex['Fosb']['hi'])}×). Mismas células, misma geometría y misma escala de color.", M + " " + SIM)}
{shot("3d_01_hipotalamo_Tll1_tractos", "Hipotálamo · <i>Tll1</i> ↓", f"Izquierda, conteos medidos; derecha, × {dec(ex['Tll1']['mult'])} (central; IC del 95 % {dec(ex['Tll1']['lo'])}–{dec(ex['Tll1']['hi'])}×).", M + " " + SIM)}
</div>
<p class="fx-foot">El panel derecho <b>no es un dato</b>: es el izquierdo reescalado por un número estimado en animales. Responde «dónde se expresa este gen», no «qué célula respondió».</p>
""", f"""Así se ve el paso 3. Cada captura tiene dos paneles con las mismas células, la misma geometría y la misma escala de color: a la izquierda los conteos medidos del atlas y a la derecha el escenario simulado. Fosb en corteza cingulada queda multiplicado por {dec(ex['Fosb']['mult'])} en el escenario central, y Tll1 en hipotálamo por {dec(ex['Tll1']['mult'])}, es decir disminuye. En estas capturas se ocultan las células con conteo medido cero para que la anatomía y las células con señal se lean con claridad; la leyenda indica cuántas se ocultan, y conviene decirlo en voz alta: se excluyen de la visualización, nunca del análisis. Que el panel derecho cambie por igual en todas partes es la consecuencia directa del supuesto del paso anterior.""", cls="fx-wide")

    chips = "".join(f'<span class="fx-chip">{t["es"]} <em>{dec(t["vol"],2)} mm³</em></span>' for t in S["tracts"])
    slide("modelos-5-tractos", "Paso 5 · Tractos de sustancia blanca del CCFv3", f"""
{eyebrow("05 · Modelos · paso 5 de 7")}{step(5)}
<div class="fx-shots">
{shot("3d_05_hipocampo_O3_M3E4_Epha6_fimbria", "Hipocampo · O₃ 3 m APOE4 · <i>Epha6</i> ↓", "Fimbria y álveo, fórnix y comisuras hipocampales alrededor de CA1–CA3 y el giro dentado.", M + " " + SIM + " " + INF)}
{shot("3d_06_bulbo_10mgkg_Gfap_LOT", "Bulbo olfatorio · 10 mg/kg · <i>Gfap</i> ↑", "Tracto olfatorio lateral y capa del nervio olfatorio: la vía de entrada propuesta para las partículas.", M + " " + SIM + " " + INF)}
</div>
<div class="fx-chips">{chips}</div>
{srcline(c("Wang2020"), script("build_fiber_tract_assets.py"))}
""", f"""Quinto paso: contexto anatómico. Del volumen de anotación CCFv3 2020 a 25 micrómetros se extraen {len(S['tracts'])} haces de sustancia blanca, se reconstruyen como superficies y se muestran con su volumen. Sirven para conectar visualmente las regiones con resultados: hipocampo con hipotálamo por el fórnix, o bulbo olfatorio con la corteza piriforme por el tracto olfatorio lateral. Es importante ser explícito: ninguno de los estudios incluidos midió sustancia blanca en animales expuestos, así que esta capa es anatomía de referencia y sólo sirve para situar hipótesis. Las capturas también excluyen de la visualización las células con conteo medido cero.""", cls="fx-wide")

    slide("modelos-6-conectividad", "Paso 6 · Conectividad Allen: trayectorias de proyección", f"""
{eyebrow("05 · Modelos · paso 6 de 7")}{step(6)}
<div class="fx-two wide-left">
<div class="fx-shots">
{shot("3d_04_corteza_Fosb_conectividad_cerebro", "Corteza cingulada · cerebro completo", f"Las {S['exp_aca']} inyecciones en ACA y sus trayectorias de proyección.", INF)}
{shot("3d_09_bulbo_10mgkg_Gfap_cerebro", "Bulbo olfatorio · cerebro completo", f"Sólo {S['exp_mob']} experimento de tipo silvestre en MOB: su red es muy incierta.", INF)}
</div>
<div class="fx-callout">
<h3>Cómo se construyen</h3>
<ul class="fx-tight">
<li>Experimentos de trazado del Allen Mouse Brain Connectivity Atlas {c("Oh2014")}, <b>sólo de tipo silvestre</b> (sin línea Cre).</li>
<li>Inyecciones por región fuente: ACA {S['exp_aca']}, HY {S['exp_hy']}, HIP {S['exp_hip']}, MOB {S['exp_mob']}.</li>
<li>Las inyecciones se hicieron en el hemisferio derecho y las células del atlas cubren un hemisferio: el visor <b>refleja</b> las trayectorias respecto de la línea media (ML = 5,7 mm), y la opción puede desactivarse.</li>
<li>Es anatomía de ratones <b>no expuestos</b>: no muestra por dónde viaja un contaminante.</li>
</ul>
{INF}</div>
</div>
{srcline(c("Oh2014"), script("build_allen_streamlines.py"))}
""", """Sexto paso: la conectividad. Se usan experimentos de trazado anterógrado del Allen Connectivity Atlas con inyección principal en cada región estudiada, restringidos a animales de tipo silvestre para no mezclar líneas Cre con poblaciones celulares distintas. Las trayectorias se dibujan en el mismo sistema de coordenadas que las células. Como las inyecciones están en el hemisferio derecho y las células registradas cubren un hemisferio, el visor refleja las trayectorias respecto de la línea media para que se superpongan; es una casilla que se puede desactivar. El bulbo olfatorio tiene un solo experimento silvestre, de modo que cualquier lectura de su red debe presentarse como muy incierta. Y de nuevo: son animales no expuestos, así que esto no demuestra propagación de nada.""", cls="fx-wide")

    slide("modelos-7-red", "Paso 7 · Red de proyecciones inferida: ningún conjunto supera p < 0,05", f"""
{eyebrow("05 · Modelos · paso 7 de 7")}{step(7)}
<div class="fx-two wide-right">
<div>
<p class="fx-formula">combinado(s→t) = w(s,t) · V(t)</p>
<ul class="fx-tight">
<li><i>w</i>: volumen de proyección normalizado de la fuente <i>s</i> al destino <i>t</i> {c("Oh2014")}.</li>
<li><i>V</i>: expresión basal estandarizada (z) en <i>t</i> de los genes con FDR &lt; 0,05 del contraste {c("Zhang2023")}.</li>
<li>Nula: {fmt(10000)} conjuntos aleatorios del panel, del mismo tamaño y emparejados por decil de expresión; BH entre destinos.</li>
<li>Sólo {S['net_scored']} conjuntos tienen ≥ 3 genes en el panel; <b>p mínimo = {dec(S['net_pmin'],3)}</b>, y al excluir la propia región fuente sube a ≈ 0,4.</li>
</ul>
<p class="fx-foot warn">Conectividad de ratones no expuestos × atlas no expuesto: hipótesis anatómica, no causalidad.</p>
</div>
<div class="fx-shots two">
{shot("3d_07_red_ACA_up", "Desde la corteza cingulada (genes ↑)", "Destinos coloreados por w·V.", INF)}
{shot("3d_08_red_HIP_M3E4_down", "Desde el hipocampo (O₃ 3 m APOE4, genes ↓)", "Sólo 4 genes del conjunto están en el panel.", INF)}
</div>
</div>
{srcline(script("analyze_network_inference.py", "build_network_viewer.py"))}
""", """Séptimo y último paso: la red inferida, que es la capa más alejada del dato y la que más cuidado requiere al presentar. Para cada región fuente se combina cuánto proyecta a cada destino, w, con cuánto se expresan basalmente allí los genes afectados por la exposición, V. La pregunta es si los destinos de la proyección expresan esos genes más de lo esperado por azar, y se contesta con diez mil conjuntos aleatorios del mismo tamaño emparejados por nivel de expresión. La respuesta es que no: ningún conjunto llega a p menor que 0,05, los valores más bajos son 0,055 en corteza y 0,059 en bulbo con 10 mg/kg, y al excluir la propia región fuente suben a alrededor de 0,4, lo que indica que gran parte del peso estaba dentro de la región de origen. Es explícitamente una herramienta de generación de hipótesis.""", cls="fx-wide")

    # 23 viewers ---------------------------------------------------------
    slide("visores", "Visores 3D", f"""
<div class="vw-tabs" role="tablist">
 <button role="tab" data-viewer="../assets/viewer/index-es.html?hidezero=1" aria-selected="true">Hipotálamo</button>
 <button role="tab" data-viewer="../assets/viewer-cortex/index-es.html?hidezero=1">Corteza cingulada</button>
 <button role="tab" data-viewer="../assets/viewer-hippocampus/index-es.html?hidezero=1">Hipocampo · O₃</button>
 <button role="tab" data-viewer="../assets/viewer-olfactory/index-es.html?hidezero=1">Bulbo olfatorio</button>
 <button role="tab" data-viewer="../assets/viewer-network/index-es.html">Red de proyecciones</button>
 <span class="vw-actions"><button type="button" class="vw-full">Pantalla completa</button><a class="vw-open" href="#" target="_blank" rel="noopener">Abrir en pestaña</a></span>
</div>
<div class="vw-stage"><iframe class="vw-frame" title="Visor 3D" data-viewer-src="../assets/viewer/index-es.html?hidezero=1" allow="fullscreen" allowfullscreen></iframe><div class="vw-status">Cargando visor…</div></div>
<p class="fx-cap">Células MERFISH medidas (donante no expuesto) + escenario ilustrativo + tractos. Los visores se abren aquí con <b>«Ocultar células con conteo medido cero»</b> ya marcado (<code>?hidezero=1</code>): quítelo para ver todas las células registradas. Arrastrar para rotar; clic fuera del visor para volver a navegar con el teclado. <span class="tag t-measured">medido</span> <span class="tag t-simulated">simulado</span> <span class="tag t-inferred">inferido</span></p>
""", """Los visores se cargan sólo cuando esta diapositiva está activa, para no consumir memoria, y se abren con el filtro de conteo cero activado mediante el parámetro hidezero=1 de la URL, para que sobre la anatomía sólo se vean células con señal medida; la casilla puede desmarcarse en vivo y el resto del sitio mantiene el comportamiento por omisión. Cada pestaña abre un visor distinto: hipotálamo, corteza cingulada, hipocampo con los cuatro estratos de ozono, bulbo olfatorio con las dos dosis, y la red de proyecciones inferida. Si el navegador bloquea archivos locales, servir la carpeta docs con «python3 -m http.server» y abrir localhost. Recordar al público que lo que se ve es la referencia no expuesta y un escenario ilustrativo.""", cls="fx-wide")

    # 24 section ---------------------------------------------------------
    slide("sec-interpretacion", "Interpretación", """<p class="fx-section-sub">Mensajes, límites y reproducibilidad</p>""",
          "Sección: interpretación.", cls="section-slide", attrs='data-background-color="#0e3d7e"')

    # 25 key messages ----------------------------------------------------
    slide("mensajes", "Mensajes clave", f"""
<ol class="fx-msgs">
<li><b>La corteza cingulada muestra la respuesta transcriptómica más amplia</b> a PM₂.₅ intranasal (1.167 genes), con chaperonas del retículo y Xbp1 {c("Zhang2025")}.</li>
<li><b>El bulbo olfatorio responde con genes inflamatorios y gliales</b> en ambas dosis; Npas4 disminuye en las dos {c("Wei2024")}.</li>
<li><b>El efecto del ozono en hipocampo depende del contexto</b>: concentrado en 3 meses · APOE4; Ryr3 lidera el LRT global {c("Nakamya2025")}.</li>
<li><b>Hipotálamo y miRNA dan señales pequeñas y frágiles</b> (11 genes que dependen de cada animal PM; 1 miRNA) {c("Rajagopalan2020","Ku2017")}.</li>
<li><b>La reproducción computacional es exacta en corteza</b> y parcial donde faltan insumos de los autores.</li>
<li><b>La integración espacial y de red orienta hipótesis</b>, pero no alcanza significancia y no mide respuesta celular.</li>
</ol>
""", """Seis mensajes, ordenados por fuerza de evidencia. Los tres primeros son resultados medidos con FDR controlado; el cuarto subraya la fragilidad; el quinto separa reproducción de replicación; el sexto delimita la parte inferida del proyecto.""")

    # 26 limitations -----------------------------------------------------
    slide("limitaciones", "Limitaciones", f"""
<div class="fx-grid2">
<div class="fx-lim"><h3>Tamaño muestral</h3><p>3–4 animales por grupo en todos los contrastes; poder bajo y resultados sensibles a un animal (hipotálamo).</p></div>
<div class="fx-lim"><h3>Confusión de diseño</h3><p>Bulbo olfatorio: dosis anidada en lote. GSE292770: tratamiento confundido con preparación de bibliotecas (descartado).</p></div>
<div class="fx-lim"><h3>Heterogeneidad</h3><p>Vías, dosis, cepas (incluye α-sinucleína humanizada y APOE humanizado), edades y plataformas distintas; casi sólo machos.</p></div>
<div class="fx-lim"><h3>Atlas sin exposición</h3><p>Un donante macho no expuesto; panel de 1.122 genes; conectividad de ratones silvestres no expuestos.</p></div>
<div class="fx-lim"><h3>Insumos incompletos</h3><p>Hipotálamo: sin factores RUVg; corteza: sexo no informado y marcadores Y discordantes; NO₂: sin datos por muestra.</p></div>
<div class="fx-lim"><h3>Tejido bulk</h3><p>Cambios de composición celular y de regulación no pueden separarse.</p></div>
</div>
""", """Las limitaciones son estructurales de los datos públicos disponibles y no se resuelven con más análisis de los mismos archivos. Las más importantes para la discusión: tamaño muestral, confusión dosis-lote en bulbo olfatorio, el descarte de GSE292770 por confusión técnica y que todas las referencias espaciales son de animales no expuestos.""")

    # 27 cannot conclude --------------------------------------------------
    slide("no-concluir", "Lo que NO se puede concluir", f"""
<ul class="fx-no">
<li>Que un contaminante <b>causa</b> el cambio en un tipo celular concreto: ninguna medición unicelular o espacial es de animales expuestos.</li>
<li>Una <b>relación dosis-respuesta</b> en bulbo olfatorio: cada dosis está en su propio lote.</li>
<li>Que la respuesta al ozono <b>difiere por genotipo APOE</b>: el LRT de interacción genotipo × exposición no tiene genes FDR &lt; 0,05.</li>
<li>Un <b>efecto de NO₂</b>: no hay matriz de expresión pública por muestra.</li>
<li>Que la exposición <b>se propaga</b> por la red de proyecciones: la red es inferida y no significativa.</li>
<li>Que una región es <b>más vulnerable</b> que otra por tener más genes significativos: diseños, n y vías no son comparables.</li>
<li>Una <b>replicación biológica</b> de los artículos: la reproducción usa los mismos animales.</li>
</ul>
""", """Esta diapositiva es la más importante para defender el trabajo frente a sobreinterpretaciones. Cada punto corresponde a un límite concreto del diseño o de los datos y tiene su respaldo en diapositivas anteriores.""")

    # 8a projections / next steps -----------------------------------------------
    proj = [
        ("Más animales por grupo",
         "n = 3–4: en hipotálamo, quitar un animal expuesto deja 0–1 genes",
         "n fijado por potencia a partir de las dispersiones ya observadas"),
        ("Ambos sexos",
         "casi sólo machos; en corteza el sexo no se informa y los marcadores del Y discrepan",
         "machos y hembras balanceados, con sexo verificado por Xist y genes del cromosoma Y"),
        ("Inhalación a concentraciones ambientales",
         "vías intranasal y orofaríngea con dosis en mg/kg no comparables entre estudios",
         "aerosol inhalado con dosimetría (µg/m³ · h) y aire filtrado como control"),
        ("Dosis separada del lote",
         "en bulbo olfatorio cada dosis está anidada en su propio lote de secuenciación",
         "varias dosis aleatorizadas dentro de cada lote, con controles compartidos"),
        ("NO₂ con datos abiertos",
         "sin matriz pública por muestra: ningún resultado de NO₂ en este trabajo",
         "solicitar los datos a los autores y depositar conteos por muestra"),
        ("Medición celular en animales expuestos",
         "el atlas y la conectividad son de ratones no expuestos: el escenario es construido",
         "transcriptómica espacial y de núcleo único en los propios animales expuestos"),
    ]
    rows_p = "".join(f'<tr><td>{a}</td><td class="lim">{b}</td><td class="fix">{d}</td></tr>' for a, b, d in proj)
    slide("proyecciones", "Proyecciones: qué validaría o refutaría estas hipótesis", f"""
{eyebrow("05 · Proyecciones")}
<table class="fx-table fx-next">
<thead><tr><th>Qué agregar</th><th>Limitación actual</th><th>Cómo se resuelve</th></tr></thead>
<tbody>{rows_p}</tbody></table>
<p class="fx-foot">Las tres hipótesis más concretas para poner a prueba: <b>estrés del retículo en corteza cingulada</b> (Hspa5, Pdia4, Xbp1), <b>respuesta glial e inflamatoria en bulbo olfatorio</b> (Gfap, Ccr5, Npas4 ↓) y <b>Ryr3 / homeostasis de calcio en hipocampo tras ozono</b>.</p>
""", """Esta diapositiva ordena los siguientes pasos por la limitación que resuelve cada uno, no por lo ambicioso que suene. El tamaño muestral es el primero: con tres o cuatro animales por grupo, varios de estos resultados dependen de un solo animal, y un diseño con n calculado por potencia sobre las dispersiones ya estimadas aquí resolvería eso sin cambiar nada más. El segundo es el sexo: casi todos los estudios son de machos, y en corteza el sexo no está informado. El tercero es la exposición: pasar de instilación intranasal u orofaríngea a inhalación con dosimetría permite comparar con exposiciones humanas. El cuarto es puramente de diseño: separar dosis de lote. Para NO₂ no hace falta un experimento nuevo, sino acceso a los datos. Y el último es el que convertiría la parte simulada de este trabajo en medición: medir células en los animales expuestos, no en un atlas de referencia.""")

    # 8b the ideal experiment ---------------------------------------------------
    ideal = [
        ("Cohortes", "C57BL/6J, APOE3/APOE4 humanizado y α-sinucleína humana; machos y hembras; dos edades",
         "cepas y edades heterogéneas entre estudios, casi sólo machos"),
        ("Exposición", "cámaras de inhalación: PM₂.₅, NO₂ y O₃ por separado y combinados; dosimetría continua; curva dosis–respuesta y varios tiempos",
         "vías y dosis no comparables; sin datos de NO₂; dosis confundida con lote"),
        ("Tamaño muestral", "n por grupo calculado por potencia con las dispersiones observadas aquí; aleatorización y cegado del procesamiento",
         "n = 3–4; resultados sensibles a un animal"),
        ("Ómica espacial in situ", "MERFISH, Xenium o Visium HD <b>en los animales expuestos</b>, panel ampliado más allá de 1.122 genes",
         "el atlas espacial es de un donante no expuesto; el escenario es simulado"),
        ("Núcleo único", "snRNA-seq de las mismas regiones y animales, con deconvolución del tejido bulk",
         "en tejido bulk no se separan cambios de regulación de cambios de composición"),
        ("Sustancia blanca", "DTI y tractografía in vivo y ex vivo; histología de mielina (MBP, Nfasc); trazadores de conectividad en los expuestos",
         "los tractos y la conectividad provienen de atlas de ratones no expuestos"),
        ("Fenotipo", "conducta (memoria espacial, olfato, ansiedad) y biomarcadores en sangre en los mismos animales",
         "no hay enlace entre los cambios de expresión y una consecuencia funcional"),
        ("Multi-ómica", "proteómica, metabolómica y epigenoma de las mismas muestras",
         "la inferencia funcional depende sólo de enriquecimiento de ARN"),
        ("Análisis y datos", "preregistro del plan estadístico; datos y código abiertos FAIR, con conteos por muestra y metadatos completos",
         "insumos faltantes (factores RUVg, sexo) impiden reproducir algunos resultados"),
    ]
    rows_i = "".join(f'<tr><td><b>{a}</b></td><td>{b}</td><td class="lim">{d}</td></tr>' for a, b, d in ideal)
    slide("experimento-ideal", "El experimento ideal (sin límite de presupuesto)", f"""
{eyebrow("05 · Proyecciones · diseño")}
<table class="fx-table fx-ideal">
<thead><tr><th>Componente</th><th>Qué incluiría</th><th>Qué limitación de hoy resuelve</th></tr></thead>
<tbody>{rows_i}</tbody></table>
<p class="fx-foot">Un único estudio con estos elementos reemplazaría las tres capas de este trabajo —<span class="tag t-measured">medido</span> <span class="tag t-simulated">simulado</span> <span class="tag t-inferred">inferido</span>— por una sola: <b>todo medido en los mismos animales</b>.</p>
""", """Si no hubiera restricciones de presupuesto, el diseño que resolvería las limitaciones de este trabajo tiene nueve componentes, y cada uno responde a una limitación concreta de las diapositivas anteriores. Cohortes con las tres genéticas relevantes, ambos sexos y dos edades, para separar efecto de contexto. Exposición por inhalación con dosimetría, los tres contaminantes por separado y combinados, con curva dosis-respuesta y varios tiempos, y con dosis aleatorizada dentro de cada lote. Tamaño muestral calculado por potencia usando las dispersiones que este reanálisis ya estimó: esa es una contribución directa de este trabajo al diseño del siguiente. Transcriptómica espacial in situ y núcleo único en los propios animales expuestos: eso es lo que convertiría el escenario simulado en medición y permitiría decir qué tipo celular responde. Imagen de difusión y tractografía con histología de mielina para la parte de sustancia blanca, que hoy es puramente anatómica. Conducta y biomarcadores para unir expresión con consecuencia. Multi-ómica para no depender sólo del ARN. Y finalmente preregistro y datos abiertos FAIR con conteos por muestra, que es exactamente lo que faltó para reproducir el hipotálamo y lo que impidió analizar NO₂.""", cls="fx-wide")

    # 28 reproducibility ---------------------------------------------------
    env = S["env"]
    pk = env["packages"]
    slide("reproducibilidad", "Reproducibilidad", f"""
<div class="fx-two">
<div>
<pre class="fx-cmd"><code># 1. datos (manifiesto + MD5)
python3 scripts/download_data.py
python3 scripts/fetch_geo_candidates.py
python3 scripts/download_spatial_atlas.py
# 2. análisis
python3 scripts/run_analysis.py
Rscript scripts/analyze_ozone.R
python3 scripts/analyze_network_inference.py
# 3. verificación e informe
python3 scripts/verify_repository.py
python3 scripts/render_docs.py
python3 scripts/build_findings_slides.py --render</code></pre>
</div>
<div>
<table class="fx-table compact"><tbody>
<tr><td>Repositorio</td><td><a href="{REPO}" target="_blank" rel="noopener">GitHub · Air-Pollution-Brain-Omics-Mouse</a></td></tr>
<tr><td>Informe</td><td><a href="{SITE}es/" target="_blank" rel="noopener">sitio Quarto (ES)</a></td></tr>
<tr><td>Python</td><td>{env['python'].split()[0]} · PyDESeq2 {pk['pydeseq2']} · pandas {pk['pandas']} · GSEApy {pk['gseapy']} · Plotly {pk['plotly']}</td></tr>
<tr><td>R</td><td>R 4.5.2 · DESeq2 1.50.2 · limma · apeglm</td></tr>
<tr><td>Cuantificación</td><td>fastp · Salmon 2.5.1 · GENCODE M25</td></tr>
<tr><td>Render</td><td>Quarto 1.10 · Reveal.js</td></tr>
<tr><td>Estas diapositivas</td><td>commit base <code>{S['commit']}</code>; números leídos de {len(SOURCES)} archivos de <code>results/</code> con SHA-256 en <code>results/findings_slides/manifest.json</code></td></tr>
</tbody></table>
</div>
</div>
""", """Todo el flujo es reproducible desde los repositorios públicos. Las versiones de paquetes están en metadata/analysis_environment.json y requirements-analysis.txt; las sesiones R en results/*/R_session_info.txt. El manifiesto de estas diapositivas registra el hash SHA-256 de cada tabla de resultados leída, de modo que cualquier cambio en los resultados es detectable.""")

    # 29-30 bibliography (filled after all citations are known)
    slide("bibliografia", "Bibliografía", "__BIB__", "Referencias completas con DOI, numeradas por orden de primera cita. Todas las DOI se comprobaron contra Crossref.", cls="fx-bib")


def write_qmd(S):
    bib = "".join(f'<li value="{i+1}">{html.escape(REFS[k][0])} <a href="{REFS[k][1]}" target="_blank" rel="noopener">{REFS[k][1].replace("https://","")}</a></li>'
                  for i, k in enumerate(ORDER))
    unused = [k for k in REFS if k not in ORDER]
    if unused:
        raise ValueError(f"References defined but never cited: {unused}")
    yaml = f"""---
title: "Contaminación del aire y cerebro de ratón"
subtitle: "Principales hallazgos de un reanálisis reproducible de ómica regional (PM₂.₅, O₃ y NO₂)"
date: '{DATE}'
date-format: D [de] MMMM [de] YYYY
lang: es
page-layout: full
toc: false
format:
  revealjs:
    theme: simple
    css:
      - ../assets/defense-slides/defense.css
      - ../assets/findings-slides/findings.css
    width: 1600
    height: 900
    margin: 0.04
    center: false
    transition: none
    background-transition: none
    slide-number: c/t
    controls: true
    controls-layout: bottom-right
    progress: true
    hash: true
    navigation-mode: linear
    keyboard: true
    overview: true
    touch: true
    embed-resources: true
    link-external-newwindow: true
    show-notes: false
    title-slide-attributes:
      data-background-color: "#0e3d7e"
    include-after-body:
      text: |
        <script src="../assets/viewer/plotly.min.js"></script>
        <script src="../assets/findings-slides/findings-data.js"></script>
        <script src="../assets/findings-slides/findings.js"></script>
execute:
  echo: false
  eval: false
---

"""
    chunks = [yaml]
    for s in SLIDES:
        classes = " ".join("." + c for c in s["cls"].split())
        chunks.append(f"## {s['title']} {{#{s['id']} {classes} {s['attrs']}}}\n")
        body = s["body"].replace("__BIB__", f'<ol class="fx-biblist">{bib}</ol>')
        chunks.append("```{=html}\n" + body + "\n```\n")
        chunks.append("::: {.notes}\n" + s["notes"] + "\n:::\n")
    path = DOCS / "es/findings.qmd"
    path.write_text("\n".join(chunks))
    return path


def example_multipliers():
    """Scenario multipliers (central and Wald 95% bounds) for the genes shown in the captures."""
    out = {}
    for symbol, path, key in (("Fosb", "results/cortex/DE_PM_vs_PBS.tsv", "gene"),
                              ("Tll1", "results/hypothalamus/differential_expression.tsv", "gene")):
        row = T(path).set_index(key).loc[symbol]
        out[symbol] = dict(mult=2 ** row.log2FoldChange_shrunk,
                           lo=2 ** (row.log2FoldChange - 1.96 * row.lfcSE),
                           hi=2 ** (row.log2FoldChange + 1.96 * row.lfcSE))
    return out


def captures():
    """Downscaled copies of the 3D captures (scripts/capture_report_3d.py) for the deck.

    The deck uses the "hide measured zero-count cells" variant so that only cells with a
    measured count above zero are drawn over the anatomy; the exclusion is visual only and
    every caption states how many cells were hidden.
    """
    from PIL import Image
    man = J("results/findings_slides/captures_3d_hidezero/captures_3d.json")
    if not man.get("hide_zero_cells"):
        raise ValueError("The deck requires captures taken with capture_report_3d.py --hide-zero")
    img_dir = ASSETS / "img"
    img_dir.mkdir(parents=True, exist_ok=True)
    out = {}
    for x in man["captures"]:
        src = ROOT / x["file"]
        SOURCES.add(x["file"])
        im = Image.open(src).convert("RGB")
        if im.width > 1800:
            im = im.resize((1800, round(im.height * 1800 / im.width)), Image.LANCZOS)
        dst = img_dir / (x["name"] + ".jpg")
        im.save(dst, quality=88, optimize=True)
        out[x["name"]] = dict(img=f"../assets/findings-slides/img/{dst.name}", nature=x["nature"],
                              cells=x.get("cells"))
    return out


def stats():
    S = {}
    hy = J("results/hypothalamus/summary.json")
    S["hy"] = dict(fdr=hy["genes_fdr_below_0_05"], up=hy["upregulated_fdr_below_0_05_mle_sign"],
                   down=hy["downregulated_fdr_below_0_05_mle_sign"], tested=hy["genes_with_finite_adjusted_pvalue"])
    aca = J("results/cortex/summary.json")
    S["aca"] = dict(fdr=aca["FDR05_genes"], up=aca["FDR05_higher_in_PM"], down=aca["FDR05_lower_in_PM"],
                    big=aca["FDR05_abs_shrunken_log2FC_ge_1"], pc1=aca["PCA_PC1_percent"], pc2=aca["PCA_PC2_percent"])
    mir = J("results/mirna/summary.json")
    S["mir"] = dict(features=mir["miRNA_features_tested"], lowdet=mir["low_detection_features_flagged_not_removed"])
    o3 = J("results/ozone/summary.json")
    adv = J("results/advanced_omics/summary.json")
    S["o3"] = {k: v["fdr_005"] for k, v in ((k.replace("_O3_vs_FA", ""), v) for k, v in o3["contrasts"].items())}
    S["o3"].update(M3_E4_up=o3["contrasts"]["M3_E4_O3_vs_FA"]["up_fdr_005"],
                   M3_E4_down=o3["contrasts"]["M3_E4_O3_vs_FA"]["down_fdr_005"],
                   lrt=o3["global_LRT"]["fdr_005"],
                   lrt_age=adv["LRT"]["age_dependent_exposure"]["FDR_005"],
                   lrt_geno=adv["LRT"]["genotype_dependent_exposure"]["FDR_005"],
                   lrt_three=adv["LRT"]["three_way_interaction"]["FDR_005"])
    mob = J("results/olfactory_bulb/summary.json")["contrasts"]
    S["mob"] = dict(fdr3=mob[0]["FDR05_genes"], up3=mob[0]["FDR05_higher_in_PM"], down3=mob[0]["FDR05_lower_in_PM"],
                    fdr10=mob[1]["FDR05_genes"], up10=mob[1]["FDR05_higher_in_PM"], down10=mob[1]["FDR05_lower_in_PM"])
    S["gse292770_fdr"] = J("results/hippocampus_prenatal_pm/summary.json")["contrasts"][0]["FDR05_genes"]
    enr = T("results/enrichment/summary_counts.tsv").set_index("dataset")
    S["aca_ora_up"] = int(enr.loc["cortex", "ORA_up_significant_terms"])
    S["aca_ora_down"] = int(enr.loc["cortex", "ORA_down_significant_terms"])
    S["o3_gsea"] = int(enr.loc["ozone_M3_E4", "GSEA_terms_algorithmic_FDR_0_05"])
    S["sp_hy"] = J("results/spatial_reference/summary.json")["cells"]
    S["sp_aca"] = J("results/spatial_cortex/summary.json")["cells"]
    S["sp_hip"] = J("results/spatial_hippocampus/summary.json")["cells"]
    S["sp_mob"] = J("results/spatial_olfactory/summary.json")["cells"]
    net = J("results/network_inference/resumen.json")
    for k in ("ACA", "HY", "HIP", "MOB"):
        S["exp_" + k.lower()] = len(net["experiments_per_source"][k])
    gs = {(g["contrast"], g["direction"]): g["in_MERFISH_panel"] for g in net["gene_sets"]}
    S["panel_aca_up"], S["panel_aca_down"] = gs[("ACA_PM", "up")], gs[("ACA_PM", "down")]
    S["panel_aca"] = S["panel_aca_up"] + S["panel_aca_down"]
    S["panel_hip"] = gs[("HIP_M3_E4", "up")] + gs[("HIP_M3_E4", "down")]
    scores = T("results/network_inference/network_scores.tsv")
    sc = scores[scores.scored.astype(str) == "True"]
    S["net_scored"] = len(sc)
    S["net_pmin"] = float(sc.perm_p.min())
    tr = J("results/spatial_tracts/summary.json")["tracts"]
    names = {"cc": "Cuerpo calloso", "cing": "Haz del cíngulo", "fornix": "Fórnix (columna y dorsal)",
             "fimbria": "Fimbria y álveo", "hc": "Comisuras hipocampales", "ac": "Comisura anterior",
             "lot": "Tracto olfatorio lateral", "onl": "Capa del nervio olfatorio", "int": "Cápsula interna",
             "cpd": "Pedúnculo cerebral", "mfb": "Haz prosencefálico medial", "st": "Estría terminal",
             "mtt": "Tracto mamilotalámico", "optic": "Quiasma y tracto óptico", "sm": "Estría medular",
             "fr": "Fascículo retroflejo"}
    S["tracts"] = [dict(es=names.get(t["key"], t["name_en"]), regions=t["regions"], vol=t["volume_mm3"]) for t in tr]
    man = T("metadata/download_manifest.csv")
    S["manifest_files"] = len(man)
    S["manifest_gb"] = pd.to_numeric(man["bytes"], errors="coerce").sum() / 1e9
    S["env"] = J("metadata/analysis_environment.json")
    S["rep"] = J("results/replication_pm/summary.json")["cortex"]
    S["receipts"] = len(T("metadata/download_receipts.csv"))
    panel = T("data/reference_atlases/Zhuang_2023/metadata/Zhuang-ABCA-2/20241115/gene.csv")
    hy_de = T("results/hypothalamus/differential_expression.tsv")
    S["panel_match"] = dict(
        HY=int(panel.gene_symbol.isin(hy_de.gene).sum()),
        ACA=J("results/spatial_cortex/summary.json")["exact_Ensembl_ID_matches"],
        HIP=J("results/spatial_hippocampus/summary.json")["genes_matched_to_ozone_fit"],
        MOB=J("results/spatial_olfactory/summary.json")["genes_matched_to_bulk_fit"])
    S["examples"] = example_multipliers()
    S["captures"] = captures()
    S["commit"] = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True).strip()
    return S


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--render", action="store_true", help="render with Quarto and copy HTML into docs/es/")
    args = ap.parse_args()
    S = stats()
    vol, forest, ryr3, mob, qc, network, aca_top = chart_data()
    S["ryr3_q"], S["ryr3_p"] = ryr3["lrt_padj"], ryr3["lrt_p"]
    build(S)
    ids = [s["id"] for s in SLIDES]
    assert len(ids) == len(set(ids)), "duplicate slide ids"
    o3c = J("results/ozone/summary.json")["contrasts"]
    overview = [
        dict(l="Hipotálamo · PM", up=S["hy"]["up"], down=S["hy"]["down"], n="3 PM / 4 FA", r="HY"),
        dict(l="Corteza cingulada · PM", up=S["aca"]["up"], down=S["aca"]["down"], n="4 PM / 4 PBS", r="ACA"),
        dict(l="Hipocampo miRNA · PM 1 mg/kg", up=1, down=0, n="3 / 3", r="HIP"),
        dict(l="Hipocampo miRNA · PM 5 mg/kg", up=0, down=0, n="3 / 3", r="HIP"),
    ] + [dict(l=f"Hipocampo O₃ · {lab}", up=o3c[k]["up_fdr_005"], down=o3c[k]["down_fdr_005"], n="3 O₃ / 3 FA", r="HIP")
         for k, lab in (("M3_E3_O3_vs_FA", "3 m APOE3"), ("M3_E4_O3_vs_FA", "3 m APOE4"),
                        ("M17_E3_O3_vs_FA", "17 m APOE3"), ("M17_E4_O3_vs_FA", "17 m APOE4"))] + [
        dict(l="Bulbo olfatorio · 3 mg/kg", up=S["mob"]["up3"], down=S["mob"]["down3"], n="3 PM / 4 ctrl (lote 1)", r="MOB"),
        dict(l="Bulbo olfatorio · 10 mg/kg", up=S["mob"]["up10"], down=S["mob"]["down10"], n="3 PM / 3 ctrl (lote 2)", r="MOB"),
    ]
    rep = S["rep"]
    data = dict(workflow=S["workflow"], overview=overview, volcano=vol, forest=forest, aca_top=aca_top, ryr3=ryr3, mob=mob,
                gse292770=qc, network=network,
                ozone=dict(labels=["3 m · APOE3", "3 m · APOE4", "17 m · APOE3", "17 m · APOE4"],
                           up=[o3c[k]["up_fdr_005"] for k in ("M3_E3_O3_vs_FA", "M3_E4_O3_vs_FA", "M17_E3_O3_vs_FA", "M17_E4_O3_vs_FA")],
                           down=[o3c[k]["down_fdr_005"] for k in ("M3_E3_O3_vs_FA", "M3_E4_O3_vs_FA", "M17_E3_O3_vs_FA", "M17_E4_O3_vs_FA")]),
                repro=dict(contrasts=["PFF", "PM", "PM–PFF", "PM–PFF→PM"],
                           paper=[rep["paper_counts"][k] for k in ("PFF", "PM", "PMPFF", "PMPFFPM")],
                           refit=[rep["refit_counts"][k] for k in ("PFF", "PM", "PMPFF", "PMPFFPM")]),
                built=DATE)
    ASSETS.mkdir(parents=True, exist_ok=True)
    (ASSETS / "findings-data.js").write_text(
        "/* Generated by scripts/build_findings_slides.py; do not edit by hand. */\nwindow.FINDINGS_DATA = "
        + json.dumps(data, ensure_ascii=False, separators=(",", ":")) + ";\n")
    path = write_qmd(S)
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = dict(built=DATE, language="es", slides=len(SLIDES) + 1, slide_ids=["title-slide"] + ids,
                    references=[dict(n=i + 1, key=k, doi=REFS[k][1]) for i, k in enumerate(ORDER)],
                    source_files=[dict(path=p, sha256=hashlib.sha256((ROOT / p).read_bytes()).hexdigest())
                                  for p in sorted(SOURCES)],
                    scientific_models_refitted=False, base_commit=S["commit"])
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    print(f"{path.relative_to(ROOT)}: {len(SLIDES) + 1} slides, {len(ORDER)} references, {len(SOURCES)} source files")
    if args.render:
        # A single-file Quarto render removes docs/es/site_libs (tracked, used by the published
        # Spanish pages). Keep a copy and put it back afterwards.
        libs, backup = DOCS / "es/site_libs", OUT / "_site_libs_backup"
        if libs.exists():
            shutil.rmtree(backup, ignore_errors=True)
            shutil.copytree(libs, backup)
        try:
            subprocess.run(["quarto", "render", "findings.qmd"], cwd=DOCS / "es", check=True)
        finally:
            if backup.exists():
                if not libs.exists():
                    shutil.copytree(backup, libs)
                shutil.rmtree(backup)
        built = DOCS / "_site/es/findings.html"
        shutil.copy2(built, DOCS / "es/findings.html")
        print("Rendered:", (DOCS / "es/findings.html").relative_to(ROOT))


if __name__ == "__main__":
    main()
