# Candidatos GEO de material particulado en cerebro de ratón (diciembre de 2026)

Revisión realizada el **8 de diciembre de 2026** directamente en GEO (archivos SOFT y directorios `suppl/`), ENA (inventario de runs) y PubMed. Solo se descargaron matrices de conteos procesadas por el depositante; **no se descargó ningún FASTQ**. Estos estudios no forman parte del manifiesto principal (`metadata/download_manifest.*`, 4 estudios / 64 muestras), que no se modificó.

Descarga reproducible: `python3 scripts/fetch_geo_candidates.py`. Cada estudio tiene `metadata/<GSE>/download_manifest.csv` (ruta, URL, bytes, MD5) y el inventario conjunto está en `metadata/geo_candidates_2026-12_manifest.csv`. GEO no publica sumas de verificación para sus suplementos: el MD5 registrado es el de los bytes recibidos (recibo de reproducibilidad, no un checksum del depositante).

## Resumen

| Estudio | Tejido | Exposición | Diseño | Matriz procesada | FASTQ (ENA) | Estado |
|---|---|---|---|---|---|---|
| [GSE186404](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186404) | Bulbo olfatorio | PM2.5 3 y 10 mg/kg cada 3 días, 28 días | 7 control + 3 PM 3 mg/kg + 3 PM 10 mg/kg, en dos lotes | Sí, una tabla con conteos y FPKM por muestra (3,29 MB) | 13 runs, 75,9 GB | **Descargado y analizado; visor 3D** |
| [GSE252133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252133) | Hipocampo y corteza | PM urbano (SRM 1648a) intranasal, 3 d – 20 sem | 1 biblioteca **de ARN agrupado** por tiempo y tejido (9 + 9) | Sí, 18 tablas por muestra (2,17 MB) | 18 runs, 10,9 GB | Descargado; **pendiente: sin réplicas biológicas** |
| [GSE292770](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292770) | Hipocampo de crías adultas | PM 200 µg/kg intranasal a madres (días 9, 12 y 15 de gestación) | 5 salino + 6 PM, en dos envíos | Sí, 11 tablas HTSeq por muestra (1,12 MB) | 11 runs, 33,6 GB | Descargado y analizado; **no proyectado: confusión técnica** |

Total descargado en datos procesados: **6,58 MB** (6.581.374 bytes) más metadatos SOFT/ENA.

## GSE186404 — PM2.5 y bulbo olfatorio

- Título GEO: *Next Generation Sequencing of Transcriptomes of PM2.5-exposed Mice*; público el 22 de enero de 2024. Envío: Tongji University.
- Publicación: Wei S, Xu T, Sang N, et al. *Mixed Metal Components in PM2.5 Contribute to Chemokine Receptor CCR5-Mediated Neuroinflammation and Neuropathological Changes in the Mouse Olfactory Bulb.* Environ Sci Technol 2024. [PMID 38436231](https://pubmed.ncbi.nlm.nih.gov/38436231/), [doi:10.1021/acs.est.3c08506](https://doi.org/10.1021/acs.est.3c08506).
- BioProject [PRJNA773745](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA773745), SRA SRP342708; Illumina NovaSeq 6000, TruSeq Stranded Total RNA, pareado.
- Animales: C57BL/6J **machos** de tipo silvestre, 7–8 semanas. GEO describe la dosis como «3 mg/kg/3 day» y «10 mg/kg/3 day» durante 28 días; la vía de administración no figura en GEO.

| Lote | Grupo | n | Muestras |
|---|---|---:|---|
| 1st | Control | 4 | GSM5651052–GSM5651055 |
| 1st | PM2.5 3 mg/kg (Pmlow) | 3 | GSM5651056–GSM5651058 |
| 2nd | Control | 3 | GSM5651059–GSM5651061 |
| 2nd | PM2.5 10 mg/kg (Pmhigh) | 3 | GSM5651062–GSM5651064 |

- Archivo: `data/GSE186404/processed/GSE186404_gene_expression.txt.gz` (3.291.622 bytes; MD5 `c9c845d6e3bfb377782eb0a85dc9a949`): 34.745 genes Ensembl únicos con conteos crudos enteros y FPKM para las 13 muestras (HISAT2, mm10).
- **Diseño:** cada dosis está anidada en su propio lote de secuenciación, con sus controles. Las dosis no pueden compararse entre sí ni interpretarse como dosis-respuesta sin confundir dosis y lote. El análisis compara cada dosis solo con los controles de su lote.

## GSE252133 — PM urbano, hipocampo y corteza

- Título GEO: *Hippocampus and cortex of mice exposed to urban particulate matter*; público el 9 de enero de 2024. Envío: Korea Institute of Oriental Medicine. No se encontró una publicación vinculada en GEO ni en PubMed por número de acceso.
- BioProject [PRJNA1057855](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1057855); QuantSeq 3′ mRNA-Seq, NextSeq 500, lectura simple.
- Animales: C57BL/6 **machos** de 7 semanas; PBS o SRM 1648a intranasal una vez al día durante 3, 5 o 7 días, o dos veces por semana durante 3, 8, 12, 16 o 20 semanas.
- Muestras: 9 de hipocampo (GSM7994873–GSM7994881) y 9 de corteza (GSM7994882–GSM7994890): un control y ocho tiempos por tejido. Según el protocolo depositado, **el ARN de los animales de cada grupo se agrupó** antes de construir la biblioteca.
- Archivos: 18 tablas `data/GSE252133/processed/GSM*_{hip,ctx}_*.txt.gz` con conteos por símbolo génico (23.282 genes; Bowtie2 + Bedtools).
- **Pendiente.** Con una sola biblioteca agrupada por condición no hay réplicas biológicas ni estimación de varianza entre animales; DESeq2 u otra prueba inferencial no es válida. Además hay un único control para todos los tiempos. Solo admite descripciones (por ejemplo, cocientes de expresión respecto al control), que no se han incorporado al informe. Volver a secuenciar no cambia esta limitación: los FASTQ (10,9 GB) corresponden a las mismas 18 bibliotecas agrupadas.

## GSE292770 — PM prenatal e hipocampo de crías adultas

- Título GEO: *Prenatal exposure to particulate matter impairs behavior in offspring by reduction of NMDA receptors in hippocampus*; público el 11 de junio de 2026. Envío: NIH.
- Publicación: Eom Y, Lee HK, Kim YK, et al. *Prenatal exposure to particulate matter impairs offspring behavior via hippocampal NMDA receptor reduction: an in vivo and ex vivo study.* Environ Int 2026. [PMID 42025021](https://pubmed.ncbi.nlm.nih.gov/42025021/), [doi:10.1016/j.envint.2026.110270](https://doi.org/10.1016/j.envint.2026.110270).
- BioProject [PRJNA1241227](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1241227); NovaSeq 6000, pareado; STAR + HTSeq sobre mm10.
- Diseño: madres con PM 200 µg/kg intranasal en los días 9, 12 y 15 de gestación; hipocampo de las crías a las 14–18 semanas. **Sexo y cepa no figuran en GEO.**
- Muestras: salino rep1–3 y PM rep1–3 (GSM8864969–GSM8864974) en un primer envío; salino rep4–5 y PM rep4–6 (GSM9206232–GSM9206236) en un segundo envío cuyos nombres de biblioteca reinician la numeración. El análisis modela el envío como lote (`~batch + condition`).
- Archivos: 11 tablas HTSeq `data/GSE292770/processed/GSM*.txt.gz` (24.426 símbolos más los contadores especiales `__no_feature`, etc.).
- **Hallazgo de control de calidad:** la fracción de lecturas asignadas a genes es 0,33–0,34 en **todas** las bibliotecas de salino y 0,58–0,71 en **todas** las de PM, sin solapamiento y en ambos envíos (`results/hippocampus_prenatal_pm/htseq_assignment_qc.tsv`). El primer componente principal explica el 86 % de la varianza y separa exactamente los grupos, y el contraste da 10.356 genes con FDR < 0,05, muchos de ellos con cambios de varias unidades de log₂FC. Este patrón es compatible con una diferencia de preparación de bibliotecas o de fracción de ARN entre grupos, confundida con el tratamiento. El resultado se conserva como análisis, pero **no se interpreta como efecto de PM ni se proyecta en el visor de hipocampo**. Resolverlo exigiría información de los autores sobre el procesamiento de las bibliotecas; reprocesar los FASTQ (33,6 GB) permitiría revisar la composición de lecturas, aunque no eliminaría una diferencia de laboratorio entre grupos.

## Análisis realizados

`scripts/analyze_pm_candidates.py` (PyDESeq2; filtro: ≥ 10 conteos en al menos tantas muestras como el grupo más pequeño; Wald bilateral; BH; regularización del log₂FC conservando la MLE) y `scripts/validate_pm_candidates_deseq2.R` (ajuste independiente con DESeq2 1.50.2 en R).

| Contraste | n control / PM | Genes evaluados | FDR < 0,05 (↑ / ↓ en PM) | R DESeq2 (coincidentes) | En panel MERFISH |
|---|---|---:|---:|---:|---|
| GSE186404 · 3 mg/kg vs control lote 1st | 4 / 3 | 17.161 | 42 (25 / 17) | 44 (42) | Npas4, Ccnd2, Aqp1 |
| GSE186404 · 10 mg/kg vs control lote 2nd | 3 / 3 | 17.222 | 143 (112 / 31) | 146 (142) | 22 genes, entre ellos Gfap, Ptprc, Ctss, Serpina3n, Cxcl5, Fosb, Npas4 |
| GSE292770 · PM prenatal vs salino | 5 / 6 | 14.919 | 10.356 (5.091 / 5.265) | 10.358 (10.355) | No se informa: confusión técnica |

En ambas dosis de GSE186404 destacan genes inflamatorios y de respuesta glial (Ccl12, Osmr, Lrg1, Il1r1, C3, Ccr5 con 3 mg/kg; Icam1, Cxcl10, Gfap, Lcn2, C5ar1, Gbp2 con 10 mg/kg), y Npas4 disminuye en las dos. Ccr5, el receptor central de la publicación, figura entre los hallazgos FDR de la dosis de 3 mg/kg. Con tres animales por grupo estos resultados son exploratorios.

Resultados: `results/olfactory_bulb/<contraste>/` y `results/hippocampus_prenatal_pm/PM_vs_Vehicle/` (tablas DE, conteos normalizados y VST, QC, PCA, figuras, `summary.json`, `methods.json`, chequeo en R).

## Visor 3D

`scripts/build_olfactory_spatial_viewer.py` genera `docs/assets/viewer-olfactory/` (`index.html`, `index-es.html`): 78.187 células MOB registradas del donante macho Zhuang-ABCA-2 (división OLF, estructura MOB), 1.111 de 1.122 genes MERFISH emparejados por ID Ensembl y las dos dosis como escenarios seleccionables. Página del informe: `docs/olfactory_viewer.qmd` y `docs/es/olfactory_viewer.qmd`.
