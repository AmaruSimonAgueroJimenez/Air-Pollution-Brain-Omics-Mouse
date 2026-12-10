---
title: "Contaminación del aire y transcriptoma regional del cerebro de ratón"
subtitle: "Informe extenso de resultados y métodos — reanálisis reproducible de estudios públicos de PM₂.₅, O₃ y NO₂"
date: "9 de diciembre de 2026"
lang: es
---

::: {.portada-nota}
**Naturaleza del documento.** Informe de lectura que reúne, con detalle metodológico, los resultados del repositorio
*Air-Pollution-Brain-Omics-Mouse*. Todas las cifras se leen de `results/` y `metadata/` mediante
`scripts/build_results_report.py`; ningún modelo se reajusta al generar este documento. Se leyeron 61 archivos
fuente, cuyo SHA-256 figura en el Apéndice B. Las capturas 3D se generan con `scripts/capture_report_3d.py`.

**Tres niveles de evidencia**, marcados a lo largo del texto: <span class="tag t-med">medido</span> resultado estadístico sobre
animales expuestos y controles; <span class="tag t-rep">reproducido</span> recálculo de un resultado publicado con los mismos
datos; <span class="tag t-inf">inferido/simulado</span> integración con atlas o conectividad de animales **no expuestos**.
:::

# Resumen ejecutivo

Se reanalizaron, cada uno dentro de su propio diseño, cinco estudios públicos de exposición a contaminantes atmosféricos en
cerebro de ratón: hipotálamo (PM₂.₅ inhalado, [GSE145840](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145840)), corteza cingulada anterior (PM₂.₅ intranasal,
[GSE297423](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297423)), hipocampo (miRNA tras PM₂.₅, [GSE93967](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93967)), hipocampo (O₃, [E-MTAB-14917](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14917)) y bulbo olfatorio
(PM₂.₅, [GSE186404](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186404)). Los resultados se ubicaron después en un atlas MERFISH de un ratón **no expuesto**
[[1](#ref-1), [2](#ref-2)], en el marco anatómico CCFv3 [[3](#ref-3)] y en la red de proyecciones del Allen Mouse
Brain Connectivity Atlas [[4](#ref-4)].

**Hallazgos principales** <span class="tag t-med">medido</span>

1. **Corteza cingulada anterior** (4 PM vs 4 PBS): la respuesta más amplia, **1.167 genes** con FDR < 0,05
   (658 ↑, 509 ↓). Encabezan chaperonas del retículo
   endoplásmico (Hspa5, Pdia4, Pdia6, Manf) y Xbp1, con **86 términos GO**
   enriquecidos entre los genes que suben (plegamiento de proteínas en primer lugar): firma compatible con respuesta a
   proteínas mal plegadas.
2. **Bulbo olfatorio**: firma inflamatoria y glial en ambas dosis, **42 genes** (3 mg/kg) y
   **143** (10 mg/kg); Npas4 disminuye en las dos (Icam1, Cxcl10, Gfap, Lcn2 suben con 10 mg/kg).
   Cada dosis está anidada en su propio lote de secuenciación.
3. **Hipocampo y ozono**: respuesta concentrada en el estrato de 3 meses · APOE4 (**399 genes**;
   0, 2 y 3 en los demás).
   El LRT global de exposición (4 gl) identifica **24 genes**, encabezados por **Ryr3**
   (q = 0,017). La interacción genotipo × exposición no tiene genes con FDR < 0,05; la dependiente
   de la edad tiene 8.
4. **Hipotálamo** (3 PM vs 4 FA): **11 genes** (2 ↑,
   9 ↓), frágiles: al omitir cualquier animal PM quedan
   0–1 genes significativos.
5. **miRNA hipocampal**: **1** miRNA con FDR < 0,05 con 1 mg/kg (miR-5119 ↑) y
   **0** con 5 mg/kg.

**Reproducción** <span class="tag t-rep">reproducido</span>: los cuatro conjuntos FDR publicados de la corteza se recuperan
exactamente (109/1.205/1.222/639 genes; Jaccard = 1). En
hipotálamo, miRNA y ozono la reproducción es parcial por insumos no depositados o diferencias de cuantificación.

**Integración espacial y de red** <span class="tag t-inf">inferido</span>: sólo una fracción de los genes significativos está en
el panel MERFISH de 1.122 genes (p. ej., 1 de 11 en hipotálamo: Tll1). La red de proyecciones inferida no alcanza
p < 0,05 en ningún conjunto (mínimo p = 0,055, ACA_PM ↑).
El **complemento bayesiano** por tipo celular contrae el efecto regional hacia 0 (mediana |E[η]|/|β̂| = 0,56 en
corteza), mantiene una cobertura cercana al 95 % en el chequeo de recuperación y muestra que, con una observación bulk por gen, el
efecto específico de cada tipo celular apenas se identifica (≤ 4,7 % de su varianza a priori).

**Lo que NO se puede concluir.** (i) Qué células responden a la exposición: ningún dato unicelular o espacial procede de
animales expuestos. (ii) Una relación dosis-respuesta en bulbo olfatorio: dosis y lote están confundidos. (iii) Que la
respuesta al ozono difiera por genotipo APOE: la prueba formal de interacción es nula. (iv) Un efecto de NO₂: no hay
matrices públicas por muestra. (v) Propagación por la red de proyecciones: es inferida, no causal y no significativa.
(vi) Que una región sea «más vulnerable» por tener más genes significativos: n, vías, dosis, cepas y plataformas difieren.
(vii) Replicación biológica de los artículos: la reproducción usa los mismos animales.

# Introducción y preguntas

La contaminación del aire figura entre los factores de riesgo modificables de demencia [[5](#ref-5)]. Entre los
mecanismos propuestos están la inflamación sistémica, la activación microglial y el estrés oxidativo del sistema nervioso
central [[6](#ref-6)]; las partículas ultrafinas inhaladas pueden además alcanzar el bulbo olfatorio a través del nervio
olfatorio [[7](#ref-7)]. Los experimentos en ratón con datos transcriptómicos públicos difieren en contaminante,
vía, dosis, duración, región cerebral, edad, sexo y genotipo [[8](#ref-8), [9](#ref-9), [10](#ref-10), [11](#ref-11), [12](#ref-12)].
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

# Fuentes de datos y procedencia

## Estudios de exposición incluidos

| Accession | Publicación | Tejido | Modelo / sexo | Exposición (dosis, duración, vía) | Grupos y n | Técnica | Archivos usados |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| [GSE145840](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145840) | Rajagopalan et al. 2020 [[8](#ref-8)] | Hipotálamo | C57BL/6J, machos | PM₂.₅ concentrado (CAPs), inhalación, media 80 µg/m³, 6 h/d, 5 d/sem, 14 sem | 4 FA / 3 PM (+4 dieta alta en grasa, excluidos) | RNA-seq bulk | conteos por muestra (7 archivos) + 22 FASTQ |
| [GSE297423](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297423) | Zhang et al. 2025 [[9](#ref-9)] | Corteza cingulada anterior | hWT α-sinucleína humanizado; sexo no informado | PM₂.₅ intranasal, 2 µL de 5 mg/mL cada 2 días, 2 meses | 4 PBS / 4 PM (de 20 bibliotecas) | RNA-seq bulk | matriz de conteos + 40 FASTQ |
| [GSE93967](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93967) | Ku et al. 2017 [[10](#ref-10)] | Hipocampo | C57BL/6, machos | PM₂.₅, aspiración orofaríngea, 1 o 5 mg/kg días alternos, 4 sem | 3 salino / 3 PM1 / 3 PM5 | Microarray miRNA (Agilent, GPL17912) | serie normalizada + archivos crudos del array |
| [E-MTAB-14917](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14917) | Nakamya et al. 2025 [[11](#ref-11)] | Hipocampo | APOE3/APOE4 humanizados (reemplazo dirigido), machos | O₃ 0,8 ppm, 7 h/d × 5 d + 9 d aire filtrado, 8 ciclos; edad inicial 3 o 17 meses | 3 FA / 3 O₃ en cada uno de 4 estratos (24) | RNA-seq (FASTQ pareados) | 48 FASTQ (532.781.354 pares procesados) |
| [GSE186404](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186404) | Wei et al. 2024 [[12](#ref-12)] | Bulbo olfatorio | C57BL/6J, machos, 7–8 sem | PM₂.₅ 3 o 10 mg/kg cada 3 días, 28 días (vía no indicada en GEO) | lote 1: 4 ctrl / 3 PM3; lote 2: 3 ctrl / 3 PM10 | RNA-seq bulk (NovaSeq, pareado) | tabla de conteos + FPKM (HISAT2, mm10) |

*Fuentes:* `metadata/datasets.json`, `metadata/<estudio>/samples.csv`, archivos SOFT de GEO y artículos; los n de análisis
se leen de `results/*/summary.json`. Las dosis no son comparables entre estudios (vías y unidades distintas).

**Integridad de la descarga.** El manifiesto principal (4 depósitos, 64 muestras) registra URL, bytes y MD5 publicado cuando
existe: **136/136 archivos verificados** (262,0 GB; `metadata/download_receipts.csv`), incluidos los
110 FASTQ, cuyo MD5 coincide con el publicado por ENA. GEO no publica sumas para sus suplementos, de modo que para esos
archivos el MD5 registrado es un recibo de los bytes recibidos y no una comprobación contra el depositante. Los candidatos de
diciembre de 2026 (GSE186404, GSE252133, GSE292770) tienen manifiesto propio
(`metadata/geo_candidates_2026-12_manifest.csv`, 36 archivos, sólo matrices procesadas y metadatos). Además,
cada script de análisis registra el SHA-256 de sus entradas (`results/*/methods.json`).

## Candidatos excluidos y motivo

| Candidato | Contenido | Decisión y motivo |
| :--- | :--- | :--- |
| [GSE252133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252133) | Hipocampo y corteza tras PM urbano (SRM 1648a) intranasal, 3 d a 20 sem | **No analizado.** Una biblioteca de ARN **agrupado** por tejido y tiempo (9 + 9) con un único control: sin réplicas biológicas no hay varianza entre animales ni prueba válida. |
| [GSE292770](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292770) | Hipocampo de crías adultas tras PM prenatal (200 µg/kg intranasal a las madres, días 9, 12 y 15) [[13](#ref-13)] | **Analizado, no interpretado ni proyectado.** 5 salino vs 6 PM con diseño `~batch + condition`. La fracción de lecturas asignadas a genes es 0,33–0,34 en todos los salinos frente a 0,58–0,71 en todos los PM (separación perfecta); 10.356 genes con FDR < 0,05 son una señal de **confusión técnica** (preparación de bibliotecas), no un hallazgo. |
| NO₂ · Yan et al. 2020 [[14](#ref-14)] | Corteza de crías tras NO₂ prenatal | Sólo suplementos derivados (GO, asociaciones lncRNA–mRNA); **sin conteos por muestra ni FASTQ**. |
| NO₂ · Li et al. 2026 [[15](#ref-15)] | Hipocampo tras NO₂ gestacional | «Data will be made available on request»: sin depósito público identificado (`docs/no2_access.md`). |


![**Figura 1.** GSE292770: fracción de lecturas asignadas a genes por biblioteca (HTSeq), leída de `results/hippocampus_prenatal_pm/htseq_assignment_qc.tsv`. Los dos grupos no se solapan en ninguno de los dos envíos a GEO; la diferencia es técnica y confunde el tratamiento. <span class='tag t-med'>medido (QC)</span>](figures/fig_GSE292770_asignacion.png){#fig-1 width="86%"}

## Referencias espaciales y de conectividad (sin exposición)

| Recurso | Contenido usado | Escala | Condiciones de uso |
| :--- | :--- | :--- | :--- |
| Atlas MERFISH Zhuang-ABCA-1…4 (Allen Brain Cell Atlas) [[1](#ref-1), [2](#ref-2)] | Donante macho **Zhuang-ABCA-2**; panel de 1.122 genes medidos por imagen; células registradas a CCF: HY 37.811, ACA 14.582, HIP 53.028, MOB 78.187 | 49/49 archivos verificados (tamaño y MD5 de la fuente) | CC BY 4.0 (fichas Allen); política de cita Allen |
| Allen CCFv3, anotación 2020 [[3](#ref-3)] | Volumen de anotación 25 µm: regiones, 16 haces de sustancia blanca, superficie cerebral | 25 µm | Términos de uso del Allen Institute |
| Allen Mouse Brain Connectivity Atlas [[4](#ref-4)] | API ProjectionStructureUnionize (volumen de proyección normalizado) y trayectorias (streamlines) de experimentos de tipo silvestre: ACA 5, HY 44, HIP 23, MOB 1 | estructura CCF | Términos de uso y política de cita del Allen Institute |

Ninguna de estas referencias contiene animales expuestos: indican **dónde** se expresa un gen en condiciones basales, no
**qué** célula respondió. El atlas se ha reutilizado en otros trabajos [[16](#ref-16), [17](#ref-17)].

**Condiciones de uso.** Datos de NCBI GEO/SRA (sin restricciones impuestas por NCBI; los remitentes pueden reservar derechos),
EMBL-EBI ENA/ArrayExpress (términos de uso de EMBL-EBI) y Allen Institute (términos de uso y política de cita). Este
repositorio no asigna una licencia nueva a datos de terceros; al reutilizarlos se deben citar los accession y las
publicaciones correspondientes.

# Métodos


![**Figura 2.** Flujo de trabajo: de los depósitos públicos a los resultados. Columnas: fuentes, procesamiento, modelos estadísticos e integración. Figura existente de `results/defense_slides/figures/`.](figures/resultados/workflow_es.png){#fig-2 width="100%"}

## Descarga e integridad

`scripts/prepare_manifest.py` consulta GEO, ENA y BioStudies, selecciona las muestras cerebrales y escribe el manifiesto
(`metadata/download_manifest.csv`, URL, destino, bytes y MD5 esperado). `scripts/download_data.py` descarga con reanudación,
rechaza respuestas HTML inesperadas, comprueba la firma gzip y el tamaño, y compara el MD5 con el publicado (ENA para FASTQ).
`scripts/verify_repository.py --all` repite la verificación completa. Los candidatos de diciembre se obtienen con
`scripts/fetch_geo_candidates.py` y el atlas con `scripts/download_spatial_atlas.py` (manifiesto Allen fijado
`releases/20261031`; 49 archivos, tamaño y MD5 comprobados).

## Control de calidad y cuantificación (ozono, desde FASTQ)

Es el único estudio procesado desde lecturas crudas (`scripts/ozone_pipeline.py`):

- **Inspección y recorte**: fastp [[18](#ref-18)] sobre los primeros 200.000 pares por
  biblioteca (Q30 92,4–96,5 %; fracción con
  adaptador 2,5 %–7,3 %) justificó un
  recorte uniforme de adaptadores pareados; después se procesaron todas las lecturas con fastp, sin filtros de calidad,
  longitud, poli-G ni duplicados (sólo se eliminan dímeros de adaptador). Se conserva el QC completo antes/después.
- **Cuantificación**: Salmon 2.5.1 [[19](#ref-19)] con alineamiento selectivo contra el transcriptoma GENCODE M25
  [[20](#ref-20)], con el genoma primario GRCm38 completo como *decoys*, tipo de biblioteca automático y modelos de sesgo de
  secuencia y GC. 532.781.354 pares procesados en 24
  bibliotecas; tasa de mapeo 72,3–88,3 %;
  EM convergente en 24/24.
- **Resumen a gen**: tximport [[21](#ref-21)] con fragmentos estimados y longitudes efectivas ponderadas por abundancia
  propias de cada muestra (`countsFromAbundance = "no"`); `DESeqDataSetFromTximport` incorpora las longitudes como *offsets*.

Hipotálamo, corteza y bulbo olfatorio parten de los **conteos depositados** (no se reconstruyó el alineamiento de los
autores); miRNA parte de la **señal normalizada depositada**.

## Modelos estadísticos por estudio

Todos los contrastes son expuesto frente a control **dentro del mismo estudio y lote**; prueba de Wald bilateral y
corrección de Benjamini–Hochberg [[22](#ref-22)] con α = 0,05, aplicada **por familia** (cada contraste por separado). No se
declara un FDR conjunto entre contrastes. Los efectos mostrados son log2FC de máxima verosimilitud (MLE); la regularización
tipo apeGLM [[23](#ref-23)] se usa para ordenar y visualizar, no para decidir significancia.

| Estudio | Datos de entrada | Filtro | Modelo y contraste | Inferencia / multiplicidad | Software |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Hipotálamo | 50.417 genes × 7 muestras (conteos enteros) | count ≥ 10 in at least 3 of 7 primary samples | NB GLM `~condition`, PM vs FA (referencia FA) | Wald; filtrado independiente; Cook (umbral F 99 % = 13,27); BH | PyDESeq2 0.5.4 [[24](#ref-24)]; control R DESeq2 1.50.2 [[25](#ref-25)] |
| Corteza | 56.748 genes × 8 de 20 bibliotecas | ≥ 10 conteos en ≥ 4 de 8 | NB GLM `~condition`, PM vs PBS (sin PFF) | Wald; filtrado independiente y de Cook; BH | PyDESeq2 0.5.4 |
| miRNA | 1.268 sondas; 1.245 miRNA evaluados | se eliminan 21 controles y 2 filas no finitas/constantes | limma `lmFit(~0+condition)`; PM1−Control, PM5−Control; `eBayes(trend=TRUE)` | t moderado; BH por contraste; F ómnibus (2 gl) con BH propio | limma [[26](#ref-26)] |
| Ozono | 54.347 genes × 24 bibliotecas | ≥ 10 fragmentos estimados en ≥ 3 de 24 | NB GLM completo `~age*genotype*exposure` (rango 8); O₃ vs FA por estrato; LRT global vs `~age*genotype` (4 gl) | Wald por estrato; filtrado independiente desactivado; genes con todo cero en el estrato excluidos antes de BH; BH suplementario sobre las 4 familias | DESeq2 1.50.2, apeglm 1.32.0, tximport 1.38.2 |
| Ozono, interacción | mismo ajuste | — | LRT dependiente del genotipo (2 gl), de la edad (2 gl) y triple (1 gl); 5 contrastes de Wald de diferencias de respuesta | BH dentro de cada familia; columnas suplementarias para las 3 LRT y los 5 Wald juntos | DESeq2 (`analyze_advanced_omics.R`) |
| Bulbo olfatorio | 34.745 genes; cada dosis con los controles de su lote | ≥ 10 conteos en ≥ n del grupo menor | NB GLM `~condition` por lote: PM3 vs Ctrl lote 1; PM10 vs Ctrl lote 2 | Wald; BH por contraste; dosis nunca agrupadas ni comparadas | PyDESeq2; control R DESeq2 |

**Hipotálamo.** Se usan los 7 animales alimentados con dieta estándar (4 FA, 3 PM); los 4 con dieta alta en grasa
corresponden a otra pregunta y no son controles adicionales. Se prefiltraron 19.611 genes
(count ≥ 10 in at least 3 of 7 primary samples); 19.452 tienen p ajustado finito y
159 se excluyen por distancia de Cook (no es posible reemplazar valores con menos de
7 réplicas). Sensibilidad *leave-one-out*: se reajusta el modelo completo omitiendo cada
animal (7 ajustes). Control de implementación en R DESeq2 1.50.2 (`scripts/validate_hypothalamus_deseq2.R`):
**12 genes** con FDR < 0,05 frente a 11 en PyDESeq2
(los 11 se conservan; se añade Tnrc6c en el límite).

**Corteza.** Ocho de las 20 bibliotecas (PBS y PM sin inyección de fibrillas preformadas, PFF); identificadores Ensembl
únicos sin colapsar símbolos; 19.235 genes retenidos. Tamaños de biblioteca
29–42 millones. PCA sobre la VST ciega, 500 genes
más variables. Con n = 4 por grupo no hay reemplazo de Cook y se mantiene el filtro de Cook.

**miRNA.** Se conserva sin cambios la señal depositada (normalización cuantílica de GeneSpring); GEO no documenta escala log2,
por lo que los efectos se expresan como **diferencia de medias en unidades de la señal publicada**. Las llamadas de detección
Agilent se conservan: 823 miRNA marcados con baja detección (menos de tres
llamadas «Present» en todos los grupos) **no** se eliminan; 7.722 valores negativos se
conservan.

**Ozono.** El estrato (edad inicial × genotipo) se trata con una reparametrización de grupos equivalente al modelo factorial.
Todos los ajustes de coeficientes y de regularización convergieron. Los alelos APOE3/APOE4 son humanos de reemplazo dirigido;
la referencia de ratón no permite cuantificación alélica humana.

**Bulbo olfatorio.** GEO nombra dos lotes («1st», «2nd») y cada dosis aparece en uno solo, por lo que **la dosis está anidada
en el lote**: cada dosis se compara sólo con los controles de su lote. Control en R DESeq2 1.50.2: 42 de 44 y
142 de 146 genes FDR en R coinciden con PyDESeq2 (Pearson de log2FC
1,000000 y 1,000000).

## Reproducción de los análisis de los autores

Se reimplementaron los análisis publicados con los mismos datos (`scripts/replicate_pm_papers.R`,
`scripts/replicate_mirna_ozone.R`). En corteza se usó el modelo de los autores con las 20 bibliotecas y el código depositado en
Zenodo [[27](#ref-27)] (matriz idéntica a la de GEO). En hipotálamo se intentó una sensibilidad sin RUVg porque los 5.000 genes
control empíricos y el número de factores *k* no están disponibles. En miRNA se compararon ANOVA/LSD protegido y limma para
miR-574-5p. En ozono se evaluaron modelos candidatos para la lista de genotipo E4 vs E3 depositada (p nominal < 0,05 y
|log2FC| ≥ 0,3). Reproducir **no es replicar**: confirma el cálculo, no la biología.

## Enriquecimiento funcional (GO)

GO Procesos Biológicos para ratón [[28](#ref-28)]: anotaciones `mgi.gaf.gz` y ontología `go-basic.obo` (releases/2026-07-26),
con SHA-256 registrados en `results/enrichment/methods.json`. Los símbolos se mapean a símbolos canónicos MGI (directo o sinónimo
único; los ambiguos no se usan). **ORA**: prueba hipergeométrica de los genes FDR < 0,05 por dirección frente al universo de genes
probados, BH por familia. **GSEA preordenado** [[29](#ref-29)] con GSEApy 1.3.1 [[30](#ref-30)], ordenando por el
estadístico de Wald. miRNA se excluye (no hay mapeo validado a dianas).

## Proyección espacial sobre el atlas MERFISH

Para cada región se seleccionan las células MERFISH del donante macho Zhuang-ABCA-2 cuya anotación CCF pertenece a la
estructura de interés (HY: hipotálamo, 37.811 células, 49 subestructuras; ACA: ACAd + ACAv,
14.582; HIP: CA1–CA3 y giro dentado, 53.028; MOB: bulbo olfatorio principal, 78.187).
Se usan los conteos de imagen medidos de los 1.122 genes, sin submuestreo, reflejo de hemisferio,
interpolación ni imputación. Las coordenadas registradas se contrastan con el volumen de anotación de 25 µm: concordancia
93,5 % (ACA), 91,5 % (HIP) y
94,7 % (MOB); las discrepancias se documentan sin mover ni reclasificar células.

El **escenario** de los visores aplica a cada célula *c* y gen *g* el efecto bulk regularizado del contraste de su región:

<div class="formula">E<sub>escenario</sub>(c, g) = E<sub>ref</sub>(c, g) × 2<sup>β(g)</sup></div>

donde β es el log2FC regularizado del contraste (escenarios alternativos con la MLE ± 1,96 EE). Es un **multiplicador uniforme**
por región: no identifica qué células responden, no modela pérdida ni migración celular, y el atlas no es un control
experimental de los animales bulk. Color: log2(1 + conteo) con escala común entre referencia y escenario. <span class="tag t-inf">simulado</span>

## Complemento bayesiano por tipo celular del escenario

<span class="tag t-inf">simulado</span>

`scripts/simulate_bayesian_celltype.py` agrega, **al lado** del escenario determinista anterior (que no cambia y sigue
siendo la opción por defecto de los visores), una versión bayesiana que reemplaza el multiplicador único por un efecto propio de
cada tipo celular con su incertidumbre. La pregunta es qué se puede decir de un efecto distinto por tipo celular a partir del
**mismo** dato bulk. El escenario determinista equivale a fijar el mismo efecto en todos los tipos:


<div class="formula-k">
\[E^{\mathrm{esc}}_{c,g}=E^{\mathrm{ref}}_{c,g}\,2^{\beta_g}\quad\Longleftrightarrow\quad \delta_{gk}=\beta_g\ \ \text{para todo tipo } k\text{, sin incertidumbre}\]
</div>

**Mezcla.** La señal bulk de un gen es una mezcla: cada tipo celular contribuye según su abundancia en la región y cuánto expresa el gen.


<div class="formula-k">
\[w_{gk}=\frac{\pi_k\,\mu_{gk}}{\sum_{j}\pi_j\,\mu_{gj}}\]
</div>

**Verosimilitud** (linealización de primer orden del log₂ de la mezcla):


<div class="formula-k">
\[\hat\beta_g\mid\delta_{g\cdot}\;\sim\;\mathcal N\!\Big(\sum_{k} w_{gk}\,\delta_{gk},\;s_g^{2}\Big)\]
</div>

**Prior jerárquico** (unidades log₂):


<div class="formula-k">
\[\delta_{gk}=\theta_g+u_{gk},\qquad \theta_g\sim\mathcal N(0,\tau^{2}),\qquad u_{gk}\sim\mathcal N(0,\sigma_u^{2}),\qquad \tau,\sigma_u\sim\mathrm{HalfNormal}(1)\]
</div>

| Término | Significado |
| :--- | :--- |
| \(\hat\beta_g,\ s_g\) | log₂FC **MLE** y su error estándar (DESeq2 / limma) del contraste; nunca el valor regularizado |
| \(\pi_k\) | composición por **clase** celular de la región CCF en el donante ABCA-2 |
| \(\mu_{gk}\) | conteo MERFISH medio del gen en la clase [[1](#ref-1)] |
| \(k\) | clases de la taxonomía del atlas; las de < 1 % o < 50 células se agrupan: hipotálamo 11 · corteza cingulada 9 · hipocampo 8 · bulbo olfatorio 8 grupos |
| \(\theta_g,\ u_{gk}\) | efecto compartido del gen y desviación propia del tipo celular |
| \(\tau,\ \sigma_u\) | hiperparámetros comunes a todos los genes del contraste; grilla de 81×81 puntos en [0, 3] con prior semi-normal; también se reportan sus máximos de verosimilitud marginal |

**Verosimilitud marginal de los hiperparámetros**, que permite estimarlos con todos los genes del contraste:


<div class="formula-k">
\[\hat\beta_g\sim\mathcal N(0,v_g),\qquad v_g=s_g^{2}+\tau^{2}+\sigma_u^{2}\,\lVert w_g\rVert^{2}\]
</div>

**Posterior conjugada, cerrada, dado w** (con \(c_{gk}=\tau^{2}+\sigma_u^{2}w_{gk}\)):


<div class="formula-k">
\[\mathbb E[\delta_{gk}\mid\hat\beta_g]=\frac{c_{gk}}{v_g}\,\hat\beta_g,\qquad \mathrm{Var}[\delta_{gk}\mid\hat\beta_g]=\tau^{2}+\sigma_u^{2}-\frac{c_{gk}^{2}}{v_g}\]
</div>

La media posterior de cada tipo es el log₂FC observado multiplicado por un factor de **contracción** que crece con el peso del tipo. El efecto regional implícito es \(\eta_g=\sum_k w_{gk}\delta_{gk}\).

**Composición incierta.** La composición no se conoce sin error: se usa una Dirichlet centrada en el donante ABCA-2 cuya concentración se calibra por momentos con la varianza entre los donantes Zhuang que cubren la misma región:


<div class="formula-k">
\[\pi\sim\mathrm{Dir}\big(\alpha_0\,\hat p^{\,\mathrm{ABCA\text{-}2}}\big),\qquad \alpha_0+1=\frac{\sum_k\bar p_k(1-\bar p_k)}{\sum_k\big[\widehat{\mathrm{Var}}_{\mathrm{donantes}}(p_k)-\bar p_k(1-\bar p_k)/n\big]}\]
</div>

(hipotálamo 3 donantes, α₀ ≈ 829; corteza cingulada 3 donantes, α₀ ≈ 231; hipocampo 4 donantes, α₀ ≈ 341; bulbo olfatorio 3 donantes, α₀ ≈ 820; sensibilidad con \(\alpha_k=n_k+\tfrac12\) a partir de los conteos de ABCA-2.)

**Integración Monte Carlo** (2.000 extracciones, semilla 20261210). Cada extracción *d* combina una composición \(\pi^{(d)}\) y un par \((\tau,\sigma_u)^{(d)}\) de su posterior en grilla; la posterior de δ es la mezcla equiponderada de las *D* normales (cuantiles por bisección de su función de distribución):


<div class="formula-k">
\[p(\delta_{gk}\mid\hat\beta)\approx\frac1D\sum_{d=1}^{D}\mathcal N\big(m^{(d)}_{gk},V^{(d)}_{gk}\big),\qquad P(\delta_{gk}>0)=\frac1D\sum_{d}\Phi\!\Big(\tfrac{m^{(d)}_{gk}}{\sqrt{V^{(d)}_{gk}}}\Big)\]
</div>

Para cada célula *c* del tipo *k(c)*, la expresión simulada que muestran los visores en modo bayesiano es:


<div class="formula-k">
\[\tilde E_{c,g}=E^{\mathrm{ref}}_{c,g}\;2^{\,\mathbb E[\delta_{g,k(c)}\mid\hat\beta]}\]
</div>

**Chequeo de recuperación.** Se simulan efectos verdaderos δ conocidos con los τ, σ<sub>u</sub>, s<sub>g</sub>, pesos y
composición incierta reales de cada contraste, se generan β̂, se **reajusta todo** el procedimiento (hiperparámetros incluidos) y
se mide la cobertura del IC 95 % (10 réplicas por contraste y escenario, 200
extracciones). Dos escenarios: uno que sigue el modelo y otro deliberadamente mal especificado, con el efecto concentrado en un
solo tipo celular. Se compara con el intervalo determinista β̂ ± 1,96 s aplicado a cada tipo.

## Tractos de sustancia blanca (CCFv3)

`scripts/build_fiber_tract_assets.py` extrae del volumen de anotación CCFv3 2020 a 25 µm (SHA-256
`0de601785508340b…`) 16 haces definidos por sus acrónimos (p. ej. cuerpo calloso
`cc`, cíngulo `cing`, fórnix `fx`+`df`, fimbria y álveo `fi`+`alv`, tracto olfatorio lateral `lot`+`lotd`), los asigna a las
regiones que conectan y genera superficies (paso de malla 0,025–0,075 mm según el volumen). Es una capa **anatómica**: no se midió
sustancia blanca en ningún estudio incluido.

## Trayectorias Allen (streamlines)

`scripts/build_allen_streamlines.py` descarga las trayectorias de los experimentos de tipo silvestre (sin línea Cre) con
inyección primaria en cada región fuente (73 experimentos con trayectorias registradas en
`results/network_inference/streamline_experiments.tsv`). Las coordenadas se pasan a milímetros CCF; por defecto se **reflejan
al hemisferio de referencia** para compararlas con las células del atlas (opción desactivable en el visor), lo que es una
convención de visualización, no un dato.

## Inferencia de red de proyecciones

`scripts/analyze_network_inference.py` combina conectividad y expresión basal (connectivity of unexposed wild-type mice x baseline expression in an unexposed atlas):

<div class="formula">combinado(s→t) = w(s,t) · V(t)</div>

- **w(s,t)**: volumen de proyección normalizado medio de los experimentos con inyección en la fuente *s* hacia la estructura
  resumen *t*, normalizado para sumar 1 sobre dianas (ipsi y contralateral por separado).
- **V(t)**: media, sobre los genes del conjunto, de la expresión media en *t* [log2(1 + conteo)] centrada y escalada con la media
  y la DE de todo el cerebro del donante (Zhuang-ABCA-2, 266 estructuras con
  ≥ 50 células).
- **Prueba**: 10.000 permutaciones (semilla 20261208) de conjuntos aleatorios del panel
  del mismo tamaño, emparejados por decil de expresión media; p = (1 + #nula ≥ observado)/(N + 1), unilateral; BH entre destinos
  por contraste y dirección. Sólo se puntúan conjuntos con ≥ 3 genes FDR < 0,05 en el panel.
- **Sensibilidad**: se recalcula V con los donantes Zhuang-ABCA-1, -3 y -4 (correlación de Spearman con ABCA-2 y solapamiento
  de las 15 dianas principales), y se repite la prueba **excluyendo la región fuente**.

## Modelos bayesianos espaciales de referencia

Dos modelos descriptivos de la **referencia no expuesta** (sin componente de exposición):

- **Normal–Gamma inversa conjugado** (`scripts/analyze_spatial_bayes.py`): ln(1 + conteo) con anatomía, bases espaciales
  anisotrópicas y efectos de corte; validación omitiendo bloques de cortes. HY: 37.811 células, 20
  cortes, 10 genes; ACA: 14.582 células, 18 cortes.
- **Beta-Binomial jerárquico de detección** (`scripts/analyze_bayesian_detection.py`): fracción de células con conteo > 0 por
  corte × estructura anatómica; cobertura predictiva de conteos en cortes excluidos ACA 97,9 %
  (Brier 0,1373 frente a 0,1405 de la referencia regional).

Ambos describen la variación basal dentro de un donante; los cortes no son réplicas animales y no modelan respuesta a PM₂.₅.

## Software

| Componente | Versión |
| :--- | :--- |
| Python | 3.14.3 |
| PyDESeq2 · pandas · NumPy · SciPy | 0.5.4 · 2.3.3 · 2.4.3 · 1.17.1 |
| scikit-learn · statsmodels · GSEApy | 1.8.0 · 0.14.6 · 1.3.1 |
| matplotlib · Plotly · anndata · nibabel | 3.10.8 · 6.6.0 · 0.13.4 · 5.4.2 |
| R | R version 4.5.2 (2025-10-31) |
| DESeq2 · apeglm · tximport (R) | 1.50.2 · 1.32.0 · 1.38.2 |
| Salmon · fastp · referencia | 2.5.1 · fastp · GENCODE M25 / GRCm38 con decoys |
| Plataforma | macOS-27.2.1-arm64-arm-64bit-Mach-O |

*Fuente:* `metadata/analysis_environment.json`, `results/ozone/methods.json`, `results/*/R_session_info.txt`.

# Resultados por estudio


![**Figura 3.** Panorama de hallazgos: genes (o miRNA) con FDR BH < 0,05 por contraste y dirección. El número de hallazgos depende del n, la profundidad, la variabilidad y el tamaño del efecto; **no** es una escala de toxicidad comparable entre regiones. <span class='tag t-med'>medido</span>](figures/fig_panorama_FDR.png){#fig-3 width="100%"}

## Hipotálamo · PM₂.₅ inhalado ([GSE145840](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145840))

<span class="tag t-med">medido</span> Con 3 animales PM y 4 FA se identifican **11 genes** con FDR < 0,05
(2 ↑, 9 ↓) de
19.452 evaluados; sólo 4 tienen
|log2FC regularizado| ≥ 1. PC1 explica 76,2 % de la varianza de los 500 genes más variables, con
marcada heterogeneidad de los controles.

| Gen | Media norm. | log2FC (MLE) | IC 95 % Wald | log2FC regularizado | p | q (BH) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| *Hipk3* | 8.632 | -0,53 | -0,71 a -0,34 | -0,49 | 1,3×10<sup>-8</sup> | 2,6×10<sup>-4</sup> |
| *Ksr2* | 6.527 | -0,54 | -0,75 a -0,33 | -0,50 | 3,5×10<sup>-7</sup> | 0,003 |
| *Tll1* | 204 | -1,34 | -1,88 a -0,81 | -1,22 | 7,2×10<sup>-7</sup> | 0,003 |
| *Pcnx* | 12.834 | -0,58 | -0,81 a -0,35 | -0,54 | 6,5×10<sup>-7</sup> | 0,003 |
| *Fzd3* | 2.518 | -1,39 | -1,97 a -0,81 | -1,25 | 2,4×10<sup>-6</sup> | 0,009 |
| *Gm13423* | 30 | 1,66 | 0,96 a 2,36 | 1,49 | 3,7×10<sup>-6</sup> | 0,012 |
| *B230312C02Rik* | 20 | 2,42 | 1,32 a 3,51 | 2,13 | 1,5×10<sup>-5</sup> | 0,042 |
| *Fstl4* | 1.808 | -0,79 | -1,15 a -0,43 | -0,70 | 1,9×10<sup>-5</sup> | 0,042 |
| *Ptar1* | 273 | -1,03 | -1,50 a -0,56 | -0,90 | 1,9×10<sup>-5</sup> | 0,042 |
| *Mmp16* | 1.045 | -0,80 | -1,17 a -0,43 | -0,70 | 2,2×10<sup>-5</sup> | 0,042 |
| *Lmbrd2* | 2.502 | -1,09 | -1,59 a -0,58 | -0,95 | 2,4×10<sup>-5</sup> | 0,042 |

*Tabla: los 11 genes con FDR < 0,05 (`results/hypothalamus/differential_expression.tsv`). IC puntuales, no ajustados por selección.*

**Fragilidad.** Al omitir un animal PM los hallazgos caen a 0, 1, 1 genes;
al omitir un FA se obtienen 12, 15, 825, 477. La dirección de los 11 genes se mantiene en los
7 reajustes (correlación de Spearman de los estadísticos de Wald con el ajuste primario
0,89–0,97). Es una señal exploratoria,
consistente en dirección pero dependiente de cada animal expuesto. GO: ningún término ORA significativo (foreground de
9 genes ↓); la GSEA preordenada da 916
términos con FDR < 0,05 (838 con NES negativo), que deben leerse a la luz de
esa fragilidad.


![**Figura 4.** Hipotálamo, sensibilidad *leave-one-out*: genes con FDR < 0,05 al reajustar sin cada animal (izquierda, escala symlog) y cuántos de los 11 hallazgos primarios siguen significativos (derecha). Fuente: `results/hypothalamus/leave_one_out_summary.tsv`. <span class='tag t-med'>medido</span>](figures/fig_hipotalamo_leave_one_out.png){#fig-4 width="100%"}


![**Figura 5.** Hipotálamo: gráfico de volcán (PM vs FA). Figura de `results/hypothalamus/figures/`.](figures/resultados/hy_volcano.png){#fig-5 width="78%"}

## Corteza cingulada anterior · PM₂.₅ intranasal ([GSE297423](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297423))

<span class="tag t-med">medido</span> Con 4 animales por grupo se identifican **1.167 genes** con FDR < 0,05
(658 ↑ y 509 ↓) de 17.360 con p ajustado;
45 tienen |log2FC regularizado| ≥ 1. PCA: PC1 39,3 %, PC2
20,7 %; los PM muestran más dispersión que los PBS y ninguna muestra se excluyó.

| Gen | log2FC (MLE) | IC 95 % Wald | log2FC regularizado | q (BH) |
| :--- | ---: | ---: | ---: | ---: |
| *Hspa5* | 0,80 | 0,68 a 0,92 | 0,79 | 3,2×10<sup>-33</sup> |
| *Pdia4* | 0,95 | 0,78 a 1,13 | 0,94 | 3,5×10<sup>-22</sup> |
| *Xbp1* | 0,73 | 0,59 a 0,87 | 0,72 | 1,5×10<sup>-21</sup> |
| *Zbtb40* | 0,98 | 0,79 a 1,18 | 0,96 | 2,3×10<sup>-19</sup> |
| *Fosb* | 1,02 | 0,82 a 1,22 | 1,00 | 2,3×10<sup>-19</sup> |
| *Nr1d1* | -0,53 | -0,63 a -0,42 | -0,51 | 4,5×10<sup>-19</sup> |
| *Homer1* | 0,61 | 0,48 a 0,73 | 0,59 | 1,2×10<sup>-18</sup> |
| *Pdia6* | 0,57 | 0,45 a 0,70 | 0,56 | 3,5×10<sup>-15</sup> |
| *Egr3* | 0,63 | 0,48 a 0,77 | 0,61 | 6,3×10<sup>-14</sup> |
| *Ciart* | -0,73 | -0,90 a -0,56 | -0,70 | 1,1×10<sup>-13</sup> |
| *Ak4* | 0,67 | 0,51 a 0,83 | 0,65 | 2,6×10<sup>-12</sup> |
| *Sgsm1* | 0,47 | 0,36 a 0,59 | 0,46 | 2,9×10<sup>-12</sup> |
| *Creld2* | 0,84 | 0,63 a 1,06 | 0,81 | 1,3×10<sup>-11</sup> |
| *Fmnl1* | 0,51 | 0,38 a 0,65 | 0,50 | 6,6×10<sup>-11</sup> |
| *P4ha1* | 0,49 | 0,36 a 0,63 | 0,48 | 5,3×10<sup>-10</sup> |

*Tabla: los 15 genes con menor q (`results/cortex/DE_PM_vs_PBS.tsv`).*

**Enriquecimiento.** ORA: **86 términos** GO con FDR < 0,05 entre los
650 genes ↑ mapeados y 2 entre los ↓; GSEA:
223 términos (208 con NES positivo).

| Término GO (ORA, genes ↑) | Solapamiento | Enriquecimiento | q (BH) |
| :--- | ---: | ---: | ---: |
| protein folding (GO:0006457) | 28/173 | 3,6× | 1,2×10<sup>-5</sup> |
| leukocyte activation (GO:0045321) | 45/463 | 2,2× | 0,002 |
| protein refolding (GO:0042026) | 8/21 | 8,5× | 0,003 |
| defense response to other organism (GO:0098542) | 39/407 | 2,2× | 0,006 |
| cytokine-mediated signaling pathway (GO:0019221) | 29/269 | 2,4× | 0,006 |
| positive regulation of cell development (GO:0010720) | 42/465 | 2,0× | 0,006 |
| positive regulation of myeloid cell differentiation (GO:0045639) | 15/91 | 3,7× | 0,006 |
| response to unfolded protein (GO:0006986) | 15/92 | 3,7× | 0,006 |
| defense response to symbiont (GO:0140546) | 37/393 | 2,1× | 0,006 |
| response to peptide hormone (GO:0043434) | 35/363 | 2,2× | 0,006 |

La combinación de chaperonas del retículo (Hspa5/BiP, Pdia4, Pdia6, Manf) y Xbp1 es compatible con una **respuesta a proteínas
mal plegadas**; en tejido bulk no puede separarse regulación de cambios de composición celular. El modelo es un ratón humanizado
para α-sinucleína; no se generaliza a ratones convencionales.


![**Figura 6.** Corteza cingulada: gráfico de volcán (PM vs PBS, 4 vs 4). Figura de `results/cortex/figures/`.](figures/resultados/aca_volcano.png){#fig-6 width="78%"}


![**Figura 7.** Corteza: términos GO significativos en ORA. Figura de `results/enrichment/cortex/figures/`.](figures/resultados/aca_ora.png){#fig-7 width="88%"}

## Hipocampo · miRNA tras PM₂.₅ ([GSE93967](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93967))

<span class="tag t-med">medido</span> De 1.245 miRNA evaluados, **1**
tiene FDR < 0,05 con 1 mg/kg (miR-5119 ↑) y **0** con 5 mg/kg; la prueba ómnibus (2 gl) da
1. PCA: PC1 38,6 %, sin separación clara de los grupos. La matriz depositada
acumula valores cerca de −3,3 (límite inferior específico de muestra).

| miRNA (PM1 vs control) | Diferencia de medias | IC 95 % | p | q (BH) | Baja detección |
| :--- | ---: | ---: | ---: | ---: | :--- |
| mmu-miR-5119 | 1,93 | 1,36 a 2,50 | 1,1×10<sup>-5</sup> | 0,013 | no |
| mmu-miR-709 | -0,41 | -0,64 a -0,18 | 0,002 | 0,173 | no |
| mmu-miR-337-5p | -0,30 | -0,48 a -0,12 | 0,003 | 0,173 | no |
| mmu-miR-467f | -0,50 | -0,81 a -0,20 | 0,004 | 0,173 | no |
| mmu-miR-466i-5p | -0,34 | -0,54 a -0,13 | 0,004 | 0,173 | no |

El miRNA central del artículo, **miR-574-5p**, disminuye con 5 mg/kg (diferencia -0,269; limma p =
0,025, **q = 0,31**): misma dirección que lo publicado, sólo con evidencia
nominal. Con 3 arrays por grupo, la ausencia de FDR no es evidencia de ausencia de efecto.


![**Figura 8.** miRNA hipocampal: volcán PM 1 mg/kg vs salino; eje X en unidades de la señal publicada. Figura de `results/mirna/figures/`.](figures/resultados/mir_volcano_pm1.png){#fig-8 width="72%"}

## Hipocampo · ozono ([E-MTAB-14917](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14917))

<span class="tag t-med">medido</span> 18.537 genes retenidos de 54.347; diseño de rango
8. PCA: PC1 49,0 %, PC2 12,4 %.

| Estrato (O₃ vs FA) | n O₃ / FA | Genes probados | FDR < 0,05 | ↑ | ↓ | FDR en familia de 4 | Términos GSEA FDR < 0,05 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 meses · APOE3 | 3 / 3 | 18.490 | 0 | 0 | 0 | 1 | 4 |
| 3 meses · APOE4 | 3 / 3 | 18.498 | 399 | 86 | 313 | 43 | 368 |
| 17 meses · APOE3 | 3 / 3 | 18.498 | 2 | 2 | 0 | 4 | 85 |
| 17 meses · APOE4 | 3 / 3 | 18.499 | 3 | 0 | 3 | 6 | 23 |

| Gen (3 m · APOE4) | log2FC (MLE) | IC 95 % | log2FC regularizado | q (BH) |
| :--- | ---: | ---: | ---: | ---: |
| *Gm45191* | -4,98 | -6,81 a -3,16 | -4,61 | 0,002 |
| *Gm38372* | -2,21 | -3,04 a -1,37 | -2,03 | 0,002 |
| *Nfasc* | -0,89 | -1,23 a -0,55 | -0,82 | 0,002 |
| *Gm42748* | -3,36 | -4,68 a -2,03 | -3,06 | 0,003 |
| *Oxsr1* | -0,55 | -0,77 a -0,33 | -0,50 | 0,004 |
| *Gm44846* | -2,58 | -3,62 a -1,54 | -2,33 | 0,004 |
| *Braf* | -0,84 | -1,19 a -0,49 | -0,76 | 0,006 |
| *Ryr3* | -1,13 | -1,60 a -0,65 | -1,02 | 0,007 |
| *Ccdc88b* | -2,14 | -3,04 a -1,24 | -1,92 | 0,007 |
| *Gm37899* | -2,63 | -3,75 a -1,51 | -2,35 | 0,007 |

**LRT global** (O₃ en algún estrato, 4 gl): **24 genes**; los primeros:
*Ryr3*, *Nfasc*, *Gm42748*, *Gm45191*, *Pex11g*, *Gm38372*, *Ntsr2*, *Ap3m1*, *Rps24*, *Braf*. **Ryr3** (receptor de rianodina 3, canal de Ca²⁺ del retículo) encabeza la lista
(p = 9,0×10<sup>-7</sup>, q = 0,017) y también aparece entre los 8
genes con respuesta dependiente de la edad (*Ryr3*, *Rps24*, *Pkig*, *Rpl26*, *Inpp5d*, *Stk11*, *Rpl34*, *Gm21586*).

**Interacción.** LRT dependiente del genotipo: **0** genes; dependiente de la edad:
**8**; triple: **0**. Los contrastes de Wald de
diferencia de respuesta dan 6 (genotipo a 3 m),
4 (genotipo a 17 m), 2
(edad en E3), 4 (edad en E4) y 0
(triple). La concentración de genes en 3 m · APOE4 es **descriptiva**; no demuestra una interacción con el genotipo.

| Término GO (GSEA, 3 m · APOE4) | NES | FDR |
| :--- | ---: | ---: |
| cytoplasmic translation | 2,65 | < 10<sup>−4</sup> |
| negative regulation of myoblast fusion | 3,06 | < 10<sup>−4</sup> |
| regulation of myoblast fusion | 2,93 | < 10<sup>−4</sup> |
| protein biosynthetic process | 2,74 | < 10<sup>−4</sup> |
| translation at postsynapse | 2,98 | < 10<sup>−4</sup> |
| translation at synapse | 2,98 | < 10<sup>−4</sup> |
| translation at presynapse | 3,00 | < 10<sup>−4</sup> |
| mitochondrial gene expression | 3,04 | < 10<sup>−4</sup> |


![**Figura 9.** Ozono: evidencia de interacción por gen (LRT y Wald) en el modelo factorial. Figura de `results/advanced_omics/figures/`.](figures/resultados/o3_interaccion.png){#fig-9 width="92%"}


![**Figura 10.** Ozono: volcanes por estrato. Figura de `results/ozone/figures/`.](figures/resultados/o3_volcano.png){#fig-10 width="92%"}

## Bulbo olfatorio · PM₂.₅ ([GSE186404](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186404))

<span class="tag t-med">medido</span> **3 mg/kg (lote 1):** 42 genes (25 ↑, 17 ↓) de
16.487. **10 mg/kg (lote 2):** 143 genes (112 ↑,
31 ↓) de 17.220; 87 con |log2FC regularizado| ≥ 1.

| Gen (3 mg/kg) | log2FC (MLE) | IC 95 % | log2FC regularizado | q (BH) |
| :--- | ---: | ---: | ---: | ---: |
| *Npas4* | -1,44 | -1,66 a -1,22 | -1,42 | 2,5×10<sup>-32</sup> |
| *Atp6ap1* | 0,68 | 0,51 a 0,86 | 0,66 | 2,7×10<sup>-10</sup> |
| *Rab7* | 0,59 | 0,43 a 0,75 | 0,57 | 2,2×10<sup>-9</sup> |
| *Ccl12* | 2,75 | 1,92 a 3,57 | 2,61 | 2,3×10<sup>-7</sup> |
| *Ier2* | -1,18 | -1,56 a -0,80 | -1,11 | 3,2×10<sup>-6</sup> |
| *Il4ra* | 1,15 | 0,78 a 1,52 | 1,09 | 3,3×10<sup>-6</sup> |
| *Sarm1* | 0,61 | 0,41 a 0,80 | 0,57 | 4,6×10<sup>-6</sup> |
| *Hif3a* | 0,94 | 0,63 a 1,25 | 0,88 | 6,9×10<sup>-6</sup> |
| *Bcl3* | 3,16 | 2,09 a 4,22 | 2,96 | 1,0×10<sup>-5</sup> |
| *Btg2* | -0,95 | -1,27 a -0,63 | -0,89 | 1,0×10<sup>-5</sup> |

| Gen (10 mg/kg) | log2FC (MLE) | IC 95 % | log2FC regularizado | q (BH) |
| :--- | ---: | ---: | ---: | ---: |
| *Icam1* | 2,71 | 2,16 a 3,26 | 2,65 | 8,7×10<sup>-18</sup> |
| *Plin4* | 3,54 | 2,78 a 4,30 | 3,45 | 8,3×10<sup>-16</sup> |
| *Ccl12* | 5,40 | 4,17 a 6,63 | 5,25 | 5,0×10<sup>-14</sup> |
| *Acer2* | 2,02 | 1,53 a 2,50 | 1,95 | 2,1×10<sup>-12</sup> |
| *Cxcl10* | 3,17 | 2,35 a 3,98 | 3,06 | 8,5×10<sup>-11</sup> |
| *Npas4* | -1,86 | -2,35 a -1,38 | -1,79 | 1,9×10<sup>-10</sup> |
| *Gfap* | 1,35 | 1,00 a 1,71 | 1,30 | 2,5×10<sup>-10</sup> |
| *Fos* | -1,94 | -2,46 a -1,42 | -1,86 | 6,6×10<sup>-10</sup> |
| *Nr4a1* | -1,68 | -2,17 a -1,18 | -1,60 | 4,6×10<sup>-8</sup> |
| *Slc2a1* | 0,85 | 0,59 a 1,11 | 0,80 | 2,7×10<sup>-7</sup> |

16 genes son significativos en ambas dosis (*Npas4*, *Ccl12*, *Ier2*, *Il4ra*, *Hif3a*, *Btg2*, *Osmr*, *Lrg1*, *Galnt15*, *Acer2*, *Il1r1*, *Ccr5*…); de los
166 significativos en alguna dosis, 79 % tienen la misma dirección en la otra. **Npas4** (gen de actividad
neuronal) disminuye en ambas. La dosis alta añade marcadores inflamatorios y gliales (Icam1, Cxcl10, Gfap, Lcn2, C5ar1, Gbp2). Como
cada dosis está en su propio lote, la diferencia 42 frente a 143 **no** puede atribuirse a la dosis.


![**Figura 11.** Bulbo olfatorio, 10 mg/kg vs control del lote 2: volcán. Figura de `results/olfactory_bulb/PM10_vs_Ctrl_batch2/figures/`.](figures/resultados/mob10_volcano.png){#fig-11 width="72%"}

## Reproducción de resultados publicados

<span class="tag t-rep">reproducido</span>

| Estudio | Publicado | Recalculado | Clasificación |
| :--- | :--- | :--- | :--- |
| Corteza [[9](#ref-9)] | 109 / 1.205 / 1.222 / 639 genes (PFF / PM / PM-PFF / PM-PFF→PM) | 109 / 1.205 / 1.222 / 639; Jaccard = 1,0; ρ MLE = 1,0 | **Exacta** (conteos idénticos a GEO; modelo de 20 animales) |
| Hipotálamo [[8](#ref-8)] | 17 PM, 761 HFD | 0 PM, 3.600 HFD (sin RUVg) | **No reproducible exactamente**: faltan genes control y *k* de RUVg |
| miRNA [[10](#ref-10)] | miR-574-5p ↓ (qPCR y arrays) | 5 mg/kg: diferencia -0,27, p limma 0,025, q 0,31 | Dirección reproducida; evidencia nominal |
| Ozono [[11](#ref-11)] | 2.501 genes E4 vs E3 | ρ efectos = 0,865; misma dirección 87,9 %; Jaccard selección 0,61 | Parcial–alta (cuantificador y diseño distintos) |

En la corteza, marcadores del cromosoma Y (Ddx3y, Uty, Kdm5d) con cero conteos en los 4 PBS del contraste primario plantean una
pregunta abierta sobre la composición por sexo: justifica verificar el sexo con metadatos independientes. En hipotálamo, la
leyenda de la figura S9C del suplemento llama «músculo» a un panel rotulado como hipotálamo; se documenta en
`results/replication_pm/summary.json`.


![**Figura 12.** Corteza: genes FDR publicados frente a reajuste independiente con el modelo de 20 animales.](figures/resultados/rep_cortex.png){#fig-12 width="80%"}

## Integración espacial (atlas sin exposición)

<span class="tag t-inf">inferido / simulado</span>

| Contraste | Genes FDR < 0,05 | En el panel MERFISH | Células de referencia |
| :--- | ---: | :--- | ---: |
| Hipotálamo PM | 11 | 1 (*Tll1*) | 37.811 |
| Corteza PM | 1.167 | 76 (*Fosb*, *Egr3*, *S1pr1*…) | 14.582 |
| Hipocampo O₃ 3 m · APOE4 | 399 | 6 (*Epha6*…) | 53.028 |
| Bulbo 3 mg/kg | 42 | 3 (*Npas4*, *Ccnd2*, *Aqp1*) | 78.187 |
| Bulbo 10 mg/kg | 143 | 22 (*Gfap*, *Npas4*, *A2m*…) | 78.187 |

Tll1 se detecta en 667 de 37.811 células hipotalámicas
(1,8 %); su multiplicador central es 0,428×.
Fosb se detecta en 1.418 de 14.582 células de ACA, con multiplicador
1,996×. Los genes corticales principales del transcriptoma completo (Hspa5, Pdia4, Xbp1) **no** están
en el panel. Los modelos bayesianos de referencia muestran calibración deficiente para células positivas (HY: cobertura 0 % entre
positivas para Tll1) y mejoras de RMSE marginales frente a una referencia anatómica; se informan como descripción de la variación
basal, no como reconstrucción validada.


![**Figura 13.** Detección basal de Tll1 por subestructura hipotalámica en el donante no expuesto. Figura de `results/spatial_reference/figures/`.](figures/resultados/tll1_substructure.png){#fig-13 width="80%"}

## Complemento bayesiano por tipo celular

<span class="tag t-inf">simulado</span>

### Hiperparámetros y contracción

| Contraste | Genes | Grupos | τ mediana [IC 95 %] | σ<sub>u</sub> mediana [IC 95 %] | Máx. verosimilitud τ / σ<sub>u</sub> | Contracción: mediana de ∣E[η]∣ / ∣β̂∣ | FDR < 0,05 | P(η>0) > 0,975 o < 0,025 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Hipotálamo · PM | 1.003 | 11 | 0,28 [0,23–0,34] | 0,07 [0,00–0,24] | 0,29 / 0,00 | 0,22 | 1 | 4 (0 ↑, 4 ↓) |
| Corteza · PM | 916 | 9 | 0,06 [0,00–0,14] | 0,24 [0,14–0,29] | 0,08 / 0,25 | 0,56 | 76 | 113 (69 ↑, 44 ↓) |
| Hipocampo O₃ · 3 m APOE3 | 1.008 | 8 | 0,01 [0,00–0,04] | 0,02 [0,00–0,06] | 0,00 / 0,00 | 0,00 | 0 | 0 (0 ↑, 0 ↓) |
| Hipocampo O₃ · 3 m APOE4 | 1.008 | 8 | 0,21 [0,05–0,27] | 0,23 [0,01–0,43] | 0,23 / 0,23 | 0,28 | 6 | 30 (11 ↑, 19 ↓) |
| Hipocampo O₃ · 17 m APOE3 | 1.008 | 8 | 0,02 [0,00–0,07] | 0,05 [0,00–0,12] | 0,00 / 0,08 | 0,02 | 0 | 0 (0 ↑, 0 ↓) |
| Hipocampo O₃ · 17 m APOE4 | 1.008 | 8 | 0,18 [0,12–0,22] | 0,06 [0,00–0,20] | 0,19 / 0,00 | 0,18 | 1 | 9 (3 ↑, 6 ↓) |
| Bulbo · 3 mg/kg | 886 | 8 | 0,04 [0,00–0,09] | 0,11 [0,04–0,14] | 0,04 / 0,12 | 0,26 | 3 | 14 (9 ↑, 5 ↓) |
| Bulbo · 10 mg/kg | 933 | 8 | 0,20 [0,13–0,23] | 0,09 [0,00–0,22] | 0,23 / 0,00 | 0,44 | 22 | 39 (15 ↑, 24 ↓) |

En el escenario determinista el efecto de cada tipo celular es exactamente β̂ (razón 1, sin intervalo por tipo). En el
bayesiano, el efecto regional η se **contrae hacia 0** en proporción al ruido de cada gen y a la dispersión de efectos del contraste:
la mediana de |E[η]|/|β̂| es 0,56 en corteza y mucho menor en los estratos de ozono sin señal, donde
τ es casi cero y todo se contrae. En corteza σ<sub>u</sub> (heterogeneidad específica de tipo) es mayor que τ; en la mayoría de los
contrastes σ<sub>u</sub> es compatible con cero. Los genes con evidencia fuerte por FDR siguen siendo los que el modelo separa de cero:
en corteza 71 de los 113 genes con P(η>0) > 0,975 o < 0,025 tienen además FDR < 0,05
(de 76 con FDR en el panel); en hipocampo 3 m · APOE4, 4 de 30.
Sin ningún gen con esa probabilidad extrema: Hipocampo O₃ · 3 m APOE3, Hipocampo O₃ · 17 m APOE3.

| Contraste | Genes con P(η>0) > 0,975 o < 0,025 (ordenados por |P − 0,5|) |
| :--- | :--- |
| Hipotálamo · PM | *Tll1*, *Fosl2*, *Nr4a3*, *Clic5* |
| Corteza · PM | *Fosb*, *Egr3*, *S1pr1*, *C730002L08Rik*, *Pcdh8*, *Fosl2*, *Col19a1*, *Iqgap2*, *Zfp831*, *Rorb* … (+103) |
| Hipocampo O₃ · 3 m APOE4 | *Ntsr2*, *Id2*, *Epha6*, *Cnr1*, *Ar*, *Tns1*, *Chrna7*, *Creb5*, *Coro1a*, *Rgs5* … (+20) |
| Hipocampo O₃ · 17 m APOE4 | *Mme*, *Dscaml1*, *Rcn1*, *Sulf2*, *Nefh*, *Ntng1*, *Rgs16*, *Trpc4*, *Esrrg* |
| Bulbo · 3 mg/kg | *Npas4*, *Aqp1*, *Ccnd2*, *Hrh3*, *Penk*, *Epha3*, *Amigo2*, *Kcnip1*, *Scgn*, *Lpar1* … (+4) |
| Bulbo · 10 mg/kg | *Gfap*, *Npas4*, *Hrh3*, *Crhr1*, *A2m*, *Kcnh8*, *Ctss*, *Lcp1*, *Ccn4*, *Lama3* … (+29) |


![**Figura 14.** Determinista frente a bayesiano: cada punto es un gen del panel, log₂FC MLE (x) frente a la media posterior del efecto regional η (y) con su IC 95 %. Línea discontinua: identidad (escenario determinista). Naranja: FDR < 0,05 en el análisis bulk. Fuente: `results/bayesian_simulation/posterior_regional_by_gene.tsv.gz`. <span class='tag t-inf'>simulado</span>](figures/fig_bayes_contraccion.png){#fig-14 width="100%"}

### Pares gen × tipo celular

| Contraste | Pares P(δ>0) > 0,95 | Pares < 0,05 | Genes | …en todos los tipos | Grupos más frecuentes (pares) | Varianza a priori de u aprendida (media) |
| :--- | ---: | ---: | ---: | ---: | :--- | ---: |
| Hipotálamo · PM | 2 | 71 | 16 | 4 | 14 HY Glut (11), 12 HY GABA (9), 11 CNU-HYa GABA (7) | 0,09 % |
| Corteza · PM | 54 | 47 | 99 | 0 | 01 IT-ET Glut (78), 30 Astro-Epen (11), 02 NP-CT-L6b Glut (3) | 4,69 % |
| Hipocampo O₃ · 3 m APOE4 | 10 | 20 | 30 | 0 | 01 IT-ET Glut (12), 30 Astro-Epen (7), 31 OPC-Oligo (6) | 1,34 % |
| Hipocampo O₃ · 17 m APOE4 | 18 | 45 | 13 | 6 | 01 IT-ET Glut (12), 04 DG-IMN Glut (8), 07 CTX-MGE GABA (8) | 0,24 % |
| Bulbo · 3 mg/kg | 18 | 8 | 26 | 0 | 05 OB-IMN GABA (23), 32 OEC (2), 34 Immune (1) | 2,75 % |
| Bulbo · 10 mg/kg | 75 | 72 | 63 | 11 | 05 OB-IMN GABA (52), 03 OB-CR Glut (18), 33 Vascular (16) | 0,80 % |

Sin ningún par: Hipocampo O₃ · 3 m APOE3, Hipocampo O₃ · 17 m APOE3. Los datos explican como máximo **4,7 %** (media por contraste)
de la varianza a priori de la desviación específica de tipo \(u_{gk}\): esa parte del efecto **casi no se aprende**. Por eso la
probabilidad extrema aparece en el tipo con **mayor peso** w: el modelo reasigna la señal bulk a quien más contribuye a ella, lo que es
una consecuencia de los pesos del atlas no expuesto y **no** demuestra que ese tipo haya respondido. Ejemplo: *Fosb* en corteza
(β̂ = 1,02), cuyo grupo de mayor peso es IT-ET Glut (w = 0,69): E[δ] = 1,02
[0,73, 1,32], P(δ>0) = 1,000; en los otros 8 grupos la media posterior
mediana es 0,18, con intervalos que incluyen 0 (capturas 3D en la sección de modelos 3D). La sensibilidad a la
composición (Dirichlet con α<sub>k</sub> = n<sub>k</sub> + ½) cambia 4
clasificaciones P > 0,95 / < 0,05 en corteza y ninguna en los demás contrastes.

### Chequeo de recuperación

| Escenario simulado | Cobertura IC 95 % δ (bayes) | Cobertura η (bayes) | Cobertura determinista β̂ ± 1,96 s | RMSE δ bayes | RMSE δ determinista |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Sigue el modelo | 96,6 % | 95,9 % | 89,1 % | 0,166 | 0,507 |
| Efecto en un solo tipo (mal especificado) | 98,3 % | 96,1 % | 94,5 % | 0,118 | 0,481 |

La cobertura bayesiana queda cerca del 95 % nominal, y por encima en los estratos sin señal (τ ≈ 0), donde los intervalos son
conservadores. Aplicar el intervalo determinista a cada tipo celular, como si todos tuvieran el mismo efecto, cubre menos cuando hay
heterogeneidad entre tipos y su error cuadrático medio es varias veces mayor. El modelo es **honesto sobre su incertidumbre**, aunque
aprenda poco sobre los tipos individuales.


![**Figura 15.** Chequeo de recuperación: cobertura del IC 95 % de δ por contraste en datos simulados con los parámetros reales, para el intervalo bayesiano (azul) y el determinista aplicado a cada tipo (naranja). Relleno: datos que siguen el modelo; vacío: efecto concentrado en un tipo. Fuente: `results/bayesian_simulation/summary.json` y `recovery_check.tsv`. <span class='tag t-inf'>simulado</span>](figures/fig_bayes_recuperacion.png){#fig-15 width="92%"}

## Red de proyecciones inferida

<span class="tag t-inf">inferido</span>

| Conjunto | Genes en panel | Observado | Nula (media ± DE) | p permutación | p sin la región fuente |
| :--- | ---: | ---: | ---: | ---: | ---: |
| ACA_PM ↑ | 51 | 0,048 | 0,030 ± 0,011 | 0,055 | 0,399 |
| ACA_PM ↓ | 25 | 0,035 | 0,016 ± 0,013 | 0,072 | 0,408 |
| HIP_M3_E4 ↓ | 4 | 0,146 | 0,020 ± 0,091 | 0,091 | 0,243 |
| MOB_PM10 ↑ | 14 | -0,089 | 0,030 ± 0,066 | 0,986 | 0,262 |
| MOB_PM10 ↓ | 8 | 0,173 | 0,027 ± 0,082 | 0,059 | 0,257 |

Sólo 5 conjuntos tienen ≥ 3 genes en el panel; ninguno alcanza p < 0,05 (mínimo 0,055). Gran parte del peso
cae dentro de la propia región fuente: al excluirla los p suben a 0,24–0,41.
La vulnerabilidad V calculada con los otros donantes del atlas se correlaciona de forma variable con la de ABCA-2 (Spearman 0,35–0,84), de modo que la elección del donante también pesa. MOB cuenta con un solo
experimento de tipo silvestre, lo que hace su red especialmente incierta. Hipotálamo no puede puntuarse (1 gen en el panel).


![**Figura 16.** Red inferida: vulnerabilidad ponderada observada (rombo) frente a la distribución nula de 10.000 conjuntos aleatorios emparejados por expresión (barra gris, media ± 1,96 DE). Fuente: `results/network_inference/network_scores.tsv`. <span class='tag t-inf'>inferido</span>](figures/fig_red_permutaciones.png){#fig-16 width="92%"}


![**Figura 17.** Red inferida: puntaje combinado por destino. Figura de `results/network_inference/figures/`.](figures/resultados/red_heatmap.png){#fig-17 width="100%"}

# Modelos 3D: capturas de los visores

Las capturas se generaron con `scripts/capture_report_3d.py`: servidor HTTP local sobre `docs/`, Chrome sin interfaz
(Chrome/158.0.8127.109) con WebGL por software (SwiftShader), ventana 1680×1250 y factor de escala
2. Cada estado se fija con los propios controles del visor (gen, contraste, vista, tractos, trayectorias Allen) y se
registra en `figures/captures_3d.json` con el SHA-256 de cada PNG. En los visores celulares el panel izquierdo es la
**referencia medida** (MERFISH, donante no expuesto) y el derecho el **escenario simulado** (misma geometría y escala de color); las
superficies de tractos son anatómicas (CCFv3) y las líneas finas son trayectorias de proyección de ratones no expuestos.

## Hipotálamo · Tll1


![**Figura 18.** Hipotálamo, *Tll1* (único hallazgo FDR del hipotálamo presente en el panel). Izquierda: conteos MERFISH medidos en 37.811 células del donante no expuesto [log2(1 + conteo)]. Derecha: escenario PM₂.₅ **simulado** (multiplicador uniforme 2^β, β = log2FC regularizado). Superficies: tractos CCF relevantes (fórnix, comisura anterior, cápsula interna, pedúnculo cerebral, haz prosencefálico medial, estría terminal, tracto mamilotalámico, quiasma óptico). <span class='tag t-med'>medido</span> referencia · <span class='tag t-inf'>simulado</span> escenario · anatómico: tractos](figures/3d_01_hipotalamo_Tll1_tractos.png){#fig-18 width="100%"}


![**Figura 19.** Hipotálamo, *Tll1*, en el contexto del cerebro completo con las trayectorias de los experimentos Allen inyectados en núcleos hipotalámicos (reflejadas al hemisferio de referencia). Las trayectorias son de ratones no expuestos; muestran rutas anatómicas posibles, no propagación de la exposición. <span class='tag t-inf'>simulado / anatómico</span>](figures/3d_02_hipotalamo_Tll1_cerebro_completo.png){#fig-19 width="100%"}

## Corteza cingulada anterior · Fosb


![**Figura 20.** Corteza cingulada anterior, *Fosb* (gen del panel con menor q en la corteza; multiplicador 2,00×). Células MERFISH de ACAd y ACAv (14.582); tractos: cuerpo calloso, haz del cíngulo y comisura anterior. <span class='tag t-med'>medido</span> / <span class='tag t-inf'>simulado</span>](figures/3d_03_corteza_Fosb_tractos.png){#fig-20 width="100%"}


![**Figura 21.** Corteza cingulada, *Fosb*, vista de cerebro completo con las 5 trayectorias Allen inyectadas en ACAd/ACAv (leyenda inferior con el identificador de cada experimento). Conectividad medida en ratones de tipo silvestre no expuestos. <span class='tag t-inf'>simulado / anatómico</span>](figures/3d_04_corteza_Fosb_conectividad_cerebro.png){#fig-21 width="100%"}

## Corteza cingulada anterior · Fosb · complemento bayesiano

Las dos capturas siguientes usan el modo bayesiano del visor de corteza (`scripts/capture_report_3d.py --hide-zero`, el
mismo juego de capturas de la presentación de hallazgos). Para que sobre la anatomía sólo se vean células con señal medida, se
**ocultan las 13.164 células con conteo medido cero** y se muestran 1.418 de 14.582; la
exclusión es sólo visual (una célula con conteo cero sigue en cero en cualquier escenario).


![**Figura 22.** Corteza cingulada, *Fosb*, **media posterior de δ por tipo celular** (escala divergente centrada en 0). IT-ET Glut (w = 0,69): E[δ] = 1,02 [0,73, 1,32]; resto de los tipos ≈ 0,18, con intervalos que incluyen 0. Izquierda: referencia MERFISH medida; derecha: escenario bayesiano (\(E^{\mathrm{ref}}_{c,g}\,2^{\mathbb E[\delta_{g,k(c)}]}\)). <span class='tag t-med'>medido</span> referencia · <span class='tag t-inf'>simulado</span> escenario bayesiano](figures/3d_10_corteza_Fosb_bayes_media.png){#fig-22 width="100%"}


![**Figura 23.** Corteza cingulada, *Fosb*, **P(δ > 0) por tipo celular**. La probabilidad extrema se concentra en el tipo de mayor peso (P = 1,000 en IT-ET Glut): refleja la reasignación de la señal bulk según los pesos del atlas no expuesto, no una medición de qué célula respondió. <span class='tag t-inf'>simulado bayesiano</span>](figures/3d_11_corteza_Fosb_bayes_prob.png){#fig-23 width="100%"}

## Hipocampo · ozono 3 meses APOE4 · Epha6


![**Figura 24.** Hipocampo (CA1–CA3, giro dentado; 53.028 células), estrato de ozono 3 meses · APOE4, *Epha6* (↓, FDR < 0,05 en el estrato). Tractos: fimbria y álveo, fórnix, comisuras hipocampales, cuerpo calloso, cíngulo, estría terminal. El panel derecho es el escenario O₃ **simulado**. <span class='tag t-med'>medido</span> / <span class='tag t-inf'>simulado</span>](figures/3d_05_hipocampo_O3_M3E4_Epha6_fimbria.png){#fig-24 width="100%"}

## Bulbo olfatorio · 10 mg/kg · Gfap


![**Figura 25.** Bulbo olfatorio principal (78.187 células), contraste 10 mg/kg vs control del lote 2, *Gfap* (↑, marcador astroglial, FDR < 0,05). Tractos: tracto olfatorio lateral, capa del nervio olfatorio y comisura anterior. <span class='tag t-med'>medido</span> / <span class='tag t-inf'>simulado</span>](figures/3d_06_bulbo_10mgkg_Gfap_LOT.png){#fig-25 width="100%"}


![**Figura 26.** Bulbo olfatorio, *Gfap*, en el cerebro completo con el único experimento Allen de tipo silvestre inyectado en MOB. <span class='tag t-inf'>simulado / anatómico</span>](figures/3d_09_bulbo_10mgkg_Gfap_cerebro.png){#fig-26 width="100%"}

## Visor de la red inferida


![**Figura 27.** Red inferida desde la corteza cingulada (genes ↑ de ACA, n = 51 en el panel): regiones destino coloreadas por el puntaje combinado w·V (rojo: positivo; azul: negativo) y trayectorias Allen. Ningún conjunto alcanza p < 0,05 (este: p = 0,055). <span class='tag t-inf'>inferido</span>](figures/3d_07_red_ACA_up.png){#fig-27 width="86%"}


![**Figura 28.** Red inferida desde el hipocampo (ozono 3 m · APOE4, genes ↓, n = 4 en el panel; p = 0,091). <span class='tag t-inf'>inferido</span>](figures/3d_08_red_HIP_M3E4_down.png){#fig-28 width="86%"}

| Captura | Visor | Estado fijado | Naturaleza |
| :--- | :--- | :--- | :--- |
| 3d_01_hipotalamo_Tll1_tractos | `docs/assets/viewer/index-es.html` | gene=Tll1, focus=hypothalamus, tracts=region, streamlines=none | medido (referencia) + simulado (escenario) + anatómico (tractos CCF) |
| 3d_02_hipotalamo_Tll1_cerebro_completo | `docs/assets/viewer/index-es.html` | gene=Tll1, focus=brain, tracts=region, streamlines=region | medido + simulado + tractos CCF + trayectorias Allen (ratones no expuestos) |
| 3d_03_corteza_Fosb_tractos | `docs/assets/viewer-cortex/index-es.html` | gene=Fosb, focus=hypothalamus, tracts=region, streamlines=none | medido + simulado + tractos CCF |
| 3d_04_corteza_Fosb_conectividad_cerebro | `docs/assets/viewer-cortex/index-es.html` | gene=Fosb, focus=brain, tracts=region, streamlines=region | medido + simulado + tractos CCF + conectividad Allen |
| 3d_05_hipocampo_O3_M3E4_Epha6_fimbria | `docs/assets/viewer-hippocampus/index-es.html` | gene=Epha6, contrast=M3_E4, focus=hypothalamus, tracts=region, streamlines=none | medido + simulado + tractos CCF (fimbria/fórnix) |
| 3d_06_bulbo_10mgkg_Gfap_LOT | `docs/assets/viewer-olfactory/index-es.html` | gene=Gfap, contrast=10, focus=hypothalamus, tracts=region, streamlines=none | medido + simulado + tractos CCF (tracto olfatorio lateral) |
| 3d_07_red_ACA_up | `docs/assets/viewer-network/index-es.html` | netset=ACA_PM\|up, topn=10, hemisphere=both, tracts=used | inferido (conectividad Allen × expresión basal del atlas) |
| 3d_08_red_HIP_M3E4_down | `docs/assets/viewer-network/index-es.html` | netset=HIP_M3_E4\|down, topn=10, hemisphere=both, tracts=used | inferido (conectividad Allen × expresión basal del atlas) |
| 3d_09_bulbo_10mgkg_Gfap_cerebro | `docs/assets/viewer-olfactory/index-es.html` | gene=Gfap, contrast=10, focus=brain, tracts=region, streamlines=region | medido + simulado + tractos CCF + conectividad Allen (1 experimento MOB) |
| 3d_10_corteza_Fosb_bayes_media | `docs/assets/viewer-cortex/index-es.html` | gene=Fosb, scenario=bayes_mean, focus=hypothalamus, tracts=none, streamlines=none, hide-zero=True | medido (referencia) + simulado bayesiano (media posterior de δ por tipo celular) |
| 3d_11_corteza_Fosb_bayes_prob | `docs/assets/viewer-cortex/index-es.html` | gene=Fosb, scenario=bayes_prob, focus=hypothalamus, tracts=none, streamlines=none, hide-zero=True | medido (referencia) + simulado bayesiano (P(δ > 0) por tipo celular) |

# Discusión

**Lo más sólido.** La corteza cingulada anterior ofrece la evidencia más amplia y coherente: 1.167 genes con
sólo 4 animales por grupo, una firma funcional nítida (plegamiento de proteínas, chaperonas del retículo, Xbp1) y una reproducción
computacional exacta del análisis de los autores. El bulbo olfatorio, la puerta de entrada propuesta para partículas inhaladas
[[7](#ref-7)], muestra en ambas dosis genes inflamatorios y gliales (Ccl12, Osmr, Lrg1, Icam1, Gfap, Lcn2) y una
disminución de Npas4, en línea con la neuroinflamación descrita en el artículo original [[12](#ref-12)].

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

## Limitaciones

- **Tamaño muestral**: 3–4 animales por grupo en todos los contrastes; poder bajo y resultados sensibles a un animal (hipotálamo).
- **Confusión de diseño**: bulbo olfatorio con dosis anidada en lote; GSE292770 con tratamiento confundido con la preparación de
  bibliotecas (descartado); ozono sin covariables de lote ni RIN depositadas.
- **Heterogeneidad**: vías (inhalación, intranasal, orofaríngea), dosis, duración, cepas (incluye α-sinucleína y APOE humanizados),
  edades y plataformas distintas; casi exclusivamente machos; sexo no informado en la corteza y marcadores Y discordantes.
- **Atlas sin exposición**: un donante macho; panel de 1.122 genes; registro CCF con 6,5 %–8,5 % de discordancia con la anotación;
  conectividad de ratones silvestres no expuestos y un solo experimento para MOB.
- **Insumos incompletos**: hipotálamo sin factores RUVg; escala de miRNA no documentada; NO₂ sin datos por muestra.
- **Tejido bulk**: cambios de composición celular y de regulación génica no pueden separarse.
- **Identificabilidad (complemento bayesiano)**: una observación bulk por gen; el efecto por tipo celular apenas se aprende
  (≤ 4,7 % de la varianza a priori de u, media por contraste) y lo ordenan los pesos w del atlas no
  expuesto. σ<sub>u</sub> sólo se distingue de τ porque unos genes se concentran en un tipo y otros se reparten; las probabilidades
  P(δ>0) extremas por tipo son consecuencia de los pesos, no evidencia de respuesta celular.
- **Inferencia ≠ causalidad**: el escenario espacial y la red son herramientas de generación de hipótesis.

## Trabajo futuro

1. Solicitar a los autores las matrices por muestra de NO₂ (Yan 2020; Li 2026) y los insumos RUVg del hipotálamo.
2. Validar Ryr3, Npas4 y la firma de chaperonas (Hspa5, Pdia4, Xbp1) con qPCR o hibridación in situ en animales expuestos independientes.
3. Transcriptómica espacial o unicelular **en animales expuestos** (idealmente ambos sexos) para pasar de «dónde se expresa» a «qué responde».
4. Requantificar GSE186404 y GSE292770 desde FASTQ (ENA) con el mismo flujo del ozono para separar efectos técnicos.
5. Ampliar la red con trazados Cre-dependientes por tipo celular y con más inyecciones en bulbo olfatorio.

# Reproducibilidad

Repositorio: <https://github.com/AmaruSimonAgueroJimenez/Air-Pollution-Brain-Omics-Mouse> · sitio:
<https://amarusimonaguerojimenez.github.io/Air-Pollution-Brain-Omics-Mouse/es/>. Commits de referencia: `861cdc5` (tractos de
sustancia blanca, conectividad Allen, visores de hipocampo y bulbo olfatorio), `71caa4c` (red de proyecciones inferida y simulación de
vulnerabilidad de tractos), `acf96f1` (presentación de hallazgos) y `3b4c50a` (complemento bayesiano por tipo celular); este informe se generó sobre `c0e27b1` con cambios locales sin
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
`results/*/R_session_info.txt`. Semillas fijas: 20261018 (análisis primarios), 20261208 (permutaciones de red), 20261210 (complemento bayesiano).

# Bibliografía

1. []{#ref-1}Zhang M, Pan X, Jung W, et al. Molecularly defined and spatially resolved cell atlas of the whole mouse brain. Nature. 2023;624:343–354. <https://doi.org/10.1038/s41586-023-06808-9>
2. []{#ref-2}Yao Z, van Velthoven CTJ, Kunst M, et al. A high-resolution transcriptomic and spatial atlas of cell types in the whole mouse brain. Nature. 2023;624:317–332. <https://doi.org/10.1038/s41586-023-06812-z>
3. []{#ref-3}Wang Q, Ding SL, Li Y, et al. The Allen Mouse Brain Common Coordinate Framework: a 3D reference atlas. Cell. 2020;181(4):936–953.e20. <https://doi.org/10.1016/j.cell.2020.04.007>
4. []{#ref-4}Oh SW, Harris JA, Ng L, et al. A mesoscale connectome of the mouse brain. Nature. 2014;508:207–214. <https://doi.org/10.1038/nature13186>
5. []{#ref-5}Livingston G, Huntley J, Sommerlad A, et al. Dementia prevention, intervention, and care: 2020 report of the Lancet Commission. Lancet. 2020;396(10248):413–446. <https://doi.org/10.1016/S0140-6736(20)30367-6>
6. []{#ref-6}Block ML, Calderón-Garcidueñas L. Air pollution: mechanisms of neuroinflammation and CNS disease. Trends Neurosci. 2009;32(9):506–516. <https://doi.org/10.1016/j.tins.2009.05.009>
7. []{#ref-7}Oberdörster G, Sharp Z, Atudorei V, et al. Translocation of inhaled ultrafine particles to the brain. Inhal Toxicol. 2004;16(6–7):437–445. <https://doi.org/10.1080/08958370490439597>
8. []{#ref-8}Rajagopalan S, Park B, Palanivel R, et al. Metabolic effects of air pollution exposure and reversibility. J Clin Invest. 2020;130(11):6034–6040. <https://doi.org/10.1172/JCI137315>
9. []{#ref-9}Zhang X, Liu H, Wu X, et al. Lewy body dementia promotion by air pollutants. Science. 2025;389(6764):eadu4132. <https://doi.org/10.1126/science.adu4132>
10. []{#ref-10}Ku T, Li B, Gao R, et al. NF-κB-regulated microRNA-574-5p underlies synaptic and cognitive impairment in response to atmospheric PM2.5 aspiration. Part Fibre Toxicol. 2017;14(1):34. <https://doi.org/10.1186/s12989-017-0215-3>
11. []{#ref-11}Nakamya MF, Hu K, Jiang C, Chong Z, Liu RM. Age- and ApoE genotype-dependent transcriptomic responses to O3 in the hippocampus of mice. Int J Mol Sci. 2025;26(6):2407. <https://doi.org/10.3390/ijms26062407>
12. []{#ref-12}Wei S, Xu T, Sang N, et al. Mixed metal components in PM2.5 contribute to chemokine receptor CCR5-mediated neuroinflammation and neuropathological changes in the mouse olfactory bulb. Environ Sci Technol. 2024;58:4914–4925. <https://doi.org/10.1021/acs.est.3c08506>
13. []{#ref-13}Eom Y, Lee HK, Kim YK, et al. Prenatal exposure to particulate matter impairs offspring behavior via hippocampal NMDA receptor reduction: an in vivo and ex vivo study. Environ Int. 2026;211:110270. <https://doi.org/10.1016/j.envint.2026.110270>
14. []{#ref-14}Yan W, Yue H, Ji X, Li G, Sang N. Prenatal NO2 exposure and neurodevelopmental disorders in offspring mice: transcriptomics reveals sex-dependent changes in cerebral gene expression. Environ Int. 2020;138:105659. <https://doi.org/10.1016/j.envint.2020.105659>
15. []{#ref-15}Li W, Wang X, Tang S, et al. Gestational NO₂ exposure induces anxiety- and depression-like behaviors in mice via hippocampal PTGDS-PGD2 activation and tryptophan metabolism reprogramming. Neurotoxicology. 2026;116:103527. <https://doi.org/10.1016/j.neuro.2026.103527>
16. []{#ref-16}De Filippo, Roberto; Schmitz, Dietmar. Transcriptomic mapping of the 5-HT receptor landscape. Patterns. 2024;5(10):101048. <https://doi.org/10.1016/j.patter.2024.101048>
17. []{#ref-17}Xiong, Feng; Liu, Lijuan; Peng, Hanchuan. Reconstruction of a connectome of single neurons in mouse brains by cross-validating multi-scale multi-modality data. Nature Methods. 2025;22(12):2670–2683. <https://doi.org/10.1038/s41592-025-02784-2>
18. []{#ref-18}Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics. 2018;34(17):i884–i890. <https://doi.org/10.1093/bioinformatics/bty560>
19. []{#ref-19}Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. Salmon provides fast and bias-aware quantification of transcript expression. Nat Methods. 2017;14(4):417–419. <https://doi.org/10.1038/nmeth.4197>
20. []{#ref-20}Frankish A, Diekhans M, Ferreira AM, et al. GENCODE reference annotation for the human and mouse genomes. Nucleic Acids Res. 2019;47(D1):D766–D773. <https://doi.org/10.1093/nar/gky955>
21. []{#ref-21}Soneson C, Love MI, Robinson MD. Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. F1000Research. 2015;4:1521. <https://doi.org/10.12688/f1000research.7563.2>
22. []{#ref-22}Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc B. 1995;57(1):289–300. <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>
23. []{#ref-23}Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. Bioinformatics. 2019;35(12):2084–2092. <https://doi.org/10.1093/bioinformatics/bty895>
24. []{#ref-24}Muzellec B, Teleńczuk M, Cabeli V, Andreux M. PyDESeq2: a python package for bulk RNA-seq differential expression analysis. Bioinformatics. 2023;39(9):btad547. <https://doi.org/10.1093/bioinformatics/btad547>
25. []{#ref-25}Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014;15:550. <https://doi.org/10.1186/s13059-014-0550-8>
26. []{#ref-26}Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43(7):e47. <https://doi.org/10.1093/nar/gkv007>
27. []{#ref-27}Zhang X, et al. Código y datos depositados de «Lewy body dementia promotion by air pollutants». Zenodo. 2025. <https://doi.org/10.5281/zenodo.15374632>
28. []{#ref-28}Ashburner M, Ball CA, Blake JA, et al. Gene Ontology: tool for the unification of biology. Nat Genet. 2000;25(1):25–29. <https://doi.org/10.1038/75556>
29. []{#ref-29}Subramanian A, Tamayo P, Mootha VK, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. PNAS. 2005;102(43):15545–15550. <https://doi.org/10.1073/pnas.0506580102>
30. []{#ref-30}Fang Z, Liu X, Peltz G. GSEApy: a comprehensive package for performing gene set enrichment analysis in Python. Bioinformatics. 2023;39(1):btac757. <https://doi.org/10.1093/bioinformatics/btac757>
31. []{#ref-31}GBD 2019 Risk Factors Collaborators. Global burden of 87 risk factors in 204 countries and territories, 1990–2019: a systematic analysis for the Global Burden of Disease Study 2019. Lancet. 2020;396(10258):1223–1249. <https://doi.org/10.1016/S0140-6736(20)30752-2>
32. []{#ref-32}Livingston G, Huntley J, Liu KY, et al. Dementia prevention, intervention, and care: 2024 report of the Lancet standing Commission. Lancet. 2024;404(10452):572–628. <https://doi.org/10.1016/S0140-6736(24)01296-0>
33. []{#ref-33}Power MC, Adar SD, Yanosky JD, Weuve J. Exposure to air pollution as a potential contributor to cognitive function, cognitive decline, brain imaging, and dementia: a systematic review of epidemiologic research. Neurotoxicology. 2016;56:235–253. <https://doi.org/10.1016/j.neuro.2016.06.004>
34. []{#ref-34}Peters R, Ee N, Peters J, et al. Air pollution and dementia: a systematic review. J Alzheimers Dis. 2019;70(s1):S145–S163. <https://doi.org/10.3233/JAD-180631>
35. []{#ref-35}Chen H, Kwong JC, Copes R, et al. Living near major roads and the incidence of dementia, Parkinson's disease, and multiple sclerosis: a population-based cohort study. Lancet. 2017;389(10070):718–726. <https://doi.org/10.1016/S0140-6736(16)32399-6>
36. []{#ref-36}Calderón-Garcidueñas L, Solt AC, Henríquez-Roldán C, et al. Long-term air pollution exposure is associated with neuroinflammation, an altered innate immune response, disruption of the blood-brain barrier, ultrafine particulate deposition, and accumulation of amyloid β-42 and α-synuclein in children and young adults. Toxicol Pathol. 2008;36(2):289–310. <https://doi.org/10.1177/0192623307313011>
37. []{#ref-37}Maher BA, Ahmed IAM, Karloukovski V, et al. Magnetite pollution nanoparticles in the human brain. PNAS. 2016;113(39):10797–10801. <https://doi.org/10.1073/pnas.1605941113>
38. []{#ref-38}Cacciottolo M, Wang X, Driscoll I, et al. Particulate air pollutants, APOE alleles and their contributions to cognitive impairment in older women and to amyloidogenesis in experimental models. Transl Psychiatry. 2017;7(1):e1022. <https://doi.org/10.1038/tp.2016.280>
39. []{#ref-39}Woodward NC, Pakbin P, Saffari A, et al. Traffic-related air pollution impact on mouse brain accelerates myelin and neuritic aging changes with specificity for CA1 neurons. Neurobiol Aging. 2017;53:48–58. <https://doi.org/10.1016/j.neurobiolaging.2017.01.007>
40. []{#ref-40}Rivas-Arancibia S, Guevara-Guzmán R, López-Vidal Y, et al. Oxidative stress caused by ozone exposure induces loss of brain repair in the hippocampus of adult rats. Toxicol Sci. 2010;113(1):187–197. <https://doi.org/10.1093/toxsci/kfp252>
41. []{#ref-41}Jayaraj RL, Rodriguez EA, Wang Y, Block ML. Outdoor ambient air pollution and neurodegenerative diseases: the neuroinflammation hypothesis. Curr Environ Health Rep. 2017;4(2):166–179. <https://doi.org/10.1007/s40572-017-0142-3>
42. []{#ref-42}Hahad O, Lelieveld J, Birklein F, et al. Ambient air pollution increases the risk of cerebrovascular and neuropsychiatric disorders through induction of inflammation and oxidative stress. Int J Mol Sci. 2020;21(12):4306. <https://doi.org/10.3390/ijms21124306>
43. []{#ref-43}Oppenheim HA, Lucero J, Guyot AC, et al. Exposure to vehicle emissions results in altered blood brain barrier permeability and expression of matrix metalloproteinases and tight junction proteins in mice. Part Fibre Toxicol. 2013;10:62. <https://doi.org/10.1186/1743-8977-10-62>

*Las referencias de las publicaciones de los datos coinciden con `papers/bibliography.bib` (9 entradas); las DOI metodológicas se comprobaron contra Crossref.*

# Apéndice B. Archivos fuente y SHA-256

| Archivo | SHA-256 (primeros 16) |
| :--- | :--- |
| `metadata/analysis_environment.json` | `b025341387a2520a…` |
| `metadata/datasets.json` | `1aa52db6940e1745…` |
| `metadata/download_receipts.csv` | `af8e5ef7c19f3540…` |
| `metadata/geo_candidates_2026-12_manifest.csv` | `ce9e5d75f5ea4207…` |
| `metadata/spatial_atlas/download_receipts.json` | `55707f5cdd0fbfe9…` |
| `papers/bibliography.bib` | `e538821db90ac73e…` |
| `reports/informe_resultados_2026-12/figures/3d_01_hipotalamo_Tll1_tractos.png` | `77178219c711d455…` |
| `reports/informe_resultados_2026-12/figures/3d_02_hipotalamo_Tll1_cerebro_completo.png` | `d32d816dd0e9e518…` |
| `reports/informe_resultados_2026-12/figures/3d_03_corteza_Fosb_tractos.png` | `7c5b2c3aa5b13a07…` |
| `reports/informe_resultados_2026-12/figures/3d_04_corteza_Fosb_conectividad_cerebro.png` | `bf8fb0f8166ac402…` |
| `reports/informe_resultados_2026-12/figures/3d_05_hipocampo_O3_M3E4_Epha6_fimbria.png` | `f550806c73df01c3…` |
| `reports/informe_resultados_2026-12/figures/3d_06_bulbo_10mgkg_Gfap_LOT.png` | `0a14f6503aad0272…` |
| `reports/informe_resultados_2026-12/figures/3d_07_red_ACA_up.png` | `8400beecfc45dc33…` |
| `reports/informe_resultados_2026-12/figures/3d_08_red_HIP_M3E4_down.png` | `697cefddcd4ae29d…` |
| `reports/informe_resultados_2026-12/figures/3d_09_bulbo_10mgkg_Gfap_cerebro.png` | `ccd9d6cbaa3e9bed…` |
| `reports/informe_resultados_2026-12/figures/captures_3d.json` | `7a3b630db88320a0…` |
| `results/advanced_omics/age_response_FDR_genes.tsv` | `85d479f29d601e16…` |
| `results/advanced_omics/figures/ozone_interaction_evidence_es.png` | `4affa832251b6808…` |
| `results/advanced_omics/summary.json` | `0e82fe3ca922b3a1…` |
| `results/bayesian_simulation/posterior_gene_by_celltype.tsv.gz` | `e7b8a47536f890e8…` |
| `results/bayesian_simulation/posterior_regional_by_gene.tsv.gz` | `aa5e858390ecf9d1…` |
| `results/bayesian_simulation/recovery_check.tsv` | `62ceda1294aab4cb…` |
| `results/bayesian_simulation/summary.json` | `530ae806b706d20f…` |
| `results/cortex/DE_PM_vs_PBS.tsv` | `83f4a885a8ff58b6…` |
| `results/cortex/figures/volcano.png` | `9d6b48c73a780136…` |
| `results/cortex/methods.json` | `f8ec32c548dee5cb…` |
| `results/cortex/summary.json` | `6a47f9951cafdf46…` |
| `results/defense_slides/figures/context_workflow_es.png` | `21806dd798bd668d…` |
| `results/defense_slides/figures/rep_cortex_reproduction_es.png` | `df8e9c938c020b6c…` |
| `results/enrichment/cortex/ORA_down_significant.tsv` | `5ffeae3ebe16b7a8…` |
| `results/enrichment/cortex/ORA_up_significant.tsv` | `bf585097a9997bed…` |
| `results/enrichment/cortex/figures/ORA_significant_terms.png` | `6579004f6a8dd1ad…` |
| `results/enrichment/methods.json` | `ee297bae65a7e68b…` |
| `results/enrichment/ozone_M3_E4/GSEA_significant.tsv` | `89b26f2fbeecbae0…` |
| `results/enrichment/summary_counts.tsv` | `0f1e5f0ec91d1c6c…` |
| `results/findings_slides/captures_3d_hidezero/3d_10_corteza_Fosb_bayes_media.png` | `6966da33439755e5…` |
| `results/findings_slides/captures_3d_hidezero/3d_11_corteza_Fosb_bayes_prob.png` | `62951dbd6a0f8a97…` |
| `results/findings_slides/captures_3d_hidezero/captures_3d.json` | `43f022873bdf010b…` |
| `results/hippocampus_prenatal_pm/htseq_assignment_qc.tsv` | `38cc48124ef11e2c…` |
| `results/hippocampus_prenatal_pm/summary.json` | `c22db1164c33ebf5…` |
| `results/hypothalamus/differential_expression.tsv` | `4c6809b0b2abe171…` |
| `results/hypothalamus/figures/volcano.png` | `cacec2f8c73e12c1…` |
| `results/hypothalamus/independent_deseq2_check/summary.json` | `15efb56d553c450e…` |
| `results/hypothalamus/leave_one_out_summary.tsv` | `bf81f9acaa948f58…` |
| `results/hypothalamus/methods.json` | `5a75ca6162770d4f…` |
| `results/hypothalamus/summary.json` | `b08e6f7acf761990…` |
| `results/mirna/DE_PM1_vs_Control.tsv` | `08a7bcebc3e34c55…` |
| `results/mirna/DE_PM5_vs_Control.tsv` | `2b7e62b138eb2eaf…` |
| `results/mirna/figures/volcano_PM1_vs_Control.png` | `bfd7cab70e04f2b0…` |
| `results/mirna/methods.json` | `cb2e00d096952518…` |
| `results/mirna/summary.json` | `ab0668eae99bd11a…` |
| `results/network_inference/donor_sensitivity.tsv` | `6367663d3ab81470…` |
| `results/network_inference/figures/network_heatmap_es.png` | `5b893158a62c2fcb…` |
| `results/network_inference/network_scores.tsv` | `7d087eff220b0e94…` |
| `results/network_inference/resumen.json` | `65933c76cce01ca7…` |
| `results/network_inference/streamline_experiments.tsv` | `47b5b939d03e4ec3…` |
| `results/olfactory_bulb/PM10_vs_Ctrl_batch2/DE.tsv` | `8dc6c6e97abd88a9…` |
| `results/olfactory_bulb/PM10_vs_Ctrl_batch2/R_DESeq2_check.json` | `f77cd0e258161394…` |
| `results/olfactory_bulb/PM10_vs_Ctrl_batch2/figures/volcano.png` | `58df9c5853dbb6a6…` |
| `results/olfactory_bulb/PM3_vs_Ctrl_batch1/DE.tsv` | `5054cbe19ad508a7…` |
| `results/olfactory_bulb/PM3_vs_Ctrl_batch1/R_DESeq2_check.json` | `8115d933981a518a…` |
| `results/olfactory_bulb/summary.json` | `955341656349b3f9…` |
| `results/ozone/R_session_info.txt` | `15e870a07ee9de16…` |
| `results/ozone/de_M17_E3_O3_vs_FA.csv` | `aa8702919f49c643…` |
| `results/ozone/de_M17_E4_O3_vs_FA.csv` | `59f3c30a82eed64b…` |
| `results/ozone/de_M3_E3_O3_vs_FA.csv` | `919e87d5d56502dc…` |
| `results/ozone/de_M3_E4_O3_vs_FA.csv` | `903b0afe26077349…` |
| `results/ozone/de_global_ozone_LRT.csv` | `c8b4ba69f88a7a76…` |
| `results/ozone/figures/volcano.png` | `3a2ed4a34459394d…` |
| `results/ozone/methods.json` | `9342736da89229ce…` |
| `results/ozone/quantification_qc.csv` | `1244a260e9306113…` |
| `results/ozone/summary.json` | `4c0892ce4327ab2d…` |
| `results/replication_mirna_ozone/summary.json` | `e868120240467c19…` |
| `results/replication_pm/summary.json` | `e7a3ec9fba5ef292…` |
| `results/spatial_bayes/summary.json` | `952c30daac2e0d9e…` |
| `results/spatial_cortex/summary.json` | `05bbb34320bbcf1f…` |
| `results/spatial_detection_bayes/summary.json` | `c6ee2a9098c84e03…` |
| `results/spatial_hippocampus/summary.json` | `5b2dbbaeebccedca…` |
| `results/spatial_olfactory/summary.json` | `2d7ccedd123af418…` |
| `results/spatial_reference/figures/Tll1_detection_by_substructure.png` | `037e8e81e5706344…` |
| `results/spatial_reference/summary.json` | `bffca597d99617bb…` |
| `results/spatial_tracts/summary.json` | `87e293e722b06a73…` |
| `results/spatial_viewer/summary.json` | `b44a3825becb2e5a…` |

La lista completa con hashes de 64 caracteres está en `fuentes_sha256.json`.
