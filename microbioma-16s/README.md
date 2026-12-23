# Autor: Dr. José Juan Torres Martínez
# Docente de Ciencias Químicas
# Universidad Autónoma de San Luis Potosí (UASLP)
# México
#
# Material académico para estudiantes
# Serie "Microbioma 16S" — Bloque de amplicones 16S

# Microbioma 16S

Bloque nuevo de amplicones 16S dentro del curso de metagenómica: qué es
el gen 16S y sus regiones variables, cómo pasar de lecturas a ASVs con
DADA2, cómo asignar taxonomía, cómo medir diversidad alfa y beta y cómo
visualizar y comparar comunidades. Todo desde cero, en R y en español,
para estudiantes que ya manejan lo básico de R (o lo aprenden en
paralelo con Introducción a R y Aprende R).

## Datos del bloque

Los datos son los del procedimiento estándar de MiSeq del laboratorio
de Schloss (mothur MiSeq SOP): heces de ratón tomadas a diario después
del destete, región V4 del gen 16S, Illumina MiSeq 2x250. El método se
publicó en Kozich y colaboradores (2013, Applied and Environmental
Microbiology 79:5112-5120, doi:10.1128/AEM.01043-13).

Descarga (archivo ZIP, unos 37 MB; al descomprimir son unos 171 MB):
  https://mothur.s3.us-east-2.amazonaws.com/wiki/miseqsopdata.zip
Espejo en Zenodo: https://doi.org/10.5281/zenodo.800651

El archivo trae 19 muestras de heces de un solo ratón (9 tempranas,
días 0 a 9 después del destete, y 10 tardías, días 141 a 150) y una
comunidad simulada (Mock). Cada lección descarga los datos sola si no
están en la carpeta: no hace falta descargarlos a mano.

## Lecciones

1. **01 — Qué es el microbioma y el gen 16S** (`01-que-es-el-microbioma-y-el-gen-16s.R`).
   Qué es un amplicón, regiones variables V3-V4, qué mide un estudio
   16S y qué no mide, y los datos públicos del bloque. Se cuentan las
   lecturas de cada muestra desde cero.
2. **02 — DADA2: de lecturas a tabla de ASVs** (`02-dada2-de-lecturas-a-tabla-de-asvs.R`).
   Control de calidad, filtrado, denoising, fusión de pares y quitar
   quimeras; qué es un ASV y en qué se diferencia de un OTU. Se
   procesan las 20 muestras del bloque y queda la tabla de ASVs
   (`datos_tabla_asv.csv`, con las secuencias en
   `datos_secuencias_asv.csv`), el seguimiento por paso
   (`datos_seguimiento_dada2.csv`) y los ASVs por muestra
   (`datos_asv_por_muestra.csv`).
3. **03 — Asignación taxonómica** (`03-asignacion-taxonomica-silva.R`).
   Asignar cada ASV con la base de referencia SILVA 138.2
   (assignTaxonomy hasta género y addSpecies para la especie) y leer
   en qué nivel se queda cada asignación: de los 232 ASVs, 210 llegan
   a familia (90.5%), 127 a género (54.7%) y 16 a especie (6.9%).
   Quedan la tabla taxonómica (`datos_taxonomia_asv.csv`), la
   asignación por nivel (`datos_asignacion_por_nivel.csv`), la
   composición por filo (`datos_composicion_filo.csv`), los géneros
   más abundantes (`datos_generos_top.csv`) y la composición por
   familia y periodo (`datos_composicion_familia_periodo.csv`). La
   referencia SILVA se descarga sola al correr el script (140 MB y
   69.9 MB, en la carpeta `referencia_silva/`).
4. **04 — Diversidad alfa y beta** (en preparación). Riqueza, Shannon,
   Simpson; Bray-Curtis y UniFrac; ordenación con PCoA.
5. **05 — Visualización y abundancia diferencial** (en preparación).
   Gráficos de composición, qué taxones cambian entre grupos y cómo
   probarlo sin forzar el resultado.

## Cómo correr una lección

Cada lección es un script `.R` con su nombre y su número. Junto al
script van el CSV con los datos de ejemplo de esa lección y las figuras
PNG que genera. El script se corre completo en RStudio (botón Source)
o desde la terminal con:

```bash
Rscript 01-que-es-el-microbioma-y-el-gen-16s.R
```

Al correrlo, el script imprime en la consola las tablas y los valores
calculados, y guarda las figuras en archivos PNG a 300 dpi en la misma
carpeta. Cada figura lleva su sección de Interpretación dentro del
script: qué muestra, qué es cada eje con sus unidades, qué patrón se ve
y qué significa.

## Requisitos

- R (versión 4.3 o posterior) y RStudio, o la terminal con Rscript.
- Paquetes de R: ggplot2, dplyr, readr, scales, tidyr. Se instalan con:
  `install.packages(c("ggplot2", "dplyr", "readr", "scales", "tidyr"))`
- DADA2 (lecciones 02 y 03) se instala desde Bioconductor:
  `BiocManager::install("dada2")`

El bloque es completo y funcional en una computadora normal, sin
supercomputadora: los datos son públicos y pequeños.
