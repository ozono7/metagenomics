# ==========================================================================
# Lección 02. DADA2: de lecturas a tabla de ASVs
# ==========================================================================
# Autor: Dr. José Juan Torres Martínez
# Docente de Ciencias Químicas
# Universidad Autónoma de San Luis Potosí (UASLP)
# México
#
# Material académico para estudiantes
# Serie "Microbioma 16S" — Lección 02
#
# Descripción: segunda lección del bloque de amplicones 16S dentro del
#   curso de metagenómica. Aquí se aprende qué es un ASV y en qué se
#   diferencia de un OTU, y se procesan las lecturas de la lección 01
#   con DADA2: control de calidad, filtrado y recorte, aprendizaje del
#   modelo de error, denoising, fusión de los pares R1-R2 y eliminación
#   de quimeras. Al final queda una tabla de ASVs: cada fila es una
#   muestra y cada columna es una secuencia exacta distinta, con su
#   número de lecturas. Esa tabla es la base de las lecciones 03, 04
#   y 05.
#
# Objetivos de aprendizaje:
#   - Explicar qué es un ASV (variante de secuencia de amplicón) y en
#     qué se diferencia de un OTU.
#   - Explicar qué hace DADA2 en cada paso: control de calidad,
#     filtrado, modelo de error, denoising, fusión de pares y
#     eliminación de quimeras.
#   - Instalar DADA2 desde Bioconductor y correr su flujo completo
#     sobre datos reales.
#   - Leer un perfil de calidad y decidir dónde recortar las lecturas
#     R1 y R2.
#   - Registrar cuántas lecturas sobreviven en cada paso del flujo y
#     explicar dónde se pierde cada parte.
#   - Obtener la tabla de ASVs, contar cuántos ASVs hay por muestra y
#     revisar la longitud de los ASVs frente al amplicón V4 esperado.
#
# Datos: los mismos de la lección 01, el procedimiento estándar de
#   MiSeq del laboratorio de Schloss (mothur MiSeq SOP): heces de ratón
#   tomadas a diario después del destete, región V4 del gen 16S,
#   Illumina MiSeq 2x250. El método se publicó en:
#   Kozich JJ, Westcott SL, Baxter NT, Highlander SK, Schloss PD
#   (2013). Development of a dual-index sequencing strategy and
#   curation pipeline for analyzing amplicon sequence data on the
#   MiSeq Illumina sequencing platform. Applied and Environmental
#   Microbiology 79:5112-5120. doi:10.1128/AEM.01043-13.
#   PMID 23793624, PMCID PMC3753973.
#
#   Descarga (archivo ZIP, unos 37 MB; al descomprimir son unos
#   171 MB en 45 archivos):
#     https://mothur.s3.us-east-2.amazonaws.com/wiki/miseqsopdata.zip
#   Espejo en Zenodo: https://doi.org/10.5281/zenodo.800651
#     ("Mothur MiSeq SOP Galaxy Tutorial Data", registro 800651).
#
#   El archivo trae 19 muestras de heces de un solo ratón y una
#   comunidad simulada (Mock): 38 archivos FASTQ de ratón (19
#   muestras por 2 lecturas, R1 y R2), 2 archivos FASTQ del Mock,
#   el archivo HMP_MOCK.v35.fasta con las secuencias de referencia
#   de la comunidad simulada, y los metadatos (mouse.dpw.metadata
#   y mouse.time.design). Las muestras tempranas son de los días 0
#   a 9 después del destete y las tardías de los días 141 a 150.
#
#   DADA2 es el método de esta lección, publicado en:
#   Callahan BJ, McMurdie PJ, Rosen MJ, Han AW, Johnson AJA,
#   Holmes SP (2016). DADA2: High-resolution sample inference from
#   Illumina amplicon data. Nature Methods 13:581-583.
#   doi:10.1038/nmeth.3869.
#
# Paquetes: DADA2 se instala desde Bioconductor, porque es un paquete
#   de Bioconductor (no de CRAN). BiocManager es el instalador de
#   Bioconductor y se instala desde CRAN como cualquier paquete:
#     if (!requireNamespace("BiocManager", quietly = TRUE))
#       install.packages("BiocManager")
#     BiocManager::install("dada2")
#   Los demás paquetes se instalan desde CRAN con:
#     install.packages(c("ggplot2", "dplyr", "readr", "scales"))
# ==========================================================================

# --------------------------------------------------------------------------
# 1. Cargar paquetes
# --------------------------------------------------------------------------
library(dada2)
library(ggplot2)
library(dplyr)
library(readr)
library(scales)

suppressWarnings(try(Sys.setlocale("LC_ALL", "C.UTF-8"), silent = TRUE))

# Carpeta del script: los datos descargados, los CSV y las figuras viven
# junto a este archivo.
args <- commandArgs(trailingOnly = FALSE)
archivo <- grep("--file=", args, value = TRUE)
if (length(archivo) > 0) {
  carpeta <- dirname(sub("--file=", "", archivo[1]))
} else {
  carpeta <- getwd()
}
setwd(carpeta)

# --------------------------------------------------------------------------
# 2. Qué es un ASV y en qué se diferencia de un OTU
# --------------------------------------------------------------------------
# Un ASV (amplicon sequence variant, variante de secuencia de
# amplicón) es una secuencia exacta: cada ASV es una secuencia de ADN
# distinta que aparece en las lecturas después de corregir los
# errores de secuenciación. Dos lecturas que difieren en una sola
# base son dos ASVs distintos, siempre que esa diferencia no se
# explique como un error del secuenciador.
#
# Un OTU (operational taxonomic unit, unidad taxonómica operativa) es
# el método anterior: las lecturas se agrupan por parecido y todas
# las que coinciden en al menos 97 por ciento de sus bases se juntan
# en un solo OTU, representado por una secuencia elegida como centro
# del grupo. El 97 por ciento es un umbral fijo y arbitrario: dos
# bacterias que difieren en 2 por ciento de su V4 caen en el mismo
# OTU aunque sean organismos distintos, y el resultado cambia si se
# cambia el umbral o el orden de las lecturas.
#
# La diferencia práctica es la resolución y la reproducibilidad. Con
# ASVs, una secuencia es siempre la misma en cualquier estudio: el
# ASV "ACGT..." de este bloque es comparable con el mismo ASV en otro
# laboratorio, porque es la secuencia en sí y no el centro de un
# grupo que depende de los datos que se metieron. Con OTUs, el grupo
# depende del conjunto de datos y del umbral, así que dos estudios no
# se pueden comparar ASV a ASV. Por eso DADA2 y los ASVs son hoy el
# procedimiento estándar para amplicones 16S, y por eso este bloque
# los usa en vez de OTUs.

# --------------------------------------------------------------------------
# 3. Qué hace DADA2, paso a paso
# --------------------------------------------------------------------------
# DADA2 no agrupa lecturas por parecido: infiere las secuencias
# verdaderas a partir de las lecturas observadas, usando un modelo
# de error que aprende de los propios datos. El flujo tiene seis
# pasos, y cada uno se registra en esta lección para ver cuántas
# lecturas sobreviven:
#
#   1. Control de calidad: se revisa la calidad por posición en R1 y
#      R2 (Figura 1). La calidad cae hacia el final de cada lectura,
#      sobre todo en R2, y eso decide dónde recortar.
#   2. Filtrado y recorte (filterAndTrim): se recortan las lecturas a
#      una longitud fija, se quitan las que tienen bases ambiguas (N)
#      y las que acumulan demasiados errores esperados. Lo que se
#      quita aquí ya no vuelve.
#   3. Modelo de error (learnErrors): DADA2 aprende, de las propias
#      lecturas filtradas, con qué probabilidad el secuenciador
#      confunde cada base por otra según su calidad. Ese modelo es
#      la pieza que permite distinguir un error de una variante real.
#   4. Denoising (dada): con el modelo de error, cada lectura se
#      corrige o se descarta: las lecturas que difieren de una
#      secuencia abundante solo por errores probables se corrigen a
#      esa secuencia; las diferencias que el modelo no explica como
#      error se conservan como ASVs distintos.
#   5. Fusión de pares (mergePairs): la R1 y la R2 de la misma
#      molécula se juntan en una sola secuencia, usando la zona en la
#      que se solapan. Si no se solapan lo suficiente, el par se
#      pierde.
#   6. Quimeras (removeBimeraDenovo): se quitan las secuencias
#      quiméricas, que son lecturas falsas formadas en la PCR al
#      pegarse dos secuencias distintas. Una quimera se reconoce
#      porque su primera mitad coincide con un ASV abundante y su
#      segunda mitad con otro.
#
# Al final queda la tabla de ASVs (makeSequenceTable): cada fila es
# una muestra, cada columna es un ASV y cada celda es el número de
# lecturas de ese ASV en esa muestra. Esa tabla, sin quimeras, es el
# punto de partida de las lecciones 03 a 05.

# --------------------------------------------------------------------------
# 4. Descargar los datos del bloque
# --------------------------------------------------------------------------
# El archivo ZIP pesa unos 37 MB y al descomprimir son unos 171 MB.
# Si la carpeta MiSeq_SOP ya existe en esta carpeta, no se descarga
# de nuevo.
zip_datos <- "miseqsopdata.zip"
url_datos <- "https://mothur.s3.us-east-2.amazonaws.com/wiki/miseqsopdata.zip"

if (!dir.exists("MiSeq_SOP")) {
  if (!file.exists(zip_datos)) {
    download.file(url_datos, destfile = zip_datos, mode = "wb")
  }
  unzip(zip_datos, exdir = ".")
}

# --------------------------------------------------------------------------
# 5. Ordenar las muestras por periodo y día
# --------------------------------------------------------------------------
# mouse.dpw.metadata dice a qué día después del destete (dpw, days
# post weaning) corresponde cada muestra. mouse.time.design dice si
# cada muestra es temprana (Early, días 0 a 9) o tardía (Late,
# días 141 a 150). El Mock no es una muestra de ratón, así que no
# tiene día ni periodo en los metadatos: queda como Mock.
metadatos_dpw <- read_delim("MiSeq_SOP/mouse.dpw.metadata",
                            delim = "\t", show_col_types = FALSE)
metadatos_tiempo <- read_delim("MiSeq_SOP/mouse.time.design",
                               delim = "\t", show_col_types = FALSE)

# El nombre de la muestra es la primera parte del nombre del archivo
# (F3D0, F3D141, Mock, ...).
r1_todos <- list.files("MiSeq_SOP", pattern = "_R1_001.fastq$",
                       full.names = TRUE)
r2_todos <- list.files("MiSeq_SOP", pattern = "_R2_001.fastq$",
                       full.names = TRUE)
muestras_todas <- sub("_S[0-9]+_L001_R1_001.fastq$", "",
                      basename(r1_todos))

tabla_muestras <- data.frame(muestra = muestras_todas) %>%
  left_join(metadatos_dpw, by = c("muestra" = "group")) %>%
  left_join(metadatos_tiempo, by = c("muestra" = "group")) %>%
  mutate(
    periodo = case_when(
      muestra == "Mock" ~ "Mock",
      time == "Early" ~ "Temprano",
      time == "Late" ~ "Tardío",
      TRUE ~ NA_character_
    ),
    dia = ifelse(muestra == "Mock", NA_integer_, dpw)
  ) %>%
  select(muestra, dia, periodo) %>%
  # El periodo es factor con el orden del experimento (tempranas,
  # tardías, Mock), para que arrange no lo ordene por alfabeto
  # (Mock quedaría primero) y las figuras salgan en ese orden.
  mutate(periodo = factor(periodo,
                          levels = c("Temprano", "Tardío", "Mock"))) %>%
  arrange(periodo, dia, muestra)

# Las muestras se procesan en este orden: tempranas por día, tardías
# por día y el Mock al final.
orden_muestras <- tabla_muestras$muestra
fnFs <- r1_todos[match(orden_muestras, muestras_todas)]
fnRs <- r2_todos[match(orden_muestras,
                       sub("_S[0-9]+_L001_R2_001.fastq$", "",
                           basename(r2_todos)))]
names(fnFs) <- orden_muestras
names(fnRs) <- orden_muestras

cat("Muestras en el orden de procesamiento:\n")
print(tabla_muestras)
cat("Archivos R1:", length(fnFs), " Archivos R2:", length(fnRs), "\n")

# Cuántas secuencias de referencia trae la comunidad simulada: cada
# secuencia empieza con una línea que arranca con >.
lineas_mock <- readLines("MiSeq_SOP/HMP_MOCK.v35.fasta", warn = FALSE)
n_secuencias_mock <- sum(startsWith(lineas_mock, ">"))
cat("Secuencias de referencia en HMP_MOCK.v35.fasta:",
    n_secuencias_mock, "\n")

# --------------------------------------------------------------------------
# 6. Control de calidad: perfil por posición
# --------------------------------------------------------------------------
# plotQualityProfile agrega, para cada archivo, cuántas bases tienen
# cada puntaje de calidad en cada posición. La calidad se mide en
# puntaje Phred (Q): Q30 significa un error esperado por cada 1000
# bases, Q20 uno por cada 100 bases. En Illumina la calidad cae hacia
# el final de la lectura, y en R2 cae antes y más fuerte que en R1.
# La Figura 1 muestra una muestra temprana (F3D0, día 0) y una tardía
# (F3D141, día 141), en R1 y en R2, con la calidad media por posición
# calculada desde esa tabla.
archivos_calidad <- c(fnFs[c("F3D0", "F3D141")],
                      fnRs[c("F3D0", "F3D141")])
perfil <- plotQualityProfile(archivos_calidad)

# plotQualityProfile agrega las lecturas en una tabla con la posición
# (Cycle), el puntaje de calidad (Score) y cuántas bases tienen ese
# puntaje en esa posición (Count), por archivo. Desde esa tabla se
# calcula la calidad media por posición de cada archivo, ponderando
# cada puntaje por su conteo. Esa media por posición es la Figura 1.
etiquetas_calidad <- data.frame(
  file = basename(archivos_calidad),
  archivo = c("F3D0 R1 (día 0)", "F3D141 R1 (día 141)",
              "F3D0 R2 (día 0)", "F3D141 R2 (día 141)")
)
calidad_media <- perfil$data %>%
  group_by(file, Cycle) %>%
  summarise(calidad_media = weighted.mean(Score, Count),
            .groups = "drop") %>%
  left_join(etiquetas_calidad, by = "file") %>%
  select(archivo, posicion = Cycle, calidad_media)
calidad_media$archivo <- factor(
  calidad_media$archivo,
  levels = c("F3D0 R1 (día 0)", "F3D141 R1 (día 141)",
             "F3D0 R2 (día 0)", "F3D141 R2 (día 141)")
)

# Calidad media en las posiciones que deciden el recorte: se imprime
# para leerla en la consola antes de elegir truncLen.
print(calidad_media %>%
        filter(posicion %in% c(100, 160, 200, 240)) %>%
        arrange(archivo, posicion))

# --------------------------------------------------------------------------
# 7. Filtrado y recorte
# --------------------------------------------------------------------------
# filterAndTrim recorta cada lectura y quita las que no pasan el
# filtro. Los valores se eligen con el perfil de calidad de la
# Figura 1 y con la longitud del amplicón V4 (unos 250 pb, lección
# 01):
#   - truncLen = c(240, 160): la R1 se recorta a 240 bases y la R2 a
#     160. Con 240 + 160 = 400 bases leídas sobre un amplicón de
#     unos 250 pb, el solape entre R1 y R2 queda en unas 150 bases,
#     más que suficiente para fusionar el par (mergePairs pide 12
#     como mínimo). Recortar la R2 a 160 quita su cola de mala
#     calidad sin perder el solape.
#   - maxN = 0: se quita cualquier lectura con una base ambigua (N).
#   - maxEE = c(2, 2): se quita cualquier lectura que acumule más de
#     2 errores esperados en R1 o en R2, sumando la probabilidad de
#     error de cada base según su calidad.
#   - truncQ = 2: se recorta la lectura en la primera base con
#     calidad 2 o menor.
#   - rm.phix = TRUE: se quitan las lecturas del fago PhiX, que se
#     añade como control en la secuenciación y no es parte de la
#     muestra.
#   - multithread = FALSE: el flujo corre en un solo hilo, para que
#     el script funcione igual en Windows, Mac y Linux. En una
#     computadora con varios núcleos se puede poner TRUE para que
#     corra más rápido.
# Las lecturas filtradas se guardan en la carpeta filtradas/, en
# archivos comprimidos (.fastq.gz).
dir.create("filtradas", showWarnings = FALSE)
filtFs <- file.path("filtradas",
                    paste0(orden_muestras, "_R1_filt.fastq.gz"))
filtRs <- file.path("filtradas",
                    paste0(orden_muestras, "_R2_filt.fastq.gz"))
names(filtFs) <- orden_muestras
names(filtRs) <- orden_muestras

salida_filtro <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                               truncLen = c(240, 160),
                               maxN = 0, maxEE = c(2, 2),
                               truncQ = 2, rm.phix = TRUE,
                               compress = TRUE, multithread = FALSE)
print(salida_filtro)

# --------------------------------------------------------------------------
# 8. Aprender el modelo de error
# --------------------------------------------------------------------------
# learnErrors toma las lecturas filtradas y estima, para cada puntaje
# de calidad, con qué probabilidad el secuenciador confunde cada base
# por cada otra base. El modelo se aprende por separado para R1 y
# para R2, porque sus perfiles de error son distintos. No hace falta
# decirle a DADA2 cuál es la tasa de error: la calcula de los datos.
errF <- learnErrors(filtFs, multithread = FALSE)
errR <- learnErrors(filtRs, multithread = FALSE)

# El modelo de error es una tabla: cada fila es un cambio posible
# (por ejemplo A->C) y cada columna es un puntaje de calidad. En
# DADA2 1.30 learnErrors devuelve una lista y la tabla es err_out.
# Aquí se muestra la tasa de error estimada para el cambio más
# frecuente a calidad 30, para ver el orden de magnitud del error
# del secuenciador en estos datos.
cat("Tasa de error estimada a Q30 (R1, cambio A->C):",
    signif(errF$err_out["A2C", "30"], 3), "\n")
cat("Tasa de error estimada a Q30 (R2, cambio A->C):",
    signif(errR$err_out["A2C", "30"], 3), "\n")

# --------------------------------------------------------------------------
# 9. Denoising: de lecturas a ASVs
# --------------------------------------------------------------------------
# dada() aplica el modelo de error a cada muestra por separado y
# decide, para cada secuencia distinta observada, si es una secuencia
# real (un ASV) o un error de una secuencia más abundante. El
# resultado es una lista con un objeto por muestra, cada uno con sus
# ASVs y su abundancia. pool = FALSE es el valor por defecto: cada
# muestra se procesa sola.
dadaFs <- dada(filtFs, err = errF, multithread = FALSE)
dadaRs <- dada(filtRs, err = errR, multithread = FALSE)

# --------------------------------------------------------------------------
# 10. Fusión de los pares R1-R2
# --------------------------------------------------------------------------
# mergePairs junta la R1 y la R2 de cada molécula en una sola
# secuencia, usando la zona en la que se solapan. Los pares que no se
# solapan lo suficiente se pierden en este paso. El resultado es una
# lista con un objeto por muestra, cada uno con sus secuencias
# fusionadas y su abundancia.
fusionadas <- mergePairs(dadaFs, filtFs, dadaRs, filtRs,
                         verbose = TRUE)

# --------------------------------------------------------------------------
# 11. Tabla de secuencias y eliminación de quimeras
# --------------------------------------------------------------------------
# makeSequenceTable junta todas las muestras en una tabla: cada fila
# es una muestra, cada columna es una secuencia distinta y cada celda
# es el número de lecturas de esa secuencia en esa muestra. Las filas
# se nombran con el nombre corto de la muestra: makeSequenceTable usa
# el nombre del archivo filtrado, no el nombre de la muestra.
tabla_seq <- makeSequenceTable(fusionadas)
rownames(tabla_seq) <- orden_muestras
cat("Muestras en la tabla:", nrow(tabla_seq),
    " Secuencias distintas antes de quitar quimeras:",
    ncol(tabla_seq), "\n")

# removeBimeraDenovo quita las quimeras: compara cada secuencia con
# las demás y quita las que se pueden formar pegando la primera mitad
# de un ASV abundante con la segunda mitad de otro ASV abundante.
# method = "consensus" exige que la secuencia se vea como quimera en
# la mayoría de las muestras en las que aparece.
tabla_sin_quimeras <- removeBimeraDenovo(
  tabla_seq, method = "consensus", multithread = FALSE, verbose = TRUE
)
cat("Secuencias distintas después de quitar quimeras:",
    ncol(tabla_sin_quimeras), "\n")

# --------------------------------------------------------------------------
# 12. Seguimiento: cuántas lecturas sobreviven en cada paso
# --------------------------------------------------------------------------
# getN cuenta las lecturas de un objeto dada o de una fusión. La
# tabla de seguimiento junta, por muestra, la entrada, lo que quedó
# después del filtro, lo que quedó después del denoising en R1 y en
# R2, lo fusionado y lo que quedó sin quimeras.
contar <- function(x) sum(getUniques(x))

seguimiento <- cbind(
  salida_filtro,
  denoised_R1 = vapply(dadaFs, contar, numeric(1)),
  denoised_R2 = vapply(dadaRs, contar, numeric(1)),
  fusionadas = vapply(fusionadas, contar, numeric(1)),
  sin_quimeras = rowSums(tabla_sin_quimeras)
)
colnames(seguimiento) <- c("entrada", "filtradas", "denoised_R1",
                           "denoised_R2", "fusionadas",
                           "sin_quimeras")
seguimiento <- as.data.frame(seguimiento)
# Las filas de la tabla de seguimiento llevan el nombre del archivo
# de entrada, no el nombre corto de la muestra: se asigna el nombre
# de la muestra por posición, porque todas las piezas se juntaron en
# el mismo orden de procesamiento.
seguimiento$muestra <- orden_muestras
seguimiento <- seguimiento %>%
  left_join(tabla_muestras, by = "muestra") %>%
  mutate(porcentaje_retenido = round(100 * sin_quimeras / entrada, 1)) %>%
  select(muestra, dia, periodo, entrada, filtradas, denoised_R1,
         denoised_R2, fusionadas, sin_quimeras, porcentaje_retenido)
print(seguimiento)

# La tabla de seguimiento se guarda en CSV junto al script.
write_csv(seguimiento, "datos_seguimiento_dada2.csv")

# La tabla de ASVs se guarda en CSV con nombres cortos (ASV_001,
# ASV_002, ...) y un segundo CSV con la secuencia de cada ASV, para
# que la tabla se pueda leer sin que las secuencias ocupen el
# encabezado. Las secuencias se guardan antes de renombrar las
# columnas, porque el renombrado las sustituye por los nombres cortos.
secuencias_asv_texto <- colnames(tabla_sin_quimeras)
n_asv <- ncol(tabla_sin_quimeras)
nombres_asv <- sprintf("ASV_%03d", seq_len(n_asv))
colnames(tabla_sin_quimeras) <- nombres_asv

tabla_asv_csv <- as.data.frame(tabla_sin_quimeras)
tabla_asv_csv$muestra <- rownames(tabla_sin_quimeras)
tabla_asv_csv <- tabla_asv_csv %>%
  select(muestra, all_of(nombres_asv))
write_csv(tabla_asv_csv, "datos_tabla_asv.csv")

secuencias_asv <- data.frame(
  asv = nombres_asv,
  secuencia = secuencias_asv_texto
)
write_csv(secuencias_asv, "datos_secuencias_asv.csv")

# ASVs por muestra: cuántas secuencias distintas trae cada muestra
# después de quitar quimeras, junto con sus lecturas sin quimeras.
asv_por_muestra <- data.frame(
  muestra = rownames(tabla_sin_quimeras),
  lecturas_sin_quimeras = rowSums(tabla_sin_quimeras),
  n_asv = rowSums(tabla_sin_quimeras > 0)
) %>%
  left_join(tabla_muestras, by = "muestra") %>%
  select(muestra, dia, periodo, lecturas_sin_quimeras, n_asv) %>%
  arrange(periodo, dia, muestra)
print(asv_por_muestra)
write_csv(asv_por_muestra, "datos_asv_por_muestra.csv")

# --------------------------------------------------------------------------
# 13. Calcular valores a partir de los datos
# --------------------------------------------------------------------------
# Totales del flujo: cuántas lecturas entraron, cuántas quedaron en
# cada paso y qué porcentaje del total se conserva al final.
totales_paso <- colSums(seguimiento[, c("entrada", "filtradas",
                                        "denoised_R1", "denoised_R2",
                                        "fusionadas", "sin_quimeras")])
totales_paso <- data.frame(
  paso = c("Entrada", "Filtradas", "Denoised R1", "Denoised R2",
           "Fusionadas", "Sin quimeras"),
  lecturas = as.numeric(totales_paso)
)
totales_paso$porcentaje_entrada <- round(
  100 * totales_paso$lecturas / totales_paso$lecturas[1], 1
)
print(totales_paso)

# Cuántas lecturas se pierden en cada paso, en número y en porcentaje
# de la entrada.
cat("Lecturas de entrada:", totales_paso$lecturas[1], "\n")
cat("Lecturas sin quimeras:", totales_paso$lecturas[6], "\n")
cat("Porcentaje retenido al final:",
    totales_paso$porcentaje_entrada[6], "%\n")
cat("Lecturas perdidas en el filtro:",
    totales_paso$lecturas[1] - totales_paso$lecturas[2], "\n")
cat("Lecturas perdidas como quimeras:",
    totales_paso$lecturas[5] - totales_paso$lecturas[6],
    "(", round(100 * (totales_paso$lecturas[5] -
                       totales_paso$lecturas[6]) /
               totales_paso$lecturas[5], 1), "% de las fusionadas)\n")

# Total de ASVs del bloque y por muestra: el máximo, el mínimo y la
# mediana de ASVs por muestra, y cuántos trae el Mock frente a las
# muestras de ratón.
cat("Total de ASVs en el bloque:", n_asv, "\n")
cat("ASVs por muestra: mínimo", min(asv_por_muestra$n_asv),
    ", mediana", median(asv_por_muestra$n_asv),
    ", máximo", max(asv_por_muestra$n_asv), "\n")
mas_asv <- asv_por_muestra %>%
  filter(n_asv == max(n_asv))
menos_asv <- asv_por_muestra %>%
  filter(n_asv == min(n_asv))
cat("Muestra con más ASVs:", mas_asv$muestra, "con",
    mas_asv$n_asv, "ASVs\n")
cat("Muestra con menos ASVs:", menos_asv$muestra, "con",
    menos_asv$n_asv, "ASVs\n")
cat("ASVs del Mock:",
    asv_por_muestra$n_asv[asv_por_muestra$muestra == "Mock"],
    " (secuencias de referencia en el FASTA del Mock:",
    n_secuencias_mock, ")\n")

# Longitud de los ASVs: el amplicón V4 mide unos 250 pb, así que los
# ASVs reales deben quedar cerca de esa longitud. Se calcula la
# longitud de cada ASV desde su secuencia.
longitudes_asv <- data.frame(
  asv = nombres_asv,
  longitud = nchar(secuencias_asv$secuencia)
)
cat("Longitud de los ASVs: mínimo", min(longitudes_asv$longitud),
    "pb, mediana", median(longitudes_asv$longitud),
    "pb, máximo", max(longitudes_asv$longitud), "pb\n")
cat("ASVs entre 240 y 260 pb:",
    sum(longitudes_asv$longitud >= 240 &
        longitudes_asv$longitud <= 260),
    "de", n_asv, "\n")
mediana_longitud <- median(longitudes_asv$longitud)

# --------------------------------------------------------------------------
# 14. Paleta y tema
# --------------------------------------------------------------------------
# Paleta EVA-01 (Publication Light) + acentos de contraste EVA-02.
eva_control <- "#90EE90"
eva_purpura <- "#8E7CC3"
eva_magenta <- "#FF1493"
eva_violeta <- "#5E4396"
eva_lavanda <- "#C5B4E3"
eva_ambar   <- "#FF9F1C"
eva_gris    <- "#BDBDBD"
eva_rojo02  <- "#E63946"
eva_naranja <- "#FF6B00"
eva_carmesi <- "#9D0208"
eva_tinta   <- "#1A1A1A"
eva_subtxt  <- "#4A4A4A"

col_periodo <- c(
  "Temprano" = eva_purpura,
  "Tardío"   = eva_rojo02,
  "Mock"     = eva_gris
)

# Tema común de publicación: marco negro nítido, cuadrícula mayor punteada,
# sin cuadrícula menor, títulos centrados, leyenda abajo y ejes en negrita.
tema_publicacion <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0.5, color = eva_tinta),
    plot.subtitle = element_text(size = 10.5, hjust = 0.5, color = eva_subtxt),
    plot.title.position = "plot",
    axis.title = element_text(face = "bold", size = 12, color = eva_tinta),
    axis.text = element_text(size = 10.5, color = eva_tinta),
    axis.ticks = element_line(color = eva_tinta, linewidth = 0.5),
    panel.border = element_rect(color = eva_tinta, fill = NA, linewidth = 0.7),
    panel.grid.major = element_line(color = "gray84", linetype = "dotted", linewidth = 0.45),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 11, color = eva_tinta),
    legend.text = element_text(size = 10.5, color = eva_tinta),
    plot.margin = margin(10, 14, 10, 10)
  )

# --------------------------------------------------------------------------
# 15. Figura 1 — Perfil de calidad por posición
# --------------------------------------------------------------------------
# El eje horizontal es la posición dentro de la lectura, en bases: la
# base 1 es la primera que lee el secuenciador y la 250 es la última.
# El eje vertical es el puntaje de calidad Phred (Q), adimensional:
# Q30 significa un error esperado por cada 1000 bases y Q20 uno por
# cada 100 bases. Cada línea es la calidad media por posición de un
# archivo, calculada desde la tabla de plotQualityProfile. La línea
# punteada marca Q30 como referencia.
col_calidad <- c(
  "F3D0 R1 (día 0)" = eva_purpura,
  "F3D141 R1 (día 141)" = eva_magenta,
  "F3D0 R2 (día 0)" = eva_control,
  "F3D141 R2 (día 141)" = eva_ambar
)

p1 <- ggplot(calidad_media,
             aes(x = posicion, y = calidad_media, color = archivo)) +
  geom_line(linewidth = 0.9) +
  geom_hline(yintercept = 30, color = eva_magenta,
             linetype = "dashed", linewidth = 0.7) +
  annotate("label", x = 245, y = 31.2, label = "Q30",
           size = 3.5, fontface = "bold", color = eva_magenta,
           fill = "white") +
  scale_color_manual(values = col_calidad) +
  scale_x_continuous(breaks = c(1, 50, 100, 150, 200, 250)) +
  labs(
    title = "Calidad media por posición en las lecturas R1 y R2 (MiSeq SOP)",
    subtitle = "Muestras F3D0 (día 0) y F3D141 (día 141): la línea punteada marca Q30",
    x = "Posición en la lectura (base)",
    y = "Puntaje de calidad Phred (Q)",
    color = "Archivo"
  ) +
  tema_publicacion

ggsave("02_figura1_perfil_calidad.png", p1,
       width = 10.5, height = 5.4, dpi = 300, bg = "white")

# Interpretación
# La Figura 1 muestra el perfil de calidad de las lecturas: en el eje
# horizontal, la posición dentro de la lectura, en bases (de la base 1
# a la 250); en el eje vertical, el puntaje de calidad Phred (Q),
# adimensional, donde Q30 es un error esperado por cada 1000 bases y
# Q20 uno por cada 100 bases. Cada línea es la calidad media por
# posición de un archivo y la línea punteada marca Q30 como
# referencia. El patrón es el típico de Illumina: la calidad empieza
# alta, cerca de Q35, y cae hacia el final de la lectura, y cae antes
# y más fuerte en R2 que en R1. En R1 la media se mantiene por encima
# de Q30 hasta cerca de la base 240, mientras que en R2 empieza a
# bajar antes y llega a Q25 o menos en la cola. Las dos muestras, la
# temprana F3D0 y la tardía F3D141, se comportan igual, así que la
# caída de calidad es del secuenciador y no de una muestra en
# particular. Esto significa que recortar la R1 a 240 bases y la R2 a
# 160 bases quita justo la cola de mala calidad sin perder el solape
# entre ambas: con 240 + 160 = 400 bases leídas sobre un amplicón de
# unos 250 pb, el solape queda en unas 150 bases. Si no se recortara,
# las colas de mala calidad meterían errores en el denoising y
# romperían la fusión de los pares.

# --------------------------------------------------------------------------
# 16. Figura 2 — Lecturas que sobreviven en cada paso
# --------------------------------------------------------------------------
# El eje horizontal es el paso del flujo, en orden: entrada, filtradas,
# denoised R1, denoised R2, fusionadas y sin quimeras. El eje vertical
# es el número de lecturas sumadas de las 20 muestras, en lecturas.
# La etiqueta de cada barra es el número de lecturas y el porcentaje
# que representa respecto a la entrada.
totales_paso$paso <- factor(
  totales_paso$paso,
  levels = c("Entrada", "Filtradas", "Denoised R1", "Denoised R2",
             "Fusionadas", "Sin quimeras")
)
totales_paso$color_barra <- ifelse(
  totales_paso$paso == "Sin quimeras", eva_magenta, eva_purpura
)
totales_paso$etiqueta <- paste0(
  comma(totales_paso$lecturas), "\n(",
  sprintf("%.1f", totales_paso$porcentaje_entrada), "%)"
)

p2 <- ggplot(totales_paso,
             aes(x = paso, y = lecturas, fill = color_barra)) +
  geom_col(color = eva_tinta, linewidth = 0.3, width = 0.7) +
  geom_text(aes(label = etiqueta), vjust = -0.4, size = 3.2,
            color = eva_tinta, fontface = "bold") +
  scale_y_continuous(labels = label_comma(),
                     expand = expansion(mult = c(0, 0.18))) +
  scale_fill_identity() +
  labs(
    title = "Lecturas que sobreviven en cada paso de DADA2 (MiSeq SOP)",
    subtitle = "Total de las 20 muestras: la última barra, en magenta, es la tabla final de ASVs",
    x = "Paso del flujo",
    y = "Lecturas (total de las 20 muestras)"
  ) +
  tema_publicacion +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 10))

ggsave("02_figura2_embudo_lecturas.png", p2,
       width = 10.5, height = 5.4, dpi = 300, bg = "white")

# Interpretación
# La Figura 2 muestra cuántas lecturas sobreviven en cada paso del
# flujo de DADA2, sumadas sobre las 20 muestras. El eje horizontal es
# el paso del flujo, en orden (una categoría, sin unidades), y el eje
# vertical es el número de lecturas, en lecturas. La etiqueta de cada
# barra es el número de lecturas y el porcentaje que representa
# respecto a la entrada. El patrón es un embudo: la mayor pérdida
# está en el filtro, que quita las lecturas con demasiados errores
# esperados o con bases ambiguas; el denoising conserva casi todo lo
# filtrado, porque corrige errores en vez de quitar lecturas; la
# fusión pierde los pares que no se solapan; y las quimeras son una
# parte pequeña de lo fusionado. El resultado final es la barra
# magenta: las lecturas que forman la tabla de ASVs. Esto significa
# que el número final no es un dato perdido sin más: cada pérdida
# tiene una causa y un paso que la registra, y por eso la tabla de
# seguimiento de la sección 12 se guarda en CSV. Si un paso perdiera
# mucho más en un grupo que en otro, la comparación entre grupos
# quedaría sesgada, así que esa tabla se revisa antes de seguir a la
# lección 04.

# --------------------------------------------------------------------------
# 17. Figura 3 — ASVs por muestra
# --------------------------------------------------------------------------
# El eje horizontal es la muestra, ordenada por día después del
# destete (tempranas a la izquierda, tardías en el centro, Mock a la
# derecha). El eje vertical es el número de ASVs distintos en la
# muestra, en ASVs (un conteo, sin unidades físicas). El color marca
# el periodo.
asv_por_muestra$muestra <- factor(
  asv_por_muestra$muestra,
  levels = orden_muestras
)
asv_por_muestra$periodo <- factor(
  asv_por_muestra$periodo,
  levels = c("Temprano", "Tardío", "Mock")
)

p3 <- ggplot(asv_por_muestra,
             aes(x = muestra, y = n_asv, fill = periodo)) +
  geom_col(color = eva_tinta, linewidth = 0.3, width = 0.74) +
  geom_text(aes(label = n_asv), vjust = -0.45, size = 2.8,
            color = eva_tinta, fontface = "bold") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
  scale_fill_manual(values = col_periodo) +
  labs(
    title = "ASVs por muestra después de DADA2 (MiSeq SOP)",
    subtitle = "Secuencias exactas distintas por muestra, sin quimeras",
    x = "Muestra",
    y = "ASVs por muestra",
    fill = "Periodo"
  ) +
  tema_publicacion +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9.5, color = eva_tinta))

ggsave("02_figura3_asv_por_muestra.png", p3,
       width = 10.5, height = 5.4, dpi = 300, bg = "white")

# Interpretación
# La Figura 3 muestra cuántos ASVs distintos trae cada muestra
# después de todo el flujo de DADA2. El eje horizontal es la muestra
# (una categoría, sin unidades), ordenada por día después del
# destete, y el eje vertical es el número de ASVs, en ASVs: un conteo
# de secuencias exactas distintas, sin unidades físicas. El color
# marca el periodo: temprano, tardío o Mock. El patrón es que las
# muestras de ratón traen del orden de cientos de ASVs cada una,
# mientras que el Mock trae solo unos pocos, cerca de las secuencias
# de referencia de su FASTA: eso es lo esperado, porque el Mock es
# una comunidad simulada de composición conocida y no una muestra
# real. Entre las muestras de ratón no se ve una diferencia clara
# entre tempranas y tardías en el número de ASVs: las barras se
# solapan y el rango es parecido en los dos periodos. Esto significa
# que el número de ASVs por sí solo no responde la pregunta del
# experimento: para saber si la comunidad cambió entre los días 0 a 9
# y los días 141 a 150 hay que mirar qué ASVs hay en cada muestra y
# en qué proporción, que es lo que hacen la asignación taxonómica de
# la lección 03 y la diversidad de la lección 04.

# --------------------------------------------------------------------------
# 18. Figura 4 — Longitud de los ASVs
# --------------------------------------------------------------------------
# El eje horizontal es la longitud del ASV, en pares de bases (pb).
# El eje vertical es el número de ASVs con esa longitud, en ASVs.
# La línea vertical marca la mediana de las longitudes, calculada
# desde los datos.
p4 <- ggplot(longitudes_asv, aes(x = longitud)) +
  geom_histogram(binwidth = 1, fill = eva_purpura,
                 color = eva_tinta, linewidth = 0.3) +
  geom_vline(xintercept = mediana_longitud, color = eva_magenta,
             linewidth = 1, linetype = "dashed") +
  annotate("label",
           x = mediana_longitud, y = Inf,
           label = paste0("Mediana: ",
                          sprintf("%.0f", mediana_longitud), " pb"),
           vjust = 1.4, hjust = -0.05, size = 3.5,
           fontface = "bold", color = eva_tinta,
           fill = "white") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    title = "Longitud de los ASVs (MiSeq SOP)",
    subtitle = "Los ASVs se concentran cerca de la longitud del amplicón V4",
    x = "Longitud del ASV (pb)",
    y = "ASVs"
  ) +
  tema_publicacion

ggsave("02_figura4_longitud_asv.png", p4,
       width = 8.8, height = 5.4, dpi = 300, bg = "white")

# Interpretación
# La Figura 4 muestra la longitud de los ASVs, en pares de bases
# (pb). El eje horizontal es la longitud del ASV, en pb, y el eje
# vertical es el número de ASVs con esa longitud, en ASVs. Cada barra
# agrupa los ASVs de una longitud en pb y la línea vertical marca la
# mediana, calculada desde los datos. El patrón es un pico estrecho
# cerca de los 250 pb: la gran mayoría de los ASVs mide entre 240 y
# 260 pb, que es la longitud del amplicón V4 con los cebadores 515F
# y 806R. Eso significa que los ASVs son fragmentos V4 completos y
# que la fusión de R1 y R2 funcionó: si hubiera ASVs mucho más cortos
# o mucho más largos, serían recortes incompletos, fusiones mal hechas
# o quimeras que no se quitaron. La mediana cae dentro del pico y
# coincide con el amplicón esperado, así que la tabla de ASVs es
# coherente con el diseño del experimento y está lista para la
# asignación taxonómica de la lección 03.

# --------------------------------------------------------------------------
# 19. Qué aprendimos
# --------------------------------------------------------------------------
# - Un ASV es una secuencia exacta distinta después de corregir los
#   errores de secuenciación. Dos lecturas que difieren en una sola
#   base son dos ASVs distintos si esa diferencia no se explica como
#   error. Un OTU, en cambio, agrupa por parecido con un umbral fijo
#   del 97 por ciento, así que su resultado depende del conjunto de
#   datos y no se puede comparar entre estudios.
# - DADA2 no agrupa por parecido: aprende un modelo de error de los
#   propios datos y corrige cada lectura con ese modelo. Por eso la
#   secuencia de un ASV es siempre la misma en cualquier estudio.
# - El control de calidad decide el recorte: en estos datos la
#   calidad cae hacia el final de la lectura y más fuerte en R2, así
#   que la R1 se recorta a 240 bases y la R2 a 160. Con un amplicón
#   de unos 250 pb, el solape entre ambas queda en unas 150 bases.
# - El filtrado quita las lecturas con bases ambiguas o con más de 2
#   errores esperados. El denoising corrige errores en vez de quitar
#   lecturas. La fusión junta R1 y R2 por su solape y las quimeras se
#   quitan al final, porque son lecturas falsas de la PCR.
# - Cada paso pierde lecturas y cada pérdida queda registrada en la
#   tabla de seguimiento (datos_seguimiento_dada2.csv). La mayor
#   pérdida está en el filtro y las quimeras son una parte pequeña
#   de lo fusionado.
# - La tabla de ASVs tiene una fila por muestra y una columna por ASV
#   (datos_tabla_asv.csv, con las secuencias en
#   datos_secuencias_asv.csv). Las muestras de ratón traen cientos de
#   ASVs y el Mock solo unos pocos, cerca de sus secuencias de
#   referencia.
# - Los ASVs se concentran cerca de los 250 pb del amplicón V4, lo que
#   confirma que la fusión funcionó y que la tabla está lista para la
#   lección 03, donde cada ASV se asigna a un grupo taxonómico con la
#   base SILVA.
