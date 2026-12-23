# ==========================================================================
# Lección 03. Asignación taxonómica con SILVA
# ==========================================================================
# Autor: Dr. José Juan Torres Martínez
# Docente de Ciencias Químicas
# Universidad Autónoma de San Luis Potosí (UASLP)
# México
#
# Material académico para estudiantes
# Serie "Microbioma 16S" — Lección 03
#
# Descripción: tercera lección del bloque de amplicones 16S dentro del
#   curso de metagenómica. Aquí se aprende qué es la asignación
#   taxonómica y cómo se hace con DADA2 y la base de referencia SILVA:
#   cada ASV de la tabla de la lección 02 se compara con las
#   secuencias de referencia de SILVA y recibe un nombre en cada
#   nivel taxonómico (reino, filo, clase, orden, familia, género y,
#   cuando se puede, especie). Al final se lee en qué nivel se queda
#   cada asignación, se describe la composición de las muestras por
#   filo, género y familia, y se explica qué hacer cuando un ASV no
#   llega a especie.
#
# Objetivos de aprendizaje:
#   - Explicar qué es la asignación taxonómica y qué hace el
#     clasificador bayesiano de DADA2 (assignTaxonomy).
#   - Explicar qué es la base de referencia SILVA, qué versión se usa
#     (138.2) y cómo se descarga en formato DADA2.
#   - Asignar cada ASV de la lección 02 hasta género con
#     assignTaxonomy y añadir la especie con addSpecies cuando la
#     secuencia coincide exactamente con una sola especie.
#   - Leer en qué nivel taxonómico se queda cada asignación y explicar
#     por qué la mayoría de los ASVs no llega a especie.
#   - Describir la composición de las muestras por filo, género y
#     familia a partir de la tabla de ASVs con taxonomía.
#   - Explicar qué hacer cuando un ASV no llega a especie o a género,
#     sin forzar un nombre que los datos no sostienen.
#
# Datos: los mismos de las lecciones 01 y 02, el procedimiento
#   estándar de MiSeq del laboratorio de Schloss (mothur MiSeq SOP):
#   heces de ratón tomadas a diario después del destete, región V4
#   del gen 16S, Illumina MiSeq 2x250. El método se publicó en:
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
#   Esta lección parte de la tabla de ASVs de la lección 02
#   (datos_tabla_asv.csv, con las secuencias en
#   datos_secuencias_asv.csv), así que hay que correr la lección 02
#   antes que esta. Los metadatos de las muestras (día y periodo)
#   salen de datos_seguimiento_dada2.csv, también de la lección 02.
#
#   La base de referencia es SILVA versión 138.2, en los archivos
#   con formato DADA2 que publica el equipo de DADA2 en Zenodo
#   (registro 14169026, doi:10.5281/zenodo.14169026):
#     silva_nr99_v138.2_toGenus_trainset.fa.gz (140 MB)
#       Archivo de entrenamiento para assignTaxonomy: secuencias
#       de referencia con su taxonomía hasta género.
#     silva_v138.2_assignSpecies.fa.gz (69.9 MB)
#       Archivo de especies para addSpecies: secuencias de
#       referencia con su nombre de especie.
#   Los dos archivos se descargan solos al correr el script, si no
#   están en la carpeta referencia_silva/, y se comprueba su suma
#   MD5. La base SILVA se publicó en:
#   Quast C, Pruesse E, Yilmaz P, Gerken J, Schweer T, Yarza P,
#   Peplies J, Gloeckner FO (2013). The SILVA ribosomal RNA gene
#   database project: improved data processing and web-based tools.
#   Nucleic Acids Research 41:D590-D596.
#   doi:10.1093/nar/gks1219.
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
#     install.packages(c("ggplot2", "dplyr", "readr", "scales",
#                        "tidyr"))
# ==========================================================================

# --------------------------------------------------------------------------
# 1. Cargar paquetes
# --------------------------------------------------------------------------
library(dada2)
library(ggplot2)
library(dplyr)
library(readr)
library(scales)
library(tidyr)

suppressWarnings(try(Sys.setlocale("LC_ALL", "C.UTF-8"), silent = TRUE))

# Carpeta del script: los datos, la referencia SILVA, los CSV y las
# figuras viven junto a este archivo.
args <- commandArgs(trailingOnly = FALSE)
archivo <- grep("--file=", args, value = TRUE)
if (length(archivo) > 0) {
  carpeta <- dirname(sub("--file=", "", archivo[1]))
} else {
  carpeta <- getwd()
}
setwd(carpeta)

# --------------------------------------------------------------------------
# 2. Qué es la asignación taxonómica
# --------------------------------------------------------------------------
# La tabla de ASVs de la lección 02 dice qué secuencias hay en cada
# muestra y en qué cantidad, pero no dice a qué organismo pertenece
# cada secuencia. La asignación taxonómica es el paso que pone
# nombre a cada ASV: compara su secuencia con una base de referencia
# de secuencias con taxonomía conocida y le asigna un reino, un filo,
# una clase, un orden, una familia, un género y, cuando se puede,
# una especie.
#
# assignTaxonomy usa el clasificador bayesiano ingenuo del RDP
# (Wang y colaboradores, 2007), implementado en DADA2. El método no
# busca el parecido más alto como BLAST: rompe cada secuencia en
# fragmentos cortos de 8 bases (8-meros), compara el perfil de
# 8-meros del ASV con el de cada grupo de la referencia y calcula la
# probabilidad de que el ASV pertenezca a cada grupo. Después repite
# ese cálculo 100 veces con remuestreo (bootstrap): un nivel se
# asigna solo si gana en al menos 50 de esas 100 repeticiones. Ese
# umbral es minBoot = 50, el valor por defecto. Si el ASV no llega
# al 50 por ciento en un nivel, la asignación se detiene en el nivel
# anterior: por eso un ASV puede quedar en familia sin género, o en
# género sin especie. Ese resultado no es un error: es el clasificador
# diciendo que los datos no alcanzan para bajar un nivel más.
# Con tryRC = TRUE (valor por defecto) el clasificador prueba también
# la secuencia complementaria reversa, por si el ASV viene en la
# orientación contraria.
#
# La referencia que usa esta lección es SILVA versión 138.2, la base
# de datos de genes de ARNr más usada para 16S. El archivo de
# entrenamiento es la versión nr99: las secuencias de referencia
# agrupadas al 99 por ciento de identidad, para no repetir la misma
# secuencia miles de veces. La versión 138.2 con formato DADA2 está
# optimizada para bacterias y arqueas; no sirve para clasificar
# eucariotas. Cada secuencia de la referencia lleva su taxonomía en
# siete niveles, así que assignTaxonomy asigna hasta género. Para la
# especie se usa después addSpecies, que es otro método: busca
# coincidencias exactas (100 por ciento de identidad) entre el ASV y
# las secuencias con nombre de especie de la referencia. Si el ASV
# coincide exactamente con una sola especie, se le pone ese nombre;
# si coincide con varias especies distintas, no se le pone ninguna,
# porque el fragmento V4 no distingue entre ellas.
#
# La asignación taxonómica solo puede ser tan buena como la
# referencia: si un grupo no está en SILVA, o está mal anotado, el
# ASV queda sin asignar o se asigna mal. Por eso la taxonomía que
# sale de aquí se lee como una hipótesis de trabajo y se revisa
# contra lo que se sabe del ambiente (en este bloque, intestino de
# ratón), y por eso las lecciones siguientes usan también la
# secuencia del ASV y no solo su nombre.

# --------------------------------------------------------------------------
# 3. Cargar la tabla de ASVs y las secuencias de la lección 02
# --------------------------------------------------------------------------
# Esta lección no reprocesa las lecturas: parte de la tabla de ASVs
# que dejó la lección 02. Si los CSV de la lección 02 no están en
# esta carpeta, el script se detiene y dice que hay que correr la
# lección 02 primero.
archivos_necesarios <- c("datos_tabla_asv.csv",
                         "datos_secuencias_asv.csv",
                         "datos_seguimiento_dada2.csv")
faltantes <- archivos_necesarios[!file.exists(archivos_necesarios)]
if (length(faltantes) > 0) {
  stop("Faltan los archivos de la lección 02: ",
       paste(faltantes, collapse = ", "),
       ". Corre primero 02-dada2-de-lecturas-a-tabla-de-asvs.R.")
}

tabla_asv <- read_csv("datos_tabla_asv.csv", show_col_types = FALSE)
secuencias_asv <- read_csv("datos_secuencias_asv.csv",
                           show_col_types = FALSE)
seguimiento <- read_csv("datos_seguimiento_dada2.csv",
                        show_col_types = FALSE)

nombres_asv <- secuencias_asv$asv
n_asv <- length(nombres_asv)
muestras <- tabla_asv$muestra
n_muestras <- length(muestras)

# La tabla de ASVs como matriz: cada fila es una muestra, cada
# columna es un ASV y cada celda es el número de lecturas.
matriz_asv <- as.matrix(tabla_asv[, nombres_asv])
rownames(matriz_asv) <- muestras

# Lecturas totales de cada ASV (suma sobre las 20 muestras) y
# lecturas totales del bloque, que se usan para pesar cada
# asignación: un ASV con muchas lecturas pesa más que uno raro.
lecturas_por_asv <- colSums(matriz_asv)
lecturas_totales <- sum(lecturas_por_asv)
cat("ASVs en la tabla:", n_asv, "\n")
cat("Muestras en la tabla:", n_muestras, "\n")
cat("Lecturas totales sin quimeras:", lecturas_totales, "\n")

# Metadatos de las muestras: día después del destete y periodo
# (Temprano, Tardío o Mock), en el orden de la lección 02.
metadatos <- seguimiento %>%
  select(muestra, dia, periodo) %>%
  mutate(periodo = factor(periodo,
                          levels = c("Temprano", "Tardío", "Mock")))
orden_muestras <- metadatos$muestra
muestras_raton <- metadatos$muestra[metadatos$periodo != "Mock"]
n_muestras_raton <- length(muestras_raton)
cat("Muestras de ratón:", n_muestras_raton,
    " (Mock aparte:", sum(metadatos$periodo == "Mock"), ")\n")

# Las secuencias de los ASVs en un vector con nombre, que es lo que
# pide assignTaxonomy.
secuencias <- secuencias_asv$secuencia
names(secuencias) <- nombres_asv

# --------------------------------------------------------------------------
# 4. Descargar la referencia SILVA 138.2
# --------------------------------------------------------------------------
# Los dos archivos de referencia viven en la carpeta
# referencia_silva/. Si ya están y su suma MD5 coincide con la
# publicada en Zenodo, no se descargan de nuevo. Si no están, se
# descargan de Zenodo (registro 14169026) y se comprueba la suma
# MD5 después de descargar: si no coincide, el archivo está
# incompleto o corrupto y el script se detiene.
# Estos archivos no se suben al repositorio: pesan 140 MB y 69.9 MB
# y GitHub no acepta archivos de más de 100 MB. Cada estudiante los
# descarga al correr el script por primera vez.
dir.create("referencia_silva", showWarnings = FALSE)

ref_genero <- "referencia_silva/silva_nr99_v138.2_toGenus_trainset.fa.gz"
url_genero <- paste0("https://zenodo.org/records/14169026/files/",
                     "silva_nr99_v138.2_toGenus_trainset.fa.gz")
md5_genero <- "1764e2a36b4500ccb1c7d5261948a414"

ref_especie <- "referencia_silva/silva_v138.2_assignSpecies.fa.gz"
url_especie <- paste0("https://zenodo.org/records/14169026/files/",
                      "silva_v138.2_assignSpecies.fa.gz")
md5_especie <- "62fd939bd1aa9832d2089847f9f0b87d"

descargar_referencia <- function(archivo, url, md5_esperado) {
  if (file.exists(archivo) &&
      tools::md5sum(archivo) == md5_esperado) {
    cat("Referencia lista:", archivo, "\n")
    return(invisible(TRUE))
  }
  cat("Descargando:", url, "\n")
  download.file(url, destfile = archivo, mode = "wb")
  if (tools::md5sum(archivo) != md5_esperado) {
    stop("La suma MD5 de ", archivo,
         " no coincide con la publicada en Zenodo. ",
         "Borra el archivo y vuelve a correr el script.")
  }
  cat("Descargada y verificada (MD5):", archivo, "\n")
  invisible(TRUE)
}

descargar_referencia(ref_genero, url_genero, md5_genero)
descargar_referencia(ref_especie, url_especie, md5_especie)

# --------------------------------------------------------------------------
# 5. Asignar taxonomía hasta género con assignTaxonomy
# --------------------------------------------------------------------------
# assignTaxonomy compara cada ASV con la referencia SILVA 138.2 y
# devuelve una tabla con una fila por ASV y una columna por nivel
# (Kingdom, Phylum, Class, Order, Family, Genus). Donde el
# clasificador no llega al 50 por ciento de bootstrap (minBoot = 50),
# la celda queda en NA: eso significa "sin asignar en este nivel".
# multithread = FALSE: la asignación corre en un solo hilo. Es más
# lenta (unos 12 minutos para los 232 ASVs), pero con set.seed(42)
# el resultado es el mismo en cada corrida: el remuestreo del
# bootstrap usa números aleatorios y con varios hilos el orden de
# ese remuestreo cambia entre corridas, así que el conteo exacto
# de ASVs con género puede variar en uno o dos. En una computadora
# con varios núcleos se puede poner TRUE para que corra más rápido,
# con esa variación pequeña como consecuencia.
set.seed(42)
tiempo_asignacion <- system.time(
  tax <- assignTaxonomy(secuencias, ref_genero,
                        multithread = FALSE, verbose = TRUE)
)
cat("Tiempo de assignTaxonomy (segundos):",
    round(tiempo_asignacion["elapsed"], 1), "\n")

# --------------------------------------------------------------------------
# 6. Añadir la especie con addSpecies
# --------------------------------------------------------------------------
# addSpecies busca cada ASV en el archivo de especies de SILVA y le
# pone el nombre de especie solo si coincide exactamente (100 por
# ciento de identidad) con una sola especie. Si el ASV coincide con
# varias especies, la celda queda en NA: el fragmento V4 de unos
# 250 pb no distingue entre esas especies. Eso es lo normal en 16S
# y no un fallo del análisis.
tax <- addSpecies(tax, ref_especie, verbose = TRUE)

# La tabla taxonómica con los nombres de los niveles en español.
# Las celdas sin asignar quedan en NA. assignTaxonomy devuelve las
# secuencias como nombres de fila, en el mismo orden de entrada, así
# que el nombre corto del ASV se asigna por posición y no por el
# nombre de fila.
taxonomia <- as.data.frame(tax, stringsAsFactors = FALSE)
colnames(taxonomia) <- c("Reino", "Filo", "Clase", "Orden",
                         "Familia", "Genero", "Especie")
taxonomia$asv <- nombres_asv
# Sin nombres de fila: las secuencias que devuelve assignTaxonomy
# como nombres de fila no se imprimen en la consola.
rownames(taxonomia) <- NULL
taxonomia <- taxonomia %>%
  select(asv, Reino, Filo, Clase, Orden, Familia, Genero, Especie)
print(head(taxonomia, 10))

# La tabla taxonómica se guarda en CSV junto al script: es el
# insumo de las lecciones 04 y 05, junto con la tabla de ASVs.
write_csv(taxonomia, "datos_taxonomia_asv.csv")

# --------------------------------------------------------------------------
# 7. En qué nivel se queda cada asignación
# --------------------------------------------------------------------------
# Para cada nivel se cuentan dos cosas: cuántos ASVs llegan a ese
# nivel y qué parte de las lecturas representan esos ASVs. Las dos
# miradas importan: puede haber muchos ASVs sin género que juntos
# sumen pocas lecturas, o pocos ASVs sin filo que sumen muchas.
niveles <- c("Reino", "Filo", "Clase", "Orden",
             "Familia", "Genero", "Especie")

asignacion_por_nivel <- data.frame(nivel = niveles) %>%
  rowwise() %>%
  mutate(
    asv_asignados = sum(!is.na(taxonomia[[nivel]])),
    lecturas_asignadas = sum(lecturas_por_asv[!is.na(taxonomia[[nivel]])])
  ) %>%
  ungroup() %>%
  mutate(
    pct_asv = round(100 * asv_asignados / n_asv, 1),
    pct_lecturas = round(100 * lecturas_asignadas / lecturas_totales, 1)
  )
print(asignacion_por_nivel)

# La tabla de asignación por nivel se guarda en CSV.
write_csv(asignacion_por_nivel, "datos_asignacion_por_nivel.csv")

# Cuántos ASVs no llegan a género y cuántos no llegan ni a filo:
# son los casos que se explican en la sección 13.
sin_genero <- taxonomia$asv[is.na(taxonomia$Genero)]
sin_filo <- taxonomia$asv[is.na(taxonomia$Filo)]
cat("ASVs sin género:", length(sin_genero), "de", n_asv, "\n")
cat("ASVs sin filo:", length(sin_filo), "de", n_asv, "\n")
cat("ASVs con especie:", sum(!is.na(taxonomia$Especie)),
    "de", n_asv, "\n")
cat("Lecturas en ASVs con especie:",
    sum(lecturas_por_asv[!is.na(taxonomia$Especie)]),
    "de", lecturas_totales, "\n")

# Revisión con el Mock: la comunidad simulada tiene composición
# conocida, así que sus ASVs deben asignarse a los géneros de las
# bacterias del Mock. Si un ASV del Mock quedara sin género, sería
# una señal de que algo falla en la asignación.
taxonomia_mock <- taxonomia %>%
  mutate(lecturas_mock = matriz_asv["Mock", asv]) %>%
  filter(lecturas_mock > 0) %>%
  arrange(desc(lecturas_mock)) %>%
  select(asv, lecturas_mock, Filo, Familia, Genero, Especie)
cat("ASVs del Mock con su taxonomía:\n")
print(taxonomia_mock)

# --------------------------------------------------------------------------
# 8. Composición por filo en cada muestra
# --------------------------------------------------------------------------
# Con la taxonomía puesta, cada lectura ya tiene un filo: se pasa la
# tabla de ASVs a formato largo, se junta con la taxonomía y se suma
# por muestra y por filo. La abundancia relativa es el porcentaje de
# lecturas de la muestra que pertenecen a ese filo, calculada desde
# los conteos de cada muestra.
composicion_filo <- tabla_asv %>%
  pivot_longer(cols = all_of(nombres_asv),
               names_to = "asv", values_to = "lecturas") %>%
  left_join(select(taxonomia, asv, Filo), by = "asv") %>%
  mutate(Filo = ifelse(is.na(Filo), "Sin asignar", Filo)) %>%
  group_by(muestra, Filo) %>%
  summarise(lecturas = sum(lecturas), .groups = "drop") %>%
  group_by(muestra) %>%
  mutate(abundancia_relativa = 100 * lecturas / sum(lecturas)) %>%
  ungroup() %>%
  left_join(metadatos, by = "muestra")

# Los filos que en promedio (sobre las 19 muestras de ratón) no
# llegan al 1 por ciento de abundancia relativa se agrupan como
# "Otros", para que la figura no tenga una leyenda de veinte
# entradas. "Sin asignar" se mantiene aparte: es información, no
# un resto. El promedio se calcula con complete(): las muestras en
# las que un filo no aparece aportan un cero, no se saltan. Sin
# ese cero, el promedio se calcularía solo sobre las muestras
# donde el filo aparece y quedaría inflado.
filos_medios <- composicion_filo %>%
  filter(periodo != "Mock") %>%
  select(muestra, Filo, abundancia_relativa) %>%
  complete(muestra, Filo, fill = list(abundancia_relativa = 0)) %>%
  group_by(Filo) %>%
  summarise(abundancia_media = mean(abundancia_relativa),
            .groups = "drop") %>%
  arrange(desc(abundancia_media))
filos_principales <- filos_medios$Filo[filos_medios$abundancia_media >= 1]
cat("Filos con abundancia media >= 1% en ratón:\n")
print(filos_medios)

composicion_filo <- composicion_filo %>%
  mutate(filo_fig = case_when(
    Filo %in% filos_principales ~ Filo,
    Filo == "Sin asignar" ~ "Sin asignar",
    TRUE ~ "Otros"
  )) %>%
  group_by(muestra, dia, periodo, filo_fig) %>%
  summarise(lecturas = sum(lecturas),
            abundancia_relativa = sum(abundancia_relativa),
            .groups = "drop")

# La composición por filo se guarda en CSV.
write_csv(composicion_filo %>%
            select(muestra, dia, periodo, filo = filo_fig,
                   lecturas, abundancia_relativa),
          "datos_composicion_filo.csv")

# Orden de los filos en la figura: por abundancia media en ratón,
# de mayor a menor, con "Otros" y "Sin asignar" al final.
orden_filos <- unique(c(filos_principales, "Otros", "Sin asignar"))
orden_filos <- orden_filos[orden_filos %in%
                             unique(composicion_filo$filo_fig)]
composicion_filo$filo_fig <- factor(composicion_filo$filo_fig,
                                    levels = orden_filos)
composicion_filo$muestra <- factor(composicion_filo$muestra,
                                   levels = orden_muestras)

# --------------------------------------------------------------------------
# 9. Géneros más abundantes y familias por periodo
# --------------------------------------------------------------------------
# Abundancia relativa por muestra y por género (solo muestras de
# ratón): se promedia después entre las 19 muestras. Los 10 géneros
# con mayor abundancia media son la Figura 3. Los ASVs sin género no
# entran en este promedio: se cuentan aparte en la sección 15.
# El promedio se calcula con complete(): las muestras en las que un
# género no aparece aportan un cero, no se saltan. Sin ese cero, el
# promedio se calcularía solo sobre las muestras donde el género
# aparece y quedaría inflado.
# Cuántos ASVs trae cada género, contados desde la tabla
# taxonómica (la tabla larga ya no trae la columna de ASV después
# de sumar por muestra).
n_asv_genero <- taxonomia %>%
  filter(!is.na(Genero)) %>%
  count(Genero, name = "n_asv")

generos_muestra <- tabla_asv %>%
  filter(muestra %in% muestras_raton) %>%
  pivot_longer(cols = all_of(nombres_asv),
               names_to = "asv", values_to = "lecturas") %>%
  left_join(select(taxonomia, asv, Genero, Filo), by = "asv") %>%
  filter(!is.na(Genero)) %>%
  group_by(muestra, Genero, Filo) %>%
  summarise(lecturas = sum(lecturas), .groups = "drop") %>%
  group_by(muestra) %>%
  mutate(abundancia_relativa = 100 * lecturas / sum(lecturas)) %>%
  ungroup()

generos_top <- generos_muestra %>%
  select(muestra, Genero, abundancia_relativa) %>%
  complete(muestra, Genero, fill = list(abundancia_relativa = 0)) %>%
  left_join(distinct(select(taxonomia, Genero, Filo)),
            by = "Genero") %>%
  group_by(Genero, Filo) %>%
  summarise(
    abundancia_media = mean(abundancia_relativa),
    .groups = "drop"
  ) %>%
  left_join(n_asv_genero, by = "Genero") %>%
  arrange(desc(abundancia_media)) %>%
  slice_head(n = 10)

# La tabla de géneros principales se guarda en CSV.
write_csv(generos_top %>%
            select(genero = Genero, filo = Filo,
                   abundancia_relativa_media = abundancia_media,
                   n_asv),
          "datos_generos_top.csv")
print(generos_top)

# Abundancia relativa media por familia y por periodo (solo ratón):
# las familias con media mayor o igual a 1 por ciento se dibujan y
# el resto se agrupa como "Otras". "Sin asignar" se mantiene aparte.
familias_periodo <- tabla_asv %>%
  filter(muestra %in% muestras_raton) %>%
  pivot_longer(cols = all_of(nombres_asv),
               names_to = "asv", values_to = "lecturas") %>%
  left_join(select(taxonomia, asv, Familia), by = "asv") %>%
  mutate(Familia = ifelse(is.na(Familia), "Sin asignar", Familia)) %>%
  group_by(muestra, Familia) %>%
  summarise(lecturas = sum(lecturas), .groups = "drop") %>%
  group_by(muestra) %>%
  mutate(abundancia_relativa = 100 * lecturas / sum(lecturas)) %>%
  ungroup() %>%
  left_join(select(metadatos, muestra, periodo), by = "muestra")

familias_medias <- familias_periodo %>%
  # Las muestras en las que una familia no aparece aportan un cero,
  # no se saltan: sin ese cero, el promedio se calcularía solo sobre
  # las muestras donde la familia aparece y quedaría inflado, y la
  # suma de las medias por periodo no llegaría al 100 por ciento.
  select(muestra, Familia, abundancia_relativa) %>%
  complete(muestra, Familia, fill = list(abundancia_relativa = 0)) %>%
  left_join(select(metadatos, muestra, periodo), by = "muestra") %>%
  group_by(Familia) %>%
  summarise(abundancia_media = mean(abundancia_relativa),
            .groups = "drop") %>%
  arrange(desc(abundancia_media))
familias_principales <- familias_medias$Familia[
  familias_medias$abundancia_media >= 1]
cat("Familias con abundancia media >= 1% en ratón:\n")
print(familias_medias)

composicion_familia_periodo <- familias_periodo %>%
  # Ceros donde la familia no aparece en la muestra (ver el
  # comentario de familias_medias): la media por periodo se calcula
  # sobre todas las muestras del periodo.
  select(muestra, Familia, abundancia_relativa) %>%
  complete(muestra, Familia, fill = list(abundancia_relativa = 0)) %>%
  left_join(select(metadatos, muestra, periodo), by = "muestra") %>%
  mutate(familia_fig = case_when(
    Familia %in% familias_principales ~ Familia,
    Familia == "Sin asignar" ~ "Sin asignar",
    TRUE ~ "Otras"
  )) %>%
  # Primero se suma por muestra: las familias agrupadas en "Otras"
  # se juntan dentro de cada muestra. Si se promediara directamente
  # sobre las filas sin agrupar, la media de "Otras" se dividiría
  # entre el número de familias que agrupa y quedaría muy por debajo
  # de su valor real, y las barras no llegarían al 100 por ciento.
  group_by(muestra, periodo, familia_fig) %>%
  summarise(abundancia_relativa = sum(abundancia_relativa),
            .groups = "drop") %>%
  group_by(periodo, familia_fig) %>%
  summarise(abundancia_media = mean(abundancia_relativa),
            .groups = "drop") %>%
  mutate(periodo = factor(periodo, levels = c("Temprano", "Tardío")))

# La composición por familia y periodo se guarda en CSV.
write_csv(composicion_familia_periodo %>%
            select(periodo, familia = familia_fig,
                   abundancia_relativa_media = abundancia_media),
          "datos_composicion_familia_periodo.csv")

orden_familias <- unique(c(familias_principales, "Otras", "Sin asignar"))
orden_familias <- orden_familias[orden_familias %in%
                                   unique(composicion_familia_periodo$familia_fig)]
composicion_familia_periodo$familia_fig <-
  factor(composicion_familia_periodo$familia_fig,
         levels = orden_familias)

# --------------------------------------------------------------------------
# 10. Paleta y tema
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

# Paleta jerárquica para filos y familias: se asigna por orden de
# abundancia, del más abundante al menos abundante; "Otros",
# "Otras" y "Sin asignar" van siempre en gris.
paleta_jerarquia <- c(eva_purpura, eva_magenta, eva_control,
                      eva_ambar, eva_violeta, eva_lavanda,
                      eva_rojo02, eva_naranja, eva_carmesi)

color_por_categoria <- function(categorias) {
  principales <- setdiff(categorias,
                         c("Otros", "Otras", "Sin asignar"))
  resto <- intersect(categorias, c("Otros", "Otras", "Sin asignar"))
  colores <- paleta_jerarquia[seq_along(principales)]
  names(colores) <- principales
  colores_resto <- rep(eva_gris, length(resto))
  names(colores_resto) <- resto
  c(colores, colores_resto)
}

col_filos <- color_por_categoria(levels(composicion_filo$filo_fig))
# Colores por filo para la Figura 3: el mismo color por filo que en
# la Figura 2, según la abundancia media en ratón. Se construye
# desde todos los filos (filos_medios ya viene ordenado de mayor a
# menor abundancia media), para que un filo no cambie de color
# entre figuras.
col_filos_todos <- color_por_categoria(
  unique(c(filos_medios$Filo, "Otros", "Sin asignar")))
col_filos_generos <- col_filos_todos[unique(generos_top$Filo)]
col_familias <- color_por_categoria(
  levels(composicion_familia_periodo$familia_fig))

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
# 11. Figura 1 — ASVs asignados en cada nivel taxonómico
# --------------------------------------------------------------------------
# El eje horizontal es el nivel taxonómico, en orden de mayor a
# menor (reino a especie). El eje vertical es el porcentaje
# asignado en ese nivel, en por ciento: una barra es el porcentaje
# de ASVs que conserva nombre en ese nivel y la otra es el
# porcentaje de lecturas que representan esos ASVs.
asignacion_largo <- asignacion_por_nivel %>%
  select(nivel, pct_asv, pct_lecturas) %>%
  pivot_longer(cols = c(pct_asv, pct_lecturas),
               names_to = "medida", values_to = "porcentaje") %>%
  mutate(
    medida = recode(medida, pct_asv = "ASVs",
                    pct_lecturas = "Lecturas"),
    medida = factor(medida, levels = c("ASVs", "Lecturas")),
    nivel = factor(nivel, levels = niveles)
  )

col_medida <- c("ASVs" = eva_purpura, "Lecturas" = eva_magenta)

p1 <- ggplot(asignacion_largo,
             aes(x = nivel, y = porcentaje, fill = medida)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.75,
           color = eva_tinta, linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.1f%%", porcentaje)),
            position = position_dodge(width = 0.85),
            vjust = -0.45, size = 3.2, color = eva_tinta,
            fontface = "bold") +
  scale_y_continuous(limits = c(0, 108),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = col_medida) +
  labs(
    title = "Asignación taxonómica por nivel (SILVA 138.2)",
    subtitle = paste0(n_asv, " ASVs y ",
                      comma(lecturas_totales),
                      " lecturas: cuánto conserva nombre en cada nivel"),
    x = "Nivel taxonómico",
    y = "Asignado (%)",
    fill = "Medida"
  ) +
  tema_publicacion

ggsave("03_figura1_asignacion_por_nivel.png", p1,
       width = 10.5, height = 5.4, dpi = 300, bg = "white")

# Interpretación
# La Figura 1 muestra cuántos ASVs conservan nombre en cada nivel
# taxonómico. El eje horizontal es el nivel, en orden de mayor a
# menor (reino a especie, una categoría, sin unidades), y el eje
# vertical es el porcentaje asignado, en por ciento. La barra
# púrpura es el porcentaje de los 232 ASVs que conserva nombre en
# ese nivel y la barra magenta es el porcentaje de las 124,249
# lecturas que representan esos ASVs. El patrón es una caída en dos
# escalones: reino, filo, clase y orden llegan al 100 por ciento en
# las dos medidas, es decir, los 232 ASVs tienen nombre hasta orden.
# En familia quedan 210 ASVs (90.5 por ciento) que suman 122,002
# lecturas (98.2 por ciento). En género quedan 127 ASVs (54.7 por
# ciento) que suman 42,157 lecturas (33.9 por ciento). Y en especie
# quedan 16 ASVs (6.9 por ciento) que suman 3,480 lecturas (2.8 por
# ciento). Dos cosas merecen atención. Primero, la diferencia entre
# las dos barras en género: los ASVs con género son más de la mitad
# de los ASVs, pero solo un tercio de las lecturas, porque los ASVs
# más abundantes del bloque no tienen género (ver la sección 15).
# Contar ASVs y contar lecturas dan dos fotos distintas y hay que
# mirar las dos. Segundo, la caída fuerte está entre familia y
# género y entre género y especie: el clasificador llega bien hasta
# familia con el V4, pero a partir de ahí el fragmento de unos 250
# pb ya no distingue. Eso significa que en este bloque el análisis
# se hace a nivel de familia y de género, y que la especie solo se
# nombra en los 16 ASVs donde addSpecies encontró una coincidencia
# exacta con una sola especie (de 17 coincidencias exactas, una se
# descartó porque su género no coincidía con el de assignTaxonomy).

# --------------------------------------------------------------------------
# 12. Figura 2 — Composición por filo en cada muestra
# --------------------------------------------------------------------------
# El eje horizontal es la muestra, ordenada por día después del
# destete (tempranas a la izquierda, tardías en el centro, Mock a
# la derecha). El eje vertical es la abundancia relativa, en por
# ciento de las lecturas de la muestra. Cada barra es una muestra y
# cada color es un filo; los filos con menos de 1 por ciento de
# abundancia media se agrupan en "Otros".
p2 <- ggplot(composicion_filo,
             aes(x = muestra, y = abundancia_relativa,
                 fill = filo_fig)) +
  geom_col(color = eva_tinta, linewidth = 0.25, width = 0.78) +
  # Sin límite superior fijo en 100: la suma apilada llega a 100 y
  # el redondeo de punto flotante puede dejarla una pizca por
  # encima; con el límite en 100, ggplot quitaría ese segmento.
  scale_y_continuous(expand = expansion(mult = c(0, 0.03))) +
  scale_fill_manual(values = col_filos) +
  labs(
    title = "Composición por filo en cada muestra (SILVA 138.2)",
    subtitle = "Abundancia relativa por muestra; filos con menos de 1% de media agrupados en Otros",
    x = "Muestra",
    y = "Abundancia relativa (%)",
    fill = "Filo"
  ) +
  tema_publicacion +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9.5,
                                   color = eva_tinta)) +
  guides(fill = guide_legend(nrow = 2,
                             label.theme = element_text(face = "italic",
                                                        size = 10)))

ggsave("03_figura2_composicion_filo.png", p2,
       width = 10.5, height = 5.4, dpi = 300, bg = "white")

# Interpretación
# La Figura 2 muestra la composición por filo de cada muestra. El
# eje horizontal es la muestra, ordenada por día después del destete
# (tempranas a la izquierda, tardías en el centro, Mock a la
# derecha). El eje vertical es la abundancia relativa, en por ciento
# de las lecturas de la muestra. Cada barra es una muestra y cada
# color es un filo; los filos con menos de 1 por ciento de
# abundancia media se agrupan en "Otros". El patrón es que el
# intestino de este ratón tiene dos filos dominantes: Bacteroidota,
# con 66.5 por ciento de abundancia media, y Bacillota, con 32.8
# por ciento. Juntos suman casi el 100 por ciento de las lecturas
# de cada muestra de ratón y "Otros" queda por debajo del 1 por
# ciento. Entre periodos hay un cambio descriptivo: en las
# tempranas Bacteroidota promedia 59.7 por ciento y Bacillota 39.5
# por ciento, mientras que en las tardías Bacteroidota sube a 72.6
# por ciento y Bacillota baja a 26.8 por ciento. Pero la variación
# entre muestras del mismo periodo es grande: en las tempranas,
# Bacillota va de alrededor del 20 por ciento (F3D7) al 63.1 por
# ciento (F3D1), así que el cambio entre periodos se lee como una
# tendencia y no como un salto limpio; la prueba de si ese cambio
# es real es tema de la lección 05. El Mock se ve distinto a todas
# las muestras de ratón: Bacillota 48.6 por ciento, Bacteroidota
# 8.2 por ciento y "Otros" 43.1 por ciento, porque la comunidad
# simulada trae además Pseudomonadota y Actinomycetota, que en el
# ratón casi no aparecen. Eso es lo esperado: el Mock no es una
# muestra de ratón y su composición es conocida de antemano, así
# que sirve para comprobar que la asignación recupera los grupos
# que debe recuperar.

# --------------------------------------------------------------------------
# 13. Figura 3 — Géneros más abundantes
# --------------------------------------------------------------------------
# El eje horizontal es la abundancia relativa media, en por ciento
# de las lecturas, promediada entre las 19 muestras de ratón. El
# eje vertical es el género, en cursiva, ordenado de mayor a menor
# abundancia. El color marca el filo al que pertenece cada género.
# La etiqueta de cada barra es la abundancia media en por ciento.
# Los ASVs sin género no entran en esta figura: se cuentan aparte
# en la sección 15.
p3 <- ggplot(generos_top,
             aes(x = abundancia_media,
                 y = reorder(Genero, abundancia_media),
                 fill = Filo)) +
  geom_col(color = eva_tinta, linewidth = 0.3, width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%", abundancia_media)),
            hjust = -0.15, size = 3.2, color = eva_tinta,
            fontface = "bold") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.22))) +
  scale_fill_manual(values = col_filos_generos) +
  scale_y_discrete(labels = function(x) {
    parse(text = paste0("italic('", gsub("'", "", x), "')"))
  }) +
  labs(
    title = "Géneros más abundantes del intestino de ratón (SILVA 138.2)",
    subtitle = paste0("Abundancia relativa media de las ",
                      n_muestras_raton,
                      " muestras de ratón; ASVs sin género aparte"),
    x = "Abundancia relativa media (%)",
    y = "Género",
    fill = "Filo"
  ) +
  tema_publicacion +
  theme(legend.position = "top") +
  guides(fill = guide_legend(label.theme = element_text(face = "italic",
                                                        size = 10)))

ggsave("03_figura3_generos_top.png", p3,
       width = 10.5, height = 5.4, dpi = 300, bg = "white")

# Interpretación
# La Figura 3 muestra los 10 géneros más abundantes del intestino
# de ratón. El eje horizontal es la abundancia relativa media, en
# por ciento de las lecturas, promediada entre las 19 muestras de
# ratón (las muestras en las que un género no aparece aportan un
# cero al promedio). El eje vertical es el género, en cursiva,
# ordenado de mayor a menor abundancia, y el color marca el filo al
# que pertenece. La etiqueta de cada barra es la abundancia media
# en por ciento. El patrón es que la comunidad está concentrada en
# pocos géneros: los 10 primeros suman alrededor del 84 por ciento
# de la abundancia media. El más abundante es Lachnospiraceae
# NK4A136 group, con 20.7 por ciento, seguido de Bacteroides, con
# 17.6 por ciento, y de Alistipes, con 13.2 por ciento. Tres
# detalles importan. Primero, el género más abundante no es un
# género con nombre formal: "Lachnospiraceae NK4A136 group" es el
# nombre de un grupo dentro de la familia Lachnospiraceae, y lo
# forman 21 ASVs distintos, así que su abundancia es la suma de
# muchas secuencias parecidas. Segundo, abundancia y riqueza no van
# juntas: Bacteroides suma 17.6 por ciento con solo 3 ASVs,
# mientras que el grupo Lachnospiraceae NK4A136 suma 20.7 por
# ciento con 21 ASVs, y Alistipes suma 13.2 por ciento con un solo
# ASV. Un género puede dominar por un ASV muy abundante o por
# muchos ASVs moderados. Tercero, de los 10 géneros, 8 son de
# Bacillota y solo 2 de Bacteroidota, aunque Bacteroidota domina en
# lecturas: la mayor parte de Bacteroidota está en géneros sin
# nombre o fuera de los 10 primeros, en la familia Muribaculaceae
# (ver la Figura 4).

# --------------------------------------------------------------------------
# 14. Figura 4 — Familias por periodo
# --------------------------------------------------------------------------
# El eje horizontal es el periodo (Temprano, días 0 a 9, y Tardío,
# días 141 a 150). El eje vertical es la abundancia relativa media,
# en por ciento de las lecturas, promediada entre las muestras de
# cada periodo. Cada color es una familia; las familias con menos
# de 1 por ciento de abundancia media se agrupan en "Otras". Es una
# comparación descriptiva entre periodos: la prueba de qué taxones
# cambian de forma significativa es tema de la lección 05.
p4 <- ggplot(composicion_familia_periodo,
             aes(x = periodo, y = abundancia_media,
                 fill = familia_fig)) +
  geom_col(color = eva_tinta, linewidth = 0.25, width = 0.6) +
  # Sin límite superior fijo en 100 (ver la Figura 2).
  scale_y_continuous(expand = expansion(mult = c(0, 0.03))) +
  scale_fill_manual(values = col_familias) +
  labs(
    title = "Composición por familia: Temprano frente a Tardío (SILVA 138.2)",
    subtitle = "Abundancia relativa media por periodo; familias con menos de 1% de media agrupadas en Otras",
    x = "Periodo",
    y = "Abundancia relativa media (%)",
    fill = "Familia"
  ) +
  tema_publicacion +
  guides(fill = guide_legend(nrow = 3,
                             label.theme = element_text(face = "italic",
                                                        size = 10)))

ggsave("03_figura4_familias_periodo.png", p4,
       width = 10.5, height = 5.4, dpi = 300, bg = "white")

# Interpretación
# La Figura 4 compara la composición por familia entre los dos
# periodos. El eje horizontal es el periodo (Temprano, días 0 a 9,
# y Tardío, días 141 a 150). El eje vertical es la abundancia
# relativa media, en por ciento de las lecturas, promediada entre
# las muestras de cada periodo (las muestras en las que una familia
# no aparece aportan un cero al promedio). Cada color es una
# familia; las familias con menos de 1 por ciento de abundancia
# media se agrupan en "Otras". Las dos barras suman 100 por
# ciento. El patrón es que la familia dominante cambia de peso
# entre periodos: Muribaculaceae pasa de 47.7 por ciento en
# Temprano a 64.9 por ciento en Tardío, mientras que
# Lachnospiraceae baja de 25.5 por ciento a 14.2 por ciento. Las
# demás familias se mueven poco: Bacteroidaceae de 6.6 a 4.5 por
# ciento, Rikenellaceae de 5.4 a 3.2 por ciento, Lactobacillaceae
# de 4.6 a 5.8 por ciento, Oscillospiraceae de 3.9 a 1.5 por ciento,
# "Sin asignar" de 2.3 a 1.4 por ciento y Erysipelotrichaceae de
# 0.3 a 1.9 por ciento. Esto significa que, a nivel de familia, la
# comunidad tardía no es una comunidad distinta: es la misma
# comunidad con Muribaculaceae más pesada y Lachnospiraceae menos
# pesada. La comparación es descriptiva: no hay aquí ninguna
# prueba estadística, así que no se puede afirmar que el cambio
# sea significativo. Esa prueba, con la corrección por el número de
# taxones comparados, es tema de la lección 05.

# --------------------------------------------------------------------------
# 15. Qué hacer cuando un ASV no llega a especie (o a género)
# --------------------------------------------------------------------------
# La mayoría de los ASVs no llega a especie y una parte no llega a
# género. Eso no se arregla forzando el nombre: se trabaja con lo
# que los datos sostienen.
#
#   - Usar el nivel más fino con asignación fiable. Si un ASV queda
#     en familia sin género, se reporta como esa familia y se
#     analiza a nivel de familia. El nombre de la familia es un
#     resultado válido, no un dato perdido.
#   - No inventar la especie. El fragmento V4 de unos 250 pb no
#     distingue entre especies cercanas del mismo género: varias
#     especies comparten el mismo V4 y addSpecies lo deja en blanco
#     justo por eso. Poner una especie a mano sería afirmar algo
#     que el fragmento no puede decir.
#   - Analizar el ASV como unidad. Aunque no tenga género, el ASV
#     es una secuencia exacta y se puede seguir entre muestras y
#     entre estudios: la lección 04 mide diversidad con los ASVs y
#     la lección 05 compara su abundancia entre grupos sin
#     necesitar el nombre.
#   - Revisar que no sea un artefacto. Si un ASV sin asignar tiene
#     muchas lecturas, conviene revisar su longitud (debe estar
#     cerca de los 250 pb del V4), su abundancia por muestra y si
#     aparece en el Mock: un ASV abundante que no se parece a nada
#     de SILVA puede ser un resto de quimera o una secuencia de un
#     grupo poco representado en la referencia.
#   - Si la especie es la pregunta del estudio, hace falta otro
#     dato: un amplicón más largo (por ejemplo el 16S completo con
#     lecturas largas) o un marcador distinto. Con V4 la respuesta
#     llega hasta género en la mayoría de los casos.
#
# Los ASVs sin género, ordenados por lecturas, con su familia: son
# los casos concretos de esta lección.
sin_genero_detalle <- taxonomia %>%
  filter(is.na(Genero)) %>%
  mutate(lecturas = lecturas_por_asv[asv]) %>%
  arrange(desc(lecturas)) %>%
  select(asv, lecturas, Reino, Filo, Clase, Orden, Familia)
cat("ASVs sin género (los 10 con más lecturas):\n")
print(head(sin_genero_detalle, 10))

# --------------------------------------------------------------------------
# 16. Qué aprendimos
# --------------------------------------------------------------------------
# - La asignación taxonómica pone nombre a cada ASV comparándolo con
#   una base de referencia. assignTaxonomy usa un clasificador
#   bayesiano ingenuo sobre fragmentos de 8 bases y asigna un nivel
#   solo si gana en al menos el 50 por ciento de las repeticiones
#   de bootstrap (minBoot = 50).
# - SILVA 138.2 es la referencia de genes de ARNr que usa esta
#   lección, en los archivos con formato DADA2 de Zenodo (registro
#   14169026). El archivo de entrenamiento llega hasta género y el
#   archivo de especies añade la especie por coincidencia exacta.
# - addSpecies solo pone la especie cuando el ASV coincide
#   exactamente con una sola especie: si coincide con varias, no
#   pone ninguna, porque el fragmento V4 no distingue entre ellas.
# - La asignación se va perdiendo al bajar de nivel: los 232 ASVs
#   tienen reino, filo, clase y orden; a familia llegan 210 (90.5
#   por ciento), a género 127 (54.7 por ciento) y a especie solo 16
#   (6.9 por ciento). En lecturas, los ASVs con género son solo el
#   33.9 por ciento, porque los ASVs más abundantes no tienen
#   género. Cada nivel que se pierde es el clasificador diciendo
#   que los datos no alcanzan, no un error del análisis.
# - El ASV más abundante del bloque, ASV_001, con 14,142 lecturas
#   (11.4 por ciento del total), no tiene género: es un
#   Muribaculaceae sin nombre formal. Los 10 ASVs sin género con
#   más lecturas son todos Muribaculaceae.
# - El Mock valida la asignación: sus 20 ASVs llegan todos a
#   género, con los géneros de la comunidad simulada, y 8 llegan a
#   especie (Helicobacter pylori, Schaalia odontolytica, Neisseria
#   meningitidis, Bacteroides vulgatus, Streptococcus mutans,
#   Deinococcus radiodurans y Porphyromonas gingivalis). De los 16
#   ASVs con especie del bloque, 4 quedan como "bacterium", que es
#   el nombre genérico que trae la referencia cuando la secuencia
#   no tiene nombre de especie: no es una especie real, es la
#   referencia diciendo que no hay nombre.
# - La composición por filo muestra qué grupos dominan el intestino
#   de ratón y cómo cambia cada muestra; los géneros más abundantes
#   se leen con su filo, y la comparación entre periodos se hace
#   primero en abundancia relativa media por familia.
# - Cuando un ASV no llega a especie o a género, se trabaja en el
#   nivel más fino con asignación fiable o con el ASV mismo, sin
#   forzar un nombre que el fragmento no sostiene.
# - La tabla taxonómica (datos_taxonomia_asv.csv) junto con la tabla
#   de ASVs es el insumo de las lecciones 04 y 05: la diversidad se
#   mide sobre los ASVs y la comparación entre grupos usa los
#   taxones asignados aquí.
