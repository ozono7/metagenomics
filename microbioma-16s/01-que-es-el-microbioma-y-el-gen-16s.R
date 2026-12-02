# ==========================================================================
# Lección 01. Qué es el microbioma y el gen 16S
# ==========================================================================
# Autor: Dr. José Juan Torres Martínez
# Docente de Ciencias Químicas
# Universidad Autónoma de San Luis Potosí (UASLP)
# México
#
# Material académico para estudiantes
# Serie "Microbioma 16S" — Lección 01
#
# Descripción: primera lección del bloque de amplicones 16S dentro del
#   curso de metagenómica. Aquí se aprende qué es el microbioma, qué es
#   el gen 16S y por qué sirve para identificar bacterias, qué es un
#   amplicón y qué son las regiones variables V1 a V9, qué mide un
#   estudio 16S y qué no mide, y cuáles son los datos públicos que usa
#   todo el bloque. La parte práctica descarga esos datos, cuenta las
#   lecturas de cada muestra desde cero y dibuja el esquema del gen 16S
#   con sus regiones variables.
#
# Objetivos de aprendizaje:
#   - Explicar qué es el microbioma y en qué se diferencia de la
#     microbiota.
#   - Explicar qué es el gen 16S, qué son sus regiones conservadas y
#     sus regiones variables V1 a V9, y por qué sirve como marcador
#     para identificar bacterias.
#   - Explicar qué es un amplicón y cómo se obtiene por PCR.
#   - Explicar qué mide un estudio 16S y qué no mide.
#   - Descargar los datos públicos del bloque y contar, desde cero,
#     cuántas lecturas trae cada muestra.
#   - Leer un archivo FASTQ y explicar qué es cada una de sus cuatro
#     líneas.
#
# Datos: los datos del bloque son los del procedimiento estándar de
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
#   La dirección clásica del tutorial,
#     http://www.mothur.org/w/images/d/d6/MiSeqSOPData.zip,
#   redirige a esa misma dirección. Espejo en Zenodo:
#     https://doi.org/10.5281/zenodo.800651
#     ("Mothur MiSeq SOP Galaxy Tutorial Data", registro 800651).
#
#   El archivo trae 19 muestras de heces de un solo ratón y una
#   comunidad simulada (Mock): 38 archivos FASTQ de ratón (19
#   muestras por 2 lecturas, R1 y R2), 2 archivos FASTQ del Mock,
#   el archivo HMP_MOCK.v35.fasta con las secuencias de referencia
#   de la comunidad simulada, y los metadatos (mouse.dpw.metadata
#   y mouse.time.design). Las muestras tempranas son de los días 0
#   a 9 después del destete y las tardías de los días 141 a 150.
#   La pregunta del experimento es si el cambio rápido de peso de
#   los primeros 10 días afecta la estabilidad del microbioma
#   frente a los días 140 a 150.
#
#   Como referencia de patrones globales, el bloque usa también el
#   estudio de Caporaso y colaboradores (2011): 25 muestras
#   ambientales y 3 comunidades simuladas, 9 tipos de muestra
#   (heces, arroyo, lago, océano, sedimento, piel, suelo, lengua
#   y comunidad simulada), secuenciadas en Illumina GAIIx con un
#   promedio de 3.1 millones de lecturas por muestra. Los datos
#   están en el SRA, estudio SRA012609.1, y el artículo es:
#   Caporaso JG, Lauber CL, Walters WA, Berg-Lyons D, Lozupone CA,
#   Turnbaugh PJ, Fierer N, Knight R (2011). Global patterns of 16S
#   rRNA diversity at a depth of millions of sequences per sample.
#   PNAS 108:4516-4522. doi:10.1073/pnas.1000080107.
#
#   En las lecciones 02 a 05 se usan estas mismas lecturas del
#   ratón: en la 02 se procesan con DADA2 (Callahan y col. 2016,
#   Nature Methods 13:581-583, doi:10.1038/nmeth.3869), en la 03
#   se asigna taxonomía con la base SILVA, en la 04 se mide la
#   diversidad alfa y beta, y en la 05 se grafican las abundancias
#   y se comparan los grupos.
#
# Paquetes: esta lección solo necesita ggplot2, dplyr, readr y
#   scales, que se instalan con:
#     install.packages(c("ggplot2", "dplyr", "readr", "scales"))
#   DADA2 y phyloseq se instalan desde Bioconductor cuando se
#   necesiten, en las lecciones 02 y 03:
#     if (!requireNamespace("BiocManager", quietly = TRUE))
#       install.packages("BiocManager")
#     BiocManager::install(c("dada2", "phyloseq"))
# ==========================================================================

# --------------------------------------------------------------------------
# 1. Cargar paquetes
# --------------------------------------------------------------------------
library(ggplot2)
library(dplyr)
library(readr)
library(scales)

Sys.setlocale("LC_ALL", "C.UTF-8")

# Carpeta del script: los datos descargados, el CSV y las figuras viven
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
# 2. Qué es el microbioma
# --------------------------------------------------------------------------
# Microbiota es el conjunto de los microorganismos que viven en un
# lugar: bacterias, arqueas, hongos y virus de una muestra de heces,
# de suelo o de un cultivo. Microbioma es la microbiota más todo su
# material genético, es decir, el conjunto de los genomas de esos
# microorganismos, y en sentido amplio también sus productos y el
# ambiente en el que viven. Cuando se habla de "estudiar el
# microbioma", casi siempre se habla de estudiar ese material
# genético: qué organismos hay y en qué proporción.
#
# En un cultivo de microalga pasa lo mismo que en una muestra de
# heces: en el tubo no hay solo el alga, hay bacterias que viven con
# ella. Por eso el curso de metagenómica y este bloque de 16S usan
# los mismos datos de ejemplo del laboratorio: el cultivo y el
# intestino son dos comunidades, y las preguntas son las mismas.
#
# Un estudio 16S no secuencia todo el ADN de la muestra, como el
# metagenoma shotgun de la lección 01 del curso. Secuencia un solo
# gen, el gen 16S, amplificado por PCR en todas las bacterias de la
# muestra. Por eso es más barato y más rápido que un metagenoma, y
# por eso es el primer paso para describir una comunidad.

# --------------------------------------------------------------------------
# 3. El gen 16S y sus regiones variables
# --------------------------------------------------------------------------
# El gen 16S codifica el ARN ribosómico 16S, una pieza del ribosoma
# bacteriano, la máquina que fabrica proteínas. Todas las bacterias y
# arqueas tienen este gen, y eso lo vuelve un marcador universal: con
# un solo gen se puede preguntar quién vive en una muestra, sin
# cultivar nada.
#
# El gen mide unos 1500 pares de bases (en Escherichia coli, 1542 pb)
# y tiene dos tipos de zonas. Las regiones conservadas son casi
# idénticas en todas las bacterias: ahí se pegan los cebadores
# universales de la PCR. Entre ellas hay nueve regiones variables,
# V1 a V9, cuya secuencia cambia de un grupo bacteriano a otro: ahí
# está la información que permite identificar a cada organismo. Un
# cebador es un fragmento corto de ADN que marca dónde empieza la
# copia en la PCR; un cebador universal es uno que se pega en el
# mismo sitio conservado en casi todas las bacterias.
#
# Un amplicón es el fragmento de ADN que se copia por PCR: en un
# estudio 16S, el amplicón es la región variable que queda entre los
# dos cebadores, junto con las puntas conservadas donde se pegaron.
# En este bloque se amplifica la región V4, con los cebadores 515F y
# 806R, que se pegan en las posiciones 515 y 806 del gen (por eso se
# llaman así). El amplicón V4 mide unos 250 pb (Kozich y col. 2013).
# Otra combinación frecuente es V3-V4, con los cebadores 341F y
# 785R, que da un amplicón de unos 430 pb. La región que se elige
# cambia la resolución: V4 es corta y se secuencia completa con
# lecturas 2x250, pero distingue menos a nivel de especie que un
# fragmento más largo.
#
# Las posiciones de las nueve regiones variables en el esquema de la
# Figura 2 son aproximadas, con la numeración de Escherichia coli,
# según Chakravorty y colaboradores (2007, Journal of Microbiological
# Methods 69:451-460). Los límites exactos varían un poco según la
# bacteria y según el autor, pero el orden y el tamaño relativo de
# las regiones son los mismos.

# --------------------------------------------------------------------------
# 4. Qué mide un estudio 16S y qué no mide
# --------------------------------------------------------------------------
# Un estudio 16S mide quién está en cada muestra y en qué proporción:
# cuántas lecturas pertenecen a cada grupo bacteriano. Con esa tabla
# de conteos se calcula la riqueza (cuántos grupos distintos hay), la
# diversidad dentro de cada muestra (diversidad alfa, lección 04) y
# qué tan parecidas o distintas son las muestras entre sí
# (diversidad beta, lección 04). También se puede preguntar qué
# grupos cambian entre tratamientos (lección 05).
#
# Lo que un estudio 16S NO mide:
#   - No mide cuántas bacterias hay en total en la muestra, solo
#     proporciones: si un grupo pasa de 10 por ciento a 20 por
#     ciento, no se sabe si creció o si los demás bajaron.
#   - No mide qué hacen las bacterias: la función (qué genes tienen
#     y qué rutas usan) se mide con metagenómica shotgun, no con 16S.
#   - No distingue bien a nivel de especie ni de cepa con una sola
#     región variable: dos especies cercanas pueden tener la misma
#     secuencia V4.
#   - No detecta virus ni eucariontes: los cebadores son bacterianos
#     y de arqueas, no universales para todo lo vivo.
#   - Tiene sesgos: el número de copias del gen 16S por genoma varía
#     de 1 a 15 según la bacteria, los cebadores no se pegan igual
#     de bien en todos los grupos, la PCR copia unas secuencias más
#     que otras y produce quimeras (lecturas falsas hechas de dos
#     secuencias pegadas). Por eso el control de calidad y el
#     denoising de la lección 02 son parte del análisis, no un
#     adorno.

# --------------------------------------------------------------------------
# 5. Descargar los datos del bloque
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

# Archivos que trae el ZIP: 40 FASTQ (19 muestras de ratón por 2
# lecturas, R1 y R2, más el Mock por 2), el FASTA de referencia del
# Mock y los metadatos.
archivos <- list.files("MiSeq_SOP", full.names = TRUE)
print(archivos)

# --------------------------------------------------------------------------
# 6. Leer los metadatos
# --------------------------------------------------------------------------
# mouse.dpw.metadata dice a qué día después del destete (dpw, days
# post weaning) corresponde cada muestra. mouse.time.design dice si
# cada muestra es temprana (Early, días 0 a 9) o tardía (Late,
# días 141 a 150).
metadatos_dpw <- read_delim("MiSeq_SOP/mouse.dpw.metadata",
                            delim = "\t", show_col_types = FALSE)
metadatos_tiempo <- read_delim("MiSeq_SOP/mouse.time.design",
                               delim = "\t", show_col_types = FALSE)
print(metadatos_dpw)
print(metadatos_tiempo)

# --------------------------------------------------------------------------
# 7. Contar las lecturas de cada archivo FASTQ, desde cero
# --------------------------------------------------------------------------
# Un archivo FASTQ guarda cada lectura en cuatro líneas:
#   1. el nombre de la lectura, que empieza con @
#   2. la secuencia de nucleótidos (A, C, G, T, N)
#   3. un + (a veces repite el nombre)
#   4. la calidad de cada base, con un símbolo por base
# Por eso el número de lecturas de un archivo es el número de líneas
# entre 4. Aquí se cuenta con readLines de R base, sin paquetes
# especiales, para que se vea de dónde sale cada número.
contar_lecturas <- function(ruta) {
  lineas <- length(readLines(ruta, warn = FALSE))
  lineas / 4
}

# Solo las lecturas R1 (forward) de cada muestra, para la tabla
# principal: la R2 se cuenta después como revisión.
r1 <- list.files("MiSeq_SOP", pattern = "_R1_001.fastq$",
                 full.names = TRUE)
r2 <- list.files("MiSeq_SOP", pattern = "_R2_001.fastq$",
                 full.names = TRUE)

# El nombre de la muestra es la primera parte del nombre del archivo
# (F3D0, F3D141, Mock, ...).
muestra_r1 <- sub("_S[0-9]+_L001_R1_001.fastq$", "", basename(r1))
muestra_r2 <- sub("_S[0-9]+_L001_R2_001.fastq$", "", basename(r2))

lecturas_r1 <- vapply(r1, contar_lecturas, numeric(1))
lecturas_r2 <- vapply(r2, contar_lecturas, numeric(1))

tabla <- data.frame(
  muestra = muestra_r1,
  lecturas_R1 = as.numeric(lecturas_r1),
  lecturas_R2 = as.numeric(lecturas_r2)
)

# La R1 y la R2 de la misma muestra traen el mismo número de lecturas
# (cada par es una sola molécula leída por los dos lados). Se revisa
# que así sea antes de seguir.
stopifnot(all(tabla$lecturas_R1 == tabla$lecturas_R2))
tabla$lecturas_totales <- tabla$lecturas_R1 + tabla$lecturas_R2

# Se unen los metadatos: día después del destete y periodo. El Mock
# no es una muestra de ratón, así que no tiene día ni periodo en los
# metadatos: queda como Mock en las dos columnas.
tabla <- tabla %>%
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
  select(muestra, dia, periodo, lecturas_R1, lecturas_R2,
         lecturas_totales) %>%
  arrange(periodo, dia, muestra)

print(tabla)

# La tabla se guarda en CSV junto al script, para usarla en las
# lecciones siguientes sin volver a contar los FASTQ.
write_csv(tabla, "datos_lecturas_miseq_sop.csv")

# --------------------------------------------------------------------------
# 8. Calcular valores a partir de los datos
# --------------------------------------------------------------------------
# Cuántas muestras de ratón hay, cuántas tempranas y cuántas tardías,
# y cuántas lecturas R1 trae cada grupo en total.
n_muestras_raton <- sum(tabla$periodo != "Mock")
n_tempranas <- sum(tabla$periodo == "Temprano")
n_tardias <- sum(tabla$periodo == "Tardío")
cat("Muestras de ratón:", n_muestras_raton,
    "(tempranas:", n_tempranas, ", tardías:", n_tardias, ")\n")

totales_periodo <- tabla %>%
  group_by(periodo) %>%
  summarise(
    n_muestras = n(),
    lecturas_R1 = sum(lecturas_R1),
    lecturas_totales = sum(lecturas_totales),
    .groups = "drop"
  ) %>%
  arrange(desc(lecturas_R1))
print(totales_periodo)

# La muestra con más lecturas y la muestra con menos lecturas (R1).
mas <- tabla %>% filter(lecturas_R1 == max(lecturas_R1))
menos <- tabla %>% filter(lecturas_R1 == min(lecturas_R1))
cat("Muestra con más lecturas R1:", mas$muestra, "con",
    mas$lecturas_R1, "lecturas\n")
cat("Muestra con menos lecturas R1:", menos$muestra, "con",
    menos$lecturas_R1, "lecturas\n")

# Cuántas veces más lecturas trae la muestra con más que la muestra
# con menos.
cat("Veces más lecturas (máx / mín):",
    round(max(tabla$lecturas_R1) / min(tabla$lecturas_R1), 2), "\n")

# Total de lecturas R1 del bloque y total de pares (R1 + R2).
cat("Total de lecturas R1:", sum(tabla$lecturas_R1), "\n")
cat("Total de lecturas (R1 + R2):", sum(tabla$lecturas_totales), "\n")

# --------------------------------------------------------------------------
# 9. Revisar la comunidad simulada (Mock)
# --------------------------------------------------------------------------
# El archivo HMP_MOCK.v35.fasta trae las secuencias de referencia de
# la comunidad simulada, una comunidad de composición conocida que se
# secuencia junto con las muestras para medir la tasa de error del
# procedimiento. Cada secuencia empieza con una línea que arranca
# con >. Se cuentan esas líneas.
lineas_mock <- readLines("MiSeq_SOP/HMP_MOCK.v35.fasta", warn = FALSE)
n_secuencias_mock <- sum(startsWith(lineas_mock, ">"))
cat("Secuencias de referencia en HMP_MOCK.v35.fasta:",
    n_secuencias_mock, "\n")
cat("Lecturas R1 del Mock:", tabla$lecturas_R1[tabla$muestra == "Mock"], "\n")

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
# 11. Figura 1 — Lecturas por muestra
# --------------------------------------------------------------------------
# El eje horizontal es la muestra, ordenada por día después del
# destete (tempranas a la izquierda, tardías en medio, Mock a la
# derecha). El eje vertical es el número de lecturas R1, en lecturas.
# El color marca el periodo: temprano, tardío o Mock.
tabla_fig1 <- tabla
tabla_fig1$muestra <- factor(
  tabla_fig1$muestra,
  levels = c("F3D0", "F3D1", "F3D2", "F3D3", "F3D5", "F3D6", "F3D7",
             "F3D8", "F3D9", "F3D141", "F3D142", "F3D143", "F3D144",
             "F3D145", "F3D146", "F3D147", "F3D148", "F3D149", "F3D150",
             "Mock")
)
tabla_fig1$periodo <- factor(tabla_fig1$periodo,
                             levels = c("Temprano", "Tardío", "Mock"))

p1 <- ggplot(tabla_fig1,
             aes(x = muestra, y = lecturas_R1, fill = periodo)) +
  geom_col(color = eva_tinta, linewidth = 0.3, width = 0.74) +
  geom_text(aes(label = comma(lecturas_R1)), vjust = -0.45, size = 2.8,
            color = eva_tinta, fontface = "bold") +
  scale_y_continuous(labels = label_comma(),
                     expand = expansion(mult = c(0, 0.14))) +
  scale_fill_manual(values = col_periodo) +
  labs(
    title = "Profundidad de secuenciación por muestra (MiSeq SOP)",
    subtitle = "Lecturas R1 contadas desde los archivos FASTQ por periodo tras el destete",
    x = "Muestra",
    y = "Lecturas R1",
    fill = "Periodo"
  ) +
  tema_publicacion +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9.5, color = eva_tinta))

ggsave("figura1_lecturas_por_muestra.png", p1,
       width = 10.5, height = 5.4, dpi = 300, bg = "white")

# Interpretación
# La Figura 1 muestra cuántas lecturas R1 trae cada muestra del
# bloque, contadas desde cero en los archivos FASTQ. El eje horizontal
# es la muestra (una categoría, sin unidades) y el eje vertical es el
# número de lecturas R1, en lecturas. Las muestras tempranas (días 0
# a 9) están a la izquierda, las tardías (días 141 a 150) en el centro
# y el Mock a la derecha. El patrón es que la profundidad de
# secuenciación varía mucho de una muestra a otra: la muestra con
# menos lecturas trae unas 3000 y la que más trae unas 20000, es decir,
# unas 6 veces más. La muestra con más lecturas es F3D2 (día 2) y la
# que menos trae es F3D143 (día 143); el Mock trae unas 4800 lecturas.
# Esto significa que las muestras no se pueden comparar en conteos
# crudos sin más: una muestra con más lecturas va a mostrar más
# grupos solo porque se secuenció más, no porque su comunidad sea más
# rica. Por eso en la lección 04 se revisa la profundidad de cada
# muestra antes de calcular la diversidad, y por eso los gráficos de
# composición de la lección 05 usan abundancia relativa (porcentaje)
# en vez de conteos crudos.

# --------------------------------------------------------------------------
# 12. Figura 2 — Esquema del gen 16S y sus regiones variables
# --------------------------------------------------------------------------
# El eje horizontal es la posición dentro del gen 16S, en pares de
# bases (pb), de 1 a 1542, que es la longitud del gen en Escherichia
# coli. La barra gris es el gen completo; los segmentos de color son
# las nueve regiones variables V1 a V9, en sus posiciones aproximadas
# con la numeración de E. coli. La barra inferior marca el amplicón
# V4 que usa este bloque: de la posición 515 a la 806, entre los
# cebadores 515F y 806R.
regiones <- data.frame(
  region = paste0("V", 1:9),
  inicio = c(69, 137, 433, 576, 822, 986, 1117, 1243, 1435),
  fin = c(99, 242, 497, 682, 879, 1043, 1173, 1294, 1465)
)
regiones$centro <- (regiones$inicio + regiones$fin) / 2
regiones$region <- factor(regiones$region,
                          levels = paste0("V", 1:9))

col_regiones <- c(
  "V1" = eva_lavanda, "V2" = eva_purpura, "V3" = eva_control,
  "V4" = eva_magenta, "V5" = eva_violeta, "V6" = eva_ambar,
  "V7" = eva_naranja, "V8" = eva_rojo02,  "V9" = eva_carmesi
)

p2 <- ggplot() +
  geom_rect(aes(xmin = 1, xmax = 1542, ymin = 0.6, ymax = 1.4),
            fill = "#E5E5E5", color = eva_tinta, linewidth = 0.5) +
  geom_rect(data = regiones,
            aes(xmin = inicio, xmax = fin, ymin = 0.6, ymax = 1.4,
                fill = region),
            color = eva_tinta, linewidth = 0.4) +
  geom_text(data = regiones,
            aes(x = centro, y = 1.72, label = region),
            size = 4, fontface = "bold", color = eva_tinta) +
  geom_segment(aes(x = 515, xend = 806, y = 0.15, yend = 0.15),
               linewidth = 5, color = eva_violeta) +
  geom_text(aes(x = 660, y = -0.18,
                label = "Amplicón V4: 515F-806R (unos 250 pb)"),
            size = 4, fontface = "bold", color = eva_violeta) +
  scale_fill_manual(values = col_regiones) +
  scale_x_continuous(breaks = c(1, 250, 500, 750, 1000, 1250, 1542),
                     limits = c(0, 1560), expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(limits = c(-0.45, 2.1)) +
  labs(
    title = expression(bold("Esquema del gen ARNr 16S y regiones variables V1-V9 (") * bolditalic("Escherichia coli") * bold(")")),
    subtitle = "Regiones conservadas (gris), regiones hipervariables V1-V9 y amplicón V4 (515F-806R)",
    x = "Posición en el gen 16S (pb)",
    y = NULL
  ) +
  tema_publicacion +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none")

ggsave("figura2_gen_16s_regiones_variables.png", p2,
       width = 10, height = 4.4, dpi = 300, bg = "white")

# Interpretación
# La Figura 2 es un esquema del gen 16S, no un resultado medido: muestra
# dónde están las nueve regiones variables V1 a V9 dentro del gen.
# El eje horizontal es la posición en el gen, en pares de bases (pb),
# de 1 a 1542. El eje vertical no mide nada: solo separa el esquema del
# gen (arriba) del amplicón (abajo). La barra gris es el gen completo y
# los segmentos de color son las regiones variables; lo que queda en gris
# entre ellas son las regiones conservadas, que son casi iguales en todas
# las bacterias. El patrón que se ve es que las regiones variables están
# repartidas por todo el gen y que la V4 es una de las más cortas: va de
# la posición 576 a la 682, unos 100 pb, dentro del amplicón 515-806 de
# unos 250 pb que marca la barra violeta de abajo. Eso significa que con
# los cebadores 515F y 806R se copia un fragmento que trae la región
# variable V4 completa, rodeada de las puntas conservadas donde se pegan
# los cebadores. Las posiciones son aproximadas (numeración de E. coli):
# los límites exactos cambian un poco según la bacteria, pero el orden
# de las regiones y su tamaño relativo son los mismos.

# --------------------------------------------------------------------------
# 13. Figura 3 — Lecturas por muestra según el periodo
# --------------------------------------------------------------------------
# El eje horizontal es el periodo (Temprano, días 0 a 9; Tardío, días
# 141 a 150). El eje vertical es el número de lecturas R1 por muestra,
# en lecturas. Cada punto es una muestra y la caja resume el grupo:
# la línea del centro es la mediana, la caja va del primer al tercer
# cuartil y los bigotes llegan al valor más chico y al más grande.
# El Mock no entra en este gráfico porque es una sola muestra y no
# forma un grupo.
tabla_fig3 <- tabla %>% filter(periodo %in% c("Temprano", "Tardío"))
tabla_fig3$periodo <- factor(tabla_fig3$periodo,
                             levels = c("Temprano", "Tardío"))

p3 <- ggplot(tabla_fig3, aes(x = periodo, y = lecturas_R1, fill = periodo)) +
  geom_boxplot(width = 0.48, color = eva_tinta, linewidth = 0.6,
               alpha = 0.35, outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.12, seed = 42),
             shape = 21, size = 3.2, color = eva_tinta, stroke = 0.65) +
  scale_fill_manual(values = col_periodo) +
  scale_y_continuous(labels = label_comma(), expand = expansion(mult = c(0.05, 0.08))) +
  labs(
    title = "Profundidad de secuenciación por periodo (MiSeq SOP)",
    subtitle = "Muestras tempranas (días 0-9) frente a tardías (días 141-150), excluyendo Mock",
    x = "Periodo",
    y = "Lecturas R1 por muestra"
  ) +
  tema_publicacion +
  theme(legend.position = "none")

ggsave("figura3_lecturas_por_periodo.png", p3,
       width = 7.5, height = 5.2, dpi = 300, bg = "white")

# Interpretación
# La Figura 3 compara la profundidad de secuenciación entre los dos
# periodos del experimento. El eje horizontal es el periodo (una
# categoría, sin unidades) y el eje vertical es el número de lecturas
# R1 por muestra, en lecturas. Cada punto es una muestra: 9 tempranas
# y 10 tardías. El patrón es que los dos grupos se solapan ampliamente:
# las cajas cubren rangos parecidos y las medianas quedan cerca, unas
# 6800 lecturas en las tempranas frente a unas 5700 en las tardías,
# pero hay muestras tempranas con más lecturas que varias tardías y al
# revés. La muestra con más lecturas de todo el bloque, F3D2 con unas
# 20000, es temprana. Esto
# significa que la profundidad de secuenciación no depende del periodo:
# varía de muestra a muestra por el azar de la preparación y la
# secuenciación, no por la biología del ratón. Por eso, antes de
# comparar la diversidad entre tempranas y tardías (lección 04), hay
# que revisar si la profundidad afecta el resultado, y por eso la
# lección 02 registra cuántas lecturas sobreviven en cada paso del
# procesamiento: si un paso pierde más lecturas en un grupo que en el
# otro, la comparación quedaría sesgada.

# --------------------------------------------------------------------------
# 14. Qué aprendimos
# --------------------------------------------------------------------------
# - Microbiota es el conjunto de los microorganismos de una muestra y
#   microbioma es la microbiota más todo su material genético. Un
#   estudio 16S estudia ese material genético a través de un solo gen.
# - El gen 16S está en todas las bacterias y arqueas, mide unos 1500
#   pares de bases y tiene regiones conservadas, donde se pegan los
#   cebadores universales, y nueve regiones variables V1 a V9, cuya
#   secuencia distingue a los grupos bacterianos.
# - Un amplicón es el fragmento que se copia por PCR entre dos
#   cebadores. En este bloque se amplifica la región V4 con los
#   cebadores 515F y 806R, un amplicón de unos 250 pb.
# - Un estudio 16S mide quién está en cada muestra y en qué
#   proporción, pero no mide cuántas bacterias hay en total, ni qué
#   hacen, ni distingue bien a nivel de especie con una sola región.
#   Además tiene sesgos de copias del gen, de cebadores y de PCR.
# - Los datos del bloque son 19 muestras de heces de un ratón (9
#   tempranas, días 0 a 9, y 10 tardías, días 141 a 150) más una
#   comunidad simulada, secuenciadas en MiSeq 2x250, región V4.
#   La pregunta es si el cambio rápido de peso de los primeros 10
#   días afecta la estabilidad del microbioma.
# - Un archivo FASTQ guarda cada lectura en cuatro líneas: nombre,
#   secuencia, + y calidad. Contar las líneas entre 4 da el número
#   de lecturas de cada muestra.
# - La profundidad de secuenciación varía mucho entre muestras (de
#   unas 3000 a unas 20000 lecturas R1) y no depende del periodo, por
#   lo que las comparaciones entre grupos se hacen en abundancia
#   relativa y revisando la profundidad, no en conteos crudos.
# - En la próxima lección se procesan estas lecturas con DADA2: control
#   de calidad, filtrado, denoising, fusión de pares y quitar quimeras,
#   para pasar de lecturas a una tabla de ASVs.
