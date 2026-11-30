# Shared style for the paper's figures: Latin Modern text (the LaTeX body
# font), one palette, a plain theme, and a saver that writes a vector PDF with
# embedded fonts. Titles and notes go in the LaTeX caption, never in the figure.
#
# Sourced by the figure scripts in figures/ and analysis/.
# Needs a TeX Live install (Latin Modern Type 1 fonts) and Ghostscript.
# R's cairo devices are not used, so XQuartz is not needed.

suppressPackageStartupMessages({
  library(ggplot2)
})

# ---- Fonts -------------------------------------------------------------------

texmf <- dirname(dirname(dirname(dirname(
  system("kpsewhich lmr10.afm", intern = TRUE)))))  # .../texmf-dist/fonts
stopifnot(length(texmf) == 1, nzchar(texmf))
lm_afm <- file.path(texmf, "afm", "public", "lm",
                    c("lmr10.afm", "lmbx10.afm", "lmri10.afm", "lmbxi10.afm"))
lm_pfb_dir <- file.path(texmf, "type1", "public", "lm")

# R's PDF device draws ASCII "-" with the "minus" glyph and measures it with
# the minus width. Text in these figures uses "-" as a hyphen, so R gets
# metric copies whose minus has the hyphen's width, and save_pdf() switches
# the glyph back to the hyphen.
lm_afm_r <- vapply(lm_afm, function(afm) {
  x <- readLines(afm)
  hyphen <- grep(" N hyphen ;", x, value = TRUE)
  stopifnot(length(hyphen) == 1)
  i <- grep(" N minus ;", x)
  x[i] <- sub("^C (-?[0-9]+) ;.*$", paste0("C \\1 ; ", sub("^C -?[0-9]+ ; ", "", hyphen)), x[i])
  x[i] <- sub(" N hyphen ;", " N minus ;", x[i])
  out <- file.path(tempdir(), basename(afm))
  writeLines(x, out)
  out
}, "")
pdfFonts(LatinModern = Type1Font("LatinModern", lm_afm_r, encoding = "WinAnsi.enc"))
font_family <- "LatinModern"

# ---- Sizes -------------------------------------------------------------------

text_width <- 6.5   # inches, the report's text width
base_size  <- 9     # pt, the size of footnote text printed at full width

# ---- Palette -----------------------------------------------------------------

# Cohort groups of permanent projects: a vivid sequential ramp (viridis
# "plasma") whose lightness rises with the cohort, so the order survives
# grayscale. Projects outside the estimation sample are greys.
cohort_groups <- c("2004–09", "2010–13", "2014–15", "2016–17")  # en dashes
cohort_group_of <- function(year) {
  cut(year, c(2003, 2009, 2013, 2015, 2017), labels = cohort_groups)
}
cohort_colours <- setNames(viridisLite::plasma(4, begin = 0.02, end = 0.80), cohort_groups)
outside_colours <- c("Before 2000" = "#6e6e6a", "Year unknown" = "#a9a9a5")

# Treated vs matched control: a vivid colour against dark grey, also told
# apart by line type and marker.
treated_colour <- unname(viridisLite::plasma(1, begin = 0.55))
control_colour <- "#4a4a47"
accent_light   <- unname(viridisLite::plasma(1, begin = 0.80))

# Map context: kept faint so the data carry the figure.
street_colour  <- "#e6e6e3"
border_colour  <- "#b4b4b0"
metro_colour   <- "#8a8a86"
ink            <- "#262624"

# ---- Theme -------------------------------------------------------------------

theme_paper <- function(size = base_size) {
  theme_classic(base_size = size, base_family = font_family) +
    theme(
      text = element_text(colour = ink),
      axis.text = element_text(colour = ink, size = size - 1),
      axis.line = element_line(colour = ink, linewidth = 0.3),
      axis.ticks = element_line(colour = ink, linewidth = 0.3),
      legend.key = element_blank(),
      legend.background = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(size = size, hjust = 0),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(4, 6, 4, 4)
    )
}

theme_map <- function(size = base_size) {
  theme_void(base_size = size, base_family = font_family) +
    theme(
      text = element_text(colour = ink),
      legend.text = element_text(size = size - 1),
      legend.key.width = unit(1.2, "lines"),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(2, 2, 2, 2)
    )
}

# ---- Save --------------------------------------------------------------------

# Ghostscript does not find fonts by name in a directory, so map each Latin
# Modern font name to its Type 1 file.
lm_fontmap <- tempfile("Fontmap")
writeLines(vapply(lm_afm, function(afm) {
  name <- sub("^FontName ", "", grep("^FontName ", readLines(afm, n = 20), value = TRUE))
  pfb <- file.path(lm_pfb_dir, sub("\\.afm$", ".pfb", basename(afm)))
  stopifnot(file.exists(pfb))
  sprintf("/%s (%s) ;", name, pfb)
}, ""), lm_fontmap)

# Write `plot` to a vector PDF at `path` with the Latin Modern fonts embedded.
# R's PDF device draws ASCII "-" as a minus sign; text in these figures uses
# it as a hyphen, so the glyph is switched back before embedding.
save_pdf <- function(plot, path, width = text_width, height = 4) {
  tmp <- tempfile(fileext = ".pdf")
  ggsave(tmp, plot, width = width, height = height, device = pdf,
         family = font_family, encoding = "WinAnsi", compress = FALSE)
  raw <- readBin(tmp, "raw", file.size(tmp))
  txt <- rawToChar(raw[raw != as.raw(0)])
  stopifnot(nchar(txt, type = "bytes") == length(raw))  # no NUL bytes lost
  writeBin(charToRaw(gsub("/Differences [ 45/minus ]", "/Differences [ 45/hyphen ]",
                          txt, fixed = TRUE, useBytes = TRUE)), tmp)
  status <- system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=pdfwrite",
                            paste0("-sFONTMAP=", lm_fontmap),
                            paste0("-sOutputFile=", shQuote(path)), shQuote(tmp)))
  stopifnot(status == 0)
  message("Saved ", path)
  invisible(path)
}
