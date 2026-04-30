# render.R
# Abre este ficheiro no RStudio e clica SOURCE (ou Cmd+Shift+Enter).
# Nao precisa de instalar o pacote quarto.

setwd(dirname(rstudioapi::getSourceEditorContext()$path))
rmarkdown::render("modelo_hpv_portugal.Rmd")
