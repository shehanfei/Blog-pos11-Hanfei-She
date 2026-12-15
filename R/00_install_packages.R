# Run once: install the packages used in this project
pkgs <- c("tidyverse", "coda", "here", "knitr", "rmarkdown")
new  <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(new)) install.packages(new)
