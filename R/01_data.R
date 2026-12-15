# 01_data.R -- download four monthly U.S. series from FRED (no API key needed)
source(here::here("R", "helpers.R"))
dir.create(here("data", "raw"), showWarnings = FALSE, recursive = TRUE)
dir.create(here("data", "processed"), showWarnings = FALSE, recursive = TRUE)
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_tab, showWarnings = FALSE, recursive = TRUE)

get_fred <- function(id) {
  url  <- paste0("https://fred.stlouisfed.org/graph/fredgraph.csv?id=", id)
  dest <- here("data", "raw", paste0(id, ".csv"))
  ok <- tryCatch({ download.file(url, dest, mode = "wb", quiet = TRUE); TRUE },
                 error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok && !file.exists(dest))
    stop("Could not download ", id, " from FRED and no cached copy in data/raw/.")
  if (!ok) message("Download failed for ", id, "; using cached copy.")
  x <- readr::read_csv(dest, show_col_types = FALSE)
  names(x) <- c("date", "value")                 # first column is observation_date or DATE
  x$value <- suppressWarnings(as.numeric(x$value))
  x$series <- id
  x
}

raw <- bind_rows(lapply(SET$series, get_fred))
wide <- raw |>
  mutate(date = as.Date(date)) |>
  pivot_wider(names_from = series, values_from = value) |>
  filter(date >= SET$start, date <= SET$end) |>
  transmute(date,
            IP     = 100 * log(INDPRO),        # log levels x 100 -> % units
            UNRATE = UNRATE,
            CPI    = 100 * log(CPIAUCSL),
            FFR    = FEDFUNDS) |>
  drop_na()

write_csv(wide, here("data", "processed", "var_data.csv"))
cat("Saved", nrow(wide), "monthly observations:", format(min(wide$date)), "to", format(max(wide$date)), "\n")

p <- wide |>
  pivot_longer(-date, names_to = "variable", values_to = "value") |>
  mutate(variable = factor(variable, levels = VAR_NAMES, labels = VAR_LABELS[VAR_NAMES])) |>
  ggplot(aes(date, value)) + geom_line(colour = "#1f4e79") +
  facet_wrap(~variable, scales = "free_y") +
  labs(x = NULL, y = NULL, title = "Data used in the VAR",
       caption = "Source: FRED (INDPRO, UNRATE, CPIAUCSL, FEDFUNDS). IP and CPI are 100 x log levels.") +
  theme_minimal(base_size = 12)
ggsave(file.path(dir_fig, "01_data.png"), p, width = 8, height = 5, dpi = 150)
