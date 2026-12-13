# =====================================================================
# Replication code
# "When two stocks become the market: A regression discontinuity and 
#  causal forest analysis of AI chip spillovers in Korea"
#
# Running this script from top to bottom reproduces every table, figure
# and appendix exhibit in the paper.
#
# Folder layout (root set below):
#   data/EWY_fund.xls, data/IEMG_fund.xls   iShares fund files (Holdings and
#                                           Historical sheets), downloaded from
#                                           the ishares.com product pages
#   data/raw/        downloaded source data (SEC N-PORT filings, Yahoo prices)
#   data/derived/    intermediate data sets
#   output/tables, output/figures, output/appendix/tables, output/appendix/figures
#
# Data sources (all public, no registration):
#   - SEC EDGAR Form N-PORT holdings of EWY (iShares MSCI South Korea ETF,
#     MSCI Korea 25/50) and IEMG (iShares Core MSCI Emerging Markets ETF,
#     MSCI EM IMI)
#   - iShares fund files: current GICS sectors; daily NAV and shares outstanding
#   - Yahoo Finance: daily prices (quantmod) and industry classification (yfinance)
#
# SEC EDGAR asks automated requests to identify the requester. Before the
# first run, set an environment variable with your name and e-mail, e.g. in
# ~/.Renviron:   SEC_CONTACT=Firstname Lastname name@example.com
#
# Downloads are cached: delete data/raw and data/derived to rebuild from scratch.
#
# Required R packages:
#   install.packages(c("httr", "jsonlite", "xml2", "dplyr", "quantmod", "xts",
#                      "reticulate", "strucchange", "fixest", "grf", "rdrobust",
#                      "rddensity", "ggplot2"))
# R >= 4.2, dplyr >= 1.1. Python packages are installed automatically by reticulate.
# =====================================================================

suppressPackageStartupMessages({
  library(httr); library(jsonlite); library(xml2); library(dplyr)
  library(quantmod); library(xts); library(reticulate)
  library(strucchange); library(fixest); library(grf); library(rdrobust)
  library(ggplot2)
})

# ---------------------------------------------------------------------
# 0. Settings
# ---------------------------------------------------------------------
root <- "D:/KOSPI_final"

dirs <- list(
  data    = file.path(root, "data"),
  raw     = file.path(root, "data", "raw"),
  derived = file.path(root, "data", "derived"),
  tab     = file.path(root, "output", "tables"),
  fig     = file.path(root, "output", "figures"),
  app_tab = file.path(root, "output", "appendix", "tables"),
  app_fig = file.path(root, "output", "appendix", "figures"))
for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
for (d in c("nport", "yahoo")) dir.create(file.path(dirs$raw, d), showWarnings = FALSE)

start_date     <- as.Date("2019-01-02")   # sample start (N-PORT holdings are public from late 2019)
end_date       <- as.Date("2026-11-27")   # sample end
analysis_start <- as.Date("2023-01-02")   # window for the index decomposition (Section 4.1)
rally_start    <- as.Date("2025-01-02")   # start of the AI rally period
conc_start     <- as.Date("2025-06-01")   # concentration era for MSCI reviews
pre_rally_year <- "2024"                  # chips' pre-rally weight = 2024 average
chip_tickers   <- c("005930", "005935", "000660")   # Samsung common, Samsung preferred, SK Hynix
min_value_krw  <- 1e8                     # liquidity: median daily trading value >= KRW 100m
roll_n         <- 60                      # rolling window (trading days)

# Event study (Section 4.3)
es_pre <- c(-130, -11); es_post <- c(1, 120); es_n_ctrl <- 5; es_placebo_shift <- 250
n_perm <- 500                             # randomization-inference draws
# Regression discontinuity (Section 4.3)
min_days_beta <- 40; rd_band <- 0.03; ar_grid <- seq(-3, 3, by = 0.005); sticky_lookback <- 4
# Causal forest (Section 4.4)
max_forest_n <- 100000; n_trees <- 1000; min_node <- 100
# Persistence (Section 4.5)
lp_h <- 20

seed <- 20261130
set.seed(seed)
options(warn = 1, dplyr.summarise.inform = FALSE)
status <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)

# ---------------------------------------------------------------------
# Helpers: exhibits
# ---------------------------------------------------------------------
fmt_num <- function(v, digits) {
  if (!is.numeric(v)) return(ifelse(is.na(v), "", as.character(v)))
  intlike <- all(is.na(v) | abs(v - round(v)) < 1e-9)
  ifelse(is.na(v), "", formatC(v, format = "f", digits = if (intlike) 0 else digits, big.mark = ","))
}
tex_esc <- function(x) gsub("([&%_#$])", "\\\\\\1", x)

# Each call writes one CSV (one per panel). LaTeX is collected per table
# ("Table 3", "Table A1", ...) and written by write_tex_tables() at the end:
# one .tex file per table, panels stacked under a single caption.
tex_registry <- list()
table_captions <- c(
  "Table 1" = "Sample construction and summary statistics",
  "Table 3" = "Index weights, counterfactual volatility and structural breaks",
  "Table 4" = "Decomposing the rise in index variance",
  "Table 5" = "Concentration and the MSCI standard-index cutoff",
  "Table 6" = "MSCI standard membership and chip-shock exposure: regression discontinuity",
  "Table 7" = "Boundary crossings and chip-shock exposure: stacked event study",
  "Table 8" = "Heterogeneous transmission of the chip shock: causal forest")
fmt_col <- function(v, name, digits) {
  if (is.numeric(v) && grepl("p-value", name)) return(ifelse(is.na(v), "", ifelse(v < 0.001, "<0.001", formatC(v, format = "f", digits = 3))))
  fmt_num(v, digits)
}
save_table <- function(df, file, title, notes = NULL, digits = 3, dir = dirs$tab) {
  out <- as.data.frame(mapply(fmt_col, df, names(df), MoreArgs = list(digits = digits), SIMPLIFY = FALSE),
                       check.names = FALSE, stringsAsFactors = FALSE)
  names(out) <- names(df)
  write.csv(out, file.path(dir, paste0(file, ".csv")), row.names = FALSE)
  key <- sub("^(Table [0-9A-Z]+)[,.].*$", "\\1", title)
  panel <- if (grepl(", Panel", title)) sub("^Table [0-9A-Z]+, ", "", title) else NULL
  caption <- if (is.null(panel)) sub("^Table [0-9A-Z]+\\. ", "", title) else unname(table_captions[key])
  wide_text <- vapply(out, function(v) max(nchar(v), 0) > 45, logical(1))
  spec <- paste0(ifelse(wide_text, "p{0.55\\textwidth}", ifelse(seq_along(out) == 1, "l", "c")), collapse = "")
  rows <- apply(out, 1, function(r) paste(tex_esc(r), collapse = " & "))
  tab <- c(sprintf("\\begin{tabular}{%s}", spec), "\\toprule",
           paste0(paste(tex_esc(names(out)), collapse = " & "), " \\\\"), "\\midrule",
           paste0(rows, " \\\\"), "\\bottomrule", "\\end{tabular}")
  if (ncol(out) >= 5 && !any(wide_text)) tab <- c("\\resizebox{\\textwidth}{!}{%", tab, "}")
  entry <- list(dir = dir, caption = caption, panel = panel, tab = tab, notes = notes)
  tex_registry[[key]] <<- c(tex_registry[[key]], list(entry))
  invisible(out)
}
write_tex_tables <- function() {
  for (key in names(tex_registry)) {
    e <- tex_registry[[key]]
    body <- unlist(lapply(e, function(x) c(if (!is.null(x$panel)) sprintf("\\par\\medskip\\textit{%s}\\par\\smallskip", tex_esc(x$panel)), x$tab)))
    notes <- unlist(lapply(e, function(x) if (is.null(x$notes)) NULL else
      if (is.null(x$panel)) x$notes else paste0(sub("\\..*$", "", x$panel), ": ", x$notes)))
    tex <- c("\\begin{table}[!htbp]\\centering\\small", sprintf("\\caption{%s}", tex_esc(e[[1]]$caption)),
             sprintf("\\label{tab:%s}", gsub(" ", "", tolower(key))), body,
             if (length(notes)) sprintf("\\par\\vspace{3pt}\\parbox{\\textwidth}{\\footnotesize \\emph{Notes:} %s}", tex_esc(paste(notes, collapse = " "))),
             "\\end{table}")
    writeLines(tex, file.path(e[[1]]$dir, paste0(gsub(" ", "", key), ".tex")))
  }
}

stars <- function(p) ifelse(is.na(p), "", ifelse(p < 0.01, "***", ifelse(p < 0.05, "**", ifelse(p < 0.10, "*", ""))))
est_cell <- function(b, se, p, digits = 3) ifelse(is.na(b), "",
                                                  paste0(formatC(b, format = "f", digits = digits), stars(p), " (", formatC(se, format = "f", digits = digits), ")"))

# Regression table: rows = terms, columns = models, cells "estimate*** (se)"
reg_table <- function(models, terms = NULL, labels = NULL, digits = 3) {
  cts <- lapply(models, function(m) {
    ct <- if (inherits(m, "fixest")) coeftable(m) else summary(m)$coefficients
    data.frame(term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4])
  })
  if (is.null(terms)) terms <- unique(unlist(lapply(cts, `[[`, "term")))
  body <- data.frame(Variable = if (is.null(labels)) terms else unname(labels[terms]), check.names = FALSE)
  for (k in names(models)) {
    ct <- cts[[k]][match(terms, cts[[k]]$term), ]
    body[[k]] <- est_cell(ct$b, ct$se, ct$p, digits)
  }
  foot <- data.frame(Variable = c("Observations", "R-squared"), check.names = FALSE)
  for (k in names(models)) {
    m <- models[[k]]
    r2v <- if (inherits(m, "fixest")) unname(r2(m, "r2")) else summary(m)$r.squared
    foot[[k]] <- c(formatC(nobs(m), format = "d", big.mark = ","), formatC(r2v, format = "f", digits = 3))
  }
  rbind(body, foot)
}

theme_paper <- theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), plot.caption = element_text(hjust = 0))
pal <- c("#1F4E79", "#C0392B", "#7F8C8D", "#D4AC0D")
save_fig <- function(p, file, w = 8, h = 4.8, dir = dirs$fig) {
  ggsave(file.path(dir, paste0(file, ".png")), p, width = w, height = h, dpi = 600)
  ggsave(file.path(dir, paste0(file, ".pdf")), p, width = w, height = h)
}

# ---------------------------------------------------------------------
# Helpers: data
# ---------------------------------------------------------------------
# Korean ISIN -> exchange ticker. ISIN = KR7 + 5-digit base + class digit;
# class 0 = common (ticker ends 0), 1/2/3 = 1st/2nd/3rd preferred (ends 5/7/9).
isin_to_ticker <- function(isin) {
  code <- substr(isin, 4, 9); base <- substr(code, 1, 5); cls <- substr(code, 6, 6)
  map <- c("0" = "0", "1" = "5", "2" = "7", "3" = "9")
  ok <- grepl("^[0-9]{6}$", code) & cls %in% names(map)
  out <- code; out[ok] <- paste0(base[ok], map[cls[ok]]); out
}
pad_ticker <- function(t) { t <- trimws(t); ifelse(grepl("^[0-9]+$", t), formatC(suppressWarnings(as.integer(t)), width = 6, flag = "0"), t) }

xts_to_df <- function(x) data.frame(date = as.Date(index(x)), open = as.numeric(Op(x)), close = as.numeric(Cl(x)),
                                    adj = as.numeric(Ad(x)), volume = if (has.Vo(x)) as.numeric(Vo(x)) else NA_real_)

get_yahoo <- function(sym) {
  f <- file.path(dirs$raw, "yahoo", paste0(gsub("[^A-Za-z0-9.]", "_", sym), ".rds"))
  if (file.exists(f)) return(readRDS(f))
  x <- tryCatch(getSymbols(sym, src = "yahoo", from = start_date - 10, to = end_date + 1, auto.assign = FALSE),
                error = function(e) NULL)
  Sys.sleep(0.5)
  if (!is.null(x)) saveRDS(x, f)
  x
}

# =====================================================================
# 1. SEC N-PORT holdings of EWY and IEMG
# =====================================================================
f_hold <- file.path(dirs$derived, "holdings_korea.rds")
if (!file.exists(f_hold)) {
  status("Section 1: SEC N-PORT holdings")
  sec_contact <- Sys.getenv("SEC_CONTACT")
  if (sec_contact == "") stop("Set the SEC_CONTACT environment variable (name and e-mail) before downloading from SEC EDGAR.")
  sec_ua <- user_agent(sec_contact)
  sec_get <- function(url) {
    for (i in 1:3) {
      r <- tryCatch(GET(url, sec_ua, timeout(120)), error = function(e) NULL)
      Sys.sleep(0.2)
      if (!is.null(r) && status_code(r) == 200) return(content(r, as = "text", encoding = "UTF-8"))
      Sys.sleep(2 * i)
    }
    stop("SEC request failed: ", url)
  }
  mf <- fromJSON(sec_get("https://www.sec.gov/files/company_tickers_mf.json"))
  mf_df <- as.data.frame(mf$data, stringsAsFactors = FALSE); names(mf_df) <- mf$fields
  series <- mf_df %>% filter(symbol %in% c("EWY", "IEMG")) %>% distinct(symbol, .keep_all = TRUE)
  stopifnot(nrow(series) == 2)
  
  filings <- bind_rows(lapply(seq_len(nrow(series)), function(i) {
    txt <- sec_get(paste0("https://www.sec.gov/cgi-bin/browse-edgar?action=getcompany&CIK=", series$seriesId[i],
                          "&type=NPORT-P&dateb=&owner=include&count=100&output=atom"))
    m <- unique(regmatches(txt, gregexpr("Archives/edgar/data/[0-9]+/[0-9]{18}", txt))[[1]])
    data.frame(symbol = series$symbol[i], cik = sub("Archives/edgar/data/([0-9]+)/.*", "\\1", m), acc = sub(".*/", "", m))
  }))
  
  xt <- function(node, path) { x <- xml_find_first(node, path); if (inherits(x, "xml_missing")) NA_character_ else xml_text(x) }
  parsed <- lapply(seq_len(nrow(filings)), function(i) {
    f <- file.path(dirs$raw, "nport", paste0(filings$acc[i], ".xml"))
    if (!file.exists(f)) writeLines(sec_get(sprintf("https://www.sec.gov/Archives/edgar/data/%s/%s/primary_doc.xml",
                                                    filings$cik[i], filings$acc[i])), f, useBytes = TRUE)
    doc <- read_xml(f); xml_ns_strip(doc)
    meta <- data.frame(symbol = filings$symbol[i], acc = filings$acc[i],
                       rep_date = as.Date(xt(doc, ".//genInfo/repPdDate")),
                       net_assets = as.numeric(xt(doc, ".//fundInfo/netAssets")))
    if (is.na(meta$rep_date) || meta$rep_date < start_date - 120) return(NULL)
    inv <- xml_find_all(doc, ".//invstOrSecs/invstOrSec")
    h <- data.frame(symbol = meta$symbol, acc = meta$acc, rep_date = meta$rep_date,
                    name = xml_text(xml_find_first(inv, "./name")),
                    isin = xml_attr(xml_find_first(inv, ".//identifiers/isin"), "value"),
                    val_usd = as.numeric(xml_text(xml_find_first(inv, "./valUSD"))),
                    pct_val = as.numeric(xml_text(xml_find_first(inv, "./pctVal"))),
                    asset_cat = xml_text(xml_find_first(inv, "./assetCat")))
    list(meta = meta, holdings = h)
  })
  parsed <- Filter(Negate(is.null), parsed)
  fund_meta <- bind_rows(lapply(parsed, `[[`, "meta")) %>% arrange(symbol, rep_date, acc) %>%
    group_by(symbol, rep_date) %>% slice_tail(n = 1) %>% ungroup()          # latest filing if amended
  holdings_korea <- bind_rows(lapply(parsed, `[[`, "holdings")) %>%
    semi_join(fund_meta, by = c("symbol", "rep_date", "acc")) %>%
    filter(grepl("^KR7", isin), asset_cat %in% c("EC", "EP")) %>%        # Korean common and preferred equity
    mutate(ticker = isin_to_ticker(isin), is_pref = substr(isin, 9, 9) %in% c("1", "2", "3"))
  saveRDS(list(holdings_korea = holdings_korea, fund_meta = fund_meta), f_hold)
}
H <- readRDS(f_hold)
holdings_korea <- H$holdings_korea; fund_meta <- H$fund_meta

# =====================================================================
# 2. iShares fund files: current sectors and daily fund flows
# =====================================================================
status("Section 2: iShares fund files")
read_ss_sheet <- function(path, sheet) {
  txt <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  txt <- gsub("&(?!(amp|lt|gt|quot|apos|#[0-9]+|#x[0-9a-fA-F]+);)", "&amp;", txt, perl = TRUE)  # files contain bare "&"
  doc <- read_xml(txt); ns <- c(ss = "urn:schemas-microsoft-com:office:spreadsheet")
  ws <- xml_find_first(doc, sprintf("//ss:Worksheet[@ss:Name='%s']", sheet), ns)
  if (inherits(ws, "xml_missing")) return(NULL)
  lapply(xml_find_all(ws, ".//ss:Row", ns), function(r) {
    vapply(xml_find_all(r, "./ss:Cell", ns), function(c) {
      d <- xml_find_first(c, "./ss:Data", ns); if (inherits(d, "xml_missing")) "" else xml_text(d) }, character(1))
  })
}
ishares_sectors <- function(path) {
  rows <- read_ss_sheet(path, "Holdings")
  hdr_i <- which(vapply(rows, function(r) length(r) > 0 && r[1] == "Ticker", logical(1)))[1]
  hdr <- rows[[hdr_i]]; body <- rows[(hdr_i + 1):length(rows)]; body <- body[lengths(body) >= length(hdr) - 2]
  df <- as.data.frame(do.call(rbind, lapply(body, function(r) { length(r) <- length(hdr); r })), stringsAsFactors = FALSE)
  names(df) <- hdr
  df %>% filter(Location == "Korea (South)") %>% transmute(ticker = pad_ticker(Ticker), gics_sector = Sector)
}
ishares_flows <- function(path, fund) {
  body <- read_ss_sheet(path, "Historical")[-1]; body <- body[lengths(body) >= 4]
  data.frame(fund = fund,
             date = as.Date(vapply(body, `[`, "", 1), format = "%b %d, %Y"),
             nav = suppressWarnings(as.numeric(vapply(body, `[`, "", 2))),
             shares_out = suppressWarnings(as.numeric(vapply(body, `[`, "", 4)))) %>%
    filter(!is.na(date)) %>% arrange(date) %>%
    mutate(aum_usd = nav * shares_out, flow_pct = (shares_out - lag(shares_out)) * nav / lag(aum_usd))
}
xls <- c(EWY = file.path(dirs$data, "EWY_fund.xls"), IEMG = file.path(dirs$data, "IEMG_fund.xls"))
stopifnot(all(file.exists(xls)))
sec_src <- bind_rows(lapply(xls, ishares_sectors)) %>% distinct(ticker, .keep_all = TRUE)
fund_flows <- bind_rows(lapply(names(xls), function(k) ishares_flows(xls[[k]], k)))

# =====================================================================
# 3. Yahoo Finance prices
# =====================================================================
f_px <- file.path(dirs$derived, "yahoo_prices.rds")
if (!file.exists(f_px)) {
  status("Section 3: Yahoo prices")
  tick <- sort(unique(holdings_korea$ticker))
  px <- list(); ysym <- setNames(rep(NA_character_, length(tick)), tick)
  for (t in tick) for (sfx in c(".KS", ".KQ")) {
    x <- get_yahoo(paste0(t, sfx))
    if (!is.null(x) && nrow(x) > 20) { px[[t]] <- x; ysym[t] <- paste0(t, sfx); break }
  }
  global_syms <- c(kospi = "^KS11", kosdaq = "^KQ11", sox = "^SOX", micron = "MU", nvda = "NVDA",
                   tsm_adr = "TSM", sp500 = "^GSPC", usdkrw = "KRW=X", vix = "^VIX")
  G <- Filter(Negate(is.null), lapply(global_syms, get_yahoo))
  saveRDS(list(px = px, ysym = ysym, G = G), f_px)
}
PX <- readRDS(f_px); px <- PX$px; G <- PX$G
universe <- data.frame(ticker = names(PX$ysym), yahoo = unname(PX$ysym), stringsAsFactors = FALSE)

# =====================================================================
# 4. Yahoo industry classification (yfinance)
# =====================================================================
f_ind <- file.path(dirs$derived, "yahoo_industry.csv")
if (!file.exists(f_ind)) {
  status("Section 4: Yahoo industries")
  py_require("yfinance")
  py_run_string("
import yfinance as yf
def sector_industry(sym):
    try:
        info = yf.Ticker(sym).info or {}
        return [str(info.get('sector') or ''), str(info.get('industry') or '')]
    except Exception:
        return ['', '']
")
  u <- universe %>% filter(!is.na(yahoo))
  ind <- bind_rows(lapply(seq_len(nrow(u)), function(i) {
    si <- unlist(py$sector_industry(u$yahoo[i])); si[si == ""] <- NA_character_; Sys.sleep(0.6)
    data.frame(ticker = u$ticker[i], yahoo_sector = si[1], yahoo_industry = si[2])
  }))
  write.csv(ind, f_ind, row.names = FALSE)
}
yind <- read.csv(f_ind, colClasses = c(ticker = "character"))

# =====================================================================
# 5. Analysis panel
# =====================================================================
status("Section 5: analysis panel")
# 5.1 Korean trading calendar and daily stock returns
kospi <- xts_to_df(G$kospi)
kdates <- sort(kospi$date[!is.na(kospi$close) & kospi$date >= start_date - 5 & kospi$date <= end_date])
stock_df <- bind_rows(lapply(names(px), function(t) {
  d <- xts_to_df(px[[t]]); d <- d[d$date %in% kdates, ]; d <- d[order(d$date), ]
  d$ret <- d$adj / dplyr::lag(d$adj) - 1; d$ticker <- t; d
}))
stock_df$flag_halt  <- !is.na(stock_df$volume) & stock_df$volume == 0 & !is.na(stock_df$ret) & stock_df$ret == 0   # no trade: zero volume and unchanged price
stock_df$flag_limit <- !is.na(stock_df$ret) & abs(stock_df$ret) > 0.31     # beyond the +/-30% daily limit = data error
stock_df$ret[stock_df$flag_halt | stock_df$flag_limit] <- NA
stock_df$value_krw <- stock_df$close * stock_df$volume
stock_df <- stock_df %>% filter(date >= start_date)

# 5.2 MSCI segment membership (standard = held by EWY; small = held by IEMG only)
mem <- holdings_korea %>%
  group_by(symbol, rep_date) %>% mutate(w_sleeve = 100 * pct_val / sum(pct_val)) %>% ungroup() %>%
  group_by(rep_date, ticker) %>%
  summarise(name = first(name), is_pref = first(is_pref),
            in_std = any(symbol == "EWY"), in_imi = any(symbol == "IEMG"),
            w_ewy = sum(pct_val[symbol == "EWY"]), w_imi = sum(w_sleeve[symbol == "IEMG"]),
            val_imi_usd = sum(val_usd[symbol == "IEMG"]), .groups = "drop") %>%
  mutate(segment = ifelse(in_std, "standard", ifelse(in_imi, "small", "none")))
rep_dates <- sort(unique(mem$rep_date))
q_in_force <- function(d) {                       # latest filing strictly before d (NA before the first)
  k <- findInterval(d - 1, rep_dates); out <- as.Date(rep(NA_character_, length(d))); out[k > 0] <- rep_dates[k[k > 0]]; out
}
transitions <- expand.grid(ticker = unique(mem$ticker), rep_date = rep_dates, stringsAsFactors = FALSE) %>%
  left_join(mem %>% select(ticker, rep_date, segment), by = c("ticker", "rep_date")) %>%
  mutate(segment = ifelse(is.na(segment), "none", segment)) %>%
  arrange(ticker, rep_date) %>% group_by(ticker) %>% mutate(prev_segment = dplyr::lag(segment)) %>% ungroup() %>%
  filter(!is.na(prev_segment), segment != prev_segment) %>%
  mutate(event = case_when(prev_segment != "standard" & segment == "standard" ~ "added_to_standard",
                           prev_segment == "standard" & segment != "standard" ~ "removed_from_standard",
                           TRUE ~ "small_segment_change"))

# 5.3 Firm classification: unrelated = not a chipmaker, not a Samsung/SK
#     affiliate, not technology hardware (iShares GICS IT or a Yahoo
#     semiconductor / electronics-hardware industry), and sector or industry known.
harmonize_sector <- function(x) {
  k <- tolower(gsub("[^A-Za-z]", "", x))
  map <- c(healthcare = "Healthcare", financials = "Financial", financialservices = "Financial",
           consumerdiscretionary = "ConsumerCyclical", consumercyclical = "ConsumerCyclical",
           consumerstaples = "ConsumerDefensive", consumerdefensive = "ConsumerDefensive",
           materials = "Materials", basicmaterials = "Materials", industrials = "Industrials",
           communicationservices = "Communication", communication = "Communication",
           informationtechnology = "Technology", technology = "Technology", energy = "Energy",
           utilities = "Utilities", realestate = "RealEstate")
  out <- unname(map[k]); out[is.na(out) & !is.na(x)] <- x[is.na(out) & !is.na(x)]; out
}
hw_pattern <- paste("Semiconductor", "Electronic Component", "Computer Hardware", "Scientific & Technical Instruments",
                    "Communication Equipment", "Consumer Electronics", "Electronics & Computer Distribution", sep = "|")
flags <- mem %>% group_by(ticker) %>% summarise(name = last(name), .groups = "drop") %>%
  left_join(sec_src, by = "ticker") %>% left_join(yind, by = "ticker") %>%
  mutate(is_chip = ticker %in% chip_tickers,
         affiliate = grepl("^SAMSUNG", toupper(name)) | grepl("^SK", toupper(name)),
         semi_industry = !is.na(yahoo_industry) & grepl(hw_pattern, yahoo_industry),
         is_hw = (!is.na(gics_sector) & gics_sector == "Information Technology") | semi_industry,
         sector_missing = is.na(gics_sector) & is.na(yahoo_industry),
         sector_any = harmonize_sector(dplyr::coalesce(na_if(yahoo_sector, ""), na_if(gics_sector, ""))),
         unrelated = !is_chip & !affiliate & !is_hw & !sector_missing)
write.csv(flags, file.path(dirs$derived, "firm_classification.csv"), row.names = FALSE)

# 5.4 Global series aligned to the Seoul session they can affect: a US
#     (or FX) close on day d is assigned to the first Seoul session after d.
align_next_seoul <- function(df, value, type = c("ret", "logchg")) {
  type <- match.arg(type)
  df <- df[!is.na(df[[value]]), ]; df <- df[order(df$date), ]; v <- df[[value]]
  r <- if (type == "ret") v / dplyr::lag(v) - 1 else log(v / dplyr::lag(v))
  k <- findInterval(df$date, kdates) + 1; ok <- !is.na(r) & k <= length(kdates)
  out <- data.frame(date = kdates[k[ok]], r = r[ok])
  if (type == "ret") out %>% group_by(date) %>% summarise(r = prod(1 + r) - 1) else out %>% group_by(date) %>% summarise(r = sum(r))
}
factors <- data.frame(date = kdates[kdates >= start_date])
for (nm in c("sox", "micron", "nvda", "tsm_adr", "sp500", "usdkrw")) if (!is.null(G[[nm]])) {
  a <- align_next_seoul(xts_to_df(G[[nm]]), "adj", "ret"); names(a)[2] <- paste0(nm, "_ov")
  factors <- left_join(factors, a, by = "date")
}
a <- align_next_seoul(xts_to_df(G$vix), "close", "logchg"); names(a)[2] <- "vix_ov"
factors <- left_join(factors, a, by = "date")
for (nm in c("kospi", "kosdaq")) {
  d <- xts_to_df(G[[nm]]); d <- d[!is.na(d$close), ]; d <- d[order(d$date), ]
  d[[paste0(nm, "_ret")]] <- d$close / dplyr::lag(d$close) - 1
  factors <- left_join(factors, d[, c("date", paste0(nm, "_ret"))], by = "date")
}
gv <- intersect(c("sox_ov", "micron_ov", "nvda_ov", "tsm_adr_ov", "sp500_ov", "usdkrw_ov", "vix_ov"), names(factors))

# 5.5 Chip return (IMI-weighted Samsung common + preferred and SK Hynix) and
#     the Korea-specific chip shock (residual on overnight global news)
stock_df$rep_date <- q_in_force(stock_df$date)
chip <- stock_df %>% filter(ticker %in% chip_tickers) %>%
  left_join(mem %>% select(rep_date, ticker, w_imi), by = c("rep_date", "ticker")) %>%
  filter(!is.na(ret), !is.na(w_imi)) %>%
  group_by(date) %>% summarise(chip_ret = sum(w_imi * ret) / sum(w_imi), .groups = "drop")
factors <- left_join(factors, chip, by = "date")
shock_fit <- lm(as.formula(paste("chip_ret ~", paste(gv, collapse = " + "))), data = factors, na.action = na.exclude)
factors$chip_global_part <- fitted(shock_fit)
factors$chip_shock <- residuals(shock_fit)

# 5.6 Stock-day panel
panel <- stock_df %>%
  left_join(mem %>% select(rep_date, ticker, segment, in_std, in_imi, w_ewy, w_imi, val_imi_usd), by = c("rep_date", "ticker")) %>%
  mutate(segment = ifelse(is.na(segment), "none", segment), size_proxy = log(val_imi_usd)) %>%
  left_join(flags %>% select(ticker, sector_any, unrelated), by = "ticker") %>%
  left_join(factors %>% select(date, chip_ret, chip_shock, chip_global_part), by = "date")
saveRDS(panel, file.path(dirs$derived, "panel_daily.rds"))

# 5.7 Common samples and controls
strict_set <- flags$ticker[flags$unrelated]
loose_set  <- flags$ticker[!flags$is_chip & !flags$affiliate & !flags$is_hw]
med_val <- panel %>% group_by(ticker) %>% summarise(m = median(value_krw, na.rm = TRUE))
liquid_set <- function(thr) med_val$ticker[!is.na(med_val$m) & med_val$m >= thr]
mkt_perp <- factors %>% filter(!is.na(kospi_ret), !is.na(chip_shock))
mkt_perp$mkt_x <- resid(lm(kospi_ret ~ chip_shock, data = mkt_perp))       # KOSPI with the chip shock removed

# =====================================================================
# 6. Section 4.1: concentration and index volatility
#    MSCI Korea IMI replica: IEMG sleeve weights, drifted daily with prices.
# =====================================================================
status("Section 6: index decomposition")
# Weights are holdings: every member of the filing in force is kept on every
# Seoul trading day; a missing return counts as zero for the price drift.
grid <- data.frame(date = kdates[kdates >= start_date]) %>% mutate(rep_date = q_in_force(date)) %>% filter(!is.na(rep_date)) %>%
  inner_join(mem %>% filter(w_imi > 0) %>% select(rep_date, ticker, w_imi), by = "rep_date", relationship = "many-to-many") %>%
  left_join(stock_df %>% select(ticker, date, ret), by = c("ticker", "date"))
w_daily <- grid %>% arrange(ticker, date) %>% group_by(rep_date, ticker) %>%
  mutate(r0 = ifelse(is.na(ret), 0, ret), w_raw = w_imi * dplyr::lag(cumprod(1 + r0), default = 1)) %>%
  ungroup() %>% group_by(date) %>% mutate(w = w_raw / sum(w_raw)) %>% ungroup()
idx_all <- w_daily %>% group_by(date) %>%
  summarise(w_chip = sum(w[ticker %in% chip_tickers]),
            r_chip = sum((w * ret)[ticker %in% chip_tickers & !is.na(ret)]) / sum(w[ticker %in% chip_tickers & !is.na(ret)]),
            r_rest = sum((w * ret)[!ticker %in% chip_tickers & !is.na(ret)]) / sum(w[!ticker %in% chip_tickers & !is.na(ret)]),
            r_index = sum((w * ret)[!is.na(ret)]) / sum(w[!is.na(ret)]), .groups = "drop") %>%
  filter(is.finite(r_chip), is.finite(r_rest)) %>%
  left_join(factors %>% select(date, kospi_ret, all_of(gv)), by = "date") %>% arrange(date)
idx <- idx_all %>% filter(date >= analysis_start)

w_chip_pre <- mean(idx$w_chip[format(idx$date, "%Y") == pre_rally_year])
idx <- idx %>% mutate(r_obs = w_chip * r_chip + (1 - w_chip) * r_rest,
                      r_frozen = w_chip_pre * r_chip + (1 - w_chip_pre) * r_rest, r_exchip = r_rest)

bp <- function(r, label) {
  ok <- !is.na(r); y <- r[ok]^2; d <- idx$date[ok]
  b1 <- breakpoints(y ~ 1, breaks = 1); bf <- breakpoints(y ~ 1)
  nb <- if (all(is.na(bf$breakpoints))) 0 else length(bf$breakpoints)
  data.frame(Series = label, `Single break` = as.character(d[b1$breakpoints]), `Breaks (BIC)` = nb,
             `All BIC break dates` = if (nb == 0) "" else paste(as.character(d[bf$breakpoints]), collapse = "; "),
             check.names = FALSE)
}
T3c <- bind_rows(bp(idx$r_obs, "Observed index"), bp(idx$r_frozen, "Chips frozen at pre-rally weight"),
                 bp(idx$r_exchip, "Chips excluded"), bp(idx$kospi_ret, "KOSPI"), bp(idx$r_chip, "Chip block"))
brk <- as.Date(T3c$`Single break`[1])
if (brk <= rally_start) {
  ab <- as.Date(strsplit(T3c$`All BIC break dates`[1], "; ")[[1]]); brk <- min(ab[ab > rally_start])
}
period_of <- function(d) factor(ifelse(d < rally_start, "Pre-rally", ifelse(d <= brk, "Rally", "Post-break")),
                                levels = c("Pre-rally", "Rally", "Post-break"))
idx$period <- period_of(idx$date)
ann_vol <- function(x) sd(x, na.rm = TRUE) * sqrt(252)

# Table 3 -- Panel A: chip weights at selected filings
wq <- mem %>% group_by(rep_date) %>%
  summarise(`Samsung common` = sum(w_imi[ticker == "005930"]), `Samsung preferred` = sum(w_imi[ticker == "005935"]),
            `SK Hynix` = sum(w_imi[ticker == "000660"]), `Chips, uncapped IMI` = sum(w_imi[ticker %in% chip_tickers]),
            `Chips, uncapped standard` = 100 * sum(w_imi[ticker %in% chip_tickers & segment == "standard"]) / sum(w_imi[segment == "standard"]),
            `Chips, capped EWY` = sum(w_ewy[ticker %in% chip_tickers]), `Standard members` = sum(in_std)) %>%
  mutate(`Cap wedge` = `Chips, uncapped standard` - `Chips, capped EWY`)
sel <- wq$rep_date[format(wq$rep_date, "%m") == "11" | wq$rep_date >= as.Date("2026-01-01")]
save_table(wq %>% filter(rep_date %in% sel) %>% rename(Filing = rep_date) %>% mutate(Filing = as.character(Filing)),
           "Table3_PanelA_chip_weights", "Table 3, Panel A. Index weights of Samsung Electronics and SK Hynix (%)",
           "Weights from SEC Form N-PORT holdings. Uncapped IMI: share of IEMG's Korean sleeve (MSCI Korea IMI). Uncapped standard: same, restricted to standard-segment stocks. Capped EWY: weight in EWY (MSCI Korea 25/50). Cap wedge = uncapped standard minus capped EWY.", 1)
T3b <- idx %>% group_by(period) %>%
  summarise(Days = n(), `Mean chip weight` = mean(w_chip), Observed = ann_vol(r_obs), `Chips frozen` = ann_vol(r_frozen),
            `Chips excluded` = ann_vol(r_exchip), `Chip block` = ann_vol(r_chip), `Rest of market` = ann_vol(r_rest),
            `Corr(chip, rest)` = cor(r_chip, r_rest, use = "complete.obs")) %>%
  mutate(`Weight effect (% of observed vol.)` = 100 * (Observed - `Chips frozen`) / Observed) %>% rename(Period = period)
save_table(T3b, "Table3_PanelB_counterfactual_volatility", "Table 3, Panel B. Annualized volatility of observed and counterfactual indices",
           sprintf("Observed: MSCI Korea IMI replica. Chips frozen: chip weight fixed at its %s average (%.3f). Chips excluded: rest-of-market index. Realized returns are held fixed. Periods: pre-rally (2023-2024), rally (2025 to the break), post-break.", pre_rally_year, w_chip_pre))
save_table(T3c, "Table3_PanelC_break_dates", "Table 3, Panel C. Structural breaks in squared daily returns",
           "Bai-Perron tests on squared returns, 2023-2026: a single break, and the number and dates of breaks selected by BIC.")

# Table 4 -- Panel A: exact Shapley decomposition of the change in index variance
V <- function(p) with(as.list(p), w^2 * sc^2 + (1 - w)^2 * sn^2 + 2 * w * (1 - w) * rho * sc * sn)
perms <- function(v) if (length(v) == 1) list(v) else
  do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
shapley <- function(p0, p1) {
  k <- names(p0); out <- setNames(numeric(length(k)), k); P <- perms(k)
  for (ord in P) { cur <- p0; for (j in ord) { b <- V(cur); cur[j] <- p1[j]; out[j] <- out[j] + V(cur) - b } }
  out / length(P)
}
pp <- lapply(levels(idx$period), function(per) { d <- idx[idx$period == per, ]
c(w = mean(d$w_chip), sc = sd(d$r_chip), sn = sd(d$r_rest), rho = cor(d$r_chip, d$r_rest, use = "complete.obs")) })
names(pp) <- levels(idx$period)
shap_row <- function(a, b) {
  s <- shapley(pp[[a]], pp[[b]]); dV <- V(pp[[b]]) - V(pp[[a]])
  data.frame(Change = paste(a, "to", b), `Variance from (x100)` = 100 * 252 * V(pp[[a]]), `Variance to (x100)` = 100 * 252 * V(pp[[b]]),
             `Weight (%)` = 100 * s[["w"]] / dV, `Chip volatility (%)` = 100 * s[["sc"]] / dV,
             `Rest-of-market volatility (%)` = 100 * s[["sn"]] / dV, `Correlation (%)` = 100 * s[["rho"]] / dV, check.names = FALSE)
}
T4a <- bind_rows(shap_row("Pre-rally", "Rally"), shap_row("Rally", "Post-break"), shap_row("Pre-rally", "Post-break"))
save_table(T4a, "Table4_PanelA_shapley", "Table 4, Panel A. Shapley decomposition of the change in annualized index variance",
           "Annualized index variance (x100). Index variance = w^2 sc^2 + (1-w)^2 sn^2 + 2w(1-w) rho sc sn, with w the chip weight, sc and sn the chip and rest-of-market volatilities and rho their correlation. Contributions average over all 24 orderings and sum to 100%.", 2)
# Panel B: variance by source (Campbell et al. 2001 spirit)
cc <- complete.cases(idx[, c("r_chip", "r_rest", gv)])
fit_c <- lm(as.formula(paste("r_chip ~", paste(gv, collapse = "+"))), data = idx[cc, ])
fit_r <- lm(as.formula(paste("r_rest ~", paste(gv, collapse = "+"))), data = idx[cc, ])
d4 <- idx[cc, ] %>% mutate(a1 = w_chip * fitted(fit_c), a2 = w_chip * resid(fit_c),
                           a3 = (1 - w_chip) * fitted(fit_r), a4 = (1 - w_chip) * resid(fit_r), s = a1 + a2 + a3 + a4)
T4b <- d4 %>% group_by(period) %>%
  summarise(`Index variance (ann., x100)` = 100 * 252 * var(s), `Global semiconductor news via chips` = cov(a1, s) / var(s),
            `Korea-specific chip shock` = cov(a2, s) / var(s), `Global news via rest of market` = cov(a3, s) / var(s),
            `Rest of market, local` = cov(a4, s) / var(s)) %>% rename(Period = period)
save_table(T4b, "Table4_PanelB_variance_by_source", "Table 4, Panel B. Shares of index variance by source",
           "Chip and rest-of-market returns are split into a part explained by overnight global news (US semiconductor stocks, S&P 500, KRW/USD, VIX) and a local residual. Share of component x = Cov(x, index)/Var(index); shares sum to one.")

# Figure 1: chip weights; Figure 2: rolling volatility
f1 <- bind_rows(
  data.frame(date = idx_all$date, value = 100 * idx_all$w_chip, series = "Uncapped MSCI Korea IMI (daily)"),
  data.frame(date = wq$rep_date, value = wq$`Chips, uncapped standard`, series = "Uncapped standard index (quarterly filings)"),
  data.frame(date = wq$rep_date, value = wq$`Chips, capped EWY`, series = "Capped EWY (quarterly filings)")) %>%
  mutate(series = factor(series, levels = c("Uncapped MSCI Korea IMI (daily)", "Uncapped standard index (quarterly filings)", "Capped EWY (quarterly filings)")))
p1 <- ggplot(f1, aes(date, value, colour = series, linetype = series)) + geom_line() +
  geom_point(data = subset(f1, grepl("quarterly", series)), size = 1.2) +
  scale_colour_manual(values = pal[c(3, 1, 2)]) + scale_linetype_manual(values = c("solid", "dashed", "solid")) +
  labs(x = NULL, y = "Samsung Electronics + SK Hynix weight (%)", colour = NULL, linetype = NULL) + theme_paper
save_fig(p1, "Figure1_chip_weights")
roll_vol <- function(x) sapply(seq_along(x), function(i) if (i < roll_n) NA else sd(x[(i - roll_n + 1):i], na.rm = TRUE) * sqrt(252))
f2 <- bind_rows(data.frame(date = idx$date, v = roll_vol(idx$r_obs), s = "Observed"),
                data.frame(date = idx$date, v = roll_vol(idx$r_frozen), s = "Chips frozen at pre-rally weight"),
                data.frame(date = idx$date, v = roll_vol(idx$r_exchip), s = "Chips excluded"))
f2$s <- factor(f2$s, levels = c("Observed", "Chips frozen at pre-rally weight", "Chips excluded"))
p2 <- ggplot(f2, aes(date, v, colour = s)) + geom_line(na.rm = TRUE) + geom_vline(xintercept = brk, linetype = "dashed") +
  scale_colour_manual(values = pal[c(1, 2, 3)]) +
  labs(x = NULL, y = "Rolling 60-day annualized volatility", colour = NULL) + theme_paper
save_fig(p2, "Figure2_counterfactual_volatility")

# Appendix A, Figure A1: replica vs KOSPI; Appendix B: variance share and alternative pre-rally weights
ok_k <- !is.na(idx$kospi_ret)
fa1 <- bind_rows(data.frame(date = idx$date[ok_k], v = cumprod(1 + idx$r_index[ok_k]), s = "MSCI Korea IMI replica"),
                 data.frame(date = idx$date[ok_k], v = cumprod(1 + idx$kospi_ret[ok_k]), s = "KOSPI"))
val_cor <- cor(idx$r_index, idx$kospi_ret, use = "complete.obs")
pa1 <- ggplot(fa1, aes(date, v, colour = s)) + geom_line() + scale_colour_manual(values = pal[1:2]) +
  labs(x = NULL, y = "Cumulative gross return", colour = NULL,
       caption = sprintf("Correlation of daily returns = %.3f. Replica: total return (adjusted prices), free-float weights. KOSPI: price index.", val_cor)) + theme_paper
save_fig(pa1, "FigureA1_replica_validation", dir = dirs$app_fig)
idx$chip_var_share <- sapply(seq_len(nrow(idx)), function(i) {
  if (i < roll_n) return(NA_real_); s <- (i - roll_n + 1):i
  cov(idx$w_chip[s] * idx$r_chip[s], idx$r_obs[s], use = "complete.obs") / var(idx$r_obs[s], na.rm = TRUE) })
fb1 <- bind_rows(data.frame(date = idx$date, v = idx$chip_var_share, s = "Chips' share of index variance (60-day)"),
                 data.frame(date = idx$date, v = idx$w_chip, s = "Chips' index weight"))
pb1 <- ggplot(fb1, aes(date, v, colour = s)) + geom_line(na.rm = TRUE) + scale_colour_manual(values = pal[1:2]) +
  labs(x = NULL, y = "Share", colour = NULL) + theme_paper
save_fig(pb1, "FigureB1_variance_share_vs_weight", dir = dirs$app_fig)
alt_w <- c(`2024 average (baseline)` = w_chip_pre,
           `2023-2024 average` = mean(idx$w_chip[format(idx$date, "%Y") %in% c("2023", "2024")]),
           `First trading day of 2025` = idx$w_chip[idx$date >= rally_start][1])
TB1 <- bind_rows(lapply(names(alt_w), function(k) idx %>% group_by(period) %>%
                          summarise(`Pre-rally weight` = alt_w[[k]], `Frozen-weight volatility` = ann_vol(alt_w[[k]] * r_chip + (1 - alt_w[[k]]) * r_rest),
                                    `Observed volatility` = ann_vol(r_obs)) %>% mutate(Definition = k, .before = 1))) %>% rename(Period = period)
save_table(TB1, "TableB1_alternative_prerally_weights", "Table B1. Counterfactual volatility under alternative pre-rally chip weights",
           "Annualized volatility of the frozen-weight index for three definitions of the pre-rally chip weight.", dir = dirs$app_tab)

# =====================================================================
# 7. Section 4.2: concentration and the MSCI standard cutoff
# =====================================================================
status("Section 7: MSCI cutoff")
rdq <- mem %>% filter(in_imi) %>% group_by(rep_date) %>% arrange(desc(w_imi), .by_group = TRUE) %>%
  mutate(rank = row_number(), cumcov = cumsum(w_imi) / sum(w_imi)) %>%
  group_modify(~ { cand <- sort(unique(.x$cumcov)); err <- sapply(cand, function(c) sum((.x$cumcov <= c) != .x$in_std))
  .x %>% mutate(c_star = cand[which.min(err)]) }) %>% ungroup()
cut_q <- rdq %>% group_by(rep_date) %>%
  summarise(n_standard = sum(in_std), cutoff_coverage = first(c_star), cutoff_rank = max(rank[cumcov <= first(c_star)]),
            chip_weight = sum(w_imi[ticker %in% chip_tickers]))
ext1 <- lm(cutoff_rank ~ chip_weight, data = cut_q)
ext2 <- lm(n_standard ~ chip_weight, data = cut_q)
save_table(reg_table(list(`Cutoff rank` = ext1, `Standard members` = ext2),
                     labels = c(`(Intercept)` = "Constant", chip_weight = "Chip weight (%)")),
           "Table5_PanelA_cutoff_regressions", "Table 5, Panel A. Chip weight and the MSCI standard-index cutoff",
           "One observation per quarterly filing (2019-2026). Cutoff rank: number of stocks, ranked by weight, needed to reach the coverage level separating standard from small-cap members. Standard errors in parentheses; *** p<0.01, ** p<0.05, * p<0.10.")
era_of <- function(d) ifelse(d >= conc_start, "Concentration era (reviews from Jun-2025)", "Before Jun-2025")
T5b <- transitions %>% filter(event %in% c("added_to_standard", "removed_from_standard")) %>%
  mutate(Era = era_of(rep_date), unrelated = ticker %in% strict_set) %>%
  group_by(Era) %>%
  summarise(Reviews = n_distinct(rep_date), Additions = sum(event == "added_to_standard"), Removals = sum(event == "removed_from_standard"),
            `Additions, unrelated firms` = sum(event == "added_to_standard" & unrelated),
            `Removals, unrelated firms` = sum(event == "removed_from_standard" & unrelated))
save_table(T5b, "Table5_PanelB_boundary_crossings", "Table 5, Panel B. Additions to and removals from the MSCI Korea standard index",
           "Crossings between consecutive quarterly filings. Unrelated firms exclude the chipmakers, Samsung and SK group affiliates and technology-hardware firms.")
cut_q <- cut_q %>% mutate(era = ifelse(rep_date >= conc_start, "Reviews from Jun-2025", "Earlier reviews"),
                          lab = ifelse(rep_date >= conc_start, format(rep_date, "%b %Y"), ""))
p3 <- ggplot(cut_q, aes(chip_weight, cutoff_rank)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = pal[3], fill = pal[3], alpha = 0.15) +
  geom_point(aes(colour = era), size = 2.2) + geom_text(aes(label = lab), size = 3, vjust = -0.9, colour = pal[2]) +
  scale_colour_manual(values = pal[c(1, 2)]) +
  labs(x = "Samsung Electronics + SK Hynix weight in MSCI Korea IMI (%)", y = "Stocks needed to reach the standard cutoff", colour = NULL,
       caption = sprintf("One point per quarterly filing, 2019-2026. Line: OLS fit (slope %.2f, Table 5).", coef(ext1)[2])) + theme_paper
save_fig(p3, "Figure3_cutoff_vs_chip_weight")

# =====================================================================
# 8. Section 4.3a: fuzzy regression discontinuity at the MSCI cutoff
#    Pre-specified: outcome = next-quarter chip-shock beta, covariate =
#    previous-quarter beta, local linear, triangular kernel, MSE-optimal
#    bandwidth, robust bias-corrected inference, clustered by stock.
# =====================================================================
status("Section 8: regression discontinuity")
fml_q <- as.formula(paste("ret ~ chip_shock +", paste(gv, collapse = " + ")))
qb <- panel %>% filter(!is.na(rep_date), !is.na(ret), !is.na(chip_shock)) %>%
  select(ticker, date, rep_date, ret, chip_shock) %>%
  inner_join(factors %>% select(date, all_of(gv)), by = "date") %>% filter(complete.cases(across(all_of(gv)))) %>%
  group_by(ticker, rep_date) %>% filter(n() >= min_days_beta) %>%
  summarise(beta = unname(coef(lm(fml_q, data = pick(everything())))["chip_shock"]), .groups = "drop")
reps <- sort(unique(mem$rep_date))
hist <- expand.grid(ticker = unique(mem$ticker), rep_date = reps, stringsAsFactors = FALSE) %>%
  left_join(mem %>% select(ticker, rep_date, in_std), by = c("ticker", "rep_date")) %>%
  mutate(in_std = !is.na(in_std) & in_std) %>% arrange(ticker, rep_date) %>% group_by(ticker) %>%
  mutate(recent_std = { s <- as.integer(in_std); r <- integer(length(s))
  for (i in seq_along(s)) r[i] <- as.integer(i > 1 && any(s[max(1, i - sticky_lookback):(i - 1)] == 1)); r },
  ever_std_before = as.integer(dplyr::lag(cummax(as.integer(in_std)), default = 0L))) %>%
  ungroup() %>% select(ticker, rep_date, recent_std, ever_std_before)
rdd <- rdq %>%
  mutate(x = c_star - cumcov, x85 = 0.85 - cumcov, below = as.integer(x >= 0), treat = as.integer(in_std),
         rep_prev = reps[ifelse(match(rep_date, reps) > 1, match(rep_date, reps) - 1, NA)]) %>%
  filter(ticker %in% strict_set, ticker %in% liquid_set(min_value_krw)) %>%
  left_join(qb %>% select(ticker, rep_date, beta_next = beta), by = c("ticker", "rep_date")) %>%
  left_join(qb %>% select(ticker, rep_prev = rep_date, beta_prev = beta), by = c("ticker", "rep_prev")) %>%
  left_join(hist, by = c("ticker", "rep_date")) %>%
  mutate(d_beta = beta_next - beta_prev, cl = as.integer(factor(ticker)), era = era_of(rep_date),
         recently_removed = as.integer(treat == 0 & recent_std == 1), ever_removed = as.integer(treat == 0 & ever_std_before == 1)) %>%
  filter(!is.na(beta_next))

rd_row <- function(label, dat, y = "beta_next", xv = "x", fuzzy = TRUE, covs = TRUE, h = NULL, donut = 0) {
  dd <- dat %>% filter(!is.na(.data[[y]]), abs(.data[[xv]]) >= donut)
  if (covs) dd <- dd %>% filter(!is.na(beta_prev))
  args <- list(y = dd[[y]], x = dd[[xv]], c = 0, kernel = "triangular", cluster = dd$cl, vce = "hc1")
  if (fuzzy) args$fuzzy <- dd$treat
  if (covs) args$covs <- dd$beta_prev
  if (!is.null(h)) args$h <- h else args$bwselect <- "mserd"
  r <- tryCatch(do.call(rdrobust, args), error = function(e) { warning(label, ": ", conditionMessage(e)); NULL })
  if (is.null(r)) return(data.frame(Specification = label, Estimate = NA_real_, check.names = FALSE))
  data.frame(Specification = label, Estimate = r$coef[1, 1], `Conv. SE` = r$se[1, 1],
             `Robust 95% CI, lower` = r$ci[3, 1], `Robust 95% CI, upper` = r$ci[3, 2], `Robust p-value` = r$pv[3, 1],
             Bandwidth = r$bws[1, 1], `Effective N` = sum(r$N_h), check.names = FALSE)
}
rd_main <- rd_row("Fuzzy RD (main)", rdd)
h0 <- rd_main$Bandwidth
T6a <- bind_rows(rd_row("First stage: membership", rdd, "treat", fuzzy = FALSE, covs = FALSE),
                 rd_row("Reduced form: next-quarter beta", rdd, fuzzy = FALSE), rd_main)
T6b <- bind_rows(rd_row("No covariate", rdd, covs = FALSE), rd_row("Half bandwidth", rdd, h = h0 / 2),
                 rd_row("Double bandwidth", rdd, h = h0 * 2), rd_row("Donut (|x| >= 0.005)", rdd, donut = 0.005),
                 rd_row("Outcome: change in beta", rdd, "d_beta", covs = FALSE),
                 rd_row("Nominal 85% coverage cutoff", rdd, xv = "x85"),
                 rd_row("Placebo outcome: previous-quarter beta", rdd, "beta_prev", covs = FALSE))
band <- rdd %>% filter(abs(x) <= rd_band, !is.na(beta_prev)) %>% mutate(x_below = x * below)
ar_set <- function(dat, label) {
  p <- sapply(ar_grid, function(b0) { dat$y0 <- dat$beta_next - b0 * dat$treat
  coeftable(feols(y0 ~ below + x + x_below + beta_prev | rep_date, dat, cluster = ~ ticker, notes = FALSE))["below", 4] })
  inside <- ar_grid[p >= 0.05]
  iv <- feols(beta_next ~ x + x_below + beta_prev | rep_date | treat ~ below, dat, cluster = ~ ticker)
  ct <- coeftable(iv)["fit_treat", ]
  data.frame(Sample = label, Observations = nrow(dat), `2SLS estimate` = ct[1], `2SLS SE` = ct[2],
             `First-stage F` = sprintf("%.1f", fitstat(iv, "ivf")[[1]]$stat),
             `AR 95% set, lower` = if (length(inside)) min(inside) else NA, `AR 95% set, upper` = if (length(inside)) max(inside) else NA,
             `Set bounded` = ifelse(length(inside) > 0 && min(inside) > min(ar_grid) && max(inside) < max(ar_grid), "Yes", "No"),
             check.names = FALSE, row.names = NULL)
}
T6c <- bind_rows(ar_set(band, "All reviews"), ar_set(band %>% filter(era == "Before Jun-2025"), "Before Jun-2025"),
                 ar_set(band %>% filter(era != "Before Jun-2025"), "Concentration era"))
rd_note <- "Firm-quarters of unrelated, liquid stocks in MSCI Korea IMI, 2019-2026. Running variable: estimated cutoff coverage minus the firm's cumulative coverage (positive = standard side). Outcome: chip-shock beta over the following quarter; covariate: previous-quarter beta. Local linear, triangular kernel, MSE-optimal bandwidth; robust bias-corrected confidence intervals; clustered by stock."
save_table(T6a, "Table6_PanelA_rd_main", "Table 6, Panel A. MSCI standard membership and chip-shock exposure: fuzzy regression discontinuity", rd_note)
save_table(T6b, "Table6_PanelB_rd_robustness", "Table 6, Panel B. Regression discontinuity: robustness and placebo",
           "Specifications fixed before estimation. The nominal 85% cutoff ignores MSCI's buffer rules and has a weak first stage.")
save_table(T6c, "Table6_PanelC_anderson_rubin", "Table 6, Panel C. Parametric 2SLS and Anderson-Rubin confidence sets",
           sprintf("Firm-quarters within +/-%.0f percentage points of the cutoff; linear running-variable controls on each side, previous-quarter beta and filing fixed effects; clustered by stock. Anderson-Rubin sets are valid under weak instruments.", 100 * rd_band))

rd_bins <- rdd %>% filter(abs(x) <= 0.08) %>% mutate(bin = floor(x / 0.005) * 0.005 + 0.0025) %>%
  group_by(bin) %>% summarise(beta_bin = mean(beta_next), member_bin = mean(treat), n = n())
rd_long <- bind_rows(data.frame(bin = rd_bins$bin, value = rd_bins$member_bin, n = rd_bins$n, panel = "A. Share in standard index"),
                     data.frame(bin = rd_bins$bin, value = rd_bins$beta_bin, n = rd_bins$n, panel = "B. Chip-shock beta, next quarter")) %>%
  mutate(side = bin > 0)
p4 <- ggplot(rd_long, aes(bin, value)) + geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(aes(size = n), colour = pal[1], alpha = 0.8) +
  geom_smooth(aes(group = side), method = "lm", formula = y ~ x, se = FALSE, colour = pal[3]) +
  facet_wrap(~ panel, scales = "free_y") +
  labs(x = "Distance to MSCI standard cutoff (coverage; right = standard side)", y = NULL, size = "Firm-quarters") + theme_paper
save_fig(p4, "Figure4_rd_cutoff", w = 9.5)

# Appendix E: density test and exploratory sticky-recognition tests
dens <- rddensity::rddensity(X = rdd$x, c = 0)
TE1 <- bind_rows(
  data.frame(Specification = "Density test (Cattaneo, Jansson and Ma), p-value", Estimate = dens$test$p_jk, check.names = FALSE),
  rd_row("EXPLORATORY: drop recently removed firms (previous 4 filings), small side", rdd %>% filter(!(x < 0 & recently_removed == 1))),
  rd_row("EXPLORATORY: drop ever-removed firms, small side", rdd %>% filter(!(x < 0 & ever_removed == 1))))
save_table(TE1, "TableE1_rd_density_and_exploratory", "Table E1. Regression discontinuity: density test and exploratory specifications",
           "The exploratory specifications were added after the main results and test whether recently removed members, which may retain investor recognition, attenuate the discontinuity.", dir = dirs$app_tab)
small_band <- rdd %>% filter(x < 0, abs(x) <= rd_band, treat == 0)
TE2 <- reg_table(list(`Recently removed` = feols(beta_next ~ recently_removed + x | rep_date, small_band, cluster = ~ ticker),
                      `Ever removed` = feols(beta_next ~ ever_removed + x | rep_date, small_band, cluster = ~ ticker)),
                 terms = c("recently_removed", "ever_removed", "x"),
                 labels = c(recently_removed = "Recently removed (previous 4 filings)", ever_removed = "Ever removed", x = "Running variable"))
save_table(TE2, "TableE2_removed_vs_never_members", "Table E2. EXPLORATORY: chip-shock beta of removed firms vs never-members just below the cutoff",
           sprintf("Small-cap firm-quarters within %.0f percentage points below the cutoff. Filing fixed effects; standard errors clustered by stock; *** p<0.01, ** p<0.05, * p<0.10.", 100 * rd_band), dir = dirs$app_tab)
pe1 <- ggplot(rdd %>% filter(abs(x) <= 0.15), aes(x)) + geom_histogram(binwidth = 0.005, fill = pal[1], colour = "white") +
  geom_vline(xintercept = 0, linetype = "dashed") + labs(x = "Distance to MSCI standard cutoff", y = "Firm-quarters") + theme_paper
save_fig(pe1, "FigureE1_running_variable_density", dir = dirs$app_fig)

# =====================================================================
# 9. Section 4.3b: boundary-crossing event study
#    Treated: unrelated stocks added to / removed from the standard index.
#    Controls: 5 non-crossers of the same prior segment closest in size.
#    ret = a[unit x cohort] + b[unit x cohort] * shock + DELTA * shock x post x treated + FE[date x cohort]
# =====================================================================
status("Section 9: event study")
seg_all <- panel %>% distinct(rep_date, ticker, segment, size_proxy) %>% filter(!is.na(rep_date), segment %in% c("standard", "small"))
make_stack <- function(tick_set, pre_win = es_pre, post_win = es_post, n_ctrl = es_n_ctrl, shock_var = "chip_shock", shift = 0) {
  dd <- panel %>% filter(ticker %in% tick_set, !is.na(ret), !is.na(.data[[shock_var]])) %>% transmute(ticker, date, ret, shock = .data[[shock_var]])
  sg <- seg_all %>% filter(ticker %in% tick_set); rp <- sort(unique(sg$rep_date)); out <- list()
  for (k in 2:length(rp)) {
    q <- rp[k]; qp <- rp[k - 1]
    ab <- inner_join(sg %>% filter(rep_date == qp) %>% select(ticker, seg_prev = segment, size_prev = size_proxy),
                     sg %>% filter(rep_date == q) %>% select(ticker, seg_now = segment), by = "ticker")
    e0 <- findInterval(q, kdates) + 1 - shift
    if (e0 + pre_win[1] < 1 || e0 + post_win[2] > length(kdates)) next
    for (type in c("added", "removed")) {
      from <- if (type == "added") "small" else "standard"; to <- if (type == "added") "standard" else "small"
      tr <- ab %>% filter(seg_prev == from, seg_now == to); pool <- ab %>% filter(seg_prev == from, seg_now == from)
      if (nrow(tr) == 0 || nrow(pool) < n_ctrl) next
      ctrl <- unique(unlist(lapply(tr$size_prev, function(s) pool$ticker[order(abs(pool$size_prev - s))][1:n_ctrl])))
      ev <- data.frame(ticker = c(tr$ticker, ctrl), treated = c(rep(1L, nrow(tr)), rep(0L, length(ctrl))))
      dpre <- kdates[(e0 + pre_win[1]):(e0 + pre_win[2])]; dpost <- kdates[(e0 + post_win[1]):(e0 + post_win[2])]
      out[[length(out) + 1]] <- dd %>% filter(ticker %in% ev$ticker, date %in% c(dpre, dpost)) %>% inner_join(ev, by = "ticker") %>%
        mutate(cohort = paste(type, q), type = type, review = q, post = as.integer(date %in% dpost))
    }
  }
  bind_rows(out) %>% mutate(unit_c = paste(ticker, cohort), date_c = paste(date, cohort), dir = ifelse(type == "added", 1, -1),
                            x_pool = shock * post * treated * dir, x_add = shock * post * treated)
}
es_fit <- function(dat, term) feols(as.formula(paste("ret ~", term, "| unit_c[shock] + date_c")), dat, cluster = ~ ticker + date, notes = FALSE)
es_set <- intersect(strict_set, liquid_set(min_value_krw))
st  <- make_stack(es_set)
stP <- make_stack(es_set, shift = es_placebo_shift)
es_models <- list(
  "Additions" = list(st %>% filter(type == "added"), "x_add"),
  "Removals" = list(st %>% filter(type == "removed"), "x_add"),
  "Pooled (sign-adjusted)" = list(st, "x_pool"),
  "Pooled, reviews before Jun-2025" = list(st %>% filter(review < conc_start), "x_pool"),
  "Pooled, reviews from Jun-2025" = list(st %>% filter(review >= conc_start), "x_pool"),
  "Placebo: pooled, reviews moved 250 days earlier" = list(stP, "x_pool"))
es_res <- bind_rows(lapply(names(es_models), function(k) {
  m <- es_fit(es_models[[k]][[1]], es_models[[k]][[2]]); ct <- coeftable(m)[es_models[[k]][[2]], ]
  data.frame(Sample = k, Estimate = ct[1], SE = ct[2], `p-value` = ct[4],
             Crossers = n_distinct(es_models[[k]][[1]]$unit_c[es_models[[k]][[1]]$treated == 1]),
             Observations = nobs(m), check.names = FALSE, row.names = NULL)
}))
# Randomization inference: crossing status reassigned within each review
units <- st %>% distinct(cohort, ticker, treated)
ri_p <- function(dat, term) {
  b_obs <- unname(coef(es_fit(dat, term))[term]); u0 <- units %>% filter(cohort %in% dat$cohort)
  draws <- vapply(seq_len(n_perm), function(k) {
    u <- u0 %>% group_by(cohort) %>% mutate(treated = sample(treated)) %>% ungroup()
    dk <- dat %>% select(-treated) %>% inner_join(u, by = c("cohort", "ticker")) %>%
      mutate(x_pool = shock * post * treated * dir, x_add = shock * post * treated)
    unname(coef(es_fit(dk, term))[term]) }, numeric(1))
  list(p = mean(abs(draws) >= abs(b_obs)), draws = draws, b = b_obs)
}
ri_pool <- ri_p(st, "x_pool"); ri_add <- ri_p(st %>% filter(type == "added"), "x_add")
es_res$`Randomization p-value` <- NA_real_
es_res$`Randomization p-value`[es_res$Sample == "Pooled (sign-adjusted)"] <- ri_pool$p
es_res$`Randomization p-value`[es_res$Sample == "Additions"] <- ri_add$p
save_table(es_res, "Table7_PanelA_event_study", "Table 7, Panel A. Boundary crossings and chip-shock exposure: stacked event study",
           sprintf("Change in the chip-shock beta of crossers relative to matched controls, from [%d,%d] to [%d,%d] trading days around each review. Pooled estimates sign-adjust removals. Unit-by-cohort slopes and date-by-cohort fixed effects; standard errors clustered by stock and day. Randomization p-values from %d within-review permutations of crossing status.",
                   es_pre[1], es_pre[2], es_post[1], es_post[2], n_perm))

# Specification curve
grid <- expand.grid(pre = c("-130/-11", "-250/-11"), post_end = c(60, 120, 250), n_ctrl = c(3, 5, 10),
                    sample = c("strict", "loose"), liq = c(1e8, 3e8), shock_var = c("chip_shock", "chip_ret"), stringsAsFactors = FALSE)
spec <- bind_rows(lapply(seq_len(nrow(grid)), function(g) {
  p <- grid[g, ]; ts <- intersect(if (p$sample == "strict") strict_set else loose_set, liquid_set(p$liq))
  s <- make_stack(ts, if (p$pre == "-130/-11") c(-130, -11) else c(-250, -11), c(1, p$post_end), p$n_ctrl, p$shock_var)
  one <- function(dat, term, what) { if (nrow(dat) == 0 || sum(dat$treated) == 0) return(NULL)
    m <- tryCatch(es_fit(dat, term), error = function(e) NULL); if (is.null(m)) return(NULL)
    ct <- coeftable(m)[term, ]; cbind(p, estimate_type = what, estimate = ct[1], se = ct[2], pval = ct[4], row.names = NULL) }
  bind_rows(one(s, "x_pool", "Pooled (sign-adjusted)"), one(s %>% filter(type == "added"), "x_add", "Additions"))
})) %>% mutate(baseline = pre == "-130/-11" & post_end == 120 & n_ctrl == 5 & sample == "strict" & liq == 1e8 & shock_var == "chip_shock")
write.csv(spec, file.path(dirs$app_tab, "TableD2_specification_curve_all.csv"), row.names = FALSE)
T7b <- spec %>% group_by(Estimate = estimate_type) %>%
  summarise(Specifications = n(), `Share positive` = mean(estimate > 0), `Share positive, p<0.05` = mean(estimate > 0 & pval < 0.05),
            `Share positive, p<0.10` = mean(estimate > 0 & pval < 0.10), `Median estimate` = median(estimate), Baseline = estimate[baseline][1])
save_table(T7b, "Table7_PanelB_specification_curve", "Table 7, Panel B. Specification curve for the event study",
           "144 specifications: pre-window (-130/-11, -250/-11), post-window end (60, 120, 250), controls per crosser (3, 5, 10), sample (strict, loose), liquidity threshold (KRW 100m, 300m), shock (Korea-specific chip shock, raw chip return).")

# Appendix D
ev_lvl <- st %>% group_by(cohort, type, review, ticker, treated) %>%
  summarise(b_pre = { x <- pick(ret, shock, post); x <- x[x$post == 0, ]; if (nrow(x) >= 40) unname(coef(lm(ret ~ shock, x))[2]) else NA_real_ },
            b_post = { x <- pick(ret, shock, post); x <- x[x$post == 1, ]; if (nrow(x) >= 40) unname(coef(lm(ret ~ shock, x))[2]) else NA_real_ },
            .groups = "drop") %>% mutate(d_beta = b_post - b_pre) %>%
  group_by(Review = review, Type = ifelse(type == "added", "Addition", "Removal")) %>%
  summarise(Crossers = sum(treated), `Change in beta, crossers` = mean(d_beta[treated == 1], na.rm = TRUE),
            `Change in beta, controls` = mean(d_beta[treated == 0], na.rm = TRUE), .groups = "drop") %>%
  mutate(Difference = `Change in beta, crossers` - `Change in beta, controls`) %>% arrange(Review, Type)
save_table(ev_lvl %>% mutate(Review = as.character(Review)), "TableD1_event_study_by_review", "Table D1. Event study by review",
           "Change in the chip-shock beta from the pre- to the post-window, crossers minus matched controls.", dir = dirs$app_tab)
pd1 <- ggplot(ev_lvl, aes(Review, Difference, colour = Type, size = Crossers)) + geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(alpha = 0.8) + scale_colour_manual(values = pal[1:2]) +
  labs(x = "MSCI review", y = "Change in chip-shock beta: crossers minus controls", colour = NULL) + theme_paper
save_fig(pd1, "FigureD1_event_study_by_review", dir = dirs$app_fig)
ri_df <- bind_rows(data.frame(draw = ri_pool$draws, obs = ri_pool$b, panel = "Pooled (sign-adjusted)"),
                   data.frame(draw = ri_add$draws, obs = ri_add$b, panel = "Additions"))
pd2 <- ggplot(ri_df, aes(draw)) + geom_histogram(bins = 40, fill = pal[3], colour = "white") +
  geom_vline(aes(xintercept = obs), colour = pal[2]) + facet_wrap(~ panel, scales = "free") +
  labs(x = "Permuted estimate", y = "Draws", caption = "Vertical line: actual estimate.") + theme_paper
save_fig(pd2, "FigureD2_randomization_inference", dir = dirs$app_fig)
pc <- spec %>% group_by(estimate_type) %>% arrange(estimate, .by_group = TRUE) %>% mutate(rank = row_number()) %>% ungroup()
pc$sig <- factor(ifelse(pc$pval < 0.05, "p < 0.05", "p >= 0.05"), levels = c("p >= 0.05", "p < 0.05"))
pd3 <- ggplot(pc, aes(rank, estimate, colour = sig)) + geom_hline(yintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(ymin = estimate - 1.96 * se, ymax = estimate + 1.96 * se), alpha = 0.3, width = 0) +
  geom_point(size = 1) + geom_point(data = subset(pc, baseline), colour = "black", shape = 4, size = 3) +
  facet_wrap(~ estimate_type, scales = "free_x") + scale_colour_manual(values = pal[c(3, 1)]) +
  labs(x = "Specifications, sorted by estimate", y = "Change in chip-shock beta", colour = NULL,
       caption = "Cross: baseline specification.") + theme_paper
save_fig(pd3, "FigureD3_specification_curve", w = 9.5, dir = dirs$app_fig)

# =====================================================================
# 10. Section 4.4: who absorbs the chip shock -- causal forest
# =====================================================================
status("Section 10: causal forest")
beta_pre <- panel %>% filter(format(date, "%Y") %in% c("2023", "2024")) %>%
  inner_join(mkt_perp %>% select(date, mkt_x), by = "date") %>% group_by(ticker) %>% filter(sum(!is.na(ret)) >= 120) %>%
  summarise(beta_pre = cov(ret, mkt_x, use = "complete.obs") / var(mkt_x[!is.na(ret)]))
build_sample <- function(tickers) {
  panel %>% filter(ticker %in% tickers, ticker %in% liquid_set(min_value_krw), segment %in% c("standard", "small"),
                   !is.na(ret), !is.na(chip_shock), !is.na(size_proxy)) %>%
    left_join(beta_pre, by = "ticker") %>%
    mutate(std = as.integer(segment == "standard"), post = as.integer(date > brk), shock = chip_shock,
           size_c = size_proxy - mean(size_proxy), beta_c = ifelse(is.na(beta_pre), 0, beta_pre - mean(beta_pre, na.rm = TRUE)),
           std_x_shock = std * shock, std_x_shock_x_post = std * shock * post,
           size_x_shock = size_c * shock, size_x_shock_x_post = size_c * shock * post,
           beta_x_shock = beta_c * shock, beta_x_shock_x_post = beta_c * shock * post)
}
d_main <- build_sample(strict_set)
roll_mean <- function(x, n) { if (length(x) < n) return(rep(NA_real_, length(x))); as.numeric(stats::filter(x, rep(1 / n, n), sides = 1)) }
feat <- panel %>% arrange(ticker, date) %>% group_by(ticker) %>%
  mutate(r0 = ifelse(is.na(ret), 0, ret), v0 = log1p(ifelse(is.na(value_krw), 0, value_krw)),
         vol60 = dplyr::lag(sqrt(roll_mean(r0^2, 60)) * sqrt(252)), mom120 = dplyr::lag(120 * roll_mean(log1p(r0), 120)),
         liq60 = dplyr::lag(roll_mean(v0, 60))) %>% ungroup() %>% select(ticker, date, vol60, mom120, liq60)
pre_betas <- panel %>% filter(date >= as.Date("2020-01-01"), date <= as.Date("2024-12-31")) %>%
  inner_join(mkt_perp %>% select(date, mkt_x), by = "date") %>% left_join(factors %>% select(date, usdkrw_ov), by = "date") %>%
  group_by(ticker) %>% filter(sum(!is.na(ret)) >= 250) %>%
  summarise(beta_mkt_pre = coef(lm(ret ~ mkt_x))[2], beta_fx_pre = coef(lm(ret ~ usdkrw_ov))[2])
fd <- d_main %>% left_join(feat, by = c("ticker", "date")) %>% left_join(pre_betas, by = "ticker") %>%
  left_join(universe %>% select(ticker, yahoo), by = "ticker") %>% left_join(factors %>% select(date, all_of(gv)), by = "date") %>%
  mutate(kosdaq = as.integer(grepl("\\.KQ$", yahoo))) %>% filter(complete.cases(across(all_of(gv))))
top_sect <- head(names(sort(table(flags$sector_any[flags$ticker %in% fd$ticker]), decreasing = TRUE)), 8)
for (s in top_sect) fd[[paste0("sec_", s)]] <- as.integer(fd$sector_any %in% s)
fd$y <- resid(lm(as.formula(paste("ret ~", paste(gv, collapse = " + "))), data = fd))   # net of overnight global news
if (nrow(fd) > max_forest_n) fd <- fd[sample(nrow(fd), max_forest_n), ]
xvars <- c("std", "size_c", "liq60", "vol60", "mom120", "kosdaq", "post", "beta_mkt_pre", "beta_fx_pre", grep("^sec_", names(fd), value = TRUE))
X <- as.matrix(fd[, xvars]); cl_id <- as.integer(factor(fd$ticker))
W.hat <- fitted(lm(fd$shock ~ fd$post))       # the shock is date-level: E[W|X] depends only on the post-break dummy
yf <- regression_forest(X, fd$y, clusters = cl_id, num.trees = n_trees / 2, min.node.size = min_node, seed = seed)
Y.hat <- predict(yf)$predictions; rm(yf); invisible(gc())
cf <- causal_forest(X, fd$y, fd$shock, Y.hat = Y.hat, W.hat = W.hat, clusters = cl_id,
                    num.trees = n_trees, min.node.size = min_node, seed = seed)

ape_row <- function(mask, label) { a <- average_treatment_effect(cf, subset = mask)
data.frame(Group = label, Effect = a[["estimate"]], SE = a[["std.err"]], `Stock-days` = sum(mask), check.names = FALSE) }
T8a <- bind_rows(ape_row(rep(TRUE, nrow(fd)), "All unrelated firms"), ape_row(fd$std == 1, "MSCI standard members"),
                 ape_row(fd$std == 0, "Small-cap only"), ape_row(fd$kosdaq == 1, "KOSDAQ-listed"), ape_row(fd$kosdaq == 0, "KOSPI-listed"),
                 ape_row(fd$post == 0, "Before the break"), ape_row(fd$post == 1, "After the break"))
A <- X; cont <- c("size_c", "liq60", "vol60", "mom120", "beta_mkt_pre", "beta_fx_pre")
for (v in cont) A[, v] <- (A[, v] - mean(A[, v], na.rm = TRUE)) / sd(A[, v], na.rm = TRUE)
A[is.na(A)] <- 0
blp <- best_linear_projection(cf, A[, c("std", cont, "kosdaq", "post")])
blp_lab <- c(`(Intercept)` = "Constant", std = "MSCI standard member", size_c = "Size (1 sd)", liq60 = "Liquidity (1 sd)",
             vol60 = "Volatility, 60-day (1 sd)", mom120 = "Past 6-month return (1 sd)", beta_mkt_pre = "Pre-rally market beta (1 sd)",
             beta_fx_pre = "Pre-rally KRW/USD beta (1 sd)", kosdaq = "KOSDAQ-listed", post = "After the break")
T8b <- data.frame(Characteristic = unname(blp_lab[rownames(blp)]), Estimate = blp[, 1], SE = blp[, 2], `p-value` = blp[, 4],
                  check.names = FALSE, row.names = NULL)
calib <- test_calibration(cf)
T8c <- data.frame(Term = c("Mean forest prediction", "Differential forest prediction"), Estimate = calib[, 1], SE = calib[, 2],
                  `p-value (one-sided)` = calib[, 4], check.names = FALSE, row.names = NULL)
forest_note <- sprintf("Generalized random forest (causal forest) with the Korea-specific chip shock as a continuous treatment and stock returns net of overnight global news as the outcome; %s stock-days of unrelated firms, %d trees, minimum leaf size %d, clustered by stock. Effects are doubly robust average partial effects.",
                       formatC(nrow(fd), format = "d", big.mark = ","), n_trees, min_node)
save_table(T8a, "Table8_PanelA_forest_group_effects", "Table 8, Panel A. Transmission of the chip shock: average and subgroup partial effects", forest_note)
save_table(T8b, "Table8_PanelB_forest_best_linear_projection", "Table 8, Panel B. Best linear projection of chip-shock sensitivity on firm characteristics",
           "Doubly robust best linear projection; continuous characteristics standardized; standard errors clustered by stock.")
save_table(T8c, "Table8_PanelC_forest_calibration", "Table 8, Panel C. Calibration test",
           "A mean-prediction coefficient near one indicates a well-calibrated average; a positive, significant differential-prediction coefficient indicates genuine heterogeneity.")
p5 <- ggplot(T8b %>% filter(Characteristic != "Constant"),
             aes(x = reorder(Characteristic, Estimate), y = Estimate, ymin = Estimate - 1.96 * SE, ymax = Estimate + 1.96 * SE)) +
  geom_hline(yintercept = 0, linetype = "dashed") + geom_pointrange(colour = pal[1]) + coord_flip() +
  labs(x = NULL, y = "Change in sensitivity to a unit chip shock (95% CI)") + theme_paper
save_fig(p5, "Figure5_transmission_determinants")
vi <- variable_importance(cf)
vi_lab <- ifelse(xvars %in% names(blp_lab), unname(blp_lab[xvars]), sub("^sec_", "Sector: ", xvars))
TF1 <- data.frame(Variable = vi_lab, Importance = as.numeric(vi)) %>% arrange(desc(Importance))
save_table(TF1, "TableF1_forest_variable_importance", "Table F1. Causal forest: variable importance",
           "Share of splits on each variable, weighted by depth.", dir = dirs$app_tab)
fd$tau <- predict(cf)$predictions
pf1 <- ggplot(fd %>% mutate(Segment = ifelse(std == 1, "MSCI standard", "Small-cap only"),
                            Period = factor(ifelse(post == 1, "After the break", "Before the break"), levels = c("Before the break", "After the break"))),
              aes(tau, fill = Segment)) + geom_density(alpha = 0.4, colour = NA) + facet_wrap(~ Period) +
  scale_fill_manual(values = pal[1:2]) + labs(x = "Estimated sensitivity to the chip shock", y = "Density", fill = NULL) + theme_paper
save_fig(pf1, "FigureF1_forest_sensitivity_distribution", dir = dirs$app_fig)

# =====================================================================
# 11. Section 4.5: shock size and persistence
# =====================================================================
status("Section 11: shock size and persistence")
dB <- panel %>% filter(ticker %in% es_set, segment %in% c("standard", "small"), !is.na(ret), !is.na(chip_shock)) %>%
  select(ticker, date, ret, chip_shock, chip_ret, chip_global_part) %>% inner_join(factors %>% select(date, all_of(gv)), by = "date") %>%
  filter(complete.cases(across(all_of(gv)))) %>% mutate(post = as.integer(date > brk))
q3 <- quantile(abs(dB$chip_shock), c(1/3, 2/3))
dB$size_bin <- cut(abs(dB$chip_shock), c(-Inf, q3, Inf), labels = c("Small shocks", "Medium shocks", "Large shocks"))
gvs <- paste(gv, collapse = " + ")
sd_shock <- dB %>% distinct(date, post, chip_shock) %>% group_by(post) %>% summarise(s = sd(chip_shock))
slope <- function(s, rhs, term) { m <- feols(as.formula(paste("ret ~", rhs, "| ticker")), s, cluster = ~ date); ct <- coeftable(m)[term, ]; c(ct[1], ct[2], nobs(m)) }
T9 <- bind_rows(lapply(0:1, function(pp) {
  s <- dB %>% filter(post == pp); sdv <- sd_shock$s[sd_shock$post == pp]
  rows <- list(c("Korea-specific chip shock", slope(s, paste("chip_shock +", gvs), "chip_shock")),
               c("Raw chip return", slope(s, "chip_ret", "chip_ret")),
               c("Global part of chip return", slope(s, "chip_global_part + chip_shock", "chip_global_part")))
  for (b in levels(dB$size_bin)) rows[[length(rows) + 1]] <- c(paste("Chip shock:", tolower(b)), slope(s %>% filter(size_bin == b), paste("chip_shock +", gvs), "chip_shock"))
  data.frame(Period = ifelse(pp == 1, "After the break", "Before the break"), Regressor = sapply(rows, `[`, 1),
             `Response per unit` = as.numeric(sapply(rows, `[`, 2)), SE = as.numeric(sapply(rows, `[`, 3)),
             `Stock-days` = as.numeric(sapply(rows, `[`, 4)), `SD of chip shock` = sdv, check.names = FALSE)
})) %>% mutate(`Response to a 1-sd shock (%)` = ifelse(Regressor == "Korea-specific chip shock", 100 * `Response per unit` * `SD of chip shock`, NA))
save_table(T9, "Table9_shock_size_and_regime", "Table 9. Transmission per unit and per typical shock, before and after the break",
           "Pooled regressions of unrelated firms' daily returns on the chip-shock measures with overnight global controls (where indicated) and firm fixed effects; standard errors clustered by day. Shock-size terciles are defined on the full sample; after the break few trading days have small shocks, so that row is imprecise.", 3)

# Figure 6 (pre-specified): cumulative return over days 0..h on the day-0 chip shock
dL <- dB %>% arrange(ticker, date) %>% group_by(ticker) %>% mutate(car = ret)
lp <- list()
for (h in 0:lp_h) {
  if (h > 0) dL <- dL %>% mutate(car = car + dplyr::lead(ret, h))
  for (pp in 0:1) {
    s <- dL %>% ungroup() %>% filter(post == pp, !is.na(car))
    m <- feols(as.formula(paste("car ~ chip_shock +", gvs, "| ticker")), s, cluster = ~ date); ct <- coeftable(m)["chip_shock", ]
    lp[[length(lp) + 1]] <- data.frame(h = h, period = ifelse(pp == 1, "After the break", "Before the break"), b = ct[1], se = ct[2])
  }
}
lp <- bind_rows(lp) %>% mutate(period = factor(period, levels = c("Before the break", "After the break")))
write.csv(lp, file.path(dirs$tab, "Figure6_data_persistence.csv"), row.names = FALSE)
p6 <- ggplot(lp, aes(h, b, colour = period, fill = period)) + geom_hline(yintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = b - 1.96 * se, ymax = b + 1.96 * se), alpha = 0.15, colour = NA) + geom_line() + geom_point(size = 1) +
  scale_colour_manual(values = pal[1:2]) + scale_fill_manual(values = pal[1:2]) +
  labs(x = "Trading days after the chip shock", y = "Cumulative response per unit chip shock", colour = NULL, fill = NULL) + theme_paper
save_fig(p6, "Figure6_persistence")

# =====================================================================
# 12. Appendix C: panel spillover regressions and diagnostics
# =====================================================================
status("Section 12: Appendix C")
wedge_q <- wq %>% transmute(rep_date, cap_wedge = `Cap wedge` / 100)
d_main <- d_main %>% left_join(wedge_q, by = "rep_date") %>% mutate(std_x_shock_x_wedge = std * shock * cap_wedge)
near <- d_main %>% distinct(rep_date, ticker, std, size_proxy) %>% group_by(rep_date, std) %>%
  mutate(rk = ifelse(std == 1, rank(size_proxy, ties.method = "first"), rank(-size_proxy, ties.method = "first"))) %>%
  ungroup() %>% filter(rk <= 25) %>% transmute(rep_date, ticker, near = 1L)
d_main <- d_main %>% left_join(near, by = c("rep_date", "ticker")) %>%
  mutate(near = ifelse(is.na(near), 0L, near), sector_key = ifelse(is.na(sector_any), "unknown", sector_any))
ctrl <- "size_x_shock + size_x_shock_x_post + beta_x_shock + beta_x_shock_x_post"
cl2 <- ~ ticker + date
mC <- list(
  `(1) Pooled` = feols(ret ~ std_x_shock + size_x_shock + beta_x_shock | ticker + date, d_main, cluster = cl2),
  `(2) Pre/post` = feols(as.formula(paste("ret ~ std_x_shock + std_x_shock_x_post +", ctrl, "| ticker + date")), d_main, cluster = cl2),
  `(3) Within-stock` = feols(ret ~ std_x_shock + std_x_shock_x_post + size_x_shock_x_post + beta_x_shock_x_post | ticker[shock] + date, d_main, cluster = cl2),
  `(4) Near boundary` = feols(as.formula(paste("ret ~ std_x_shock + std_x_shock_x_post +", ctrl, "| ticker + date")), d_main %>% filter(near == 1), cluster = cl2),
  `(5) Cap wedge` = feols(as.formula(paste("ret ~ std_x_shock + std_x_shock_x_wedge + std_x_shock_x_post +", ctrl, "| ticker + date")), d_main, cluster = cl2),
  `(6) Sector-by-day FE` = feols(as.formula(paste("ret ~ std_x_shock + std_x_shock_x_post +", ctrl, "| ticker + sector_key^date")), d_main, cluster = cl2),
  `(7) Loose sample` = feols(as.formula(paste("ret ~ std_x_shock + std_x_shock_x_post +", ctrl, "| ticker + date")), build_sample(loose_set), cluster = cl2))
lab_c <- c(std_x_shock = "Standard x shock", std_x_shock_x_post = "Standard x shock x post", std_x_shock_x_wedge = "Standard x shock x cap wedge",
           size_x_shock = "Size x shock", size_x_shock_x_post = "Size x shock x post", beta_x_shock = "Pre-rally beta x shock",
           beta_x_shock_x_post = "Pre-rally beta x shock x post")
save_table(reg_table(mC, names(lab_c), lab_c), "TableC1_panel_spillover", "Table C1. Panel regressions of unrelated firms' returns on the chip shock",
           "Stock and day fixed effects unless stated; model (3) adds stock-specific chip-shock slopes; model (6) uses sector-by-day fixed effects. Standard errors clustered by stock and day; *** p<0.01, ** p<0.05, * p<0.10.", dir = dirs$app_tab)
dD <- d_main %>% left_join(universe %>% select(ticker, yahoo), by = "ticker") %>%
  left_join(factors %>% select(date, all_of(gv)), by = "date") %>% filter(complete.cases(across(all_of(gv)))) %>%
  mutate(grp = ifelse(std == 1, "Standard", ifelse(grepl("\\.KQ$", yahoo), "Small, KOSDAQ", "Small, KOSPI")),
         Period = ifelse(post == 1, "After the break", "Before the break"))
TC2 <- dD %>% group_by(ticker, Period) %>% filter(n() >= 60) %>%
  summarise(b = unname(coef(lm(as.formula(paste("ret ~ shock +", gvs)), data = pick(everything())))["shock"]),
            grp = names(sort(table(grp), decreasing = TRUE))[1], .groups = "drop") %>%
  group_by(Period, Group = grp) %>% summarise(Stocks = n(), `Mean beta` = mean(b), `Median beta` = median(b), `SE of mean` = sd(b) / sqrt(n()), .groups = "drop") %>%
  arrange(desc(Period), Group)
save_table(TC2, "TableC2_chip_betas_by_group", "Table C2. Average stock-level chip-shock betas by group and period",
           "Time-series regressions of each stock's returns on the chip shock and overnight global controls, by period.", dir = dirs$app_tab)
dD <- dD %>% mutate(tp = paste(ticker, post), kq_small_x_shock = (grp == "Small, KOSDAQ") * shock, kq_small_x_shock_x_post = kq_small_x_shock * post,
                    up = as.integer(shock > 0), std_x_up = std * shock * up, std_x_down = std * shock * (1 - up),
                    std_x_up_x_post = std_x_up * post, std_x_down_x_post = std_x_down * post)
mC3 <- list(`Within, period slopes` = feols(ret ~ std_x_shock + std_x_shock_x_post | tp[shock] + date, dD, cluster = cl2),
            `KOSDAQ split` = feols(as.formula(paste("ret ~ std_x_shock + std_x_shock_x_post + kq_small_x_shock + kq_small_x_shock_x_post +", ctrl, "| ticker + date")), dD, cluster = cl2),
            `Up vs down days, within` = feols(ret ~ std_x_up + std_x_down + std_x_up_x_post + std_x_down_x_post | ticker[shock] + date, dD, cluster = cl2))
lab_c3 <- c(lab_c[c("std_x_shock", "std_x_shock_x_post")], kq_small_x_shock = "Small KOSDAQ x shock", kq_small_x_shock_x_post = "Small KOSDAQ x shock x post",
            std_x_up = "Standard x shock (up days)", std_x_down = "Standard x shock (down days)",
            std_x_up_x_post = "Standard x shock (up days) x post", std_x_down_x_post = "Standard x shock (down days) x post")
save_table(reg_table(mC3, names(lab_c3), lab_c3), "TableC3_panel_diagnostics", "Table C3. Panel diagnostics: period-specific slopes, exchange split and asymmetry",
           "Standard errors clustered by stock and day; *** p<0.01, ** p<0.05, * p<0.10.", dir = dirs$app_tab)

# =====================================================================
# 13. Appendix G: fund flows (EWY and IEMG)
# =====================================================================
status("Section 13: Appendix G")
TG1 <- bind_rows(lapply(unique(fund_flows$fund), function(fund) {
  f <- fund_flows %>% filter(fund == !!fund, !is.na(flow_pct), date >= start_date - 10) %>% arrange(date)
  qq <- quantile(f$flow_pct, c(0.01, 0.99)); f$flow_w <- pmin(pmax(f$flow_pct, qq[1]), qq[2])
  f$flow_next <- dplyr::lead(f$flow_w)
  a <- factors %>% select(date, chip_shock) %>% inner_join(f %>% select(date, flow_w, flow_next), by = "date")
  a0 <- coeftable(feols(flow_w ~ chip_shock, a, vcov = "hetero"))["chip_shock", ]
  a1 <- coeftable(feols(flow_next ~ chip_shock, a, vcov = "hetero"))["chip_shock", ]
  f$kdate <- kdates[findInterval(f$date, kdates) + 1]
  fb <- f %>% filter(!is.na(kdate)) %>% group_by(date = kdate) %>% summarise(flow_ov = sum(flow_w)) %>% mutate(flow_ov = flow_ov / sd(flow_ov))
  db <- d_main %>% inner_join(fb, by = "date") %>% mutate(std_x_flow = std * flow_ov, size_x_flow = size_c * flow_ov)
  b0 <- coeftable(feols(ret ~ std_x_flow + size_x_flow | ticker + date, db, cluster = cl2))["std_x_flow", ]
  data.frame(Fund = fund, Test = c("Chip shock -> same-day flow (share of AUM)", "Chip shock -> next-day reported flow (share of AUM)",
                                   "Flow (1 sd) -> standard-member return premium, next Seoul session"),
             Estimate = c(a0[1], a1[1], b0[1]), SE = c(a0[2], a1[2], b0[2]), `p-value` = c(a0[4], a1[4], b0[4]), check.names = FALSE)
}))
save_table(TG1, "TableG1_fund_flows", "Table G1. ETF flows and the chip shock",
           "Daily flows from changes in shares outstanding valued at NAV (iShares fund files), winsorized at 1% and 99%. US flows on day d are matched to the next Seoul session in the return test. Heteroskedasticity-robust standard errors for flow regressions; return regressions clustered by stock and day.", 4, dir = dirs$app_tab)

# =====================================================================
# 14. Section 2: Tables 1 and 2; Appendix A
# =====================================================================
status("Section 14: Tables 1-2 and Appendix A")
T1a <- bind_rows(
  fund_meta %>% group_by(Fund = symbol) %>% summarise(Item = "Quarterly N-PORT filings", Value = n(),
                                                      Detail = paste(min(rep_date), "to", max(rep_date))) %>% select(Item, Fund, Value, Detail),
  data.frame(Item = "Seoul trading days", Fund = "", Value = sum(kdates >= start_date), Detail = paste(start_date, "to", end_date)),
  data.frame(Item = "Korean stocks in EWY or IEMG", Fund = "", Value = n_distinct(mem$ticker), Detail = ""),
  data.frame(Item = "  with Yahoo prices", Fund = "", Value = length(px), Detail = ""),
  data.frame(Item = "  unrelated firms", Fund = "", Value = length(strict_set), Detail = "Appendix Table A1"),
  data.frame(Item = "  unrelated, liquid firms", Fund = "", Value = length(intersect(strict_set, liquid_set(min_value_krw))), Detail = "median value traded >= KRW 100m"),
  data.frame(Item = "Additions to the standard index", Fund = "", Value = sum(transitions$event == "added_to_standard"), Detail = "all firms"),
  data.frame(Item = "Removals from the standard index", Fund = "", Value = sum(transitions$event == "removed_from_standard"), Detail = "all firms"))
save_table(T1a, "Table1_PanelA_sample", "Table 1, Panel A. Sample construction", "Sources: SEC Form N-PORT, iShares fund files, Yahoo Finance.")
T1b <- d_main %>% mutate(Group = ifelse(std == 1, "Unrelated, MSCI standard", "Unrelated, small-cap only")) %>%
  group_by(Group) %>%
  summarise(Stocks = n_distinct(ticker), `Stock-days` = n(), `Mean return (%)` = 100 * mean(ret), `SD return (%)` = 100 * sd(ret),
            `Median value traded (KRW bn)` = median(value_krw, na.rm = TRUE) / 1e9) %>%
  bind_rows(factors %>% filter(!is.na(chip_ret)) %>% mutate(Group = paste("Chip block,", ifelse(date > brk, "after the break", "before the break"))) %>%
              group_by(Group) %>% arrange(date) %>% summarise(`Stock-days` = n(), `Mean return (%)` = 100 * mean(chip_ret), `SD return (%)` = 100 * sd(chip_ret),
                                                              `SD chip shock (%)` = 100 * sd(chip_shock, na.rm = TRUE)) %>%
              arrange(desc(grepl("before", Group))))
save_table(T1b, "Table1_PanelB_summary_statistics", "Table 1, Panel B. Summary statistics of daily returns",
           "Unrelated firms: liquid stocks excluding chipmakers, Samsung and SK affiliates and technology-hardware firms; a firm that changes segment is counted in both groups. Chip block: IMI-weighted Samsung Electronics (common and preferred) and SK Hynix; its row counts trading days.", 2)
T2 <- reg_table(list(`Chip return` = shock_fit),
                labels = c(`(Intercept)` = "Constant", sox_ov = "Philadelphia Semiconductor Index", micron_ov = "Micron", nvda_ov = "Nvidia",
                           tsm_adr_ov = "TSMC ADR", sp500_ov = "S&P 500", usdkrw_ov = "KRW/USD", vix_ov = "VIX (log change)"))
save_table(T2, "Table2_chip_shock", "Table 2. The Korea-specific chip shock",
           "Daily chip-block return regressed on overnight global returns, each assigned to the first Seoul session after the US close. The residual is the Korea-specific chip shock. OLS standard errors; *** p<0.01, ** p<0.05, * p<0.10.")
TA1 <- data.frame(Step = c("Korean stocks held by EWY or IEMG", "Chipmakers (Samsung Electronics common and preferred, SK Hynix)",
                           "Samsung and SK group affiliates", "Technology hardware (GICS IT or Yahoo semiconductor / electronics industry)",
                           "No sector or industry available", "Unrelated firms", "Unrelated firms meeting the liquidity filter"),
                  Firms = c(nrow(flags), sum(flags$is_chip), sum(flags$affiliate & !flags$is_chip), sum(flags$is_hw & !flags$is_chip & !flags$affiliate),
                            sum(flags$sector_missing & !flags$is_chip & !flags$affiliate & !flags$is_hw), length(strict_set),
                            length(intersect(strict_set, liquid_set(min_value_krw)))))
save_table(TA1, "TableA1_firm_classification", "Table A1. Classification of firms",
           "Exclusions are applied in the order listed. Affiliates are identified by name (SAMSUNG* and SK*).", dir = dirs$app_tab)
TA2 <- data.frame(Variable = c("Chip return", "Korea-specific chip shock", "Standard member", "Small-cap only", "Cumulative coverage",
                               "Chip-shock beta", "Size", "Liquidity", "Volatility", "Past 6-month return", "Pre-rally market beta",
                               "Pre-rally KRW/USD beta", "Post", "Cap wedge"),
                  Definition = c("IMI-weighted daily return of Samsung Electronics (common, preferred) and SK Hynix",
                                 "Residual of the chip return on overnight returns of SOX, Micron, Nvidia, TSMC ADR, S&P 500, KRW/USD and the VIX log change",
                                 "Held by EWY (MSCI Korea standard index) at the latest quarterly filing",
                                 "Held by IEMG (MSCI EM IMI) but not by EWY",
                                 "Cumulative MSCI Korea IMI weight of all stocks with a larger weight, including the stock itself",
                                 "Slope of daily returns on the chip shock, with overnight global controls, over the quarter after a filing",
                                 "Log USD value of the IEMG holding (proportional to free-float market value)",
                                 "Trailing 60-day mean of log daily value traded (KRW)",
                                 "Trailing 60-day annualized standard deviation of daily returns",
                                 "Trailing 120-day cumulative log return",
                                 "Slope on KOSPI returns orthogonalized to the chip shock, 2020-2024",
                                 "Slope on overnight KRW/USD returns, 2020-2024",
                                 sprintf("Indicator for days after the structural break (%s)", brk),
                                 "Chip weight in the uncapped standard index minus chip weight in capped EWY"))
save_table(TA2, "TableA2_variable_definitions", "Table A2. Variable definitions", dir = dirs$app_tab)

write_tex_tables()
writeLines(capture.output(sessionInfo()), file.path(root, "output", "session_info.txt"))
status("Done. Outputs written to ", file.path(root, "output"))