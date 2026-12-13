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
