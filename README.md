# Replication code

**"When two stocks become the market: A regression discontinuity and causal forest analysis of AI chip spillovers in Korea"**

Running the main script from top to bottom reproduces every table, figure and appendix exhibit in the paper.

## Folder layout

Set the root directory at the top of the script.

```
data/
├── EWY_fund.xls        iShares fund file (Holdings and Historical sheets)
├── IEMG_fund.xls       iShares fund file (Holdings and Historical sheets)
├── raw/                downloaded source data (SEC N-PORT filings, Yahoo prices)
└── derived/            intermediate data sets
output/
├── tables/
├── figures/
└── appendix/
    ├── tables/
    └── figures/
```

The two fund files are downloaded from the iShares product pages at ishares.com.

## Data sources

All data are public and require no registration.

- **SEC EDGAR Form N-PORT** holdings of EWY (iShares MSCI South Korea ETF, MSCI Korea 25/50) and IEMG (iShares Core MSCI Emerging Markets ETF, MSCI EM IMI).
- **iShares fund files** provide current GICS sectors, daily NAV and shares outstanding.
- **Yahoo Finance** provides daily prices (via `quantmod`) and industry classification (via `yfinance`).

## Setup

### SEC contact details

SEC EDGAR asks automated requests to identify the requester. Before the first run, set an environment variable with your name and email, for example in `~/.Renviron`.

```
SEC_CONTACT=Firstname Lastname name@example.com
```

### Requirements

R 4.2 or later and `dplyr` 1.1 or later are required. Install the R packages with the following command.

```r
install.packages(c("httr", "jsonlite", "xml2", "dplyr", "quantmod", "xts",
                   "reticulate", "strucchange", "fixest", "grf", "rdrobust",
                   "rddensity", "ggplot2"))
```

Python packages are installed automatically by `reticulate`.

## Caching

Downloads are cached. To rebuild everything from scratch, delete `data/raw` and `data/derived` and rerun the script.
