# Do power supply contracts connect AI megacaps and utilities? Evidence from mean and quantile connectedness

Replication files for the paper of the same title, submitted to *Heliyon*.

## Contents

| File | Description |
|---|---|
| `AI_utility_connectedness.R` | Full analysis. Reproduces every table and figure in the paper and the appendix. |
| `data/prices_raw.csv` | Daily adjusted closing prices from Yahoo Finance, 1 January 2023 to 30 November 2026, for the 13 series used in the paper. |
| `data/prices_adjusted_close.csv` | Prices on the trading-day sample used in the paper (5 June 2023 onwards, exchange holidays removed). |
| `data/returns_daily.csv` | The 876 daily log returns used in all models. |
| `sessionInfo.txt` | R and package versions used to produce the published results. |

## Variables

| Group | Tickers |
|---|---|
| AI megacaps | NVDA, MSFT, GOOGL, AMZN, META |
| Nuclear and utility operators | CEG, VST, TLN |
| Oil majors | XOM, CVX |
| Market indicators | OVX (^OVX), VIX (^VIX), S&P 500 (^GSPC) |

The sample starts on 2 June 2023, the first date with a price for TLN. The 35 US exchange holidays are removed, which leaves 876 daily log returns from 5 June 2023 to 30 November 2026.

## How to run

1. Install R (version 4.6.1 was used) and the packages:

   ```r
   install.packages(c("quantmod", "ConnectednessApproach", "quantreg", "sandwich", "lmtest",
                      "strucchange", "tseries", "nortest", "ggplot2", "reshape2", "igraph",
                      "ggraph", "patchwork", "xts", "zoo", "dplyr", "vars", "biwavelet", "openxlsx"))
   ```

2. Set the working directory to the repository folder and run:

   ```r
   source("AI_utility_connectedness.R")
   ```

The script reads `data/prices_raw.csv`. It downloads the prices again only if that file is missing or if `redownload <- TRUE` is set. Yahoo Finance revises adjusted prices from time to time, so use the supplied file to reproduce the published numbers exactly.

A full run takes several hours, mainly because of the bootstrap, null benchmarks, permutation tests and power simulations. The script runs these on all but one CPU core. Slow results are saved in `output/cache` and reused on later runs; delete that folder to recompute everything. The random seed is fixed (`set.seed(20261207)`).

## Output

All results are written to `output/`:

| Folder or file | Contents |
|---|---|
| `Main_text/Tables` | Tables 1 to 8 (CSV) |
| `Main_text/Figures` | Figures 1 to 6 (PNG) |
| `Online_appendix/Tables` | Tables A1 to E8 (CSV) |
| `Online_appendix/Figures` | Figures A1 to E3f (PNG) |
| `Data` | Prices and returns used in the paper |
| `Table_notes.txt` | Settings and notes for every table and figure |
| `All_tables.xlsx` | All tables in one workbook |
| `sessionInfo.txt` | R and package versions of the run |

## Methods in brief

- **TVP-VAR connectedness:** Antonakakis, Chatziantoniou and Gabauer (2020), with forgetting factors of 0.99, one lag and a 10-day horizon. The total connectedness index is corrected as in Chatziantoniou and Gabauer (2021).
- **Quantile VAR connectedness:** Ando, Greenwood-Nimmo and Shin (2022) and Chatziantoniou, Gabauer and Stenfors (2021). The shock covariance matrix Σ(τ) is the covariance of the quantile residuals (centered). The uncentered version used by `ConnectednessApproach::QVAR` is reported for comparison.
- **Inference:**
  - circular block bootstrap
  - a no-connectedness null that rotates each series by a random offset
  - exact randomization tests comparing contract pairs with the other AI-utility pairs
  - a staggered difference-in-differences design with randomization inference
  - localized permutation tests around event dates, with power simulations

## Data source and licence

The prices come from Yahoo Finance through the `quantmod` package and are shared for replication only. The code is released under the MIT licence.

## Contact

Farzan Yahya, farzan.yahya@yahoo.com
