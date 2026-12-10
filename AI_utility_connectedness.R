## =================================================================
## Do power supply contracts connect AI megacaps and utilities?
## Evidence from mean and quantile connectedness
##
## Replication code. Running this script from the repository folder
## reproduces every table and figure in the paper and its appendix.
##
## Input
##   data/prices_raw.csv      daily adjusted closing prices (Yahoo Finance),
##                            1 Jan 2023 to 30 Nov 2026. If the file is missing,
##                            the script downloads the prices with quantmod.
##
## Outputs (written to out_dir)
##   Main_text/Tables         Table1 ... Table8
##   Main_text/Figures        Fig1 ... Fig6
##   Online_appendix/Tables   TableA1 ... TableE8
##   Online_appendix/Figures  FigA1 ... FigE3
##   Data/                    adjusted prices and daily returns used in the paper
##   Table_notes.txt          settings and notes for every table and figure
##   All_tables.xlsx          every table as a sheet (if openxlsx is installed)
##   sessionInfo.txt          R and package versions
##
## Sections
##   0  Setup, settings, contract table, event dates
##   1  Data and sample construction (trading days only)       Table A2
##   2  Descriptive statistics and ADF tests                    Table 1
##   3  TVP-VAR connectedness and sensitivity                   Table 3, C1
##   4  QVAR validation, quantile grid, null benchmark, bootstrap
##                                               Tables 4, 5, B1-B4, D2
##   5  Rolling-window QVAR and rolling-window null             Tables B5, C2, C3
##   6  Market-adjusted and market-excluded systems             Tables D3, D4
##   7  Contract pairs vs pairs without a contract              Table 6, D1
##   8  Event tests and power simulation                        Table 7, E1-E8
##   9  Robustness summary                                      Table 8
##  10  Figures (main text and appendix)
##  11  Notes, Excel workbook, session info
##
## Sigma(tau) in the QVAR
##   "centered"   = covariance of the quantile residuals (baseline)
##   "uncentered" = t(Res) %*% Res / n, as in ConnectednessApproach::QVAR
##                  (reported in Table 4 and Table B4 for comparison)
##
## Run time is several hours. Slow results are saved in out_dir/cache and
## reused on later runs; delete that folder to recompute everything.
## =================================================================


## =================================================================
## SECTION 0: GLOBAL SETUP
## =================================================================

out_dir   <- "output"                               # all results are written here
raw_file  <- file.path("data", "prices_raw.csv")    # price data used in the paper
main_tab  <- file.path(out_dir, "Main_text", "Tables")
main_fig  <- file.path(out_dir, "Main_text", "Figures")
appx_tab  <- file.path(out_dir, "Online_appendix", "Tables")
appx_fig  <- file.path(out_dir, "Online_appendix", "Figures")
data_dir  <- file.path(out_dir, "Data")
cache_dir <- file.path(out_dir, "cache")
for (d in c(main_tab, main_fig, appx_tab, appx_fig, data_dir, cache_dir, dirname(raw_file))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

required_pkgs <- c("quantmod", "ConnectednessApproach", "quantreg", "sandwich", "lmtest",
                   "strucchange", "tseries", "nortest", "ggplot2", "reshape2", "igraph",
                   "ggraph", "patchwork", "xts", "zoo", "dplyr", "parallel")
optional_pkgs <- c("vars", "biwavelet", "openxlsx")

missing_req <- required_pkgs[!sapply(required_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_req) > 0) {
  stop("Missing REQUIRED packages: ", paste(missing_req, collapse = ", "))
}
missing_opt <- optional_pkgs[!sapply(optional_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_opt) > 0) {
  message("Optional package(s) not found: ", paste(missing_opt, collapse = ", "),
          " -- the outputs that use them will be skipped.")
}
suppressPackageStartupMessages({
  invisible(lapply(setdiff(required_pkgs, c("dplyr", "parallel")), library, character.only = TRUE))
  library(dplyr)
})

## ---- Run settings ---------------------------------------------------------
set.seed(20261207)
n_cores       <- max(1, parallel::detectCores() - 1)
start_date    <- as.Date("2023-01-01")
end_date      <- as.Date("2026-11-30")   # fixed sample end (reproducibility)
## FALSE = use data/prices_raw.csv. A fresh Yahoo download can revise adjusted
## prices slightly, so keep FALSE to reproduce the published results.
redownload    <- FALSE

burn_in       <- 60      # TVP-VAR Kalman warm-up trimmed before any table/figure/test
nlag          <- 1
nfore         <- 10
kappa_base    <- c(0.99, 0.99)
corrected_tci <- TRUE    # (N-1)-corrected TCI

qvar_taus_main <- c(0.05, 0.50, 0.95)
qvar_taus_dyn  <- c(0.05, 0.10, 0.50, 0.90, 0.95)
qvar_taus_grid <- round(seq(0.05, 0.95, by = 0.05), 2)
qvar_taus_tab4 <- c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95)
qvar_window    <- 200
qvar_window_alt <- c(150, 250)
sigma_types    <- c("uncentered", "centered")
sigma_base     <- "centered"

n_boot       <- 500    # block bootstrap replicates
boot_block   <- NULL                       # NULL = round(T^(1/3))
n_null       <- 200    # full-sample null replicates
n_rnull      <- 200    # rolling-window null replicates per window
n_perm       <- 1000   # permutation-test iterations
n_ri_did     <- 2000   # randomization draws, staggered DiD
n_power_dates <- 200    # random break locations per power cell
n_perm_power <- 499
event_window_obs <- 60                     # +/- 60 TRADING days (row index)
power_deltas <- c(0, 0.25, 0.5, 1, 2)      # break size in SDs of the series

## ---- Variables and groups -------------------------------------------------
ai_vars    <- c("NVDA", "MSFT", "GOOGL", "AMZN", "META")
util_vars  <- c("CEG", "VST", "TLN")
energy_vars <- c("XOM", "CVX")
risk_vars  <- c("OVX", "VIX", "GSPC")
vars13     <- c(ai_vars, util_vars, energy_vars, risk_vars)
ai_utility_vars <- c(ai_vars, util_vars)
stock_vars <- c(ai_vars, util_vars, energy_vars)

## ---- Collectors for notes and the Excel workbook --------------------------
final_tables <- list()
table_notes  <- character(0)
note <- function(...) table_notes <<- c(table_notes, paste0(...))
write_tab <- function(df, folder, name) {
  write.csv(df, file.path(folder, paste0(name, ".csv")), row.names = FALSE)
  final_tables[[name]] <<- df
  invisible(df)
}
fmt_ci <- function(e, l, h, d = 2) sprintf(paste0("%.", d, "f [%.", d, "f, %.", d, "f]"), e, l, h)
fmt_p  <- function(p, floor = 0.001) ifelse(is.na(p), NA, ifelse(p < floor, paste0("<", floor), sprintf("%.3f", p)))
r2 <- function(x) round(x, 2)

## ---- Contract table -> Table 2 --------------------------------------------
contracts <- data.frame(
  AI_firm      = c("MSFT", "AMZN", "AMZN", "META", "META", "GOOGL", "GOOGL"),
  Counterparty = c("CEG", "TLN", "TLN", "CEG", "VST", "Kairos Power", "Kairos Power / TVA"),
  In_sample    = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE),
  Date         = as.Date(c("2024-09-20", "2024-03-04", "2025-06-11", "2025-06-03",
                           "2026-01-09", "2024-10-14", "2025-08-18")),
  Role         = c("Original agreement", "Original agreement", "Expansion",
                   "Original agreement", "Original agreement",
                   "Original agreement", "Project PPA"),
  Description  = c("20-year PPA, restart of Three Mile Island Unit 1 (Crane Clean Energy Center), ~835 MW",
                   "Sale of 960 MW Cumulus data center campus to AWS with Susquehanna PPA",
                   "Expanded Susquehanna PPA, 1,920 MW through 2042",
                   "20-year PPA, Clinton Clean Energy Center, ~1,121 MW",
                   "20-year PPAs, 2,176 MW from Perry and Davis-Besse plus 433 MW uprates incl. Beaver Valley",
                   "Master agreement for up to 500 MW of advanced nuclear (counterparty not listed)",
                   "50 MW Hermes 2 PPA via TVA (counterparties not listed)"),
  Source       = c("Constellation / Microsoft press releases, 20 Sep 2024",
                   "Talen Energy statement, 4 Mar 2024; S&P Global, 4 Mar 2024",
                   "Talen Energy IR; SEC 8-K (CIK 1622536), 11 Jun 2025",
                   "Constellation / Meta press releases, 3 Jun 2025",
                   "Meta newsroom; Vistra; Axios, 9 Jan 2026",
                   "Google / Kairos Power press release, 14 Oct 2024",
                   "World Nuclear News; E&E News, 18 Aug 2025"),
  stringsAsFactors = FALSE
)
contracts$Pair <- ifelse(contracts$In_sample,
                         paste0(contracts$AI_firm, "-", contracts$Counterparty), NA)

## All 15 AI-utility pairs; treated = a contract with a listed counterparty.
## Treatment date = the FIRST agreement for that pair.
pairs15 <- expand.grid(AI = ai_vars, UT = util_vars, stringsAsFactors = FALSE)
pairs15$Pair <- paste0(pairs15$AI, "-", pairs15$UT)
first_contract <- contracts %>% dplyr::filter(In_sample) %>%
  dplyr::group_by(Pair) %>% dplyr::summarise(Treat_date = min(Date), .groups = "drop")
pairs15 <- dplyr::left_join(pairs15, first_contract, by = "Pair")
pairs15$Treated <- !is.na(pairs15$Treat_date)
treated_pairs   <- pairs15$Pair[pairs15$Treated]
pairs_of_interest <- strsplit(treated_pairs, "-")
control_pairs   <- list(c("NVDA", "GOOGL"), c("XOM", "CVX"), c("NVDA", "XOM"))

tab2 <- contracts[, c("AI_firm", "Counterparty", "Date", "Role", "Description", "Source")]
tab2$Date <- as.character(tab2$Date)
tab2$Treated_pair_in_tests <- ifelse(contracts$In_sample, contracts$Pair, "None (counterparty not listed)")
write_tab(tab2, main_tab, "Table2_AI_utility_contracts")
note("Table 2: Contract pairs used in the contract tests: ", paste(treated_pairs, collapse = ", "),
     ". Treatment starts at each pair's first agreement. The other ",
     sum(!pairs15$Treated), " AI-utility pairs form the comparison group.")

## ---- Event dates (verified) -> Table A1 ------------------------------------
events <- data.frame(
  Event = c("MSFT-CEG PPA", "AMZN-TLN Cumulus sale + PPA", "AMZN-TLN PPA expansion",
            "META-CEG PPA", "META-VST PPA", "GOOGL-Kairos/TVA PPA (no listed counterparty)",
            "FERC Initial Rejection", "FERC Rehearing Denied",
            "DeepSeek/Nvidia Selloff", "Liberation Day Tariff Shock"),
  Date  = as.Date(c("2024-09-20", "2024-03-04", "2025-06-11", "2025-06-03", "2026-01-09",
                    "2025-08-18", "2024-11-01", "2025-04-10", "2025-01-27", "2025-04-02")),
  Type  = c(rep("PPA announcement", 6), rep("FERC order", 2),
            "Confounding market event", "Confounding macro event"),
  Linked_pair = c("MSFT-CEG", "AMZN-TLN", "AMZN-TLN", "META-CEG", "META-VST", NA,
                  "AMZN-TLN", "AMZN-TLN", NA, NA),
  Source = c("Company disclosures, 20 Sep 2024",
             "Talen Energy statement; S&P Global, 4 Mar 2024",
             "Talen Energy IR; SEC 8-K, 11 Jun 2025",
             "Company disclosures, 3 Jun 2025",
             "Meta newsroom; Axios, 9 Jan 2026",
             "World Nuclear News; E&E News, 18 Aug 2025",
             "FERC order in ER24-2172, issued late 1 Nov 2024 (S&P Global; ENR)",
             "FERC order denying rehearing, 10 Apr 2025 (ANS Nuclear News; DCD)",
             "Public market record", "Public market record"),
  Status = "Confirmed",
  stringsAsFactors = FALSE
)
tariff_pulse_start <- as.Date("2025-04-02")
tariff_pulse_end   <- as.Date("2025-04-14")
ferc_dates   <- events$Date[events$Type == "FERC order"]
contract_lines <- contracts$Date[contracts$In_sample]
tabA1 <- events; tabA1$Date <- as.character(tabA1$Date)
write_tab(tabA1, appx_tab, "TableA1_event_dates")


## ---- Helper functions -----------------------------------------------------

## Numeric summary of an FEVD array/matrix (rows = receivers, rows sum to 1)
summarise_ct <- function(CT) {
  ct <- ConnectednessTable(CT)
  list(FEVD = ct$FEVD, FROM = ct$FROM, TO = ct$TO, NET = ct$NET, NPT = ct$NPT,
       TCI = ct$TCI, cTCI = ct$cTCI, PCI = `dimnames<-`(ct$PCI, dimnames(ct$FEVD)),
       IncOwn = colSums(ct$FEVD))
}
tci_of <- function(s) if (corrected_tci) s$cTCI else s$TCI

## Connectedness table in the Diebold-Yilmaz layout
dy_table <- function(s) {
  tb <- cbind(s$FEVD, FROM = s$FROM)
  rbind(tb,
        TO      = c(s$TO, sum(s$TO)),
        Inc.Own = c(s$IncOwn, NA),
        NET     = c(s$NET, NA),
        NPT     = c(s$NPT, NA))
}

## TVP-VAR exactly as ConnectednessApproach(model = "TVP-VAR", window.size = NULL)
run_tvpvar <- function(x, kappa = kappa_base, lag = nlag) {
  prior <- BayesPrior(x = x, size = nrow(x), nlag = lag)
  TVPVAR(x, configuration = list(l = kappa, nlag = lag, prior = prior))
}
tvp_dca <- function(fit, H = nfore) {
  TimeConnectedness(Phi = fit$B_t, Sigma = fit$Q_t, nfore = H,
                    generalized = TRUE, corrected = corrected_tci)
}

## One quantile VAR on an embedded matrix Z = [y_t | y_{t-1} ... y_{t-p}]
## (identical to ConnectednessApproach::QVAR, which uses rq(method = "fn"))
qvar_core <- function(Z, k, tau, method = "fn") {
  X <- Z[, -(1:k), drop = FALSE]
  B <- matrix(NA_real_, k, ncol(X))
  Res <- matrix(NA_real_, nrow(Z), k)
  for (i in 1:k) {
    fit <- suppressWarnings(quantreg::rq(Z[, i] ~ X, tau = tau, method = method))
    B[i, ] <- fit$coefficients[-1]
    Res[, i] <- fit$residuals
  }
  list(B = B, Res = Res)
}
sigma_from_res <- function(Res, type = c("uncentered", "centered")) {
  type <- match.arg(type)
  if (type == "centered") Res <- sweep(Res, 2, colMeans(Res))
  crossprod(Res) / nrow(Res)
}
gfevd <- function(B, Q, H = nfore, nm) {
  f <- FEVD(Phi = B, Sigma = Q, nfore = H, generalized = TRUE, type = "time")$FEVD
  dimnames(f) <- list(nm, nm)
  f
}
## Static (full-sample) QVAR FEVDs for several taus and both Sigma types.
## Returns list[[tau]][[sigma]] = k x k FEVD (rows sum to 1).
qvar_static_Z <- function(Z, k, nm, taus, H = nfore) {
  out <- list()
  for (tau in taus) {
    fit <- qvar_core(Z, k, tau)
    out[[as.character(tau)]] <- lapply(setNames(sigma_types, sigma_types), function(s)
      gfevd(fit$B, sigma_from_res(fit$Res, s), H, nm))
  }
  out
}
qvar_static <- function(x, taus, lag = nlag, H = nfore) {
  xm <- as.matrix(x)
  qvar_static_Z(embed(xm, lag + 1), ncol(xm), colnames(xm), taus, H)
}
## Rolling-window QVAR using the package's exact windowing convention
## (window.size - nlag rows per window). Both Sigma types share coefficients.
qvar_rolling <- function(x, tau, window = qvar_window, lag = nlag, H = nfore) {
  xm <- as.matrix(x); Tn <- nrow(xm); k <- ncol(xm); nm <- colnames(xm)
  ws <- window - lag
  t0 <- Tn - ws + 1
  dts <- as.character(zoo::index(x))[(Tn - t0 + 1):Tn]
  B_t <- array(NA_real_, c(k, k * lag, t0))
  Q_l <- lapply(setNames(sigma_types, sigma_types), function(s)
    array(NA_real_, c(k, k, t0), dimnames = list(nm, nm, dts)))
  for (i in 1:t0) {
    Z <- embed(xm[i:(i + ws - 1), , drop = FALSE], lag + 1)
    fit <- qvar_core(Z, k, tau)
    B_t[, , i] <- fit$B
    for (s in sigma_types) Q_l[[s]][, , i] <- sigma_from_res(fit$Res, s)
  }
  lapply(Q_l, function(Q) TimeConnectedness(Phi = B_t, Sigma = Q, nfore = H,
                                            generalized = TRUE, corrected = corrected_tci))
}
## Circular block bootstrap indices for the rows of an embedded matrix
block_indices <- function(n, L, B) lapply(1:B, function(b) {
  starts <- sample.int(n, ceiling(n / L), replace = TRUE)
  idx <- as.vector(sapply(starts, function(s) ((s - 1 + 0:(L - 1)) %% n) + 1))
  idx[1:n]
})

## Parallel lapply that works on Windows (PSOCK) and Unix alike. Every value
## the worker needs must be passed inside X or named in 'export'.
par_lapply <- function(X, FUN, export = character(0)) {
  if (n_cores <= 1 || length(X) < 2) return(lapply(X, FUN))
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, { suppressPackageStartupMessages({
    library(quantreg); library(zoo); library(xts); library(ConnectednessApproach) }); NULL })
  base_exports <- c("qvar_core", "sigma_from_res", "gfevd", "qvar_static_Z",
                    "sigma_types", "nfore", "nlag", "summarise_ct", "tci_of",
                    "corrected_tci")
  parallel::clusterExport(cl, unique(c(base_exports, export)), envir = globalenv())
  parallel::parLapply(cl, X, FUN)
}

## Cache wrapper: compute once, reuse on reruns (delete a cache file to recompute)
cached <- function(name, expr) {
  f <- file.path(cache_dir, paste0(name, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  val <- force(expr)
  saveRDS(val, f)
  val
}

## Safe coefficient lookup (NA if a term was dropped, e.g. collinear dummy)
coef_p <- function(h, term, col = 4) if (term %in% rownames(h)) h[term, col] else NA_real_


## =================================================================
## SECTION 1: DATA AND SAMPLE CONSTRUCTION  -> Table A2
## =================================================================

tickers <- c(ai_vars, util_vars, energy_vars, "^OVX", "^VIX", "^GSPC")

getSymbolsData <- function(ticker, from, to) {
  tryCatch({
    data <- getSymbols(ticker, src = "yahoo", from = from, to = to, auto.assign = FALSE)
    colnames(data) <- c("Open", "High", "Low", "Close", "Volume", "Adjusted")
    data$Adjusted
  }, error = function(e) { message("Failed: ", ticker, " -- ", conditionMessage(e)); NULL })
}

if (!redownload && file.exists(raw_file)) {
  pr <- read.csv(raw_file, check.names = FALSE)
  prices_merged <- xts::xts(as.matrix(pr[, -1]), order.by = as.Date(pr[, 1]))
} else {
  ## quantmod's 'to' is exclusive, so add one day to include end_date
  price_list <- lapply(tickers, getSymbolsData, from = start_date, to = end_date + 1)
  names(price_list) <- gsub("\\^", "", tickers)
  failed <- names(price_list)[sapply(price_list, is.null)]
  if (length(failed) > 0) stop("Download failed for: ", paste(failed, collapse = ", "))
  prices_merged <- do.call(merge, price_list)
  colnames(prices_merged) <- names(price_list)
  write.csv(data.frame(Date = zoo::index(prices_merged), zoo::coredata(prices_merged)),
            raw_file, row.names = FALSE)
}
prices_merged <- prices_merged[zoo::index(prices_merged) <= end_date, vars13]

first_obs <- sapply(vars13, function(v) as.character(min(zoo::index(prices_merged)[!is.na(prices_merged[, v])])))
common_start <- max(as.Date(first_obs))
pm_common <- prices_merged[zoo::index(prices_merged) >= common_start, ]

## Baseline: TRADING DAYS ONLY. Yahoo returns rows on US exchange holidays
## (all stocks missing; VIX sometimes quoted). These dates are removed. Any
## remaining gap on a trading day is filled with the last available price.
trading <- rowSums(!is.na(zoo::coredata(pm_common[, stock_vars]))) > 0
pm_trade <- pm_common[trading, ]
holidays <- pm_common[!trading, ]
prices   <- na.omit(zoo::na.locf(pm_trade))
ret_base <- na.omit(diff(log(prices)))
returns_full <- ret_base[, vars13]
dates_full   <- zoo::index(returns_full)

## Alternative datasets for Table 8
prices_hol  <- na.omit(zoo::na.locf(pm_common))                    # holidays kept, LOCF
returns_hol <- na.omit(diff(log(prices_hol)))[, vars13]
tln_listing <- as.Date("2024-07-10")                               # TLN on Nasdaq
returns_post <- returns_full[zoo::index(returns_full) > tln_listing, ]
market_adjust <- function(R) {                                      # partial out GSPC & VIX
  out <- R[, c(stock_vars, "OVX")]
  for (s in stock_vars) {
    m <- lm(as.numeric(R[, s]) ~ as.numeric(R[, "GSPC"]) + as.numeric(R[, "VIX"]))
    out[, s] <- residuals(m)
  }
  out
}
returns_mktadj <- market_adjust(returns_full)
returns_nomkt  <- returns_full[, c(stock_vars, "OVX")]

## Table A2: Panel A sample construction, Panel B gaps on trading days by
## series, Panel C exchange holidays removed
filled_n <- colSums(is.na(zoo::coredata(pm_trade)))
zero_ret <- colSums(zoo::coredata(returns_full) == 0)
zero_hol <- colSums(zoo::coredata(returns_hol) == 0)
write_tab(data.frame(
  Item = c("Download window", "Common sample start (all 13 series priced)",
           "Exchange holidays removed", "Trading days", "First return", "Last return",
           "Observations (baseline, trading days)",
           "Observations (robustness: holidays kept, prices carried forward)",
           "Observations (after TLN Nasdaq listing, 10 Jul 2024)", "TVP-VAR burn-in trimmed",
           "Observations after burn-in"),
  Value = c(paste(start_date, "to", end_date), as.character(common_start),
            nrow(holidays), nrow(pm_trade), as.character(min(dates_full)),
            as.character(max(dates_full)), nrow(returns_full), nrow(returns_hol),
            nrow(returns_post), burn_in, nrow(returns_full) - burn_in)),
  appx_tab, "TableA2_PanelA_sample")
write_tab(data.frame(Variable = vars13, First_price_date = first_obs[vars13],
                     Trading_day_gaps_filled = as.numeric(filled_n[vars13]),
                     Zero_returns_baseline = as.numeric(zero_ret[vars13]),
                     Zero_returns_if_holidays_kept = as.numeric(zero_hol[vars13])),
          appx_tab, "TableA2_PanelB_gaps_by_series")
holiday_tab <- if (nrow(holidays) > 0) {
  hm <- !is.na(zoo::coredata(holidays))
  data.frame(Date = as.character(zoo::index(holidays)), Weekday = weekdays(zoo::index(holidays)),
             Series_quoted = apply(hm, 1, function(r) if (any(r)) paste(vars13[r], collapse = ", ") else "None"))
} else data.frame(Date = "None", Weekday = NA, Series_quoted = NA)
write_tab(holiday_tab, appx_tab, "TableA2_PanelC_exchange_holidays_removed")

## Data files for the replication package
write.csv(data.frame(Date = zoo::index(prices), zoo::coredata(prices)),
          file.path(data_dir, "prices_adjusted_close.csv"), row.names = FALSE)
write.csv(data.frame(Date = dates_full, zoo::coredata(returns_full)),
          file.path(data_dir, "returns_daily.csv"), row.names = FALSE)
cat("Section 1 complete. Sample:", as.character(min(dates_full)), "to",
    as.character(max(dates_full)), "(", nrow(returns_full), "returns )\n\n")


## =================================================================
## SECTION 2: TABLE 1 -- DESCRIPTIVE STATISTICS AND ADF TESTS
## =================================================================

skew_fn <- function(x) { x <- x - mean(x); mean(x^3) / mean(x^2)^1.5 }
exkurt_fn <- function(x) { x <- x - mean(x); mean(x^4) / mean(x^2)^2 - 3 }
rf <- zoo::coredata(returns_full)
adf  <- lapply(seq_len(ncol(rf)), function(j) suppressWarnings(tseries::adf.test(rf[, j])))
jb   <- lapply(seq_len(ncol(rf)), function(j) tseries::jarque.bera.test(rf[, j]))
adn  <- lapply(seq_len(ncol(rf)), function(j) nortest::ad.test(rf[, j]))
adf_lag <- trunc((nrow(rf) - 1)^(1/3))
tab1 <- data.frame(
  Variable = vars13,
  Mean_pct = round(colMeans(rf) * 100, 3),
  SD_pct = round(apply(rf, 2, sd) * 100, 3),
  Min_pct = round(apply(rf, 2, min) * 100, 2),
  Max_pct = round(apply(rf, 2, max) * 100, 2),
  Skewness = round(apply(rf, 2, skew_fn), 3),
  Excess_kurtosis = round(apply(rf, 2, exkurt_fn), 3),
  JB = round(sapply(jb, function(t) unname(t$statistic)), 1),
  JB_p = fmt_p(sapply(jb, function(t) t$p.value)),
  AD = round(sapply(adn, function(t) unname(t$statistic)), 2),
  AD_p = fmt_p(sapply(adn, function(t) t$p.value)),
  ADF = round(sapply(adf, function(t) unname(t$statistic)), 2),
  ADF_p = ifelse(sapply(adf, function(t) t$p.value) <= 0.01, "<0.01",
                 sprintf("%.3f", sapply(adf, function(t) t$p.value))))
write_tab(tab1, main_tab, "Table1_descriptive_statistics")
note("Table 1: Daily log returns, ", min(dates_full), " to ", max(dates_full), ", N = ",
     nrow(rf), ". Mean, SD, Min, Max in percent. Kurtosis is excess kurtosis (normal = 0). ",
     "JB = Jarque-Bera; AD = Anderson-Darling normality tests. ADF = augmented Dickey-Fuller ",
     "test with constant and trend, lag order ", adf_lag, " = trunc((N-1)^(1/3)) ",
     "(tseries::adf.test); p-values are reported by tseries only down to 0.01.")
cat("Section 2 complete.\n\n")


## =================================================================
## SECTION 3: TVP-VAR CONNECTEDNESS (TABLE 3) AND SENSITIVITY
## =================================================================

if (requireNamespace("vars", quietly = TRUE)) {
  lag_select <- vars::VARselect(rf, lag.max = 10, type = "const")
  write_tab(data.frame(Criterion = names(lag_select$selection),
                       Selected_lag = as.numeric(lag_select$selection)),
            appx_tab, "TableA3_VAR_lag_selection")
}

tvp_fit <- cached("tvp_baseline_fit", run_tvpvar(returns_full))
tvp     <- tvp_dca(tvp_fit)
stopifnot(length(dates_full) == nrow(tvp$TCI))

keep   <- seq(burn_in + 1, length(dates_full))
dates  <- dates_full[keep]
TCI    <- as.numeric(tvp$TCI[keep, 1])
NET    <- tvp$NET[keep, ]
NPDC_full <- tvp$NPDC
PCI_full  <- tvp$PCI
returns <- returns_full[keep, ]

## Table 3, Panel A: average of the time-varying GFEVD after the burn-in
tvp_static <- summarise_ct(tvp$CT[, , keep])
t3a <- r2(dy_table(tvp_static))
write_tab(data.frame(Row = rownames(t3a), t3a, check.names = FALSE), main_tab,
          "Table3_PanelA_static_TVPVAR_connectedness")
## Table 3, Panel B: dynamic TCI summary
write_tab(data.frame(
  Measure = c("Mean dynamic TCI", "Minimum TCI", "Date of minimum", "Maximum TCI",
              "Date of maximum", "Even-split benchmark"),
  Value = c(r2(mean(TCI)), r2(min(TCI)), as.character(dates[which.min(TCI)]),
            r2(max(TCI)), as.character(dates[which.max(TCI)]), 100)),
  main_tab, "Table3_PanelB_dynamic_TCI_summary")
note("Table 3: TVP-VAR(", nlag, "), forgetting factors (", paste(kappa_base, collapse = ", "),
     "), generalized FEVD at H = ", nfore, ". Panel A averages the time-varying FEVD over ",
     min(dates), " to ", max(dates), " (first ", burn_in, " observations trimmed). TCI is ",
     "the (N-1)-corrected index (Chatziantoniou & Gabauer, 2021), whose maximum under an even ",
     "split of shocks is 100. Uncorrected mean TCI = ", r2(mean(TCI) * 12 / 13), ".")

## ---- Sensitivity grid: forgetting factor x lag x horizon -> Table C1 -------
kappa_grid <- c(0.94, 0.96, 0.97, 0.98, 0.99)
tci_breaks <- function(tci_vec, dts) {
  bp <- tryCatch(strucchange::breakpoints(ts(tci_vec) ~ 1, h = 0.15), error = function(e) NULL)
  if (is.null(bp) || all(is.na(bp$breakpoints))) return(character(0))
  as.character(dts[bp$breakpoints])
}
sens_rows <- list(); sens_series <- list()
for (kp in kappa_grid) for (lg in 1:2) {
  tag <- paste0("k", kp, "_lag", lg)
  res <- cached(paste0("tvp_sens_", tag), {
    fit <- run_tvpvar(returns_full, kappa = c(kp, kp), lag = lg)
    out <- lapply(c(5, 10, 20), function(H) {
      d <- tvp_dca(fit, H)
      list(TCI = as.numeric(d$TCI[keep, 1]), NET = colMeans(d$NET[keep, ]))
    })
    names(out) <- c("H5", "H10", "H20")
    rm(fit); gc(); out
  })
  for (H in names(res)) {
    tci_alt <- res[[H]]$TCI
    brk <- tci_breaks(tci_alt, dates)
    sens_rows[[length(sens_rows) + 1]] <- data.frame(
      Forgetting_factor = kp, Lag = lg, Horizon = as.integer(sub("H", "", H)),
      Mean_TCI = r2(mean(tci_alt)), Max_TCI = r2(max(tci_alt)),
      Max_TCI_date = as.character(dates[which.max(tci_alt)]),
      Corr_with_baseline = round(cor(tci_alt, TCI), 3),
      NET_sign_agreement = round(mean(sign(res[[H]]$NET) == sign(colMeans(NET))), 3),
      N_breaks = length(brk), Break_dates = paste(brk, collapse = "; "))
    sens_series[[paste0(tag, "_", H)]] <- tci_alt
  }
}
tabC1 <- dplyr::bind_rows(sens_rows)
write_tab(tabC1, appx_tab, "TableC1_TVPVAR_sensitivity_grid")

## Rolling-window (Diebold-Yilmaz) VAR: no forgetting factor (used in Table 8B)
rollvar <- cached("rolling_var_200", ConnectednessApproach(
  returns_full, nlag = nlag, nfore = nfore, window.size = qvar_window,
  corrected = corrected_tci, model = "VAR", connectedness = "Time",
  VAR_config = list(VAR = list(method = "pearson")),
  Connectedness_config = list(TimeConnectedness = list(generalized = TRUE))))
rv_dates <- as.Date(rownames(rollvar$TCI))
rv_tci   <- as.numeric(rollvar$TCI[, 1])
rv_join  <- dplyr::inner_join(data.frame(Date = rv_dates, A = rv_tci),
                              data.frame(Date = dates, B = TCI), by = "Date")
cat("Section 3 complete.\n\n")


## =================================================================
## SECTION 4: QVAR -- VALIDATION, QUANTILE GRID, NULL, BOOTSTRAP
## =================================================================

xm  <- zoo::coredata(returns_full)
k13 <- ncol(xm)
Z_full <- embed(xm, nlag + 1)
nZ  <- nrow(Z_full)

## ---- Table B1: our QVAR code reproduces the package exactly ---------------
val_x <- returns_full[(nrow(returns_full) - qvar_window - 29):nrow(returns_full), ]
tabB1 <- dplyr::bind_rows(lapply(c(0.05, 0.50, 0.95), function(tau) {
  pk <- ConnectednessApproach(val_x, nlag = nlag, nfore = nfore, window.size = qvar_window,
                              corrected = corrected_tci, model = "QVAR", connectedness = "Time",
                              VAR_config = list(QVAR = list(tau = tau, method = "fn")),
                              Connectedness_config = list(TimeConnectedness = list(generalized = TRUE)))
  ours <- qvar_rolling(val_x, tau)$uncentered
  data.frame(Tau = tau, Windows_compared = nrow(pk$TCI),
             Max_abs_diff_TCI = max(abs(as.numeric(pk$TCI) - as.numeric(ours$TCI))),
             Max_abs_diff_NET = max(abs(pk$NET - ours$NET)))
}))
write_tab(tabB1, appx_tab, "TableB1_QVAR_code_validation")
if (any(tabB1$Max_abs_diff_TCI > 1e-6))
  warning("Our QVAR does not reproduce the package -- check before using QVAR results.")

## ---- Table B2: shock correlation implied by each Sigma(tau) ---------------
tabB2 <- dplyr::bind_rows(lapply(qvar_taus_grid, function(tau) {
  fit <- qvar_core(Z_full, k13, tau)
  off <- sapply(sigma_types, function(s) { C <- cov2cor(sigma_from_res(fit$Res, s)); mean(C[upper.tri(C)]) })
  data.frame(Tau = tau,
             Mean_residual_in_SD = round(mean(abs(colMeans(fit$Res)) / apply(fit$Res, 2, sd)), 3),
             Mean_corr_uncentered = round(off[["uncentered"]], 3),
             Mean_corr_centered = round(off[["centered"]], 3))
}))
write_tab(tabB2, appx_tab, "TableB2_Sigma_implied_correlation")

## ---- Full quantile grid ----------------------------------------------------
grid_static <- cached("qvar_grid_static", qvar_static_Z(Z_full, k13, vars13, qvar_taus_grid))
grid_df <- dplyr::bind_rows(lapply(names(grid_static), function(tau)
  dplyr::bind_rows(lapply(sigma_types, function(s)
    data.frame(Tau = as.numeric(tau), Sigma = s, TCI = tci_of(summarise_ct(grid_static[[tau]][[s]])))))))

## ---- Null benchmark: independent circular shifts --------------------------
null_shifts <- lapply(1:n_null, function(r) sample.int(nrow(xm) - 1, k13, replace = TRUE))
null_fun <- function(sh) {
  xs <- sapply(seq_len(ncol(xm)), function(j) {
    v <- xm[, j]; n <- length(v); v[c((sh[j] + 1):n, 1:sh[j])] })
  colnames(xs) <- colnames(xm)
  st <- qvar_static_Z(embed(xs, nlag + 1), ncol(xs), colnames(xs), qvar_taus_grid)
  do.call(rbind, lapply(names(st), function(tau) sapply(sigma_types, function(s)
    tci_of(summarise_ct(st[[tau]][[s]])))))
}
null_res <- cached(paste0("qvar_null_", n_null), par_lapply(null_shifts, null_fun,
                                                           export = c("xm", "qvar_taus_grid")))
null_arr <- simplify2array(null_res)    # tau x sigma x replicate
null_df <- dplyr::bind_rows(lapply(seq_along(qvar_taus_grid), function(i)
  dplyr::bind_rows(lapply(seq_along(sigma_types), function(j) {
    v <- null_arr[i, j, ]
    data.frame(Tau = qvar_taus_grid[i], Sigma = sigma_types[j], Null_mean = mean(v),
               Null_p025 = unname(quantile(v, 0.025)), Null_p975 = unname(quantile(v, 0.975)))
  }))))
grid_df <- dplyr::left_join(grid_df, null_df, by = c("Tau", "Sigma"))

## Table B3: the full 19-quantile grid, both Sigma versions
tabB3 <- reshape2::dcast(
  reshape2::melt(grid_df, id.vars = c("Tau", "Sigma")),
  Tau ~ Sigma + variable, value.var = "value")
tabB3[, -1] <- r2(tabB3[, -1])
write_tab(tabB3, appx_tab, "TableB3_QVAR_TCI_full_quantile_grid")

## ---- Circular block bootstrap ----------------------------------------------
L_block <- if (is.null(boot_block)) max(2, round(nZ^(1/3))) else boot_block
boot_idx <- block_indices(nZ, L_block, n_boot)
boot_fun <- function(idx) qvar_static_Z(Z_full[idx, ], ncol(xm), colnames(xm), qvar_taus_dyn)
boot_res <- cached(paste0("qvar_boot_", n_boot), par_lapply(boot_idx, boot_fun,
                                                           export = c("Z_full", "xm", "qvar_taus_dyn")))
point_static <- cached("qvar_static_main", qvar_static_Z(Z_full, k13, vars13, qvar_taus_dyn))
q025 <- function(v) unname(quantile(v, 0.025, na.rm = TRUE))
q975 <- function(v) unname(quantile(v, 0.975, na.rm = TRUE))

## ---- Table 4: TCI across quantiles vs null; tail-minus-median gaps ----------
gd <- function(tau, s, col) grid_df[[col]][abs(grid_df$Tau - tau) < 1e-9 & grid_df$Sigma == s]
t4a <- data.frame(Tau = qvar_taus_tab4)
for (s in c("uncentered", "centered")) {
  lab <- ifelse(s == "centered", "Centered", "Uncentered")
  t4a[[paste0(lab, "_TCI")]] <- r2(sapply(qvar_taus_tab4, gd, s = s, col = "TCI"))
  t4a[[paste0(lab, "_null_mean")]] <- r2(sapply(qvar_taus_tab4, gd, s = s, col = "Null_mean"))
  t4a[[paste0(lab, "_null_95pct_range")]] <- sprintf("[%.2f, %.2f]",
    sapply(qvar_taus_tab4, gd, s = s, col = "Null_p025"), sapply(qvar_taus_tab4, gd, s = s, col = "Null_p975"))
}
write_tab(t4a, main_tab, "Table4_PanelA_QVAR_TCI_by_quantile_vs_null")

gap_est <- function(src, tau, s) tci_of(summarise_ct(src[[tau]][[s]])) - tci_of(summarise_ct(src[["0.5"]][[s]]))
t4b <- dplyr::bind_rows(lapply(c("0.05", "0.1", "0.9", "0.95"), function(tau) {
  out <- data.frame(Comparison = paste0("TCI(", tau, ") - TCI(0.50)"))
  for (s in c("uncentered", "centered")) {
    bs <- sapply(boot_res, function(b) gap_est(b, tau, s))
    e <- gap_est(point_static, tau, s)
    lab <- ifelse(s == "centered", "Centered", "Uncentered")
    it <- which(abs(qvar_taus_grid - as.numeric(tau)) < 1e-9); im <- which(abs(qvar_taus_grid - 0.5) < 1e-9)
    ng <- null_arr[it, s, ] - null_arr[im, s, ]
    out[[paste0(lab, "_estimate_CI")]] <- fmt_ci(e, q025(bs), q975(bs))
    out[[paste0(lab, "_null_gap")]] <- fmt_ci(mean(ng), q025(ng), q975(ng))
    out[[paste0(lab, "_p_vs_null")]] <- round(mean(ng >= e), 3)
  }
  out
}))
write_tab(t4b, main_tab, "Table4_PanelB_tail_minus_median_bootstrap_CI")
note("Table 4: Full-sample QVAR(", nlag, ") at H = ", nfore, ". Panel A: corrected TCI; the null ",
     "re-estimates the same model ", n_null, " times after rotating each return series by an ",
     "independent random offset (preserves each series' own dynamics, removes cross-series ",
     "alignment). Even-split benchmark = 100. Uncentered = Sigma(tau) as built by ",
     "ConnectednessApproach::QVAR (residuals not demeaned); Centered = covariance of the quantile ",
     "residuals. Panel B: estimate [95% circular block-bootstrap CI], ", n_boot, " replicates, ",
     "block length ", L_block, "; null gap = mean [2.5%, 97.5%] of the same tail-minus-median ",
     "difference across the null replications; p_vs_null = share of null replications with a gap ",
     "at least as large as the estimate.")

## ---- Table 5 (centered) and Table B4 (uncentered) ---------------------------
make_table5 <- function(s) {
  sm <- lapply(point_static, function(t) summarise_ct(t[[s]]))
  bnet <- function(tau) sapply(boot_res, function(b) summarise_ct(b[[tau]][[s]])$NET)
  out <- data.frame(Variable = vars13)
  for (tau in c("0.5", "0.05", "0.95")) {
    bn <- bnet(tau)
    out[[paste0("From_", tau)]] <- r2(sm[[tau]]$FROM)
    out[[paste0("To_", tau)]]   <- r2(sm[[tau]]$TO)
    out[[paste0("NET_", tau)]]  <- fmt_ci(sm[[tau]]$NET, apply(bn, 1, q025), apply(bn, 1, q975))
  }
  bmed <- bnet("0.5")
  for (tau in c("0.05", "0.95")) {
    bd <- bnet(tau) - bmed
    out[[paste0("DeltaNET_", ifelse(tau == "0.05", "lower", "upper"))]] <-
      fmt_ci(sm[[tau]]$NET - sm[["0.5"]]$NET, apply(bd, 1, q025), apply(bd, 1, q975))
  }
  out
}
write_tab(make_table5("centered"), main_tab, "Table5_QVAR_From_To_NET_centered")
write_tab(make_table5("uncentered"), appx_tab, "TableB4_QVAR_From_To_NET_uncentered")
note("Table 5 / Table B4: Full-sample QVAR at tau = 0.50, 0.05, 0.95; NET and DeltaNET = ",
     "NET(tail) - NET(median) shown as estimate [95% bootstrap CI].")

## ---- Table D2: pairwise tail spillovers, 15 AI-utility pairs + 3 controls --
dir_pairs <- c(lapply(seq_len(nrow(pairs15)), function(i) c(pairs15$AI[i], pairs15$UT[i])), control_pairs)
tabD2 <- dplyr::bind_rows(lapply(dir_pairs, function(p) dplyr::bind_rows(lapply(list(p, rev(p)), function(sr) {
  s <- sigma_base
  th <- function(tab, tau) 100 * tab[[tau]][[s]][sr[2], sr[1]]      # [receiver, sender]
  bL <- sapply(boot_res, function(b) th(b, "0.05") - th(b, "0.5"))
  bR <- sapply(boot_res, function(b) th(b, "0.95") - th(b, "0.5"))
  data.frame(Direction = paste0(sr[1], " -> ", sr[2]),
             Pair_type = ifelse(paste0(p[1], "-", p[2]) %in% treated_pairs, "Contract",
                                ifelse(p[1] %in% ai_vars && p[2] %in% util_vars, "AI-utility, no contract", "Control pair")),
             Spillover_0.50 = r2(th(point_static, "0.5")), Spillover_0.05 = r2(th(point_static, "0.05")),
             Spillover_0.95 = r2(th(point_static, "0.95")),
             Delta_lower = th(point_static, "0.05") - th(point_static, "0.5"),
             Delta_lower_CI = fmt_ci(th(point_static, "0.05") - th(point_static, "0.5"), q025(bL), q975(bL)),
             Delta_upper_CI = fmt_ci(th(point_static, "0.95") - th(point_static, "0.5"), q025(bR), q975(bR)),
             Lower_CI_excludes_zero = q025(bL) * q975(bL) > 0,
             Upper_CI_excludes_zero = q025(bR) * q975(bR) > 0)
}))))
tabD2 <- tabD2[order(-tabD2$Delta_lower), ]
tabD2$Delta_lower <- NULL
write_tab(tabD2, appx_tab, "TableD2_pairwise_tail_spillovers_centered")
cat("Section 4 complete.\n\n")


## =================================================================
## SECTION 5: ROLLING-WINDOW QVAR AND ROLLING-WINDOW NULL
## =================================================================

## Baseline window 200 at five quantiles. No burn-in is trimmed: a rolling
## window has no filter initialization.
qvar_dyn <- cached(paste0("qvar_rolling_w", qvar_window), {
  par_lapply(as.list(qvar_taus_dyn), function(tau) qvar_rolling(returns_full, tau),
             export = c("returns_full", "qvar_rolling", "qvar_window"))
})
names(qvar_dyn) <- as.character(qvar_taus_dyn)
qvar_dates <- as.Date(rownames(qvar_dyn[[1]]$uncentered$TCI))
df_qvar_tci <- dplyr::bind_rows(lapply(names(qvar_dyn), function(tau)
  data.frame(Date = qvar_dates, Tau = tau, TCI = as.numeric(qvar_dyn[[tau]][[sigma_base]]$TCI[, 1]))))

## Table C3: averages of the rolling-window output (centered)
tabC3 <- dplyr::bind_rows(lapply(names(qvar_dyn), function(tau) {
  sm <- summarise_ct(qvar_dyn[[tau]][[sigma_base]]$CT)
  data.frame(Tau = as.numeric(tau), Variable = vars13, From = r2(sm$FROM), To = r2(sm$TO),
             NET = r2(sm$NET), Mean_dynamic_TCI = r2(mean(qvar_dyn[[tau]][[sigma_base]]$TCI)))
}))
write_tab(tabC3, appx_tab, "TableC3_rolling_QVAR_averages_centered")

## Window-size sensitivity (150, 250) at 0.05, 0.5, 0.95
dyn_alt <- list()
for (w in qvar_window_alt) {
  dyn_alt[[as.character(w)]] <- cached(paste0("qvar_rolling_w", w), {
    jobs <- lapply(qvar_taus_main, function(tau) list(tau = tau, w = w))
    r <- par_lapply(jobs, function(a) qvar_rolling(returns_full, a$tau, window = a$w),
                    export = c("returns_full", "qvar_rolling", "qvar_window"))
    names(r) <- as.character(qvar_taus_main); r
  })
}
dyn_by_window <- c(setNames(list(qvar_dyn), as.character(qvar_window)), dyn_alt)

## ---- Rolling-window null (Table B5) ----------------------------------------
## For each window size: rotate every series by its own random offset, take a
## random window of that size, fit the QVAR. Repeated n_rnull times. Gives the
## TCI a window of that length produces when no connectedness exists.
null_windows <- sort(c(qvar_window, qvar_window_alt))
rnull_jobs <- unlist(lapply(null_windows, function(w) lapply(1:n_rnull, function(r)
  list(w = w, shift = sample.int(nrow(xm) - 1, k13, replace = TRUE),
       start = sample.int(nrow(xm) - (w - nlag) + 1, 1)))), recursive = FALSE)
rnull_fun <- function(a) {
  xs <- sapply(seq_len(ncol(xm)), function(j) {
    v <- xm[, j]; n <- length(v); v[c((a$shift[j] + 1):n, 1:a$shift[j])] })
  colnames(xs) <- colnames(xm)
  xw <- xs[a$start:(a$start + a$w - nlag - 1), , drop = FALSE]
  st <- qvar_static_Z(embed(xw, nlag + 1), ncol(xw), colnames(xw), qvar_taus_dyn)
  out <- do.call(rbind, lapply(names(st), function(tau) sapply(sigma_types, function(s)
    tci_of(summarise_ct(st[[tau]][[s]])))))
  list(w = a$w, tci = out)
}
rnull_res <- cached(paste0("qvar_rolling_null_", n_rnull),
                    par_lapply(rnull_jobs, rnull_fun, export = c("xm", "qvar_taus_dyn")))
rnull_df <- dplyr::bind_rows(lapply(rnull_res, function(r)
  data.frame(Window = r$w, Tau = rep(qvar_taus_dyn, 2),
             Sigma = rep(sigma_types, each = length(qvar_taus_dyn)), TCI = as.vector(r$tci))))
rnull_sum <- rnull_df %>% dplyr::group_by(Window, Tau, Sigma) %>%
  dplyr::summarise(Null_mean = mean(TCI), Null_p025 = q025(TCI), Null_p975 = q975(TCI), .groups = "drop")
obs_roll <- dplyr::bind_rows(lapply(names(dyn_by_window), function(w)
  dplyr::bind_rows(lapply(names(dyn_by_window[[w]]), function(tau)
    dplyr::bind_rows(lapply(sigma_types, function(s)
      data.frame(Window = as.numeric(w), Tau = as.numeric(tau), Sigma = s,
                 Observed_mean_TCI = mean(dyn_by_window[[w]][[tau]][[s]]$TCI))))))))
tabB5 <- dplyr::left_join(rnull_sum, obs_roll, by = c("Window", "Tau", "Sigma")) %>%
  dplyr::mutate(Observed_minus_null = Observed_mean_TCI - Null_mean) %>%
  dplyr::arrange(Sigma, Window, Tau) %>%
  dplyr::mutate(dplyr::across(c(Null_mean, Null_p025, Null_p975, Observed_mean_TCI, Observed_minus_null), r2))
write_tab(as.data.frame(tabB5), appx_tab, "TableB5_rolling_window_null")
note("Table B5: Rolling-window null, ", n_rnull, " random windows per window size. Observed = ",
     "mean of the rolling-window TCI series (window sizes 150 and 250 were estimated at tau = ",
     paste(qvar_taus_main, collapse = ", "), " only).")

## Table C2: window-size sensitivity of the rolling QVAR
tabC2 <- dplyr::bind_rows(lapply(names(dyn_alt), function(w)
  dplyr::bind_rows(lapply(names(dyn_alt[[w]]), function(tau) dplyr::bind_rows(lapply(sigma_types, function(s) {
    a <- data.frame(Date = as.Date(rownames(dyn_alt[[w]][[tau]][[s]]$TCI)), A = as.numeric(dyn_alt[[w]][[tau]][[s]]$TCI))
    b <- data.frame(Date = qvar_dates, B = as.numeric(qvar_dyn[[as.character(as.numeric(tau))]][[s]]$TCI))
    j <- dplyr::inner_join(a, b, by = "Date")
    data.frame(Window = as.numeric(w), Tau = as.numeric(tau), Sigma = s,
               Mean_TCI = r2(mean(a$A)), Mean_TCI_window200_same_dates = r2(mean(j$B)),
               Corr_with_window200 = round(cor(j$A, j$B), 3))
  }))))))
write_tab(tabC2, appx_tab, "TableC2_rolling_QVAR_window_sensitivity")
cat("Section 5 complete.\n\n")


## =================================================================
## SECTION 6: MARKET-ADJUSTED AND MARKET-EXCLUDED SYSTEMS (Tables D3, D4)
## =================================================================

run_system <- function(R, label) {
  cached(paste0("system_", label), {
    fit <- run_tvpvar(R)
    d <- tvp_dca(fit); rm(fit); gc()
    kp <- seq(burn_in + 1, nrow(R))
    st <- qvar_static(R, qvar_taus_main)
    list(label = label, dates = zoo::index(R)[kp], TCI = as.numeric(d$TCI[kp, 1]),
         NET = d$NET[kp, ], PCI = d$PCI[, , kp], NPDC = d$NPDC[, , kp],
         static = summarise_ct(d$CT[, , kp]), qstatic = st)
  })
}
sys_mktadj <- run_system(returns_mktadj, "market_adjusted")
sys_nomkt  <- run_system(returns_nomkt, "excl_GSPC_VIX")
sys_list   <- list(market_adjusted = sys_mktadj, excl_GSPC_VIX = sys_nomkt)
sys_R      <- list(market_adjusted = returns_mktadj, excl_GSPC_VIX = returns_nomkt)

## Bootstrap of the tail-minus-median TCI gap in each system
boot_system <- function(R, label) {
  cached(paste0("boot_system_", label, "_", n_boot), {
    Zs <- embed(zoo::coredata(R), nlag + 1); ks <- ncol(R); nms <- colnames(R)
    idx <- block_indices(nrow(Zs), L_block, n_boot)
    f <- function(ix) {
      st <- qvar_static_Z(Zs[ix, ], ks, nms, qvar_taus_main)
      sapply(sigma_types, function(s) sapply(names(st), function(t) tci_of(summarise_ct(st[[t]][[s]]))))
    }
    par_lapply(idx, f, export = "qvar_taus_main")
  })
}

tabD3 <- dplyr::bind_rows(lapply(names(sys_list), function(sn) {
  sy <- sys_list[[sn]]; nm <- names(sy$static$NET)
  data.frame(System = sn, Variable = nm, TVP_NET = r2(sy$static$NET),
             TVP_NET_full_system = r2(tvp_static$NET[nm]),
             QVAR_NET_0.05 = r2(summarise_ct(sy$qstatic[["0.05"]][[sigma_base]])$NET),
             QVAR_NET_0.50 = r2(summarise_ct(sy$qstatic[["0.5"]][[sigma_base]])$NET),
             QVAR_NET_0.95 = r2(summarise_ct(sy$qstatic[["0.95"]][[sigma_base]])$NET))
}))
write_tab(tabD3, appx_tab, "TableD3_market_systems_NET")

## No-connectedness null for each system (same design as Table 4)
null_system <- function(R, label) {
  cached(paste0("null_system_", label, "_", n_null), {
    xs0 <- zoo::coredata(R); ks <- ncol(xs0); nms <- colnames(xs0)
    shifts <- lapply(1:n_null, function(r) sample.int(nrow(xs0) - 1, ks, replace = TRUE))
    f <- function(sh) {
      xs <- sapply(seq_len(ks), function(j) { v <- xs0[, j]; n <- length(v); v[c((sh[j] + 1):n, 1:sh[j])] })
      colnames(xs) <- nms
      st <- qvar_static_Z(embed(xs, nlag + 1), ks, nms, qvar_taus_main)
      sapply(sigma_types, function(s) sapply(names(st), function(t) tci_of(summarise_ct(st[[t]][[s]]))))
    }
    par_lapply(shifts, f, export = "qvar_taus_main")
  })
}

tabD4 <- dplyr::bind_rows(lapply(names(sys_list), function(sn) {
  sy <- sys_list[[sn]]; bs <- boot_system(sys_R[[sn]], sn); nl <- null_system(sys_R[[sn]], sn)
  dplyr::bind_rows(lapply(sigma_types, function(s) {
    t3 <- sapply(c("0.05", "0.5", "0.95"), function(tau) tci_of(summarise_ct(sy$qstatic[[tau]][[s]])))
    gL <- sapply(bs, function(m) m["0.05", s] - m["0.5", s])
    gU <- sapply(bs, function(m) m["0.95", s] - m["0.5", s])
    data.frame(System = sn, Sigma = s, TVP_mean_TCI = r2(mean(sy$TCI)),
               QVAR_TCI_0.05 = r2(t3[1]), QVAR_TCI_0.50 = r2(t3[2]), QVAR_TCI_0.95 = r2(t3[3]),
               Lower_minus_median = fmt_ci(t3[1] - t3[2], q025(gL), q975(gL)),
               Upper_minus_median = fmt_ci(t3[3] - t3[2], q025(gU), q975(gU)),
               Null_TCI_0.05 = r2(mean(sapply(nl, function(m) m["0.05", s]))),
               Null_TCI_0.50 = r2(mean(sapply(nl, function(m) m["0.5", s]))),
               Null_TCI_0.95 = r2(mean(sapply(nl, function(m) m["0.95", s]))),
               Null_lower_gap = fmt_ci(mean(nL <- sapply(nl, function(m) m["0.05", s] - m["0.5", s])), q025(nL), q975(nL)),
               Null_upper_gap = fmt_ci(mean(nU <- sapply(nl, function(m) m["0.95", s] - m["0.5", s])), q025(nU), q975(nU)),
               Lower_p_vs_null = round(mean(nL >= t3[1] - t3[2]), 3),
               Upper_p_vs_null = round(mean(nU >= t3[3] - t3[2]), 3))
  }))
}))
write_tab(tabD4, appx_tab, "TableD4_market_systems_TCI")
note("Tables D3-D4: market_adjusted = each stock's return residualised on contemporaneous GSPC ",
     "and VIX returns, GSPC and VIX then dropped (11 variables); excl_GSPC_VIX = raw returns ",
     "without GSPC and VIX. D3 QVAR NET uses the centered Sigma(tau). D4 gaps: estimate ",
     "[95% block-bootstrap CI], ", n_boot, " replicates; null columns as in Table 4 (",
     n_null, " replications of each system).")
cat("Section 6 complete.\n\n")


## =================================================================
## SECTION 7: CONTRACT VS NO-CONTRACT TESTS (Table 6, Table D1)
## =================================================================

## Panel A: cross-sectional randomization inference. Statistic = mean over the
## contract pairs minus mean over the others; exact p-value over all
## choose(15, 4) = 1365 assignments.
all_assign <- utils::combn(nrow(pairs15), sum(pairs15$Treated))
ri_test <- function(metric, label, system) {
  obs <- mean(metric[pairs15$Treated]) - mean(metric[!pairs15$Treated])
  perm <- apply(all_assign, 2, function(a) mean(metric[a]) - mean(metric[-a]))
  data.frame(System = system, Measure = label,
             Mean_contract = r2(mean(metric[pairs15$Treated])),
             Mean_no_contract = r2(mean(metric[!pairs15$Treated])), Difference = r2(obs),
             RI_p = round(mean(abs(perm) >= abs(obs) - 1e-12), 3))
}
pair_metric_tvp <- function(PCI) sapply(seq_len(nrow(pairs15)), function(i)
  mean(PCI[pairs15$AI[i], pairs15$UT[i], ]))
pair_metric_q <- function(qst, tau, s = sigma_base) {
  P <- summarise_ct(qst[[tau]][[s]])$PCI
  sapply(seq_len(nrow(pairs15)), function(i) P[pairs15$AI[i], pairs15$UT[i]])
}
systems_ri <- list(full_system = list(PCI = PCI_full[, , keep], q = point_static),
                   market_adjusted = list(PCI = sys_mktadj$PCI, q = sys_mktadj$qstatic),
                   excl_GSPC_VIX = list(PCI = sys_nomkt$PCI, q = sys_nomkt$qstatic))
ri_rows <- list(); tabD1 <- pairs15[, c("Pair", "Treated")]
tabD1$Treat_date <- as.character(pairs15$Treat_date)
for (sn in names(systems_ri)) {
  sy <- systems_ri[[sn]]
  m_tvp <- pair_metric_tvp(sy$PCI)
  m <- lapply(c("0.05", "0.5", "0.95"), function(tau) pair_metric_q(sy$q, tau))
  names(m) <- c("0.05", "0.5", "0.95")
  ri_rows <- c(ri_rows, list(
    ri_test(m_tvp, "TVP-VAR mean PCI", sn),
    ri_test(m[["0.05"]], "QVAR PCI, tau = 0.05", sn),
    ri_test(m[["0.5"]], "QVAR PCI, tau = 0.50", sn),
    ri_test(m[["0.95"]], "QVAR PCI, tau = 0.95", sn),
    ri_test(m[["0.05"]] - m[["0.5"]], "QVAR PCI, lower tail minus median", sn),
    ri_test(m[["0.95"]] - m[["0.5"]], "QVAR PCI, upper tail minus median", sn)))
  tabD1[[paste0(sn, "_TVP_PCI")]] <- r2(m_tvp)
  for (tau in names(m)) tabD1[[paste0(sn, "_QVAR_PCI_", tau)]] <- r2(m[[tau]])
}
write_tab(dplyr::bind_rows(ri_rows), main_tab, "Table6_PanelA_contract_vs_nocontract_RI")
write_tab(tabD1, appx_tab, "TableD1_pair_level_connectedness")

## Panel B: staggered difference-in-differences on dynamic pairwise PCI.
## Two-way (pair, date) fixed effects by double demeaning (balanced panel).
## Primary inference: randomization -- the contract dates are reassigned to
## randomly chosen pairs.
dd_demean <- function(M) M - outer(rowMeans(M), rep(1, ncol(M))) - outer(rep(1, nrow(M)), colMeans(M)) + mean(M)
did_estimate <- function(Yd, dts, pair_idx, tdates) {
  D <- matrix(0, nrow(Yd), ncol(Yd))
  for (j in seq_along(pair_idx)) D[dts >= tdates[j], pair_idx[j]] <- 1
  Dd <- dd_demean(D)
  if (sum(Dd^2) == 0) return(NA_real_)
  sum(Dd * Yd) / sum(Dd^2)
}
run_did <- function(PCI, dts, label) {
  dts <- as.Date(dts)
  Y <- sapply(seq_len(nrow(pairs15)), function(i) as.numeric(PCI[pairs15$AI[i], pairs15$UT[i], ]))
  colnames(Y) <- pairs15$Pair
  Yd <- dd_demean(Y)
  tr_idx <- which(pairs15$Treated); tr_dates <- pairs15$Treat_date[tr_idx]
  has_pre_post <- sapply(tr_dates, function(d) any(dts < d) && any(dts >= d))
  beta <- did_estimate(Yd, dts, tr_idx, tr_dates)
  perm <- sapply(1:n_ri_did, function(r) did_estimate(Yd, dts, sample(nrow(pairs15), length(tr_idx)), sample(tr_dates)))
  D <- matrix(0, nrow(Y), ncol(Y))
  for (j in seq_along(tr_idx)) D[dts >= tr_dates[j], tr_idx[j]] <- 1
  dfp <- data.frame(y = as.vector(Yd), d = as.vector(dd_demean(D)), pair = rep(colnames(Y), each = nrow(Y)))
  mm <- lm(y ~ d - 1, data = dfp)
  se <- sqrt(sandwich::vcovCL(mm, cluster = ~pair)[1, 1])
  data.frame(Outcome = label, Beta = r2(beta),
             RI_p = round(mean(abs(perm) >= abs(beta) - 1e-12, na.rm = TRUE), 3),
             Cluster_SE = r2(se), Contract_pairs_with_pre_and_post = sum(has_pre_post),
             Panel_start = as.character(min(dts)), Panel_end = as.character(max(dts)))
}
t6b <- dplyr::bind_rows(
  run_did(PCI_full[, , keep], dates, "TVP-VAR PCI, full system"),
  run_did(sys_mktadj$PCI, sys_mktadj$dates, "TVP-VAR PCI, market-adjusted"),
  run_did(sys_nomkt$PCI, sys_nomkt$dates, "TVP-VAR PCI, GSPC and VIX excluded"),
  run_did(qvar_dyn[["0.05"]][[sigma_base]]$PCI, qvar_dates, "Rolling QVAR PCI, tau = 0.05"),
  run_did(qvar_dyn[["0.5"]][[sigma_base]]$PCI, qvar_dates, "Rolling QVAR PCI, tau = 0.50"),
  run_did(qvar_dyn[["0.95"]][[sigma_base]]$PCI, qvar_dates, "Rolling QVAR PCI, tau = 0.95"))
write_tab(t6b, main_tab, "Table6_PanelB_staggered_DiD")
note("Table 6: Panel A RI_p = two-sided exact randomization p-value over all ", ncol(all_assign),
     " ways of choosing ", sum(pairs15$Treated), " of the 15 AI-utility pairs. QVAR rows use the ",
     "centered Sigma(tau). Panel B: two-way fixed-effects DiD; RI_p from ", n_ri_did,
     " random reassignments of the contract dates to pairs (primary inference). Cluster_SE ",
     "(by pair, 15 clusters) is indicative only. Rolling QVAR panels start ", min(qvar_dates),
     ", after the AMZN-TLN agreement, so that pair has no pre-period there.")
cat("Section 7 complete.\n\n")


## =================================================================
## SECTION 8: EVENT TESTS AND POWER (Table 7, Tables E1-E8)
## =================================================================

df_pairs <- dplyr::bind_rows(lapply(c(lapply(seq_len(nrow(pairs15)), function(i) c(pairs15$AI[i], pairs15$UT[i])),
                                      control_pairs), function(p)
  data.frame(Date = dates, Pair = paste0(p[1], "-", p[2]),
             NPDC = as.numeric(NPDC_full[p[1], p[2], keep]),
             PCI = as.numeric(PCI_full[p[1], p[2], keep]))))
panel_long <- reshape2::melt(df_pairs, id.vars = c("Date", "Pair"),
                             variable.name = "Measure", value.name = "Value")
panel_long$Measure <- as.character(panel_long$Measure)
get_series <- function(pair, measure) {
  d <- panel_long[panel_long$Pair == pair & panel_long$Measure == measure, ]
  d[order(d$Date), ]
}

test_event_hac <- function(d, event_date) {
  d$post <- as.integer(d$Date >= event_date)
  m <- lm(Value ~ post, data = d)
  p_of <- function(V) coef_p(lmtest::coeftest(m, vcov = V), "post")
  c(Mean_pre = mean(d$Value[d$post == 0]), Mean_post = mean(d$Value[d$post == 1]),
    HAC_lag10_p = p_of(sandwich::NeweyWest(m, lag = 10, prewhite = FALSE)),
    HAC_auto_p = p_of(sandwich::NeweyWest(m, lag = NULL, prewhite = TRUE)))
}
## Localized permutation test, window = +/- event_window_obs TRADING days
localized_perm <- function(v, center, n_it = n_perm) {
  n_all <- length(v)
  w <- max(1, center - event_window_obs):min(n_all, center + event_window_obs)
  x <- v[w]; n <- length(x); split <- center - min(w) + 1
  if (n < 20 || split < 6 || split > n - 5) return(c(Real_diff = NA, Placebo_mean = NA, Placebo_SD = NA, Perm_p = NA))
  real <- mean(x[split:n]) - mean(x[1:(split - 1)])
  rng <- max(5, round(n * 0.1)):min(n - 5, round(n * 0.9))
  pl <- sapply(1:n_it, function(i) { fb <- sample(rng, 1); mean(x[fb:n]) - mean(x[1:(fb - 1)]) })
  c(Real_diff = real, Placebo_mean = mean(pl), Placebo_SD = sd(pl), Perm_p = mean(abs(pl) >= abs(real)))
}

## ---- Table E1: every event x every AI-utility pair x both measures ---------
ev_in <- events[events$Date > min(dates) + 20 & events$Date < max(dates) - 20, ]
ev_rows <- list()
for (i in seq_len(nrow(ev_in))) for (pr in pairs15$Pair) for (ms in c("NPDC", "PCI")) {
  d <- get_series(pr, ms)
  ctr <- which.min(abs(as.numeric(d$Date - ev_in$Date[i])))
  ev_rows[[length(ev_rows) + 1]] <- data.frame(
    Event = ev_in$Event[i], Event_date = as.character(ev_in$Date[i]), Pair = pr, Measure = ms,
    Own_pair = identical(ev_in$Linked_pair[i], pr), Contract_pair = pr %in% treated_pairs,
    t(test_event_hac(d, ev_in$Date[i])), t(localized_perm(d$Value, ctr)))
}
tabE1 <- dplyr::bind_rows(ev_rows)
tabE1$Z_vs_placebo <- (tabE1$Real_diff - tabE1$Placebo_mean) / tabE1$Placebo_SD
tabE1 <- tabE1 %>% dplyr::group_by(Event, Measure) %>%
  dplyr::mutate(Rank_among_15 = rank(-abs(Z_vs_placebo), ties.method = "min")) %>% dplyr::ungroup()
num_cols <- c("Mean_pre", "Mean_post", "Real_diff", "Placebo_mean", "Placebo_SD", "Z_vs_placebo")
tabE1_out <- as.data.frame(tabE1); tabE1_out[num_cols] <- lapply(tabE1_out[num_cols], round, 3)
write_tab(tabE1_out, appx_tab, "TableE1_event_tests_all_pairs")

## Table 7, Panel A: each event's own pair, permutation p and rank among 15
t7a <- as.data.frame(tabE1 %>% dplyr::filter(Own_pair) %>%
  dplyr::transmute(Event, Event_date, Pair, Measure, Change = round(Real_diff, 3),
                   Permutation_p = round(Perm_p, 3), Rank_among_15_pairs = Rank_among_15))
write_tab(t7a, main_tab, "Table7_PanelA_event_tests_own_pair")

## ---- Power simulation (Table E7 full, Table 7 Panel B summary) -------------
power_rows <- list()
for (pr in treated_pairs) for (ms in c("NPDC", "PCI")) {
  d <- get_series(pr, ms); v0 <- d$Value; n <- length(v0); sdv <- sd(v0)
  locs <- sample(round(0.15 * n):round(0.85 * n), n_power_dates, replace = TRUE)
  for (dl in power_deltas) {
    rej <- t(sapply(locs, function(b) {
      v <- v0; v[b:n] <- v[b:n] + dl * sdv
      h <- test_event_hac(data.frame(Date = d$Date, Value = v), d$Date[b])
      lp <- localized_perm(v, b, n_it = n_perm_power)
      c(HAC_lag10 = isTRUE(h[["HAC_lag10_p"]] < 0.05), HAC_auto = isTRUE(h[["HAC_auto_p"]] < 0.05),
        Localized_permutation = isTRUE(lp[["Perm_p"]] < 0.05))
    }))
    power_rows[[length(power_rows) + 1]] <- data.frame(Pair = pr, Measure = ms, Break_size_SD = dl,
                                                       t(colMeans(rej)), Draws = length(locs))
  }
}
tabE7 <- dplyr::bind_rows(power_rows)
write_tab(tabE7, appx_tab, "TableE7_power_simulation")
t7b <- as.data.frame(tabE7 %>% dplyr::group_by(Measure, Break_size_SD) %>%
  dplyr::summarise(dplyr::across(c(HAC_lag10, HAC_auto, Localized_permutation), ~ round(mean(.x), 3)),
                   .groups = "drop"))
write_tab(t7b, main_tab, "Table7_PanelB_rejection_rates")
note("Table 7: Panel A: localized permutation test, +/-", event_window_obs, " trading days, ",
     n_perm, " placebo dates; rank = position of the event's own pair among the 15 AI-utility ",
     "pairs by |standardized change| (1 = largest). Panel B: share of rejections at 5% when a ",
     "step of the given size (in SDs of the series) is added at a random date; size 0 = false-",
     "positive rate. Averages over the ", length(treated_pairs), " contract pairs, ",
     n_power_dates, " random dates each.")

## ---- Table E2: FERC rehearing vs tariff week -------------------------------
tabE2 <- dplyr::bind_rows(lapply(pairs15$Pair, function(pr) dplyr::bind_rows(lapply(c("NPDC", "PCI"), function(ms) {
  d <- get_series(pr, ms)
  d$post_ferc <- as.integer(d$Date >= ferc_dates[2])
  d$tariff_pulse <- as.integer(d$Date >= tariff_pulse_start & d$Date <= tariff_pulse_end)
  m <- lm(Value ~ post_ferc + tariff_pulse, data = d)
  h <- lmtest::coeftest(m, vcov = sandwich::NeweyWest(m, lag = NULL, prewhite = TRUE))
  data.frame(Pair = pr, Measure = ms, Contract_pair = pr %in% treated_pairs,
             FERC_coef = round(coef_p(h, "post_ferc", 1), 3), FERC_p = round(coef_p(h, "post_ferc"), 3),
             Tariff_coef = round(coef_p(h, "tariff_pulse", 1), 3), Tariff_p = round(coef_p(h, "tariff_pulse"), 4))
}))))
write_tab(tabE2, appx_tab, "TableE2_FERC_vs_tariff")

## ---- Table E3: tariff week, control pairs vs AI-utility pairs --------------
ctrl_names <- sapply(control_pairs, paste, collapse = "-")
tabE3 <- dplyr::bind_rows(lapply(c(ctrl_names, pairs15$Pair), function(pr) dplyr::bind_rows(lapply(c("NPDC", "PCI"), function(ms) {
  d <- get_series(pr, ms)
  ctr <- which.min(abs(as.numeric(d$Date - tariff_pulse_start)))
  lp <- localized_perm(d$Value, ctr)
  data.frame(Pair = pr, Measure = ms,
             Group = ifelse(pr %in% ctrl_names, "Control pair",
                            ifelse(pr %in% treated_pairs, "Contract pair", "AI-utility, no contract")),
             Change = round(lp[["Real_diff"]], 3), Permutation_p = round(lp[["Perm_p"]], 3))
}))))
write_tab(tabE3, appx_tab, "TableE3_tariff_week_placebo")

## ---- Table E4: Bai-Perron breaks --------------------------------------------
break_rows <- list()
for (pr in pairs15$Pair) for (ms in c("NPDC", "PCI")) {
  d <- get_series(pr, ms)
  bp <- tryCatch(strucchange::breakpoints(ts(d$Value) ~ 1, h = 0.15), error = function(e) NULL)
  if (is.null(bp) || all(is.na(bp$breakpoints))) next
  for (b in bp$breakpoints) {
    bd <- d$Date[b]; dd <- abs(as.numeric(bd - events$Date))
    break_rows[[length(break_rows) + 1]] <- data.frame(
      Pair = pr, Measure = ms, Contract_pair = pr %in% treated_pairs, Break_date = as.character(bd),
      Nearest_event = events$Event[which.min(dd)], Days_to_nearest_event = min(dd),
      Days_to_own_contract = if (pr %in% treated_pairs) min(abs(as.numeric(bd - contracts$Date[contracts$Pair %in% pr]))) else NA)
  }
}
write_tab(dplyr::bind_rows(break_rows), appx_tab, "TableE4_BaiPerron_breaks")

## ---- Tables E5-E6: VIX regimes ----------------------------------------------
vix_series <- as.numeric(prices[dates, "VIX"])
regime_df <- data.frame(Date = dates, Regime = ifelse(vix_series > median(vix_series), "High-volatility", "Low-volatility"))
pl_reg <- dplyr::left_join(panel_long, regime_df, by = "Date")
tabE5 <- as.data.frame(pl_reg %>% dplyr::filter(Pair %in% pairs15$Pair) %>%
  dplyr::group_by(Pair, Measure, Regime) %>%
  dplyr::summarise(Mean = round(mean(Value), 3), SD = round(sd(Value), 3), N = dplyr::n(), .groups = "drop"))
write_tab(tabE5, appx_tab, "TableE5_VIX_regime_summary")
tabE6 <- dplyr::bind_rows(lapply(pairs15$Pair, function(pr) {
  d <- pl_reg[pl_reg$Pair == pr & pl_reg$Measure == "NPDC", ]
  d$post <- as.integer(d$Date >= ferc_dates[2]); d$high <- as.integer(d$Regime == "High-volatility")
  m <- lm(Value ~ post * high, data = d)
  h <- lmtest::coeftest(m, vcov = sandwich::NeweyWest(m, lag = NULL, prewhite = TRUE))
  data.frame(Pair = pr, Contract_pair = pr %in% treated_pairs, Post_FERC_p = round(coef_p(h, "post"), 3),
             High_vol_p = round(coef_p(h, "high"), 3), Interaction_p = round(coef_p(h, "post:high"), 3))
}))
write_tab(tabE6, appx_tab, "TableE6_VIX_regime_interaction")

## ---- Table E8: OVX-threshold window (data-driven, not a dated event) -------
ovx_lvl <- as.numeric(prices[dates, "OVX"])
df_overlay <- data.frame(Date = dates, TCI = TCI, OVX = ovx_lvl)
ovx_p90 <- quantile(ovx_lvl, 0.90, na.rm = TRUE)
recent <- tail(df_overlay, 300)
ovx_start <- suppressWarnings(min(recent$Date[recent$OVX > ovx_p90]))
if (is.finite(ovx_start)) {
  whole_perm <- function(v, real) {
    n <- length(v); rng <- round(n * 0.1):round(n * 0.9)
    pl <- sapply(1:n_perm, function(i) { fb <- sample(rng, 1); mean(v[fb:n]) - mean(v[1:(fb - 1)]) })
    mean(abs(pl) >= abs(real))
  }
  tabE8 <- dplyr::bind_rows(lapply(pairs15$Pair, function(pr) {
    d <- get_series(pr, "NPDC"); h <- test_event_hac(d, ovx_start)
    data.frame(Pair = pr, Window_start = as.character(ovx_start),
               Mean_pre = round(h[["Mean_pre"]], 3), Mean_post = round(h[["Mean_post"]], 3),
               HAC_auto_p = round(h[["HAC_auto_p"]], 3),
               Permutation_p = round(whole_perm(d$Value, h[["Mean_post"]] - h[["Mean_pre"]]), 3))
  }))
  write_tab(tabE8, appx_tab, "TableE8_OVX_threshold_window")
  note("Table E8: window starts on the first date in the last 300 trading days on which OVX ",
       "exceeds its full-sample 90th percentile (", round(ovx_p90, 2), "): ", ovx_start, ".")
}
cat("Section 8 complete.\n\n")


## =================================================================
## SECTION 9: ROBUSTNESS SUMMARY (Table 8)
## =================================================================

core_summary <- function(R, label) {
  sy <- run_system(R, label)
  common <- intersect(colnames(R), names(tvp_static$NET))
  t3 <- sapply(c("0.05", "0.5", "0.95"), function(tau) tci_of(summarise_ct(sy$qstatic[[tau]][[sigma_base]])))
  row <- data.frame(Specification = label, N_obs = nrow(R), Start = as.character(min(zoo::index(R))),
                    TVP_mean_TCI = r2(mean(sy$TCI)), TVP_peak_date = as.character(sy$dates[which.max(sy$TCI)]),
                    NET_sign_agreement = round(mean(sign(sy$static$NET[common]) == sign(tvp_static$NET[common])), 3),
                    QVAR_TCI_0.05 = r2(t3[1]), QVAR_TCI_0.50 = r2(t3[2]), QVAR_TCI_0.95 = r2(t3[3]),
                    Tail_minus_median = r2(mean(t3[c(1, 3)]) - t3[2]))
  rr <- ri_test(pair_metric_tvp(sy$PCI), "TVP PCI", label)
  row$Contract_minus_nocontract_PCI <- rr$Difference
  row$Contract_RI_p <- rr$RI_p
  row
}
t8a <- dplyr::bind_rows(
  core_summary(returns_full, "baseline_trading_days"),
  core_summary(returns_hol, "holidays_kept_LOCF"),
  core_summary(returns_post, "post_TLN_listing"),
  core_summary(returns_mktadj, "market_adjusted"),
  core_summary(returns_nomkt, "excl_GSPC_VIX"))
write_tab(t8a, main_tab, "Table8_PanelA_robustness_data")

t8b <- dplyr::bind_rows(
  tabC1 %>% dplyr::filter(Horizon == nfore) %>%
    dplyr::transmute(Model = paste0("TVP-VAR(", Lag, "), forgetting factor ", Forgetting_factor),
                     Mean_TCI, Peak_date = Max_TCI_date, Corr_with_baseline, NET_sign_agreement,
                     Break_dates),
  data.frame(Model = paste0("Rolling-window VAR(", nlag, "), ", qvar_window, " days"),
             Mean_TCI = r2(mean(rv_tci)), Peak_date = as.character(rv_dates[which.max(rv_tci)]),
             Corr_with_baseline = round(cor(rv_join$A, rv_join$B), 3),
             NET_sign_agreement = round(mean(sign(colMeans(rollvar$NET)) == sign(colMeans(NET))), 3),
             Break_dates = paste(tci_breaks(rv_tci, rv_dates), collapse = "; ")))
write_tab(t8b, main_tab, "Table8_PanelB_robustness_model")
note("Table 8: Panel A QVAR columns use the centered Sigma(tau); Tail_minus_median = mean of the ",
     "two tail TCIs minus the median TCI; Contract RI_p as in Table 6. Panel B: H = ", nfore,
     "; correlations with the baseline TVP-VAR(1), forgetting factor 0.99, over common dates; ",
     "break dates from Bai-Perron on the TCI series (15% trimming).")
cat("Section 9 complete.\n\n")


## =================================================================
## SECTION 10: FIGURES
## =================================================================

theme_paper <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 13))
sigma_lab <- c(uncentered = "Uncentered \u03a3(\u03c4) (package default)", centered = "Centered \u03a3(\u03c4)")
save_fig <- function(p, folder, name, w, h, dpi = 300) ggsave(file.path(folder, paste0(name, ".png")), p, width = w, height = h, dpi = dpi)

make_circular_network <- function(fevd_pct, net_vec, title, edge_pctl = 0.5) {
  mat <- t(as.matrix(fevd_pct)); diag(mat) <- 0      # t(): edge i -> j means i sends to j
  off_vals <- mat[mat > 0]
  thresh <- if (length(off_vals) > 0) stats::quantile(off_vals, edge_pctl, na.rm = TRUE) else 0
  mat[mat < thresh] <- 0
  g <- igraph::graph_from_adjacency_matrix(mat, mode = "directed", weighted = TRUE, diag = FALSE)
  igraph::V(g)$NET <- net_vec[igraph::V(g)$name]
  igraph::V(g)$Direction <- ifelse(igraph::V(g)$NET >= 0, "Net transmitter (NET > 0)", "Net receiver (NET < 0)")
  igraph::V(g)$node_label <- paste0(igraph::V(g)$name, "\n(", sprintf("%+.1f", igraph::V(g)$NET), ")")
  lay <- ggraph::create_layout(g, layout = "linear", circular = TRUE)
  ggraph::ggraph(lay) +
    ggraph::geom_edge_arc(aes(width = weight, alpha = weight), strength = 0.25,
                          arrow = arrow(length = unit(2.2, "mm"), type = "closed"),
                          end_cap = ggraph::circle(5, "mm"), start_cap = ggraph::circle(3, "mm"),
                          color = "grey45") +
    ggraph::scale_edge_width(range = c(0.25, 3), name = "Spillover (%)") +
    ggraph::scale_edge_alpha(range = c(0.3, 0.9), guide = "none") +
    ggraph::geom_node_point(aes(color = Direction), size = 13) +
    ggraph::geom_node_text(aes(label = node_label), size = 2.9, fontface = "bold",
                           color = "white", lineheight = 0.85) +
    scale_color_manual(values = c("Net transmitter (NET > 0)" = "#b2182b",
                                  "Net receiver (NET < 0)" = "#2166ac"), name = NULL) +
    coord_fixed() + labs(title = title) + theme_void(base_size = 11) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", hjust = 0.5, size = 12))
}

## ---- Main text ------------------------------------------------------------
## Fig 1: TVP-VAR network
save_fig(make_circular_network(tvp_static$FEVD, tvp_static$NET,
                               "Connectedness network: TVP-VAR, full-sample average"),
         main_fig, "Fig1_network_TVPVAR", 8, 8, 400)

## Fig 2: dynamic TCI with event markers
df_tci <- data.frame(Date = dates, TCI = TCI)
ev_mark <- events[events$Date >= min(dates) & events$Date <= max(dates) &
                    events$Type %in% c("PPA announcement", "FERC order"), ]
ev_mark$Kind <- ifelse(ev_mark$Type == "FERC order", "FERC order", "Contract announcement")
ev_mark$Short <- sub(" \\(.*", "", sub(" PPA.*| Cumulus.*", "", ev_mark$Event))
ev_mark$Short[grepl("expansion", ev_mark$Event)] <- "AMZN-TLN expansion"
fig2 <- ggplot(df_tci, aes(Date, TCI)) +
  annotate("rect", xmin = tariff_pulse_start, xmax = tariff_pulse_end, ymin = -Inf, ymax = Inf,
           fill = "orange", alpha = 0.25) +
  geom_vline(data = ev_mark, aes(xintercept = Date, linetype = Kind), color = "grey35", linewidth = 0.4) +
  geom_line(color = "#1f4e79", linewidth = 0.6) +
  geom_text(data = ev_mark, aes(x = Date, y = max(TCI) + 2, label = Short), angle = 90, hjust = 1,
            vjust = -0.4, size = 2.6, color = "grey25", inherit.aes = FALSE) +
  scale_linetype_manual(values = c("Contract announcement" = "dotted", "FERC order" = "dashed"), name = NULL) +
  labs(title = "Dynamic total connectedness index (TVP-VAR)",
       subtitle = "Shaded: tariff week, 2-14 April 2025", x = NULL, y = "TCI (%)") + theme_paper
save_fig(fig2, main_fig, "Fig2_TCI_dynamic", 10, 5)

## Fig 4: TCI across quantiles vs the null
fig3 <- ggplot(grid_df, aes(Tau)) +
  geom_ribbon(aes(ymin = Null_p025, ymax = Null_p975), fill = "grey85") +
  geom_line(aes(y = Null_mean), color = "grey40", linetype = "dashed") +
  geom_line(aes(y = TCI), color = "#b2182b", linewidth = 0.8) + geom_point(aes(y = TCI), color = "#b2182b") +
  geom_hline(yintercept = 100, linetype = "dotted") +
  facet_wrap(~Sigma, labeller = labeller(Sigma = sigma_lab)) +
  labs(title = "Total connectedness across quantiles vs. a no-connectedness null",
       subtitle = "Red = data; grey band = 95% range of the null; dashed = null mean; dotted = even split",
       x = "\u03c4", y = "TCI (%)") + theme_paper
save_fig(fig3, main_fig, "Fig4_QVAR_TCI_by_quantile_vs_null", 10, 4.8)

## Fig 6: PCI of contract pairs vs the range of no-contract pairs
df_pci <- df_pairs %>% dplyr::filter(Pair %in% pairs15$Pair) %>%
  dplyr::mutate(Contract = Pair %in% treated_pairs)
band <- df_pci %>% dplyr::filter(!Contract) %>% dplyr::group_by(Date) %>%
  dplyr::summarise(lo = min(PCI), hi = max(PCI), med = median(PCI), .groups = "drop")
fig4 <- ggplot() +
  geom_ribbon(data = band, aes(Date, ymin = lo, ymax = hi), fill = "grey85") +
  geom_line(data = band, aes(Date, med), color = "grey40", linetype = "dashed") +
  geom_line(data = df_pci %>% dplyr::filter(Contract), aes(Date, PCI, color = Pair), linewidth = 0.6) +
  labs(title = "Pairwise connectedness: contract pairs vs. no-contract AI-utility pairs",
       subtitle = paste0("Grey band = range of the ", sum(!pairs15$Treated), " no-contract pairs; dashed = their median"),
       x = NULL, y = "PCI", color = NULL) + theme_paper
save_fig(fig4, main_fig, "Fig6_PCI_contract_vs_nocontract", 10, 5)

## Fig 5: QVAR networks by quantile (centered)
nets <- lapply(c("0.05", "0.5", "0.95"), function(tau) {
  sm <- summarise_ct(point_static[[tau]][[sigma_base]])
  make_circular_network(sm$FEVD, sm$NET, paste0("\u03c4 = ", tau))
})
fig5 <- patchwork::wrap_plots(nets, ncol = 3) + patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(title = "QVAR connectedness networks by quantile (centered \u03a3(\u03c4))") &
  theme(legend.position = "bottom")
save_fig(fig5, main_fig, "Fig5_QVAR_networks_by_quantile", 18, 7)

## Fig 3: dynamic NET, AI megacaps
df_net_ai <- reshape2::melt(data.frame(Date = dates, NET[, ai_vars]), id.vars = "Date",
                            variable.name = "Firm", value.name = "NET")
fig6 <- ggplot(df_net_ai, aes(Date, NET)) + geom_line(color = "#1f4e79", linewidth = 0.5) +
  geom_hline(yintercept = 0, linetype = "dotted") + facet_wrap(~Firm, ncol = 1, scales = "free_y") +
  labs(title = "Net total directional connectedness: AI megacaps (TVP-VAR)", x = NULL, y = "NET (%)") + theme_paper
save_fig(fig6, main_fig, "Fig3_NET_AI_megacaps", 8, 10)

## ---- Appendix figures ---------------------------------------------------------
## Fig A1: correlation matrix
cm <- reshape2::melt(cor(zoo::coredata(returns))); colnames(cm) <- c("Var1", "Var2", "Correlation")
figA1 <- ggplot(cm, aes(Var1, Var2, fill = Correlation)) + geom_tile() +
  geom_text(aes(label = sprintf("%.2f", Correlation)), size = 2.4) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) +
  labs(title = "Return correlation matrix", x = NULL, y = NULL) + theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(figA1, appx_fig, "FigA1_correlation_matrix", 7.5, 6.5)

## Fig C1: TVP-VAR TCI under alternative forgetting factors and lags (H = 10)
sens_df <- dplyr::bind_rows(lapply(names(sens_series)[grepl("_H10$", names(sens_series))], function(nm)
  data.frame(Date = dates, Spec = sub("_H10", "", nm), TCI = sens_series[[nm]])))
figC1 <- ggplot(sens_df, aes(Date, TCI, color = Spec)) + geom_line(linewidth = 0.4) +
  labs(title = "TCI under alternative forgetting factors (k) and lag orders, H = 10", x = NULL,
       y = "TCI (%)", color = NULL) + theme_paper
save_fig(figC1, appx_fig, "FigC1_TVPVAR_sensitivity", 10, 5)

## Fig C2: rolling QVAR TCI by quantile with the rolling-window null band
rn200 <- rnull_sum %>% dplyr::filter(Window == qvar_window, Sigma == sigma_base) %>%
  dplyr::mutate(Tau = as.character(Tau), x0 = min(qvar_dates), x1 = max(qvar_dates))
tau_lab <- function(x) paste0("\u03c4 = ", x)
figC2 <- ggplot(df_qvar_tci, aes(Date, TCI)) +
  geom_rect(data = rn200, aes(xmin = x0, xmax = x1, ymin = Null_p025, ymax = Null_p975),
            fill = "grey85", inherit.aes = FALSE) +
  geom_hline(data = rn200, aes(yintercept = Null_mean), linetype = "dashed", color = "grey40") +
  geom_line(color = "#1f4e79", linewidth = 0.45) +
  facet_wrap(~Tau, ncol = 1, labeller = as_labeller(tau_lab)) +
  labs(title = paste0("Rolling-window QVAR total connectedness (", qvar_window, "-day window, centered \u03a3(\u03c4))"),
       subtitle = "Grey band = 95% range, dashed = mean of the rolling-window null", x = NULL, y = "TCI (%)") + theme_paper
save_fig(figC2, appx_fig, "FigC2_rolling_QVAR_TCI_with_null", 9, 11)

## Fig C3: tail minus median, with the null gap for reference
gap_df <- reshape2::dcast(df_qvar_tci, Date ~ Tau, value.var = "TCI")
gap_long <- rbind(data.frame(Date = gap_df$Date, Tail = "Lower (0.05) minus median", Gap = gap_df[["0.05"]] - gap_df[["0.5"]]),
                  data.frame(Date = gap_df$Date, Tail = "Upper (0.95) minus median", Gap = gap_df[["0.95"]] - gap_df[["0.5"]]))
rn_gap <- data.frame(Tail = c("Lower (0.05) minus median", "Upper (0.95) minus median"),
                     Null_gap = c(rn200$Null_mean[rn200$Tau == "0.05"] - rn200$Null_mean[rn200$Tau == "0.5"],
                                  rn200$Null_mean[rn200$Tau == "0.95"] - rn200$Null_mean[rn200$Tau == "0.5"]))
figC3 <- ggplot(gap_long, aes(Date, Gap)) + geom_line(color = "darkorange", linewidth = 0.55) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_hline(data = rn_gap, aes(yintercept = Null_gap), linetype = "dashed", color = "grey40") +
  facet_wrap(~Tail, ncol = 1) +
  labs(title = "Rolling-window tail minus median TCI (centered \u03a3(\u03c4))",
       subtitle = "Dashed = gap produced by the rolling-window null", x = NULL, y = "TCI difference") + theme_paper
save_fig(figC3, appx_fig, "FigC3_rolling_QVAR_tail_minus_median", 9, 6)

## Figs C4-C6: rolling QVAR NET at 0.05, 0.50, 0.95 (AI and utility variables)
for (spec in list(list("0.05", "FigC4", "lower quantile (\u03c4 = 0.05)"),
                  list("0.5", "FigC5", "median (\u03c4 = 0.50)"),
                  list("0.95", "FigC6", "upper quantile (\u03c4 = 0.95)"))) {
  nm <- qvar_dyn[[spec[[1]]]][[sigma_base]]$NET
  dfn <- reshape2::melt(data.frame(Date = qvar_dates, nm[, ai_utility_vars, drop = FALSE]),
                        id.vars = "Date", variable.name = "Variable", value.name = "NET")
  fp <- ggplot(dfn, aes(Date, NET)) + geom_line(color = "#1f4e79", linewidth = 0.4) +
    geom_hline(yintercept = 0, linetype = "dotted") + facet_wrap(~Variable, ncol = 2, scales = "free_y") +
    labs(title = paste("Rolling-window QVAR net connectedness at the", spec[[3]]),
         subtitle = "Centered \u03a3(\u03c4)", x = NULL, y = "NET (%)") + theme_paper
  save_fig(fp, appx_fig, paste0(spec[[2]], "_rolling_QVAR_NET_tau", spec[[1]]), 9, 10)
}

## Fig D1: NPDC of the contract pairs (AI firm minus utility)
figD1 <- ggplot(df_pairs %>% dplyr::filter(Pair %in% treated_pairs), aes(Date, NPDC)) +
  geom_vline(xintercept = contract_lines, linetype = "dotted", color = "grey60", linewidth = 0.3) +
  geom_line(color = "#1f4e79", linewidth = 0.5) + geom_hline(yintercept = 0, linetype = "dotted") +
  facet_wrap(~Pair, ncol = 1, scales = "free_y") +
  labs(title = "Net pairwise directional connectedness: contract pairs (AI firm minus utility)",
       x = NULL, y = "NPDC (%)") + theme_paper
save_fig(figD1, appx_fig, "FigD1_NPDC_contract_pairs", 8, 9)

## Fig E1: TCI vs OVX
figE1 <- ggplot(df_overlay, aes(Date)) +
  geom_line(aes(y = TCI, color = "TCI"), linewidth = 0.6) +
  geom_line(aes(y = OVX / max(OVX, na.rm = TRUE) * max(TCI), color = "OVX (rescaled)"), linewidth = 0.5, alpha = 0.7) +
  { if (is.finite(ovx_start)) geom_vline(xintercept = ovx_start, linetype = "dashed", color = "grey40") } +
  labs(title = "Total connectedness vs. oil volatility (OVX)", subtitle = "Dashed = start of the OVX-threshold window",
       x = NULL, y = "TCI (%)", color = NULL) + theme_paper
save_fig(figE1, appx_fig, "FigE1_TCI_vs_OVX", 9, 4.5)

## Fig E2: event-window TCI (+/- 60 trading days), one panel per event
ev_plot <- events[events$Date >= min(dates) & events$Date <= max(dates), ]
ew <- dplyr::bind_rows(lapply(seq_len(nrow(ev_plot)), function(i) {
  c0 <- which.min(abs(as.numeric(dates - ev_plot$Date[i])))
  w <- max(1, c0 - event_window_obs):min(length(dates), c0 + event_window_obs)
  data.frame(Event = paste0(ev_plot$Event[i], " (", ev_plot$Date[i], ")"), Day = w - c0, TCI = TCI[w])
}))
figE2 <- ggplot(ew, aes(Day, TCI)) + geom_line(color = "#1f4e79", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "steelblue") +
  facet_wrap(~Event, ncol = 2, scales = "free_y") +
  labs(title = paste0("TCI around each event (\u00b1", event_window_obs, " trading days)"),
       x = "Trading days relative to event", y = "TCI (%)") + theme_paper +
  theme(strip.text = element_text(size = 8))
save_fig(figE2, appx_fig, "FigE2_event_windows", 10, 12)

## Fig E3: wavelet coherence (contract pairs + two no-contract pairs)
if (requireNamespace("biwavelet", quietly = TRUE)) {
  wtc_pairs <- c(pairs_of_interest, list(c("NVDA", "VST"), c("GOOGL", "CEG")))
  wtc_results <- cached(paste0("wavelet_", n_null), {
    r <- lapply(wtc_pairs, function(p) {
      t_idx <- seq_len(nrow(returns))
      biwavelet::wtc(cbind(t_idx, as.numeric(returns[, p[1]])),
                     cbind(t_idx, as.numeric(returns[, p[2]])), nrands = 300)
    })
    names(r) <- sapply(wtc_pairs, paste, collapse = "_"); r
  })
  idx_of <- function(dv) sapply(dv[dv >= min(dates) & dv <= max(dates)], function(d) which.min(abs(dates - d)))
  for (j in seq_along(wtc_results)) {
    key <- names(wtc_results)[j]
    png(file.path(appx_fig, paste0("FigE3", letters[j], "_wavelet_", key, ".png")), width = 2400, height = 1400, res = 200)
    plot(wtc_results[[key]], plot.cb = TRUE, plot.phase = TRUE, lty.coi = 1, col.coi = "grey",
         lwd.coi = 2, lwd.sig = 2, arrow.lwd = 0.03, arrow.len = 0.12,
         ylab = "Period (trading days)", xlab = "Time (trading day index)",
         main = paste0("Wavelet coherence: ", gsub("_", " - ", key)))
    abline(v = idx_of(ferc_dates), col = "firebrick", lty = 2, lwd = 2)
    abline(v = idx_of(contract_lines), col = "grey30", lty = 3, lwd = 1.5)
    dev.off()
  }
  note("Fig E3: wavelet coherence of daily returns, 300 Monte Carlo randomizations; red dashed = FERC orders, grey dotted = contract announcements.")
}
cat("Section 10 complete.\n\n")


## =================================================================
## SECTION 11: NOTES, EXCEL WORKBOOK, SESSION INFO
## =================================================================

note("General: sample ", min(dates_full), " to ", max(dates_full), " (", nrow(returns_full),
     " daily returns; common start set by TLN's first price, ", first_obs[["TLN"]], "). ",
     nrow(holidays), " US exchange holidays removed; remaining trading-day gaps filled with the last ",
     "available price (Table A2). Rolling QVAR window = ",
     qvar_window, " days.")
writeLines(table_notes, file.path(out_dir, "Table_notes.txt"))

if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  for (nm in names(final_tables)) {
    sh <- substr(sub("_.*", "", nm), 1, 31)
    sh <- if (grepl("Panel", nm)) substr(paste0(sh, "_", sub(".*_(Panel[A-C]).*", "\\1", nm)), 1, 31) else sh
    openxlsx::addWorksheet(wb, sh)
    openxlsx::writeData(wb, sh, nm, startRow = 1)
    openxlsx::writeData(wb, sh, final_tables[[nm]], startRow = 3)
  }
  openxlsx::saveWorkbook(wb, file.path(out_dir, "All_tables.xlsx"), overwrite = TRUE)
}
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

cat("=================================================================\n")
cat("PIPELINE FINISHED. Outputs under:", out_dir, "\n")
cat(" Main_text/Tables  :", length(list.files(main_tab)), "files\n")
cat(" Main_text/Figures :", length(list.files(main_fig)), "files\n")
cat(" Online_appendix/Tables  :", length(list.files(appx_tab)), "files\n")
cat(" Online_appendix/Figures :", length(list.files(appx_fig)), "files\n")
cat(" Table_notes.txt, All_tables.xlsx, Data/, cache/\n")
cat("=================================================================\n")
