# ============================================================================
# 16_dma_dietary_lifestyle_extraction.R
# Extracts the dietary, lifestyle, medication and six-level race/ethnicity
# variables used in the DMA--uric acid adjusted models: 30-day seafood
# frequency, 24-hour dietary protein, alcohol, physical activity, urate-lowering
# therapy use, and the six-level race/ethnicity classification.
#
# Script 13 harmonises the exposure, outcome and core covariates but does not
# download the dietary (DR1TOT), physical-activity (PAQ) or prescription
# (RXQ_RX) tables, so those columns are absent from its output. This script
# downloads them and merges them into the analytic sample.
#
# Output: dma_uric_acid_outputs/dma_multicycle_harmonised_aug.rds
#         (analytic sample + seafood_freq, any_seafood, protein_g2, alcohol_g,
#         pa_meets2, on_ult2, race6lab)
# ============================================================================

suppressMessages({
  library(nhanesA)
  library(tidyverse)
})

REPO_DIR <- getwd()
OUT_DIR <- file.path(REPO_DIR, "dma_uric_acid_outputs")
CACHE   <- file.path(OUT_DIR, "diet_cache")
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)

base <- readRDS(file.path(OUT_DIR, "dma_multicycle_harmonised.rds"))
cat(sprintf("Base harmonised: %d rows, %d analytic\n", nrow(base), sum(base$analytic)))

cycles <- list(
  list(label = "2005-2006", s = "_D"),
  list(label = "2007-2008", s = "_E"),
  list(label = "2009-2010", s = "_F"),
  list(label = "2011-2012", s = "_G"),
  list(label = "2013-2014", s = "_H"),
  list(label = "2015-2016", s = "_I"),
  list(label = "2017-2018", s = "_J")
)

as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

safe_nhanes <- function(tbl, max_retries = 3) {
  for (i in seq_len(max_retries)) {
    res <- tryCatch({ setTimeLimit(elapsed = 120, transient = TRUE); nhanes(tbl) },
                    error = function(e) NULL)
    if (!is.null(res) && nrow(res) > 0) return(res)
    Sys.sleep(2)
  }
  NULL
}

# Urate-lowering therapy drug names (NOT colchicine -- that is flare-only)
ULT_PATTERNS <- paste(c("allopurinol", "febuxostat", "probenecid",
                        "lesinurad", "pegloticase", "rasburicase",
                        "sulfinpyrazone"), collapse = "|")

extract_aug <- function(cyc) {
  s <- cyc$s; label <- cyc$label
  cf <- file.path(CACHE, paste0("aug_", gsub("-", "_", label), ".rds"))
  if (file.exists(cf)) { cat(sprintf("[%s] cache\n", label)); return(readRDS(cf)) }
  cat(sprintf("\n==== %s ====\n", label))

  # ---- Dietary day-1 total (protein, alcohol, 30-day fish/shellfish) ----
  dr <- safe_nhanes(paste0("DR1TOT", s))
  if (is.null(dr)) dr <- safe_nhanes(paste0("DRXTOT", s))  # older naming
  seqn <- if (!is.null(dr)) as_num(dr$SEQN) else numeric(0)

  getc <- function(df, col) if (!is.null(df) && col %in% names(df)) as_num(df[[col]]) else rep(NA_real_, if (!is.null(df)) nrow(df) else 0)

  protein_g2 <- getc(dr, "DR1TPROT"); if (all(is.na(protein_g2))) protein_g2 <- getc(dr, "DRXTPROT")
  alcohol_g  <- getc(dr, "DR1TALCO"); if (all(is.na(alcohol_g)))  alcohol_g  <- getc(dr, "DRXTALCO")

  # 30-day seafood frequency: sum of times each fish/shellfish type eaten.
  # DRD350*Q = shellfish counts; DRD370*Q = fish counts. Special codes
  # (>=7000 refused/dont-know) -> NA; missing within an eater -> 0.
  if (!is.null(dr)) {
    qcols <- grep("^DRD3(5|7)0[A-V]Q$", names(dr), value = TRUE)
    drd340 <- getc(dr, "DRD340")  # ate shellfish past 30d (1 yes / 2 no)
    drd360 <- getc(dr, "DRD360")  # ate fish past 30d      (1 yes / 2 no)
    if (length(qcols) > 0) {
      qmat <- sapply(qcols, function(cc) {
        v <- getc(dr, cc); v[!is.na(v) & v >= 7000] <- NA; v
      })
      if (is.null(dim(qmat))) qmat <- matrix(qmat, ncol = 1)
      asked <- !is.na(drd340) | !is.na(drd360)
      seafood_freq <- ifelse(asked, rowSums(qmat, na.rm = TRUE), NA_real_)
    } else {
      seafood_freq <- rep(NA_real_, nrow(dr))
    }
    any_seafood <- ifelse(!is.na(drd340) | !is.na(drd360),
                          as.integer((!is.na(drd340) & drd340 == 1) |
                                     (!is.na(drd360) & drd360 == 1)), NA_integer_)
  } else {
    seafood_freq <- numeric(0); any_seafood <- integer(0)
  }

  diet <- tibble(SEQN = seqn, protein_g2 = protein_g2, alcohol_g = alcohol_g,
                 seafood_freq = seafood_freq, any_seafood = any_seafood)
  cat(sprintf("  diet: %d rows | protein non-NA %d | alcohol %d | seafood_freq %d\n",
              nrow(diet), sum(!is.na(diet$protein_g2)), sum(!is.na(diet$alcohol_g)),
              sum(!is.na(diet$seafood_freq))))

  # ---- Physical activity (GPAQ format, 2007-08 onward) ----
  paq <- safe_nhanes(paste0("PAQ", s))
  if (!is.null(paq) && all(c("PAQ650", "PAQ665") %in% names(paq))) {
    vig_rec  <- getc(paq, "PAQ650"); vig_d <- getc(paq, "PAQ655"); vig_m <- getc(paq, "PAD660")
    mod_rec  <- getc(paq, "PAQ665"); mod_d <- getc(paq, "PAQ670"); mod_m <- getc(paq, "PAD675")
    clip <- function(x){ x[!is.na(x) & x >= 7000] <- NA; x }
    vig_d <- clip(vig_d); vig_m <- clip(vig_m); mod_d <- clip(mod_d); mod_m <- clip(mod_m)
    vig_wk <- ifelse(!is.na(vig_rec) & vig_rec == 1, ifelse(!is.na(vig_d) & !is.na(vig_m), vig_d * vig_m, NA), 0)
    mod_wk <- ifelse(!is.na(mod_rec) & mod_rec == 1, ifelse(!is.na(mod_d) & !is.na(mod_m), mod_d * mod_m, NA), 0)
    asked_pa <- !is.na(vig_rec) | !is.na(mod_rec)
    pa_meets2 <- ifelse(asked_pa, as.integer((vig_wk * 2 + mod_wk) >= 150), NA_integer_)
    pa <- tibble(SEQN = as_num(paq$SEQN), pa_meets2 = pa_meets2)
  } else {
    pa <- tibble(SEQN = if (!is.null(paq)) as_num(paq$SEQN) else numeric(0),
                 pa_meets2 = if (!is.null(paq)) rep(NA_integer_, nrow(paq)) else integer(0))
  }
  cat(sprintf("  PA: %d rows | meets non-NA %d\n", nrow(pa), sum(!is.na(pa$pa_meets2))))

  # ---- Urate-lowering therapy from prescription file ----
  rx <- safe_nhanes(paste0("RXQ_RX", s))
  if (!is.null(rx) && "RXDDRUG" %in% names(rx)) {
    drug <- tolower(as.character(rx$RXDDRUG))
    ult_flag <- grepl(ULT_PATTERNS, drug)
    ult <- tibble(SEQN = as_num(rx$SEQN), ult = as.integer(ult_flag)) %>%
      group_by(SEQN) %>% summarise(on_ult2 = as.integer(any(ult == 1, na.rm = TRUE)), .groups = "drop")
  } else {
    ult <- tibble(SEQN = numeric(0), on_ult2 = integer(0))
  }
  cat(sprintf("  ULT users this cycle: %d\n", sum(ult$on_ult2, na.rm = TRUE)))

  # ---- Fine race (RIDRETH3 -> 6 levels incl NH Asian; else RIDRETH1) ----
  demo <- safe_nhanes(paste0("DEMO", s))
  if (!is.null(demo)) {
    if ("RIDRETH3" %in% names(demo)) {
      rc <- as.character(demo$RIDRETH3); rn <- as_num(demo$RIDRETH3)
      race6lab <- case_when(
        rn == 1 | grepl("Mexican", rc) ~ "Mexican American",
        rn == 2 | grepl("Other Hispanic", rc) ~ "Other Hispanic",
        rn == 3 | grepl("Non-Hispanic White", rc) ~ "NH White",
        rn == 4 | grepl("Non-Hispanic Black", rc) ~ "NH Black",
        rn == 6 | grepl("Non-Hispanic Asian", rc) ~ "NH Asian",
        TRUE ~ "Other")
    } else {
      rc <- as.character(demo$RIDRETH1); rn <- as_num(demo$RIDRETH1)
      race6lab <- case_when(
        rn == 1 | grepl("Mexican", rc) ~ "Mexican American",
        rn == 2 | grepl("Other Hispanic", rc) ~ "Other Hispanic",
        rn == 3 | grepl("Non-Hispanic White", rc) ~ "NH White",
        rn == 4 | grepl("Non-Hispanic Black", rc) ~ "NH Black",
        TRUE ~ "Other")  # pre-2011: NH Asian folded into Other
    }
    rdf <- tibble(SEQN = as_num(demo$SEQN), race6lab = race6lab)
  } else {
    rdf <- tibble(SEQN = numeric(0), race6lab = character(0))
  }

  out <- diet %>%
    full_join(pa, by = "SEQN") %>%
    full_join(ult, by = "SEQN") %>%
    full_join(rdf, by = "SEQN") %>%
    mutate(cycle = label)

  saveRDS(out, cf)
  out
}

aug_list <- lapply(cycles, extract_aug)
aug <- bind_rows(aug_list)
cat(sprintf("\nStacked augmentation: %d rows\n", nrow(aug)))

# ULT defaults to 0 (not on therapy) when person had a prescription file row
# but no ULT match is handled above; people absent from RXQ_RX are NA -> set 0
aug$on_ult2[is.na(aug$on_ult2)] <- 0L

# Merge onto base by SEQN (unique across NHANES cycles)
merged <- base %>%
  left_join(aug %>% select(-cycle), by = "SEQN")

# Coverage report on analytic sample
a <- merged[merged$analytic == TRUE, ]
rep_cov <- function(v) sprintf("  %-14s non-NA %5d / %d (%.0f%%)",
                               v, sum(!is.na(a[[v]])), nrow(a), 100 * mean(!is.na(a[[v]])))
cat("\n=== Augmented coverage in analytic sample ===\n")
for (v in c("protein_g2", "alcohol_g", "seafood_freq", "any_seafood",
            "pa_meets2", "race6lab")) cat(rep_cov(v), "\n")
cat(sprintf("  on_ult2 users: %d\n", sum(a$on_ult2, na.rm = TRUE)))
cat("\nrace6lab table (analytic):\n"); print(table(a$race6lab, useNA = "ifany"))
cat("\nseafood_freq summary (analytic):\n"); print(summary(a$seafood_freq))
cat("\nby-cycle seafood_freq non-NA:\n"); print(tapply(!is.na(a$seafood_freq), a$cycle, sum))
cat("\nby-cycle pa_meets2 non-NA:\n");   print(tapply(!is.na(a$pa_meets2), a$cycle, sum))

saveRDS(merged, file.path(OUT_DIR, "dma_multicycle_harmonised_aug.rds"))
cat("\nSaved data/multicycle_harmonised_aug.rds\n")
