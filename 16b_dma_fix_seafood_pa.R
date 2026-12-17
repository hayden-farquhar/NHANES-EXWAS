# ============================================================================
# 16b_dma_fix_seafood_pa.R
# Re-extracts seafood_freq / any_seafood / pa_meets2 using raw (untranslated)
# NHANES codes. The gate variables DRD340/DRD360 and PAQ650/PAQ665 are returned
# as "Yes"/"No" text under nhanesA's default translation, which collapses to NA
# when read as numeric codes.
# Merges the corrected columns into
# dma_uric_acid_outputs/dma_multicycle_harmonised_aug.rds.
# ============================================================================

suppressMessages({ library(nhanesA); library(tidyverse) })

REPO_DIR <- getwd()
OUT_DIR <- file.path(REPO_DIR, "dma_uric_acid_outputs")
as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

safe_raw <- function(tbl) {
  for (i in 1:3) {
    r <- tryCatch({ setTimeLimit(elapsed = 120, transient = TRUE);
                    nhanes(tbl, translated = FALSE) }, error = function(e) NULL)
    if (!is.null(r) && nrow(r) > 0) return(r)
    Sys.sleep(2)
  }
  NULL
}

cycles <- list(c("2005-2006","_D"), c("2007-2008","_E"), c("2009-2010","_F"),
               c("2011-2012","_G"), c("2013-2014","_H"), c("2015-2016","_I"),
               c("2017-2018","_J"))

getc <- function(df, col) if (!is.null(df) && col %in% names(df)) as_num(df[[col]]) else rep(NA_real_, if (!is.null(df)) nrow(df) else 0)

fix_one <- function(cc) {
  label <- cc[1]; s <- cc[2]
  cat(sprintf("==== %s ====\n", label))
  dr <- safe_raw(paste0("DR1TOT", s)); if (is.null(dr)) dr <- safe_raw(paste0("DRXTOT", s))
  sf <- tibble(SEQN = numeric(0), seafood_freq = numeric(0), any_seafood = integer(0))
  if (!is.null(dr)) {
    drd340 <- getc(dr, "DRD340"); drd360 <- getc(dr, "DRD360")
    qcols <- grep("^DRD3(5|7)0[A-V]Q$", names(dr), value = TRUE)
    if (length(qcols) > 0) {
      qmat <- sapply(qcols, function(k){ v <- getc(dr,k); v[!is.na(v) & v >= 7000] <- NA; v })
      if (is.null(dim(qmat))) qmat <- matrix(qmat, ncol = 1)
      asked <- !is.na(drd340) | !is.na(drd360)
      seafood_freq <- ifelse(asked, rowSums(qmat, na.rm = TRUE), NA_real_)
    } else seafood_freq <- rep(NA_real_, nrow(dr))
    any_seafood <- ifelse(!is.na(drd340) | !is.na(drd360),
                          as.integer((!is.na(drd340)&drd340==1)|(!is.na(drd360)&drd360==1)), NA_integer_)
    sf <- tibble(SEQN = as_num(dr$SEQN), seafood_freq = seafood_freq, any_seafood = any_seafood)
  }
  paq <- safe_raw(paste0("PAQ", s))
  pa <- tibble(SEQN = numeric(0), pa_meets2 = integer(0))
  if (!is.null(paq) && all(c("PAQ650","PAQ665") %in% names(paq))) {
    vr<-getc(paq,"PAQ650"); vd<-getc(paq,"PAQ655"); vm<-getc(paq,"PAD660")
    mr<-getc(paq,"PAQ665"); md<-getc(paq,"PAQ670"); mm<-getc(paq,"PAD675")
    clip<-function(x){x[!is.na(x)&x>=7000]<-NA;x}; vd<-clip(vd);vm<-clip(vm);md<-clip(md);mm<-clip(mm)
    vw<-ifelse(!is.na(vr)&vr==1, ifelse(!is.na(vd)&!is.na(vm), vd*vm, NA), 0)
    mw<-ifelse(!is.na(mr)&mr==1, ifelse(!is.na(md)&!is.na(mm), md*mm, NA), 0)
    asked<-!is.na(vr)|!is.na(mr)
    pa<-tibble(SEQN=as_num(paq$SEQN), pa_meets2=ifelse(asked, as.integer((vw*2+mw)>=150), NA_integer_))
  }
  cat(sprintf("  seafood_freq non-NA %d | any_seafood %d | pa_meets2 %d\n",
              sum(!is.na(sf$seafood_freq)), sum(!is.na(sf$any_seafood)), sum(!is.na(pa$pa_meets2))))
  full_join(sf, pa, by = "SEQN")
}

fix <- bind_rows(lapply(cycles, fix_one))

aug <- readRDS(file.path(OUT_DIR, "dma_multicycle_harmonised_aug.rds"))
aug <- aug %>% select(-any_of(c("seafood_freq","any_seafood","pa_meets2"))) %>%
  left_join(fix, by = "SEQN")

a <- aug[aug$analytic == TRUE, ]
cat("\n=== corrected coverage (analytic) ===\n")
for (v in c("seafood_freq","any_seafood","pa_meets2"))
  cat(sprintf("  %-13s non-NA %5d / %d (%.0f%%)\n", v, sum(!is.na(a[[v]])), nrow(a), 100*mean(!is.na(a[[v]]))))
cat("\nseafood_freq summary (analytic):\n"); print(summary(a$seafood_freq))
cat("by-cycle seafood non-NA:\n"); print(tapply(!is.na(a$seafood_freq), a$cycle, sum))
cat("by-cycle pa_meets2 non-NA:\n"); print(tapply(!is.na(a$pa_meets2), a$cycle, sum))

saveRDS(aug, file.path(OUT_DIR, "dma_multicycle_harmonised_aug.rds"))
cat("\nUpdated data/multicycle_harmonised_aug.rds\n")
