# Author: Ilya Kashnitsky
# Prepare the example data for the TOPALS vignette and examples:
#   * dk_mun_counts  -- Danish municipal deaths and exposures, 2015-19, ages 0-99
#   * hmd_std_logmx  -- smooth pooled HMD log-mortality standard, 2015, ages 0-99
# Source: https://github.com/ikashnitsky/mun-non-surv (Kashnitsky 2025, PSP)
#   dat/dk_mun_pooled_raw.rda    -- built from Statistics Denmark tables FOD207, BY2
#   dat/hmd_pooled_std_smooth.rda -- built from the Human Mortality Database
###############################################################################

# path to a local clone of https://github.com/ikashnitsky/mun-non-surv
mns <- "~/mun-non-surv"

load(file.path(mns, "dat", "dk_mun_pooled_raw.rda"))     # dk_mun_pooled
load(file.path(mns, "dat", "hmd_pooled_std_smooth.rda")) # hmd_pooled_std_smooth

# municipal counts: 5-year pooled period 2015-19, females and males
dk <- as.data.frame(dk_mun_pooled)
dk <- dk[dk$period == "2015-19" & dk$sex %in% c("f", "m"), ]
dk_mun_counts <- data.frame(
  id        = dk$id,
  name      = dk$name,
  Sex       = dk$sex,
  Age       = as.integer(dk$age),
  Deaths    = as.integer(round(dk$death)),
  Exposures = dk$exposure,
  stringsAsFactors = FALSE
)
dk_mun_counts <- dk_mun_counts[order(dk_mun_counts$id,
                                     dk_mun_counts$Sex,
                                     dk_mun_counts$Age), ]
rownames(dk_mun_counts) <- NULL
stopifnot(all(table(dk_mun_counts$id, dk_mun_counts$Sex) == 100))

# NB: in mun-non-surv the HMD period labelled "2015-19" was recoded with
# `2015:1019`, which matches the single year 2015 only; we label it honestly.
hmd <- as.data.frame(hmd_pooled_std_smooth)
hmd <- hmd[hmd$period == "2015-19" & hmd$age < 100, ]
hmd_std_logmx <- data.frame(
  Sex   = hmd$sex,
  Age   = as.integer(hmd$age),
  logmx = hmd$logmx_std,
  stringsAsFactors = FALSE
)
hmd_std_logmx <- hmd_std_logmx[order(hmd_std_logmx$Sex, hmd_std_logmx$Age), ]
rownames(hmd_std_logmx) <- NULL
stopifnot(all(table(hmd_std_logmx$Sex) == 100))

save(dk_mun_counts, file = "data/dk_mun_counts.rda", compress = "xz")
save(hmd_std_logmx, file = "data/hmd_std_logmx.rda", compress = "xz")
