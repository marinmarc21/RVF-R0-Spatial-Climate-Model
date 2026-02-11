library(terra)

# ============================================================
# 0) PATHS
# ============================================================
temp_dir <- "D:/Rift Valley Outbreak/africa_tmean_LTM_Average 1/africa_tmean_LTM_Average"
prec_dir <- "D:/Rift Valley Outbreak/pr_LTM_Average 1/pr_LTM_Average/"
dir      <- "D:/Rift Valley Outbreak/Study area/"

liv_fp   <- file.path(dir, "Livestock Raster EAC.tif")
luc_fp   <- file.path(dir, "LULC EAC.tif")

out_r0   <- file.path(dir, "RFV_R0_monthly_NGM_LUC_Livestock3")
out_r0Liv<- file.path(dir, "RFV_R0_monthly_NGM_LUC_LivestockFiltered3")

dir.create(out_r0,    showWarnings = FALSE, recursive = TRUE)
dir.create(out_r0Liv, showWarnings = FALSE, recursive = TRUE)

months <- month.abb
eps <- 1e-12

# ============================================================
# 1) PARAMETERS (EDIT when you have final values)
# ============================================================
par <- list(
  # Livestock parameters (placeholders where unknown)
  gamma_L = 1/7,         # infectious period 7 days
  mu_L    = 1/(5*365),   # natural mortality (placeholder)
  alpha_L = 0.0005,      # disease abortion/death (placeholder)
  sigma_L = 1/3,         # livestock incubation (placeholder)
  
  # Transmission probabilities per bite (placeholders)
  b_AL = 0.25, b_CL = 0.20,  # vector -> livestock
  c_LA = 0.20, c_LC = 0.15   # livestock -> vector
)

clip01 <- function(x) pmin(1, pmax(0, x))

# ============================================================
# 2) LOAD MONTHLY CLIMATE (12 layers each)
# ============================================================
t_files <- sort(list.files(temp_dir, pattern="\\.tif$", full.names=TRUE))
p_files <- list.files(prec_dir, pattern="^pr_monthly_\\d+\\.tif$", full.names=TRUE)

T_LTM <- rast(t_files)
P_LTM <- rast(p_files)

print(T_LTM)
# Ensure correct month order
get_month_idx <- function(x) as.numeric(sub(".*_(\\d+)$", "\\1", x))

T_LTM <- T_LTM[[order(get_month_idx(names(T_LTM)))]]
names(T_LTM) <- paste0("T_", month.abb)

srcP <- sources(P_LTM)
mP <- as.numeric(sub(".*_(\\d+)\\.tif$", "\\1", srcP))
P_LTM <- P_LTM[[order(mP)]]
names(P_LTM) <- paste0("P_", month.abb)

stopifnot(nlyr(T_LTM)==12, nlyr(P_LTM)==12)

template <- T_LTM[[1]]   # keep your working template (Africa grid)

# ============================================================
# 3) LOAD LIVESTOCK + LUC AND ALIGN TO CLIMATE GRID (YOUR STYLE)
# ============================================================
liv     <- rast(liv_fp)
LUC_cat <- rast(luc_fp)

NL <- resample(liv, template, method="bilinear")
LUC_cat <- resample(LUC_cat, template, method="near")  # categorical

# --- Diagnose LUC codes before reclass (VERY IMPORTANT) ---
luc_vals <- unique(values(LUC_cat))
luc_vals <- luc_vals[!is.na(luc_vals)]
cat("Unique LUC codes (sample):", head(sort(luc_vals)), "\n")
cat("Range LUC codes:", min(luc_vals), "to", max(luc_vals), "\n")

# Turn 0 into NA if 0 is background/no-data (recommended)
LUC_cat2 <- subst(LUC_cat, 0, NA)

# Make weights with subst (categorical-safe)
LUCw <- LUC_cat2
LUCw <- subst(LUCw, 10, 0.2)
LUCw <- subst(LUCw, 20, 0.4)
LUCw <- subst(LUCw, 30, 0.8)
LUCw <- subst(LUCw, 40, 0.8)
LUCw <- subst(LUCw, 50, 0.5)
LUCw <- subst(LUCw, 60, 0.1)
LUCw <- subst(LUCw, 80, 0.9)
LUCw <- subst(LUCw, 90, 1.0)
LUCw <- subst(LUCw, 95, 0.6)

names(LUCw) <- "LUCw"

# Diagnostics
print(freq(LUCw))
print(global(LUCw, c("min","max"), na.rm=TRUE))
plot(LUCw)


# ============================================================
# 4) CLIMATE/LUC FUNCTIONS (placeholders, stable numerically)
# ============================================================

# Suitability H(T,P) in [0,1]
H_suit <- function(T, P, Topt=28, Ts=6, Pscale=60){
  HT <- exp(-(T - Topt)^2 / (2*Ts^2))
  HP <- 1 - exp(-pmax(P,0)/Pscale)
  clip01(HT * HP)
}

# Biting rate a_s(T)
a_bite <- function(T, amax=0.35, Topt=28, sd=5){
  amax * exp(-(T - Topt)^2/(2*sd^2))
}

# Vector mortality mu_s(T) from longevity (per day)
mu_from_longevity <- function(T, Lmax=14, Topt=28, slope=0.8){
  L <- pmax(1, Lmax - slope * abs(T - Topt))
  1 / pmax(L, 1e-6)
}

# Extrinsic incubation rate sigma_s(T) = 1/EIP(T)
sigma_EIP <- function(T, theta0=10, kappa=0.08, Tref=25){
  eip <- pmax(1, theta0 * exp(-kappa*(T - Tref)))
  1 / pmax(eip, 1e-6)
}

# Recruitment proxy Lambda_s(T,P,LUCw)
# NOTE: scale0 sets overall abundance -> calibrate later
Lambda_vec <- function(T, P, LUCw, scale0=1){
  scale0 * H_suit(T,P) * pmax(LUCw, 0)
}

# ============================================================
# 5) VECTORIZED NGM-BASED R0 FUNCTION (NO NaN)
# ============================================================
R0_ngm_vec <- function(T, P, NL, LUCw, scaleA=1, scaleC=1){
  
  ok <- !is.na(T) & !is.na(P) & !is.na(NL) & !is.na(LUCw) & (NL > 0) & (LUCw > 0)
  out <- rep(NA_real_, length(T))
  if(!any(ok)) return(out)
  
  Tv <- T[ok]; Pv <- P[ok]; NLv <- pmax(NL[ok], eps); LUv <- pmax(LUCw[ok], 0)
  
  # Aedes
  aA   <- a_bite(Tv, amax=0.35, Topt=28, sd=5)
  muA  <- mu_from_longevity(Tv, Lmax=14, Topt=28, slope=0.8)
  sigA <- sigma_EIP(Tv, theta0=10, kappa=0.08, Tref=25)
  
  # Culex
  aC   <- a_bite(Tv, amax=0.30, Topt=27, sd=6)
  muC  <- mu_from_longevity(Tv, Lmax=12, Topt=27, slope=0.9)
  sigC <- sigma_EIP(Tv, theta0=11, kappa=0.07, Tref=25)
  
  # Recruitment and DFE vector totals (must be > 0)
  LamA <- Lambda_vec(Tv, Pv, LUv, scale0=scaleA)
  LamC <- Lambda_vec(Tv, Pv, LUv, scale0=scaleC)
  
  NA_star <- pmax(LamA / pmax(muA, eps), eps)
  NC_star <- pmax(LamC / pmax(muC, eps), eps)
  
  # Livestock terms
  denom_Linf <- pmax(par$gamma_L + par$mu_L + par$alpha_L, eps)
  surv_Linc  <- par$sigma_L / pmax(par$sigma_L + par$mu_L, eps)
  
  # Cecilia-style blocks (stable)
  B_AL <- aA * par$c_LA * (NA_star / NLv) * (1/denom_Linf) * (sigA/pmax(sigA+muA, eps))
  B_CL <- aC * par$c_LC * (NC_star / NLv) * (1/denom_Linf) * (sigC/pmax(sigC+muC, eps))
  
  A_LA <- aA * par$b_AL * (NLv / NA_star) * (1/pmax(muA, eps)) * surv_Linc
  A_LC <- aC * par$b_CL * (NLv / NC_star) * (1/pmax(muC, eps)) * surv_Linc
  
  R0v <- sqrt(pmax(0, B_AL*A_LA + B_CL*A_LC))
  
  # Optional: cap extreme values to avoid Inf propagation in outputs
  R0v <- pmin(R0v, 1e6)
  
  out[ok] <- R0v
  out
}

# ============================================================
# 6) COMPUTE MONTHLY R0 MAPS (12 months)
# ============================================================
scaleA <- 1  # calibration knobs
scaleC <- 1

for(i in 1:12){
  m <- months[i]
  cat("Computing R0 (NGM):", m, "\n")
  
  Tm <- resample(T_LTM[[i]], template, method="bilinear")
  Pm <- resample(P_LTM[[i]], template, method="bilinear")
  
  s <- c(Tm, Pm, NL, LUCw)
  names(s) <- c("T","P","NL","LUCw")
  
  R0m <- lapp(s, fun=function(T,P,NL,LUCw){
    R0_ngm_vec(T,P,NL,LUCw, scaleA=scaleA, scaleC=scaleC)
  })
  
  names(R0m) <- paste0("R0_", m)
  
  out_fp <- file.path(out_r0, paste0("RFV_R0_NGM_", m, ".tif"))
  writeRaster(R0m, out_fp, overwrite=TRUE, datatype="FLT4S")
  
  cat("Saved:", out_fp, "\n")
}

cat("✅ R0 monthly maps done:", out_r0, "\n")

# ============================================================
# 7) FILTER MONTHLY R0 WITH LIVESTOCK > 10  (same as your style)
# ============================================================
# r0_files <- list.files(out_r0, pattern="\\.tif$", full.names=TRUE)
# 
# for(f in r0_files){
#   r <- rast(f)
#   
#   liv_r <- resample(liv, r, method="near")
#   liv_mask <- ifel(liv_r > 10, 1, NA)
#   
#   r_filt <- r * liv_mask
#   
#   writeRaster(r_filt, file.path(out_r0Liv, basename(f)),
#               overwrite=TRUE, datatype="FLT4S")
#   
#   cat("Filtered:", basename(f), "\n")
# }
# 
# cat("✅ Done. Livestock-filtered R0 maps in:\n", out_r0Liv, "\n")
# 
# 
# 
# # --- assuming you already built these stacks (12 layers) ---
# # T_ea (or T_LTM), P_ea (or P_LTM) and you already have NL and LUCw aligned

# ============================================================
# 8) MEAN CLIMATE MAPS (ONE MAP EACH)
# ============================================================

T_mean <- app(T_LTM, fun = mean, na.rm = TRUE)   
P_mean <- app(P_LTM, fun = mean, na.rm = TRUE)   

names(T_mean) <- "T_mean"
names(P_mean) <- "P_mean"

# Optional check
plot(T_mean) 
plot(P_mean)

# ============================================================
# 9) COMPUTE ONE R0 MAP USING THE MEAN CLIMATE
# ============================================================
scaleA <- 1
scaleC <- 1

s <- c(T_mean, P_mean, NL, LUCw)
names(s) <- c("T","P","NL","LUCw")

R0_mean <- lapp(s, fun=function(T,P,NL,LUCw){
  R0_ngm_vec(T, P, NL, LUCw, scaleA=scaleA, scaleC=scaleC)
})

names(R0_mean) <- "R0_mean_climate"
plot(R0_mean)
# Save
out_fp <- file.path(dir, "RFV_R0_meanClimate.tif")
writeRaster(R0_mean, out_fp, overwrite=TRUE, datatype="FLT4S")

cat("Saved:", out_fp, "\n")

##########Future Scenarios##########################################
# ============================================================
# RFV R0 – ENSEMBLE CLIMATE SCENARIOS
# Uses ensemble-mean T & P to compute R0 per SSP × period
# ============================================================

# ------------------------------------------------------------
# 1) PATHS
# ------------------------------------------------------------
ens_root <- "D:/Rift Valley Outbreak/Future_ensemble"
out_r0   <- "D:/Rift Valley Outbreak/RFV_R0_Ensemble"
dir.create(out_r0, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2) LOOP OVER PERIOD × SSP
# ------------------------------------------------------------
years <- list.dirs(ens_root, recursive = FALSE, full.names = TRUE)

scaleA <- 1
scaleC <- 1

for (yr in years) {
  
  year_name <- basename(yr)
  cat("Year:", year_name, "\n")
  
  scen_dirs <- list.dirs(yr, recursive = FALSE, full.names = TRUE)
  
  for (scen in scen_dirs) {
    
    scen_name <- basename(scen)
    cat("  SSP:", scen_name, "\n")
    
    T_fp <- file.path(scen, "tmean_ensemble_mean.tif")
    P_fp <- file.path(scen, "prec_mean_ensemble_mean.tif")
    
    if (!file.exists(T_fp) | !file.exists(P_fp)) next
    
    T_mean <- rast(T_fp)
    P_mean <- rast(P_fp)
    
    template <- T_mean
    
    NL <- resample(liv, template, method="bilinear")
    LUC_r <- resample(LUC_cat, template, method="near")
    LUC_r <- subst(LUC_r, 0, NA)
    
    LUCw <- LUC_r
    LUCw <- subst(LUCw, 10, 0.2)
    LUCw <- subst(LUCw, 20, 0.4)
    LUCw <- subst(LUCw, 30, 0.8)
    LUCw <- subst(LUCw, 40, 0.8)
    LUCw <- subst(LUCw, 50, 0.5)
    LUCw <- subst(LUCw, 60, 0.1)
    LUCw <- subst(LUCw, 80, 0.9)
    LUCw <- subst(LUCw, 90, 1.0)
    LUCw <- subst(LUCw, 95, 0.6)
    
    s <- c(T_mean, P_mean, NL, LUCw)
    names(s) <- c("T","P","NL","LUCw")
    
    R0_mean <- lapp(
      s,
      fun=function(T,P,NL,LUCw){
        R0_ngm_vec(T,P,NL,LUCw, scaleA=scaleA, scaleC=scaleC)
      }
    )
    
    out_dir <- file.path(out_r0, year_name, scen_name)
    dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
    
    out_fp <- file.path(
      out_dir,
      paste0("RFV_R0_mean_", year_name, "_ssp", scen_name, ".tif")
    )
    
    writeRaster(R0_mean, out_fp, overwrite=TRUE, datatype="FLT4S")
    cat("Saved:", out_fp, "\n")
  }
}

