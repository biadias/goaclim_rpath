# ---------------------------------------------------------------------------- #
# AUTHORS: Bia Dias, Andy Whitehouse
# AFFILIATIONS: CICOES University of Washington
# E-MAIL OF CORRESPONDENCE AUTHOR: bia.dias@noaa.gov
# DATE: 08 July 2026
#
# Function to run climate-enhanced Rpath simulations for ACLIM 3.0.
# This function setup to accept scenario objects generated with
# F_clim_sim_scene_prim_prod.R
#
# Arguments:
# 1) ssps: climate scenario label, e.g. "persist", "126", "245", "585"
# 2) scene: Rsim scenario object
# 3) target_F: target F rates for managed stocks. All groups not in
#    managed_sp (e.g. atka) are fished at mean F 2016-2020 (target_F)
# 4) target_B: corresponding target biomass for managed stocks
# 5) cap: logical. Reserved for a future total-catch cap / apportionment rule
#    (analogous to ATTACH in the EBS model). Set to FALSE for now.
# 6) hcr: harvest control rule index (one or several). 0 = status-quo F
#    (target_F, mean 2016-2020) with Tier 3 shape; 1 = Tier 3 status quo (F40,
#    B40, B20 cutoff for SSL prey species); 2, 3, 5, 10 as described in the
#    ACLIM HCR docs. Optional sub-letter, e.g. "2b". HCR 4 and 6 use a fixed
#    alpha from the CSV (no MHW switching). HCR 7 and 9 need `covariate`.
#    HCR 8 scales assessed biomass by exp(log_theta).
# 7) hcr_par_source: path to HCRpar.csv or a loaded data.frame
# 8) seed: RNG seed(s) (error draws are identical across HCRs per seed). If
#    NULL, a warning is issued and the draws are not reproducible.
# 9) covariate: HCR 7 and 9. Covariate x_y (e.g. bottom temperature index):
#    one value, or a vector named by forecast year.
#    HCR 7: F, Btarget and Blim are scaled by exp(+omega1 * x),
#    exp(-omega2 * x) and exp(-omega3 * x).
#    HCR 9: decay above target = gamma * (plogis(x) - 0.5) / 0.5; F is capped
#    at the F limit.
#
# Assumed to be available in the global environment:
#   B_equil, F_equil, F40, B40, F50, B50, ssb_stocks
#   hind_years, fore_years
#   groundfish, ssl_sp, nonssl_sp, managed_sp, medLH(medium-lived groundfish)
# ---------------------------------------------------------------------------- #


effort_to_F<-function(bal,scene){
  
}

start_biomass <- function(rsim){
  return(rsim$out_Biomass[1, 2:(dim(rsim$out_Biomass)[2])])
}

end_biomass <- function(rsim){
  return(rsim$out_Biomass[dim(rsim$out_Biomass)[1], 2:(dim(rsim$out_Biomass)[2])])
}

end_SSB <- function(rsim){
  return(rsim$out_SSB[dim(rsim$out_SSB)[1], 2:(dim(rsim$out_SSB)[2])])
}

start_catch <- function(rsim){
  return(rsim$out_Catch[1, 2:(dim(rsim$out_Catch)[2])])
}

end_catch <- function(rsim){
  return(rsim$out_Catch[dim(rsim$out_Catch)[1], 2:(dim(rsim$out_Catch)[2])])
}

living_groups   <- function(bal){return(bal$Group[1:bal$NUM_LIVING])}
detrital_groups <- function(bal){return(bal$Group[(bal$NUM_LIVING+1):(bal$NUM_LIVING+bal$NUM_DEAD)])}
gear_groups     <- function(bal){return(bal$Group[(bal$NUM_LIVING+bal$NUM_DEAD+1):(bal$NUM_GROUPS)])}

rsim.plotly<-function(rsim,species){
  ptxt<-NULL
  for (c in species){
    if (is.null(ptxt)){
      ptxt <- paste("p <- plot_ly(x=as.numeric(rownames(rsim$annual_Biomass)), y=rsim$annual_Biomass[,'",c,"'], name='",c,"', type = 'scatter', mode = 'lines') %>%", sep="") 
    }else {ptxt <- paste(ptxt," add_trace(y=rsim$annual_Biomass[,'",c,"'], name='",c,"', type = 'scatter', mode = 'lines') %>%",sep="")}
  }
  ptxt<-substr(ptxt,1,nchar(ptxt)-4)
  eval(parse(text = ptxt))
  return(p)       
}
# ---------------------------------------------------------------------------- #
# parse function, to gather HCR values from a CSV file.
# ---------------------------------------------------------------------------- #

parse_hcr_pars <- function(hcr, hcr_par_source){
  #this can either take csv file or a loaded data.frame
  hcr_df <- if(is.character(hcr_par_source)) {
    read.csv(hcr_par_source, stringsAsFactors = FALSE)
  } else {
    hcr_par_source
  }
  hcr_str <- tolower(as.character(hcr))
  hcr_num <- as.numeric(gsub("[^0-9]", "", hcr_str))
  hcr_sub <- gsub("[0-9]", "", hcr_str)
  
  get_sub <- function(num, sub){
    if(is.null(hcr_df)){
      stop("hcr_par_source must be provided for HCR", num, sub, call.=FALSE)
    }
    sub_df <- hcr_df[hcr_df$HCR== num & tolower(hcr_df$sub) == sub, ]
    if(nrow(sub_df)==0) {
      stop("HCR", num, sub, " not found in hcr_par_source.", call.= FALSE)
    }
    list(
      pars = setNames(sub_df$value, sub_df$Parm),
      label= sub_df$HCR_sub[1]
    )
    }
  if(hcr_num == 0){
    pars <- c(Btarget =0.4, alpha_ABC= 0.05, minBlimMult= 0.2, log_gamma= log(0.1),
              omega1 = 0, omega2 = 0, omega3 = 0, log_theta = 0)
    hcr_label <- "HCR0: status quo F + SSL"
  }else{
    if(hcr_sub=="") {
      avail <- sort(unique(tolower(hcr_df$sub[hcr_df$HCR == hcr_num])))
      hcr_sub <- if(hcr_num %in% c(2,10)) "a" else if("b" %in% avail) "b" else avail[1]
    }
    res        <- get_sub(hcr_num, hcr_sub)
    pars       <- res$pars
    hcr_label <- res$label 
  }
  
  b_targ_lvl <- unname(pars["Btarget"])
  
  # HCR 2 is state dependent: alpha starts at the 2a value and switches to the
  # 2b (lagged recovery) value until the stock is rebuilt, regardless of sub.
  alpha_base <- if(hcr_num == 2){
    unname(get_sub(2, "a")$pars["alpha_ABC"])
  }else{
    unname(pars["alpha_ABC"])
  }
  alpha_lagged <- if(hcr_num == 2){
    unname(get_sub(2, "b")$pars["alpha_ABC"])
  }else{
    alpha_base
  }
  list(
    hcr_str      = hcr_str,
    hcr_num     = hcr_num,
    hcr_sub      = hcr_sub,
    hcr_label    = hcr_label,
    b_targ_lvl  = b_targ_lvl,
    alpha_base  = alpha_base,
    alpha_lagged = alpha_lagged,
    beta_lim     = unname(pars["minBlimMult"])/b_targ_lvl,
    gamma_val    = exp(unname(pars["log_gamma"])),
    omega1       = unname(pars["omega1"]),
    omega2       = unname(pars["omega2"]),
    omega3       = unname(pars["omega3"]),
    log_theta    = unname(pars["log_theta"]),
    is_ssl_hcr  = grepl("SSL", hcr_label,ignore.case = TRUE)
  )
}


# ---------------------------------------------------------------------------- #
# Covariate for HCR 7: bottom temperature anomaly index (-5..5).
# Same rule as the EBS ACLIM code: the index is the number of hindcast SDs the
# annual value is above (+) or below (-) the hindcast mean, truncated toward 0
# and capped at +/-5; within +/-1 SD it is 0.
#
# btemp_df: data frame with columns year, month, btemp (monthly), e.g. the
#           data/climate/ssp*_wide_WGOA_temp_1000.csv files
# months:   months averaged into the annual value (NULL = all months)
# Returns a numeric vector named by year, for all years in btemp_df.
# ---------------------------------------------------------------------------- #

make_hcr_covariate <- function(btemp_df, hind_years, months = NULL, max_cat = 5) {
  if (!is.null(months)) btemp_df <- btemp_df[btemp_df$month %in% months, ]
  bt <- tapply(btemp_df$btemp, btemp_df$year, mean, na.rm = TRUE)
  hind <- bt[names(bt) %in% as.character(hind_years)]
  z    <- (bt - mean(hind)) / sd(hind)
  idx  <- ifelse(abs(z) <= 1, 0, sign(z) * pmin(trunc(abs(z)), max_cat))
  setNames(as.numeric(idx), names(bt))
}


# ---------------------------------------------------------------------------- #
# HCR function, you can run with one or multiple HCRs and one or multiple seeds
# ---------------------------------------------------------------------------- #

a3_hcr_clim_sim <- function(ssps, scene, target_F, target_B, cap= FALSE, hcr=1,
                           hcr_par_source=NULL, seed = NULL, covariate = NULL) {
  
  if (length(hcr) > 1 || length(seed) > 1) {
    par_df <- if (is.character(hcr_par_source)) {
      read.csv(hcr_par_source, stringsAsFactors = FALSE)
    } else{
      hcr_par_source
    }
    
    #Multiple HCRs - named list by HCR
    
    if (length(hcr) > 1) {
      bulk_out <- lapply(hcr, function(h) {
        a3_hcr_clim_sim(
          ssps = ssps,
          scene = scene,
          target_F = target_F,
          target_B = target_B,
          cap = cap,
          hcr = h,
          hcr_par_source = par_df,
          seed = seed,
          covariate = covariate
        )
      })
      names(bulk_out) <- paste0("HCR", hcr)
      return(bulk_out)
    }
    
  # Single HCR mode, multiple seeds - named list by seed --------------------- #
  # seed: set up before the observation and implementation error are drawn.
  # The same seed gives the same error draws under every HCR (paired runs).
    if(length(seed)>1){
      seed_out <-  lapply(seed, function(s){
        a3_hcr_clim_sim(
          ssps=ssps,
          scene= scene,
          target_F= target_F,
          target_B = target_B,
          cap=cap, 
          hcr=hcr,
          hcr_par_source=par_df,
          seed=s,
          covariate=covariate
      )
    })
    names(seed_out) <- paste0("seed_", seed)
    return(seed_out)
    }
  }
  
  if (is.null(seed)) {
    warning("seed is NULL: observation and implementation error draws are not ",
            "reproducible and will not be paired across HCRs.", call. = FALSE)
  } else {
    set.seed(seed)
  }

  if (cap == TRUE)  {
    cat("cap ON\n")
    flush.console()
  }
  if (cap == FALSE) {
    cat("cap OFF\n")
    flush.console()
  }
  
  hp <- parse_hcr_pars(hcr, hcr_par_source) #hp - HCR parse
  
  # HCR 7 and 9: covariate x_y (e.g. bottom temperature index). One value
  # (constant) or a vector named by forecast year.
  if (hp$hcr_num %in% c(7, 9)) {
    if (is.null(covariate)) stop("HCR ", hp$hcr_num, " requires `covariate`.", call. = FALSE)
    if (length(covariate) > 1 &&
        !all(as.character(fore_years) %in% names(covariate))) {
      stop("`covariate` must be length 1 or named for every year in fore_years.", call. = FALSE)
    }
  }
  # adjusted Btarget per year, for checking HCR 7
  btarget_mat <- matrix(NA_real_, nrow = length(fore_years), ncol = length(managed_sp),
                        dimnames = list(fore_years, managed_sp))
  
  F_target <- target_F
  B_target <- target_B[managed_sp, "Btarget_SQ"]
  
  
  # -------------------------------------------------------------------------- #
  # Fisheries projections begin here
  
  # Run hindcast years
  run.hind  <- rsim.run(scene, method = 'AB', years = hind_years)
  goaclim.sim <- run.hind
  
  # 1. Set up for observation error ------------------------------------------ #
  # object to store epsilon
  epsilon_mat            <- matrix(nrow = (length(fore_years)), ncol = (length(groundfish)))
  row.names(epsilon_mat) <- fore_years
  colnames(epsilon_mat)  <- groundfish
  # set autocorrelation and standard deviation of biomass estimates
  # long-lived LH params from Wiedenmann et al. (2015)
  phi           <- 0.89
  sigma_obs     <- 0.34
  # medium-lived LH params from Wiedenmann et al. (2015) for pollock_adu, atka, and octopus
  phi_med       <- 0.84
  sigma_obs_med <- 0.31
  
  # object to store "stock status"
  ss_mat            <- epsilon_mat
  row.names(ss_mat) <- fore_years
  colnames(ss_mat)  <- groundfish
  # object to store ABC
  abc_mat            <- epsilon_mat
  row.names(abc_mat) <- fore_years
  colnames(abc_mat)  <- groundfish
  # object to store TAC
  # tac_mat            <- matrix(nrow=(length(fore_years)), ncol=(length(groundfish)))
  # row.names(tac_mat) <- fore_years
  # colnames(tac_mat)  <- groundfish
  medLH <- intersect(medLH, groundfish)
  longLH <- groundfish[!groundfish %in% medLH]
  
  # State variable to track alpha across years for HCR 2 (Rebuilding) #this was moved to the function above
  alpha_state <- rep(hp$alpha_base, length(managed_sp))
  names(alpha_state) <- managed_sp
  
  # implementation error
  sigma_impl <- 0.1 # Adjust this standard deviation as needed for WGOA
  impl_error_mat <- matrix(
    rnorm(length(fore_years) * length(managed_sp), 0, sigma_impl),
    nrow = length(fore_years), 
    ncol = length(managed_sp)
  )
  row.names(impl_error_mat) <- fore_years
  colnames(impl_error_mat) <- managed_sp
  
  # All projection fishing is applied through ForcedCatch. Zero the forced F
  # rates set by F_clim_sim_scene (Fmean / F_equil), otherwise Rpath applies
  # them on top of the HCR catch and fishing is double counted.
  proj_f_rows <- rownames(scene$fishing$ForcedFRate) %in% as.character(fore_years)
  scene$fishing$ForcedFRate[proj_f_rows, ] <- 0
  # -------------------------------------------------------------------------- #
  # 2. Forecast Loop ####
  # -------------------------------------------------------------------------- #
  
  # projections with HCRs and maybe ATTACH like CAP -------------------------- #
  for(yr in fore_years) {
    cat(yr, ssps, "cap = ", cap, "hcr = ", hcr, "\n")
    flush.console()
    Ftarget    <- F_equil
    Btarget    <- B_equil
    
    # ---------------------------------------------------------------------- #
    ## A. WGOA Observation Error & Assessment ####
    # ---------------------------------------------------------------------- #
    
    yr_char <- as.character(yr)
    prev_yr <- as.character(yr - 1)
    
    # "Assessment" of stock status with error
    # calculate epsilon
    if (yr == fore_years[1]) {
      # long-lived groundfish
      epsilon_mat[yr_char, longLH] <- rnorm(length(longLH), 0, sigma_obs)
      # medium-lived groundfish
      epsilon_mat[yr_char, medLH] <-rnorm(length(medLH), 0, sigma_obs_med)
    }else{
      # long-lived groundfish
      epsilon_mat[yr_char, longLH] <- phi * epsilon_mat[prev_yr, longLH] + 
        sqrt(1 - phi^2) * 
        rnorm(length(longLH), 0, sigma_obs)
      # medium-lived groundfish
      epsilon_mat[yr_char, medLH] <- phi_med * epsilon_mat[prev_yr, medLH] +
        sqrt(1 - phi_med^2) * 
        rnorm(length(medLH), 0, sigma_obs_med)
    }
    # do the assessment
    # catch_bio: total biomass × obs error — always used for C_ABC (catch = F × total_bio)
    # assessment: SSB substituted for SSB stocks × obs error — used only for Bratio
    # Keeping them separate prevents catch being computed from SSB instead of total biomass.
    catch_bio              <- end_biomass(goaclim.sim)
    assessment             <- catch_bio
    assessment[ssb_stocks] <- end_SSB(goaclim.sim)[ssb_stocks]

    groundfish_obs_error         <- exp(epsilon_mat[yr_char, groundfish] - 0.5 * sigma_obs^2)
    groundfish_obs_error[medLH]  <- exp(epsilon_mat[yr_char, medLH] - 0.5 * sigma_obs_med^2)

    catch_bio[groundfish]  <- catch_bio[groundfish]  * groundfish_obs_error  # for C_ABC
    assessment[groundfish] <- assessment[groundfish] * groundfish_obs_error  # for Bratio
    # store assessed stock status
    ss_mat[yr_char, ] <- assessment[groundfish]
    
    # ---------------------------------------------------------------------- #
    # B. Set Targets & Thresholds based on HCR ####
    # ---------------------------------------------------------------------- #
    
    # hcr 0: status-quo F (mean 2016-2020) with the Tier 3 shape
    # hcr 1: Tier 3 status quo (Fmax = F40, Btarget = B40)
    if(hp$hcr_num == 0){
      Ftarget[managed_sp] <- F_target[managed_sp]
      Btarget[managed_sp] <- B_target
    }else if(isTRUE(all.equal(hp$b_targ_lvl, 0.5))){ #b_targ reserved for HCR 3 
      Ftarget[managed_sp] <- F50[managed_sp]
      Btarget[managed_sp] <- B50[managed_sp]
    }else{
      Ftarget[managed_sp] <- F40[managed_sp]
      Btarget[managed_sp] <- B40[managed_sp]
    }
    # For SSB stocks, override Btarget with the SSB-based reference point
    # to match the SSB-based assessment (see assessment above). Without this,
    # Bratio = SSB / B40_total, overstating stock status by 1.2-4.7x
    # (worst case: pacific_cod at 4.7x, pollock at 1.4x).
    ssb_in_managed <- intersect(ssb_stocks, managed_sp)
    ssb_col <- if(isTRUE(all.equal(hp$b_targ_lvl, 0.5))) "B50_SSB" else "B40_SSB"
    Btarget[ssb_in_managed] <- target_B[ssb_in_managed, ssb_col]
    beta_vec <- rep(0, length(managed_sp))
    names(beta_vec) <- managed_sp
       # Define beta cutoffs (directed fishing closures) 
    if(hp$beta_lim > 0){
      if(hp$is_ssl_hcr){
        # Steller sea lion prey limit (B20); only for SSL species that are managed
        beta_vec[intersect(ssl_sp, managed_sp)] <- hp$beta_lim
      }else{
        beta_vec[] <- hp$beta_lim
      }
    }
    
    # HCR 7: covariate adjustments (omega1: F, omega2: Btarget, omega3: Blim)
    #   F_ABC   = F       * exp(omega1 * x)
    #   Btarget = Btarget * exp(-omega2 * x)
    #   Blim    = Blim    * exp(-omega3 * x)
    # beta_vec is Blim relative to Btarget, so it scales by exp(-(omega3 - omega2) * x).
    if (hp$hcr_num %in% c(7, 9)) {
      x_y <- if (length(covariate) == 1) unname(covariate) else unname(covariate[yr_char])
      if (is.na(x_y)) stop("NA covariate in ", yr, call. = FALSE)
    }
    if (hp$hcr_num == 7) {
      Ftarget[managed_sp] <- Ftarget[managed_sp] * exp(hp$omega1 * x_y)
      Btarget[managed_sp] <- Btarget[managed_sp] * exp(-hp$omega2 * x_y)
      beta_vec            <- beta_vec * exp(-(hp$omega3 -hp$omega2) * x_y)
    }
    btarget_mat[yr_char, ] <- Btarget[managed_sp]
    
    # ---------------------------------------------------------------------- #
    # C. HCR Executions ####
    # ---------------------------------------------------------------------- #
    Bratio <- assessment[managed_sp]/Btarget[managed_sp]
    if (anyNA(Bratio)) {
      stop("NA Bratio in ", yr, " for: ",
           paste(managed_sp[is.na(Bratio)], collapse = ", "), call. = FALSE)
    }
    # HCR 8: effective biomass multiplier, used by both the ramp and the closure
    if (hp$hcr_num == 8) Bratio <- Bratio * exp(hp$log_theta)
    F_ABC <- Ftarget
    
    # Update state-dependent alpha for HCR 2
    if(hp$hcr_num == 2) {
      for(sp in managed_sp) {
        if(Bratio[sp] < hp$beta_lim) {
          alpha_state[sp] <- hp$alpha_lagged
        } else if (Bratio[sp] >= 1.0) {
          alpha_state[sp] <- hp$alpha_base
        }
      }
    }else{
      alpha_state[] <- hp$alpha_base
    }
    
    # Vectorized / looped calculation of F_ABC based on ACLIM_HCR tiers
    for(sp in managed_sp) {
      b_ratio <- Bratio[sp]
      f_lim   <- Ftarget[sp]
      alpha   <- alpha_state[sp]
      limit   <- max(alpha, beta_vec[sp]) # Strict threshold
      
      if (b_ratio <= limit) {
        # Closed to directed fishing
        F_ABC[sp] <- 0.0
        
      } else if (b_ratio < 1.0) {
        # Rebuilding slope
        F_ABC[sp] <- f_lim * ((b_ratio - alpha) / (1.0 - alpha))
        
      } else {
        # Healthy status (> 1.0) dictates strategy
        if (hp$hcr_num %in% c(0, 1, 2, 3,4, 7, 8)) {
          F_ABC[sp] <- f_lim
          
        } else if (hp$hcr_num == 9) {
          # climate-dependent decay above target; capped at the F limit
          decay <- hp$gamma_val * (plogis(x_y) - 0.5) / 0.5
          F_ABC[sp] <- min(f_lim * exp(-decay * (b_ratio - 1)), f_lim)
          
        } else if (hp$hcr_num %in% c(5,6)) {
          F_ABC[sp] <- f_lim * exp(-hp$gamma_val * (b_ratio - 1))
          
        } else if (hp$hcr_num == 10) {
          if (b_ratio >= (1 + hp$gamma_val)) {
            F_ABC[sp] <- f_lim / (b_ratio / (1 + hp$gamma_val))
          } else {
            F_ABC[sp] <- f_lim
          }
        }
      }
    }
    
    #implementation error
    impl_error_mult <- exp(impl_error_mat[yr_char, managed_sp] - 0.5 * sigma_impl^2)
    F_ABC[managed_sp] <- F_ABC[managed_sp] * impl_error_mult

    C_ABC <- F_ABC * catch_bio[names(F_ABC)]
    # Species outside the HCR (atka mackerel): fixed mean F 2016-2020 on true biomass
    # and all groups not managed by the HCR (non-FMP, ecosystem, etc.)
    non_managed_sp <- intersect(setdiff(names(C_ABC), managed_sp), names(F_target))
    C_ABC[non_managed_sp] <- F_target[non_managed_sp] * end_biomass(goaclim.sim)[non_managed_sp]
    abc_mat[yr_char, ] <- C_ABC[groundfish]
    
    # ---------------------------------------------------------------------- #
    # D. Total-catch cap/apportionment (placeholder for WGOA implementation) ####
    # ---------------------------------------------------------------------- #
    
    if (cap == TRUE) {
      # TODO: implement WGOA-specific cap / apportionment rule here.
      # C_ABC should be modified in place before being written to ForcedCatch.
      stop("cap = TRUE is not yet implemented for the WGOA model.")
    }
    
    # Add resulting fishing to current year's CATCH matrix
    # scene <- adjust.fishing(scene, "CATCH", names(C_ABC), yr, value = C_ABC)
    scene$fishing$ForcedCatch[as.character(yr), names(C_ABC)] <- C_ABC
    # print("scene$fishing$ForcedCatch[as.character(yr), names(C_ABC)]")
    # print(scene$fishing$ForcedCatch[as.character(yr), names(C_ABC)])
    # Run an rsim year
    goaclim.sim <- rsim.step(scene, goaclim.sim, method = 'AB', year.end = yr)
  }

  # outputs ------------------------------------------------------------------ #
  list(sim_out = goaclim.sim, ss_mat = ss_mat, abc_mat = abc_mat,
       btarget_mat = btarget_mat)
}
