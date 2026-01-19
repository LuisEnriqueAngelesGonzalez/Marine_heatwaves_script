library(terra)
library(heatwaveR)
library(lubridate)
library(wql)
library(pracma)

# -------------------------------------------------------------------------
# Read rasters ------------------------------------------------------------
# -------------------------------------------------------------------------

sst <- rast(list.files("SST/", full.names = TRUE, pattern  = ".tif"))

hw_fun_period_int <- function(x,
                              clim_start = "1982-01-01",
                              clim_end   = "2023-12-31",
                              percentile = 90,
                              cold = FALSE, 
                              trend = TRUE,
                              detrend_ts = FALSE,
                              loga = FALSE) {
  
  # Libraries for function useful for parallel analyses
  
  library(terra)
  library(heatwaveR)
  library(lubridate)
  library(wql)
  library(pracma)

  # Early exit for all NA
  
  if (all(is.na(x))) {
    
    result <- c(
      total_days = NA,
      mean_int   = NA,
      max_int    = NA,
      cum_int    = NA
    )
    
    
    slopes <- c(
      total_days_slope     = NA,
      mean_slope = NA,
      max_slope  = NA,
      cum_slope  = NA,
      temp_slope = NA
    )
    
    
    p_val <- c(
      total_days_p     = NA,
      mean_p = NA,
      max_p  = NA,
      cum_p  = NA,  
      temp_p = NA
    )
    
    return(if (trend == TRUE) c(result, slopes, p_val) else result)
  }
  
  # Heatwave calculations
  
  dates <- seq(from = as.Date(clim_start),
               to   = as.Date(clim_end),
               by   = "1 day")
  
  dat <- data.frame(
    t    = dates,
    temp = as.numeric(x)
  )
  
  colnames(dat) <- c("t", "temp")
  
  # Detrend -----------------------------------------------------------------
  
  if (detrend_ts == TRUE) {
    
    temp_det <- detrend(as.numeric(dat$temp), tt = "linear", bp = c())
    temp_det <- as.numeric(temp_det)        
    
    dat <- data.frame(
      t    = dates,
      temp = temp_det
    )
    colnames(dat) <- c("t", "temp")
  }
  
  # Logarithm ---------------------------------------------------------------
  
  if (loga == TRUE) {
    dat$temp <- log10(dat$temp + 1)
    colnames(dat) <- c("t", "temp")
    
  }
  
  # Climatology -------------------------------------------------------------
  
  clim <- ts2clm(
    data = dat,
    climatologyPeriod = c(as.character(clim_start),
                          as.character(clim_end)),
    pctile = percentile)
  
  # Events ------------------------------------------------------------------
  
  ev_all          <- detect_event(clim, coldSpells = cold)$event
  ev_all$event_id <-  ifelse(ev_all$event_no >= 1, 1, 0)
  ev              <- ev_all
  

  ev$dat_beg <- as.Date(ev$date_start)
  all_dates  <- seq(as.Date(clim_start), as.Date(clim_end), by = "day")
  ev$dat_beg <- as.Date(ev$dat_beg)   
  
  ev_complete <- merge(
    x = data.frame(dat_beg = all_dates),
    y = ev,
    by = "dat_beg",
    all.x = TRUE,
    sort = TRUE
  )
  
  ev_complete <- ev_complete[, c("dat_beg", "duration",
                                  "intensity_mean",
                                  "intensity_max",
                                  "intensity_cumulative")]
  
  colnames(ev_complete) <- c("dat_beg", "total_days", 
                             "mean_int", "max_int",
                             "cum_int")
  
  res <- apply(ev_complete[,-1], 2, mean, na.rm = TRUE)
  
  result <-  c(
    total_days = as.numeric(res[1]),
    mean_int   = as.numeric(res[2]),
    max_int    = as.numeric(res[3]),
    cum_int    = as.numeric(res[4])
  )
  
  # Regression analysis
  
  if (trend == TRUE) {
    
    # For anomalies 
    
    slopes <- apply(cbind(ev_complete[,-1]), 2,
                    function(x) mannKen(x)$sen.slope)
    
    p_val  <- apply(cbind(ev_complete[,-1]), 2,
                    function(x) mannKen(x)$p.value)
    
    # For temperatures 
    
    clim$year <- as.integer(format(as.Date(clim$t), "%Y"))
    
    ts_tem    <- aggregate(clim$temp,
                           by = list(year = clim$year),
                           FUN = mean,
                           na.rm = TRUE)
    
    slopes_t <-  mannKen(ts_tem$x)$sen.slope
    p_val_t  <-  mannKen(ts_tem$x)$p.value
    
    slopes <- c(slopes, slopes_t)
    p_val  <- c(p_val, p_val_t)
    
    names(slopes)[5] <- "temp"
    names(p_val)[5]  <- "temp"
    
    # Correlation formula
    
    result <- c(result,
                setNames(slopes, paste0(names(slopes), "_slope")),
                setNames(p_val,  paste0(names(p_val),  "_p")))
    
  }
}



# -------------------------------------------------------------------------
# Correr funcion ----------------------------------------------------------
# -------------------------------------------------------------------------

s <- Sys.time()

clim_start <- "1982-01-01"
clim_end   <- "2023-12-31"

hw_maps <- app(sst, hw_fun_period_int,
               clim_start = "1982-01-01",
               clim_end   = "2023-12-31",
               trend = TRUE, percentile = 10,
               cores = 20,
               cold = TRUE,
               detrend_ts = TRUE,
               loga = FALSE)

e <- Sys.time()

e-s


# -------------------------------------------------------------------------
# Save maps ---------------------------------------------------------------
# -------------------------------------------------------------------------

n <- dim(hw_maps)[3]

for(i in seq(n)){
  ras <- hw_maps[[i]]
  nom <- paste0(names(ras), ".tif")
  writeRaster(ras, nom)
}


plot(hw_maps$total_days_slope * 365 , asp = NA)   # deja que se ajuste mejor al dispositivo   # ya NO debería ser todo amarillo

aver <- hw_maps$total_days_slope
aver[aver == 0] <- NA
