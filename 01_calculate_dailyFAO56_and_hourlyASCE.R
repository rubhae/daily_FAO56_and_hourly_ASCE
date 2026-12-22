### Script made for validating FAO56 Penman–Monteith method for Hourly and Daily data 
### The script Also contain the ASCE-EWRI method for estimating Net radiation and soil heat flux for Hourly data. 
### The script should mimic the ASCE-EWRI method for daily and hourly data: The ASCE standardized reference evapotranspiration equation. Reston, VA: American Society of Civil Engineers. https://doi.org/10.1061/9780784408056
### Simon Fiil Svane, sfs@plen.ku.dk, import of ICOS station data added by Ruben Häberli

Sys.setenv(TZ='UTC',"LANGUAGE"="EN")  ##make sure your computer is setup in UTC time zone without daylight savings
options(scipen = 999)

library(ggplot2)
library(xts)
library(scales)
library(dplyr)
library(tidyr)
library(ggpubr)
library(cowplot)
library(ggpmisc)
library(lubridate)
library(minpack.lm)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))### Set Working directory to the current folder

convert_ICOS_to_format <- function(df) {
  # Convert ICOS half-hourly CSV to hourly format, same as the Taastrup data
  # Expects raw ICOS CSV with column TIMESTAMP_START (format: YYYYmmddHHMM)
  # and standard ICOS variable names. Missing values (-9999) are set to NA.
  # Half-hourly data is aggregated to hourly (mean for met variables, sum for P).
  
  # Replace ICOS missing value flag with NA
  df[df == -9999] <- NA
  
  # Parse timestamp from ICOS format (YYYYmmddHHMM)
  df$POSIX_TIME <- as.POSIXct(
    as.character(df$TIMESTAMP_START),
    format = "%Y%m%d%H%M",
    tz = "UTC"
  )
  
  df <- df[!is.na(df$POSIX_TIME), ]   # drop any rows with unparseable timestamps
  
  # Columns to average and sum — edit here if your ICOS file uses different names
  mean_cols <- c("TA", "RH", "WS", "WD", "LW_IN", "LW_OUT", "SW_IN", "SW_OUT","G")
  sum_cols  <- c("P")
  
  # Keep only columns that actually exist in this file
  mean_cols <- intersect(mean_cols, colnames(df))
  sum_cols  <- intersect(sum_cols,  colnames(df))
  
  # Rename G_1 → G before aggregating (use top most G values)
  if ("G_1" %in% colnames(df) && !"G" %in% colnames(df)) {
    df$G <- df$G_1
  }
  # One station calls the closest wind speed measurement to the ground "WS_5", we adjust this here
  if ("WS_5" %in% colnames(df) && !"G" %in% colnames(df)) {
    df$WS <- df$WS_5
  }
    
  
  # Floor timestamp to the hour for grouping
  df$Hour_group <- floor_date(df$POSIX_TIME, unit = "hour")
  
  # Aggregate to hourly
  df_mean <- aggregate(df[, mean_cols, drop = FALSE],
                       by = list(POSIX_TIME = df$Hour_group),
                       FUN = mean, na.rm = TRUE)

  if (length(sum_cols) > 0) {
    df_sum <- aggregate(df[, sum_cols, drop = FALSE],
                        by = list(POSIX_TIME = df$Hour_group),
                        FUN = sum, na.rm = TRUE)
    df_hourly <- merge(df_mean, df_sum, by = "POSIX_TIME")
  } else {
    df_hourly <- df_mean
  }

  # Add calendar columns
  df_hourly$Year  <- as.integer(format(df_hourly$POSIX_TIME, "%Y"))
  df_hourly$Month <- as.integer(format(df_hourly$POSIX_TIME, "%m"))
  df_hourly$Day   <- as.integer(format(df_hourly$POSIX_TIME, "%d"))
  df_hourly$Hour  <- as.integer(format(df_hourly$POSIX_TIME, "%H"))
  
  # Legacy timestamp string
  df_hourly$TIMESTAMP <- format(df_hourly$POSIX_TIME, "%Y%m%d%H%M%S")
  
  df_hourly <- add_dew_point(df_hourly)
  
  df_hourly <- convert_input(df_hourly)

  return(df_hourly)
}


add_dew_point <- function(df, temp_col = "TA", rh_col = "RH", out_col = "DP") {
  # Add dew point temperature
  # Uses the Magnus formula
  # Adds column DP (°C) to the dataframe.
  
  # Define the constants
  a <-  17.625
  b <-  243.04
  
  T  <- as.numeric(df[[temp_col]])
  RH <- as.numeric(df[[rh_col]])
  RH <- pmax(RH, 1e-6)           # avoid log(0)
  RH <- pmin(RH, 100)
  
  alpha      <- (a * T) / (b + T) + log(RH / 100)
  df[[out_col]] <- (b * alpha) / (a - alpha)
  
  return(df)
}


convert_input <- function(df,
                          time_col      = "POSIX_TIME",
                          shift_minutes = 0) {
  # Shifts the timestamp back by shift_minutes to get the mid-point of each
  # logging interval, then adds all calendar columns needed by calc_ET0().
  
  df[[time_col]] <- as.POSIXct(df[[time_col]], tz = "UTC")
  
  # Shift timestamp to mid-point of logging interval
  df[[time_col]] <- df[[time_col]] - (shift_minutes * 60)
  
  df <- df[order(df[[time_col]]), ]   # sort ascending
  
  df$Year         <- as.integer(format(df[[time_col]], "%Y"))
  df$Month        <- as.integer(format(df[[time_col]], "%m"))
  df$Day          <- as.integer(format(df[[time_col]], "%d"))
  df$Hour         <- as.integer(format(df[[time_col]], "%H"))
  df$Minute       <- as.integer(format(df[[time_col]], "%M"))
  df$Day_Year     <- as.integer(format(df[[time_col]], "%j"))
  df$Days_In_Year <- ifelse(leap_year(df$Year), 366, 365)
  
  # Rename the time column to 'Time' for consistency downstream
  # colnames(df)[colnames(df) == time_col] <- "Time"
  df$Time <- df[[time_col]]
  
  return(df)
}


calc_ET0 <- function(station_parameters,ICOS=FALSE) {
  # Function for the calculation of both dFAO-56 and hASCE
  
  ### load data and convert to
  WD <- read.csv(station_parameters$path,skip=station_parameters$skiprows, stringsAsFactors = FALSE)
  if (ICOS){
    # Convert the ICOS format to the Taastrup format for the calculation
    WD <- convert_ICOS_to_format(WD)
    
    # Convert the wind speed data to 2m wind according to 
    # the wind profile equation 47 in FAO-56 / Allen et al. (1998)
    wind_measurement_height = station_parameters$wind_height
    if (is.numeric(wind_measurement_height) && 
        !is.na(wind_measurement_height) && 
        wind_measurement_height != 2) {
      WD$WS <- WD$WS * 4.87 / log(67.8 * wind_measurement_height - 5.42)
      }
  } else {
    WD$POSIX_TIME<-as.POSIXct(WD$POSIX_TIME)
  }
  
  data_cols   <- setdiff(colnames(WD), c("POSIX_TIME", "Time", "TIMESTAMP", "TIMESTAMP_START"))
  Weather.xts <- xts(x = WD[, data_cols], order.by = WD[, "POSIX_TIME"])
  
  ### unpack constants for the station
  station_name = station_parameters$Name
  Latitude     = station_parameters$Latitude #degrees
  Longitude    = station_parameters$Longitude #degrees 
  Time_Zone    = station_parameters$Time_Zone #degrees
  Elevation    = station_parameters$Elevation #meters
  solar_const  = station_parameters$solar_const#w/m2
  
  ### Weather XTS is a made in UTC oxford time but report the timestamp in the end og the logging period. For solar time we need to use the midpoint time
  if (ICOS){
    index(Weather.xts)<-index(Weather.xts)+(60*30)
  } else {
    index(Weather.xts)<-index(Weather.xts)-(60*30)
  }  
  
  Weather.xts$Year<-as.numeric(format(index(Weather.xts),format="%Y"))
  Weather.xts$Month<-as.numeric(format(index(Weather.xts),format="%m"))
  Weather.xts$Day<-as.numeric(format(index(Weather.xts),format="%d"))
  Weather.xts$Hour<-as.numeric(format(index(Weather.xts),format="%H"))
  Weather.xts$Minute<-as.numeric(format(index(Weather.xts),format="%M"))
  Weather.xts$Day_Year<-as.numeric(format(index(Weather.xts),format="%j"))
  Weather.xts$Days_In_Year<-with(Weather.xts, ifelse(Year==2008 | Year==2012 | Year==2016 | Year==2020 | Year==2024,366,365))
  
  data_cols   <- setdiff(colnames(Weather.xts), c("POSIX_TIME", "Time", "TIMESTAMP", "TIMESTAMP_START"))
  WD <- data.frame('Time' = index(Weather.xts),Weather.xts[,data_cols],row.names = NULL)
  
  
  #############################################################################################################
  ### Checking data against the clear sky radiation to validate logger time 
  ### Clear sky radiation is also used as input in the cloudiness function for estimating net longwave radiation
  ### The Calculation of extraterrestrial radiation is based on Allen, R.G., Pereira, L.S., Raes, D., & Smith, M. (1998). Crop Evapotranspiration. Guidelines for Computing Crop Water Requirements. FAO Irrigation and Drainage Paper 56. Rome: FAO.
  ### Solar time was corrected using the Equation of Time approximation of Spencer (1971), Spencer (1971), Fourier Series Representation of the Position of the Sun.

  ### Inversrelative Earth-Sun distance
  dr<-1+0.033*cos(((2*pi)/365)*WD$Day_Year)
  ### Solar Declination 
  Declination<-0.409*sin(((2*pi)/365)*(WD$Day_Year-81))
  ### Convert latitude 
  Latitude<-(pi*Latitude)/180
  ### Daylength
  x <- -tan(Latitude) * tan(Declination)
  ws <- acos(pmin(pmax(x, -1), 1))
  WD$Daylength_h <- (24 / pi) * ws
  ### Omega_e constant
  Omega_E<-((2*pi)/WD$Days_In_Year)*(WD$Day_Year-81)
  ### Equation of time 
  h_EQT<-9.87*sin(2*Omega_E)-7.53*cos(Omega_E)-1.5*sin(Omega_E)
  ### Hour of day
  hs<-WD$Hour+(WD$Minute/60)-((Time_Zone-Longitude)/Time_Zone)+(h_EQT/60)
  ### Calculate Solar angle
  beta<-asin((sin(Latitude)*sin(Declination))+(cos(Latitude)*cos(Declination)*cos(((2*pi)/24)*(hs-12))))
  beta[which(beta<0)]=0
  WD$sun_angle<-(beta*180)/pi
  ### extraterrestrial radiation 
  WD$S_ext<-1373*dr*(sin(Declination)*sin(Latitude)+cos(Declination)*cos(Latitude)*cos(((2*pi)/24)*(hs-12)))
  ### Set negative radiation values to zero
  WD$S_ext[which(WD$S_ext<0)]=0
  WD$SW_IN[which(WD$SW_IN<0)]=0
  
  ### Clear sky ASCE-EWRI method see ASCE report Appendix D Allen et al, 2005. Or see Blonquist 2010
  
  ### Actual Vapour Pressure
  WD$ea<-(611*exp(17.27*((WD$DP)/(WD$DP-35.9+273.15)))) #return in PA
  ### Define constants
  Pa=(101325*(1-0.0000225577*Elevation)^5.25588)/1000 ###Approximately barometric pressure at Taastrup (Currently not measured at the station)
  ### psychrometric constant
  gamma<-0.000665*Pa*1000
  
  kt=1 #### Kt is an clear air constant can be changed in periods with polluted air
  WP<-(0.14*(WD$ea/1000)*Pa)+2.1 ### available water in the atmosphere 
  KB<-0.98*exp(((-0.00146*Pa)/(1*sin(beta)))-(0.075*(WP/sin(beta))^0.4)) # Blonquist 2010, equation 9
  KD<-with(WD, ifelse(KB>0.15,(0.35-0.36*KB),(0.18+0.82*KB))) # Blonquist 2010, equation 10
  WD$S_io<-WD$S_ext*(KB+KD)

  
  ###############################################################################################################################
  ### FAO Penmann equation according to Allen et al. 2006 using measured data of net radiation and soil heat flux for hourly data
  
  # Columns required for measured ET0
  ET0_required <- c("TA", "SW_IN", "SW_OUT", "LW_IN", "LW_OUT", "G", "WS", "ea")

  ### Estimating saturated Vapour Pressure in PA
  WD$es.ta<-611*exp((17.27*(WD$TA/(WD$TA+273.15-35.9))))
  ### Slope of the saturation vapor curve
  WD$S<-(2503*exp((17.27*WD$TA)/(WD$TA+237.3)))/((WD$TA+237.3)^2)*1000 # See equation 5 in the ASCE-EWRI report

  
  if (all(ET0_required %in% colnames(WD))) {
    ### Net radiation
    WD$NR<-(WD$SW_IN-WD$SW_OUT)+(WD$LW_IN-WD$LW_OUT)
    
    ### cd value to switch surface resistance from rs = 50 s m−1 during daytime and rs = 200 s m−1 during nighttime according to allen et al. 2006
    WD$cd<-with(WD, ifelse(NR>0,0.24,0.96))
    #WD$cd<-with(WD, ifelse(SW_IN>10,0.24,0.96))
    ### Allen 2006 hourly equation converted to W/m2 using the specific heat capacity for water of 2.45 MJ/Kg thus the constant is 0.408 = (1/(2450000/(60*60)))=0.001469 for hourly timesteps; CN=37.5/1000 = 0.0375 is given as mg per hour in Allen et al 2006
    WD$ET0<-(0.001469*WD$S*(WD$NR-WD$G)+gamma*0.0375/(273.15+WD$TA)*WD$WS*(WD$es.ta-WD$ea))/(WD$S+gamma*(1+WD$cd*WD$WS))
  } else {
    # If no net radiation mesured, set it to NA and continue with estimated
    missing <- ET0_required[!ET0_required %in% colnames(WD)]
    warning(paste("ET0 set to NA — missing columns:", paste(missing, collapse = ", ")))
    for (col in missing) {
      WD[[col]] <- NA
    }
    WD$NR <- NA
    WD$ET0 <- NA
  }

  ##############################################################################################################################
  ### Method to estimate net radion and soil heat flux if not measured above a reference surface for ET0 calculation  
  ### Calculate cloud cover using a minimum requirement of extraterrestrial radiation  higher than 25 Wm2 as suggested by (Kjærsgaard et al, 2007)
  ### This criteria can give large errors in the cloud cover prediction during nighttime in areas with mountains or buildings blocking the sun at sunset see discussion in page 35-36 in the ASCE report (Allen, et al. 2005)
  
  WD$Cloud.Cover<-with(WD, ifelse(S_ext>25,SW_IN/S_io,NA))
  WD$Cloud.Cover[which(WD$Cloud.Cover>1)]=1
  
  ### Interpolate cloud cover during the night
  ### Define start and end conditions as a cloudcover of 0.5
  WD$Cloud.Cover[1]<-0.5
  WD<-dplyr::mutate(WD,Cloud.Cover= replace(Cloud.Cover, n(), 0.5))
  ### Linear interpolate cloud cover through the night to the approximate morning cloud cover conditions
  WD$Cloud.Cover<-na.approx(WD$Cloud.Cover)
  ### Do not allow cloud cover values lower than 0.3 according to the ASCE-EWRI report 
  WD$Cloud.Cover<-with(WD, ifelse(Cloud.Cover<0.3,0.3,Cloud.Cover)) ## See equation 45 in the ASCE-EWRI report
  
  ###############################################################################################
  ### Net longwave radiation Rnl estimated following the FAO method following Brunt 1932, 1952 to predict surface emissivity using the method for hourly timesteps as provided in the ASCE report page 27-46 (Allen, et al. 2005)  
  
  ### cloudiness function
  fcd<-((1.35*WD$Cloud.Cover)-0.35)  ## See equation 45 in the ASCE-EWRI report
  ### net longwave radiation in term
  WD$Rnl_EST<-(0.0000000567*fcd*((273.15+WD$TA)^4)*((0.34-(0.14*sqrt((WD$ea/1000)))))) ## See equation 44 in the ASCE-EWRI Report
  ### net radiation term using an albedo of 0.23 for grass 
  WD$NR_EST<-(1-0.23)*WD$SW_IN-WD$Rnl_EST ## See equation 43 in the ASCE-EWRI Report
  ### method for soil heat flux estimation 
  WD$G_EST<-with(WD, ifelse(S_io<5,0.5*NR_EST,0.1*NR_EST)) ## See equation 65a and 65b  in the ASCE-EWRI Report 
  ### cd value to switch surface resistance from rs = 50 s m−1 during daytime and rs = 200 s m−1 during nighttime according to allen et al. 2006
  WD$cd_EST<-with(WD, ifelse(NR_EST>0,0.24,0.96))
  ### Allen 2006 hourly equation converted to W/m2 using the specific heat capacity for water of 2.45 MJ/Kg thus the constant is 0.408 = (1/(2450000/(60*60)))=0.001469 for hourly timesteps; CN=37.5/1000 = 0.0375 is given as mg per hour in Allen et al 2006
  WD$ET0_EST<-(0.001469*WD$S*(WD$NR_EST-WD$G_EST)+gamma*0.0375/(273.15+WD$TA)*WD$WS*(WD$es.ta-WD$ea))/(WD$S+gamma*(1+WD$cd_EST*WD$WS))


  #############################################################################################
  ### Daily data values
  
  data_cols   <- setdiff(colnames(WD), c("POSIX_TIME", "Time", "TIMESTAMP", "TIMESTAMP_START"))
  Weather_Hour.xts<- xts(x=WD[,data_cols],order.by=WD[ ,"Time"])
  
  ##### Calculate Megajoule for summing
  Weather_Hour.xts$SW_IN_MJ<-(Weather_Hour.xts$SW_IN*60*60)/1000000
  Weather_Hour.xts$NR_MJ<-(Weather_Hour.xts$NR*60*60)/1000000
  Weather_Hour.xts$G_MJ<-(Weather_Hour.xts$G*60*60)/1000000
  Weather_Hour.xts$NR_MJ_EST<-(Weather_Hour.xts$NR_EST*60*60)/1000000
  Weather_Hour.xts$G_MJ_EST<-(Weather_Hour.xts$G_EST*60*60)/1000000
  
  ##### Making daily mean data
  
  Weather_Day<-apply.daily(Weather_Hour.xts$TA, function(x) apply(x, 2, mean,na.rm = F))
  if (ICOS){
    Weather_Day$TA_Max <- apply.daily(Weather_Hour.xts$TA, function(x) apply(x, 2, max, na.rm = TRUE))
    Weather_Day$TA_Min <- apply.daily(Weather_Hour.xts$TA, function(x) apply(x, 2, min, na.rm = TRUE))
    Weather_Day$P <- apply.daily(Weather_Hour.xts$P, function(x) apply(x, 2, sum,na.rm = F))
  } else {
    Weather_Day$TA_Max <- apply.daily(Weather_Hour.xts$TA_max, function(x) apply(x, 2, max,na.rm = T))
    Weather_Day$TA_Min <- apply.daily(Weather_Hour.xts$TA_min, function(x) apply(x, 2, min,na.rm = T))
    Weather_Day$P_Corr <- apply.daily(Weather_Hour.xts$P_Corr, function(x) apply(x, 2, sum,na.rm = F))
  }
  Weather_Day$TA_ASCE<-(Weather_Day$TA_Max+Weather_Day$TA_Min)/2 # See equation 2 in the ASCE-EWRI Report
  Weather_Day$WS<-apply.daily(Weather_Hour.xts$WS, function(x) apply(x, 2, mean,na.rm = F))
  Weather_Day$RH<-apply.daily(Weather_Hour.xts$RH, function(x) apply(x, 2, mean,na.rm = F))
  Weather_Day$RH_Max<-apply.daily(Weather_Hour.xts$RH, function(x) apply(x, 2, max,na.rm = F))
  Weather_Day$RH_Min<-apply.daily(Weather_Hour.xts$RH, function(x) apply(x, 2, min,na.rm = F))
  Weather_Day$DP<-apply.daily(Weather_Hour.xts$DP, function(x) apply(x, 2, mean,na.rm = F))
  Weather_Day$SW_IN<-apply.daily(Weather_Hour.xts$SW_IN, function(x) apply(x, 2, mean,na.rm = F))
  Weather_Day$SW_IN_MJ<-apply.daily(Weather_Hour.xts$SW_IN_MJ, function(x) apply(x, 2, sum,na.rm = F))
  Weather_Day$S_io<-apply.daily(Weather_Hour.xts$S_io, function(x) apply(x, 2, mean,na.rm = F))
  Weather_Day$S_ext<-apply.daily(Weather_Hour.xts$S_ext, function(x) apply(x, 2, mean,na.rm = F))
  Weather_Day$SW_OUT<-apply.daily(Weather_Hour.xts$SW_OUT, function(x) apply(x, 2, mean,na.rm = F))
  Weather_Day$LW_IN<-apply.daily(Weather_Hour.xts$LW_IN, function(x) apply(x, 2, mean,na.rm = F))
  Weather_Day$LW_OUT<-apply.daily(Weather_Hour.xts$LW_OUT, function(x) apply(x, 2, mean,na.rm = F))
  Weather_Day$G<-apply.daily(Weather_Hour.xts$G, function(x) apply(x, 2, mean,na.rm = F))
  Weather_Day$NR<-apply.daily(Weather_Hour.xts$NR, function(x) apply(x, 2, mean,na.rm = F))
  Weather_Day$NR_MJ<-apply.daily(Weather_Hour.xts$NR_MJ, function(x) apply(x, 2, sum,na.rm = F))
  Weather_Day$NR_MJ_EST<-apply.daily(Weather_Hour.xts$NR_MJ_EST, function(x) apply(x, 2, sum,na.rm = F))
  Weather_Day$G_MJ<-apply.daily(Weather_Hour.xts$G_MJ, function(x) apply(x, 2, sum,na.rm = F))
  Weather_Day$G_MJ_EST<-apply.daily(Weather_Hour.xts$G_MJ_EST, function(x) apply(x, 2, sum,na.rm = F))
  Weather_Day$ET0_Hour<-apply.daily(Weather_Hour.xts$ET0, function(x) apply(x, 2, sum,na.rm = F))
  Weather_Day$ET0_Hour_EST<-apply.daily(Weather_Hour.xts$ET0_EST, function(x) apply(x, 2, sum,na.rm = F))
  Weather_Day$Daylength_h<-apply.daily(Weather_Hour.xts$Daylength_h, function(x) apply(x, 2, mean,na.rm = F))
  Weather_Day$ea<-apply.daily(Weather_Hour.xts$ea, function(x) apply(x, 2, mean,na.rm = F))#Hourly mean values as reported by S.E Jensen. 1990 Taastrup weather station
  Weather_Day$es.ta<-apply.daily(Weather_Hour.xts$es.ta, function(x) apply(x, 2, mean,na.rm = F)) ##Hourly mean values as reported by S.E Jensen. 1990
  Weather_Day$S<-(2503*exp((17.27*Weather_Day$TA)/(Weather_Day$TA+237.3)))/((Weather_Day$TA+237.3)^2) # See equation 5 in the ASCE-EWRI report
  Weather_Day$S_mean<-apply.daily(Weather_Hour.xts$S, function(x) apply(x, 2, mean,na.rm = F)) ##
  

### FAO Penman Daily as reported in The ASCE standardized reference evapotranspiration equation. Reston, VA: American Society of Civil Engineers. https://doi.org/10.1061/9780784408056

  Weather_Day$es.ta_Max<-0.611*exp((17.27*(Weather_Day$TA_Max/(Weather_Day$TA_Max+273.15-35.9)))) ### See equation 8 in the ASCE-EWRI-Report 
  Weather_Day$es.ta_Min<-0.611*exp((17.27*(Weather_Day$TA_Min/(Weather_Day$TA_Min+273.15-35.9)))) ### See equation 8 in the ASCE-EWRI-Report 
  Weather_Day$es.ta_ASCE<-(Weather_Day$es.ta_Max+Weather_Day$es.ta_Min)/2 ### See equation 7 in the ASCE-EWRI-Report 
  Weather_Day$ea_ASCE<-Weather_Day$ea/1000 ### Suggested to use averaged over daily period based on hourly data as the preferred method, see table 3 in in the ASCE-EWRI-Report 
  Weather_Day$ea_ASCE2<-Weather_Day$ea_FAO<-((Weather_Day$es.ta_Min*(Weather_Day$RH_Max/100))+(Weather_Day$es.ta_Max*(Weather_Day$RH_Min/100)))/2 ### Suggested to be be the second preferred method, see table 3 in in the ASCE-EWRI-Report 
  Weather_Day$S_ASCE<-(2503*exp((17.27*Weather_Day$TA_ASCE)/(Weather_Day$TA_ASCE+237.3)))/((Weather_Day$TA_ASCE+237.3)^2)
  gamma2<-gamma/1000 ## in KPa
  Weather_Day$gamma2 <- gamma2
  
  cd_day<-0.34
  ### Calculation using S, ea, es.ta and air temperature averaged over the 24 hour period, based on hourly data, see table 3 in in the ASCE-EWRI-Report 
  Weather_Day$ET0_Day<-(0.408*(Weather_Day$S)*(Weather_Day$NR_MJ-Weather_Day$G_MJ)+gamma2*(900/(273.15+Weather_Day$TA))*Weather_Day$WS*(Weather_Day$es.ta/1000-Weather_Day$ea/1000))/((Weather_Day$S)+gamma2*(1+cd_day*Weather_Day$WS)) 
  Weather_Day$ET0_Day_EST<-(0.408*(Weather_Day$S)*(Weather_Day$NR_MJ_EST-Weather_Day$G_MJ_EST)+gamma2*(900/(273.15+Weather_Day$TA))*Weather_Day$WS*(Weather_Day$es.ta/1000-Weather_Day$ea/1000))/((Weather_Day$S)+gamma2*(1+cd_day*Weather_Day$WS))
  
  ### Calculation based on only ea being averaged value over the 24 hour period, based on hourly data, with the other variables as min/max approach (max+min)/2, see table 3 in in the ASCE-EWRI-Report 
  Weather_Day$ET0_Day_ASCE<-(0.408*Weather_Day$S_ASCE*(Weather_Day$NR_MJ-Weather_Day$G_MJ)+gamma2*(900/(273.15+Weather_Day$TA_ASCE))*Weather_Day$WS*(Weather_Day$es.ta_ASCE-Weather_Day$ea_ASCE))/(Weather_Day$S_ASCE+gamma2*(1+cd_day*Weather_Day$WS)) 
  Weather_Day$ET0_Day_ASCE_EST<-(0.408*Weather_Day$S_ASCE*(Weather_Day$NR_MJ_EST-Weather_Day$G_MJ_EST)+gamma2*(900/(273.15+Weather_Day$TA_ASCE))*Weather_Day$WS*(Weather_Day$es.ta_ASCE-Weather_Day$ea_ASCE))/(Weather_Day$S_ASCE+gamma2*(1+cd_day*Weather_Day$WS)) 
  
  ### Calculation S, ea, es.ta and air temperature is estimated using min/max approach
  Weather_Day$ET0_Day_ASCE2<-(0.408*Weather_Day$S_ASCE*(Weather_Day$NR_MJ-Weather_Day$G_MJ)+gamma2*(900/(273.15+Weather_Day$TA_ASCE))*Weather_Day$WS*(Weather_Day$es.ta_ASCE-Weather_Day$ea_ASCE2))/(Weather_Day$S_ASCE+gamma2*(1+cd_day*Weather_Day$WS)) 
  Weather_Day$ET0_Day_ASCE2_EST<-(0.408*Weather_Day$S_ASCE*(Weather_Day$NR_MJ_EST-Weather_Day$G_MJ_EST)+gamma2*(900/(273.15+Weather_Day$TA_ASCE))*Weather_Day$WS*(Weather_Day$es.ta_ASCE-Weather_Day$ea_ASCE2))/(Weather_Day$S_ASCE+gamma2*(1+cd_day*Weather_Day$WS)) 
  
  
  ### Make a piecewise-linear adjustment of cd based on the daylength
  Weather_Day$cd_daylength <- with(Weather_Day, ifelse(
    Weather_Day$Daylength_h >= 12,
    0.34 - (Weather_Day$Daylength_h - 12) * (0.34 - 0.24) / (24 - 12),   # 12–24h,  reduce cd linearly towards 0.24 (Allen et al 2006): 0.34 → 0.24
    0.96 - (Weather_Day$Daylength_h - 0)  * (0.96 - 0.34) / (12 - 0)     # 12-0h, increase cd linearly towards 0.96 (Allen et al 2006):  0.34 → 0.96
  ))
  
  Weather_Day$ET0_Day_piecewise_dl <-(0.408*(Weather_Day$S)*(Weather_Day$NR_MJ-Weather_Day$G_MJ)+gamma2*(900/(273.15+Weather_Day$TA))*Weather_Day$WS*(Weather_Day$es.ta/1000-Weather_Day$ea/1000))/((Weather_Day$S)+gamma2*(1+Weather_Day$cd_daylength*Weather_Day$WS)) 
  Weather_Day$ET0_Day_EST_piecewise_dl<-(0.408*(Weather_Day$S)*(Weather_Day$NR_MJ_EST-Weather_Day$G_MJ_EST)+gamma2*(900/(273.15+Weather_Day$TA))*Weather_Day$WS*(Weather_Day$es.ta/1000-Weather_Day$ea/1000))/((Weather_Day$S)+gamma2*(1+Weather_Day$cd_daylength*Weather_Day$WS))
  
  Weather_Day$ET0_Day_ASCE_piecewise_dl <-(0.408*Weather_Day$S_ASCE*(Weather_Day$NR_MJ-Weather_Day$G_MJ)+gamma2*(900/(273.15+Weather_Day$TA_ASCE))*Weather_Day$WS*(Weather_Day$es.ta_ASCE-Weather_Day$ea_ASCE))/(Weather_Day$S_ASCE+gamma2*(1+Weather_Day$cd_daylength*Weather_Day$WS)) 
  Weather_Day$ET0_Day_ASCE_EST_piecewise_dl <-(0.408*Weather_Day$S_ASCE*(Weather_Day$NR_MJ_EST-Weather_Day$G_MJ_EST)+gamma2*(900/(273.15+Weather_Day$TA_ASCE))*Weather_Day$WS*(Weather_Day$es.ta_ASCE-Weather_Day$ea_ASCE))/(Weather_Day$S_ASCE+gamma2*(1+Weather_Day$cd_daylength*Weather_Day$WS)) 
  
  Weather_Day$ET0_Day_ASCE2_piecewise_dl <-(0.408*Weather_Day$S_ASCE*(Weather_Day$NR_MJ-Weather_Day$G_MJ)+gamma2*(900/(273.15+Weather_Day$TA_ASCE))*Weather_Day$WS*(Weather_Day$es.ta_ASCE-Weather_Day$ea_ASCE2))/(Weather_Day$S_ASCE+gamma2*(1+Weather_Day$cd_daylength*Weather_Day$WS)) 
  Weather_Day$ET0_Day_ASCE2_EST_piecewise_dl <-(0.408*Weather_Day$S_ASCE*(Weather_Day$NR_MJ_EST-Weather_Day$G_MJ_EST)+gamma2*(900/(273.15+Weather_Day$TA_ASCE))*Weather_Day$WS*(Weather_Day$es.ta_ASCE-Weather_Day$ea_ASCE2))/(Weather_Day$S_ASCE+gamma2*(1+Weather_Day$cd_daylength*Weather_Day$WS)) 
  

  ### Create final data frame
  Day <- data.frame('Time' = index(Weather_Day),Weather_Day[,c(1:ncol(Weather_Day))],row.names = NULL)
  Day$Date<-strptime(Day$Time,format="%Y-%m-%d")
  Day$Year<-as.numeric(format(Day$Date,format="%Y"))
  Day$Month<-as.factor(format(Day$Date,format="%b"))
  Day$Day<-as.numeric(format(Day$Date,format="%d"))
  Day$Day_Year<-as.numeric(format(Day$Date,format="%j"))
  
  return_list = list(Day,WD)
  return(return_list)
}


# TODO: Now prepare all the data, adjust all the paths to the actual files and select which stations to run


### Set up Constants for Taastrup
taastrup_inputs <- list(
  path        = "./PATH_TO_FILE/TAASTRUP_20140101_20241231_HOURLY.csv",
  skiprows    = 34,
  Name        = "Taastrup",
  Latitude    = 55.67, #degress
  Longitude   = 12.30, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 28, #meters
  solar_const = 1373, #w/m2
  wind_height = 2, #m  
  rh_height = 2
)

### Set up Constants for Abisko #From: https://meta.icos-cp.eu/resources/stations/ES_SE-Sto
abisko_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_SE-Sto_METEO_L2_2022-2025.csv",
  skiprows    = 0,
  Name        = "Abisko",
  Latitude    = 68.36, #degress
  Longitude   = 19.05, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 351, #meters
  solar_const = 1373, #w/m2
  wind_height = 2.2, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 2.5
)

### Set up Constants for Borgo_Cioffi #From: https://meta.icos-cp.eu/resources/stations/ES_IT-BCi
Borgo_Cioffi_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_IT-BCi_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Borgo_Cioffi",
  Latitude    = 40.52, #degress
  Longitude   = 14.96, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 10, #meters
  solar_const = 1373, #w/m2
  wind_height = 2.1, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 2
)

### Set up Constants for Sodankyla #From: https://meta.icos-cp.eu/resources/stations/ES_FI-Sod
Sodankyla_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_FI-Sod_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Sodankyla",
  Latitude    = 67.36, #degress
  Longitude   = 26.63, #degrees 
  Time_Zone   = 30, #degrees
  Elevation   = 187, #meters
  solar_const = 1373, #w/m2
  wind_height = 25.1, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 25.1
)

### Set up Constants for Hohes_Holz #From: https://meta.icos-cp.eu/resources/stations/ES_DE-HoH
Hohes_Holz_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_DE-HoH_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Hohes_Holz",
  Latitude    = 52.09, #degress
  Longitude   = 11.22, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 217, #meters
  solar_const = 1373, #w/m2
  wind_height = 45, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 49
)

### Set up Constants for Varrio #From: https://meta.icos-cp.eu/resources/stations/ES_FI-Var
Varrio_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_FI-Var_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Varrio",
  Latitude    = 67.75, #degress
  Longitude   = 29.61, #degrees 
  Time_Zone   = 30, #degrees
  Elevation   = 395, #meters
  solar_const = 1373, #w/m2
  wind_height = 16.6, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 15
)


### Set up Constants for Degero #From: https://meta.icos-cp.eu/resources/stations/ES_SE-Deg
Degero_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_SE-Deg_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Degero",
  Latitude    = 64.18203, #degress
  Longitude   = 19.55654, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 270, #meters
  solar_const = 1373, #w/m2
  wind_height = 3, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 2.03
)

### Set up Constants for Hyltemossa #From: https://meta.icos-cp.eu/resources/stations/ES_SE-Htm
Hyltemossa_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_SE-Htm_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Hyltemossa",
  Latitude    = 56.09763, #degress
  Longitude   = 13.41897, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 115, #meters
  solar_const = 1373, #w/m2
  wind_height = 27, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 24
)

### Set up Constants for Loobos #From: https://meta.icos-cp.eu/objects/QfstRcIlaOI5kNIgBhSCKinI
Loobos_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_NL-Loo_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Loobos",
  Latitude    = 52.166447, #degress
  Longitude   = 5.74355, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 33, #meters
  solar_const = 1373, #w/m2
  wind_height = 2.4, #m s-1 IMPORTANT, this is the value for WS_5, so I made sure that if WS_5 exists in the dataset, it will use that variable
  rh_height = 38.2
)

### Set up Constants for LasMajadas #From: https://meta.icos-cp.eu/objects/ei48butWy0H0b12KOZy2njyw
LasMajadas_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_ES-LMa_METEO_L2.csv",
  skiprows    = 0,
  Name        = "LasMajadas",
  Latitude    = 39.94033, #degress
  Longitude   = -5.77465, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 265, #meters
  solar_const = 1373, #w/m2
  wind_height = 15.6, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 8
)

### Set up Constants for Castelporziano #From: https://meta.icos-cp.eu/resources/stations/ES_IT-Cp2
Castelporziano_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_IT-Cp2_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Castelporziano",
  Latitude    = 41.704266, #degress
  Longitude   = 12.357293, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 17, #meters
  solar_const = 1373, #w/m2
  wind_height = 21, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 21
)

### Set up Constants for Font_Blanche #From: https://meta.icos-cp.eu/objects/sf_1BWI_jtZMQ8sZZJ7sMg2y
Font_Blanche_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_FR-FBn_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Font_Blanche",
  Latitude    = 43.24079, #degress
  Longitude   = 5.67865, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 436, #meters
  solar_const = 1373, #w/m2
  wind_height = 2.1, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 16.9
)


### Set up Constants for Kenttarova #From: https://meta.icos-cp.eu/resources/stations/ES_FI-Ken
Kenttarova_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_FI-Ken_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Kenttarova",
  Latitude    = 67.98721, #degress
  Longitude   = 24.24301, #degrees 
  Time_Zone   = 30, #degrees
  Elevation   = 347, #meters
  solar_const = 1373, #w/m2
  wind_height = 24, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 2
)

### Set up Constants for Toulouse #From: https://meta.icos-cp.eu/resources/stations/ES_FR-Tou
Toulouse_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_FR-Tou_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Toulouse",
  Latitude    = 43.572857, #degress
  Longitude   = 1.37474, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 158, #meters
  solar_const = 1373, #w/m2
  wind_height = 9, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 10
)

### Set up Constants for Grosses_Bruch #From: https://meta.icos-cp.eu/resources/stations/ES_DE-GsB
Grosses_Bruch_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_DE-GsB_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Grosses_Bruch",
  Latitude    = 52.029648, #degress
  Longitude   = 11.10478, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 78, #meters
  solar_const = 1373, #w/m2
  wind_height = 2.1, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 2
)

### Set up Constants for Fendt #From: https://meta.icos-cp.eu/resources/stations/ES_DE-Fen
Fendt_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_DE-Fen_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Fendt",
  Latitude    = 47.832905, #degress
  Longitude   = 11.060701, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 595, #meters
  solar_const = 1373, #w/m2
  wind_height = 3.48, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv) 
  rh_height = 3.4
)

### Set up Constants for Rollesbroich #From: https://meta.icos-cp.eu/resources/stations/ES_DE-RuR
Rollesbroich_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_DE-RuR_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Rollesbroich",
  Latitude    = 50.621914, #degress
  Longitude   = 6.304126, #degrees 
  Time_Zone   = 15, #degrees
  Elevation   = 514, #meters
  solar_const = 1373, #w/m2
  wind_height = 2.6, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv)
  rh_height = 2.58
)


### Set up Constants for Siikaneva #From: https://meta.icos-cp.eu/resources/stations/ES_FI-Sii
Siikaneva_inputs <- list(
  path        = "./PATH_TO_FILE/ICOSETC_FI-Sii_METEO_L2.csv",
  skiprows    = 0,
  Name        = "Siikaneva",
  Latitude    = 61.83265, #degress
  Longitude   = 24.19285, #degrees 
  Time_Zone   = 30, #degrees
  Elevation   = 164, #meters
  solar_const = 1373, #w/m2
  wind_height = 3, #m (found in L2 ARCHIVE, ICOSETC_stationname_VARINFO_METEO_L2.csv)
  rh_height = 2.85
)

###Interim data until End of August 2026:
abisko_inputs_INTERIM <- abisko_inputs
abisko_inputs_INTERIM$path <- "./PATH_TO_FILE/ICOSETC_SE-Sto_METEO_INTERIM_L2.csv"
abisko_inputs_INTERIM$Name <- paste(abisko_inputs$Name , "INTERIM", sep="_")

Degero_inputs_INTERIM <- Degero_inputs
Degero_inputs_INTERIM$path <- "./PATH_TO_FILE/ICOSETC_SE-Deg_METEO_INTERIM_L2.csv"
Degero_inputs_INTERIM$Name <- paste(Degero_inputs$Name , "INTERIM", sep="_")

Siikaneva_inputs_INTERIM <- Siikaneva_inputs
Siikaneva_inputs_INTERIM$path <- "./PATH_TO_FILE/ICOSETC_FI-Sii_METEO_INTERIM_L2.csv"
Siikaneva_inputs_INTERIM$Name <- paste(Siikaneva_inputs$Name , "INTERIM", sep="_")

Borgo_Cioffi_inputs_INTERIM <- Borgo_Cioffi_inputs
Borgo_Cioffi_inputs_INTERIM$path <- "./PATH_TO_FILE/ICOSETC_IT-BCi_METEO_INTERIM_L2.csv"
Borgo_Cioffi_inputs_INTERIM$Name <- paste(Borgo_Cioffi_inputs$Name , "INTERIM", sep="_")

# TODO: Select which stations to run
#stations <- list(taastrup_inputs,abisko_inputs,Borgo_Cioffi_inputs,Sodankyla_inputs,Hohes_Holz_inputs,Degero_inputs,Hyltemossa_inputs,Loobos_inputs,LasMajadas_inputs,Varrio_inputs,Castelporziano_inputs,Font_Blanche_inputs,Kenttarova_inputs,Toulouse_inputs,Grosses_Bruch_inputs,Fendt_inputs,Rollesbroich_inputs)
stations <- list(taastrup_inputs,Grosses_Bruch_inputs,Rollesbroich_inputs,Toulouse_inputs,LasMajadas_inputs,abisko_inputs_INTERIM,Degero_inputs_INTERIM,Siikaneva_inputs_INTERIM,Borgo_Cioffi_inputs_INTERIM)
for (station in stations) {
  print(station$Name)
  if (station$Name=="Taastrup"){
    result <- calc_ET0(station,ICOS=FALSE)
  } else {
    result <- calc_ET0(station,ICOS=TRUE)
  }

  Day    <- result[[1]]
  Hour   <- result[[2]]
  
  # save each station using its name
  # TODO: set the output path
  sub_dir <- paste0("./Output/", station$Name, "/")
  if (! file.exists(sub_dir)){
    dir.create(sub_dir )
    }
    
  write.csv(Day,  paste0(sub_dir , station$Name,  "_daily.csv"),  row.names = FALSE)
  write.csv(Hour, paste0(sub_dir , station$Name,  "_hourly.csv"), row.names = FALSE)
  
  ### Check alignment of logger time and solar time 
  Period<-c(as.POSIXct("2024-07-25 00:00:00"),as.POSIXct("2024-07-30 24:00:00"))
  SW_IN_Plot<-ggplot(Hour)+
    theme_bw()+
    ggtitle("Global Radiation (SW_IN)")+
    geom_line(aes(x=Time,y=SW_IN,colour="measured data (SW_IN)"))+
    geom_line(aes(x=Time,y=S_io,colour="clear sky model (S_io)"))+
    #geom_line(aes(x=Time,y=S_io_simple),colour="red")+
    #geom_line(aes(x=Time,y=S_io_simple2),colour="red")+
    xlab("")+
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1000))+
    geom_hline(yintercept=0)+
    theme(legend.title = element_blank())+
    ylab(expression(paste((W/m^2))))+
    theme(legend.position = c(0.5, 0.93),legend.background = element_blank())+
    scale_x_datetime(limits = Period,labels = date_format("%b-%d %H:%M"),breaks=date_breaks("4 hours"))+
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  
  ggsave(paste0("./Output/", station$Name, "/SW_IN_", station$Name, "_plot.png"), plot =SW_IN_Plot, device = "png", path ="./" , width = 15, height = 20, units = c("cm"))
  
}

###References 

### Kjaersgaard, J.H., Cuenca, R.H., Plauborg, F.L., Hansen, S., 2007. 
### Long-term comparisons of net radiation calculation schemes. 
### Boundary-Layer Meteorol 123, 417–431. https://doi.org/10.1007/s10546-006-9151-8 

### Allen, R.G., Walter, I.A., Elliott, R., Howell, T.A., Itenfisu, D., Jensen, M., 2005. 
### The ASCE Standardized Reference Evapotranspiration Equation (Final Report).
### Environmental and Water Resources Institute of the American Society of Civil Engineers. 
### simple cloud cover function

### Blonquist JM, Allen RG, Bugbee B (2010) 
### An evaluation of the net radiation sub-model in the ASCE standardised reference evapotranspiration equation: 
### Implications for evapotranspiration prediction. Agric Water Manag 97:1026-1038. doi: 10.1016/J.AGWAT.2010.02.008

### Allen, R. G., Pereira, L. S., Raes, D., & Smith, M. (1998). Crop evapotranspiration: 
### Guidelines for computing crop water requirements (FAO Irrigation and Drainage Paper No. 56). Food and Agriculture Organization of the United Nations, Rome.

### Allen, R. G., Pereira, L. S., Smith, M., Raes, D., & Wright, J. L. (2006). 
### A recommendation on standardized surface resistance for hourly calculation of reference ET0 by the FAO56 Penman–Monteith method. 
### Agricultural Water Management, 81(1–2), 1–22. https://doi.org/10.1016/j.agwat.2005.03.007



