### Script made for validating FAO56 Penman–Monteith method for Hourly and Daily data 
### The script Also contain the ASCE method for estimating Net radiation and soil heat flux for Hourly data. 
### Simon Fiil Svane, sfs@plen.ku.dk

Sys.setenv(TZ='UTC',"LANGUAGE"="EN")  ##make sure your computer is setup in UTC time zone without daylight savings
options(scipen = 999)

library(ggplot2)
library(xts)
library(scales)
#library(plyr)
library(dplyr)
library(tidyr)
#library(reshape2)
#library(plotly)
#library(readxl)
#library(writexl)
#library(scales)
#library(ggpmisc)
#library(ggrepel)
library(ggpubr)
library(cowplot)
library(ggpmisc)
library(lubridate)
library(minpack.lm)
library(jsonlite)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))### Set Working directory to the current folder


### FAO penman as a function of cd
calc_ET0_day <- function(cd, row) {
  (0.408 * row$S * (row$NR_MJ - row$G_MJ) +
     row$gamma2 * (900 / (273.15 + row$TA)) *
     row$WS * (row$es.ta/1000 - row$ea/1000)) /
    (row$S + row$gamma2 * (1 + cd * row$WS))
}

### Same for EST
calc_ET0_day_EST <- function(cd, row) {
  (0.408 * row$S * (row$NR_MJ_EST - row$G_MJ_EST) +
     row$gamma2 * (900 / (273.15 + row$TA)) *
     row$WS * (row$es.ta/1000 - row$ea/1000)) /
    (row$S + row$gamma2 * (1 + cd * row$WS))
}

# TODO: select stations to include in the logistical fit
### List of stations to include in the fit
stations <- list("Taastrup","Abisko_INTERIM","Degero_INTERIM","Siikaneva_INTERIM",
                 "Grosses_Bruch","Rollesbroich","Toulouse","Borgo_Cioffi_INTERIM",
                 "LasMajadas")

# TODO:  change the sub_dir to the same name as the output in the 01_calculate_dailyFAO56_...
# Add all the stations into one file
all_days <- list()
all_days_full <- list()
for (i in seq_along(stations)) {
  station <- stations[[i]]
  sub_dir <- paste0("./Output/", station, "/")
  Day <- read.csv(paste0(sub_dir , station,  "_daily.csv"))
  
  ###################################################################################################################################################################
  #### Optimize script to sigmoid function 
  # Use measured net radiation and G for Taastrup and modelled for the ICOS stations
  if (station=="Taastrup"){
    Day_clean<-dplyr::select(Day,Time,Month,Year,Day_Year,Daylength_h,TA,S,NR_MJ,G_MJ,WS,es.ta,ea,ET0_Hour,ET0_Day,gamma2)
    Day_clean<-filter(Day_clean,Year>2016) # only use Taastrup data after 2016
  } else {
    Day_clean<-dplyr::select(Day,Time,Month,Year,Day_Year,Daylength_h,TA,S,NR_MJ_EST,G_MJ_EST,WS,es.ta,ea,ET0_Hour_EST,ET0_Day_EST,gamma2)
    Day_clean <- Day_clean |>
      dplyr::rename_with(
        ~ sub("_EST$", "", .x),
        ends_with("_EST")
      )
  }
  
  Day_clean<-na.omit(Day_clean)
  all_days[[i]] <- Day_clean
  all_days_full[[i]] <- Day
}
all_data <- dplyr::bind_rows(all_days)

### Create minimise function
opt_cd_all <- function(i) {
  f <- function(cd) {
    (calc_ET0_day(cd, all_data[i, ]) - all_data$ET0_Hour[i])^2
  }
  optimize(f, interval = c(0.24, 0.96))$minimum
}
all_data$cd_opt <- sapply(1:nrow(all_data), opt_cd_all)

# Create a dataset of how the values would look unconstrained, allow for unphysical values
opt_cd_unconstrained <- function(i) {
  f <- function(cd) {
    (calc_ET0_day(cd, all_data[i, ]) - all_data$ET0_Hour[i])^2
  }
  optimize(f, interval = c(-0.2, 1.2))$minimum
}
all_data$cd_unconstrained <- sapply(1:nrow(all_data), opt_cd_unconstrained)

### Define start and end points
cd_opt <- seq(0.24,0.24,length.out = 500000)
Daylength_h<- seq(24,24,length.out = 500000)
Border1<-data.frame(Daylength_h,cd_opt)

Day_fit <- full_join(all_data,Border1)

cd_opt <- seq(0.96,0.96,length.out = 20000)
Daylength_h<- seq(0,0,length.out = 20000)
Border2<-data.frame(Daylength_h,cd_opt)
Day_fit <- full_join(Day_fit,Border2)

### create sigmoid function
start_list = list(
  a = 0.24,   # summer minimum
  b = 0.7,   # amplitude
  c = 0.3,   # slope
  d = 12     # midpoint (≈ equinox)
)
fit2_all <- nlsLM(
  cd_opt ~ a + b / (1 + exp(c * (Daylength_h - d))),
  data = Day_fit,
  start = start_list
)
all_data$cd_day <- predict(fit2_all, newdata = all_data)

# Create prediction grid
x_seq <- seq(min(Day_fit$Daylength_h),
             max(Day_fit$Daylength_h),
             length.out = 200)

pred_df <- data.frame(
  Daylength_h = x_seq,
  cd_fit = predict(fit2_all, newdata = data.frame(Daylength_h = x_seq))
)

#dataframe for linear Cd comparison
pts <- data.frame(
  x = c(0, 12, 24),
  y = c(0.96, 0.34, 0.24)
)

# Plot
cd_fit_Plot<-ggplot(Day_fit, aes(x = Daylength_h, y = cd_opt)) +
  geom_point(color = "grey40") +
  geom_line(data = pts, aes(x = x, y = y),color = "lightblue", linewidth = 1.2 ) +
  geom_line(data = pred_df, aes(y = cd_fit), color = "blue", linewidth = 1.2) +
  labs(
    title = "Nonlinear fit: cd vs Daylength",
    x = "Daylength (hours)",
    y = expression(c[d]~"(optimized)")
  ) +
  theme_minimal()
# TODO: change name of the fit plot if needed
ggsave(paste0("./cd_fit_all_stations_plot.png"), plot =cd_fit_Plot, device = "png", path ="./" , width = 15, height = 20, units = c("cm"))


# TODO: change out dir name if needed
out_dir <- "./logistic_fit_info/"

# 1. Data behind the plot
write.csv(Day_fit[, c("Daylength_h", "cd_opt")],
          file.path(out_dir, "cd_fit_points.csv"), row.names = FALSE)
write.csv(Day_fit[, c("Daylength_h", "cd_unconstrained")],
          file.path(out_dir, "cd_fit_points_unconstrained.csv"), row.names = FALSE)
write.csv(pts,     file.path(out_dir, "cd_fit_pts_line.csv"),  row.names = FALSE)
write.csv(pred_df, file.path(out_dir, "cd_fit_pred_df.csv"),   row.names = FALSE)

# 2. Everything needed to redo the fit
coefs  <- coef(fit2_all)
smry   <- summary(fit2_all)

fit_info <- list(
  formula       = "cd_opt ~ a + b / (1 + exp(-c * (Daylength_h - d)))",
  fitted_params = as.list(coefs),
  std_errors    = as.list(smry$coefficients[, "Std. Error"]),
  start         = as.list(start_list),                 # your start list (use your own object name)
  method        = "nlsLM (Levenberg-Marquardt, minpack.lm), unbounded",
  n_obs         = nobs(fit2_all),
  residual_se   = smry$sigma,
  df_residual   = smry$df[2],
  rss           = sum(residuals(fit2_all)^2),
  convergence   = list(info = fit2_all$convInfo$stopMessage,
                       iterations = fit2_all$convInfo$finIter),
  x_range       = range(Day_fit$Daylength_h, na.rm = TRUE)
)

# +/-Inf is not valid JSON, so write it as strings
write_json(fit_info, file.path(out_dir, "cd_fit_all_params.json"),
           auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "string")

# 3. Print to console
print(smry)
print(coefs, digits = 15)
cat("\nResidual SE:", smry$sigma, " n =", nobs(fit2_all), "\n")
cat("Start values:\n");  print(start_list)
cat("Bounds:\n"); print(fit_info$lower); print(fit_info$upper)


# Now create the data for all the stations individually
for (i in seq_along(stations)) {
  station <- stations[[i]]
  Day_clean <- all_days[[i]]
  sub_dir <- paste0("./Output/", station, "/")
  #print(station)
  
  ### Create minimise function
  opt_cd <- function(i) {
    f <- function(cd) {
      (calc_ET0_day(cd, Day_clean[i, ]) - Day_clean$ET0_Hour[i])^2
    }
    optimize(f, interval = c(0.24, 0.96))$minimum
  }
  
  #Day_clean$cd_opt <- sapply(1:nrow(Day_clean), opt_cd)
  
  ### Define start and end points
  
  #cd_opt <- seq(0.24,0.24,length.out = 2000)
  #Daylength_h<- seq(24,24,length.out = 2000)
  #Border1<-data.frame(Daylength_h,cd_opt)
  
  #Day_fit <- full_join(Day_clean,Border1)
  
  #cd_opt <- seq(0.96,0.96,length.out = 2000)
  #Daylength_h<- seq(0,0,length.out = 2000)
  #Border2<-data.frame(Daylength_h,cd_opt)
  #Day_fit <- full_join(Day_fit,Border2)
  
  ### create sigmiod function
  #fit2 <- nlsLM(
  #  cd_opt ~ a + b / (1 + exp(-c * (Daylength_h - d))),
  #  data = Day_fit,
  #  start = list(
  #    a = 0.2,   # winter minimum
  #    b = 0.3,   # amplitude
  #    c = 0.3,   # slope
  #    d = 12     # midpoint (≈ equinox)
  #  )
  #)
  
  #Day_clean$cd_day <- predict(fit2, newdata = Day_clean)
  
  # Create prediction grid
  #x_seq <- seq(min(Day_fit$Daylength_h),
  #             max(Day_fit$Daylength_h),
  #             length.out = 200)
  
  #pred_df <- data.frame(
  #  Daylength_h = x_seq,
  #  cd_fit = predict(fit2, newdata = data.frame(Daylength_h = x_seq))
  #)
  
  #dataframe for linear Cd comparison
  #pts <- data.frame(
  #  x = c(0, 12, 24),
  #  y = c(0.96, 0.34, 0.24)
  #)

  # Plot
  #cd_fit_Plot<-ggplot(Day_fit, aes(x = Daylength_h, y = cd_opt)) +
  #  geom_point(color = "grey40") +
  #  geom_line(data = pts, aes(x = x, y = y),color = "lightblue", linewidth = 1.2 ) +
  #  geom_line(data = pred_df, aes(y = cd_fit), color = "blue", linewidth = 1.2) +
  #  labs(
  #    title = "Nonlinear fit: cd vs Daylength",
  #    x = "Daylength (hours)",
  #    y = expression(c[d]~"(optimized)")
  #  ) +
  #  theme_minimal()
  #ggsave(paste0("./Output/", station, "/cd_fit_", station, "_plot.png"), plot =cd_fit_Plot, device = "png", path ="./" , width = 15, height = 20, units = c("cm"))

  # Get the ET0 with the fitted cd:
  Day <- all_days_full[[i]]
  #Day$cd_individual_fit <- predict(
  #  fit2,
  #  newdata = data.frame(Daylength_h = Day$Daylength_h)
  #)
  
  Day$cd_fit <- predict(
    fit2_all,
    newdata = data.frame(Daylength_h = Day$Daylength_h)
  )
  
  if (station=="Taastrup"){
    #Day$ET0_Day_individual_fit <- calc_ET0_day(Day$cd_individual_fit,Day)
    Day<-filter(Day,Year>2016)
    Day$ET0_Day_fit <- calc_ET0_day(Day$cd_fit,Day)
  } else {
    #Day$ET0_Day_individual_fit_EST <- calc_ET0_day_EST(Day$cd_individual_fit,Day)
    Day$ET0_Day_fit_EST <- calc_ET0_day_EST(Day$cd_fit,Day)
  }
  # TODO: change the output name and directory if needed
  write.csv(Day,  paste0(sub_dir , station,  "_daily_fitted.csv"),  row.names = FALSE)
}
