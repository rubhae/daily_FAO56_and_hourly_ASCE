# daily_FAO56_and_hourly_ASCE
This repository stores the code and some data for the manuscript "Evaluating Differences Between Daily and Hourly FAO-56 Penman-Monteith Reference Evapotranspiration in Northern Latitudes" by Ruben Häberli and Simon F. Svane

## steps
In order to recreate all the figures in the article, you have to recreate the following steps:
1. download the ICOS data from <https://www.icos-cp.eu/data-services/data-portal>
2. download the Taastrup lysimeter data from 00_Taastrup_Lysimeter_Data.csv
3. Adjust the links in 01_calculate_dailyFAO56_and_hourlyASCE.R to the ICOS data you downloaded and run it to get the daily FAO56 and hourly ASCE estimates.
4. If you want to create the logistic fit for the surface resistance based on your data, you have to run 02_dailyFAO56_cd_optimization.R, this is not necessary to compare the hourly and daily estimates.
5. To create the figures from the manuscript, you can run the Python scripts 03_create_plots_taastrup.ipynb and 04_create_plots_ICOS.ipynb:
- 03_create_plots_taastrup.ipynb for figures 2, 3, 5, 7, S7
- 04_create_plots_ICOS.ipynb for figures 4, 6, S1, table 2 and the figure in the graphical abstract
6. To create the figures in the supplement, you can run the Python scripts 05_plots_supplement_aggregation_methods.ipynb and 06_plots_supplement_wind_speed.ipynb:
- 05_plots_supplement_aggregation_methods.ipynb for figures S2, S3, S4
- 06_plots_supplement_wind_speed.ipynb for figures S5, S6
