# sondeOHcomp
analysis and plotting scripts for Seasonal Oxidant Responses to ENSO and the IOD: Insights from Ozonesondes and Applications to Simulated Ozone and OH

These scripts support the analyses and create the figures used in the manuscript "Seasonal Oxidant Responses to ENSO and the IOD: Insights from Ozonesondes and Applications to Simulated Ozone and OH", which is being submitted to the Journal of Geophysical Research Atmospheres.

sondemodcomp.py compares modeled ozone and OH columns with HEGIFTOM ozonesonde columns and the MEI and DMI indices. It creates figures 1,5, and 6 of the manuscript, as well as Fig. S3 in the Supplement to the manuscript. It also calculates and writes out the statistics from the comparison shown in Table 2.

Within sondemodcomp, keywords to HEGcolvsmod allow specification of the beginning and end years to analyze (yeari and yearf); the primary species to analyze (spc); the type of column (col) such as tropospheric column (tcol); the month to analyze (month); whether to write the statistics out to a file; the primary and additional model simuations to analyze (expID, expID2, expID3); additional species to analyze (extraspc) such as OH; whether to save the figures (savefigs, savebar); and which satations to include (psations)

sondeMLRcomp.py reads and plots the seasonal cycle of the multiple linear regression coefficients to create Fig. 2 (with spec='O3') and Supplemental Fig. S4 (with spec='OH'). The plotobsvmodENSIOD function creates the plots, readobsMLRcoefs reads the multiple linear regression (MLR) coefficients for the specified metric (ENSO or IOD) and columns type (such as tcol for tropospheric column) for the ozonesonde observations, and readncMLRcoefs reads the MLR coefficients from the model simulations.

compositeENSOsens.py creates maps of multi-year averages of model output. The plot_composites routine averages multiple years of simulated OH and O3 columns and creates Supplemental Figure S1. The plot_compos_difs routine compares averages of El Nino years to averages of La Nina years for different species and simulations to create Fig. 3.

vertMLRcomp.py creates barplots of the MLR terms for different partial columns as well as the tropospheric column. The vertcomp4plot function creates Fig. 7 by plotting the MLR terms for observed and modeled ozone. The vertcompO3vsOH function compares the O3 and OH MLR terms for the specified month and metric.

monMLRcontrib.py plots the contributions of dynamics, emissions, and lightning to the MLR terms for multiple species for a single month to creates Fig. 4 and Supplemental Fig. S5. The function mospeccontribs creates the plots for the specified month. Keywords specify up to two metrics (such and ENSO and the IOD) to plot (metric, metric2); the column type (such as tcol) to plot the metrics for; the stations to include (stnlist); the species to plot (speclist); and whether to save the figure (saveplts). 

corrprofiles.py reads multi-year profiles of multiple species from model output at station locations for the specified month, de-trends the timeseries, correlates the species variability with the MEI and DMI at different levels and plots the results for the specified simulations, stations, and species. The plotENSOrprof function creates Fig. 8.

plotLgtBBts.py plots the timeseries of tropical biomass burning and lightning emissions used in the base simulation to create Supplemental Fig. S2.

readClimInds.py reads indices such as the MEI or DMI for the specified years.

plotMap.py plots a variable on a map. plotMap.py code is adapted from the FireCaseStudy.ipynb notebook available from the NASA ARSET website: https://appliedsciences.nasa.gov/get-involved/training/english/arset-tools-analyzing-nasa-air-quality-model-output Part 3 Notebooks and Data.
