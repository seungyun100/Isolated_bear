# Isolated Asian black bears on Shikoku

Analysis code for *Identifying conservation challenges of a small, isolated Asian black bear population through space use and movement patterns*.

Run the R scripts in numerical order within `code/RSF` and `code/iSSF`, then run `code/Simulation/01_run_connectivity.R` from the repository root.

Set the environment variable `LOIO_RNG` to the RNG kind used in the validated analysis before running the LOIO script.

Packages: terra, sf, amt, survival, dplyr, tibble, ggplot2, cowplot.

Final environmental predictors are organized under `data/predictors`. The RSF analysis also requires the original land-cover raster (`data/landcover.tif`) and candidate-scale rasters (`data/candidate_predictors`) for the scale selection and Figure 5. The iSSF starts from prepared step-choice sets.

GPS and camera-trap data and spatial products derived from their locations are restricted for conservation reasons. Authorized users should supply the confirmed occurrence polygon (`data/restricted/confirmed_occurrence.gpkg`), retained GPS fixes (`retained_gps.rds`), prepared candidate sets (`df_sens_full_100m.RDS`), and scaling parameters (`scaling_parameters_reference_10m.RDS`) under `data/restricted`. Do not commit these inputs or generated results.
