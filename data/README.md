# Environmental predictor layers

This directory contains the environmental raster layers used in the
final landscape-scale RSF, integrated step selection function (iSSF),
and movement simulation analyses.

## Data structure

| Directory | Description |
| --- | --- |
| `predictors/RSF/` | Four predictor layers used for landscape suitability mapping across Shikoku. |
| `predictors/iSSF/` | Ten predictor layers used for habitat selection during movement and model validation, including period-specific land-cover layers. |
| `predictors/Simulation/` | Seven predictor layers covering the movement simulation domain. |

All layers are provided in GeoTIFF format at a nominal spatial
resolution of 100 m. Focal radii and spatial extents differ among
analyses. File information and MD5 checksums are provided in
`predictors/manifest.csv`.

GPS tracking and camera-trap data are not publicly available due to
conservation concerns for this highly threatened bear population
and restrictions on data sharing.
