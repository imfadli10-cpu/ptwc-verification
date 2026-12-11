# Verification of PTWC tsunami threat forecasts

Code and data for the paper "Rarely missed, often over-warned? Verifying nine years
of Pacific Tsunami Warning Center threat forecasts against tide gauges".

All inputs are public and are downloaded by the scripts:

- PTWC Tsunami Threat Messages for the non-U.S. Pacific (WEPA40) and Caribbean
  (WECA41), April 2017 to December 2025, from the public archive at
  https://www.tsunami.gov
- NOAA NCEI Global Historical Tsunami Database, tsunami events and runups (Hazard
  Service API), https://doi.org/10.7289/V5PN93H7
- Natural Earth 1:10m admin-0 countries and marine polygons

## Requirements

R 4.3 or later with the packages data.table, jsonlite, sf, brglm2, lme4, ggplot2
and patchwork. The results in the paper were produced with R 4.3.3, data.table
1.14.10, sf 1.0.15, brglm2 0.9.2, lme4 1.1.35.1, ggplot2 3.4.4 and patchwork 1.2.0.

## How to run

Run every script from the project root folder, in this order:

| Script | Purpose | Main outputs |
|---|---|---|
| `R/01_get_bulletins.R` | download and parse all PTWC threat messages | `data/processed/messages.csv`, `forecasts.csv`, `observations.csv` |
| `R/02_ncei_runups.R` | match events to NCEI and download runup records; assign regions | `data/processed/ncei_events_matched.csv`, `ncei_runups.csv` |
| `R/03_build_dataset.R` | build the event x region verification table | `data/processed/verification.csv` |
| `R/04_rq1_categorical.R` | RQ1: contingency tables and verification scores | `output/tables/rq1_*.csv` |
| `R/05_rq2_false_alarms.R` | RQ2: correlates of false alarms, gauge sampling | `output/tables/rq2_*.csv` |
| `R/06_rq3_sampling_correction.R` | RQ3: false alarm ratio corrected for gauge sampling | `output/tables/rq3_*.csv` |
| `R/07_rq4_sensitivity.R` | RQ4: sensitivity analyses | `output/tables/rq4_*.csv` |
| `R/08_fig_map.R` to `R/11_fig_rq4.R` | Figures 1 to 4 | `output/figures/` |
| `R/12_responses.R` | RQ5: documented public responses and expected unnecessary actions | `output/tables/resp_*.csv` |
| `R/13_fig_responses.R` | Figure 5 | `output/figures/fig5_responses.*` |

`R/functions_regions.R` assigns locations to PTWC forecast regions and ocean basins,
`R/functions_scores.R` holds the verification scores, `R/functions_correction.R` the
gauge-sampling correction and `R/functions_plot.R` the figure style. All bootstrap procedures use 10,000 resamples of events and fixed
seeds; every script gives identical outputs when run again.

## Data in this archive

`data/raw/bulletins/` contains the PTWC messages as downloaded, because the archive
search of tsunami.gov does not always return the same list of messages.
`data/raw/ncei/` contains the NCEI API responses. `data/processed/` contains the
processed tables, so scripts 04 to 11 can be run without downloading anything.
The Natural Earth files are downloaded by the scripts when needed.

`data/review/response_review.csv` is the documentary review of public responses: for
every event x region pair with a first forecast of 0.3 m or more, one row per
documented action (evacuation, coastal or marine restriction, warning, explicit
national decision not to alert, self-evacuation) with the acting authority, a short
description and the source URL. Pairs for which no record was found are coded
`not_found`, regions without a permanent civilian population `uninhabited`. Sources
were consulted in November and December 2026.

## License

Code: MIT License (see `LICENSE`). PTWC messages and NCEI data are works of the
U.S. Government; Natural Earth data are in the public domain.
