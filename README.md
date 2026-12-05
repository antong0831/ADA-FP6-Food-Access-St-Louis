# ADA final project

## Project description

This Advanced Data Analysis project asks whether tract median family income is associated with the percentage of residents estimated to live more than one mile from the nearest supermarket, supercenter, or large grocery store in urban St. Louis City, Missouri census tracts. The unit of analysis is the 2010 census tract. The study is a cross-sectional ecological analysis.

## Files included

| File | Purpose |
|---|---|
| `analysis.R` | Annotated R code for data cleaning, model fitting, diagnostics, tables, and figures |
| `analysis_report.Rmd` | R Markdown report that reruns the same script and displays its outputs |
| `data/usda_fara_2019.zip` | Unmodified USDA source download containing the national tract data, variable lookup, and release notes |
| `data/stl_tract_geometry_2010.csv` | St. Louis City tract boundary coordinates used solely for a residual diagnostic map |
| `results/` | Sample flow, descriptive table, regression results, diagnostic data and figures, city-tract audit, and R session information |

## Dataset and variables

The USDA Economic Research Service’s [2019 Large Retailer Access Map data](https://www.ers.usda.gov/data-products/food-access-research-atlas/download-the-data) were released in April 2021 as the Food Access Research Atlas and retrieved on November 23, 2026. The ZIP file is the machine-readable 2019 release. Its SHA-256 digest is `6a56bb6ab1f35874b850257f0d3f3657e335af1d2d12bf6a64b4868e5e54465d`. The original archive contains national, public tract-level data. [Data catalog and licensing](https://catalog.data.gov/dataset/food-access-research-atlas)

The 2019 release uses retailer locations from 2019, tract geography and population characteristics from the 2010 Census, and family income from the 2014–2018 American Community Survey. ERS estimates distance using a grid and aggregates the results to census tracts. [USDA methods](https://www.ers.usda.gov/data-products/food-access-research-atlas/documentation/large-retailer-access-map-data-sources-and-technical-methods)

| Source fields | Use |
|---|---|
| `CensusTract`, `State`, `County`, `Urban`, `Pop2010` | Identify city tracts by 29510 prefix, cross-check place labels, and select urban tracts with positive population |
| `MedianFamilyIncome` | Tract median family income in dollars, divided by 10,000 in the models |
| `lapop1share`, `lapop1` | Outcome on a 0–100 percentage scale and paired count for verification |
| `TractBlack`, `TractSeniors` | Counts divided by `Pop2010` and multiplied by 100 to obtain the adjustment percentages |
| `LA1and10` | USDA urban one-mile/rural ten-mile low-access classification flag, used to define the sensitivity scenario |

The geography file is derived from the U.S. Census Bureau’s 2010 TIGER/Line St. Louis City shapefile (`tl_2010_29510_tract10.zip`). The geometry was transformed to WGS 84, then exported as ordered polygon-ring vertices by `GEOID10` with coordinates rounded to seven decimal places. The file is already included, so the analysis needs no GIS package. [Census source shapefile](https://www2.census.gov/geo/tiger/TIGER2010/TRACT/2010/tl_2010_29510_tract10.zip)

## What the code does

1. Reads the national input and identifies 106 St. Louis City tracts. It retains 105 inhabited urban tracts and then selects complete cases with a reported one-mile access estimate, income, and both demographic measures (30 tracts).
2. Summarizes the analysis sample and checks the outcome scale against the reported counts. Reported zeros are retained. The source spreadsheet’s blank, `NA`, and `NULL` markers are treated as missing for the primary analysis.
3. Fits unadjusted and adjusted ordinary least squares models on the same complete-case sample. The adjusted model controls for tract percentages of Black residents and residents aged 65 or older. Each tract has equal weight. The income coefficient is a percentage-point difference per $10,000, with conventional model-based 95% confidence intervals.
4. Runs a separate sensitivity scenario in which an explicitly paired blank count and share with a zero urban low-access flag is assigned a zero share. The flag only rules out the USDA threshold classification and cannot verify a true zero. The scenario includes 103 tracts with complete predictors.
5. Generates model diagnostics, an observed-data scatterplot and a residual map. The map is a visual spatial check. Review the diagnostics and missingness alongside the estimates.

## How to run the code

Open this folder as the working directory in RStudio and run `source("analysis.R")`, or use the terminal from this folder.

```sh
Rscript analysis.R
```

The script was run with R 4.5.0 and relies on base and standard R packages. It writes files to `results/` and records `sessionInfo()`. If the original data ZIP is absent, the script attempts to download that archive from USDA. The map uses the tract geometry CSV supplied in `data/`.

To produce the HTML report, open `analysis_report.Rmd` in RStudio and select **Knit**, or run `rmarkdown::render("analysis_report.Rmd")` from the repository folder. This optional step requires the `rmarkdown` package and Pandoc. Each render reruns the same analysis.

## Author

Anton Gao · Advanced Data Analysis (PHCC 6009) · November 2026
