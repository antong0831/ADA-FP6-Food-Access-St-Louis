# Advanced Data Analysis final project
# Fit tract-level linear models from the public USDA 2019 FARA release.

data_dir <- "data"
results_dir <- "results"
if (!dir.exists(data_dir)) {
  stop("Run this script from the repository root, where the data folder is located.")
}
dir.create(results_dir, showWarnings = FALSE)

atlas_file <- file.path(data_dir, "usda_fara_2019.zip")
atlas_url <- paste0(
  "https://ers.usda.gov/media/5627/",
  "2019-large-retailer-access-map-lram-formerly-known-as-the-food-access-",
  "research-atlas-fara-data.zip?v=13782"
)
if (!file.exists(atlas_file)) {
  download.file(atlas_url, atlas_file, mode = "wb")
}

# Read only needed fields and preserve the 11-digit tract identifiers as text.
atlas_member <- "Food Access Research Atlas.csv"
fields <- c(
  "CensusTract", "State", "County", "Urban", "Pop2010", "MedianFamilyIncome",
  "LA1and10", "lapop1", "lapop1share", "TractBlack", "TractSeniors"
)
atlas_header <- names(read.csv(unz(atlas_file, atlas_member), nrows = 0))
stopifnot(all(fields %in% atlas_header))
col_types <- rep("NULL", length(atlas_header))
col_types[atlas_header %in% fields] <- "numeric"
col_types[atlas_header %in% c("CensusTract", "State", "County")] <- "character"
atlas <- read.csv(
  unz(atlas_file, atlas_member), colClasses = col_types, na.strings = c("", "NA", "NULL")
)
stopifnot(!anyNA(atlas$CensusTract), !anyDuplicated(atlas$CensusTract))

# St. Louis City is a county-equivalent (29510). Restrict to urban,
# populated tracts to use the one-mile distance threshold consistently.
city <- atlas[substr(atlas$CensusTract, 1, 5) == "29510", ]
stopifnot(all(city$State == "Missouri"), all(city$County == "St. Louis city"))
urban <- city[!is.na(city$Urban) & city$Urban == 1, ]
populated <- urban[!is.na(urban$Pop2010) & urban$Pop2010 > 0, ]

# The reported share is on the 0-100 scale. Compare with the share implied
# by the reported count, allowing rounding of the count and percentage.
both_reported <- with(populated, is.finite(lapop1) & is.finite(lapop1share))
scale_error <- with(
  populated[both_reported, ],
  abs(lapop1share - 100 * lapop1 / Pop2010)
)
stopifnot(length(scale_error) > 0, max(scale_error) < 0.1)

# Keep documented zeros. Treat other blank or invalid values as missing.
populated$low_access_pct <- with(
  populated, ifelse(lapop1share >= 0 & lapop1share <= 100, lapop1share, NA_real_)
)
populated$income_10k <- with(
  populated, ifelse(MedianFamilyIncome >= 0, MedianFamilyIncome / 10000, NA_real_)
)
populated$black_pct <- with(
  populated, ifelse(TractBlack >= 0 & TractBlack <= Pop2010, 100 * TractBlack / Pop2010, NA_real_)
)
populated$age65_pct <- with(
  populated, ifelse(TractSeniors >= 0 & TractSeniors <= Pop2010, 100 * TractSeniors / Pop2010, NA_real_)
)
reported_outcome <- populated[!is.na(populated$low_access_pct), ]
reported_income <- reported_outcome[!is.na(reported_outcome$income_10k), ]
adjustments <- c("black_pct", "age65_pct")
primary <- reported_income[complete.cases(reported_income[adjustments]), ]

flow <- data.frame(
  step = c("USDA source records", "St. Louis City tracts", "Urban city tracts",
           "Positive Census 2010 population", "Valid one-mile outcome",
           "Valid median family income", "Complete demographics and final analysis"),
  remaining = c(nrow(atlas), nrow(city), nrow(urban), nrow(populated),
                nrow(reported_outcome), nrow(reported_income), nrow(primary))
)
flow$excluded_at_step <- c(NA_integer_, -diff(flow$remaining))
write.csv(flow, file.path(results_dir, "analytic_flow.csv"), row.names = FALSE, na = "")

# Summarize the final sample as tracts. Quantiles describe the distribution
# across tracts with each tract contributing equally.
summary_metrics <- list(
  "2010 tract population" = primary$Pop2010,
  "Tract median family income (US dollars)" = primary$MedianFamilyIncome,
  "Black residents (% of tract)" = primary$black_pct,
  "Residents age 65 or older (% of tract)" = primary$age65_pct,
  "Residents more than one mile from a large retailer (% of tract)" = primary$low_access_pct
)
quantiles <- t(vapply(summary_metrics, function(x) {
  unname(quantile(x, probs = c(0.25, 0.50, 0.75)))
}, numeric(3)))
table1 <- data.frame(
  characteristic = names(summary_metrics), n = nrow(primary),
  median = quantiles[, 2], q1 = quantiles[, 1], q3 = quantiles[, 3],
  row.names = NULL
)
write.csv(table1, file.path(results_dir, "table1.csv"), row.names = FALSE)

# Prespecified linear models. Keep the same tracts in both models so changes
# in the income coefficient reflect adjustment on a fixed sample.
fit_models <- function(data) {
  list(
    Unadjusted = lm(low_access_pct ~ income_10k, data = data),
    Adjusted = lm(low_access_pct ~ income_10k + black_pct + age65_pct, data = data)
  )
}
main_models <- fit_models(primary)
stopifnot(all(vapply(main_models, nobs, integer(1)) == nrow(primary)))

# Sensitivity analysis only. For populated urban tracts with both count and
# share blank and no USDA one-mile low-access flag, evaluate a scenario where
# the blank share represents zero. A flag of 0 alone does not establish zero.
paired_blank <- with(
  populated, is.na(lapop1share) & is.na(lapop1) & !is.na(LA1and10) & LA1and10 == 0
)
scenario <- populated
scenario$low_access_pct[paired_blank] <- 0
scenario <- scenario[complete.cases(scenario[c("low_access_pct", "income_10k", adjustments)]), ]
scenario_models <- fit_models(scenario)

summarize_income <- function(models, sample_label) {
  do.call(rbind, lapply(names(models), function(model_name) {
    fit <- models[[model_name]]
    income <- coef(summary(fit))["income_10k", ]
    limits <- confint(fit, "income_10k", level = 0.95)
    data.frame(
      sample = sample_label, model = model_name, n = nobs(fit),
      beta_pp_per_10000 = unname(income["Estimate"]),
      ci_low = unname(limits[1, 1]), ci_high = unname(limits[1, 2]),
      p_value = unname(income["Pr(>|t|)"]),
      adjustment = if (model_name == "Adjusted") "% Black and % age 65 or older" else "None"
    )
  }))
}
regression <- rbind(
  summarize_income(main_models, "Primary complete cases"),
  summarize_income(scenario_models, "Paired blanks assumed zero")
)
write.csv(regression, file.path(results_dir, "income_models.csv"), row.names = FALSE)

# Diagnostic quantities supplement the standard residual and Q-Q plots.
fit <- main_models$Adjusted
predictors <- c("income_10k", adjustments)
vif <- vapply(predictors, function(variable) {
  others <- setdiff(predictors, variable)
  auxiliary <- lm(reformulate(others, response = variable), data = primary)
  1 / (1 - summary(auxiliary)$r.squared)
}, numeric(1))
cook <- cooks.distance(fit)
largest <- which.max(cook)
range_without_one <- range(vapply(seq_len(nrow(primary)), function(i) {
  unname(coef(fit_models(primary[-i, ])$Adjusted)["income_10k"])
}, numeric(1)))
diagnostics <- data.frame(
  diagnostic = c(
    "Primary sample recorded 0 percent", "Primary sample recorded 100 percent",
    "Outcome blanks after geography and population filters",
    "Paired blanks assigned zero in sensitivity scenario",
    "Maximum disagreement with count-based percentage",
    "Minimum adjusted fitted percentage", "Maximum adjusted fitted percentage",
    "Adjusted fitted percentages outside 0 to 100",
    "Adjusted residual Shapiro-Wilk p value",
    "Cook's distance screening cutoff", "Tracts above Cook's distance cutoff",
    "Largest Cook's distance", "Income VIF", "Percent Black VIF", "Age 65+ VIF",
    "Leave-one-out minimum adjusted income coefficient",
    "Leave-one-out maximum adjusted income coefficient"
  ),
  value = c(
    sum(primary$low_access_pct == 0), sum(primary$low_access_pct == 100),
    sum(is.na(populated$lapop1share)), sum(paired_blank), max(scale_error),
    min(fitted(fit)), max(fitted(fit)), sum(fitted(fit) < 0 | fitted(fit) > 100),
    shapiro.test(residuals(fit))$p.value, 4 / nrow(primary), sum(cook > 4 / nrow(primary)),
    cook[largest], vif, range_without_one
  ),
  row.names = NULL
)
write.csv(diagnostics, file.path(results_dir, "diagnostics.csv"), row.names = FALSE)
tract_diagnostics <- data.frame(
  geoid = primary$CensusTract, observed = primary$low_access_pct,
  fitted = unname(fitted(fit)), residual = unname(residuals(fit)), cooks_distance = unname(cook)
)
write.csv(tract_diagnostics, file.path(results_dir, "tract_diagnostics.csv"), row.names = FALSE)

# Keep a city-level audit file with the supplied values and both inclusion flags.
populated$primary_analysis <- populated$CensusTract %in% primary$CensusTract
populated$zero_scenario <- populated$CensusTract %in% scenario$CensusTract
populated$paired_blank_candidate <- paired_blank
write.csv(populated, file.path(results_dir, "urban_tract_audit.csv"), row.names = FALSE, na = "")

# Generate vector figures that can be examined at any zoom level.
open_figure <- function(name, width, height) {
  path <- file.path(results_dir, name)
  if (capabilities("cairo")) {
    cairo_pdf(path, width = width, height = height, family = "sans")
  } else {
    pdf(path, width = width, height = height, family = "Helvetica")
  }
}
open_figure("income_and_food_access.pdf", width = 7.6, height = 5.3)
par(mar = c(5.5, 5.5, 3, 1))
plot(primary$MedianFamilyIncome, primary$low_access_pct,
     xlab = "Tract median family income (US dollars)", ylab = "",
     xlim = c(0, max(primary$MedianFamilyIncome) * 1.06), ylim = c(0, 100),
     xaxt = "n", las = 1, pch = 19, col = "#225B76",
     main = "Income and distance to a large food retailer")
mtext("Residents more than one mile away (%)", side = 2, line = 3.7)
ticks <- pretty(c(0, max(primary$MedianFamilyIncome)))
axis(1, at = ticks, labels = format(ticks, big.mark = ",", scientific = FALSE, trim = TRUE))
plot_income <- range(primary$MedianFamilyIncome)
lines(plot_income, predict(main_models$Unadjusted,
                           newdata = data.frame(income_10k = plot_income / 10000)),
      col = "#863C1D", lwd = 2)
legend("topright", legend = c("One census tract", "Unadjusted fit"),
       col = c("#225B76", "#863C1D"), pch = c(19, NA), lty = c(NA, 1),
       lwd = c(NA, 2), bty = "n")
invisible(dev.off())

open_figure("adjusted_model_diagnostics.pdf", width = 8.5, height = 7)
par(mfrow = c(2, 2), oma = c(0, 0, 2, 0))
plot(fit, which = c(1, 2, 3, 5), sub.caption = "", id.n = 0)
mtext("Adjusted complete-case model", side = 3, outer = TRUE, line = 0.3, font = 2)
invisible(dev.off())

# Map residuals on 2010 TIGER/Line tracts. Gray tracts have no model residual.
geometry <- read.csv(file.path(data_dir, "stl_tract_geometry_2010.csv"),
                     colClasses = c("character", "integer", "integer", "numeric", "numeric"))
stopifnot(setequal(unique(geometry$geoid), city$CensusTract))
by_tract <- split(geometry, geometry$geoid)
residual_by_tract <- setNames(tract_diagnostics$residual, tract_diagnostics$geoid)
color_breaks <- c(-Inf, -20, -5, 5, 20, Inf)
residual_colors <- c("#1B527C", "#78B4D0", "#F7F5E9", "#E69766", "#A03424")
levels <- as.integer(cut(residual_by_tract, color_breaks, include.lowest = TRUE))
colors <- setNames(residual_colors[levels], names(residual_by_tract))
open_figure("residual_map.pdf", width = 6.2, height = 6.6)
par(mar = c(1, 1, 3, 1))
plot(range(geometry$longitude), range(geometry$latitude), type = "n",
     axes = FALSE, xlab = "", ylab = "", asp = 1 / cos(mean(geometry$latitude) * pi / 180),
     main = "Adjusted residuals by census tract")
for (tract in names(by_tract)) {
  fill <- if (tract %in% names(colors)) colors[[tract]] else "#DBDDDF"
  rings <- split(by_tract[[tract]], interaction(by_tract[[tract]]$polygon, by_tract[[tract]]$ring))
  lon <- unlist(lapply(rings, function(ring) c(ring$longitude, NA_real_)), use.names = FALSE)
  lat <- unlist(lapply(rings, function(ring) c(ring$latitude, NA_real_)), use.names = FALSE)
  polypath(head(lon, -1), head(lat, -1), col = fill, border = "gray55", lwd = 0.5, rule = "evenodd")
}
legend("bottomright", title = "Observed minus fitted (pp)",
       legend = c("At most -20", "-20 to -5", "-5 to 5", "5 to 20", "> 20", "No residual"),
       fill = c(residual_colors, "#DBDDDF"), bty = "n", cex = 0.85)
invisible(dev.off())

writeLines(capture.output(sessionInfo()), file.path(results_dir, "session_info.txt"))
print(flow, row.names = FALSE)
print(regression, row.names = FALSE, digits = 4)
