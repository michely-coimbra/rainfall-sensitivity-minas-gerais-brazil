# How Sensitive Is Vegetation to Rainfall in Minas Gerais, Brazil?

**When my home state gets more rain than usual, does it get greener, and where is that effect strongest?**

I used 13 years of satellite and climate data (2012–2024) in Google Earth Engine to measure, pixel by pixel, how strongly vegetation greenness tracks year-to-year changes in rainfall across Minas Gerais.

*Course project, GIS 512: Introduction to Environmental Remote Sensing, NC State University · Michely Coimbra*

![Vegetation sensitivity to rainfall](sensitivity_map.png)

*Slope of EVI anomaly vs. rainfall anomaly. Green = greener in wet years; white = little response; orange = greener in dry years.*

## Why Minas Gerais

Minas Gerais spans several biomes: Atlantic Forest in the east and south, Cerrado (savanna) across the center and west, and drier, Caatinga-like vegetation in the north. Where plants are limited by water, a wet year should make them noticeably greener. Where water is rarely limiting, extra rain should matter less.

## Key findings

- **The dry north responds most strongly to rainfall.** Sensitivity is highest in the north and northeast (Norte de Minas and the Jequitinhonha Valley), where Cerrado grades into Caatinga-like vegetation. This matches the hypothesis that water-limited vegetation greens up most in wet years.
- **That's also where the relationship is statistically reliable.** Most pixels with a significant relationship (p < 0.05) cluster in the north-central and northern part of the state.

![Pixels with a significant relationship](significance_map.png)

*Black = pixels where greenness and rainfall are significantly correlated (p < 0.05).*

- **Farming regions show a weaker, sometimes negative response.** Negative slopes appear in the Triângulo Mineiro (west) and parts of the south, both heavily farmed. Few of these pixels are significant, so this pattern is weak. Crop calendars, harvests, or irrigation may override the rainfall signal there, but this analysis doesn't test that.
- **A state-wide average hides the pattern.** Averaged over the whole state, greenness rises only 0.0022 EVI per 100 mm of extra rain (R² = 0.13, p ≈ 0.23, 13 years), which isn't significant. Regions that respond in opposite ways cancel out, which is why mapping the relationship pixel by pixel matters.

![State-wide scatterplot](scatterplot.png)

## Data

| Data | Source | Earth Engine ID |
|---|---|---|
| Vegetation greenness (EVI), 16-day, 500 m | NASA VIIRS | `NASA/VIIRS/002/VNP13A1` |
| Monthly precipitation, ~11 km | ERA5-Land (ECMWF) | `ECMWF/ERA5_LAND/MONTHLY_AGGR` |
| State boundary | FAO GAUL level 1 | `FAO/GAUL/2015/level1` |

## Methods

1. **Quality mask:** kept only VIIRS pixels rated good or marginal (`pixel_reliability` < 2).
2. **Annual greenness:** median EVI for each year, 2012–2024.
3. **Annual rainfall:** summed the 12 monthly ERA5-Land totals for each year.
4. **Anomalies:** subtracted each pixel's 2012–2024 average from every year, for both EVI and rainfall.
5. **Per-pixel regression:** for every pixel, fit a line of EVI anomaly against rainfall anomaly across the 13 years. The slope is the vegetation's sensitivity to rainfall. Pearson's correlation gives the p-value.
6. **State-wide check:** averaged both anomalies over the state for each year and fit the same regression.

## Limitations

- 13 years is a short record, so many pixels can't reach statistical significance.
- ERA5-Land rainfall (~11 km) is much coarser than VIIRS greenness (500 m).
- Calendar-year totals don't line up with the wet season (roughly October–March). A water-year analysis would be a good next step.
- Land use isn't accounted for, so agricultural signals are mixed with natural vegetation.

## Run it yourself

Open [`rainfall_sensitivity_minas_gerais.js`](rainfall_sensitivity_minas_gerais.js) in the [Earth Engine Code Editor](https://code.earthengine.google.com/) and click Run. The sensitivity map appears a few seconds after the other layers.

## Tools

Google Earth Engine (JavaScript API) · VIIRS · ERA5-Land
