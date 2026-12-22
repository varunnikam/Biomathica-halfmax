# Halfmax

Curve fitting and basic statistics for the lab, in your browser. Paste your numbers from Excel and get the curve, the values with their 95% confidence intervals, a figure, and a sentence for your methods section.

IC50, EC50 and Km are all the point where a curve reaches half its maximum. That is where the name comes from.

![Dose-response curves for two compounds in Halfmax](docs/screenshot.png)

## What it does

| Tab | What you get |
|---|---|
| **Standard curve** | Straight line, line through zero, quadratic or 4PL, with optional weighting. Reads your samples off the curve, applies the dilution factor and warns when a sample is outside the standards. |
| **Enzyme kinetics** | Vmax and Km (Michaelis-Menten), Hill, or substrate inhibition, fitted directly to the curve. Adds kcat if you give the enzyme concentration. |
| **IC50 / EC50** | Four-parameter dose-response fit for up to 4 compounds. You can fix the top, bottom or slope, and find the dose for any reading. |
| **Compare groups** | Welch, Student, paired and one-sample t tests, Mann-Whitney, and one-way ANOVA with Tukey's test. |

It also tells you when a result should not be trusted, for example when a dose-response curve never levels off.

## Use it

Download the repository (**Code > Download ZIP**), unzip it and open `index.html`. There is nothing to install and it works offline.

Your data stays in the browser tab. The page makes no network requests with it and saves nothing, so reloading clears everything.

Both `1.5` and `1,5` are read as one and a half. Anything that is not a number is listed under the data box, never dropped silently.

## How the results were checked

`npm test` (Node 20 or newer, no packages needed) compares the calculations with:

- **SciPy and statsmodels**: t, F, normal and Tukey distributions, every test, and the linear, logistic and kinetics fits. `test/make_reference.py` regenerates these reference values.
- **R**: the Michaelis-Menten fit of the `Puromycin` data set, as printed by R's own `nls` example.
- **NIST Statistical Reference Datasets**: the certified values for the `Misra1a` and `Rat43` nonlinear regression problems.

## Good to know

- Confidence intervals for fitted values are the usual approximate (Wald) intervals. For IC50, EC50 and the 4PL midpoint they are calculated on the log scale, so they are not symmetric.
- IC50 is the *relative* IC50: halfway between the fitted top and bottom. Use "Dose giving reading" for the absolute one.
- Every reading counts as one data point in a fit. In group comparisons, average repeated readings of the same sample first, because they are not independent.
- For a weighted fit, R² is the weighted R². For a line through zero, R² is still measured against the mean of the readings.
- The detection and quantification limits use 3.3 and 10 times the residual standard deviation divided by the slope.
- Halfmax is for research and teaching. It has not been validated for clinical or regulated use.

## Contributing

Bug reports and pull requests are welcome. If you change a calculation, please add a test that compares it with an independent source. The code is plain JavaScript with no build step:

- `js/stats.js`: statistics and curve fitting
- `js/parse.js`: reading pasted data
- `js/plot.js`: figures
- `js/app.js`: the page

## License

[Apache License 2.0](LICENSE). The bundled fonts, DM Sans and Fraunces, are under the SIL Open Font License 1.1 (see `fonts/`).
