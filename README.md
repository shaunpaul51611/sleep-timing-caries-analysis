# Sleep timing and untreated dental caries in young adults: analysis code

Code for "Association between weekday to weekend sleep timing differences and untreated dental caries in young adults" by Shaun Paul. Co-Author : Susan Paul

## Files

| File | Purpose |
|---|---|
| `nhanes_survey_analysis.R` | **Final analysis.** Source of all results in the paper. |
| `nhanes_analysis.py` | Independent check of the main, secondary, and sensitivity regressions. |
| `make_figures.py` | Draws Figures 1–4 from the output of the R script. |
| `historical_original_analysis.js` | First version, kept only as a record. Its dietary and work-schedule results differ from the final ones. Do not use it. |

## Data

The data are public and are not included here. Download these seven files from the CDC NHANES 2017–March 2020 pre-pandemic release and put them in one folder, keeping their names:

`P_DEMO.xpt`, `P_SLQ.xpt`, `P_OHXDEN.xpt`, `P_OHQ.xpt`, `P_SMQ.xpt`, `P_DR1TOT.xpt`, `P_OCQ.xpt`

Each is at `https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/<file name>`.

## How to run

```
Rscript nhanes_survey_analysis.R path/to/data
python nhanes_analysis.py path/to/data
python make_figures.py
```

Run all three from the same folder. The R script writes the `nhanes_R_*.csv` files that `make_figures.py` reads.

The analytic sample should be 2,445 people with 633 cases of untreated caries, and the per-hour prevalence ratio in Model 3 (`pr3`) should be 1.07 (95% CI 1.03–1.11).

## Software used

- R 4.5.3 with `survey` 4.5 and `foreign`
- Python 3.13.18 with NumPy 2.5.3, pandas 3.0.5, SciPy 1.18.1, and Matplotlib 3.11.2
