# Replication files

Models, data and code to reproduce the results of the four scenarios (Figures 4 to 7) in:

> Valdecantos, Sebastian. "On the use of 'forward-looking' expectations in empirical stock-flow consistent models."

The paper compares two versions of a quarterly empirical stock-flow consistent (SFC) model of Denmark. In the first one, behavior depends only on realized variables. In the second one, three survey indicators of expectations (business sentiment, consumer confidence and expected consumer prices) enter the behavioral equations and are themselves endogenous.

## Files

| File | Contents |
|---|---|
| `Model_without_expectations.R` | The model without expectations (14 behavioral equations) |
| `Model_with_expectations.R` | The model with expectations (18 behavioral equations) |
| `Data_DK_SFC.csv` | The data of the two models: quarterly series, 1999Q1–2026Q2. The column `VIX` is empty and has to be filled in first (see below) |
| `Scenarios_and_figures.R` | Runs the four scenarios with both models and draws Figures 4 to 7 |
| `Online_appendices.pdf` | The online appendices of the paper: data (A), estimations (B), complete system of equations (C), validation (D) and list of variables and parameters (E) |

## Add the VIX index

The models use the VIX index of the Chicago Board Options Exchange (CBOE), which is copyrighted and cannot be redistributed here. Before running the scripts, its 110 quarterly values (1999Q1–2026Q2) have to be added to the column `VIX` of `Data_DK_SFC.csv`. They are available from FRED: series [VIXCLS](https://fred.stlouisfed.org/series/VIXCLS), quarterly frequency, average of the daily values. There are two ways to do it.

**In R.** Set the working directory to the folder with the files and run these lines once:

```r
data <- read.csv("Data_DK_SFC.csv")
vix  <- read.csv("https://fred.stlouisfed.org/graph/fredgraph.csv?id=VIXCLS&cosd=1999-01-01&coed=2026-06-30&fq=Quarterly&fam=avg")
data$VIX <- vix$VIXCLS
write.csv(data, "Data_DK_SFC.csv", row.names = FALSE, na = "")
```

**In Excel.**

1. Download the quarterly series with [this link](https://fred.stlouisfed.org/graph/fredgraph.csv?id=VIXCLS&cosd=1999-01-01&coed=2026-06-30&fq=Quarterly&fam=avg). From the page of the series, the same file is obtained with *Edit Graph*, frequency *Quarterly*, aggregation method *Average*, dates from 1999-01-01 to 2026-06-30, and then *Download > CSV*.
2. Open `Data_DK_SFC.csv` and paste the 110 values into the column `VIX`, the second one, next to the quarters (`time`). The first value is that of 1999Q1 and the last one that of 2026Q2.
3. Save the file with the same name, as csv.

In countries with decimal commas, Excel may show each row of these files in a single cell. In that case, use the R lines.

## How to run

1. Install [R](https://www.r-project.org) and the `bimets` package: `install.packages("bimets")`. The code was run with R 4.5.1 and bimets 4.1.2.
2. Download the two model files, the data file and `Scenarios_and_figures.R` into the same folder, and add the VIX index to the data file as explained above.
3. Open `Scenarios_and_figures.R` and set the working directory to that folder. In RStudio: *Session > Set Working Directory > To Source File Location*.
4. Run the script. It takes less than a minute and saves `Figure4.pdf`, `Figure5.pdf`, `Figure6.pdf` and `Figure7.pdf` in the folder.

Each model file can also be run on its own. It simulates the model over 2001Q1–2026Q2, checks its accounting consistency and plots real GDP against the data.

## Scenarios

| Scenario | Shock | Figure |
|---|---|---|
| 1 | Real government consumption: +1% of real GDP, permanent | 4 |
| 2 | Global financial volatility: VIX +10 points for four quarters | 5 |
| 3 | Oil price: +30% for four quarters | 6 |
| 4 | Discount rate and government bond rate: +1 percentage point, permanent | 7 |

The shocks start in 2012Q1 and are simulated for 24 quarters. The baseline of both models is the data: the residual of every equation is added to it as an add factor, so that both models reproduce the observed values. To try a different shock, change the shocked series in Step 3 of `Scenarios_and_figures.R`.

## The models

The coefficients of the behavioral equations are written as numbers in the model files. They were estimated on the sample 2000Q1–2023Q2. The estimations are not part of these files: they are reported in Online Appendix B (`Online_appendices.pdf`). The complete system of equations is explained in Online Appendix C.

## Data

- **Danish economy:** Statistics Denmark, [StatBank](https://www.statbank.dk), tables NKH1, NKHO2, NKSO2, NKSFK, NASK, MPK3, MPK18, EJENEU1, EJ5, ETILLID and FORV1.
- **US output, productivity and interest rate, and oil price:** [FRED](https://fred.stlouisfed.org), Federal Reserve Bank of St. Louis.
- **VIX index (not included in the file):** Chicago Board Options Exchange, CBOE Volatility Index: VIX [VIXCLS], retrieved from FRED, Federal Reserve Bank of St. Louis, https://fred.stlouisfed.org/series/VIXCLS.

The file contains the other series used in the models, some of them transformed by the author. The transformations are described in Online Appendix A, and Online Appendix E lists the variables with their names in the code.
