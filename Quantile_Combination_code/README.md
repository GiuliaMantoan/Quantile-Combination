# Quantile Combination (MATLAB)

This folder contains a minimal MATLAB package to estimate quantile regressions and **combine quantile forecasts** using **inverse quantile-score weights**.

## Quick start

1. Add the folder (and subfolders) to your MATLAB path:
```matlab
addpath(genpath(pwd))
```

2. Run the example:
```matlab
example
```

> The example uses `example_data.xlsx` as a toy dataset.

## Key function: `Q_comb.m`

```matlab
[w, y_comb, QS] = Q_comb(q_forecast, y_out, tau, 'Window','expanding');
```

- `q_forecast` must be an **F x Q x K** array (forecast origins x quantiles x models)
- `y_out` must be **F x 1**
- `tau` must be **Q x 1** quantile levels

### Outputs

- `w` is **Q x K x F** (weights per quantile and forecast origin)
- `y_comb` is **F x Q** (combined quantile forecasts)
- `QS` is **Q x K x F** (quantile scores)

##  If you use this software in your research, please cite the paper below.

authors:
  - family-names: Mantoan
    given-names: Giulia
    affiliation: "Bank of England"

references:

@book{aastveit2024quantile,
  title={Quantile Combination: An Application to US GDP Growth Forecasts},
  author={Aastveit, Knut Are and ter Ellen, Saskia and Mantoan, Giulia},
  year={2024},
  publisher={Norges Bank}
}
    
url: "https://www.norges-bank.no/contentassets/9dd930d0a88c4a91940451cc50de83e5/wp_2024-14.pdf?v=10072024121225"





