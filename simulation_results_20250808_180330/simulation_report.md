# Fine-Gray Cut Interval Simulation Study
**Generated:**  2025-08-08 18:03:30.616531
**Mode:**  production

## Simulation Setup
- **Mode:** production
- **Population size:** 1e+05
- **Number of simulations:** 500
- **Sample size per simulation:** 500
- **Cut intervals tested:** default, 10, 5, 2, 1, 0.5

## Population Truth
```
age : 0.01161
sex : 0.499457
treatment : -0.692998
```

## Performance Summary

| Cut Interval | Variable | N Sims | Bias | RMSE | Coverage | SE Ratio |
|---------------|----------|--------|------|------|----------|----------|
| default | age | 400 | 0.00025 | 0.0044 | 0.958 | 0.978 |
| default | sex | 400 | -0.0022 | 0.11329 | 0.932 | 0.908 |
| default | treatment | 400 | -0.00568 | 0.11645 | 0.94 | 0.929 |
| 10 | age | 400 | -0.00014 | 0.00466 | 0.94 | 0.977 |
| 10 | sex | 400 | -0.00114 | 0.11523 | 0.94 | 0.952 |
| 10 | treatment | 400 | -0.00762 | 0.11961 | 0.955 | 0.975 |
| 5 | age | 400 | 0.00047 | 0.00473 | 0.935 | 0.965 |
| 5 | sex | 400 | 0.00137 | 0.10818 | 0.948 | 1.013 |
| 5 | treatment | 400 | 0.00113 | 0.11289 | 0.963 | 1.029 |
| 2 | age | 400 | -5e-05 | 0.00467 | 0.953 | 0.982 |
| 2 | sex | 400 | 0.0041 | 0.11355 | 0.943 | 0.968 |
| 2 | treatment | 400 | -0.00464 | 0.11272 | 0.965 | 1.031 |
| 1 | age | 400 | 5e-04 | 0.00475 | 0.932 | 0.968 |
| 1 | sex | 400 | -0.00116 | 0.11105 | 0.945 | 0.991 |
| 1 | treatment | 400 | -0.00538 | 0.12237 | 0.948 | 0.952 |
| 0.5 | age | 400 | 0.00036 | 0.00459 | 0.953 | 1.002 |
| 0.5 | sex | 400 | 0.00148 | 0.11097 | 0.938 | 0.991 |
| 0.5 | treatment | 400 | -0.00432 | 0.12129 | 0.935 | 0.958 |

## Key Findings
- **Best RMSE:** Cut interval 5 with mean RMSE 0.075268
- **Best Coverage:** Cut interval 1 with coverage accuracy 0.0083

## Visualizations
![RMSE by Cut Interval](rmse_by_cut.png)
![Coverage by Cut Interval](coverage_by_cut.png)
![SE Ratio by Cut Interval](se_ratio_by_cut.png)
