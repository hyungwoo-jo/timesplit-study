# Fine-Gray Cut Interval Simulation Study
**Generated:**  2025-08-09 00:43:25.967817
**Mode:**  test

## Simulation Setup
- **Mode:** test
- **Population size:** 5,000
- **Number of simulations:** 10
- **Sample size per simulation:** 200
- **Cut intervals tested:** default, 10, 5, 2, 1, 0.5

## Population Truth
```
age : 0.008588
sex : 0.505403
treatment : -0.764481
```

## Performance Summary

| Cut Interval | Variable | N Sims | Bias | RMSE | Coverage | SE Ratio |
|---------------|----------|--------|------|------|----------|----------|
| default | age | 10 | 2e-05 | 0.01047 | 0.8 | 0.618 |
| default | sex | 10 | -0.06704 | 0.19271 | 0.9 | 0.864 |
| default | treatment | 10 | -0.10748 | 0.28018 | 0.7 | 0.663 |
| 10 | age | 10 | -0.00167 | 0.00844 | 0.9 | 0.834 |
| 10 | sex | 10 | 0.05817 | 0.22359 | 0.8 | 0.77 |
| 10 | treatment | 10 | -0.06039 | 0.25046 | 0.9 | 0.749 |
| 5 | age | 10 | 0.00439 | 0.00842 | 1 | 0.984 |
| 5 | sex | 10 | 0.09139 | 0.16276 | 1 | 1.224 |
| 5 | treatment | 10 | -0.12215 | 0.28274 | 0.8 | 0.702 |
| 2 | age | 10 | 0.00054 | 0.00799 | 1 | 0.911 |
| 2 | sex | 10 | 0.03606 | 0.16811 | 0.9 | 1.011 |
| 2 | treatment | 10 | -0.08254 | 0.25529 | 0.8 | 0.74 |
| 1 | age | 10 | 0.00099 | 0.00601 | 1 | 1.127 |
| 1 | sex | 10 | -0.06795 | 0.1876 | 0.9 | 0.932 |
| 1 | treatment | 10 | 0.06521 | 0.18083 | 1 | 1.016 |
| 0.5 | age | 10 | 0.00246 | 0.01034 | 0.8 | 0.696 |
| 0.5 | sex | 10 | -0.04059 | 0.19529 | 1 | 0.856 |
| 0.5 | treatment | 10 | -0.026 | 0.17956 | 1 | 0.986 |

## Key Findings
- **Best RMSE:** Cut interval 1 with mean RMSE 0.124814
- **Best Coverage:** Cut interval 1 with coverage accuracy 0.05

## Visualizations
![RMSE by Cut Interval](rmse_by_cut.png)
![Coverage by Cut Interval](coverage_by_cut.png)
![SE Ratio by Cut Interval](se_ratio_by_cut.png)


## Cluster Analysis Results

### Cluster vs Standard Model Comparison

#### SE Ratio Differences (Cluster - Standard):
- default age: 0.0539
- default sex: 0.0784
- default treatment: 0.0609
- 10 age: 0.0425
- 10 sex: 0.0178
- 10 treatment: -0.0027
- 5 age: 0.1066
- 5 sex: 0.0158
- 5 treatment: 0.0032
- 2 age: -0.0019
- 2 sex: 0.0256
- 2 treatment: 0.0064
- 1 age: 0.0772
- 1 sex: 0.0276
- 1 treatment: 0.0073
- 0.5 age: 0.0236
- 0.5 sex: 0.0102
- 0.5 treatment: 0.0070
