# Simulation summary

Power at α = 1e-05; type-I error at α = 0.001; λ = genomic inflation on the unlinked null chromosome. Values are mean ± Monte-Carlo SE over replicates.

## calibration

### null_bin_rel60_h2hi

binary, no causal effects, 60% in families, strong polygenic background  
`--trait-type binary --n-causal 1 --effect 0 --related-fraction 0.6 --h2-bg 0.5 --n-variants 300 --n-null-variants 4000`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.000 ±0.000 | 0.0017 ±0.0006 | 1.009 ±0.029 | – | – |
| ignore | std_la | 0.000 ±0.000 | 0.0015 ±0.0004 | 1.010 ±0.033 | – | – |
| ignore | tractor | 0.000 ±0.000 | 0.0013 ±0.0002 | 1.078 ±0.028 | 0.000 ±0.000 | 0.053 ±0.002 |
| ignore | acat | 0.000 ±0.000 | 0.0012 ±0.0004 | 1.036 ±0.023 | – | – |
| ignore | strat_std_fe | 0.000 ±0.000 | 0.0003 ±0.0002 | 1.048 ±0.037 | 0.167 ±0.167 | 0.063 ±0.003 |
| ignore | strat_std_re | 0.000 ±0.000 | 0.0002 ±0.0002 | 0.833 ±0.020 | – | – |
| ignore | strat_tractor | 0.000 ±0.000 | 0.0028 ±0.0005 | 1.249 ±0.058 | – | – |
| prune | std | 0.000 ±0.000 | 0.0013 ±0.0005 | 1.014 ±0.032 | – | – |
| prune | std_la | 0.000 ±0.000 | 0.0015 ±0.0006 | 1.026 ±0.047 | – | – |
| prune | tractor | 0.000 ±0.000 | 0.0017 ±0.0005 | 1.066 ±0.039 | 0.000 ±0.000 | 0.049 ±0.003 |
| prune | acat | 0.000 ±0.000 | 0.0015 ±0.0004 | 1.001 ±0.039 | – | – |
| prune | strat_std_fe | 0.000 ±0.000 | 0.0015 ±0.0002 | 1.076 ±0.030 | 0.000 ±0.000 | 0.060 ±0.003 |
| prune | strat_std_re | 0.000 ±0.000 | 0.0010 ±0.0000 | 0.845 ±0.026 | – | – |
| prune | strat_tractor | 0.000 ±0.000 | 0.0012 ±0.0003 | 1.241 ±0.047 | – | – |
| mixed | std | 0.000 ±0.000 | 0.0013 ±0.0006 | 0.985 ±0.030 | – | – |
| mixed | std_la | 0.000 ±0.000 | 0.0015 ±0.0004 | 0.985 ±0.037 | – | – |
| mixed | tractor | 0.000 ±0.000 | 0.0012 ±0.0003 | 1.020 ±0.020 | 0.000 ±0.000 | 0.049 ±0.002 |
| mixed | acat | 0.000 ±0.000 | 0.0008 ±0.0004 | 0.989 ±0.028 | – | – |
| mixed | strat_std_fe | 0.000 ±0.000 | 0.0003 ±0.0002 | 0.977 ±0.028 | 0.167 ±0.167 | 0.052 ±0.002 |
| mixed | strat_std_re | 0.000 ±0.000 | 0.0002 ±0.0002 | 0.805 ±0.018 | – | – |
| mixed | strat_tractor | 0.000 ±0.000 | 0.0010 ±0.0005 | 1.021 ±0.029 | – | – |

- **ignore**: no power (null or underpowered); strat_tractor inflated (λ=1.25); strat_tractor T1E@1e-3=0.0028
- **prune**: no power (null or underpowered); strat_tractor inflated (λ=1.24)
- **mixed**: no power (null or underpowered)

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | 0.289 ±0.131 | 0.314 ±0.119 | 1.00 ±0.00 | 0.000 ±0.000 |
| AMR | -0.063 ±0.076 | 0.156 ±0.042 | 1.00 ±0.00 | 0.000 ±0.000 |
| EUR | -0.022 ±0.035 | 0.075 ±0.013 | 1.00 ±0.00 | 0.000 ±0.000 |

### null_bin_confound

binary, no causal effects, strong ancestry confounding (gamma=2 on Q_AMR)  
`--trait-type binary --n-causal 1 --effect 0 --confounding 2.0 --related-fraction 0.3 --n-variants 300 --n-null-variants 4000`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.000 ±0.000 | 0.0015 ±0.0004 | 1.008 ±0.036 | – | – |
| ignore | std_la | 0.000 ±0.000 | 0.0012 ±0.0005 | 0.974 ±0.023 | – | – |
| ignore | tractor | 0.000 ±0.000 | 0.0010 ±0.0004 | 0.986 ±0.030 | 0.000 ±0.000 | 0.046 ±0.002 |
| ignore | acat | 0.000 ±0.000 | 0.0010 ±0.0004 | 0.941 ±0.029 | – | – |
| ignore | strat_std_fe | 0.000 ±0.000 | 0.0010 ±0.0004 | 1.067 ±0.037 | 0.167 ±0.167 | 0.054 ±0.002 |
| ignore | strat_std_re | 0.000 ±0.000 | 0.0010 ±0.0004 | 0.843 ±0.024 | – | – |
| ignore | strat_tractor | 0.000 ±0.000 | 0.0015 ±0.0008 | 1.164 ±0.038 | – | – |
| prune | std | 0.000 ±0.000 | 0.0010 ±0.0004 | 1.032 ±0.026 | – | – |
| prune | std_la | 0.000 ±0.000 | 0.0010 ±0.0004 | 1.019 ±0.032 | – | – |
| prune | tractor | 0.000 ±0.000 | 0.0018 ±0.0003 | 1.045 ±0.039 | 0.000 ±0.000 | 0.046 ±0.002 |
| prune | acat | 0.000 ±0.000 | 0.0018 ±0.0005 | 0.971 ±0.028 | – | – |
| prune | strat_std_fe | 0.000 ±0.000 | 0.0018 ±0.0004 | 1.065 ±0.023 | 0.167 ±0.167 | 0.055 ±0.002 |
| prune | strat_std_re | 0.000 ±0.000 | 0.0012 ±0.0003 | 0.865 ±0.021 | – | – |
| prune | strat_tractor | 0.000 ±0.000 | 0.0023 ±0.0006 | 1.239 ±0.023 | – | – |
| mixed | std | 0.000 ±0.000 | 0.0013 ±0.0005 | 0.990 ±0.036 | – | – |
| mixed | std_la | 0.000 ±0.000 | 0.0012 ±0.0005 | 0.962 ±0.025 | – | – |
| mixed | tractor | 0.000 ±0.000 | 0.0005 ±0.0003 | 0.960 ±0.036 | 0.000 ±0.000 | 0.042 ±0.002 |
| mixed | acat | 0.000 ±0.000 | 0.0010 ±0.0004 | 0.919 ±0.033 | – | – |
| mixed | strat_std_fe | 0.000 ±0.000 | 0.0008 ±0.0004 | 1.018 ±0.035 | 0.167 ±0.167 | 0.044 ±0.001 |
| mixed | strat_std_re | 0.000 ±0.000 | 0.0008 ±0.0004 | 0.821 ±0.024 | – | – |
| mixed | strat_tractor | 0.000 ±0.000 | 0.0007 ±0.0005 | 0.986 ±0.026 | – | – |

- **ignore**: no power (null or underpowered); strat_tractor inflated (λ=1.16)
- **prune**: no power (null or underpowered); strat_tractor inflated (λ=1.24); strat_tractor T1E@1e-3=0.0023
- **mixed**: no power (null or underpowered)

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | -0.018 ±0.099 | 0.185 ±0.054 | 1.00 ±0.00 | 0.000 ±0.000 |
| AMR | -0.021 ±0.069 | 0.112 ±0.048 | 1.00 ±0.00 | 0.000 ±0.000 |
| EUR | -0.035 ±0.068 | 0.115 ±0.047 | 0.83 ±0.17 | 0.000 ±0.000 |

### null_bin_confound_noadj

as above but NO ancestry adjustment (shows what the PCs buy)  
`--trait-type binary --n-causal 1 --effect 0 --confounding 2.0 --related-fraction 0.3 --n-variants 300 --n-null-variants 4000 --ancestry-adjust none`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.000 ±0.000 | 0.0175 ±0.0046 | 1.954 ±0.137 | – | – |
| ignore | std_la | 0.000 ±0.000 | 0.0012 ±0.0007 | 0.984 ±0.021 | – | – |
| ignore | tractor | 0.000 ±0.000 | 0.0008 ±0.0003 | 0.946 ±0.043 | 0.000 ±0.000 | 0.043 ±0.002 |
| ignore | acat | 0.000 ±0.000 | 0.0118 ±0.0037 | 1.512 ±0.104 | – | – |
| ignore | strat_std_fe | 0.000 ±0.000 | 0.0030 ±0.0009 | 1.255 ±0.101 | 0.000 ±0.000 | 0.054 ±0.003 |
| ignore | strat_std_re | 0.000 ±0.000 | 0.0020 ±0.0007 | 0.947 ±0.068 | – | – |
| ignore | strat_tractor | 0.000 ±0.000 | 0.0003 ±0.0003 | 1.004 ±0.015 | – | – |
| prune | std | 0.000 ±0.000 | 0.0143 ±0.0038 | 1.984 ±0.130 | – | – |
| prune | std_la | 0.000 ±0.000 | 0.0007 ±0.0003 | 1.017 ±0.034 | – | – |
| prune | tractor | 0.000 ±0.000 | 0.0012 ±0.0003 | 0.982 ±0.038 | 0.000 ±0.000 | 0.044 ±0.002 |
| prune | acat | 0.000 ±0.000 | 0.0118 ±0.0026 | 1.529 ±0.096 | – | – |
| prune | strat_std_fe | 0.000 ±0.000 | 0.0027 ±0.0007 | 1.303 ±0.132 | 0.000 ±0.000 | 0.054 ±0.005 |
| prune | strat_std_re | 0.000 ±0.000 | 0.0012 ±0.0003 | 0.984 ±0.064 | – | – |
| prune | strat_tractor | 0.000 ±0.000 | 0.0008 ±0.0003 | 1.044 ±0.022 | – | – |
| mixed | std | 0.000 ±0.000 | 0.0163 ±0.0046 | 1.938 ±0.139 | – | – |
| mixed | std_la | 0.000 ±0.000 | 0.0012 ±0.0007 | 0.977 ±0.021 | – | – |
| mixed | tractor | 0.000 ±0.000 | 0.0007 ±0.0003 | 0.930 ±0.047 | 0.000 ±0.000 | 0.042 ±0.003 |
| mixed | acat | 0.000 ±0.000 | 0.0115 ±0.0037 | 1.484 ±0.111 | – | – |
| mixed | strat_std_fe | 0.000 ±0.000 | 0.0028 ±0.0009 | 1.247 ±0.105 | 0.000 ±0.000 | 0.053 ±0.004 |
| mixed | strat_std_re | 0.000 ±0.000 | 0.0018 ±0.0006 | 0.949 ±0.067 | – | – |
| mixed | strat_tractor | 0.000 ±0.000 | 0.0003 ±0.0003 | 0.953 ±0.005 | – | – |

- **ignore**: no power (null or underpowered); std inflated (λ=1.95); std T1E@1e-3=0.0175; acat inflated (λ=1.51); acat T1E@1e-3=0.0118; strat_std_fe inflated (λ=1.26); strat_std_fe T1E@1e-3=0.0030
- **prune**: no power (null or underpowered); std inflated (λ=1.98); std T1E@1e-3=0.0143; acat inflated (λ=1.53); acat T1E@1e-3=0.0118; strat_std_fe inflated (λ=1.30); strat_std_fe T1E@1e-3=0.0027
- **mixed**: no power (null or underpowered); std inflated (λ=1.94); std T1E@1e-3=0.0163; acat inflated (λ=1.48); acat T1E@1e-3=0.0115; strat_std_fe inflated (λ=1.25); strat_std_fe T1E@1e-3=0.0028

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | -0.003 ±0.086 | 0.150 ±0.053 | 1.00 ±0.00 | 0.000 ±0.000 |
| AMR | -0.048 ±0.084 | 0.133 ±0.062 | 1.00 ±0.00 | 0.000 ±0.000 |
| EUR | -0.019 ±0.058 | 0.104 ±0.036 | 1.00 ±0.00 | 0.000 ±0.000 |

## heterogeneity

### het_homog

binary, homogeneous effect across LA backgrounds (1-df should win)  
`--trait-type binary --n-causal 10 --effect 0.6 --het-model homogeneous --related-fraction 0.3`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.250 ±0.067 | 0.0020 ±0.0007 | 1.055 ±0.016 | – | – |
| ignore | std_la | 0.267 ±0.056 | 0.0017 ±0.0009 | 1.059 ±0.018 | – | – |
| ignore | tractor | 0.217 ±0.060 | 0.0012 ±0.0003 | 1.120 ±0.029 | 0.033 ±0.021 | 0.052 ±0.003 |
| ignore | acat | 0.250 ±0.067 | 0.0017 ±0.0004 | 1.034 ±0.038 | – | – |
| ignore | strat_std_fe | 0.267 ±0.056 | 0.0015 ±0.0006 | 1.082 ±0.020 | 0.100 ±0.037 | 0.063 ±0.004 |
| ignore | strat_std_re | 0.217 ±0.048 | 0.0013 ±0.0005 | 0.829 ±0.022 | – | – |
| ignore | strat_tractor | 0.100 ±0.037 | 0.0012 ±0.0003 | 1.249 ±0.037 | – | – |
| prune | std | 0.250 ±0.067 | 0.0017 ±0.0008 | 0.986 ±0.020 | – | – |
| prune | std_la | 0.250 ±0.067 | 0.0017 ±0.0010 | 0.995 ±0.016 | – | – |
| prune | tractor | 0.167 ±0.056 | 0.0007 ±0.0004 | 1.048 ±0.028 | 0.067 ±0.021 | 0.048 ±0.003 |
| prune | acat | 0.250 ±0.067 | 0.0013 ±0.0007 | 0.977 ±0.025 | – | – |
| prune | strat_std_fe | 0.217 ±0.060 | 0.0015 ±0.0006 | 1.030 ±0.022 | 0.133 ±0.042 | 0.058 ±0.004 |
| prune | strat_std_re | 0.167 ±0.056 | 0.0012 ±0.0005 | 0.819 ±0.015 | – | – |
| prune | strat_tractor | 0.083 ±0.048 | 0.0003 ±0.0002 | 1.197 ±0.034 | – | – |
| mixed | std | 0.250 ±0.067 | 0.0015 ±0.0006 | 1.025 ±0.014 | – | – |
| mixed | std_la | 0.267 ±0.056 | 0.0015 ±0.0008 | 1.031 ±0.009 | – | – |
| mixed | tractor | 0.200 ±0.052 | 0.0010 ±0.0003 | 1.061 ±0.030 | 0.033 ±0.021 | 0.048 ±0.003 |
| mixed | acat | 0.250 ±0.067 | 0.0012 ±0.0005 | 0.985 ±0.043 | – | – |
| mixed | strat_std_fe | 0.267 ±0.056 | 0.0013 ±0.0006 | 1.004 ±0.027 | 0.100 ±0.037 | 0.051 ±0.004 |
| mixed | strat_std_re | 0.217 ±0.048 | 0.0012 ±0.0005 | 0.801 ±0.024 | – | – |
| mixed | strat_tractor | 0.050 ±0.022 | 0.0005 ±0.0002 | 1.019 ±0.036 | – | – |

- **ignore**: best power: std_la (0.27); tractor inflated (λ=1.12); strat_tractor inflated (λ=1.25)
- **prune**: best power: std (0.25); strat_tractor inflated (λ=1.20)
- **mixed**: best power: std_la (0.27)

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | 0.083 ±0.058 | 0.382 ±0.055 | 0.83 ±0.03 | 0.000 ±0.000 |
| AMR | 0.021 ±0.031 | 0.294 ±0.046 | 0.82 ±0.09 | 0.000 ±0.000 |
| EUR | 0.034 ±0.027 | 0.248 ±0.015 | 0.68 ±0.05 | 0.117 ±0.040 |

### het_amr10

binary, effect ONLY on AMR background  
`--trait-type binary --n-causal 10 --effect 0.6 --het-model anc_specific --het 1.0 --het-anc AMR --related-fraction 0.3`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.000 ±0.000 | 0.0017 ±0.0005 | 1.056 ±0.033 | – | – |
| ignore | std_la | 0.000 ±0.000 | 0.0015 ±0.0006 | 1.061 ±0.028 | – | – |
| ignore | tractor | 0.017 ±0.017 | 0.0018 ±0.0005 | 1.113 ±0.035 | 0.233 ±0.061 | 0.052 ±0.004 |
| ignore | acat | 0.000 ±0.000 | 0.0017 ±0.0003 | 1.066 ±0.035 | – | – |
| ignore | strat_std_fe | 0.000 ±0.000 | 0.0017 ±0.0006 | 1.094 ±0.044 | 0.117 ±0.031 | 0.058 ±0.002 |
| ignore | strat_std_re | 0.000 ±0.000 | 0.0010 ±0.0004 | 0.867 ±0.032 | – | – |
| ignore | strat_tractor | 0.000 ±0.000 | 0.0015 ±0.0004 | 1.212 ±0.031 | – | – |
| prune | std | 0.000 ±0.000 | 0.0015 ±0.0004 | 0.999 ±0.023 | – | – |
| prune | std_la | 0.000 ±0.000 | 0.0015 ±0.0004 | 1.003 ±0.022 | – | – |
| prune | tractor | 0.000 ±0.000 | 0.0017 ±0.0003 | 1.084 ±0.041 | 0.267 ±0.067 | 0.048 ±0.002 |
| prune | acat | 0.000 ±0.000 | 0.0018 ±0.0003 | 0.991 ±0.028 | – | – |
| prune | strat_std_fe | 0.000 ±0.000 | 0.0015 ±0.0007 | 1.046 ±0.035 | 0.133 ±0.021 | 0.059 ±0.002 |
| prune | strat_std_re | 0.000 ±0.000 | 0.0007 ±0.0003 | 0.839 ±0.032 | – | – |
| prune | strat_tractor | 0.000 ±0.000 | 0.0007 ±0.0003 | 1.248 ±0.045 | – | – |
| mixed | std | 0.000 ±0.000 | 0.0017 ±0.0005 | 1.037 ±0.034 | – | – |
| mixed | std_la | 0.000 ±0.000 | 0.0015 ±0.0006 | 1.041 ±0.028 | – | – |
| mixed | tractor | 0.000 ±0.000 | 0.0017 ±0.0004 | 1.072 ±0.040 | 0.233 ±0.061 | 0.049 ±0.004 |
| mixed | acat | 0.000 ±0.000 | 0.0015 ±0.0002 | 1.027 ±0.041 | – | – |
| mixed | strat_std_fe | 0.000 ±0.000 | 0.0010 ±0.0004 | 1.043 ±0.041 | 0.100 ±0.037 | 0.046 ±0.002 |
| mixed | strat_std_re | 0.000 ±0.000 | 0.0005 ±0.0003 | 0.834 ±0.034 | – | – |
| mixed | strat_tractor | 0.000 ±0.000 | 0.0008 ±0.0003 | 1.002 ±0.030 | – | – |

- **ignore**: best power: tractor (0.02); tractor inflated (λ=1.11); strat_tractor inflated (λ=1.21)
- **prune**: no power (null or underpowered); strat_tractor inflated (λ=1.25)
- **mixed**: no power (null or underpowered)

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | 0.060 ±0.045 | 0.332 ±0.028 | 0.83 ±0.07 | 0.000 ±0.000 |
| AMR | 0.021 ±0.031 | 0.296 ±0.044 | 0.80 ±0.07 | 0.000 ±0.000 |
| EUR | -0.001 ±0.028 | 0.156 ±0.017 | 0.90 ±0.04 | 0.000 ±0.000 |

### het_signflip

binary, opposite sign on AMR background  
`--trait-type binary --n-causal 10 --effect 0.6 --het-model sign_flip --het 1.0 --het-anc AMR --related-fraction 0.3`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.033 ±0.033 | 0.0008 ±0.0002 | 0.977 ±0.025 | – | – |
| ignore | std_la | 0.033 ±0.021 | 0.0008 ±0.0003 | 1.013 ±0.034 | – | – |
| ignore | tractor | 0.200 ±0.026 | 0.0013 ±0.0003 | 1.088 ±0.048 | 0.733 ±0.042 | 0.051 ±0.003 |
| ignore | acat | 0.217 ±0.031 | 0.0010 ±0.0003 | 0.980 ±0.039 | – | – |
| ignore | strat_std_fe | 0.033 ±0.021 | 0.0015 ±0.0004 | 1.024 ±0.024 | 0.300 ±0.077 | 0.068 ±0.004 |
| ignore | strat_std_re | 0.017 ±0.017 | 0.0013 ±0.0003 | 0.794 ±0.019 | – | – |
| ignore | strat_tractor | 0.083 ±0.031 | 0.0012 ±0.0005 | 1.259 ±0.063 | – | – |
| prune | std | 0.017 ±0.017 | 0.0017 ±0.0006 | 0.973 ±0.039 | – | – |
| prune | std_la | 0.017 ±0.017 | 0.0007 ±0.0002 | 0.963 ±0.039 | – | – |
| prune | tractor | 0.150 ±0.022 | 0.0007 ±0.0003 | 1.004 ±0.027 | 0.683 ±0.048 | 0.045 ±0.004 |
| prune | acat | 0.150 ±0.043 | 0.0005 ±0.0002 | 0.917 ±0.038 | – | – |
| prune | strat_std_fe | 0.033 ±0.021 | 0.0013 ±0.0005 | 1.014 ±0.023 | 0.333 ±0.061 | 0.063 ±0.004 |
| prune | strat_std_re | 0.017 ±0.017 | 0.0010 ±0.0004 | 0.827 ±0.022 | – | – |
| prune | strat_tractor | 0.067 ±0.033 | 0.0007 ±0.0003 | 1.267 ±0.060 | – | – |
| mixed | std | 0.033 ±0.033 | 0.0007 ±0.0002 | 0.953 ±0.026 | – | – |
| mixed | std_la | 0.033 ±0.021 | 0.0008 ±0.0003 | 0.981 ±0.030 | – | – |
| mixed | tractor | 0.200 ±0.026 | 0.0010 ±0.0003 | 1.039 ±0.044 | 0.733 ±0.042 | 0.048 ±0.002 |
| mixed | acat | 0.183 ±0.031 | 0.0008 ±0.0002 | 0.939 ±0.036 | – | – |
| mixed | strat_std_fe | 0.033 ±0.021 | 0.0012 ±0.0005 | 0.973 ±0.020 | 0.283 ±0.083 | 0.053 ±0.004 |
| mixed | strat_std_re | 0.017 ±0.017 | 0.0010 ±0.0004 | 0.767 ±0.017 | – | – |
| mixed | strat_tractor | 0.083 ±0.031 | 0.0003 ±0.0002 | 1.022 ±0.050 | – | – |

- **ignore**: best power: acat (0.22); strat_tractor inflated (λ=1.26)
- **prune**: best power: tractor (0.15); strat_tractor inflated (λ=1.27)
- **mixed**: best power: tractor (0.20)

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | 0.131 ±0.073 | 0.384 ±0.058 | 0.83 ±0.03 | 0.000 ±0.000 |
| AMR | -0.018 ±0.016 | 0.257 ±0.021 | 0.78 ±0.05 | 0.000 ±0.000 |
| EUR | 0.049 ±0.019 | 0.246 ±0.012 | 0.70 ±0.04 | 0.083 ±0.031 |

### het_strata

binary, LA-homogeneous but effect modified by global stratum (environment)  
`--trait-type binary --n-causal 10 --effect 0.6 --het-model strata --het 1.0 --related-fraction 0.3`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.250 ±0.056 | 0.0018 ±0.0005 | 0.990 ±0.035 | – | – |
| ignore | std_la | 0.250 ±0.056 | 0.0020 ±0.0005 | 0.996 ±0.036 | – | – |
| ignore | tractor | 0.133 ±0.049 | 0.0020 ±0.0009 | 1.099 ±0.039 | 0.083 ±0.031 | 0.058 ±0.003 |
| ignore | acat | 0.217 ±0.048 | 0.0020 ±0.0004 | 0.981 ±0.029 | – | – |
| ignore | strat_std_fe | 0.217 ±0.048 | 0.0022 ±0.0006 | 1.032 ±0.044 | 0.500 ±0.077 | 0.065 ±0.005 |
| ignore | strat_std_re | 0.067 ±0.021 | 0.0013 ±0.0004 | 0.816 ±0.021 | – | – |
| ignore | strat_tractor | 0.133 ±0.042 | 0.0012 ±0.0006 | 1.245 ±0.060 | – | – |
| prune | std | 0.150 ±0.056 | 0.0013 ±0.0004 | 0.955 ±0.020 | – | – |
| prune | std_la | 0.183 ±0.060 | 0.0013 ±0.0004 | 0.965 ±0.026 | – | – |
| prune | tractor | 0.100 ±0.052 | 0.0012 ±0.0005 | 1.056 ±0.027 | 0.067 ±0.021 | 0.051 ±0.002 |
| prune | acat | 0.150 ±0.056 | 0.0012 ±0.0005 | 0.943 ±0.031 | – | – |
| prune | strat_std_fe | 0.150 ±0.067 | 0.0018 ±0.0007 | 1.001 ±0.035 | 0.367 ±0.067 | 0.059 ±0.005 |
| prune | strat_std_re | 0.067 ±0.033 | 0.0013 ±0.0004 | 0.811 ±0.023 | – | – |
| prune | strat_tractor | 0.100 ±0.052 | 0.0013 ±0.0005 | 1.243 ±0.069 | – | – |
| mixed | std | 0.233 ±0.061 | 0.0017 ±0.0004 | 0.959 ±0.029 | – | – |
| mixed | std_la | 0.233 ±0.061 | 0.0018 ±0.0005 | 0.961 ±0.034 | – | – |
| mixed | tractor | 0.100 ±0.052 | 0.0015 ±0.0007 | 1.034 ±0.038 | 0.083 ±0.031 | 0.052 ±0.003 |
| mixed | acat | 0.200 ±0.052 | 0.0018 ±0.0005 | 0.924 ±0.023 | – | – |
| mixed | strat_std_fe | 0.183 ±0.048 | 0.0017 ±0.0003 | 0.961 ±0.039 | 0.467 ±0.061 | 0.048 ±0.003 |
| mixed | strat_std_re | 0.050 ±0.022 | 0.0012 ±0.0003 | 0.787 ±0.020 | – | – |
| mixed | strat_tractor | 0.067 ±0.021 | 0.0010 ±0.0004 | 0.984 ±0.048 | – | – |

- **ignore**: best power: std (0.25); strat_std_fe T1E@1e-3=0.0022; strat_tractor inflated (λ=1.25)
- **prune**: best power: std_la (0.18); strat_tractor inflated (λ=1.24)
- **mixed**: best power: std (0.23)

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | 0.089 ±0.038 | 0.419 ±0.048 | 0.78 ±0.03 | 0.000 ±0.000 |
| AMR | 0.014 ±0.033 | 0.243 ±0.036 | 0.88 ±0.07 | 0.033 ±0.021 |
| EUR | 0.026 ±0.026 | 0.324 ±0.026 | 0.48 ±0.07 | 0.033 ±0.021 |

## relatedness

### rel_homog_60_h2hi

binary, homogeneous, 60% in families, strong polygenic background  
`--trait-type binary --n-causal 10 --effect 0.6 --related-fraction 0.6 --h2-bg 0.5`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.250 ±0.022 | 0.0012 ±0.0004 | 1.013 ±0.015 | – | – |
| ignore | std_la | 0.267 ±0.021 | 0.0010 ±0.0004 | 1.031 ±0.030 | – | – |
| ignore | tractor | 0.200 ±0.026 | 0.0003 ±0.0002 | 1.122 ±0.043 | 0.033 ±0.021 | 0.049 ±0.003 |
| ignore | acat | 0.217 ±0.017 | 0.0003 ±0.0002 | 1.016 ±0.031 | – | – |
| ignore | strat_std_fe | 0.217 ±0.017 | 0.0008 ±0.0003 | 1.084 ±0.023 | 0.050 ±0.034 | 0.062 ±0.002 |
| ignore | strat_std_re | 0.133 ±0.021 | 0.0005 ±0.0003 | 0.856 ±0.027 | – | – |
| ignore | strat_tractor | 0.100 ±0.037 | 0.0017 ±0.0006 | 1.248 ±0.037 | – | – |
| prune | std | 0.183 ±0.031 | 0.0015 ±0.0004 | 1.018 ±0.014 | – | – |
| prune | std_la | 0.183 ±0.031 | 0.0018 ±0.0005 | 1.017 ±0.025 | – | – |
| prune | tractor | 0.117 ±0.031 | 0.0010 ±0.0004 | 1.055 ±0.035 | 0.033 ±0.021 | 0.043 ±0.002 |
| prune | acat | 0.167 ±0.021 | 0.0017 ±0.0003 | 0.969 ±0.038 | – | – |
| prune | strat_std_fe | 0.200 ±0.045 | 0.0010 ±0.0000 | 1.103 ±0.018 | 0.083 ±0.017 | 0.061 ±0.002 |
| prune | strat_std_re | 0.133 ±0.061 | 0.0008 ±0.0002 | 0.878 ±0.023 | – | – |
| prune | strat_tractor | 0.033 ±0.021 | 0.0015 ±0.0003 | 1.177 ±0.026 | – | – |
| mixed | std | 0.233 ±0.021 | 0.0007 ±0.0004 | 0.959 ±0.017 | – | – |
| mixed | std_la | 0.217 ±0.017 | 0.0010 ±0.0004 | 0.981 ±0.029 | – | – |
| mixed | tractor | 0.167 ±0.021 | 0.0002 ±0.0002 | 1.025 ±0.043 | 0.033 ±0.021 | 0.042 ±0.003 |
| mixed | acat | 0.200 ±0.026 | 0.0003 ±0.0002 | 0.927 ±0.031 | – | – |
| mixed | strat_std_fe | 0.200 ±0.000 | 0.0003 ±0.0002 | 0.987 ±0.024 | 0.017 ±0.017 | 0.047 ±0.002 |
| mixed | strat_std_re | 0.133 ±0.021 | 0.0002 ±0.0002 | 0.819 ±0.024 | – | – |
| mixed | strat_tractor | 0.067 ±0.033 | 0.0007 ±0.0002 | 0.966 ±0.021 | – | – |

- **ignore**: best power: std_la (0.27); tractor inflated (λ=1.12); strat_tractor inflated (λ=1.25)
- **prune**: best power: strat_std_fe (0.20); strat_std_fe inflated (λ=1.10); strat_tractor inflated (λ=1.18)
- **mixed**: best power: std (0.23)

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | -0.043 ±0.030 | 0.345 ±0.054 | 0.78 ±0.05 | 0.000 ±0.000 |
| AMR | -0.033 ±0.013 | 0.318 ±0.027 | 0.73 ±0.06 | 0.000 ±0.000 |
| EUR | -0.012 ±0.034 | 0.252 ±0.015 | 0.78 ±0.03 | 0.100 ±0.026 |

### rel_quant_60_h2hi

quantitative, homogeneous, 60% in families, strong background (LMM vs OLS)  
`--trait-type quantitative --n-causal 10 --effect 0.4 --related-fraction 0.6 --h2-bg 0.5`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.617 ±0.048 | 0.0010 ±0.0004 | 1.082 ±0.029 | – | – |
| ignore | std_la | 0.600 ±0.045 | 0.0013 ±0.0004 | 1.066 ±0.029 | – | – |
| ignore | tractor | 0.450 ±0.067 | 0.0012 ±0.0008 | 1.175 ±0.034 | 0.017 ±0.017 | 0.053 ±0.002 |
| ignore | acat | 0.583 ±0.040 | 0.0013 ±0.0008 | 1.083 ±0.028 | – | – |
| ignore | strat_std_fe | 0.583 ±0.040 | 0.0013 ±0.0004 | 1.073 ±0.016 | 0.067 ±0.033 | 0.062 ±0.004 |
| ignore | strat_std_re | 0.467 ±0.071 | 0.0010 ±0.0004 | 0.834 ±0.020 | – | – |
| ignore | strat_tractor | 0.233 ±0.056 | 0.0017 ±0.0004 | 1.240 ±0.068 | – | – |
| prune | std | 0.450 ±0.067 | 0.0010 ±0.0004 | 1.011 ±0.036 | – | – |
| prune | std_la | 0.433 ±0.088 | 0.0013 ±0.0006 | 0.995 ±0.036 | – | – |
| prune | tractor | 0.233 ±0.042 | 0.0007 ±0.0005 | 1.044 ±0.031 | 0.000 ±0.000 | 0.046 ±0.003 |
| prune | acat | 0.417 ±0.083 | 0.0008 ±0.0007 | 0.974 ±0.040 | – | – |
| prune | strat_std_fe | 0.400 ±0.068 | 0.0008 ±0.0003 | 0.999 ±0.025 | 0.067 ±0.033 | 0.048 ±0.002 |
| prune | strat_std_re | 0.283 ±0.065 | 0.0005 ±0.0002 | 0.807 ±0.014 | – | – |
| prune | strat_tractor | 0.117 ±0.031 | 0.0008 ±0.0003 | 0.978 ±0.036 | – | – |
| mixed | std | 0.550 ±0.076 | 0.0012 ±0.0003 | 1.021 ±0.034 | – | – |
| mixed | std_la | 0.533 ±0.076 | 0.0012 ±0.0005 | 1.033 ±0.029 | – | – |
| mixed | tractor | 0.467 ±0.076 | 0.0008 ±0.0008 | 1.008 ±0.014 | 0.000 ±0.000 | 0.041 ±0.001 |
| mixed | acat | 0.550 ±0.076 | 0.0013 ±0.0010 | 0.945 ±0.019 | – | – |
| mixed | strat_std_fe | 0.533 ±0.056 | 0.0008 ±0.0003 | 1.008 ±0.027 | 0.067 ±0.033 | 0.049 ±0.002 |
| mixed | strat_std_re | 0.450 ±0.085 | 0.0005 ±0.0002 | 0.840 ±0.022 | – | – |
| mixed | strat_tractor | 0.200 ±0.037 | 0.0010 ±0.0005 | 0.951 ±0.027 | – | – |

- **ignore**: best power: std (0.62); tractor inflated (λ=1.17); strat_tractor inflated (λ=1.24)
- **prune**: best power: std (0.45)
- **mixed**: best power: std (0.55)

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | 0.017 ±0.028 | 0.192 ±0.024 | 0.87 ±0.03 | 0.000 ±0.000 |
| AMR | -0.018 ±0.018 | 0.164 ±0.012 | 0.87 ±0.04 | 0.017 ±0.017 |
| EUR | -0.006 ±0.032 | 0.133 ±0.024 | 0.95 ±0.02 | 0.300 ±0.045 |

## trait_type

### surv_homog

survival (OS/DFS-like), homogeneous effects, 40% censoring  
`--trait-type survival --n-causal 10 --effect 0.5 --censoring 0.4 --related-fraction 0.3`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.500 ±0.063 | 0.0012 ±0.0004 | 1.102 ±0.038 | – | – |
| ignore | std_la | 0.500 ±0.063 | 0.0012 ±0.0004 | 1.074 ±0.028 | – | – |
| ignore | tractor | 0.417 ±0.065 | 0.0018 ±0.0005 | 1.102 ±0.037 | 0.067 ±0.033 | 0.049 ±0.003 |
| ignore | acat | 0.483 ±0.060 | 0.0018 ±0.0005 | 1.061 ±0.021 | – | – |
| ignore | strat_std_fe | 0.467 ±0.067 | 0.0023 ±0.0007 | 1.126 ±0.025 | 0.100 ±0.037 | 0.067 ±0.003 |
| ignore | strat_std_re | 0.317 ±0.087 | 0.0012 ±0.0004 | 0.906 ±0.022 | – | – |
| ignore | strat_tractor | 0.300 ±0.052 | 0.0037 ±0.0009 | 1.317 ±0.025 | – | – |
| prune | std | 0.400 ±0.068 | 0.0010 ±0.0006 | 1.061 ±0.021 | – | – |
| prune | std_la | 0.417 ±0.060 | 0.0007 ±0.0004 | 1.065 ±0.019 | – | – |
| prune | tractor | 0.300 ±0.086 | 0.0018 ±0.0006 | 1.109 ±0.035 | 0.100 ±0.052 | 0.049 ±0.001 |
| prune | acat | 0.367 ±0.071 | 0.0015 ±0.0006 | 1.018 ±0.027 | – | – |
| prune | strat_std_fe | 0.417 ±0.079 | 0.0022 ±0.0007 | 1.108 ±0.013 | 0.100 ±0.037 | 0.067 ±0.003 |
| prune | strat_std_re | 0.283 ±0.079 | 0.0008 ±0.0005 | 0.873 ±0.007 | – | – |
| prune | strat_tractor | 0.233 ±0.061 | 0.0030 ±0.0003 | 1.316 ±0.015 | – | – |

- **ignore**: best power: std (0.50); std inflated (λ=1.10); tractor inflated (λ=1.10); strat_std_fe inflated (λ=1.13); strat_std_fe T1E@1e-3=0.0023; strat_tractor inflated (λ=1.32); strat_tractor T1E@1e-3=0.0037
- **prune**: best power: std_la (0.42); tractor inflated (λ=1.11); strat_std_fe inflated (λ=1.11); strat_std_fe T1E@1e-3=0.0022; strat_tractor inflated (λ=1.32); strat_tractor T1E@1e-3=0.0030
- **mixed**: no power (null or underpowered)

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | 0.022 ±0.023 | 0.276 ±0.024 | 0.67 ±0.09 | 0.000 ±0.000 |
| AMR | 0.034 ±0.023 | 0.221 ±0.023 | 0.70 ±0.08 | 0.083 ±0.031 |
| EUR | 0.042 ±0.014 | 0.231 ±0.014 | 0.38 ±0.07 | 0.233 ±0.056 |

### surv_amr10

survival, effect only on AMR background  
`--trait-type survival --n-causal 10 --effect 0.5 --censoring 0.4 --het-model anc_specific --het 1.0 --related-fraction 0.3`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.000 ±0.000 | 0.0010 ±0.0004 | 1.034 ±0.032 | – | – |
| ignore | std_la | 0.000 ±0.000 | 0.0008 ±0.0004 | 1.018 ±0.021 | – | – |
| ignore | tractor | 0.050 ±0.034 | 0.0020 ±0.0004 | 1.079 ±0.035 | 0.450 ±0.076 | 0.050 ±0.002 |
| ignore | acat | 0.050 ±0.034 | 0.0012 ±0.0003 | 1.011 ±0.036 | – | – |
| ignore | strat_std_fe | 0.000 ±0.000 | 0.0013 ±0.0003 | 1.089 ±0.038 | 0.117 ±0.031 | 0.070 ±0.003 |
| ignore | strat_std_re | 0.000 ±0.000 | 0.0008 ±0.0002 | 0.873 ±0.025 | – | – |
| ignore | strat_tractor | 0.033 ±0.021 | 0.0043 ±0.0009 | 1.327 ±0.036 | – | – |
| prune | std | 0.000 ±0.000 | 0.0015 ±0.0005 | 0.998 ±0.019 | – | – |
| prune | std_la | 0.000 ±0.000 | 0.0015 ±0.0003 | 0.988 ±0.019 | – | – |
| prune | tractor | 0.050 ±0.034 | 0.0012 ±0.0006 | 1.088 ±0.041 | 0.450 ±0.056 | 0.053 ±0.004 |
| prune | acat | 0.050 ±0.034 | 0.0008 ±0.0004 | 1.006 ±0.038 | – | – |
| prune | strat_std_fe | 0.000 ±0.000 | 0.0018 ±0.0007 | 1.031 ±0.025 | 0.133 ±0.056 | 0.070 ±0.003 |
| prune | strat_std_re | 0.000 ±0.000 | 0.0012 ±0.0005 | 0.830 ±0.022 | – | – |
| prune | strat_tractor | 0.017 ±0.017 | 0.0032 ±0.0007 | 1.355 ±0.036 | – | – |

- **ignore**: best power: tractor (0.05); tractor T1E@1e-3=0.0020; strat_tractor inflated (λ=1.33); strat_tractor T1E@1e-3=0.0043
- **prune**: best power: tractor (0.05); strat_tractor inflated (λ=1.35); strat_tractor T1E@1e-3=0.0032
- **mixed**: no power (null or underpowered)

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | 0.004 ±0.046 | 0.225 ±0.026 | 0.80 ±0.07 | 0.000 ±0.000 |
| AMR | 0.064 ±0.023 | 0.229 ±0.024 | 0.73 ±0.08 | 0.150 ±0.067 |
| EUR | 0.014 ±0.013 | 0.110 ±0.028 | 0.90 ±0.05 | 0.000 ±0.000 |

### quant_amr10

quantitative, effect only on AMR background  
`--trait-type quantitative --n-causal 10 --effect 0.35 --het-model anc_specific --het 1.0 --related-fraction 0.3`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.000 ±0.000 | 0.0017 ±0.0003 | 1.055 ±0.015 | – | – |
| ignore | std_la | 0.000 ±0.000 | 0.0022 ±0.0005 | 1.043 ±0.028 | – | – |
| ignore | tractor | 0.050 ±0.050 | 0.0008 ±0.0003 | 1.026 ±0.032 | 0.567 ±0.095 | 0.042 ±0.003 |
| ignore | acat | 0.017 ±0.017 | 0.0013 ±0.0002 | 0.992 ±0.039 | – | – |
| ignore | strat_std_fe | 0.000 ±0.000 | 0.0015 ±0.0003 | 1.073 ±0.026 | 0.083 ±0.031 | 0.048 ±0.001 |
| ignore | strat_std_re | 0.000 ±0.000 | 0.0010 ±0.0004 | 0.865 ±0.026 | – | – |
| ignore | strat_tractor | 0.000 ±0.000 | 0.0008 ±0.0002 | 1.005 ±0.037 | – | – |
| prune | std | 0.000 ±0.000 | 0.0012 ±0.0005 | 1.012 ±0.018 | – | – |
| prune | std_la | 0.000 ±0.000 | 0.0012 ±0.0005 | 1.020 ±0.017 | – | – |
| prune | tractor | 0.050 ±0.050 | 0.0007 ±0.0003 | 1.011 ±0.025 | 0.567 ±0.109 | 0.042 ±0.003 |
| prune | acat | 0.000 ±0.000 | 0.0012 ±0.0005 | 0.934 ±0.029 | – | – |
| prune | strat_std_fe | 0.000 ±0.000 | 0.0017 ±0.0004 | 1.022 ±0.029 | 0.067 ±0.033 | 0.046 ±0.002 |
| prune | strat_std_re | 0.000 ±0.000 | 0.0012 ±0.0004 | 0.835 ±0.025 | – | – |
| prune | strat_tractor | 0.000 ±0.000 | 0.0007 ±0.0003 | 0.951 ±0.037 | – | – |
| mixed | std | 0.000 ±0.000 | 0.0018 ±0.0005 | 1.039 ±0.014 | – | – |
| mixed | std_la | 0.000 ±0.000 | 0.0018 ±0.0003 | 1.024 ±0.026 | – | – |
| mixed | tractor | 0.033 ±0.033 | 0.0010 ±0.0004 | 0.994 ±0.033 | 0.583 ±0.087 | 0.039 ±0.002 |
| mixed | acat | 0.017 ±0.017 | 0.0013 ±0.0002 | 0.947 ±0.038 | – | – |
| mixed | strat_std_fe | 0.000 ±0.000 | 0.0008 ±0.0003 | 1.061 ±0.025 | 0.117 ±0.040 | 0.044 ±0.002 |
| mixed | strat_std_re | 0.000 ±0.000 | 0.0005 ±0.0003 | 0.850 ±0.025 | – | – |
| mixed | strat_tractor | 0.000 ±0.000 | 0.0007 ±0.0002 | 0.928 ±0.030 | – | – |

- **ignore**: best power: tractor (0.05); std_la T1E@1e-3=0.0022
- **prune**: best power: tractor (0.05)
- **mixed**: best power: tractor (0.03)

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | 0.026 ±0.027 | 0.166 ±0.013 | 0.87 ±0.06 | 0.000 ±0.000 |
| AMR | 0.031 ±0.021 | 0.141 ±0.021 | 0.85 ±0.04 | 0.100 ±0.052 |
| EUR | 0.009 ±0.014 | 0.097 ±0.015 | 0.88 ±0.03 | 0.000 ±0.000 |

## mac_gate

### null_strat_mac10

binary null, 30% relateds, per-ancestry MAC gate 10 (stratified Tractor calibration)  
`--trait-type binary --n-causal 1 --effect 0 --related-fraction 0.3 --n-variants 300 --n-null-variants 4000 --mac-min 10`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.000 ±0.000 | 0.0017 ±0.0008 | 0.980 ±0.020 | – | – |
| ignore | std_la | 0.000 ±0.000 | 0.0010 ±0.0005 | 0.994 ±0.027 | – | – |
| ignore | tractor | 0.000 ±0.000 | 0.0015 ±0.0004 | 1.006 ±0.015 | 0.000 ±0.000 | 0.049 ±0.002 |
| ignore | acat | 0.000 ±0.000 | 0.0012 ±0.0006 | 0.927 ±0.013 | – | – |
| ignore | strat_std_fe | 0.000 ±0.000 | 0.0020 ±0.0008 | 1.045 ±0.026 | 0.167 ±0.167 | 0.056 ±0.002 |
| ignore | strat_std_re | 0.000 ±0.000 | 0.0013 ±0.0005 | 0.845 ±0.017 | – | – |
| ignore | strat_tractor | 0.000 ±0.000 | 0.0010 ±0.0005 | 1.206 ±0.040 | – | – |
| prune | std | 0.000 ±0.000 | 0.0017 ±0.0005 | 1.030 ±0.034 | – | – |
| prune | std_la | 0.000 ±0.000 | 0.0015 ±0.0004 | 1.034 ±0.036 | – | – |
| prune | tractor | 0.000 ±0.000 | 0.0013 ±0.0003 | 1.034 ±0.031 | 0.000 ±0.000 | 0.048 ±0.002 |
| prune | acat | 0.000 ±0.000 | 0.0015 ±0.0003 | 0.935 ±0.033 | – | – |
| prune | strat_std_fe | 0.000 ±0.000 | 0.0023 ±0.0006 | 1.071 ±0.020 | 0.167 ±0.167 | 0.054 ±0.003 |
| prune | strat_std_re | 0.000 ±0.000 | 0.0013 ±0.0004 | 0.842 ±0.021 | – | – |
| prune | strat_tractor | 0.000 ±0.000 | 0.0007 ±0.0003 | 1.272 ±0.041 | – | – |
| mixed | std | 0.000 ±0.000 | 0.0017 ±0.0008 | 0.965 ±0.020 | – | – |
| mixed | std_la | 0.000 ±0.000 | 0.0010 ±0.0005 | 0.983 ±0.027 | – | – |
| mixed | tractor | 0.000 ±0.000 | 0.0013 ±0.0005 | 0.975 ±0.015 | 0.000 ±0.000 | 0.047 ±0.003 |
| mixed | acat | 0.000 ±0.000 | 0.0010 ±0.0005 | 0.903 ±0.017 | – | – |
| mixed | strat_std_fe | 0.000 ±0.000 | 0.0013 ±0.0007 | 1.004 ±0.030 | 0.167 ±0.167 | 0.045 ±0.002 |
| mixed | strat_std_re | 0.000 ±0.000 | 0.0008 ±0.0004 | 0.814 ±0.015 | – | – |
| mixed | strat_tractor | 0.000 ±0.000 | 0.0003 ±0.0003 | 1.029 ±0.022 | – | – |

- **ignore**: no power (null or underpowered); strat_tractor inflated (λ=1.21)
- **prune**: no power (null or underpowered); strat_std_fe T1E@1e-3=0.0023; strat_tractor inflated (λ=1.27)
- **mixed**: no power (null or underpowered)

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | 0.101 ±0.185 | 0.273 ±0.147 | 0.83 ±0.17 | 0.000 ±0.000 |
| AMR | 0.124 ±0.047 | 0.147 ±0.031 | 1.00 ±0.00 | 0.000 ±0.000 |
| EUR | -0.008 ±0.093 | 0.165 ±0.057 | 0.83 ±0.17 | 0.000 ±0.000 |

### null_strat_mac40

binary null, 30% relateds, per-ancestry MAC gate 40  
`--trait-type binary --n-causal 1 --effect 0 --related-fraction 0.3 --n-variants 300 --n-null-variants 4000 --mac-min 40`  
replicates: 6

| handling | method | power | T1E | λ | het detect (p<0.05) | het false (p<0.05) |
|---|---|---|---|---|---|---|
| ignore | std | 0.000 ±0.000 | 0.0017 ±0.0008 | 0.980 ±0.020 | – | – |
| ignore | std_la | 0.000 ±0.000 | 0.0010 ±0.0005 | 0.994 ±0.027 | – | – |
| ignore | tractor | 0.000 ±0.000 | 0.0015 ±0.0004 | 0.984 ±0.018 | 0.167 ±0.167 | 0.045 ±0.002 |
| ignore | acat | 0.000 ±0.000 | 0.0010 ±0.0005 | 0.913 ±0.010 | – | – |
| ignore | strat_std_fe | 0.000 ±0.000 | 0.0020 ±0.0008 | 1.045 ±0.026 | 0.167 ±0.167 | 0.056 ±0.002 |
| ignore | strat_std_re | 0.000 ±0.000 | 0.0013 ±0.0005 | 0.845 ±0.017 | – | – |
| ignore | strat_tractor | 0.000 ±0.000 | 0.0013 ±0.0005 | 1.139 ±0.033 | – | – |
| prune | std | 0.000 ±0.000 | 0.0017 ±0.0005 | 1.030 ±0.034 | – | – |
| prune | std_la | 0.000 ±0.000 | 0.0015 ±0.0004 | 1.034 ±0.036 | – | – |
| prune | tractor | 0.000 ±0.000 | 0.0013 ±0.0005 | 1.017 ±0.021 | 0.000 ±0.000 | 0.043 ±0.001 |
| prune | acat | 0.000 ±0.000 | 0.0015 ±0.0006 | 0.915 ±0.024 | – | – |
| prune | strat_std_fe | 0.000 ±0.000 | 0.0023 ±0.0006 | 1.071 ±0.020 | 0.167 ±0.167 | 0.054 ±0.003 |
| prune | strat_std_re | 0.000 ±0.000 | 0.0013 ±0.0004 | 0.842 ±0.021 | – | – |
| prune | strat_tractor | 0.000 ±0.000 | 0.0010 ±0.0005 | 1.219 ±0.041 | – | – |
| mixed | std | 0.000 ±0.000 | 0.0017 ±0.0008 | 0.965 ±0.020 | – | – |
| mixed | std_la | 0.000 ±0.000 | 0.0010 ±0.0005 | 0.983 ±0.027 | – | – |
| mixed | tractor | 0.000 ±0.000 | 0.0013 ±0.0005 | 0.960 ±0.011 | 0.167 ±0.167 | 0.043 ±0.002 |
| mixed | acat | 0.000 ±0.000 | 0.0008 ±0.0004 | 0.890 ±0.015 | – | – |
| mixed | strat_std_fe | 0.000 ±0.000 | 0.0013 ±0.0007 | 1.004 ±0.030 | 0.167 ±0.167 | 0.045 ±0.002 |
| mixed | strat_std_re | 0.000 ±0.000 | 0.0008 ±0.0004 | 0.814 ±0.015 | – | – |
| mixed | strat_tractor | 0.000 ±0.000 | 0.0010 ±0.0005 | 1.010 ±0.019 | – | – |

- **ignore**: no power (null or underpowered); strat_tractor inflated (λ=1.14)
- **prune**: no power (null or underpowered); strat_std_fe T1E@1e-3=0.0023; strat_tractor inflated (λ=1.22)
- **mixed**: no power (null or underpowered)

Per-ancestry effect recovery (Tractor, mixed-model handling where available):

| ancestry | bias | RMSE | 95% CI coverage | per-ancestry power (1e-5) |
|---|---|---|---|---|
| AFR | 0.098 ±0.226 | 0.305 ±0.175 | 0.67 ±0.21 | 0.000 ±0.000 |
| AMR | 0.163 ±0.033 | 0.163 ±0.033 | 0.83 ±0.17 | 0.000 ±0.000 |
| EUR | -0.065 ±0.090 | 0.142 ±0.064 | 0.67 ±0.21 | 0.000 ±0.000 |
