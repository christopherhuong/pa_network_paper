# pa_network_paper

R code for: Huong, C., Bernstein, E. E., Curtiss, J. E., Kolar, D. R., & Brown, D. M. (2025). Network approaches for physical activity and mental health research. *Sport, Exercise, and Performance Psychology*, 14(1), 120–138. https://doi.org/10.1037/spy0000371

## Scripts

- `supplemental_code.R`: cross-sectional networks for the stretching and cycling groups (Figure 1), and personalized temporal and contemporaneous networks from simulated data (Figure 2).
- `supplemental_code2.R`: time-varying vector autoregressive model fitted to simulated data (Figures 3 and 4, and the plots in `supp_2_plots/`).

## Data

`StretchingGroupData.csv` and `CyclingGroupData.csv` are not included, so the Figure 1 section of `supplemental_code.R` will not run without them. The rest of the code uses simulated data. `tvvar_mod.RData` and `rel.RData` are saved model results from `supplemental_code2.R`.
