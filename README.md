# Double Nitrogen Injection in FBPIC

Following the work carried out on [restricted nitrogen ionisation injection](https://github.com/OllieOR/FBPIC-Nitrogen-Ionisation), I wanted to investigate what would happen if nitrogen was introduced again further into the plasma. Of particular interest was whether a second population could be injected into the wake whilst retaining the advantages of restricting the first injection region.

This repository contains the simulation and analysis code for the double-injection investigation in my MPhys project, *Optimising Laser Wakefield Acceleration*.

## Introducing a second nitrogen window

The original nitrogen region was retained, with the nitrogen density reduced to zero between 100 and 110 µm. A second nitrogen window was then introduced between 175 and 205 µm. The nitrogen electrons released from the two regions are referred to as N1 and N2, respectively.

Having extended the double-injection run to 1 mm, I compared it with the original restricted run and the flat pre-K run. This allowed me to look at the evolution of the two populations over a much larger propagation distance, as well as the differences in the wake structure.

![Longitudinal electric field and charge profiles at iteration 19,950](results/comparisons/injection_1mm_three_way/07_field_and_charge/02_Double_N1_N2_19950.png)

[Original double injection and controls](results/comparisons/second_injection_vs_controls/) · [Three-way comparison over 1 mm](results/comparisons/injection_1mm_three_way/)

The N1 and N2 labels distinguish electrons by their injection region, rather than imposing a longitudinal separation. The beam properties use the particle-defined leading window, whilst the frozen-wake separatrices and on-axis field comparisons provide information about the wake. The on-axis field is not the particle-gathered field used in the fixed-ID analysis.

## Numerical convergence

As in the earlier downramp investigation, I wanted to investigate how sensitive the results were to the numerical resolution before moving on to further optimisation. The original double-injection run used Nₘ = 2 and pₙₜ = 8, whilst the refined run used Nₘ = 3 and pₙₜ = 16. The original gas profile and the other physical inputs were retained.

The radial-gap comparison uses the same 0.1%, 0.5% and 1% thresholds to compare the selected populations between the two resolutions. Since the number of modes and the azimuthal particle sampling are both changed in this comparison, their effects aren't independently isolated.

[Radial-cut convergence comparison](results/comparisons/convergence/radial_nm3_nt16/) · [Saved partial leading-bunch convergence output](results/comparisons/convergence/leading_comparison_partial/)

## Varying the nitrogen concentration in the first injection region

The next stage of the investigation focused on the extent to which the properties of the two populations could be changed by varying the quantity of nitrogen introduced in the first region, whilst keeping the second injection region the same.

The initial comparison used the original 20% and 5% configurations. A further 5% run was then performed with the prescribed pre-K density matched to the original 20% configuration, allowing the effects of changing the first nitrogen concentration to be investigated without also changing this reference density. The midpoint run uses the midpoint in the nitrogen nuclei density between the original and matched 5% configurations.

One quantity of particular interest was the longitudinal energy chirp. At the final snapshot, the 0.1% radial-gap selection gives the following values for N1:

| Run | Charge (pC) | Mean energy (MeV) | Relative RMS spread (%) | Energy chirp (MeV/µm) |
| --- | ---: | ---: | ---: | ---: |
| 20% N1 | 42.22 | 238.31 | 7.49 | 44.09 |
| Mid-N1 matched | 26.51 | 256.90 | 6.69 | −5.43 |
| 5% N1 matched | 14.66 | 270.38 | 8.07 | −46.05 |

![Longitudinal chirp for the matched pre-K comparison](results/comparisons/double_N1_matched_preK_1mm/10_Chirp_and_radial/01_Chirp.png)

Whilst the chirp changes sign between the matched configurations, the energy spread also depends on the curvature of the population in longitudinal phase space. The comparison therefore provides a basis for further work on how the two populations can be optimised, rather than establishing an optimum configuration.

The later comparisons use K ≥ 20 MeV and u_z ≥ 1 to locate the leading interval from the combined near-axis nitrogen population. The same interval is used for both origins in a given run, and the all-radii and radial-gap selections are reported separately. Membership is determined independently at each saved iteration; fixed-ID tracking is a separate analysis.

[Original 20% and 5% comparison](results/comparisons/injection_1mm_20_vs_5pct/) · [Original and matched 5% comparison](results/comparisons/double_N1_20_vs_5_vs_matched_1mm/) · [Matched midpoint comparison](results/comparisons/double_N1_matched_preK_1mm/) · [Final chirp and beam metrics](results/comparisons/double_N1_matched_preK_1mm/10_Chirp_and_radial/final_chirp_and_beam_metrics.csv)

## Figures and analysis

| Path | Contents |
| --- | --- |
| [simulation/](simulation/) | Double-injection simulations, extensions and resolution runs |
| [diagnostics/](diagnostics/) | Individual analyses and comparisons |
| [diagnostics/common/](diagnostics/common/) | Shared diagnostic calculations |
| [results/individual/](results/individual/) | Individual run results |
| [results/comparisons/](results/comparisons/) | Comparison figures and processed data |

## Running the code

The simulations use FBPIC 0.27.0. Run the commands below from the repository root with the `fbpic` environment active. The analysis scripts expect the original raw runs under `runs/`, including the single-window controls where required. The input files for those controls are in the [single-injection repository](https://github.com/OllieOR/FBPIC-Nitrogen-Ionisation).

```bash
conda activate fbpic
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"

python diagnostics/injection_1mm/analyse.py three-way
python diagnostics/double_injection_convergence/full_compare.py --case nm3-nt16
python diagnostics/double_injection_convergence/radial_cuts.py --help

# Check the matched-pre-K comparisons before running the full scans.
python diagnostics/double_N1_20_vs_5_vs_matched_1mm/compare.py --dry-run
python diagnostics/double_N1_20_vs_5_vs_matched_1mm/compare.py --mode full
python diagnostics/double_N1_matched_preK_1mm/compare.py --dry-run
python diagnostics/double_N1_matched_preK_1mm/compare.py --mode full
```

Simulation launchers provide `--help` or `--dry-run` options to inspect the setup. The raw HDF5 output and checkpoints are stored separately. The figures and saved tables in this repository correspond to the completed comparisons; the partial convergence folder is retained as partial output, not a complete rerun.
