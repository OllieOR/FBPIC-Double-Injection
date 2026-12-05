# Double Nitrogen Injection in FBPIC

Following the results obtained from [restricting the nitrogen injection region](https://github.com/OllieOR/FBPIC-Nitrogen-Ionisation), I was interested in investigating what would happen if nitrogen was introduced again further into the plasma. In particular, I wanted to see whether a second population of electrons could become trapped and accelerated whilst retaining the advantages associated with restricting the first injection region.

The results obtained from the initial double-injection simulations were particularly interesting, which led me to investigate how sensitive the results were to the numerical parameters used, before looking at the effects of varying the quantity of nitrogen introduced in the first injection region.

This repository contains the simulation and analysis code for the double-injection investigation in my MPhys project, *Optimising Laser Wakefield Acceleration*.

## Introducing a second nitrogen injection region

For the initial double-injection simulation, the original restricted nitrogen injection region was retained, with the nitrogen density reduced to zero between 100 and 110 µm. A second nitrogen injection region was then introduced between 175 and 205 µm.

The nitrogen electrons released from the first and second injection regions are referred to as N1 and N2, respectively. The two populations were loaded as separate particle species, allowing the properties of the electrons originating from each injection region to be investigated independently.

The double-injection simulation was then extended to approximately 1 mm and compared with the original restricted and flat pre-K configurations. This allowed me to investigate how the introduction of the second population affected the evolution of the wake and the properties of the electrons injected in the first region.

![Longitudinal phase space in the three extended injection configurations at iteration 19950](results/comparisons/injection_1mm_three_way/03_electrons/02_spectra_and_phase/02_Phase_19950.png)

One of the most positive results from the extended double-injection simulation was how distinct the two high-momentum populations became in longitudinal phase space. There was a relatively narrow distribution of energies within each population, despite the considerable difference in mean energy between the two populations.

This led me to look more specifically at the positions of the two populations within the wake and the extent to which their properties could be explained by the longitudinal electric field.

![On-axis longitudinal electric field and longitudinal charge distributions of N1 and N2 at iteration 19950](results/comparisons/injection_1mm_three_way/07_field_and_charge/02_Double_N1_N2_19950.png)

The N1 and N2 populations are distinguished by their injection region, rather than by applying separate longitudinal boundaries. This is important when looking at the earlier stages of the simulation, where the two populations aren't necessarily isolated from one another.

The longitudinal electric field shown in the figure is measured on-axis. The fields experienced by individual electrons are investigated separately using fixed-ID particle tracking.

[Original double-injection comparison](results/comparisons/second_injection_vs_controls/) · [Three-way comparison over 1 mm](results/comparisons/injection_1mm_three_way/)

## Numerical convergence

Given how promising the results obtained from the original double-injection simulation were, I wanted to investigate whether the formation of the two populations was sensitive to the numerical resolution used.

Following the convergence analysis carried out for the R8 density downramp simulation, I decided to carry out an additional double-injection simulation using three azimuthal modes and 16 azimuthal particles per cell, compared with the two modes and eight azimuthal particles per cell used in the original simulation.

The physical parameters of the simulation, including the density profile and the two nitrogen injection regions, were kept the same.

When comparing the properties of the accelerated populations, I also wanted to investigate how sensitive the results were to the radial-gap threshold. The comparison was therefore carried out using thresholds of 0.1%, 0.5% and 1%.

Using the 0.1% radial-gap threshold, the properties of the two populations at the final snapshot were as follows:

| Population | Numerical parameters | Charge (pC) | Mean kinetic energy (MeV) | Relative RMS energy spread (%) |
| --- | --- | ---: | ---: | ---: |
| N1 | Nₘ = 2, pₙₜ = 8 | 42.22 | 238.31 | 7.49 |
| N1 | Nₘ = 3, pₙₜ = 16 | 36.81 | 241.49 | 6.95 |
| N2 | Nₘ = 2, pₙₜ = 8 | 30.70 | 145.22 | 4.51 |
| N2 | Nₘ = 3, pₙₜ = 16 | 29.57 | 152.47 | 3.61 |

![Relative RMS energy spread of the two populations in the original and higher-resolution simulations](results/comparisons/convergence/radial_nm3_nt16/10_radial_cut_gap_0p1pct/04_Relative_energy_spread.png)

Whilst there were noticeable differences in the quantity of charge retained in N1, particularly towards the end of the simulation, the two distinct high-momentum populations were still present in the higher-resolution run. There was also relatively good agreement in the mean kinetic energy of each population at the final snapshot.

The main limitation of this comparison is that both the number of azimuthal modes and the azimuthal particle sampling were varied between the two runs. The comparison therefore provides evidence that the formation of the two populations isn't simply a consequence of the original numerical resolution, but doesn't establish that the individual beam properties have converged.

[Convergence and radial-cut comparisons](results/comparisons/convergence/radial_nm3_nt16/) · [Final quantitative comparison](results/comparisons/convergence/radial_nm3_nt16/final_resolution_comparison.csv)

## Varying the nitrogen concentration in the first injection region

Following the initial double-injection analysis, one aspect I wanted to investigate was the extent to which the properties of the two populations could be changed by varying the quantity of nitrogen introduced in the first injection region, whilst keeping the second injection region the same.

The first additional simulation reduced the nitrogen concentration in the first region from 20% to 5%. However, as was found during the earlier investigation into restricted injection, changing the gas mixture can also affect the prescribed electron density before the ionisation of the nitrogen K-shell electrons.

This made it difficult to distinguish the effects of changing the quantity of nitrogen available for injection from the effects of changing the density profile through which the laser propagates.

I therefore decided to carry out a further 5% simulation in which the helium density was adjusted to match the prescribed pre-K electron density of the original 20% simulation.

The differences between the two 5% configurations were particularly significant. Using the 0.1% radial-gap selection at the final snapshot, the original 5% configuration gave a mean kinetic energy of around 142 MeV and a relative RMS energy spread of around 40% for N1. In comparison, the matched 5% configuration gave a mean energy of around 270 MeV and a relative RMS energy spread of around 8.1%.

This further emphasised the importance of considering the electron density profile when changing the nitrogen concentration.

[Original 20% and 5% comparison](results/comparisons/injection_1mm_20_vs_5pct/) · [Comparison including the matched 5% configuration](results/comparisons/double_N1_20_vs_5_vs_matched_1mm/)

### Investigating the longitudinal energy chirp

One of the more interesting differences between the original 20% configuration and the matched 5% configuration was the change in the shape of N1 in longitudinal phase space.

Of particular interest was whether it might be possible to reduce the relative RMS energy spread of the bunch by reducing its longitudinal energy chirp. Given the differences between the two configurations, I decided to carry out an additional simulation using a nitrogen nuclei density midway between those of the original 20% and matched 5% configurations, whilst again matching the prescribed pre-K electron density.

This allowed the evolution of the longitudinal energy chirp to be compared across three nitrogen concentrations.

![Evolution of the longitudinal energy chirp for the three matched pre-K configurations](results/comparisons/double_N1_matched_preK_1mm/10_Chirp_and_radial/01_Chirp.png)

| First injection configuration | N1 charge (pC) | Mean kinetic energy (MeV) | Relative RMS energy spread (%) | Energy chirp (MeV/µm) |
| --- | ---: | ---: | ---: | ---: |
| Original 20% | 42.22 | 238.31 | 7.49 | +44.09 |
| Mid-N1 matched | 26.51 | 256.90 | 6.69 | −5.43 |
| Matched 5% | 14.66 | 270.38 | 8.07 | −46.05 |

The results above use the 0.1% radial-gap selection at iteration 19950.

What was particularly positive was the extent to which the longitudinal energy chirp of N1 could be changed by varying the quantity of nitrogen introduced in the first region. Whilst the original 20% configuration finishes with a relatively large positive chirp, the matched 5% configuration finishes with a large negative chirp. The midpoint configuration finishes with a chirp much closer to zero.

However, despite the significant reduction in the magnitude of the chirp, the midpoint configuration only achieves a relatively small improvement in relative RMS energy spread when compared with the original 20% configuration.

![Longitudinal phase space at the final snapshot for the three matched configurations](results/comparisons/double_N1_matched_preK_1mm/10_Chirp_and_radial/radial_spectra_and_phase/02_Phase_19950.png)

Looking at the longitudinal phase space provides further insight into this result, as reducing the linear correlation between the energy and longitudinal position of the electrons doesn't necessarily remove the curvature of the bunch.

This suggests that further improvements in the energy spread may require optimisation of both the linear chirp and the curvature of the bunch in longitudinal phase space.

### Effects on the second population

Another particularly interesting aspect of this comparison was that varying the nitrogen concentration in the first injection region also had a considerable effect on the mean energy of N2, despite the second nitrogen injection region being kept the same.

| First injection configuration | N2 charge (pC) | N2 mean kinetic energy (MeV) | N2 relative RMS energy spread (%) |
| --- | ---: | ---: | ---: |
| Original 20% | 30.70 | 145.22 | 4.51 |
| Mid-N1 matched | 31.46 | 163.42 | 3.58 |
| Matched 5% | 31.49 | 178.47 | 3.59 |

Whilst the quantity of charge retained in N2 was relatively similar across the three configurations, the mean energy increased considerably as the nitrogen concentration in the first injection region was reduced.

This is particularly interesting from an optimisation perspective, as it suggests that changing the first injection configuration could potentially be used to improve the properties of the second population as well.

Further analysis is required to establish the extent to which these differences can be explained by the effects of the first population on the longitudinal electric field experienced by the second population.

[Matched nitrogen concentration comparison](results/comparisons/double_N1_matched_preK_1mm/) · [Final beam and chirp measurements](results/comparisons/double_N1_matched_preK_1mm/10_Chirp_and_radial/final_chirp_and_beam_metrics.csv) · [Curvature evolution](results/comparisons/double_N1_matched_preK_1mm/10_Chirp_and_radial/03_Curvature.png)

## Further investigations

The results obtained so far suggest that there is considerable scope for optimisation of the double-injection configuration.

Whilst the variation of the nitrogen concentration in the first injection region has been shown to have a significant effect on the longitudinal energy chirp of N1, it hasn't yet been established whether a positive chirp at an earlier stage of the simulation is necessary for the formation of the isolated high-momentum population.

It would also be particularly interesting to investigate whether changes to the injection configuration could reduce the curvature of N1 in longitudinal phase space, without sacrificing the advantages in terms of charge and mean energy obtained from the original configuration.

The effects of the first injection region on the properties of N2 also warrant further investigation, with the aim of gaining a better understanding of the coupling between the two populations before attempting to identify an optimum double-injection configuration.

## Figures and analysis

| Path | Contents |
| --- | --- |
| [simulation/](simulation/) | Double-injection simulation inputs, extensions and convergence runs |
| [diagnostics/](diagnostics/) | Diagnostic code for the individual simulations and comparisons |
| [diagnostics/common/](diagnostics/common/) | Diagnostic functions shared between investigations |
| [results/individual/](results/individual/) | Individual simulation results |
| [Original double injection](results/comparisons/second_injection_vs_controls/) | Initial comparison with single-injection configurations |
| [Extended comparison](results/comparisons/injection_1mm_three_way/) | Double injection and controls over approximately 1 mm |
| [Convergence analysis](results/comparisons/convergence/) | Numerical resolution and radial-cut comparisons |
| [20% and 5% comparison](results/comparisons/injection_1mm_20_vs_5pct/) | Original nitrogen concentration comparison |
| [Matched 5% comparison](results/comparisons/double_N1_20_vs_5_vs_matched_1mm/) | Comparison of the original and matched density profiles |
| [Matched midpoint comparison](results/comparisons/double_N1_matched_preK_1mm/) | Chirp, curvature and beam properties for the three matched configurations |

The later analyses use a longitudinal window identified from the combined near-axis nitrogen charge, using K ≥ 20 MeV and u_z ≥ 1. The same longitudinal window is applied to both N1 and N2 within a given simulation.

The radial-gap selection is also determined using the combined nitrogen charge, with the resulting radial limit applied to both populations. The longitudinal and radial selections are evaluated independently at each saved iteration, rather than tracking a fixed population of electrons.

The separatrices are calculated using an instantaneous on-axis model and aren't used to define the selected N1 and N2 populations.

## Running the code

The original simulations were performed using FBPIC 0.27.0. Run the following commands from the repository root with the FBPIC environment active.

```bash
conda activate fbpic
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
```

The analysis scripts require the original raw diagnostics under `runs/`, including the single-injection control runs where necessary. The simulation inputs for these control runs are contained in the [nitrogen ionisation repository](https://github.com/OllieOR/FBPIC-Nitrogen-Ionisation).

### Original double-injection comparison

```bash
python diagnostics/injection_1mm/analyse.py three-way
```

### Numerical convergence

```bash
python diagnostics/double_injection_convergence/full_compare.py \
  --case nm3-nt16
```

To compare the effects of changing the radial-gap threshold:

```bash
python diagnostics/double_injection_convergence/radial_cuts.py \
  --case nm3-nt16 --min-energy 20 \
  --gap-charge-percent 0.1 0.5 1.0
```

The saved radial-cut convergence comparison is complete. The separate partial leading-bunch comparison is retained as intermediate output.

### Nitrogen concentration comparisons

To compare the original 20% and 5% configurations with the matched 5% configuration:

```bash
python diagnostics/double_N1_20_vs_5_vs_matched_1mm/compare.py --dry-run

python diagnostics/double_N1_20_vs_5_vs_matched_1mm/compare.py --mode full
```

To compare the three matched pre-K configurations:

```bash
python diagnostics/double_N1_matched_preK_1mm/compare.py --dry-run

python diagnostics/double_N1_matched_preK_1mm/compare.py --mode full
```

The raw HDF5 diagnostics and checkpoints are stored separately due to their size. The figures and processed numerical data obtained from the investigations are included in the results directories.

The simulation inputs and launchers are contained in `simulation/`, with `--help` and `--dry-run` options available where supported.
