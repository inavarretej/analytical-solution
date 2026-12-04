# An analytical recurrent-steady-state model for inter-rifting deformation at magmatic rifts

Iván Navarrete and Jean-Arthur Olive — Laboratoire de Géologie, École Normale Supérieure, PSL Research University, Paris.

**Manuscript:** [`tex/paper/paper.pdf`](tex/paper/paper.pdf) (LaTeX source: [`tex/paper/paper.tex`](tex/paper/paper.tex), Geophysical Journal International format). Supporting Information: [`tex/paper/supplementary.pdf`](tex/paper/supplementary.pdf) (source [`tex/paper/supplementary.tex`](tex/paper/supplementary.tex)).

## Summary

Inter-rifting deformation, the strain that accumulates between discrete magmatic episodes, is the least-constrained phase of the rifting cycle. This repository contains the analytical model, the fits and the figures of a paper that treats it as the superposed relaxation of a long history of discrete dike intrusions in an elastic plate overlying a viscous half-space.

- **EV model (elastic plate over a Newtonian viscous half-space).** The non-local Stokes coupling between the plate and the half-space turns post-diking relaxation into a fractional diffusion governed by the half-Laplacian and a single characteristic velocity `a = EH/[2η(1−ν²)]`. A single intrusion gives a closed-form step response (`u = (b/π) arctan(at/x)`), which spreads at the constant speed `a` with a `1/x` tail. Periodic intrusions converge to a **Recurrent Steady State (RSS)** with a closed form in the Digamma and log-Gamma functions. The RSS conserves the opening of each intrusion over one cycle, so far-field plate divergence emerges without boundary conditions, and its only length scale is the deformation half-width `aT`.
- **EVE model (elastic plate over a Maxwell visco-elastic half-space).** Derived through the elastic–visco-elastic correspondence principle, with the Maxwell time tied to `a` by a shared-modulus closure, `τ_R = H/[a(1−ν)]`. It departs from the EV model only near the axis and during the first few `τ_R`.
- **Applications.** Both RSS models are fitted to post-rifting geodetic records from **Krafla, Iceland** (two displacement profiles, Foulger et al. 1992; Hofton & Foulger 1996) and **Asal, Djibouti** (EP00–DF00 baseline time series and velocity profile, Vigny et al. 2007). The recurrence interval is never a free parameter: it is derived as `T = b/V`, from the fitted dike opening `b` and an independent long-term rift opening rate `V`.
- **Irregular recurrence.** Stochastic ensembles test the RSS against scatter in recurrence interval, dike opening and dike position.

## Repository layout

```text
Project.toml, Manifest.toml   Julia environment
src/
  models/                     forward models (EV, EVE, alternative EVE)
  parameters.jl               reference elastic and viscous parameters
  halfspace.jl                interior velocity field of the half-space (Poisson kernel)
  figures/                    scripts for the manuscript figures and the fits
  checks/                     numerical checks of the alternative EVE initial condition
  annex/                      numerical checks of the fractional-Laplacian identities
data/                         digitized geodetic data (not tracked by git)
fig/                          figures written by the scripts (not tracked by git)
reports/                      fit reports and best-fit parameters (not tracked by git)
cache/                        checkpoints of the expensive EVE contour figures (not tracked by git)
notebooks/                    Pluto notebook on the EVE RSS velocity
tex/paper/                    manuscript (paper.tex), Supporting Information (supplementary.tex), refs.bib, GJI class files
matlab/                       earlier MATLAB version of the model (not used)
```

`data/`, `fig/`, `reports/` and `cache/` are listed in `.gitignore`. A fresh clone therefore needs the data files below before the fit scripts can run.

## Getting started

Julia 1.12 is used. From the repository root:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'   # install the environment once
julia --project=. src/figures/<script>.jl             # run a script
julia -t auto --project=. src/figures/<script>.jl     # multithreaded (landscapes, contour figures)
```

All scripts are run from the repository root and write to `fig/` and `reports/`.

To compile the manuscript and the Supporting Information (they cross-reference each other through `xr-hyper`, so the main text is compiled again at the end):

```bash
cd tex/paper && latexmk -pdf paper.tex && latexmk -pdf supplementary.tex && latexmk -g -pdf paper.tex
```

### Data files (`data/`)

| File | Content | Used by |
| --- | --- | --- |
| `extracted_data.csv` | Krafla, Foulger et al. (1992) Fig. 2b, 20 stations, 1987–1990 | Krafla scripts |
| `hofton.csv` | Krafla, Hofton & Foulger (1996) Fig. 5, 17 stations, 1987–1992 | Krafla scripts |
| `asal_timeseries_merged.csv` | Asal, EP00–DF00 baseline change, Vigny et al. (2007) Fig. 3, 33 points | Asal scripts |
| `asal_profile.csv` | Asal, rift-perpendicular velocity profile, Vigny et al. (2007), 15 points | Asal scripts |

The other files in `data/` (Natron velocities and faults, earlier digitizations) are not used by the manuscript.

## Models (`src/models/`)

| File | Content |
| --- | --- |
| `viscous.jl` | EV model: step response `get_u_step`, `get_v_step`; RSS displacement and velocity in closed form, `get_u_css`, `get_v_css` (Digamma / log-Gamma); Foulger et al. (1992) diffusion model, `get_u_foulger`, `get_v_foulger`, written with the full dike opening `b` (`U₀ = b/2`); differenced displacements between two epochs. |
| `maxwell.jl` | EVE model: step response by numerical quadrature (`get_u_viscoelastic`, `get_v_relax`) and its `τ → 0⁺` limit; EVE RSS in closed periodic form (`get_*_css_maxwell_closed`) and in the "split" form used by the fits (`get_*_css_maxwell_split`: the large-`k` limit is integrated in closed form and the remainder numerically). |
| `maxwell_alt.jl` | Alternative EVE RSS in which the state just after each intrusion is obtained from the visco-elastic kernel integrated across the intrusion. Used only by the two `*_eve_alt_compare.jl` scripts; the formulation is under discussion and is not used in the manuscript. |

`src/parameters.jl` sets the reference plate parameters (`H = 10 km`, `E = 40 GPa`, `ν = 0.25`, shear modulus 16 GPa) and a reference viscosity used by the model-behaviour figures. `src/halfspace.jl` computes the interior velocity field from the surface velocity (Poisson-kernel convolution).

## Scripts (`src/figures/`)

### Manuscript figures

| Script | Output (`fig/`) | Manuscript | Notes |
| --- | --- | --- | --- |
| `krafla_velocity_data.jl` | `fig_krafla_velocity_data.png` | Fig. 1 | Krafla profiles of Foulger et al. (1992) and Hofton & Foulger (1996) as velocities (displacement / survey interval), with far-field references V0 ± V/2 about the rift-axis velocity V0 (V = 18 mm/yr, NUVEL-1A). |
| `krafla_diffusion_published.jl` | `fig_krafla_diffusion_published.png` | not in the paper (former Fig. 1) | Krafla profiles with the diffusion curves published by Foulger et al. (1992) and Hofton & Foulger (1996), reproduced without refitting. |
| — | `EsquemaModelo.png` | Fig. 2 | Model schematic, drawn by hand (no script). |
| `halfspace_step_contour.jl` | `fig_halfspace_step_contour.png` | Fig. 3 | EV step response: surface profiles and interior speed field at six times. Uses `halfspace_common.jl`. |
| `step_selfsimilar_raw.jl` | `fig_step_selfsimilar_raw.png` | Fig. S1 | Self-similar collapse of the EV and Fickian step responses. |
| `rss_accumulation.jl` | `fig_rss_accumulation.png` | Fig. 5 | Cumulative EV RSS displacement over three cycles. |
| `halfspace_css_contour.jl` | `fig_halfspace_css_contour.png` | Fig. 6 | EV RSS: surface profiles and interior field at six phases. Uses `halfspace_common.jl`. |
| `css.jl` | `fig_css_behavior.png` | Fig. 4 | Convergence of the finite sum of past intrusions (N = 1, 2, 3, 5, 10, 20, 50) to the EV RSS. |
| `halfspace_maxwell_kform.jl` | `fig_halfspace_step_maxwell_kform.png`, `fig_halfspace_css_maxwell_kform.png` | Figs. S2, S3 | EVE step response and EVE RSS (Supporting Information), same layouts as Figs. 3 and 6; first row at t = 1e-4 τ_R (`first_t_over_tau_R`). Interior velocity as a single k-integral (`get_v?_*_interior` in `maxwell.jl`), about 2 min with threads; checkpoints in `cache/`. Ends by comparing the fields with the cached θ-convolution fields of the former scripts (`cache/*_maxwell_contour_*.jls`) when present. |
| `krafla_v_constrained_combined.jl` | `fig_krafla_v_constrained_combined.png` | Fig. 7 | Krafla joint EV and EVE RSS fits and their χ² landscapes. Reads the best fits and fine grids of `krafla_rss_fits.jl` (no refitting) and writes `reports/krafla_v_constrained_combined_params.csv` for the scripts that read it. |
| `asal_v_constrained_combined.jl` | `fig_asal_v_constrained_combined.png` | Fig. 8 | Asal joint EV and EVE RSS fits (time series and profile) and their χ² landscapes. Reads the best fits and fine grids of `asal_rss_fits.jl` (no refitting). Uses `asal_v_constrained_common.jl`. |
| `rheology_1sigma.jl` | `fig_rheology_1sigma.png` | Fig. 9 | (a) Krafla, (b) Asal: EV RSS iso-`a` trade-off in (H, η) with literature viscosities, and the diffusion RSS relation κ = EHh_c/[η(1−ν²)] for h_c = 1, 3, 10, 30 km. Reads the best fits and raw 1σ ranges from `reports/*_rss_fits.csv`. Replaces `rheology_1sigma_krafla.jl` and `rheology_1sigma_asal.jl`. |
| `css_width.jl` | `fig_css_width.png` | Fig. 10 | Deformation half-width `aT` against `T` for both sites, with network apertures. |
| `stochastic_css.jl` | `fig_stochastic_css.png` | Fig. 11 | RSS under stochastic recurrence: random openings (uncoupled), coupled `b_j = V T_j`, random dike position, and coupled + position. |

Shared include files: `halfspace_common.jl` (grid, phases, plotting routine and cached interior fields for Figs. 3, 5, 7, 8) and `asal_v_constrained_common.jl` (Asal data, forward models, χ² and the `T ≥ 37.2 yr` floor).

### Fits and numbers cited in the text

These scripts produce numbers quoted in the manuscript or files read by the figure scripts. Some also write diagnostic figures that the manuscript does not use.

| Script | Writes | Used for |
| --- | --- | --- |
| `krafla_rss_fits.jl` | `reports/krafla_rss_fits.csv`, `reports/krafla_rss_fits_report.txt`, `reports/krafla_rss_grids.jls` | **Table 1, Krafla** (EV, diffusion and EVE RSS with one procedure: 201×201 log grid over a ∈ [1e-7, 1e-2] m/s, κ ∈ [1e-2, 1e2] m²/s, b from the T ≥ 33 yr floor (no episode 1975–2008) to 20 m; Nelder–Mead polish; fine grid; raw and χ²_r-scaled 1σ). EVE through the fast quadrature of `src/models/maxwell_fastq.jl` (check: `src/checks/eve_fastq_check.jl`). About 10 min with 14 threads. |
| `asal_rss_fits.jl` | `reports/asal_rss_fits.csv`, `reports/asal_rss_fits_report.txt`, `reports/asal_rss_grids.jls` | **Table 1, Asal**, same procedure (κ ∈ [1e-4, 1e2] m²/s, T ≥ 37.2 yr floor). About 2 min. |
| `rss_global_landscapes.jl` | `fig/fig_rss_global_landscapes.png` | Diagnostic (not in the manuscript yet): whole 201×201 χ² grids of both sites and all three models, Δχ² to the site's EV minimum; prints χ²_EVE at the EV best fit and vice versa. Reads the saved grids. |
| `krafla_css_v_constrained.jl` | `reports/krafla_css_v_constrained_params.csv` | Superseded by `krafla_rss_fits.jl` (2026-11-10); no manuscript script reads its output. |
| `asal_css_v_constrained.jl` | `reports/asal_css_v_constrained_params.csv`, `reports/asal_css_v_constrained_report.txt` | Superseded by `asal_rss_fits.jl` (2026-11-10); its CSV is still read by the exploratory compare scripts. |
| `asal_chi2_landscape_v_constrained.jl` | `reports/asal_chi2_landscape_v_constrained.txt` | Superseded by `asal_rss_fits.jl` (2026-11-10). |
| `krafla_hofton_diffusion.jl` | console output | Joint refit of the diffusion model at Krafla (Section 4.1 and Table 1: κ = 2.70 m² s⁻¹, b = 2.81 m, c = 6.4 cm, χ²_r = 4.90). |

### Run order for the fits

```bash
# Table 1 (all models, both sites; shared procedure in rss_fit_common.jl)
julia -t auto --project=. src/figures/krafla_rss_fits.jl
julia -t auto --project=. src/figures/asal_rss_fits.jl
# Figures 9-10 (read the saved fits and grids; run after the two scripts above)
julia --project=. src/figures/krafla_v_constrained_combined.jl
julia --project=. src/figures/asal_v_constrained_combined.jl
```

The rheology (Figs. 11–12) and half-width (Fig. 13) scripts take the best-fit values written in their headers; update them if the fits change.

### Alternative EVE initial condition (under discussion, not in the manuscript)

| Script | Writes |
| --- | --- |
| `krafla_eve_alt_compare.jl` | `fig/fig_krafla_eve_alt_compare.png`, `reports/krafla_eve_alt_report.txt`, `reports/krafla_eve_alt_params.csv` |
| `asal_eve_alt_compare.jl` | `fig/fig_asal_eve_alt_compare.png`, `reports/asal_eve_alt_report.txt`, `reports/asal_eve_alt_params.csv` |

They refit both sites with `maxwell_alt.jl` and compare with the EV and EVE fits of the manuscript. `src/checks/` contains the numerical checks of the same formulation (Laplace inversion, time stepping, velocity comparison).

### Hybrid STEP + RSS fit (exploratory, not in the manuscript)

| Script | Writes |
| --- | --- |
| `krafla_hybrid_fit.jl` | `fig/fig_krafla_hybrid_fit_<N>pct.png`, `reports/krafla_hybrid_report_<N>pct.txt`, `reports/krafla_hybrid_params_<N>pct.csv` |

The constraint |b2 − b1| ≤ N% b1 is set with `HYBRID_MAXDIFF` (default 0.10): `HYBRID_MAXDIFF=0.5 julia --project=. src/figures/krafla_hybrid_fit.jl` for 50%, `HYBRID_MAXDIFF=free` for no constraint (files with suffix `_free`).

Fits u = STEP(a, b1) + Σ_{n≥1} STEP(t + nT; a, b2), T = b2/V, to both Krafla datasets: the 1975 episode as one STEP of opening b1 on top of earlier background dikes of opening b2 (phase: the last one T before the episode). The n ≥ 1 sum is RSS − STEP (`get_v_css_past`, `diff_css_past`, `diff_hybrid` in `viscous.jl`), checked against a direct sum in `src/checks/hybrid_rss_past_check.jl`.

## Other numerical checks

`src/annex/` checks three properties of the half-Laplacian formulation numerically:

- `verify_fractional_kernel.jl`: the normalization constant of the fractional Laplacian at `s = 1/2`, and the agreement between its principal-value form and the Hadamard finite part of the Stokes kernel.
- `verify_hilbert_symbol.jl`: the derivative of the Hilbert transform has the Fourier symbol `|k|`, that of `(−Δ)^{1/2}` (checked with FFT).
- `verify_sobolev_divergence.jl`: the Heaviside initial condition has an infinite `H^{1/2}` (Gagliardo) seminorm.

## Reports (`reports/`)

Fit reports and best-fit parameters written by the scripts above (`*_params.csv`, `*_report.txt`, `*_chi2_landscape_*.txt`), and three files tracking the verification of the bibliography (`reference_*.md`).
