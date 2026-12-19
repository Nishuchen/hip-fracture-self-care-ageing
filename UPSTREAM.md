# Preparing the four cohorts in R

Use a private working copy. Run commands from its root with R 4.6.2. The reduced `renv.lock` records CRAN versions and dependencies. Install those packages in an R library available to Rscript and its child processes. For example, with renv installed, choose a writable private library already on your library path and use `renv::restore(library = .libPaths()[1], lockfile = "renv.lock")` there.

## Inputs

Obtain the survey releases independently under the providers’ terms. The default folders are `../cohort-inputs/{charls,elsa,hrs,share}/Raw_data/`. Adjust the root and subfolders in `config/cohorts.yaml` if needed. The maps under `config/variable_map/` retain source filenames, wave identifiers and field names. Free-text labels, notes, coding descriptions and evidence are omitted. Recoding and eligibility rules are in `R/stage1/`, `R/stage1_5_audit.R` and `R/stage2_cdm.R`.

- CHARLS uses waves 1–5 and Harmonized CHARLS D.
- ELSA uses the UK Data Service 5050 Stata tree, including Harmonized ELSA G.3, interviews, nurse and end-of-life files. The initial screen reads waves 4–8. The joint analysis ends at wave 6.
- HRS uses RAND HRS Longitudinal File 2020 V2, Harmonized HRS D, tracker, end-of-life and core modules. Wave 9 supplies pre-baseline measurements when needed.
- SHARE uses release 9.0.0 waves 4–8, the all-waves coverscreen and `Harmonized SHARE/H_SHARE_f2.dta`. The 13-country restriction and wealth ranking are applied downstream in `scripts/07_share.R`.

Place the UN, ONS and GBD inputs under `data/00_external_macro/` with these filenames.

- `WPP2024_PopulationByAge5GroupSex_Medium.csv`
- `ONS_England_2024based_npp_longformat.csv`
- `IHME_GBD_2021_DISABILITY_WEIGHTS_Y2024M05D13.csv`

## Joint analysis inputs

The following sequence produces the local inputs for the Stage 7 readers and the Stage 8 strategies. The two calibration steps fit models. Use the full set of cohorts and check that calibration passes before proceeding. The public screening entry point calls each original cohort builder and the common counting function. The three `--inputs-only` switches stop after the required summaries, before the separate historical analyses.

```sh
Rscript scripts/01_stage1_age_comparison.R
Rscript scripts/01_stage2_build_cdm.R
Rscript scripts/02_stage2_gate_calibration.R
Rscript scripts/03_stage3_0_cross_calibration.R
Rscript scripts/03_stage3_5_table1_death.R --inputs-only
Rscript scripts/03_stage3_7_main_tracks.R --inputs-only
Rscript scripts/03_stage3_8_A1_A2a.R --inputs-only
Rscript scripts/05_stage5_sources.R
```

The completed panels under `data/02_cdm_person_period/` contain participant records. Keep that folder, all inputs, logs, tables and checkpoints outside version control. The calibration summary is copied from `outputs/audit_logs/` to `outputs/tables/` for the downstream readers. The settings in `protocol_direction1.yaml` supply the original seed and shared engine defaults. Stage 2 applies the age threshold of 65 years in `cohorts.yaml`.

## Earlier appendix analyses

These code paths use the earlier outcome definitions and broader SHARE sample. They include separate fits and resampling. The current joint model does not require these historical fits. Within `scripts/`, the sequence following cross-calibration is:

1. `03_stage3_1_layer_ab_point.R`, `03_stage3_2_bootstrap.R`, then `03_stage3_2_pool.R`.
2. The two `03_stage3_3_*` scripts. For `03_stage3_5_*`, run `universal` before `universal_tables`, and include `layerB_main_supp`, `nco`, `table1_death` and `triangulation_mi`. Then use `03_stage3_6_plot_data.R`.
3. For `03_stage3_7_*`, run `main_tracks` before `pool`, `lmtp` before `lmtp_charls_fix`, and the age, censoring and HRS scripts separately.
4. Use both `03_stage3_8_*` scripts without the input-only switch. The ecological comparison additionally reads `WDI_SI.POV.GINI.csv`, `UNDP_HDR26_Composite_indices_complete_time_series.csv` and `OECD_LTC_total_pct_GDP.csv` in the macro input folder.
5. For the separate self-care estimates, use `05_stage5_sources.R`, `05_stage5_adl.R`, `05_stage5_pool.R` and `05_stage5_population.R`.
