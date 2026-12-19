# First-event analyses and figures

The study compares first reported fracture, severe self-care difficulty, death before either report and survival free of all three events. Stage 7 defines the analysis population, natural histories and mobility-matched comparator. Stage 8 uses the same interval-start models to assess age alignment (A) and clinical targets (B). The policy definitions and SHARE endpoint rules are in `config/stage7*` and `config/stage8_lancet.md`.

## Inputs and environment

Use a private working directory. Start in the repository root and complete the [upstream preparation](UPSTREAM.md) with authorised local survey releases. The scripts read individual records and local person-period files, so keep survey files, intermediate data, logs and checkpoints outside version control. No cohort records are distributed here.

Check that the following local inputs exist before starting.

- `data/02_cdm_person_period/*_pp.rds` for SHARE, HRS, CHARLS and ELSA and the mapped original survey files.
- `outputs/audit_logs/{stage1_age_comparison,stage2_cdm_audit}.csv` and `outputs/tables/{stage3_step30_cross_summary,stage3_5_table1_baseline,stage3_7_share_country_counts,stage3_8_A1_population_inputs,stage5_adl_nonfx_ascertainment}.csv`.
- `data/00_external_macro/` with `WPP2024_PopulationByAge5GroupSex_Medium.csv`, `ONS_England_2024based_npp_longformat.csv` and `IHME_GBD_2021_DISABILITY_WEIGHTS_Y2024M05D13.csv`, obtained from the respective providers.

Use the upstream R libraries and Python with NumPy, pandas, Matplotlib and Pillow. Keep Python assertions enabled. Use a UTF-8 locale and make `Rscript` available on the system path. The Python driver also accepts an executable path in the `RSCRIPT` environment variable. The mapping files omit provider label text. Check the mappings against the locally authorised releases before use. Where expected labels are supplied locally, the date and household readers compare them against the source.

## Main sequence

These commands describe a full analysis from prepared inputs. The three joint-model commands perform computationally intensive fits and resampling. Adjust the worker count for local memory. The paired replays require the same inputs, numerical environment, random seed and replicate count throughout. Use a fresh working directory if these change.

```text
Rscript --vanilla scripts/07_sample.R
python scripts/07_joint.py --draws 500 --workers 12 --chunk 500
Rscript --vanilla scripts/07_sources.R
python scripts/07_summary.py
python scripts/07_population.py
python scripts/07_mortality.py --draws 500 --workers 14 --chunk 100
python scripts/07_mortality_summary.py
python scripts/08_lancet_joint.py --workers 14 --chunk 100
python scripts/08_lancet_summary.py
```

The first driver calls `07_input.R` through an in-memory pipe. Run that reader only through the driver. The mortality decomposition removes competing death while retaining the conditional risks of non-fatal events. The Stage 8 driver checks its replay against Stage 7 before combining the policies. The primary estimates, intervals, population scenarios and diagnostics are in `outputs/stage8_lancet/tables/`. Stage 7 outputs in `outputs/stage7/tables/` and `outputs/stage7_mortality/tables/` are also required.

## Tables and graphics from existing aggregate results

These commands format available aggregate outputs and do not fit models.

```text
python scripts/08_lancet_tables.py
python scripts/08_lancet_supp.py
python scripts/08_lancet_figures.py
```

The main tables are in `outputs/stage8_lancet/manuscript/Paper1_Main_Tables.md`. The figure script produces Figures 1–4 in PDF, SVG, PNG and 600 dpi LZW TIFF under `outputs/stage8_lancet/figures/`. The standalone Matplotlib exporter retains the original canvas and plotting coordinates. Font availability can affect text placement. It prefers Arial and falls back to Liberation Sans or DejaVu Sans. Review the text checks in `tmp/stage8_lancet/figure_review/`.

## Supplementary analyses

The following PowerShell sequence starts after preparation of the Stage 7 sample. It reconstructs later fracture reports, compares thresholds for earlier self-care difficulty and constructs adjacent interviews for the contemporaneous contrasts. Run each cohort separately.

```powershell
foreach ($co in 'share','hrs','charls','elsa') {
    Rscript --vanilla scripts/07_follow_results.R $co
    if ($LASTEXITCODE -ne 0) { throw "Follow-up failed in $co" }
}
python scripts/07_follow_summary.py
if ($LASTEXITCODE -ne 0) { throw "Follow-up summary failed" }
foreach ($co in 'share','hrs','charls','elsa') {
    Rscript --vanilla scripts/07_threshold_results.R $co
    if ($LASTEXITCODE -ne 0) { throw "Threshold analysis failed in $co" }
    Rscript --vanilla scripts/07_threshold_value.R $co
    if ($LASTEXITCODE -ne 0) { throw "Assessment comparison failed in $co" }
}
python scripts/07_threshold_summary.py
if ($LASTEXITCODE -ne 0) { throw "Threshold summary failed" }
foreach ($co in 'share','hrs','charls','elsa') {
    Rscript --vanilla scripts/08_aa_pair_model.R $co
    if ($LASTEXITCODE -ne 0) { throw "Interval analysis failed in $co" }
}
Rscript --vanilla scripts/08_aa_pair_summary.R
```

| Table group | Numerical source |
| --- | --- |
| S1–S4 and S8 | Selection, recorded events, country composition, calibration, follow-up and fracture source tables in `outputs/stage7/tables/` |
| S5–S7, S9, S12–S16 | Stage 7 and 8 aggregate risk, population, baseline and decomposition tables |
| S10 | `outputs/stage7_followup/` |
| S11A–J | `outputs/stage7_thresholds/` |
| S11K–N | `outputs/stage8_contemporaneous/tables/`, including `results.csv` |
| S17–S26 | Earlier separate analyses in the upstream R scripts, with different samples and timing |

`08_lancet_supp.py` writes selected derived tables to `outputs/stage8_lancet/tables/supplementary_estimates.md`. Append `--history` to include S19B–D, S20A–D and S23B when the corresponding earlier outputs are available. Other tables are available as the source aggregates above. Manuscript text, editorial templates and PDF assembly are outside this code release.
