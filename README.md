# Hip fracture, severe self-care difficulty and survival in later life

This repository contains the analysis and figure code for the four-cohort study of sex and household wealth inequalities in SHARE, HRS, CHARLS and ELSA. It estimates which outcome occurs first and examines the role of competing mortality. Two modelled strategies assess changes in falls, depressive symptoms and physical activity where measured.

## Start here

1. Obtain the survey releases and population inputs listed in [Preparing the four cohorts](UPSTREAM.md). Follow each provider’s access conditions. Use a separate local working directory for the data.
2. Restore the R packages from [renv.lock](renv.lock). Install the Python dependencies in an isolated environment with `python -m pip install -r requirements.txt`. Use a UTF-8 locale.
3. Follow the [analysis sequence](ANALYSIS.md) from the repository root. For the primary results, use the Stage 7 cohort and interval definitions and the [Stage 8 strategies](config/stage8_lancet.md). The same guide maps supplementary tables to their inputs.
4. When the local aggregate results are available, run the table and figure steps described in that guide. Run the supplementary analyses first if their outputs are needed. The earlier historical analyses apply to specific supplementary tables only.

| Directory | Contents |
| --- | --- |
| `R/` | Cohort readers, eligibility, panel construction and estimation functions |
| `config/` | Study definitions and field mappings |
| `scripts/` | R and Python entry points for preparation, estimation, summaries and graphics |

## Data access

Request the survey files from the SHARE Research Data Center, the University of Michigan for HRS, Peking University for CHARLS, and the UK Data Service for ELSA (study 5050). Participant data, local intermediate files, survey label text and model outputs are excluded. Configuration CSVs describe fields and coding rules only.

## Scope of this code release

The release uses relative paths, a standalone Matplotlib export function and preparation steps that can stop after the summaries needed for the main analysis. Compare the field mappings with the survey releases available to you. Source files were checked for syntax. The adapted workflow has not been rerun end to end. The repository does not include the paper or submission files.
