# Stage 8.0 · behavioural profiles and four first-event states

Decision recorded before running the new policies. Revision after inspection of the earlier
analyses. Retain the exact Stage 7 reader, population, entry mobility, regression basis,
endpoint rules, group comparisons, sampling, calibration, missing-data completions and
simulation size. Keep mortality decomposition and the natural histories of both groups.
All contrasts are target minus unchanged reference on a common baseline denominator.
Do not alter mobility in the intervention or select profiles on mobility.

* A. For each nonterminal interview, replace the whole fall, depressive-symptom and
  activity vector (only the first two for CHARLS) with a joint draw among observed
  event-free reference interviews in the same cohort, wave and baseline age band
  (65–70, >70–75, >75–80, >80). Resample donor distribution with the same unit
  weights as the model. Require a donor in every stratum used. Replace entry fall
  history as a hypothetical distribution at entry, not an action on past events.
* B. Thin positive entry fall indicators at random with retention 0.75. Multiply each
  subsequent conditional fall probability by 0.75, then draw. Set high depressive
  symptoms to zero and regular MVPA to one where modelled. These are idealised
  clinical targets. No common exercise dose or treatment efficacy is assumed.
* At updated visits use the fitted mobility transition given the preceding simulated
  profile and the new fall indicator, following Stage 7 node order. Only earlier start
  data predict an interval's events. Carry forward event-free probability only.
* Reuse the observed data fits within each paired resample across A, B, and the earlier
  conditional redistribution. The latter matched mobility at each visit and preserved
  baseline falls. It did not fix future mobility, select an impaired subgroup, or test
  clinical targets. Compare each new policy with that same earlier scenario. The
  contrast is not an isolated mediated effect or a mathematical bound.
* For each policy separately, use the 95th percentile of the bootstrap maximum absolute
  centred contrast divided by its bootstrap SD over eight sex and wealth contrasts.
  Keep signed point estimates, pointwise percentile intervals for all other quantities
  and paired differences. Estimate state probabilities within completion and resample,
  average across completions before contrasts and across no cohorts.
* Use Stage 7 projected sex-specific populations and Q1 fractions, event windows
  and severe lower-limb musculoskeletal proxy. Scale absolute differences only.
  Do not add unlike follow-up windows or count sex and wealth contrasts twice.
