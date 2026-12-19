# Paper 1 | Decomposing the wealth contrast under elimination of competing death

Exploratory extension after Stage 7. The question is how much of the previously
reported change in the Q1 minus Q4 composite risk difference arises from each
first report. Retain the Stage 7 population, wealth groups, timing, calibrated
fits, first-report priorities, imputed datasets, random streams and horizons.
Compare natural Q1 and Q4 only. Do not redistribute risk factors for this contrast.

For each simulated path and interval, keep the probability y of either report
among survivors and q of fracture given a report. Start with S0 = 1. Add S0*y*q
to fracture and S0*y*(1-q) to severe ADL limitation, then update S0 *= (1-y).
The competing first report still ends follow-up. The only probability set to
zero is death before either report. Use the same simulated histories as in the
original Stage 7 composite scenario.

Report both groups' risks, Q1 minus Q4 (percentage points) under each scenario,
and their paired difference (zero death minus natural). Average probabilities
over completions within each replicate, using pointwise 2.5 and 97.5 percentiles
from 500 paired resamples per cohort. Compare component changes by paired
subtraction to assess which contributes more. Retain the sign and uncertainty.
Do not infer that anyone who died would have fractured. If only the combined
gap changes convincingly, avoid a fracture-specific claim. If the fracture
component changes, distinguish that change from the gap under either scenario.
