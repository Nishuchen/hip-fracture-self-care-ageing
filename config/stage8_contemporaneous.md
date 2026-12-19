# Paper 1 • Previous-visit wealth gaps in comparable survey intervals

Post hoc analysis motivated by the review of Stage 8. The primary contrast is the
Q1 minus Q4 percentage-point difference in any difficulty at visit k among first
reporters at k+1, minus the corresponding difference among negative responders
at k+1. Positive means a wider gap among reporters. This is a descriptive
additive interaction, not a treatment effect, difference-in-differences design,
or prediction exercise. Neither equivalence nor a clinical margin is assumed.

Use the Stage 8 baseline and original survey-specific horizon. Rebuild one
cohort at a time and continue after severe difficulty. End at death, first
missed interview, first report or horizon. At k require a negative fracture
response and all three ADL items answered. Use difficulty with any of bed
transfer, toileting and bathing at that one visit. At k+1 require a first
report or a negative response. Do not include a death, non-response or
unknown as a negative. Future reporters may contribute earlier comparison
intervals. Do not require fall history. For CHARLS recover responses before
the absorbing-history routine carries a negative into missing waves. In W4–5
an explicit negative interval response can resolve a missing lifetime item
after an earlier negative. A positive response to either takes priority.

Fit separate cohort logistic models of prior ADL using four group intercepts
(Q1/Q4 by next report/negative), baseline age and age squared, sex and
categorical wave-pair indicators, plus country in SHARE. Average fitted
probabilities for all four groups over the same empirical distribution of
Q1 and Q4 reporters in that cohort. Report unadjusted cells as well. Estimate
contrasts by subtraction on the probability scale. As a timing check, repeat
in SHARE using only single fractures dated after k and by k+1 and the original
negative comparison intervals. Other reports never become controls.

Refit models and restandardise in 500 paired cluster bootstrap draws. Resample
baseline households in each cohort to preserve repeated visits and shared wealth.
Keep the same household draws across all
five CHARLS wealth completions. For CHARLS pool point estimates and combine
within-completion bootstrap variance and between-completion variance with
Rubin's rules. For the other cohorts use percentile intervals. No pooling
of individual data. Compare patterns and interval width across cohorts.

## Additional window comparison after seeing the previous-visit results

The Stage 8 case series counted any earlier difficulty. To test whether changing
the window alone changes the interpretation, keep exactly the same interview
pairs and four-group model but count any eligible ADL-positive interview from
baseline through k in both groups. The last eligible interview at k is mandatory
in both analyses. Neither arm has access to information beyond its own k. Check
the original all-case flag against the Stage 8 totals before applying stricter
response criteria. This comparison is exploratory.
