# gfoRmula carries a simulated id, not the original row position. At t the pool may
# already contain provisional values for t; use those rows only from newdf.
.eval_ever_triggered <- function(newdf, pool, time_name, t) {
  red <- function(d) d[['joint_pain']]==1L | d[['fall_prev']]==1L | d[['mob_lim']]==1L
  hit <- red(newdf)
  if (anyNA(hit) || anyNA(newdf[['id']]) || anyDuplicated(newdf[['id']])) stop('Invalid trigger state')
  if (t > 0L) {
    past <- pool[[time_name]] >= 0L & pool[[time_name]] < t
    prior <- red(pool)[past]
    if (anyNA(prior)) stop('Missing trigger history')
    hit <- hit | newdf[['id']] %in% pool[['id']][past][prior]
  }
  hit
}
# Bind the helper into the closure: PSOCK must not depend on a hidden global.
.dynamic_rule <- function(variable,value,trigger=.eval_ever_triggered) {
  force(variable); force(value); force(trigger)
  function(newdf,pool,intvar,intvals=NULL,time_name,t) {
    if (!identical(as.character(intvar),variable)) stop('Unexpected strategy node')
    idx <- which(trigger(newdf,pool,time_name,t))
    if (length(idx)) data.table::set(newdf,i=idx,j=intvar,value=value)
    invisible(newdf)
  }
}
int_dynamic_mvpa <- .dynamic_rule('mvpa',1L)
int_dynamic_depress <- .dynamic_rule('depress_bin',0L)
