# All fleets fishing an age share Z. Solve their Baranov equations together
# for the multipliers of terminal F, removing closed fleets from the system.
.solve_fleet_catch <- function(target, N, W, F_ref, M, year, active) {
  "[<-" <- RTMB::ADoverload("[<-")
  k <- target * 0
  open <- which(target > 0)
  if (!length(open)) return(k)
  ages <- rowSums(active[, open, drop = FALSE]) > 0L
  W <- W[ages, open, drop = FALSE]
  ref <- F_ref[ages, open, drop = FALSE] * active[ages, open, drop = FALSE]
  N <- N[ages]
  M <- M[ages]
  quota <- target[open]
  D <- W * ref * N
  ad <- inherits(D, "advector") || inherits(M, "advector")
  if (!ad) {
    vulnerable <- W * (ref > 0)
    # Even if every fish went to the fleet with the largest weight at its
    # age, the combined target must be below that biomass.
    if (any(quota >= colSums(N * vulnerable)) ||
        sum(quota) >= sum(N * apply(vulnerable, 1, max))) {
      cli::cli_abort("Fleet catch projection for {year} is infeasible. The targets must be below the available biomass.")
    }
  }

  # Let g(Z) = (1 - exp(-Z))/Z. For fleet j, catch is k[j] * V[j],
  # where V[j] = sum(D[, j] * g(Z)). Use the exact Jacobian of log catch
  # with respect to log k. Off-diagonal entries account for competing fleets.
  # A fixed number of damped steps keeps the same calculation on the AD tape.
  # Guard empty biomass and singular systems at infeasible optimizer starts.
  guard <- quota * .Machine$double.eps^2
  u <- log(quota / (colSums(D) + guard))
  for (i in seq_len(18L)) {
    F <- ref * rep(exp(u), each = length(N))
    Z <- M + rowSums(F)
    g <- .baranov_fraction(Z)
    V <- colSums(D * g) + guard
    dg <- (exp(-Z) - g) / Z
    J <- diag(1 + 1e-12, length(open)) + (t(D) %*% (F * dg)) / V
    step <- drop(RTMB::solve(J, log(quota / V) - u))
    u <- u + step / sqrt(1 + sum(step^2) / (4 * length(open)))
  }
  k[open] <- exp(u)
  if (!ad) {
    F <- ref * rep(k[open], each = length(N))
    achieved <- colSums(N * W * F * .baranov_fraction(M + rowSums(F)))
    failed <- !is.finite(achieved) | abs(achieved / quota - 1) > 1e-8
    if (any(failed)) {
      cli::cli_abort("Fleet catch projection for {year} is infeasible or did not converge for {names(quota)[failed]}. Check the joint catch targets.")
    }
  }
  k
}
