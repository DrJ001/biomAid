# ---- Private helper: the regression algebra within one group -------------

#' Conditioned regression of BLUEs within one group
#'
#' @param th     n x L matrix of BLUEs, columns named by level.
#' @param C      nL x nL variance matrix of `vec(th)`, level-major (all
#'   genotypes of `colnames(th)[1]`, then of the second level, ...).
#' @param cond   Named list: `cond[[j]]` is the conditioning set of level `j`.
#' @param method `"fuller"` or `"ols"`.
#' @param alpha  Fuller's tuning constant (ignored for `"ols"`).
#' @param nu     Degrees of freedom for the studentised range.
#' @return List with `S` (centred cross-products of the BLUEs), `K` (their
#'   error part, tr(P C_lm)), `Gt` (realised genetic covariance) and `res`, a
#'   named list with one element per conditioned level.  Each element holds
#'   `beta`, `adj`, `se`, `hsd`, `sigma2`, `lambda` and `kfac`, or `error`
#'   (a message) if that level could not be fitted.
#' @noRd
.freg_core <- function(th, C, cond, method, alpha, nu) {

  n    <- nrow(th)
  levs <- colnames(th)
  L    <- length(levs)
  P    <- diag(n) - 1 / n                       # centring matrix

  blk <- function(a, b) {
    ia <- (match(a, levs) - 1L) * n + seq_len(n)
    ib <- (match(b, levs) - 1L) * n + seq_len(n)
    C[ia, ib, drop = FALSE]
  }

  # E(S) = S_true + K, so S - K is unbiased for the true cross-products.
  # Centre explicitly so that a constant column gives exact zeros.
  S <- crossprod(sweep(th, 2L, colMeans(th)))
  K <- matrix(0, L, L, dimnames = list(levs, levs))
  for (a in seq_len(L))
    for (b in seq_len(a))
      K[a, b] <- K[b, a] <- sum(P * blk(levs[a], levs[b]))   # tr(P C_ab)
  Gt <- (S - K) / (n - 1)

  q95 <- stats::qtukey(0.95, n, nu)

  res <- lapply(names(cond), function(j) {
    A <- cond[[j]]
    Z <- c(j, A)
    tryCatch({
      lam <- NA_real_
      kf  <- NA_real_
      if (method == "ols") {
        SAA <- S[A, A, drop = FALSE]
        d   <- diag(SAA)
        if (any(d <= 0))
          stop("no variation among the conditioning BLUEs")
        if (rcond(SAA / sqrt(outer(d, d))) < 1e-10)
          stop("the conditioning BLUEs are (nearly) collinear")
        beta <- solve(SAA, S[A, j])
      } else {
        # Smallest root of |S_ZZ - lambda K_ZZ| = 0, via K_ZZ = R'R
        Ri  <- backsolve(chol(K[Z, Z]), diag(length(Z)))
        lam <- min(eigen(crossprod(Ri, S[Z, Z] %*% Ri), symmetric = TRUE,
                         only.values = TRUE)$values)
        # Subtract the full error variance unless that would leave the
        # moment matrix (nearly) singular; then subtract only what keeps it PD
        kf   <- if (lam >= 1 + 1 / (n - 1)) 1 else lam - 1 / (n - 1)
        H    <- S[Z, Z] - kf * K[Z, Z]
        beta <- solve(H[A, A, drop = FALSE] +
                        alpha / (n - 1) * K[A, A, drop = FALSE],
                      H[A, j])
      }
      beta <- stats::setNames(drop(beta), A)

      # Error variance of th_j - th_A beta: sum_pq c_p c_q C_pq, c = (1, -beta)
      tc <- c(1, -beta)
      V  <- matrix(0, n, n)
      for (p in seq_along(Z))
        for (r in seq_along(Z))
          V <- V + tc[p] * tc[r] * blk(Z[p], Z[r])

      dv  <- diag(V)
      sed <- outer(dv, dv, "+") - 2 * V
      sed <- sed[lower.tri(sed)]
      sed[sed < 0] <- NA_real_

      list(beta   = beta,
           adj    = drop(P %*% (th[, j] - th[, A, drop = FALSE] %*% beta)),
           se     = sqrt(pmax(diag(P %*% V %*% P), 0)),
           hsd    = mean(sqrt(sed), na.rm = TRUE) / sqrt(2) * q95,
           sigma2 = drop(crossprod(tc, (S - K)[Z, Z] %*% tc)) / (n - 1),
           lambda = lam,
           kfac   = kf)
    }, error = function(e) list(error = conditionMessage(e)))
  })
  names(res) <- names(cond)

  list(S = S, K = K, Gt = Gt, res = res)
}


# ---- Main function -------------------------------------------------------

#' Multivariate Fixed-Effects Regression of BLUEs Within Groups
#'
#' @description
#' The fixed-effects (BLUE) analogue of [randomRegress()].  For each group
#' defined by `by`, the BLUEs of each conditioned level are regressed on the
#' BLUEs of its conditioning set, and an **adjusted index** is returned for
#' every genotype: the part of its conditioned-level effect not linearly
#' predictable from its conditioning-level effects.
#'
#' As in [randomRegress()], the decomposed dimension may hold multiple
#' **treatments** or multiple **traits**: levels applied to, or measured on,
#' the same plants within one experiment, so that a regression between them is
#' meaningful.  For treatments, `term = "Treatment:Genotype"` with `levs`
#' naming the treatment labels; for traits, a multivariate model gives
#' `term = "trait:Genotype"` with `levs` naming the traits.  The `levs[1]`
#' baseline and the adjusted indices are interpreted exactly as described in
#' [randomRegress()]: as *efficiency* and *responsiveness* where the levels
#' are treatments, and as one trait adjusted for another where they are traits.
#'
#' The second dimension is supplied explicitly here through `by`, rather than
#' being recovered from a composite factor label as [randomRegress()] must do:
#' a `by` group in `fixedRegress()` plays the role of a *section* there.
#'
#' @details
#' **Notation.**  Within a group of \eqn{n} genotypes, let
#' \eqn{\hat{\bm{\tau}}_\ell} be the \eqn{n}-vector of BLUEs at level
#' \eqn{\ell}, \eqn{\bm{C}_{\ell m}} the \eqn{n \times n} block of their
#' variance matrix (from `predict(..., vcov = TRUE)`) for levels \eqn{\ell}
#' and \eqn{m}, and \eqn{\bm{P} = \bm{I} - \bm{1}\bm{1}^\top/n} the centring
#' matrix.  Define the centred cross-products of the BLUEs and their error
#' part,
#' \deqn{
#'   \hat{\bm{S}} = \hat{\bm{\tau}}^\top \bm{P}\, \hat{\bm{\tau}},
#'   \qquad
#'   K_{\ell m} = \mathrm{tr}(\bm{P}\bm{C}_{\ell m}),
#' }
#' so that \eqn{E(\hat{\bm{S}}) = \bm{S} + \bm{K}}, where \eqn{\bm{S}} is the
#' same cross-product of the *true* genotype effects.  The **realised genetic
#' covariance** \eqn{\tilde{\bm{G}} = (\hat{\bm{S}} - \bm{K})/(n-1)} plays the
#' role that the REML G-matrix plays in [randomRegress()].
#'
#' **Slope.**  For level \eqn{j} with conditioning set \eqn{A = A_j}, the
#' target is the realised regression among the true effects,
#' \eqn{\bm{\beta}_j = \bm{S}_{AA}^{-1}\bm{S}_{Aj}}.  Two estimators are
#' offered through `method`:
#' \describe{
#'   \item{`"fuller"` (default)}{Fuller's (1987, Sec. 2.5) modified
#'     measurement-error estimator.  With \eqn{Z = \{j\} \cup A},
#'     \eqn{\hat\lambda} the smallest root of
#'     \eqn{|\hat{\bm{S}}_{ZZ} - \lambda\bm{K}_{ZZ}| = 0},
#'     \eqn{\hat k = 1} if \eqn{\hat\lambda \ge 1 + 1/(n-1)} and
#'     \eqn{\hat k = \hat\lambda - 1/(n-1)} otherwise, and
#'     \eqn{\hat{\bm{H}} = \hat{\bm{S}}_{ZZ} - \hat k\,\bm{K}_{ZZ}},
#'     \deqn{
#'       \tilde{\bm{\beta}}_j =
#'       \Bigl(\hat{\bm{H}}_{AA} + \tfrac{\alpha}{n-1}\bm{K}_{AA}\Bigr)^{-1}
#'       \hat{\bm{H}}_{Aj}.
#'     }
#'     It corrects the attenuation caused by error in the conditioning BLUEs,
#'     is always defined, and is close to unbiased with \eqn{\alpha = 1} from
#'     about 15 genotypes.  The adjusted index then does not reward a high
#'     baseline.}
#'   \item{`"ols"`}{The ordinary least-squares slope
#'     \eqn{\hat{\bm{S}}_{AA}^{-1}\hat{\bm{S}}_{Aj}} (regression of BLUEs on
#'     BLUEs with an intercept).  It is attenuated towards zero by the error
#'     in the conditioning BLUEs, by an amount that depends on their
#'     reliability and does not shrink as \eqn{n} grows, so the adjusted
#'     index partly reflects the true baseline.  At about 20 genotypes it is,
#'     however, the less variable of the two, and its index is typically
#'     closer to the true index in mean square.}
#' }
#'
#' **Adjusted index and precision.**  Whichever slope \eqn{\bm{\beta}_j} is
#' used, the adjusted index is
#' \eqn{\hat{\bm{\delta}}_j = \bm{P}(\hat{\bm{\tau}}_j - \hat{\bm{\tau}}_A\bm{\beta}_j)},
#' a linear function of the BLUEs.  Treating the slope as fixed, its variance
#' is \eqn{\bm{P}\bm{V}_j\bm{P}} with
#' \eqn{\bm{V}_j = \sum_{p,q} c_p c_q \bm{C}_{pq}} over the levels
#' \eqn{(j, A_1, \ldots)} and \eqn{\bm{c} = (1, -\bm{\beta}_j^\top)^\top},
#' exactly as [randomRegress()] forms its prediction error variances.  The
#' standard error of a difference between two genotypes is
#' \eqn{\sqrt{V_{j,gg} + V_{j,hh} - 2V_{j,gh}}}, and the Tukey HSD uses the
#' studentised range for \eqn{n} means on the residual degrees of freedom of
#' the mixed model (`model$nedf`).  Uncertainty in the slope itself is ignored,
#' as [randomRegress()] ignores uncertainty in the estimated G-matrix.
#'
#' Because the precision comes from the BLUE variance matrix rather than from
#' the scatter about the regression line, the SEs and HSDs measure how
#' precisely each index is estimated, not how much genotypes differ.
#'
#' **Interpretation.**  Under `"ols"` the index is exactly orthogonal to the
#' *estimated* baseline BLUEs but correlated with the *true* baseline.  Under
#' `"fuller"` it is the reverse: close to uncorrelated with the true baseline,
#' but negatively correlated with the estimated one, because the error in the
#' conditioning BLUEs enters the index with weight \eqn{-\bm{\beta}_j}.
#'
#' **Conditioning schemes.**  The same four schemes as [randomRegress()] are
#' available via `type`:
#' \describe{
#'   \item{`"baseline"` (default)}{Each non-first level regressed on
#'     \code{levs[1]} alone.}
#'   \item{`"sequential"`}{Level \eqn{j} regressed on all preceding
#'     levels \code{levs[1:(j-1)]}.  With the moment slope
#'     (`method = "fuller"`, `alpha = 0`, \eqn{\hat k = 1}) this is the
#'     Gram--Schmidt decomposition of \eqn{\tilde{\bm{G}}} and `TGmat` is
#'     diagonal; otherwise it is approximately so.}
#'   \item{`"partial"`}{Each level regressed on all other levels
#'     simultaneously.}
#'   \item{`"custom"`}{Conditioning set for each level supplied
#'     explicitly via `cond`.}
#' }
#'
#' @references
#' Fuller, W. A. (1987). *Measurement Error Models*. Wiley, New York.
#'
#' @param model   An ASReml-R V4 model object.
#' @param term    Character string specifying the `classify` term containing
#'   the decomposed factor and the genotype factor, e.g.
#'   `"Treatment:Genotype"`, `"Treatment:Site:Genotype"`, or `"trait:Genotype"`
#'   for a multivariate (multi-trait) model.
#' @param by      Optional character string naming a factor in `term` to split
#'   the analysis by (e.g. `"Site"`), or several factors joined by `":"`.
#'   Separate regressions are performed within each level of `by`, and the
#'   predictions (with their variance matrix) are obtained one group at a
#'   time.  When `NULL` (default) the regression is performed over all
#'   observations jointly.
#' @param levs    Character vector of length \eqn{\ge 2} naming the levels to
#'   decompose: treatment labels or trait names, depending on what the
#'   decomposed factor in `term` indexes.  The first element is the baseline for
#'   `type = "baseline"` and `type = "sequential"`.  Cannot be `NULL`.
#' @param type    Conditioning scheme.  One of `"baseline"` (default),
#'   `"sequential"`, `"partial"`, or `"custom"`.  See **Details**.
#' @param cond    Named list required when `type = "custom"`.  Each name must
#'   be a level from `levs`; each value is `NULL` (unconditional)
#'   or a character vector of conditioning levels.  Levels
#'   absent from `cond` are treated as unconditional.
#' @param method  Slope estimator: `"fuller"` (default; corrected for error in
#'   the conditioning BLUEs) or `"ols"` (ordinary least squares).  The index,
#'   SEs and HSDs are formed in the same way for both.  See **Details**.
#' @param alpha   Non-negative tuning constant for `method = "fuller"`.  The
#'   default `1` leaves the slope close to unbiased; larger values give a
#'   steadier slope that is shrunk towards zero.  Ignored for `"ols"`.
#' @param min_obs Minimum number of genotypes with non-missing BLUEs in all
#'   levels of `levs` for a group to be analysed.  Defaults to
#'   \eqn{\max(5,\; 2(|A_j|_{\max} + 1))}.  Groups below this threshold
#'   produce a warning and are omitted.
#' @param ...     Additional arguments forwarded to
#'   `asreml::predict.asreml()`.
#'
#' @return A named list with the following elements:
#' \describe{
#'   \item{`blues`}{Data frame with columns: the grouping variable (or
#'     `"Group"` when `by = NULL`), the genotype factor, one raw BLUE column
#'     per element of `levs`, one `adj.<lev>` column per conditioned level
#'     (adjusted indices, centred within group), one `se.<lev>` column
#'     (standard errors of the indices), and one `HSD.<lev>` column (Tukey
#'     HSD for pairwise genotype comparisons on the adjusted-index scale).}
#'   \item{`beta`}{Named list with one data frame per conditioned level,
#'     holding the grouping variable plus one slope column per conditioning
#'     level.}
#'   \item{`sigmat`}{Numeric matrix, groups \eqn{\times} conditioned levels,
#'     of the estimated variance among genotypes of the *true* adjusted index,
#'     \eqn{\bm{c}^\top\tilde{\bm{G}}_{ZZ}\,\bm{c}}: the fixed-effects analogue
#'     of the conditional genetic variance in [randomRegress()].  It is a
#'     spread, not a precision, and can be negative when the index has no
#'     detectable genetic signal.}
#'   \item{`Gmat`}{Named list, one element per group, of the realised genetic
#'     covariance matrix \eqn{\tilde{\bm{G}}} among `levs`.  It need not be
#'     positive definite.}
#'   \item{`TGmat`}{Named list, one element per group, of
#'     \eqn{\bm{T}\tilde{\bm{G}}\bm{T}^\top}, where \eqn{\bm{T}} is the
#'     identity with row \eqn{j} holding \eqn{-\bm{\beta}_j} in the columns
#'     \eqn{A_j}.  Rows and columns are labelled `base.<lev>` for
#'     unconditioned and `adj.<lev>` for conditioned levels.}
#'   \item{`lambda`, `kfac`}{Groups \eqn{\times} conditioned levels matrices
#'     of Fuller's \eqn{\hat\lambda} and \eqn{\hat k} (`NA` for
#'     `method = "ols"`).  \eqn{\hat k < 1} flags a group where the data could
#'     not support subtracting the full error variance.}
#'   \item{`reliability`}{Groups \eqn{\times} `levs` matrix of
#'     \eqn{1 - K_{\ell\ell}/\hat S_{\ell\ell}}, the estimated reliability of
#'     the BLUEs at each level: the share of their spread that is genetic.}
#'   \item{`cond_list`}{The resolved conditioning structure (named list).}
#'   \item{`type`, `method`, `alpha`}{The arguments used.}
#' }
#'
#' @seealso [plot_fixedRegress()], [randomRegress()],
#'   `asreml::predict.asreml()`
#'
#' @examples
#' \dontrun{
#' ## Baseline: T1 and T2 each regressed on T0 within each Site
#' res_base <- fixedRegress(model,
#'                          term = "Treatment:Site:Genotype",
#'                          by   = "Site",
#'                          levs = c("T0","T1","T2"))
#'
#' ## The same with the ordinary least-squares slope
#' res_ols  <- fixedRegress(model,
#'                          term   = "Treatment:Site:Genotype",
#'                          by     = "Site",
#'                          levs   = c("T0","T1","T2"),
#'                          method = "ols")
#'
#' ## Sequential: T1|T0, T2|{T0,T1}
#' res_seq  <- fixedRegress(model,
#'                          term = "Treatment:Site:Genotype",
#'                          by   = "Site",
#'                          levs = c("T0","T1","T2"),
#'                          type = "sequential")
#'
#' ## Custom: T0 unconditional, T1|T0, T2|{T0,T1}
#' res_cust <- fixedRegress(model,
#'                          term = "Treatment:Site:Genotype",
#'                          by   = "Site",
#'                          levs = c("T0","T1","T2"),
#'                          type = "custom",
#'                          cond = list(T0 = NULL,
#'                                      T1 = "T0",
#'                                      T2 = c("T0","T1")))
#' }
#'
#' @export
fixedRegress <- function(model, term = "Treatment:Genotype",
                         by   = NULL, levs = NULL,
                         type = "baseline", cond = NULL,
                         method = c("fuller", "ols"), alpha = 1,
                         min_obs = NULL, ...) {

  # ---- Validate inputs and build conditioning structure ------------------
  if (is.null(levs) || length(levs) < 2L)
    stop("At least two treatment levels must be supplied in 'levs'.")

  ntreat <- length(levs)
  type   <- match.arg(type, c("baseline", "sequential", "partial", "custom"))
  method <- match.arg(method)
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha < 0)
    stop("'alpha' must be a single non-negative number.")

  cond_list   <- .condList(levs, type, cond)
  conditioned <- levs[!vapply(cond_list, is.null, logical(1L))]
  n_cond      <- length(conditioned)
  if (n_cond == 0L)
    stop("No treatments have a conditioning set. Check 'type' or 'cond'.")

  nu <- model$nedf
  if (is.null(nu))
    stop("'model$nedf' (residual degrees of freedom) not found. ",
         "Is 'model' an ASReml-R V4 model object?")

  # ---- Parse term --------------------------------------------------------
  pterm <- term
  terms <- unlist(strsplit(term, ":"))
  if (length(terms) < 2L)
    stop("'term' must contain at least two ':'-separated variables.")

  # ---- Get BLUEs ---------------------------------------------------------
  # Without 'by' there is one group, so its variance matrix is requested
  # here.  With 'by' this call only finds the groups; each group is then
  # predicted on its own with vcov = TRUE, which returns the same block of the
  # variance matrix without forming it for every group at once.
  pred <- predict(model, classify = pterm, vcov = is.null(by), ...)
  pv   <- pred$pvals[!is.na(pred$pvals$predicted.value), ]

  # Identify the treatment variable (factor whose levels contain all of levs)
  has_levs <- vapply(terms, function(v) {
    col <- pv[[v]]
    is.factor(col) && all(levs %in% levels(col))
  }, logical(1L))

  if (!any(has_levs))
    stop("Treatment levels in 'levs' not found in any variable of 'term'.")
  tnam <- terms[has_levs][1L]

  # ---- Identify the grouping variable (by) and regression variable -------
  if (!is.null(by)) {
    bys <- unlist(strsplit(by, ":"))
    if (!all(bys %in% terms))
      stop("Variables in 'by' are not all present in 'term'.")
    if (tnam %in% bys)
      stop("Treatment variable '", tnam, "' cannot also be in 'by'.")
    rterm <- terms[!(terms %in% c(tnam, bys))]
    if (!length(rterm))
      stop("No regression variable remains after removing treatment and 'by'.")
    by_col <- by
  } else {
    bys    <- NULL
    rterm  <- terms[terms != tnam]
    by_col <- "Group"
  }

  # Group key (by__) and genotype key within a group (reg__)
  add_keys <- function(p) {
    p[["by__"]] <- if (is.null(bys)) "All" else
      if (length(bys) > 1L)
        apply(p[, bys, drop = FALSE], 1L, paste, collapse = ":")
      else as.character(p[[bys]])
    p[["reg__"]] <- if (length(rterm) > 1L)
      apply(p[, rterm, drop = FALSE], 1L, paste, collapse = ":")
    else as.character(p[[rterm]])
    p
  }
  pv <- add_keys(pv)

  gnam <- paste(rterm, collapse = ":")   # genotype column name in output
  um   <- unique(pv[["by__"]])
  ns   <- length(um)

  # ---- Default minimum observations --------------------------------------
  max_a <- max(vapply(cond_list[conditioned], length, integer(1L)))
  if (is.null(min_obs))
    min_obs <- max(5L, 2L * (max_a + 1L))

  # ---- Column name vectors -----------------------------------------------
  adj_nams <- paste0("adj.", conditioned)
  se_nams  <- paste0("se.",  conditioned)
  hsd_nams <- paste0("HSD.", conditioned)

  # ---- Initialise outputs ------------------------------------------------
  beta_list <- setNames(vector("list", n_cond), conditioned)
  for (lv in conditioned) {
    A_j             <- cond_list[[lv]]
    beta_list[[lv]] <- cbind(
      setNames(data.frame(um, stringsAsFactors = FALSE), by_col),
      as.data.frame(matrix(NA_real_, ns, length(A_j),
                           dimnames = list(NULL, A_j)))
    )
  }

  gc_mat <- function() matrix(NA_real_, ns, n_cond,
                              dimnames = list(um, conditioned))
  sigmat <- gc_mat()
  lambda <- gc_mat()
  kfac   <- gc_mat()
  reliab <- matrix(NA_real_, ns, ntreat, dimnames = list(um, levs))
  Gmat   <- setNames(vector("list", ns), um)
  TGmat  <- setNames(vector("list", ns), um)

  # ---- Main loop: one iteration per group --------------------------------
  result_list <- vector("list", ns)
  no_signal   <- character(0L)     # group / level with sigmat <= 0

  for (i in seq_along(um)) {

    pg <- if (is.null(by)) pred else {
      g1    <- pv[pv[["by__"]] == um[i], bys, drop = FALSE][1L, , drop = FALSE]
      lev_g <- setNames(lapply(bys, function(b) as.character(g1[[b]])), bys)
      predict(model, classify = pterm, levels = lev_g, vcov = TRUE, ...)
    }
    if (is.null(pg$vcov))
      stop("predict() did not return the variance matrix of the predictions ",
           "('vcov'), which fixedRegress() needs for its standard errors.")

    # Rows of this group's predictions, indexed into pg$vcov
    pvg <- add_keys(pg$pvals)
    ok  <- !is.na(pvg$predicted.value) & pvg[["by__"]] == um[i]
    rows_by_lev <- lapply(levs, function(lv) {
      r <- which(ok & as.character(pvg[[tnam]]) == lv)
      setNames(r, pvg[["reg__"]][r])
    })

    # Genotypes present in every level
    common_genos <- Reduce(intersect, lapply(rows_by_lev, names))

    if (length(common_genos) < min_obs) {
      warning("Group '", um[i], "' has only ", length(common_genos),
              " common genotypes (< min_obs = ", min_obs, "). Skipping.")
      next
    }

    n <- length(common_genos)

    # Level-major order: all genotypes of levs[1], then levs[2], ...
    idx      <- unlist(lapply(rows_by_lev, function(r) r[common_genos]),
                       use.names = FALSE)
    blue_mat <- matrix(pvg$predicted.value[idx], n, ntreat,
                       dimnames = list(common_genos, levs))
    Cg       <- as.matrix(pg$vcov)[idx, idx, drop = FALSE]

    if (any(!is.finite(Cg))) {
      warning("Group '", um[i], "': the variance matrix of the BLUEs ",
              "contains missing or non-finite values. Skipping.")
      next
    }

    # Levels with enough genotypes for their regression
    fit_lv <- Filter(function(lv_j) {
      ndf <- n - length(cond_list[[lv_j]]) - 1L
      if (ndf < 3L)
        warning("Group '", um[i], "' treatment '", lv_j, "': df = ", ndf,
                " (< 3). Skipping.")
      ndf >= 3L
    }, conditioned)

    core <- .freg_core(blue_mat, Cg, cond_list[fit_lv], method, alpha, nu)

    Gmat[[um[i]]] <- core$Gt
    reliab[i, ]   <- 1 - diag(core$K) / diag(core$S)

    adj_mat <- matrix(NA_real_, n, n_cond,
                      dimnames = list(common_genos, adj_nams))
    se_mat  <- matrix(NA_real_, n, n_cond,
                      dimnames = list(common_genos, se_nams))
    hsd_mat <- matrix(NA_real_, n, n_cond,
                      dimnames = list(common_genos, hsd_nams))
    tmat    <- diag(ntreat)
    dimnames(tmat) <- list(levs, levs)

    for (lv_j in fit_lv) {
      r  <- core$res[[lv_j]]
      ci <- match(lv_j, conditioned)
      if (!is.null(r$error)) {
        warning("Group '", um[i], "' treatment '", lv_j,
                "': regression failed (", r$error, "). Skipping.")
        next
      }
      A_j <- cond_list[[lv_j]]

      adj_mat[, ci] <- r$adj
      se_mat[, ci]  <- r$se
      hsd_mat[, ci] <- r$hsd
      sigmat[i, ci] <- r$sigma2
      lambda[i, ci] <- r$lambda
      kfac[i, ci]   <- r$kfac
      beta_list[[lv_j]][i, A_j] <- r$beta
      tmat[lv_j, A_j] <- -r$beta

      if (r$sigma2 <= 0)
        no_signal <- c(no_signal, paste0(um[i], " / ", lv_j))
    }

    tg     <- tmat %*% core$Gt %*% t(tmat)
    tlabs  <- paste0(ifelse(levs %in% conditioned, "adj.", "base."), levs)
    dimnames(tg)   <- list(tlabs, tlabs)
    TGmat[[um[i]]] <- tg

    # ---- Assemble group result -------------------------------------------
    result_list[[i]] <- cbind(
      setNames(data.frame(rep(um[i], n), common_genos,
                          stringsAsFactors = FALSE),
               c(by_col, gnam)),
      as.data.frame(blue_mat),
      as.data.frame(adj_mat),
      as.data.frame(se_mat),
      as.data.frame(hsd_mat)
    )
  }

  if (length(no_signal))
    warning("The estimated variance of the true adjusted index ('sigmat') ",
            "is not positive for (group / level): ",
            paste(no_signal, collapse = ", "), ". These indices show no ",
            "genetic variation beyond their estimation error.")

  # ---- Assemble final output ---------------------------------------------
  result_list <- result_list[!vapply(result_list, is.null, logical(1L))]
  blues_out   <- do.call(rbind, result_list)
  rownames(blues_out) <- NULL

  list(blues       = blues_out,
       beta        = beta_list,
       sigmat      = sigmat,
       Gmat        = Gmat,
       TGmat       = TGmat,
       lambda      = lambda,
       kfac        = kfac,
       reliability = reliab,
       cond_list   = cond_list,
       type        = type,
       method      = method,
       alpha       = alpha)
}
