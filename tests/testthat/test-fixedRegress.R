# tests/testthat/test-fixedRegress.R
# Tests for fixedRegress().
#
# Sections:
#   A. Input validation
#   B. .condList helper (conditioning-structure builder)
#   C. Closed-form checks: homoscedastic BLUE errors, one conditioning level
#   D. Fuller with weak signal (k-hat < 1)
#   E. Several conditioning levels: sequential and partial
#   F. Groups (by), prediction calls, row order, missing values
#   G. Edge cases: min_obs, df < 3, failed regressions, warnings
#   H. Output structure
#
# ASReml is not needed: predict() is mocked via local_mocked_bindings.  The
# mock honours the 'levels' and 'vcov' arguments, so per-group prediction is
# exercised.  Expected values are computed independently of fixedRegress():
# lm() and cov() for the moments, a hand-solved quadratic for Fuller's
# lambda-hat, and closed forms for the SEs and HSDs when every level's BLUE
# errors are homoscedastic and uncorrelated across genotypes.

# ===========================================================================
# Shared helpers
# ===========================================================================

#' Assemble a full prediction object from per-group BLUEs and error matrices.
#'
#' @param groups  List of groups, each list(th = n x L matrix with colnames =
#'   levels and rownames = genotypes, C = nL x nL level-major variance
#'   matrix, site = site label or NULL).
#' @param shuffle Logical; permute pvals rows (and vcov) at random.
#' @return list(pvals, vcov) with pvals rows in genotype-major order
#'   (Genotype outer, Treatment inner), so that fixedRegress() must reorder.
make_full_pred <- function(groups, shuffle = FALSE) {
  parts <- lapply(groups, function(g) {
    n    <- nrow(g$th)
    levs <- colnames(g$th)
    L    <- length(levs)
    gi   <- rep(seq_len(n), each = L)     # genotype-major rows
    li   <- rep(seq_len(L), times = n)
    lm_i <- (li - 1L) * n + gi            # level-major index of each row
    pv <- data.frame(
      Treatment       = levs[li],
      Genotype        = rownames(g$th)[gi],
      predicted.value = g$th[cbind(gi, li)],
      stringsAsFactors = FALSE
    )
    if (!is.null(g$site)) pv$Site <- g$site
    pv$std.error <- sqrt(diag(g$C)[lm_i])
    list(pv = pv, V = g$C[lm_i, lm_i])
  })
  pv <- do.call(rbind, lapply(parts, `[[`, "pv"))
  V  <- as.matrix(Matrix::bdiag(lapply(parts, `[[`, "V")))
  if (shuffle) {
    o  <- sample(nrow(pv))
    pv <- pv[o, ]
    V  <- V[o, o]
  }
  levs <- unique(unlist(lapply(groups, function(g) colnames(g$th))))
  pv$Treatment <- factor(pv$Treatment, levels = levs)
  pv$Genotype  <- factor(pv$Genotype)
  if (!is.null(pv$Site)) {
    pv$Site <- factor(pv$Site)
    pv <- pv[, c("Treatment", "Site", "Genotype", "predicted.value",
                 "std.error")]
  }
  rownames(pv) <- NULL
  list(pvals = pv, vcov = V)
}

#' Mock of predict.asreml(): restricts to 'levels', returns 'vcov' on request,
#' and records each call in 'log' (an environment).
mock_predict <- function(full, log = new.env()) {
  log$calls <- list()
  function(object, classify, levels = NULL, vcov = FALSE, ...) {
    log$calls[[length(log$calls) + 1L]] <- list(levels = levels, vcov = vcov)
    keep <- rep(TRUE, nrow(full$pvals))
    for (f in names(levels))
      keep <- keep & as.character(full$pvals[[f]]) %in% levels[[f]]
    out <- list(pvals = full$pvals[keep, , drop = FALSE])
    rownames(out$pvals) <- NULL
    if (isTRUE(vcov)) out$vcov <- full$vcov[keep, keep, drop = FALSE]
    out
  }
}

mock_asreml <- function(nedf = 30) structure(list(nedf = nedf), class = "asreml")

#' n x L true-ish BLUE matrix with correlated columns.
make_th <- function(n = 20L, levs = c("T0", "T1"), seed = 1L,
                    G = NULL, mu = NULL) {
  set.seed(seed)
  L <- length(levs)
  if (is.null(G)) G <- 6 + diag(4, L)
  if (is.null(mu)) mu <- seq(100, by = 10, length.out = L)
  th <- sweep(matrix(rnorm(n * L), n) %*% chol(G), 2L, mu, "+")
  dimnames(th) <- list(sprintf("G%02d", seq_len(n)), levs)
  th
}

#' Level-major C with C_lm = Sig[l, m] * I_n (homoscedastic, no
#' correlation between genotypes).
homo_C <- function(Sig, n) kronecker(Sig, diag(n))

#' Smallest root of |S - lambda K| = 0 for 2 x 2 S, K, solved by hand.
min_root_2x2 <- function(S, K) {
  a <- K[1, 1] * K[2, 2] - K[1, 2]^2
  b <- S[1, 1] * K[2, 2] + S[2, 2] * K[1, 1] - 2 * S[1, 2] * K[1, 2]
  c <- S[1, 1] * S[2, 2] - S[1, 2]^2
  (b - sqrt(b^2 - 4 * a * c)) / (2 * a)
}

#' Expected Fuller slope for one conditioning level x, response y, with
#' homoscedastic BLUE errors Sig (2 x 2, order (x, y)).
fuller_1 <- function(x, y, Sig, alpha = 1) {
  n <- length(x)
  S <- (n - 1) * cov(cbind(x, y))           # centred cross-products
  K <- (n - 1) * Sig                        # tr(P * s I) = s (n - 1)
  lam <- min_root_2x2(S, K)
  k   <- if (lam >= 1 + 1 / (n - 1)) 1 else lam - 1 / (n - 1)
  beta <- (S[1, 2] - k * K[1, 2]) /
          (S[1, 1] - k * K[1, 1] + alpha / (n - 1) * K[1, 1])
  list(beta = beta, lambda = lam, k = k)
}

#' Closed-form index, SE, HSD and spread for slope b (homoscedastic case).
closed_form <- function(x, y, Sig, b, nu) {
  n <- length(x)
  s <- Sig[2, 2] - 2 * b * Sig[1, 2] + b^2 * Sig[1, 1]   # error var of y - bx
  d <- y - b * x
  list(adj    = d - mean(d),
       se     = rep(sqrt(s * (1 - 1 / n)), n),
       hsd    = sqrt(s) * qtukey(0.95, n, nu),
       sigma2 = var(d) - s)
}

# One site, two levels, the error structure of two traits on the same plots
n1   <- 20L
Sig1 <- matrix(c(0.5, 0.15, 0.15, 0.6), 2, dimnames = list(c("T0", "T1"),
                                                         c("T0", "T1")))
th1  <- make_th(n1, c("T0", "T1"), seed = 11L)
full1 <- make_full_pred(list(list(th = th1, C = homo_C(Sig1, n1))))

run1 <- function(..., full = full1, nedf = 30) {
  local_mocked_bindings(predict = mock_predict(full), .package = "biomAid")
  fixedRegress(mock_asreml(nedf), term = "Treatment:Genotype",
               levs = c("T0", "T1"), ...)
}


# ===========================================================================
# A. Input validation
# ===========================================================================

test_that("levs = NULL stops with informative message", {
  expect_error(fixedRegress(list(), levs = NULL),
               "At least two treatment levels")
})

test_that("levs with < 2 elements stops with informative message", {
  expect_error(fixedRegress(list(), levs = "T0"),
               "At least two treatment levels")
})

test_that("invalid method is rejected", {
  expect_error(run1(method = "moment"), "should be one of")
})

test_that("negative, missing or non-scalar alpha is rejected", {
  expect_error(run1(alpha = -1),      "'alpha' must be")
  expect_error(run1(alpha = NA_real_), "'alpha' must be")
  expect_error(run1(alpha = c(1, 2)), "'alpha' must be")
})

test_that("a model without nedf is rejected", {
  local_mocked_bindings(predict = mock_predict(full1), .package = "biomAid")
  expect_error(
    fixedRegress(structure(list(), class = "asreml"),
                 term = "Treatment:Genotype", levs = c("T0", "T1")),
    "nedf"
  )
})

test_that("a prediction without vcov is an error", {
  no_vcov <- function(...) list(pvals = full1$pvals)
  local_mocked_bindings(predict = no_vcov, .package = "biomAid")
  expect_error(
    fixedRegress(mock_asreml(), term = "Treatment:Genotype",
                 levs = c("T0", "T1")),
    "vcov"
  )
})


# ===========================================================================
# B. .condList helper
# ===========================================================================

test_that(".condList baseline: T1 and T2 conditioned on T0 only", {
  cl <- biomAid:::.condList(c("T0", "T1", "T2"), "baseline", NULL)
  expect_null(cl[["T0"]])
  expect_equal(cl[["T1"]], "T0")
  expect_equal(cl[["T2"]], "T0")
})

test_that(".condList sequential: each level conditioned on all preceding", {
  cl <- biomAid:::.condList(c("A", "B", "C", "D"), "sequential", NULL)
  expect_null(cl[["A"]])
  expect_equal(cl[["B"]], "A")
  expect_equal(cl[["C"]], c("A", "B"))
  expect_equal(cl[["D"]], c("A", "B", "C"))
})

test_that(".condList custom: respects user-specified conditioning", {
  cond <- list(T0 = NULL, T1 = "T0", T2 = c("T0", "T1"))
  cl   <- biomAid:::.condList(c("T0", "T1", "T2"), "custom", cond)
  expect_null(cl[["T0"]])
  expect_equal(cl[["T1"]], "T0")
  expect_equal(cl[["T2"]], c("T0", "T1"))
})


# ===========================================================================
# C. Closed-form checks, one conditioning level
# ===========================================================================

test_that("method = 'ols': slope equals lm(); index, SE, HSD, spread match closed form", {
  res <- run1(method = "ols")
  x <- th1[, "T0"]; y <- th1[, "T1"]
  b <- unname(coef(lm(y ~ x))[2])
  cf <- closed_form(x, y, Sig1, b, nu = 30)

  expect_equal(res$beta$T1$T0, b, tolerance = 1e-10)
  expect_equal(res$blues$adj.T1, unname(cf$adj), tolerance = 1e-10)
  # with the OLS slope the index is exactly the OLS residual
  expect_equal(res$blues$adj.T1, unname(residuals(lm(y ~ x))),
               tolerance = 1e-10)
  expect_equal(res$blues$se.T1, cf$se, tolerance = 1e-10)
  expect_equal(unique(res$blues$HSD.T1), cf$hsd, tolerance = 1e-10)
  expect_equal(res$sigmat[1, "T1"], cf$sigma2, tolerance = 1e-10)
  expect_true(is.na(res$lambda[1, "T1"]))
  expect_true(is.na(res$kfac[1, "T1"]))
})

test_that("method = 'fuller' (default): slope, lambda and k match the hand-solved estimator", {
  res <- run1()
  x <- th1[, "T0"]; y <- th1[, "T1"]
  f <- fuller_1(x, y, Sig1, alpha = 1)

  expect_equal(res$method, "fuller")
  expect_equal(res$beta$T1$T0, f$beta, tolerance = 1e-10)
  expect_equal(res$lambda[1, "T1"], f$lambda, tolerance = 1e-10)
  expect_equal(res$kfac[1, "T1"], f$k)
  expect_equal(f$k, 1)            # strong signal in this data set
})

test_that("method = 'fuller': index, SE, HSD and spread match closed form", {
  res <- run1()
  x <- th1[, "T0"]; y <- th1[, "T1"]
  b  <- fuller_1(x, y, Sig1)$beta
  cf <- closed_form(x, y, Sig1, b, nu = 30)

  expect_equal(res$blues$adj.T1, unname(cf$adj), tolerance = 1e-10)
  expect_equal(res$blues$se.T1, cf$se, tolerance = 1e-10)
  expect_equal(unique(res$blues$HSD.T1), cf$hsd, tolerance = 1e-10)
  expect_equal(res$sigmat[1, "T1"], cf$sigma2, tolerance = 1e-10)
})

test_that("Fuller corrects the attenuation of OLS: slope is steeper", {
  b_ols <- run1(method = "ols")$beta$T1$T0
  b_ful <- run1()$beta$T1$T0
  expect_gt(b_ful, b_ols)
})

test_that("alpha enters as alpha/(n-1) K_AA in the denominator", {
  x <- th1[, "T0"]; y <- th1[, "T1"]
  for (a in c(0, 2, 8)) {
    expect_equal(run1(alpha = a)$beta$T1$T0,
                 fuller_1(x, y, Sig1, alpha = a)$beta, tolerance = 1e-10)
  }
})

test_that("alpha = 0 with k = 1 is the moment estimator from cov(th) - Sig", {
  G <- cov(th1) - Sig1
  expect_equal(run1(alpha = 0)$beta$T1$T0,
               G["T0", "T1"] / G["T0", "T0"], tolerance = 1e-10)
})

test_that("HSD uses model$nedf for the studentised range", {
  h30  <- unique(run1(nedf = 30)$blues$HSD.T1)
  h300 <- unique(run1(nedf = 300)$blues$HSD.T1)
  expect_equal(h30 / h300, qtukey(0.95, n1, 30) / qtukey(0.95, n1, 300),
               tolerance = 1e-10)
})

test_that("Gmat is cov(BLUEs) minus the error covariance; reliability per level", {
  res <- run1()
  expect_equal(res$Gmat$All, cov(th1) - Sig1, tolerance = 1e-10,
               ignore_attr = TRUE)
  expect_equal(res$reliability["All", ],
               1 - diag(Sig1) / apply(th1, 2, var), tolerance = 1e-10,
               ignore_attr = TRUE)
})

test_that("TGmat holds the baseline variance and the index spread", {
  res <- run1()
  tg  <- res$TGmat$All
  expect_equal(dimnames(tg)[[1]], c("base.T0", "adj.T1"))
  expect_equal(tg["base.T0", "base.T0"], var(th1[, "T0"]) - Sig1[1, 1],
               tolerance = 1e-10)
  expect_equal(tg["adj.T1", "adj.T1"], res$sigmat[1, "T1"], tolerance = 1e-10)
})

test_that("raw BLUE columns are returned unchanged, in genotype order", {
  res <- run1()
  o   <- match(rownames(th1), res$blues$Genotype)
  expect_equal(res$blues$T0[o], unname(th1[, "T0"]))
  expect_equal(res$blues$T1[o], unname(th1[, "T1"]))
})


# ===========================================================================
# D. Fuller with weak signal (k-hat < 1)
# ===========================================================================

test_that("noisy BLUEs: k-hat = lambda - 1/(n-1) < 1 and the slope stays finite", {
  Sig_n <- matrix(c(40, 10, 10, 40), 2, dimnames = dimnames(Sig1))
  th_n  <- make_th(n1, c("T0", "T1"), seed = 21L)
  full_n <- make_full_pred(list(list(th = th_n, C = homo_C(Sig_n, n1))))
  res <- suppressWarnings(run1(full = full_n))   # index spread may be < 0
  f   <- fuller_1(th_n[, "T0"], th_n[, "T1"], Sig_n)

  expect_lt(f$lambda, 1 + 1 / (n1 - 1))      # the case under test
  expect_equal(res$kfac[1, "T1"], f$lambda - 1 / (n1 - 1), tolerance = 1e-10)
  expect_lt(res$kfac[1, "T1"], 1)
  expect_equal(res$beta$T1$T0, f$beta, tolerance = 1e-10)
  expect_true(is.finite(res$beta$T1$T0))
})


# ===========================================================================
# E. Several conditioning levels
# ===========================================================================

levs3 <- c("T0", "T1", "T2")
Sig3  <- matrix(0.05, 3, 3, dimnames = list(levs3, levs3)) + diag(0.15, 3)
th3   <- make_th(25L, levs3, seed = 31L)
full3 <- make_full_pred(list(list(th = th3, C = homo_C(Sig3, 25L))))

run3 <- function(...) {
  local_mocked_bindings(predict = mock_predict(full3), .package = "biomAid")
  fixedRegress(mock_asreml(), term = "Treatment:Genotype", levs = levs3, ...)
}

test_that("sequential, alpha = 0: slopes are G~_AA^{-1} G~_Aj with G~ = cov(th) - Sig", {
  res <- run3(type = "sequential", alpha = 0)
  expect_true(all(res$kfac == 1))                    # strong signal
  G <- cov(th3) - Sig3
  expect_equal(unlist(res$beta$T2[1, c("T0", "T1")]),
               drop(solve(G[1:2, 1:2], G[1:2, 3])), tolerance = 1e-10,
               ignore_attr = TRUE)
  expect_equal(res$beta$T1$T0, G[1, 2] / G[1, 1], tolerance = 1e-10)
})

test_that("sequential, alpha = 0: TGmat is diagonal (Gram-Schmidt of G~)", {
  tg <- run3(type = "sequential", alpha = 0)$TGmat$All
  expect_equal(tg[upper.tri(tg)], rep(0, 3), tolerance = 1e-10)
})

test_that("sequential, OLS: T2 slopes equal lm(T2 ~ T0 + T1)", {
  res <- run3(type = "sequential", method = "ols")
  d   <- as.data.frame(th3)
  expect_equal(unlist(res$beta$T2[1, c("T0", "T1")]),
               coef(lm(T2 ~ T0 + T1, data = d))[c("T0", "T1")],
               tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("two conditioning levels: SE uses V = sum_pq c_p c_q C_pq", {
  res <- run3(type = "sequential")
  b   <- unlist(res$beta$T2[1, c("T0", "T1")])
  cc  <- c(1, -b)                             # order (T2, T0, T1)
  s   <- drop(t(cc) %*% Sig3[c("T2", "T0", "T1"), c("T2", "T0", "T1")] %*% cc)
  expect_equal(res$blues$se.T2, rep(sqrt(s * (1 - 1 / 25)), 25),
               tolerance = 1e-10)
})

test_that("partial: every level has adj/se/HSD columns and TGmat labels are adj.", {
  res <- run3(type = "partial")
  expect_true(all(paste0(rep(c("adj.", "se.", "HSD."), each = 3), levs3)
                  %in% names(res$blues)))
  expect_equal(dimnames(res$TGmat$All)[[1]], paste0("adj.", levs3))
})

test_that("custom conditioning works", {
  res <- run3(type = "custom", cond = list(T1 = "T0", T2 = c("T0", "T1")))
  expect_equal(res$type, "custom")
  expect_true(all(c("adj.T1", "adj.T2") %in% names(res$blues)))
})

test_that("custom with an explicit NULL equals sequential", {
  res_c <- run3(type = "custom",
                cond = list(T0 = NULL, T1 = "T0", T2 = c("T0", "T1")))
  res_s <- run3(type = "sequential")
  expect_false("adj.T0" %in% names(res_c$blues))
  expect_named(res_c$beta, c("T1", "T2"))
  expect_equal(res_c$blues$adj.T2, res_s$blues$adj.T2, tolerance = 1e-12)
  expect_equal(res_c$TGmat, res_s$TGmat, tolerance = 1e-12)
})


# ===========================================================================
# F. Groups, prediction calls, row order, missing values
# ===========================================================================

two_sites <- function() {
  thA <- make_th(15L, levs3, seed = 41L)
  thB <- make_th(15L, levs3, seed = 42L)
  SigB <- Sig3 * 2
  list(A = list(th = thA, C = homo_C(Sig3, 15L), site = "S1"),
       B = list(th = thB, C = homo_C(SigB, 15L), site = "S2"))
}

test_that("by = 'Site': one prediction per site with levels and vcov", {
  g   <- two_sites()
  log <- new.env()
  local_mocked_bindings(predict = mock_predict(make_full_pred(g), log),
                        .package = "biomAid")
  res <- fixedRegress(mock_asreml(), term = "Treatment:Site:Genotype",
                      by = "Site", levs = levs3)
  expect_length(log$calls, 3L)
  expect_false(log$calls[[1]]$vcov)                    # structure only
  expect_equal(log$calls[[2]]$levels, list(Site = "S1"))
  expect_equal(log$calls[[3]]$levels, list(Site = "S2"))
  expect_true(log$calls[[2]]$vcov && log$calls[[3]]$vcov)
  expect_equal(sort(unique(res$blues$Site)), c("S1", "S2"))
  expect_named(res$Gmat, c("S1", "S2"))
})

test_that("by = 'Site': each site's results equal a single-site analysis", {
  g <- two_sites()
  local_mocked_bindings(predict = mock_predict(make_full_pred(g)),
                        .package = "biomAid")
  res <- fixedRegress(mock_asreml(), term = "Treatment:Site:Genotype",
                      by = "Site", levs = levs3)
  for (s in names(g)) {
    lab <- g[[s]]$site
    one <- g[s]
    one[[1]]$site <- NULL
    local_mocked_bindings(predict = mock_predict(make_full_pred(one)),
                          .package = "biomAid")
    r1 <- fixedRegress(mock_asreml(), term = "Treatment:Genotype",
                       levs = levs3)
    sub <- res$blues[res$blues$Site == lab, ]
    expect_equal(sub$adj.T2, r1$blues$adj.T2, tolerance = 1e-10)
    expect_equal(sub$se.T2,   r1$blues$se.T2,   tolerance = 1e-10)
    expect_equal(res$beta$T1$T0[res$beta$T1$Site == lab], r1$beta$T1$T0,
                 tolerance = 1e-10)
    expect_equal(res$Gmat[[lab]], r1$Gmat$All, tolerance = 1e-10)
  }
})

test_that("results do not depend on the row order of the predictions", {
  set.seed(5L)
  ful_sh <- make_full_pred(list(list(th = th1, C = homo_C(Sig1, n1))),
                           shuffle = TRUE)
  r_a <- run1()
  r_b <- run1(full = ful_sh)
  o   <- match(r_a$blues$Genotype, r_b$blues$Genotype)
  expect_equal(r_b$blues$adj.T1[o], r_a$blues$adj.T1, tolerance = 1e-10)
  expect_equal(r_b$beta$T1$T0, r_a$beta$T1$T0, tolerance = 1e-10)
})

test_that("heteroscedastic C: SEs follow each genotype's own error variance", {
  set.seed(6L)
  w   <- runif(n1, 0.5, 3)                      # per-genotype error scale
  C_h <- kronecker(Sig1, diag(w))
  ful_h <- make_full_pred(list(list(th = th1, C = C_h)))
  res <- run1(full = ful_h, method = "ols")
  b   <- res$beta$T1$T0
  s   <- (Sig1[2, 2] - 2 * b * Sig1[1, 2] + b^2 * Sig1[1, 1]) * w
  # diag(P V P) with V = diag(s): s_g (1 - 2/n) + sum(s)/n^2
  exp_se <- sqrt(s * (1 - 2 / n1) + sum(s) / n1^2)
  o <- match(rownames(th1), res$blues$Genotype)
  expect_equal(res$blues$se.T1[o], exp_se, tolerance = 1e-10)
})

test_that("a missing BLUE drops that genotype, and its vcov row is never used", {
  f <- full1
  r <- which(f$pvals$Genotype == "G03" & f$pvals$Treatment == "T1")
  f$pvals$predicted.value[r] <- NA
  f$vcov[r, ] <- NA
  f$vcov[, r] <- NA
  res <- run1(full = f)
  expect_false("G03" %in% res$blues$Genotype)
  expect_equal(nrow(res$blues), n1 - 1L)
  keep <- rownames(th1) != "G03"
  b    <- fuller_1(th1[keep, "T0"], th1[keep, "T1"], Sig1)$beta
  expect_equal(res$beta$T1$T0, b, tolerance = 1e-10)
})

test_that("by = 'Site:Block': composite groups predicted with both factors", {
  g <- two_sites()
  full <- make_full_pred(g)
  full$pvals$Block <- factor(ifelse(as.integer(full$pvals$Genotype) %% 2 == 0,
                                    "B1", "B2"))
  log <- new.env()
  local_mocked_bindings(predict = mock_predict(full, log), .package = "biomAid")
  res <- fixedRegress(mock_asreml(), term = "Treatment:Site:Block:Genotype",
                      by = "Site:Block", levs = levs3, min_obs = 5L)
  expect_setequal(unique(res$blues[["Site:Block"]]),
                  c("S1:B1", "S1:B2", "S2:B1", "S2:B2"))
  lv <- lapply(log$calls[-1], `[[`, "levels")
  expect_true(all(vapply(lv, function(l) setequal(names(l), c("Site", "Block")),
                         logical(1L))))
})


# ===========================================================================
# G. Edge cases
# ===========================================================================

test_that("warns and skips when common genotypes < explicit min_obs", {
  th_s <- make_th(4L, c("T0", "T1"), seed = 9L)
  f    <- make_full_pred(list(list(th = th_s, C = homo_C(Sig1, 4L))))
  expect_warning(run1(full = f, min_obs = 5L), "common genotypes")
})

test_that("default min_obs = max(5, 2*(max_a+1)) skips a 4-genotype group", {
  th_s <- make_th(4L, c("T0", "T1"), seed = 10L)
  f    <- make_full_pred(list(list(th = th_s, C = homo_C(Sig1, 4L))))
  expect_warning(run1(full = f), "common genotypes")
})

test_that("warns when df < 3 for a level in a group", {
  lv4 <- c("A", "B", "C", "D")
  th4 <- make_th(6L, lv4, seed = 202L)
  f   <- make_full_pred(list(list(th = th4,
                                  C = homo_C(diag(0.1, 4), 6L))))
  local_mocked_bindings(predict = mock_predict(f), .package = "biomAid")
  expect_warning(
    fixedRegress(mock_asreml(), term = "Treatment:Genotype", levs = lv4,
                 type = "sequential", min_obs = 6L),
    "df"
  )
})

test_that("OLS with a constant baseline: warns 'regression failed' and continues", {
  th_c <- th1
  th_c[, "T0"] <- 100
  f <- make_full_pred(list(list(th = th_c, C = homo_C(Sig1, n1))))
  expect_warning(res <- run1(full = f, method = "ols"), "regression failed")
  expect_true(all(is.na(res$blues$adj.T1)))
})

test_that("Fuller with a constant baseline is still defined", {
  th_c <- th1
  th_c[, "T0"] <- 100
  f <- make_full_pred(list(list(th = th_c, C = homo_C(Sig1, n1))))
  res <- suppressWarnings(run1(full = f))
  expect_true(is.finite(res$beta$T1$T0))
  expect_lt(res$kfac[1, "T1"], 1)
})

test_that("warns when the estimated spread of the true index is not positive", {
  set.seed(12L)
  x <- rnorm(n1, 100, 2)
  th_p <- cbind(T0 = x, T1 = 50 + 0.5 * x + rnorm(n1, 0, 0.01))
  rownames(th_p) <- sprintf("G%02d", seq_len(n1))
  f <- make_full_pred(list(list(th = th_p, C = homo_C(Sig1, n1))))
  expect_warning(res <- run1(full = f, method = "ols"), "All / T1")
  expect_lt(res$sigmat[1, "T1"], 0)
})

test_that("non-positive spreads in several groups give one warning", {
  set.seed(13L)
  mk <- function(site) {
    x <- rnorm(15L, 100, 2)
    th <- cbind(T0 = x, T1 = 0.5 * x + rnorm(15L, 0, 0.01))
    rownames(th) <- sprintf("G%02d", 1:15)
    list(th = th, C = homo_C(Sig1, 15L), site = site)
  }
  local_mocked_bindings(
    predict = mock_predict(make_full_pred(list(mk("S1"), mk("S2")))),
    .package = "biomAid")
  w <- character(0)
  withCallingHandlers(
    fixedRegress(mock_asreml(), term = "Treatment:Site:Genotype", by = "Site",
                 levs = c("T0", "T1")),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    })
  expect_length(w, 1L)
  expect_match(w, "S1 / T1, S2 / T1")
})


# ===========================================================================
# H. Output structure
# ===========================================================================

test_that("returns the documented elements", {
  res <- run1()
  expect_named(res, c("blues", "beta", "sigmat", "Gmat", "TGmat", "lambda",
                      "kfac", "reliability", "cond_list", "type", "method",
                      "alpha"))
  expect_s3_class(res$blues, "data.frame")
  expect_equal(res$type, "baseline")
  expect_equal(res$alpha, 1)
})

test_that("blues has group, genotype, BLUE, adj, se and HSD columns", {
  res <- run3()
  expect_equal(names(res$blues),
               c("Group", "Genotype", levs3, "adj.T1", "adj.T2",
                 "se.T1", "se.T2", "HSD.T1", "HSD.T2"))
  expect_true(all(res$blues$Group == "All"))
})

test_that("indices are centred within group", {
  res <- run3()
  expect_equal(sum(res$blues$adj.T1), 0, tolerance = 1e-8)
  expect_equal(sum(res$blues$adj.T2), 0, tolerance = 1e-8)
})

test_that("matrices are groups x conditioned levels; reliability groups x levs", {
  g <- two_sites()
  local_mocked_bindings(predict = mock_predict(make_full_pred(g)),
                        .package = "biomAid")
  res <- fixedRegress(mock_asreml(), term = "Treatment:Site:Genotype",
                      by = "Site", levs = levs3)
  for (m in c("sigmat", "lambda", "kfac"))
    expect_equal(dimnames(res[[m]]), list(c("S1", "S2"), c("T1", "T2")))
  expect_equal(dimnames(res$reliability), list(c("S1", "S2"), levs3))
  expect_named(res$beta, c("T1", "T2"))
  expect_true(all(!is.na(res$beta$T1$T0)))
})
