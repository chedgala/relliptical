# Internal validation and DGF helper routines for relliptical

.valid_dists <- c("Normal", "t", "Laplace", "PE", "PVII", "Slash", "CN")

.validate_mcmc <- function(n, burn.in, thinning, min_n = 1L) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n %% 1 != 0 || n < min_n || n > .Machine$integer.max) {
    stop(sprintf("n must be an integer >= %d", min_n), call. = FALSE)
  }
  if (!is.numeric(burn.in) || length(burn.in) != 1L || !is.finite(burn.in) || burn.in %% 1 != 0 || burn.in < 0 || burn.in > .Machine$integer.max) {
    stop("burn.in must be a non-negative integer", call. = FALSE)
  }
  if (!is.numeric(thinning) || length(thinning) != 1L || !is.finite(thinning) || thinning %% 1 != 0 || thinning < 1 || thinning > .Machine$integer.max) {
    stop("thinning must be a positive integer", call. = FALSE)
  }
  list(n = as.integer(n), burn.in = as.integer(burn.in), thinning = as.integer(thinning))
}

.is_pos_def_sym <- function(Sigma, tol = 1e-8) {
  if (!is.matrix(Sigma) || !is.numeric(Sigma)) return(list(ok = FALSE, msg = "Sigma must be a numeric matrix"))
  if (nrow(Sigma) != ncol(Sigma)) return(list(ok = FALSE, msg = "Sigma must be a square symmetrical real positive-definite matrix"))
  if (any(!is.finite(Sigma))) return(list(ok = FALSE, msg = "Sigma is not specified or contains NA/Inf"))
  scale_s <- max(1, max(abs(Sigma)))
  if (max(abs(Sigma - t(Sigma))) > tol * scale_s) {
    return(list(ok = FALSE, msg = "Sigma must be a square symmetrical real positive-definite matrix"))
  }
  Sigma_sym <- 0.5 * (Sigma + t(Sigma))
  ok_pd <- tryCatch({
    chol(Sigma_sym)
    TRUE
  }, error = function(e) FALSE)
  if (!ok_pd) {
    return(list(ok = FALSE, msg = "Sigma must be a real positive-definite matrix"))
  }
  list(ok = TRUE, Sigma = Sigma_sym)
}

.validate_ellip_args <- function(mu, Sigma, lower, upper) {
  if (!(is.vector(lower) || is.matrix(lower)) || !is.numeric(lower) || anyNA(lower)) {
    stop("lower is not specified or contains NA", call. = FALSE)
  }
  if (!(is.vector(upper) || is.matrix(upper)) || !is.numeric(upper) || anyNA(upper)) {
    stop("upper is not specified or contains NA", call. = FALSE)
  }
  if (ncol(as.matrix(lower)) > 1L || ncol(as.matrix(upper)) > 1L) {
    stop("lower and upper must have just one column", call. = FALSE)
  }
  lower <- as.numeric(lower)
  upper <- as.numeric(upper)
  p <- length(lower)
  if (p < 1L) stop("lower must have length >= 1", call. = FALSE)
  if (length(upper) != p) stop("lower bound must have same dimension than upper", call. = FALSE)
  if (!all(lower < upper)) stop("lower must be smaller than upper", call. = FALSE)

  if (!(is.vector(mu) || is.matrix(mu)) || !is.numeric(mu) || any(!is.finite(mu))) {
    stop("mu is not a numeric vector or contains NA/Inf", call. = FALSE)
  }
  if (ncol(as.matrix(mu)) > 1L) stop("mu must have just one column", call. = FALSE)
  mu <- as.numeric(mu)
  if (length(mu) != p) stop("lower bound must have same dimension than mu", call. = FALSE)

  if (!is.numeric(Sigma) || any(!is.finite(Sigma))) {
    stop("Sigma is not specified or contains NA/Inf", call. = FALSE)
  }
  if (!is.matrix(Sigma)) Sigma <- as.matrix(Sigma)

  if (p == 1L) {
    if (length(Sigma) != 1L) stop("Unconformable dimensions between mu and Sigma", call. = FALSE)
    if (Sigma[1L, 1L] <= 0) stop("Sigma must be a positive real number", call. = FALSE)
    Sigma <- matrix(as.numeric(Sigma[1L, 1L]), 1L, 1L)
  } else {
    if (ncol(Sigma) != p || nrow(Sigma) != p) {
      stop("Unconformable dimensions between mu and Sigma", call. = FALSE)
    }
    chk <- .is_pos_def_sym(Sigma)
    if (!chk$ok) stop(chk$msg, call. = FALSE)
    Sigma <- chk$Sigma
  }

  list(p = p, mu = mu, Sigma = Sigma, lower = lower, upper = upper)
}

.validate_dist_nu <- function(dist, nu, p) {
  if (is.null(dist) || !is.character(dist) || length(dist) != 1L || is.na(dist) || !(dist %in% .valid_dists)) {
    stop("The dist values are `Normal`, `t`, `Laplace`, `PE`, `PVII`, `Slash`, and `CN`", call. = FALSE)
  }
  if (dist == "t") {
    if (!is.numeric(nu) || length(nu) != 1L || !is.finite(nu) || nu <= 0) {
      stop("Degrees of freedom (nu) must be a positive number", call. = FALSE)
    }
  } else if (dist == "PE") {
    if (!is.numeric(nu) || length(nu) != 1L || !is.finite(nu) || nu <= 0) {
      stop("Kurtosis parameter (nu) must be a positive number", call. = FALSE)
    }
  } else if (dist == "Slash") {
    if (!is.numeric(nu) || length(nu) != 1L || !is.finite(nu) || nu <= 0) {
      stop("Degrees of freedom (nu) must be a positive number", call. = FALSE)
    }
  } else if (dist == "PVII") {
    if (!is.numeric(nu) || length(nu) != 2L || any(!is.finite(nu))) {
      stop("The vector of parameters nu must be of length 2 for the PVII case", call. = FALSE)
    }
    if (nu[1L] <= p / 2 || nu[2L] <= 0) {
      stop("The first element of nu must be greater than p/2 and the second element must be positive", call. = FALSE)
    }
  } else if (dist == "CN") {
    if (!is.numeric(nu) || length(nu) != 2L || any(!is.finite(nu))) {
      stop("The vector of parameters nu must be of length 2 for the CN case", call. = FALSE)
    }
    if (!all(nu > 0 & nu < 1)) {
      stop("The values of nu must be between 0 and 1", call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Pure-R replacement for FuzzyNumbers.Ext.2::is.decreasing()
# Handles singular-at-zero DGFs (e.g., Kotz) gracefully
.is_decreasing <- function(fun, lower, upper, n_grid = 200L, tol = 1e-10) {
  if (!is.function(fun) || !is.finite(lower) || !is.finite(upper) || !(lower < upper)) {
    return(FALSE)
  }
  start <- lower
  if (start == 0) {
    v0 <- try(as.numeric(fun(0)), silent = TRUE)
    if (inherits(v0, "try-error") || length(v0) != 1L || !is.finite(v0)) {
      start <- max(1e-6, (upper - lower) * 1e-4)
    }
  }
  grid <- seq(start, upper, length.out = n_grid)
  vals <- try(vapply(grid, function(t) as.numeric(fun(t)), numeric(1L)), silent = TRUE)
  if (inherits(vals, "try-error") || any(!is.finite(vals))) {
    return(FALSE)
  }
  if (any(vals < 0)) return(FALSE)
  diffs <- diff(vals)
  scale_v <- pmax(1, abs(vals[-length(vals)]))
  all(diffs <= tol * scale_v) && any(diffs < 0)
}

.validate_gfun <- function(gFun, ginvFun, p) {
  quant <- stats::qchisq(0.999, df = p)
  if (!.is_decreasing(gFun, lower = 0, upper = quant)) {
    stop("gFun must be a non-negative decreasing function", call. = FALSE)
  }
  g_quant <- try(as.numeric(gFun(quant)), silent = TRUE)
  if (inherits(g_quant, "try-error") || length(g_quant) != 1L || !is.finite(g_quant) || g_quant < 0) {
    stop("gFun must be a non-negative decreasing function", call. = FALSE)
  }
  if (!is.null(ginvFun)) {
    if (!is.function(ginvFun)) {
      stop("ginvFun must be a function", call. = FALSE)
    }
    seque <- seq(max(0.1, 0.05 * quant), max(1.0, quant), length.out = 20L)
    g_seq <- try(vapply(seque, function(t) as.numeric(gFun(t)), numeric(1L)), silent = TRUE)
    if (inherits(g_seq, "try-error")) stop("gFun failed during validation", call. = FALSE)
    ok <- is.finite(g_seq) & g_seq > 0
    if (any(ok)) {
      ginv_seq <- try(vapply(g_seq[ok], function(y) as.numeric(ginvFun(y)), numeric(1L)), silent = TRUE)
      if (inherits(ginv_seq, "try-error") || any(!is.finite(ginv_seq))) {
        stop("ginvFun is not the inverse of gFun", call. = FALSE)
      }
      if (!all(abs(ginv_seq - seque[ok]) < 1e-8 * pmax(1, seque[ok]))) {
        stop("ginvFun is not the inverse of gFun", call. = FALSE)
      }
      if (sum(ok) >= 2L && any(diff(ginv_seq[order(g_seq[ok])]) > 1e-8 * pmax(1, seque[ok][order(g_seq[ok])][-sum(ok)]))) {
        stop("ginvFun must be a decreasing function", call. = FALSE)
      }
    }
  }
  invisible(list(gFun = gFun, ginvFun = ginvFun))
}

.r_to_yacas <- function(s) {
  s <- gsub("\\bexp\\s*\\(",  "Exp(",    s, ignore.case = TRUE)
  s <- gsub("\\blog\\s*\\(",  "Ln(",     s, ignore.case = TRUE)
  s <- gsub("\\blog10\\s*\\(","Log10(",  s, ignore.case = TRUE)
  s <- gsub("\\blog2\\s*\\(", "Log2(",   s, ignore.case = TRUE)
  s <- gsub("\\bsqrt\\s*\\(", "Sqrt(",   s, ignore.case = TRUE)
  s <- gsub("\\babs\\s*\\(",  "Abs(",    s, ignore.case = TRUE)
  s <- gsub("\\bsin\\s*\\(",  "Sin(",    s, ignore.case = TRUE)
  s <- gsub("\\bcos\\s*\\(",  "Cos(",    s, ignore.case = TRUE)
  s <- gsub("\\btan\\s*\\(",  "Tan(",    s, ignore.case = TRUE)
  s <- gsub("\\basin\\s*\\(", "ArcSin(", s, ignore.case = TRUE)
  s <- gsub("\\bacos\\s*\\(", "ArcCos(", s, ignore.case = TRUE)
  s <- gsub("\\batan\\s*\\(", "ArcTan(", s, ignore.case = TRUE)
  s
}

.yacas_to_r <- function(s) {
  s <- gsub("\\bExp\\s*\\(",    "exp(",   s, ignore.case = TRUE)
  s <- gsub("\\bLn\\s*\\(",     "log(",   s, ignore.case = TRUE)
  s <- gsub("\\bLog10\\s*\\(",  "log10(", s, ignore.case = TRUE)
  s <- gsub("\\bLog2\\s*\\(",   "log2(",  s, ignore.case = TRUE)
  s <- gsub("\\bSqrt\\s*\\(",   "sqrt(",  s, ignore.case = TRUE)
  s <- gsub("\\bAbs\\s*\\(",    "abs(",   s, ignore.case = TRUE)
  s <- gsub("\\bSin\\s*\\(",    "sin(",   s, ignore.case = TRUE)
  s <- gsub("\\bCos\\s*\\(",    "cos(",   s, ignore.case = TRUE)
  s <- gsub("\\bTan\\s*\\(",    "tan(",   s, ignore.case = TRUE)
  s <- gsub("\\bArcSin\\s*\\(", "asin(",  s, ignore.case = TRUE)
  s <- gsub("\\bArcCos\\s*\\(", "acos(",  s, ignore.case = TRUE)
  s <- gsub("\\bArcTan\\s*\\(", "atan(",  s, ignore.case = TRUE)
  s
}

# Build validated gFun (and optional symbolic ginvFun via Ryacas if installed)
# Falls back cleanly to ginvFun = NULL (C++ bracketed Brent inversion) when Ryacas
# is unavailable or cannot invert expr symbolically.
.resolve_expr_dgf <- function(expr, p) {
  if (!is.character(expr) || length(expr) != 1L || is.na(expr) || !nzchar(trimws(expr))) {
    stop("expr must be a non-empty character string", call. = FALSE)
  }
  expr_t <- gsub("\\<[xywz]\\>", "t", expr)
  parsed <- try(parse(text = expr_t), silent = TRUE)
  if (inherits(parsed, "try-error")) {
    stop("expr could not be parsed as a valid R expression", call. = FALSE)
  }
  g_env <- new.env(parent = baseenv())
  g_fun2 <- function(t) {
    eval(parsed, envir = list(t = t), enclos = g_env)
  }
  quant <- stats::qchisq(0.999, df = p)
  res <- try(as.numeric(g_fun2(quant)), silent = TRUE)
  if (inherits(res, "try-error") || length(res) != 1L || !is.finite(res) || res < 0) {
    stop("expr must be a non-negative decreasing function depending only on t", call. = FALSE)
  }
  if (!.is_decreasing(g_fun2, lower = 0, upper = quant)) {
    stop("expr must be a non-negative decreasing function", call. = FALSE)
  }

  g_inv2 <- NULL
  if (requireNamespace("Ryacas", quietly = TRUE)) {
    sol_raw <- try(Ryacas::yac(paste0("Solve(", .r_to_yacas(expr_t), " == y, t)")), silent = TRUE)
    if (!inherits(sol_raw, "try-error") && is.character(sol_raw) && nzchar(sol_raw)) {
      cleaned <- gsub("^\\{|\\}$", "", trimws(sol_raw))
      parts <- strsplit(cleaned, ",")[[1L]]
      t_test <- seq(max(0.1, 0.05 * quant), max(1.0, quant), length.out = 10L)
      g_test <- vapply(t_test, function(t) as.numeric(g_fun2(t)), numeric(1L))
      ok <- is.finite(g_test) & g_test > 0
      if (any(ok)) {
        for (pt in parts) {
          if (!grepl("==", pt, fixed = TRUE)) next
          rhs <- trimws(strsplit(pt, "==", fixed = TRUE)[[1L]][2L])
          rhs_r <- .yacas_to_r(rhs)
          rhs_parsed <- try(parse(text = rhs_r), silent = TRUE)
          if (inherits(rhs_parsed, "try-error")) next
          cand_fun <- function(y) {
            eval(rhs_parsed, envir = list(y = y), enclos = g_env)
          }
          inv_vals <- try(suppressWarnings(vapply(g_test[ok], function(y) as.numeric(cand_fun(y)), numeric(1L))),
                          silent = TRUE)
          if (!inherits(inv_vals, "try-error") &&
              all(is.finite(inv_vals)) &&
              all(abs(inv_vals - t_test[ok]) < 1e-6 * pmax(1, t_test[ok]))) {
            g_inv2 <- cand_fun
            break
          }
        }
      }
    }
  }

  list(gFun = g_fun2, ginvFun = g_inv2)
}
