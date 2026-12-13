# Source: Calonico, Cattaneo, Farrell and Titiunik, rdrobust 4.1.3
# (2026-12-07), https://cran.r-project.org/src/contrib/rdrobust_4.1.3.tar.gz
# Upstream repository: https://github.com/rdpackages/rdrobust
# The upstream code is released under GPL-3.
# Reconfirm licensing compatibility with the rest of PLRD before merging.
#
# The helper definitions below are copied verbatim from upstream R/functions.R.
# The wrapper retains the indicated verbatim blocks of R/rdbwselect.R, fixes its
# default sharp-RD settings, and returns only the MSERD cubic-pilot window d_bw_d.
# Upstream helper names are confined to this closure.
rdrobust_d_bw <- local({
  ginv <- MASS::ginv

# Verbatim: R/functions.R, lines 142-151.
.rdrobust_vander <- function(u, p) {
  # Q1: build the Vandermonde matrix [1, u, u^2, ..., u^p] by successive
  # multiplication. 3-5x faster than outer(u, 0:p, `^`) for small p; same
  # allocation cost. Called from rdrobust_bw + rdrobust.R hot paths.
  n <- length(u)
  if (p < 1) return(matrix(1, n, 1))
  out <- matrix(1, n, p + 1)
  for (j in 2:(p + 1)) out[, j] <- out[, j - 1] * u
  out
}

# Verbatim: R/functions.R, lines 153-165.
.rdrobust_cluster_idx <- function(C) {
  if (is.factor(C)) return(split(seq_along(C), C))
  n <- length(C)
  if (n == 0) return(list())
  ord <- order(C)
  C_s <- C[ord]
  chg <- c(TRUE, C_s[-1L] != C_s[-n])
  brk <- c(which(chg), n + 1L)
  g <- length(brk) - 1L
  out <- vector("list", g)
  for (i in seq_len(g)) out[[i]] <- ord[brk[i]:(brk[i + 1L] - 1L)]
  out
}

# Verbatim: R/functions.R, lines 189-199.
qrXXinv = function(x, ..., allow_singular = TRUE) {
  G <- crossprod(x)
  R <- try(chol(G), silent = TRUE)
  if (inherits(R, "try-error")) {
    if (!allow_singular) {
      stop("Polynomial fit is singular or numerically ill-conditioned; check the running-variable support and bandwidths.")
    }
    return(ginv(G))
  }
  chol2inv(R)
}

# Verbatim: R/functions.R, lines 201-211.
rdrobust_kweight = function(X, c,  h,  kernel){
  u = (X-c)/h
  if (kernel %in% c("epanechnikov", "epa")) {
    w = (0.75*(1-u^2)*(abs(u)<=1))/h
  } else if (kernel %in% c("uniform", "uni")) {
    w = (0.5*(abs(u)<=1))/h
  } else {
    w = ((1-abs(u))*(abs(u)<=1))/h
  }
  return(w)	
}

# Verbatim: R/functions.R, lines 213-277.
rdrobust_res = function(X, y, T, Z, m, hii, vce, matches, dups, dupsid, d, crv3=FALSE, crv2=FALSE, has_cluster=FALSE) {
  n = length(y)
  dT=dZ=0
  if (!is.null(T)) dT = 1
  if (!is.null(Z)) dZ = ncol(Z)
  res = matrix(NA,n,1+dT+dZ)

  if (vce=="nn") {
    nn_tol_eps = sqrt(.Machine$double.eps)
    for (pos in 1:n) {
      rpos = dups[pos] - dupsid[pos]
      lpos = dupsid[pos] - 1
      while (lpos+rpos < min(c(matches,n-1))) {
        if (pos-lpos-1 <= 0) rpos = rpos + dups[pos+rpos+1]
        else if (pos+rpos+1>n) lpos = lpos + dups[pos-lpos-1]
        else {
          dleft  = X[pos] - X[pos-lpos-1]
          dright = X[pos+rpos+1] - X[pos]
          nn_tol = max(dleft, dright) * nn_tol_eps
          if      (dleft - dright >  nn_tol) rpos = rpos + dups[pos+rpos+1]
          else if (dright - dleft >  nn_tol) lpos = lpos + dups[pos-lpos-1]
          else {
            rpos = rpos + dups[pos+rpos+1]
            lpos = lpos + dups[pos-lpos-1]
          }
        }
      }
      ind_J = max(c(0,(pos-lpos))):min(c(n,(pos+rpos)))
      y_J   = sum(y[ind_J])-y[pos]
      Ji = length(ind_J)-1
      res[pos,1] = sqrt(Ji/(Ji+1))*(y[pos] - y_J/Ji)
      if (!is.null(T)) {
        T_J = sum(T[ind_J])-T[pos]
        res[pos,2] = sqrt(Ji/(Ji+1))*(T[pos] - T_J/Ji)
      }
      if (!is.null(Z)) {
        for (i in 1:dZ) {
          Z_J = sum(Z[ind_J,i])-Z[pos,i]
          res[pos,1+dT+i] = sqrt(Ji/(Ji+1))*(Z[pos,i] - Z_J/Ji)
        }
      }
    }
  }
  else if (crv3 | crv2) {
    # CRV2/CRV3 mode: return raw (unweighted) residuals.
    # Cluster-level hat-matrix adjustment is handled in rdrobust_vce.
    res[,1] = y - m[,1]
    if (dT==1) res[,2] = T - m[,2]
    if (dZ>0) {
      for (i in 1:dZ) {
        res[,1+dT+i] = Z[,i] - m[,1+dT+i]
      }
    }
  }
  else {
    if (vce=="hc0") w = 1
    else if (vce=="hc1") w = if (has_cluster) 1 else sqrt(n/(n-d))
    else if (vce=="hc2") w = sqrt(1/pmax(1-hii, 1e-8))
    else                 w =      1/pmax(1-hii, 1e-8)
    res[,1] = w*(y-m[,1])
    if (dT==1) res[,2] = w*(T-m[,2])
    if (dZ>0) res[,(2+dT):(1+dT+dZ)] = w*(Z-m[,(2+dT):(1+dT+dZ)])
  }
  return(res)
}

# Verbatim: R/functions.R, lines 280-447.
rdrobust_bw = function(Y, X, T, Z, C, W, c, o, nu, o_B, h_V, h_B, scale, vce, nnmatch, kernel, dups, dupsid, covs_drop_coll, ginv.tol, vcache = NULL){
  # T1 (2026-05-12): the V-fit depends only on (o, nu) when h_V is held
  # fixed across calls on the same side. Callers (rdbwselect.R and
  # rdrobust.R) pass a per-side environment via `vcache` to share results
  # across the 6-18 pilot calls per rdrobust invocation. The B-fit
  # below still runs each call (its h_B differs per stage).
  dT = dZ = dC = 0
  # Returned when a pilot fit is not identified; rdrobust_bw_guard() reports it.
  nan_out = list(V=NaN, B=NaN, R=NaN, rate=1/(2*o+3))
  crv3 = (vce=="crv3") & !is.null(C)
  crv2 = (vce=="crv2") & !is.null(C)
  key <- paste0(o, "_", nu)
  hit <- !is.null(vcache) && exists(key, envir = vcache, inherits = FALSE)
  if (hit) {
    cached <- get(key, envir = vcache, inherits = FALSE)
    V_V    <- cached$V_V
    BConst <- cached$BConst
    s      <- cached$s
    if (!is.null(T)) dT <- 1
    if (!is.null(Z)) dZ <- ncol(Z)
    if (!is.finite(V_V)) return(nan_out)
  } else {
  w = rdrobust_kweight(X, c, h_V, kernel)
  if (!is.null(W)) w = W*w

  ind_V = w> 0; eY = Y[ind_V];eX = X[ind_V];eW = w[ind_V]
  n_V = sum(ind_V)
  D_V = eY
  # A pilot with fewer distinct x than coefficients is not identified. It used
  # to go through ginv() and return a bandwidth from an arbitrary fit (Stata's
  # cholinv() gives missing, Python's Cholesky raised). Counting distinct
  # values, rather than testing the factorization, gives the same answer on
  # every platform and in every language.
  if (length(unique(eX)) < o + 1) {
    if (!is.null(vcache)) assign(key, list(V_V=NaN, BConst=NaN, s=1), envir = vcache, inherits = FALSE)
    return(nan_out)
  }
  R_V = .rdrobust_vander(as.numeric(eX - c), o)
  invG_V = qrXXinv(R_V*sqrt(eW))
  s = 1
  eT=eC=eZ=NULL
  if (!is.null(T)) {
    dT = 1
    eT = T[ind_V]
    D_V = cbind(D_V,eT)
  }
  if (!is.null(Z)) {
    dZ = ncol(Z)
    eZ = Z[ind_V,,drop=FALSE]
    D_V = cbind(D_V,eZ)
    U = crossprod(R_V*eW,D_V)
    ZWD  = crossprod(eZ*eW,D_V)
    colsZ = (2+dT):max(c(2+dT+dZ-1,(2+dT)))
    UiGU =  crossprod(matrix(U[,colsZ],nrow=o+1),invG_V%*%U)
    ZWZ = ZWD[,colsZ] - UiGU[,colsZ]
    ZWY = ZWD[,1:(1+dT)] - UiGU[,1:(1+dT)]
    if (covs_drop_coll==1) {
      gamma = ginv(ZWZ, tol=ginv.tol)%*%ZWY
      }
    else {
      gamma = chol2inv(chol(ZWZ))%*%ZWY
    }
    s = c(1 , -gamma[,1])
  }
  if (!is.null(C)) {
    dC = 1
    eC =  C[ind_V]
  }
  beta_V = invG_V%*%crossprod(R_V*eW,D_V)
  if (is.null(Z) & !is.null(T)) {
    tau_Y = c(factorial(nu)*beta_V[nu+1,1])
    tau_T = c(factorial(nu)*beta_V[nu+1,2])
    s = c(1/tau_T , -(tau_Y/tau_T^2))
  }
  if (!is.null(Z) & !is.null(T)) {
    s_T = c(1 , -gamma[,2])
    tau_Y = c(factorial(nu)*t(s)%*%  c(beta_V[nu+1,1],beta_V[nu+1,colsZ]))
    tau_T = c(factorial(nu)*t(s_T)%*%c(beta_V[nu+1,2],beta_V[nu+1,colsZ]))
    s = c(1/tau_T , -(tau_Y/tau_T^2) , -(1/tau_T)*gamma[,1] + (tau_Y/tau_T^2)*gamma[,2])
  }
  dups_V=dupsid_V=predicts_V=hii=0

  if (vce=="nn") {
    dups_V   = dups[ind_V]
    dupsid_V = dupsid[ind_V]
  }

  if ((vce=="hc0" | vce=="hc1" | vce=="hc2" | vce=="hc3") & !crv3) {
    predicts_V = R_V%*%beta_V
    if (vce=="hc2" | vce=="hc3") {
      hii = rowSums((R_V%*%invG_V)*(R_V*eW))
    }
  } else if (crv3 | crv2) {
    predicts_V = R_V%*%beta_V
  }

        sqrtRX_V  = if (crv3 | crv2) R_V * sqrt(eW) else NULL
        invG_V_c  = if (crv3 | crv2) invG_V else NULL
        res_V = rdrobust_res(eX, eY, eT, eZ, predicts_V, hii, vce, nnmatch, dups_V, dupsid_V, o+1, crv3=crv3, crv2=crv2, has_cluster=!is.null(C))
        aux = rdrobust_vce(dT+dZ, s, R_V*eW, res_V, eC, invG=invG_V_c, sqrtRX=sqrtRX_V, crv2=crv2)
        V_V = (invG_V%*%aux%*%invG_V)[nu+1,nu+1]
        v = crossprod(R_V*eW,((eX-c)/h_V)^(o+1))
        Hp = 0
        for (j in 1:(o+1)) Hp[j] = h_V^((j-1))
        BConst = (Hp*(invG_V%*%v))[nu+1]
        if (!is.null(vcache)) {
          assign(key, list(V_V=V_V, BConst=BConst, s=s),
                 envir = vcache, inherits = FALSE)
        }
  }
        
        # An undefined pilot from the previous stage, or a window with fewer
        # distinct x than coefficients, used to crash below in svd() or in the
        # NN loop. Pass it on as NaN so rdrobust_bw_guard() reports it.
        if (!is.finite(h_B) || h_B <= 0) {
          return(nan_out)
        }
        w = rdrobust_kweight(X, c, h_B, kernel)
        if (!is.null(W)) w = W*w
        ind = w> 0 
        n_B = sum(ind)
        if (length(unique(X[ind])) < o_B + 1) return(nan_out)
        eY = Y[ind];eX = X[ind];eW = w[ind]
        D_B = eY
        R_B = .rdrobust_vander(as.numeric(eX - c), o_B)
        invG_B = qrXXinv(R_B*sqrt(eW))
        eT=eC=eZ=NULL
        if (!is.null(T)) {
          eT = T[ind]
          D_B = cbind(D_B,eT)
        }
        if (!is.null(Z)) {
          eZ = Z[ind,,drop=FALSE]
          D_B = cbind(D_B,eZ)
        }
        if (!is.null(C)) {
          eC=C[ind]
        }	
        beta_B = invG_B%*%crossprod(R_B*eW,D_B)	
        BWreg=0
        if (scale>0) {
        e_B = matrix(0,(o_B+1),1); e_B[o+2]=1
        dups_B=dupsid_B=hii=predicts_B=0
        if (vce=="nn") {
          dups_B   = dups[ind]
          dupsid_B = dupsid[ind]
        }
        if ((vce=="hc0" | vce=="hc1" | vce=="hc2" | vce=="hc3") & !crv3) {
          predicts_B = R_B%*%beta_B
          if (vce=="hc2" | vce=="hc3") {
            hii = rowSums((R_B%*%invG_B)*(R_B*eW))
          }
        } else if (crv3 | crv2) {
          predicts_B = R_B%*%beta_B
        }
        sqrtRX_B = if (crv3 | crv2) R_B * sqrt(eW) else NULL
        invG_B_c = if (crv3 | crv2) invG_B else NULL
        res_B = rdrobust_res(eX, eY, eT, eZ, predicts_B, hii, vce, nnmatch, dups_B, dupsid_B, o_B+1, crv3=crv3, crv2=crv2, has_cluster=!is.null(C))
        V_B = (invG_B%*%rdrobust_vce(dT+dZ, s, R_B*eW, res_B, eC, invG=invG_B_c, sqrtRX=sqrtRX_B, crv2=crv2)%*%invG_B)[o+2,o+2]
		BWreg = 3*BConst^2*V_B
	}
	B =  sqrt(2*(o+1-nu))*BConst%*%(t(s)%*%(beta_B[o+2,]))
	V = (2*nu+1)*h_V^(2*nu+1)*V_V
	R = scale*(2*(o+1-nu))*BWreg
	rate = 1/(2*o+3)
  output = list(V=V,B=B,R=R,rate=rate)
  return(output)
}

# Verbatim: R/functions.R, lines 449-678.
rdrobust_vce = function(d, s, RX, res, C, invG=NULL, sqrtRX=NULL, crv2=FALSE,
                        k_override=NULL, cluster_idx=NULL) {
  # k_override: when supplied, overrides the (n-1)/(n-k) df correction's k
  # for CR1. Used when RX is a "score-like" matrix (e.g. Q_q) whose ncol is
  # smaller than the effective number of regressors estimated. Without it,
  # CR1 at h!=b under cluster used k=p+1 from ncol(Q_q), inconsistent with
  # the q-regression direct path at h=b which uses k=q+1.
  # cluster_idx: optional precomputed output of .rdrobust_cluster_idx(C);
  # callers that invoke rdrobust_vce multiple times with the same C should
  # compute it once and pass it through (T3 optimization, 2026-05-12).
  # Note: k is the matrix dimension; k_df is what enters the df correction.
  k    = ncol(as.matrix(RX))
  k_df = if (is.null(k_override)) k else k_override
  M = matrix(0,k,k)
  crv3_mode = !is.null(invG) && !is.null(C) && !crv2
  crv2_mode = !is.null(invG) && !is.null(C) &&  crv2

  if (is.null(C)) {
    w = 1
    if (d==0){
      M  = crossprod(c(res)*RX)
    }
    else {
      # T4: Σᵢⱼ sᵢsⱼ rᵢrⱼ factors as (Σₗ sₗ rₗ)². One weighted
      # crossprod instead of an (d+1)² R loop. With r_comb = res %*% s,
      # crossprod(RX * r_comb) returns Σₙ r_comb[n]² · RX[n,]ᵀ RX[n,].
      r_comb <- as.vector(res %*% s)
      M = crossprod(c(r_comb) * RX)
    }
  }
  else if (crv3_mode) {
    # CRV3: cluster-level hat-matrix adjustment (Pustejovsky & Tipton 2018).
    #
    # By the Sherman-Morrison-Woodbury identity:
    #   A_g = (I_{n_g} - sqrtRX_g %*% invG %*% t(sqrtRX_g))^{-1}
    #       = I + sqrtRX_g %*% (G - L_g)^{-1} %*% t(sqrtRX_g)
    # where G = solve(invG) and L_g = crossprod(sqrtRX_g).
    #
    # The cluster score collapses to a k-vector without forming A_g:
    #   u_g     = t(sqrtRX_g) %*% sqrte_g          (k x 1)
    #   score_g = u_g + L_g %*% solve(G - L_g) %*% u_g
    #           = (I_k + L_g %*% M_g) %*% u_g       (k x 1)
    #
    # This is O(k^3) per cluster rather than O(n_g^3).
    #
    # For V_rb (sqrtRX=NULL, RX=Q_q used as approximate hat design):
    # same formula but without sqrt-weight scaling; fallback to M_g=0 (CR1)
    # when G - L_g is near-singular.
    if (is.null(cluster_idx)) cluster_idx = .rdrobust_cluster_idx(C)
    g = length(cluster_idx)
    w = 1  # CRV3 is approximately unbiased; no df correction needed
    has_sqrtRX = !is.null(sqrtRX)
    G = tryCatch(solve(invG), error=function(e) ginv(invG))  # k x k Gram matrix

    if (d==0) {
      for (i in seq_along(cluster_idx)) {
        ind   = cluster_idx[[i]]
        if (has_sqrtRX) {
          sRX_g = sqrtRX[ind,,drop=FALSE]
          sw_g  = sRX_g[,1,drop=FALSE]
          e_g   = res[ind,1,drop=FALSE]
          L_g   = crossprod(sRX_g)
          u_g   = crossprod(sRX_g, sw_g * e_g)
          M_g   = tryCatch(solve(G - L_g), error=function(e) ginv(G - L_g))
          score_g = u_g + L_g %*% (M_g %*% u_g)
        } else {
          RX_g  = RX[ind,,drop=FALSE]
          e_g   = res[ind,1,drop=FALSE]
          L_g   = crossprod(RX_g)
          M_g   = tryCatch(solve(G - L_g), error=function(e) matrix(0, k, k))
          u_g   = crossprod(RX_g, e_g)
          score_g = u_g + L_g %*% (M_g %*% u_g)
        }
        M = M + tcrossprod(score_g)
      }
    }
    else {
      for (i in seq_along(cluster_idx)) {
        ind = cluster_idx[[i]]
        ri  = res[ind,,drop=FALSE]
        sv  = numeric(k)
        if (has_sqrtRX) {
          sRX_g = sqrtRX[ind,,drop=FALSE]
          sw_g  = sRX_g[,1,drop=FALSE]
          L_g   = crossprod(sRX_g)
          M_g   = tryCatch(solve(G - L_g), error=function(e) ginv(G - L_g))
          for (l in 1:(1+d)) {
            u_g_l   = crossprod(sRX_g, sw_g * ri[,l])
            score_l = u_g_l + L_g %*% (M_g %*% u_g_l)
            sv      = sv + as.vector(score_l) * s[l]
          }
        } else {
          RX_g = RX[ind,,drop=FALSE]
          L_g  = crossprod(RX_g)
          M_g  = tryCatch(solve(G - L_g), error=function(e) matrix(0, k, k))
          for (l in 1:(1+d)) {
            u_g_l   = crossprod(RX_g, ri[,l])
            score_l = u_g_l + L_g %*% (M_g %*% u_g_l)
            sv      = sv + as.vector(score_l) * s[l]
          }
        }
        M = M + tcrossprod(matrix(sv, k, 1))
      }
    }
  }
  else if (crv2_mode) {
    # CRV2: cluster-level half-inverse hat-matrix adjustment (Bell & McCaffrey 2002).
    #
    # Uses A_g = (I_{n_g} - H_g)^{-1/2} where H_g = sqrtRX_g invG sqrtRX_g'.
    # Since H_g has rank <= k, we work entirely in k-dimensional space:
    #
    #   F_g'F_g = chol(invG) %*% L_g %*% t(chol(invG))   (k x k, symmetric)
    #
    # whose eigenvalues sigma2_j are the squared singular values of F_g
    # (= eigenvalues of H_g).  The per-eigenvalue CRV2 coefficient is:
    #
    #   c_j = [(1 - sigma2_j)^{-1/2} - 1] / sigma2_j
    #
    # and the cluster score collapses to:
    #
    #   score_g = u_g + L_g t(R) V diag(c) V' R u_g      (k x 1)
    #
    # where R = chol(invG), V = eigenvectors of F_g'F_g, u_g = X_g'W_g e_g.
    # This is O(k^3) per cluster - no n_g x k matrix needed.
    if (is.null(cluster_idx)) cluster_idx = .rdrobust_cluster_idx(C)
    g         = length(cluster_idx)
    w         = 1   # CRV2 is approximately unbiased; no df correction needed
    has_sqrtRX = !is.null(sqrtRX)
    C_half    = tryCatch(chol(invG), error=function(e) NULL)
    tC_half   = if (!is.null(C_half)) t(C_half) else NULL

    crv2_ok   = !is.null(C_half)

    if (d==0) {
      for (i in seq_along(cluster_idx)) {
        ind = cluster_idx[[i]]
        if (has_sqrtRX) {
          sRX_g = sqrtRX[ind,,drop=FALSE]
          sw_g  = sRX_g[,1,drop=FALSE]
          e_g   = res[ind,1,drop=FALSE]
          L_g   = crossprod(sRX_g)
          u_g   = crossprod(sRX_g, sw_g * e_g)
        } else {
          RX_g  = RX[ind,,drop=FALSE]
          e_g   = res[ind,1,drop=FALSE]
          L_g   = crossprod(RX_g)
          u_g   = crossprod(RX_g, e_g)
        }
        if (crv2_ok) {
          F_sq   = C_half %*% L_g %*% tC_half
          eig_g  = eigen(F_sq, symmetric=TRUE)
          sigma2 = pmax(eig_g$values, 0)
          V_g    = eig_g$vectors
          c_coef = ifelse(sigma2 < 1e-14, 0,
                          (1/sqrt(pmax(1-sigma2, 1e-8)) - 1) / sigma2)
          Ru_g    = C_half %*% u_g
          adj     = V_g %*% (c_coef * crossprod(V_g, Ru_g))
          score_g = u_g + L_g %*% (tC_half %*% adj)
        } else {
          score_g = u_g
        }
        M = M + tcrossprod(score_g)
      }
    }
    else {
      for (i in seq_along(cluster_idx)) {
        ind = cluster_idx[[i]]
        ri  = res[ind,,drop=FALSE]
        sv  = numeric(k)
        if (has_sqrtRX) {
          sRX_g = sqrtRX[ind,,drop=FALSE]
          sw_g  = sRX_g[,1,drop=FALSE]
          L_g   = crossprod(sRX_g)
        } else {
          RX_g  = RX[ind,,drop=FALSE]
          L_g   = crossprod(RX_g)
        }
        if (crv2_ok) {
          F_sq     = C_half %*% L_g %*% tC_half
          eig_g    = eigen(F_sq, symmetric=TRUE)
          sigma2   = pmax(eig_g$values, 0)
          V_g      = eig_g$vectors
          c_coef   = ifelse(sigma2 < 1e-14, 0,
                            (1/sqrt(pmax(1-sigma2, 1e-8)) - 1) / sigma2)
          LtC_half = L_g %*% tC_half
          for (l in 1:(1+d)) {
            u_g_l   = if (has_sqrtRX) crossprod(sRX_g, sw_g * ri[,l]) else crossprod(RX_g, ri[,l])
            Ru_g_l  = C_half %*% u_g_l
            adj_l   = V_g %*% (c_coef * crossprod(V_g, Ru_g_l))
            score_l = u_g_l + LtC_half %*% adj_l
            sv      = sv + as.vector(score_l) * s[l]
          }
        } else {
          for (l in 1:(1+d)) {
            u_g_l = if (has_sqrtRX) crossprod(sRX_g, sw_g * ri[,l]) else crossprod(RX_g, ri[,l])
            sv    = sv + as.vector(u_g_l) * s[l]
          }
        }
        M = M + tcrossprod(matrix(sv, k, 1))
      }
    }
  }
  else {
    # Standard cluster-robust (CR1) with small-sample df correction
    if (is.null(cluster_idx)) cluster_idx = .rdrobust_cluster_idx(C)
    g = length(cluster_idx)
    n = length(C)
    w = ((n-1)/(n-k_df))*(g/(g-1))
    if (d==0){
      for (i in seq_along(cluster_idx)) {
        ind = cluster_idx[[i]]
        Xi  = RX[ind,,drop=FALSE]
        ri  = res[ind,,drop=FALSE]
        sv  = as.vector(crossprod(Xi, ri))
        M   = M + tcrossprod(matrix(sv, k, 1))
      }
    }
    else {
      for (i in seq_along(cluster_idx)) {
        ind = cluster_idx[[i]]
        Xi  = RX[ind,,drop=FALSE]
        ri  = res[ind,,drop=FALSE]
        sv  = numeric(k)
        for (l in 1:(1+d)) sv = sv + as.vector(crossprod(Xi, s[l]*ri[,l]))
        M = M + tcrossprod(matrix(sv, k, 1))
      }
    }
  }
  return(w*M)
}

  function(Y, X, threshold, clusters = NULL) {
    # PLRD supplies complete-case sharp-RD data. Keep rdrobust's defaults.
    y <- as.matrix(Y); x <- as.matrix(X); c <- threshold
    cluster <- if (is.null(clusters)) NULL else as.matrix(clusters)
    p <- 1; q <- 2; kernel <- "tri"; nnmatch <- 3
    vce <- if (is.null(cluster)) "nn" else "hc1"
    stdvars <- bwrestrict <- TRUE; masspoints <- "adjust"; bwcheck <- NULL
    covs <- fuzzy <- weights <- NULL
    covs_drop_coll <- 0; ginv.tol <- 1e-15; C_c <- 2.576

# Verbatim: R/rdbwselect.R, lines 119-190.
  if (vce=="nn" | masspoints=="check" | masspoints=="adjust") {
    order_x = order(x)
    x = x[order_x,,drop=FALSE]
    y = y[order_x,,drop=FALSE]
    if (!is.null(covs))    covs    =  as.matrix(covs)[order_x,,drop=FALSE]
    if (!is.null(fuzzy))   fuzzy   =   fuzzy[order_x,,drop=FALSE]
    if (!is.null(cluster)) cluster = cluster[order_x,,drop=FALSE]
    if (!is.null(weights)) weights = weights[order_x,,drop=FALSE]
  }
  
  ### reescaling
  x_iq = quantile(x,.75,type=2) - quantile(x,.25,type=2)
  BWp = min(c(sd(x),x_iq/1.349))
  
  x_sd = y_sd = 1
  c_orig = c
  if (isTRUE(stdvars)) { 
    y_sd = sd(y)
    x_sd = sd(x)
    y = y/y_sd
	  x = x/x_sd
	  c = c/x_sd
	  BWp = min(c(1,(x_iq/x_sd)/1.349))
  }
  ###############################################
  ind_l = x<c; ind_r = x>=c
  X_l = x[ind_l,,drop=FALSE];   X_r = x[ind_r,,drop=FALSE]
  Y_l = y[ind_l,,drop=FALSE];   Y_r = y[ind_r,,drop=FALSE]
  N_l = nrow(X_l);   N_r = nrow(X_r)
  x_min=min(x);  x_max=max(x)
  range_l = abs(c-x_min);  range_r = abs(c-x_max)
  N = N_l + N_r


  ## The `c` range check further down (the exit=1 block) is reached too late:
  ## with c outside the support one side is empty, and the masspoints block
  ## just below computes mass_l/mass_r as 1-M/N with N=0, so the function dies
  ## on `if (mass_l >= 0.2 | ...)` with "missing value where TRUE/FALSE
  ## needed" before the informative check ever runs. Fail here instead.
  if (c <= x_min | c >= x_max)
    stop("c should be set within the range of x", call. = FALSE)

  # Fail early, and say why, when one side cannot support the polynomial fits.
  M0_l = length(unique(X_l)); M0_r = length(unique(X_r))
  if (min(M0_l, M0_r) < p + 1) {
    stop(sprintf("Not enough distinct running-variable values on the %s side of the cutoff (%d) to fit a polynomial of order p = %d.",
                 if (M0_l < p + 1) "left" else "right", min(M0_l, M0_r), p), call. = FALSE)
  }

  M_l = N_l;  M_r = N_r

  # X_uniq_l/r and M_l/M_r are needed by both the masspoints inspection
  # branch AND the bwcheck branch. Hoist so bwcheck works even when
  # masspoints='off'.
  if (masspoints=="check" | masspoints=="adjust" | !is.null(bwcheck)) {
    X_uniq_l = sort(unique(X_l), decreasing=TRUE)
    # Sorted explicitly: with masspoints = "off" and an HC/CR vce the data are
    # not pre-sorted, and bwcheck reads the bwcheck-th closest value from here.
    X_uniq_r = sort(unique(X_r))
    M_l = length(X_uniq_l)
    M_r = length(X_uniq_r)
    M = M_l + M_r
  }
  if (masspoints=="check" | masspoints=="adjust") {
    mass_l = 1-M_l/N_l
    mass_r = 1-M_r/N_r
    if (mass_l>=0.2 | mass_r>=0.2){
      warning("Mass points detected in the running variable.")
      if (masspoints=="check") warning("Try using option masspoints=adjust.")
      if (is.null(bwcheck) & masspoints=="adjust") bwcheck <- 10
    }
  }

    # Only the default sharp-RD pilots are needed here.
    Z_l <- Z_r <- T_l <- T_r <- C_l <- C_r <- NULL
    fw_l <- fw_r <- NULL
    dups_l <- dups_r <- dupsid_l <- dupsid_r <- 0
# Verbatim: R/rdbwselect.R, lines 346-354.
  if (vce=="nn") {
    runs_l   = rle(as.vector(X_l))
    dups_l   = rep(runs_l$lengths, runs_l$lengths)
    dupsid_l = sequence(runs_l$lengths)
    runs_r   = rle(as.vector(X_r))
    dups_r   = rep(runs_r$lengths, runs_r$lengths)
    dupsid_r = sequence(runs_r$lengths)
  }
  

# Verbatim: R/rdbwselect.R, lines 373-377.
  if (!is.null(cluster)) {
    C_l  = cluster[ind_l,,drop=FALSE]; C_r= cluster[ind_r,,drop=FALSE]
    g_l = length(unique(C_l));	g_r = length(unique(C_r))
  }
  

# Verbatim: R/rdbwselect.R, lines 385-412.
    c_bw = C_c*BWp*N^(-1/5)
    if (masspoints=="adjust") c_bw = C_c*BWp*M^(-1/5)
    
    if (isTRUE(bwrestrict)) {
      bw_max_l = abs(c-x_min)
      bw_max_r = abs(c-x_max)
      bw_max = max(bw_max_l, bw_max_r)
      c_bw <- min(c_bw, bw_max)
    }
    
    bw.adj <- 0
    if (!is.null(bwcheck)) {
      bwcheck_l = min(bwcheck, M_l)
			bwcheck_r = min(bwcheck, M_r)
      bw_min_l = abs(X_uniq_l-c)[bwcheck_l] * (1 + sqrt(.Machine$double.eps))
      bw_min_r = abs(X_uniq_r-c)[bwcheck_r] * (1 + sqrt(.Machine$double.eps))
      c_bw = max(c_bw, bw_min_l, bw_min_r)
      bw.adj <- 1
    }
    
    
    ### T1: per-side V-fit caches reused across all pilot calls.
    vcache_l <- new.env(parent = emptyenv())
    vcache_r <- new.env(parent = emptyenv())

    ### Step 1: d_bw
    C_d_l = rdrobust_bw(Y_l, X_l, T_l, Z_l, C_l, fw_l, c=c, o=q+1, nu=q+1, o_B=q+2, h_V=c_bw, h_B=range_l * (1 + sqrt(.Machine$double.eps)), 0, vce, nnmatch, kernel, dups_l, dupsid_l, covs_drop_coll, ginv.tol, vcache = vcache_l)
    C_d_r = rdrobust_bw(Y_r, X_r, T_r, Z_r, C_r, fw_r, c=c, o=q+1, nu=q+1, o_B=q+2, h_V=c_bw, h_B=range_r * (1 + sqrt(.Machine$double.eps)), 0, vce, nnmatch, kernel, dups_r, dupsid_r, covs_drop_coll, ginv.tol, vcache = vcache_r)

# Verbatim: R/rdbwselect.R, lines 470-474.
  d_bw_d = c(( (C_d_l$V + C_d_r$V)  /  (C_d_r$B - C_d_l$B)^2 )^C_d_l$rate)
  if (isTRUE(bwrestrict)) {
    d_bw_d <- min(d_bw_d, bw_max)
  }
  if (!is.null(bwcheck)) d_bw_d  <- max(d_bw_d, bw_min_l, bw_min_r)

    # Restore the running variable's original units.
    d <- as.numeric(d_bw_d * x_sd)
    if (!is.finite(d) || d <= 0)
      stop("Could not select a cubic-pilot window; supply max.window explicitly.", call. = FALSE)
    d
  }
}, envir = new.env(parent = asNamespace("stats")))
