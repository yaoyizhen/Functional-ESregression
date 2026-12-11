library(parallel)

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
simulation_dir <- dirname(script)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
output_dir <- if (length(args)) args[1L] else file.path(simulation_dir, "slope_test_results")
workers <- as.integer(Sys.getenv("SIMULATION_WORKERS", "1"))
stopifnot(is.finite(workers), workers >= 1L)
if (.Platform$OS.type == "windows") workers <- 1L
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Run one slope-test replication. r is the seed, neff controls training size,
# and tau is the ES level. alpha, beta_q and gamma_e set decay; noisesd and lamb set noise.
GetResult <- function(r,neff,tau,alpha,beta_q,gamma_e,noisesd=sqrt(0.1),lamb){
  set.seed(r)
  if (!require("fdapace")) install.packages("fdapace")
  if (!require("quantreg")) install.packages("quantreg")
  library(fdapace)
  library(quantreg)
  
  source(file.path(simulation_dir, "..", "package_code", "sci.R"))
  source(file.path(simulation_dir, "..", "package_code", "hdanova.R"))
  library(MASS)
  #--------------------------------------------
  
  n_total <- ceiling(neff/tau)
  n_test <- 200
  K <- 60
  maxK <- 30
  l <- 50
  t_grid <- seq(0, 1, length = l)
  
  kfold <- 5
  
  # Generate n_total training and n_test test draws on t_grid with K basis terms.
  # alpha, beta_q and gamma_e set decay, and lamb sets heteroscedasticity.
  data_gene <- function(n_total, n_test, K, alpha, beta_q, gamma_e, nosiesd, t_grid, lamb){
    t <- t_grid
    # Evaluate K cosine basis functions at grid points t.
    generate_basis <- function(t, K) {
      phi <- matrix(nrow = length(t), ncol = K)
      phi[, 1] <- sqrt(2) * cos(pi * t)
      for (k in 2:K) phi[, k] <- sqrt(2) * cos(k*pi*t)
      return(phi)
    }
    phi_true <- generate_basis(t, K)
    
    xi_all <- matrix(runif((n_total + n_test)*K, max = sqrt(3), min = -sqrt(3)), (n_total + n_test), K)
    weights <- (1:K)^(-alpha/2)
    xi_weighted <- xi_all %*% diag(weights)
    X_all <- t(phi_true %*% t(xi_weighted))  
    m_true <- K
    slope_G1 <- phi_true %*% (10 * (-1)^(1:m_true + 1) * (1:m_true)^(-beta_q))  
    slope_G1 <- slope_G1*0
    cb <- (sum((1:m_true)^(-alpha/2-gamma_e))*sqrt(3) + 0.0001)^(-1) * lamb
    slope_G2 <- phi_true %*% ((-1)^(1:m_true + 1) * (1:m_true)^(-gamma_e))
    slope_G2 <- slope_G2 * cb 
    epsilon <- rnorm(n_total+n_test, sd = noisesd)
    Y_all <- X_all %*% slope_G1/l + (1+((X_all %*% slope_G2/l)))*epsilon
    
    X_model <- X_all[1:n_total,]
    X_test <- X_all[(n_total+1):(n_total + n_test),]
    Y_model <- Y_all[1:n_total,]
    
    intercept_quan_a <- qnorm(tau)*noisesd
    slope_quan_A <- slope_G1 + qnorm(tau)*noisesd*slope_G2
    intercept_es_b <- (-dnorm(qnorm(tau))/tau)*noisesd
    slope_es_B <- slope_G1 + (-dnorm(qnorm(tau))/tau)*noisesd*slope_G2
    
    data <- list(
      X_model=X_model, Y_model=Y_model, X_test=X_test, mean_slope=slope_G1, var_slope_delta=slope_G2, 
      intercept_quan_a=intercept_quan_a, slope_quan_A=slope_quan_A, intercept_es_b=intercept_es_b, slope_es_B=slope_es_B
    )
    return(data)
  }
  
  data <- data_gene(n_total, n_test, K, alpha, beta_q, gamma_e, nosiesd, t_grid, lamb)
  
  
  
  n_esti <- ceiling(n_total/2) 
  n_fpca <- n_total - n_esti  
  
  X_esti <- data$X_model[1:n_esti,]
  Y_esti <- data$Y_model[1:n_esti]
  X_fpca <- data$X_model[(n_esti+1):n_total, ]
  X_test <- data$X_test

  Ly_fpca <- lapply(1:n_fpca, function(i) X_fpca[i,])
  Lt_fpca <- lapply(1:n_fpca, function(i) t_grid)
  
  FPCA_estimated <- FPCA(Ly = Ly_fpca, 
                         Lt = Lt_fpca,
                         optns = list(
                           nRegGrid = length(t_grid),      
                           maxK = min(K,l-2,maxK),                 
                           FVEthreshold = 1,         
                           userMu = NULL,            
                           methodSelectK = "FVE",    
                           usergrid = FALSE,         
                           dataType = "Dense"        
                         ))
  
  phi_hat <- FPCA_estimated$phi  
  
  # Compute FPCA scores.
  
  scores_esti <- (X_esti%*%phi_hat)/(dim(X_esti)[2])
  
  
  max_candidates <- min(min((K-1),(n_esti-1)),l-2, maxK, dim(scores_esti)[2])
  m_candidates <- unique((floor(1.2^(1:(log(max_candidates, base = 1.2) + 1))))
                         [which(floor(1.2^(1:(log(max_candidates, base = 1.2) + 1))) < max_candidates)])
  
  # Quantile regression.
  
  folds <- sample(rep(1:kfold, length.out = n_esti))
  
  cv_qr <- matrix(0, nrow = kfold, ncol = length(m_candidates))
  
  for (k in 1:kfold) {
    train_idx <- which(folds != k)
    valid_idx <- which(folds == k)
    
    for (m in 1:length(m_candidates)) {
      m_val <- m_candidates[m]
      
      scores_train <- cbind(1, scores_esti[train_idx, 1:m_val])
      scores_valid <- cbind(1, scores_esti[valid_idx, 1:m_val])
      
      qr_model <- tryCatch({
        rq(Y_esti[train_idx] ~ scores_train-1, tau=tau) 
      }, error = function(e) NULL)
      
      if(is.null(qr_model)) {
        cv_qr[k,m] <- NA
        next
      }
      
      pred <- scores_valid %*% coef(qr_model)
      cv_qr[k,m] <- mean(ifelse(Y_esti[valid_idx] <= pred, (tau-1)*(Y_esti[valid_idx]-pred),
                                tau*(Y_esti[valid_idx]-pred)))  
    }
  }
  optimal_m_qr <- m_candidates[which.min(colMeans(cv_qr, na.rm=TRUE))]
  scores_full_qr <- cbind(1, scores_esti[, 1:optimal_m_qr])
  qr_final <- rq(Y_esti ~ scores_full_qr-1, tau=tau)  
  
  a_hat <- qr_final$coefficients[1]
  A_slope_hat <- matrix(qr_final$coefficients[-1],nrow = 1) %*% t(phi_hat[,1:optimal_m_qr])
  
  
  # ES regression.
  Q_hat <- scores_full_qr %*% coef(qr_final) 
  Z_hat_tau <- ((Y_esti - Q_hat)*(Y_esti <= Q_hat) + tau*Q_hat)/tau  
  
  Q_true <- data$intercept_quan_a + X_esti%*%data$slope_quan_A/l
  Z_true_tau <- ((Y_esti - Q_true)*(Y_esti <= Q_true) + tau*Q_true)/tau

  W_hat <- Z_hat_tau - mean(Z_hat_tau)
  Wxi_hat <- scores_esti*c(W_hat)
  
  W_ora <- Z_true_tau - data$intercept_es_b
  Wxi_ora <- scores_esti*c(W_ora)
  
  # Repeat vector x across n columns.
  rep.col <- function(x,n){
    matrix(rep(x,each=n), ncol=n, byrow=TRUE)
  }
  
  # Combine training scores with the eigenvalues and eigenfunctions from FPCA_estimated.
  fpca <- function(scores_esti, FPCA_estimated){
    return(list(
      xi = scores_esti,
      L = FPCA_estimated$lambda,
      U = FPCA_estimated$phi
    ))
  }
  
  
  # Test score products Wxi using B bootstrap draws and tau standardization values.
  # tau.method sets calibration; verbose, cuda, tpb, ncore and seed control execution.
  Lin2020 = function(Wxi, alpha=0.05, choose.k='dim', k=NULL, Ls.thresh=0.85, k.thresh=10, B=1000, tau=NULL, y.type='scalar', 
                     tau.method="MGB", verbose=FALSE, cuda=FALSE, seq.only=FALSE, return.beta=FALSE, tpb=64, ncore=1, seed=1)
  {
    W <- Wxi
    if( cuda ){
      results = hdtest(X=W, alpha=0.05, B=B, tau=tau, tau.method=tau.method, verbose=verbose, cuda=cuda, tpb=tpb)
    }else{
      results.L = hdtest(X=W, alpha=0.025, side="<=", B=B, tau=tau, tau.method=tau.method, verbose=verbose, cuda=cuda, ncore=ncore, seed=seed)
      results.R = hdtest(X=W, alpha=0.025, side=">=", B=B, tau=tau, tau.method=tau.method, verbose=verbose, cuda=cuda, ncore=ncore, seed=seed)
    }
    return(c(results.L$pvalue, results.R$pvalue))
  }
  
  kappa_candidate <- seq(0, 0.99, length.out=4)
  lino <- Lin2020(Wxi=Wxi_ora, B=1000, tau=kappa_candidate, seed = r)
  linh <- Lin2020(Wxi=Wxi_hat, B=1000, tau=kappa_candidate, seed = r)
  
  res_oracle <- any(lino <= 0.025)
  res_proposed <- any(linh <= 0.025)
  
  
  # Estimate coefficients for response y using the first k components in FPCA result R.
  flr <- function(R,y,k)
  {
    n <- length(y)
    Z <- (t(y) %*% R$xi[,1:k]) / n
    Z <- Z / R$L[1:k]
    Z
  }
  
  # Run the scan test on X and y using FPCA_estimated, level alpha and start dimension m0.
  # grid is the observation grid associated with X.
  Lei2014 = function(grid,X,y,FPCA_estimated,alpha=0.05,m0=NULL)
  {
    # Standardized chi-square cutoff at dimension k over the scan up to kmax.
    b = function(k,kmax,alpha){
      (qchisq(alpha/(kmax+1),df=k,lower.tail=F)-k)/sqrt(2*k)
    }
    
    n = nrow(X)
    PC = fpca(scores_esti, FPCA_estimated)
    m = min(min((K-1),(n_esti-1)),l-2, maxK, dim(scores_esti)[2])
    kappa = PC$L
    phi = PC$U
    theta = flr(PC,y,m)
    p = min(floor(sqrt(n)),dim(phi)[2])
    fitted = (X %*% phi[,1:p,drop=F] %*% theta[1:p,drop=F])/ncol(X)
    sig2 = mean((y-fitted)^2)
    
    if(is.null(m0)){
      m0 = floor(log(min(n,m)))
    }
    
    kmax = ceiling(log2(n^{1/3}/m0))
    Tn = sapply(0:kmax,function(k){
      mk = m0 * 2^k
      if(mk <= m)
      {
        Snk = sum(kappa[1:mk]*theta[1:mk]^2)*n/sig2
        Tnk = (Snk-mk) / sqrt(2*mk)
      }
      else -Inf
    })
    
    psi = any(Tn >= sapply(0:kmax,function(k) b(m0*2^k,kmax,alpha)))
    psi
  }
  
  res_Lei <- Lei2014(t_grid,X=X_esti,y=Z_hat_tau,FPCA_estimated=FPCA_estimated,alpha=0.05,m0=NULL)
  
  
  # Run the Fisher-type test on X and y with FPCA_estimated at level alpha.
  # grid is the observation grid; the routine computes k internally.
  Hilgert2013 = function(grid,X,y,FPCA_estimated,alpha=0.05,k=NULL)
  {
    n = nrow(X)
    PC = fpca(scores_esti, FPCA_estimated)
    k = min(min((K-1),(n_esti-1)),l-2, maxK, dim(scores_esti)[2])
    lam = PC$L
    V = PC$U
    W = X %*% V / ncol(X)
    
    h = 2^(floor(log2(n))-1)
    Kn = 2^(0:h)
    Kn = Kn[Kn < k ]
    tmp = sapply(Kn,function(k){
      svd.W = svd(W[,1:k])
      P = svd.W$u %*% t(svd.W$u)
      phik = sum((P %*% y)^2) * (n-k) / sum((y- P %*% y)^2)
      Tk1 = phik - k * qf(alpha/length(Kn),df1=k,df2=n-k,
                          lower.tail=F)
    })
    
    Tn = max(tmp)
    Tn > 0
  }
  
  res_Hilgert <- Hilgert2013(t_grid,X=X_esti,y=Z_hat_tau,FPCA_estimated=FPCA_estimated,alpha=0.05,k=NULL)
  
  res <- list(
    res_oracle=res_oracle,res_proposed=res_proposed,res_Lei=res_Lei,res_Hilgert=res_Hilgert
  )
  
  
}




library(parallel)

nrun <- 1000

noisesd <- 1
alpha <- 3
beta_q <- 3

for (lamb in (0:20/20)) {
for (neff in c(200)) {
  gamma_e = beta_q
  for (tau in c(0.2,0.1,0.05)) {
    cat(neff,":",neff,"\n",alpha,beta_q,"tau",tau, "lamb",lamb,"\n")
    
    res <- mclapply(
      X = 1:nrun,
      FUN = function(r) GetResult(r, neff, tau, alpha, beta_q, gamma_e, noisesd, lamb),
      mc.cores = workers,
      mc.preschedule = TRUE,  
      mc.set.seed = TRUE     
    )

    noisesdp <- round(noisesd, digits = 4)
    result_name <- paste0("test_res", neff, "tau", tau, "alpha", alpha, "beta_q", beta_q, "lamb", lamb)
    save(res, file = file.path(output_dir, result_name))
  }
}
}
