# Estimation for the prediction simulations. The command-line runner is run_predictions.R.
# r is the seed, neff controls training size, and tau is the ES level.
# alpha, beta_q and gamma_e set decay; lamb and noisesd set noise.
# prediction_metrics selects full prediction errors and adjustment counts.
GetResult <- function(r, neff, tau, alpha=1.1, beta_q, gamma_e, lamb,
                      noisesd=sqrt(0.1), prediction_metrics=FALSE) {
set.seed(r)

#--------------------------------------------
n_total <- ceiling(neff/tau)
n_test <- 200
K <- 60
maxK <- 30
l <- 50
t_grid <- seq(0, 1, length = l)

kfold <- 5


# Generate n_total training and n_test test draws on t_grid with K basis terms.
# alpha, beta_q and gamma_e set decay; noisesd and lamb set noise.
data_gene <- function(n_total, n_test, K, alpha, beta_q, gamma_e, noisesd, t_grid, lamb){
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

data <- data_gene(n_total, n_test, K, alpha, beta_q, gamma_e, noisesd, t_grid, lamb)
  


n_esti <- ceiling(n_total/2)  
n_fpca <- n_total - n_esti  

X_esti <- data$X_model[1:n_esti,]
Y_esti <- data$Y_model[1:n_esti]
X_fpca <- data$X_model[(n_esti+1):n_total, ]
X_test <- data$X_test

Ly_fpca <- lapply(1:n_fpca, function(i) X_fpca[i,])
Lt_fpca <- lapply(1:n_fpca, function(i) t_grid)

FPCA_estimated <- fdapace::FPCA(Ly = Ly_fpca, 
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
      quantreg::rq(Y_esti[train_idx] ~ scores_train-1, tau=tau) 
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
# 
optimal_m_qr <- m_candidates[which.min(colMeans(cv_qr, na.rm=TRUE))]
scores_full_qr <- cbind(1, scores_esti[, 1:optimal_m_qr])
qr_final <- quantreg::rq(Y_esti ~ scores_full_qr-1, tau=tau)   

a_hat <- qr_final$coefficients[1]
A_slope_hat <- matrix(qr_final$coefficients[-1],nrow = 1) %*% t(phi_hat[,1:optimal_m_qr])


# ES regression.
Q_hat <- scores_full_qr %*% coef(qr_final)  
Z_hat_tau <- ((Y_esti - Q_hat)*(Y_esti <= Q_hat) + tau*Q_hat)/tau 

# 
folds <- sample(rep(1:kfold, length.out = n_esti))
cv_es <- matrix(0, nrow=kfold, ncol=length(m_candidates))

for (k in 1:kfold) {
  train_idx <- which(folds != k)
  valid_idx <- which(folds == k)
  
  for (m in 1:length(m_candidates)) {
    m_val <- m_candidates[m]
    
    scores_train_es <- cbind(1, scores_esti[train_idx, 1:m_val])
    scores_valid_es <- cbind(1, scores_esti[valid_idx, 1:m_val])
    
    es_model <- tryCatch({
      lm(Z_hat_tau[train_idx] ~ scores_train_es-1) 
    }, error = function(e) NULL)
    
    if(is.null(es_model)) {
      cv_es[k,m] <- NA
      next
    }
    
    pred_es <- scores_valid_es %*% coef(es_model)
    cv_es[k,m] <- mean((Z_hat_tau[valid_idx] - pred_es)^2)
  }
}

# 
optimal_m_es <- m_candidates[which.min(colMeans(cv_es, na.rm=TRUE))]
scores_full_es <- cbind(1, scores_esti[, 1:optimal_m_es])
es_final <- lm(Z_hat_tau ~ scores_full_es-1) 

b_hat <- es_final$coefficients[1]
B_slope_hat <- matrix(es_final$coefficients[-1],nrow = 1) %*% t(phi_hat[,1:optimal_m_es])

error_C_proposed <- mean((X_test%*%t(B_slope_hat)/l - X_test%*%data$slope_es_B/l)^2)


# Oracle ES regression.
cv_es_oracle <- matrix(0, nrow=kfold, ncol=length(m_candidates))

Q_true <- data$intercept_quan_a + X_esti%*%data$slope_quan_A/l
Z_true_tau <- ((Y_esti - Q_true)*(Y_esti <= Q_true) + tau*Q_true)/tau

for (k in 1:kfold) {
  train_idx <- which(folds != k)
  valid_idx <- which(folds == k)
  
  for (m in 1:length(m_candidates)) {
    m_val <- m_candidates[m]
    
    scores_train_es <- cbind(1, scores_esti[train_idx, 1:m_val])
    scores_valid_es <- cbind(1, scores_esti[valid_idx, 1:m_val])
    
    es_model <- tryCatch({
      lm(Z_true_tau[train_idx] ~ scores_train_es-1)   
    }, error = function(e) NULL)
    
    if(is.null(es_model)) {
      cv_es_oracle[k,m] <- NA
      next
    }
    
    pred_es <- scores_valid_es %*% coef(es_model)
    cv_es_oracle[k,m] <- mean((Z_true_tau[valid_idx] - pred_es)^2)
  }
}

optimal_m_es_oracle <- m_candidates[which.min(colMeans(cv_es_oracle, na.rm=TRUE))]
scores_full_es_oracle <- cbind(1, scores_esti[, 1:optimal_m_es_oracle])
es_final_oracle <- lm(Z_true_tau ~ scores_full_es_oracle-1) 

b_hat_oracle <- es_final_oracle$coefficients[1]
B_slope_hat_oracle <- matrix(es_final_oracle$coefficients[-1],nrow = 1) %*% t(phi_hat[,1:optimal_m_es_oracle])

error_C_oracle <- mean((X_test%*%t(B_slope_hat_oracle)/l - X_test%*%data$slope_es_B/l)^2)



# Joint quantile and ES regression.

errors_joint_L2 <- rep(0, length(m_candidates))
errors_joint_C <- rep(NA_real_, length(m_candidates))
if (prediction_metrics) {
  joint_full_loss <- rep(NA_real_, length(m_candidates))
  true_es <- drop(data$intercept_es_b + X_test %*% data$slope_es_B / l)
}


for (m in 1:length(m_candidates)) {
  m_val <- m_candidates[m]
  
  scores_train_es <- cbind(1, scores_esti[, 1:m_val])
  
  es_model_joint <- tryCatch({
    esreg::esreg(Y_esti~scores_train_es-1, alpha = tau)
  }, error = function(e) NULL)
  
  if (is.null(es_model_joint)) next
  
  b_hat_joint <- es_model_joint$coefficients_e[1]
  B_slope_hat_joint <- matrix(es_model_joint$coefficients_e[-1],nrow = 1) %*% t(phi_hat[,1:m_val])
  
  errors_joint_L2[m] <- mean((c(B_slope_hat_joint)-c(data$slope_es_B))^2)
  errors_joint_C[m] <- mean((X_test%*%t(B_slope_hat_joint)/l - X_test%*%data$slope_es_B/l)^2)
  if (prediction_metrics) {
    test_design <- cbind(1, X_test %*% phi_hat[, seq_len(m_val), drop = FALSE] / l)
    joint_full_loss[m] <- mean((drop(test_design %*% es_model_joint$coefficients_e) - true_es)^2)
  }
}


# Preserve the original simulation's comparator dimension selection.
joint_index <- which.min(replace(errors_joint_C, !is.finite(errors_joint_C), Inf))
if (!is.finite(errors_joint_C[joint_index])) stop("No successful FPCA_joint fit")
error_C_joint <- errors_joint_C[joint_index]



#-------------------------non-functional data------------------------------
Y_total <- data$Y_model
X_total <- data$X_model

qr_fit <- conquer::conquer(X_total, Y_total, tau=tau)
Q_hat <- X_total%*%qr_fit$coef[-1] + qr_fit$coef[1]
Z_hat_tau <- ((Y_total - Q_hat)*(Y_total <= Q_hat) + tau*Q_hat)/tau 
es_fit <- lm(Z_hat_tau~X_total)
B_slope_nonfda_twostep <- es_fit$coef[-1]*l
B_slope_nonfda_twostep[is.na(B_slope_nonfda_twostep)] <- 0

error_C_nonfda_twostep <- mean((X_test%*%matrix(B_slope_nonfda_twostep,ncol = 1)/l - X_test%*%data$slope_es_B/l)^2)


res <- list(
  error_C_proposed = error_C_proposed,
  error_C_oracle=error_C_oracle,
  error_C_joint=error_C_joint,
  error_C_nonfda_twostep=error_C_nonfda_twostep
)

if (!prediction_metrics) return(res)

true_quantile <- drop(data$intercept_quan_a + X_test %*% data$slope_quan_A / l)
fitted_quantile <- drop(a_hat + X_test %*% t(A_slope_hat) / l)
oracle <- drop(b_hat_oracle + X_test %*% t(B_slope_hat_oracle) / l)
proposed <- drop(b_hat + X_test %*% t(B_slope_hat) / l)
multivariate <- unname(es_fit$coef[1L]) + drop(X_test %*% B_slope_nonfda_twostep / l)
# Mean squared error of test predictions x against the true conditional ES.
mse <- function(x) mean((x - true_es)^2)
stopifnot(all(is.finite(c(true_quantile, true_es, fitted_quantile, oracle, proposed,
                          multivariate, joint_full_loss[joint_index]))),
          all(true_es < true_quantile))
list(n_test = n_test,
     oracle_cap_pe = mse(pmin(oracle, true_quantile)),
     pe_ordered = mse(pmin(proposed, fitted_quantile)),
     pe_oracle = mse(oracle), pe_s = mse(proposed),
     pe_joint = joint_full_loss[joint_index], pe_multivariate = mse(multivariate),
     n_oracle_adjusted = sum(oracle > true_quantile),
     n_proposed_adjusted = sum(proposed > fitted_quantile))
}
