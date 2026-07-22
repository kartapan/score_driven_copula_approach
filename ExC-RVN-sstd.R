rm(list=ls()) 
library(dplyr)
library(MSGARCH)
library(rugarch)
library(copula)
library(GAS) 
library(esback)
library(forecast)
library(quantreg)
library(MASS)

setwd("C:/Users/Tapan Kar/Dropbox/Crypto new/Crypto_QF")

# ---------------- Data ----------------
data <- read.csv("Bitcoin_new_data.csv")

l <- length(data$close)
log_ret <- numeric(l)

for(i in 2:l){
  log_ret[i] <- log(data$close[i]/data$close[i-1])*100
}
log_ret <- log_ret[-1]

high <- data$high
low <- data$low

pk_proxy <- {(log(high)-log(low))^2}/(4*log(2))
pk_proxy <- pk_proxy[-1]

log_range <- numeric(l)
for(i in 1:l){
  log_range[i] <- log(high[i]) - log(low[i])
}
log_range <- log_range[-1]
range <- sqrt(log_range)

gar_fast1 <- log_ret[1:1000]
fit <- auto.arima(gar_fast1, d=0, max.p=3, max.q=0)
pre_mean_garch <- predict(fit, 1)
res_garch <- fit$residuals

# ---------------- GARCH fit ----------------
spec.gjrGARCH <- ugarchspec(
  variance.model = list(model="sGARCH", garchOrder=c(1,1)),
  mean.model     = list(armaOrder=c(0,0), include.mean=FALSE),
  distribution.model="sstd"   # skewed Student-t
)
fit <- ugarchfit( data=res_garch,spec=spec.gjrGARCH)  # <--- fit directly on log_ret

# ---------------- Extract parameters ----------------
sigma_t <- fit@fit$sigma      # estimated conditional volatilities
nu      <- fit@fit$coef["shape"]   # degrees of freedom
xi      <- fit@fit$coef["skew"]    # skewness parameter

# ---------------- Score function wrt sigma ----------------
score_sigma_sstd <- function(r, sigma, nu, xi) {
  if (length(sigma) == 1L) sigma <- rep(sigma, length(r))
  stopifnot(length(r) == length(sigma))
  
  z <- r / sigma
  s <- numeric(length(r))
  
  # Left branch: r < 0
  idx_neg <- which(r < 0)
  if (length(idx_neg) > 0) {
    z_neg <- z[idx_neg]
    num_neg <- nu * ((xi^2) * (z_neg^2) - 1)
    den_neg <- nu + (xi^2) * (z_neg^2)
    s[idx_neg] <- (1 / sigma[idx_neg]) * (num_neg / den_neg)
  }
  
  # Right branch: r >= 0 (includes zero)
  idx_pos <- which(r >= 0)
  if (length(idx_pos) > 0) {
    z_pos <- z[idx_pos]
    num_pos <- nu * (z_pos^2 - (xi^2))
    den_pos <- nu * (xi^2) + (z_pos^2)
    s[idx_pos] <- (1 / sigma[idx_pos]) * (num_pos / den_pos)
  }
  
  return(s)
}

# ---------------- Apply to log returns ----------------
score <- score_sigma_sstd(r = res_garch, sigma = sigma_t, nu = nu, xi = xi)

m1= 1000

ecdf_score <- pobs(score)
train_fast_sam= pk_proxy[1:1000]
ecdf= pobs(train_fast_sam)
N= length(train_fast_sam)
#ecdf= (N/(N+1))*ecd
u1= ecdf[1:(N-1)] 
u2= ecdf[2:N]

u1_score<- ecdf_score[1:(N-1)]
u2_score<- ecdf_score[2:(N)]
u= cbind(u1,u1_score,u2,u2_score)

cop <- normalCopula(dim = 4, dispstr = "un")  # "un" allows unstructured correlation matrix

# Fit the copula using Maximum Likelihood
fit.ml <- fitCopula(copula = cop, data = u, method = "ml")

rho_hat <- getSigma(fit.ml@copula)
d<- 2
# Extract relevant blocks from 2d x 2d covariance matrix
Sigma_11 <- rho_hat[1:d, 1:d]
Sigma_12 <- rho_hat[1:d, (d+1):(2*d)]
Sigma_21 <- t(Sigma_12)
Sigma_22 <- rho_hat[(d+1):(2*d), (d+1):(2*d)]

insam_est= c(rep(0,m1))

for (q in 1:1000) {
  #q = 1
  u_score<- ecdf_score[q]
  u_1 <- ecdf[q]
  
  u_past<- cbind(u_1, u_score)
  
  v1 <- qnorm(u_1)
  v2<-  qnorm(u_score)
  v<- cbind(v1,v2)
  v_norm<- v
  v_norm<- as.matrix(v_norm)
  
  
  # Conditional mean and covariance
  #v_norm <- qnorm(v)  # Transform to standard normal
  cond_mean <- Sigma_21 %*% solve(Sigma_11) %*% t(v_norm)
  cond_cov <- Sigma_22 - Sigma_21 %*% solve(Sigma_11) %*% Sigma_12
  
  n_sim <- 1000
  
  # Simulate from conditional multivariate normal
  Z <- MASS::mvrnorm(n = n_sim, mu = cond_mean, Sigma = cond_cov)
  U_next <- pnorm(Z)  # Convert back to uniform scale
  
  U_next_vol<- U_next[,1]
  
  my_ecdf_inv = c(rep(0,n_sim))
  for(i in 1:n_sim){
    my_ecdf_inv[i] <- quantile(train_fast_sam, probs = U_next_vol[i])
  }
  insam_est[q]= mean(my_ecdf_inv)
}


bid_insam_est_ex_cop= insam_est
write.csv(bid_insam_est_ex_cop,"bid_insam_est_ext_cop_sstd.csv")
insam_est_ex_ncop= read.csv("bid_insam_est_ext_cop_sstd.csv")
insam_est_ex_ncop= insam_est_ex_ncop[,-1]
scaling_factor_ex_ncop= var(log_ret[1:1000])/mean(insam_est_ex_ncop)

m= 1949
nor_mean_1= c(rep(0,m))
pre_garch_fast1=c(rep(0,m))
fit_mean_garch= c(rep(0,m))
t_cop_mean <- numeric(m)

# benchmark model

for(q in 1:m){
  
  start= q
  end= 999+q
  
  gar_fast1= log_ret[start:end]
  fit <- auto.arima(gar_fast1,d=0,max.p = 3,max.q = 0)
  pre_mean_garch= (predict(fit, 1))
  res_garch= fit$residuals
  
  spec.gjrGARCH <- ugarchspec(
    variance.model = list(model="sGARCH", garchOrder=c(1,1)),
    mean.model     = list(armaOrder=c(0,0), include.mean=FALSE),
    distribution.model="sstd"   # skewed Student-t
  )
  fit <- ugarchfit( data=res_garch,spec=spec.gjrGARCH)  # <--- fit directly on log_ret
  
  # ---------------- Extract parameters ----------------
  sigma_t <- fit@fit$sigma      # estimated conditional volatilities
  nu      <- fit@fit$coef["shape"]   # degrees of freedom
  xi      <- fit@fit$coef["skew"]    # skewness parameter
  
  # ---------------- Score function wrt sigma ----------------
  score_sigma_sstd <- function(r, sigma, nu, xi) {
    if (length(sigma) == 1L) sigma <- rep(sigma, length(r))
    stopifnot(length(r) == length(sigma))
    
    z <- r / sigma
    s <- numeric(length(r))
    
    # Left branch: r < 0
    idx_neg <- which(r < 0)
    if (length(idx_neg) > 0) {
      z_neg <- z[idx_neg]
      num_neg <- nu * ((xi^2) * (z_neg^2) - 1)
      den_neg <- nu + (xi^2) * (z_neg^2)
      s[idx_neg] <- (1 / sigma[idx_neg]) * (num_neg / den_neg)
    }
    
    # Right branch: r >= 0 (includes zero)
    idx_pos <- which(r >= 0)
    if (length(idx_pos) > 0) {
      z_pos <- z[idx_pos]
      num_pos <- nu * (z_pos^2 - (xi^2))
      den_pos <- nu * (xi^2) + (z_pos^2)
      s[idx_pos] <- (1 / sigma[idx_pos]) * (num_pos / den_pos)
    }
    
    return(s)
  }
  
  # ---------------- Apply to log returns ----------------
  sco_roll  <- score_sigma_sstd(r = res_garch, sigma = sigma_t, nu = nu, xi = xi)
  
  ecdf_score <- pobs(sco_roll)
  
  train_fast1= pk_proxy[start:end]
  ecdf= pobs(train_fast1)
  N= length(train_fast1)
  #ecdf= (N/(N+1))*ecd
  u1= ecdf[1:(N-1)] 
  u2= ecdf[2:N]
  
  u1_score<- ecdf_score[1:(N-1)]
  u2_score<- ecdf_score[2:(N)]
  u= cbind(u1,u1_score,u2,u2_score)
  
  cop <- normalCopula(dim = 4, dispstr = "un")  # "un" allows unstructured correlation matrix
  
  # Fit the copula using Maximum Likelihood
  fit.ml <- fitCopula(copula = cop, data = u, method = "ml")
  
  rho_hat <- getSigma(fit.ml@copula)
  d<- 2
  # Extract relevant blocks from 2d x 2d covariance matrix
  Sigma_11 <- rho_hat[1:d, 1:d]
  Sigma_12 <- rho_hat[1:d, (d+1):(2*d)]
  Sigma_21 <- t(Sigma_12)
  Sigma_22 <- rho_hat[(d+1):(2*d), (d+1):(2*d)]
  
  
  u_score<- ecdf_score[1000]
  u_1 <- ecdf[1000]
  
  u_past<- cbind(u_1, u_score)
  
  v1 <- qnorm(u_1)
  v2<-  qnorm(u_score)
  v<- cbind(v1,v2)
  v_norm<- v
  v_norm<- as.matrix(v_norm)
  
  
  # Conditional mean and covariance
  #v_norm <- qnorm(v)  # Transform to standard normal
  cond_mean <- Sigma_21 %*% solve(Sigma_11) %*% t(v_norm)
  cond_cov <- Sigma_22 - Sigma_21 %*% solve(Sigma_11) %*% Sigma_12
  
  n_sim <- 1000
  
  # Simulate from conditional multivariate normal
  Z <- MASS::mvrnorm(n = n_sim, mu = cond_mean, Sigma = cond_cov)
  U_next <- pnorm(Z)  # Convert back to uniform scale
  
  U_next_vol<- U_next[,1]
  
  my_ecdf_inv = c(rep(0,n_sim))
  for(i in 1:n_sim){
    my_ecdf_inv[i] <- quantile(train_fast1, probs = U_next_vol[i])
  }
  nor_mean_1[q]= mean(my_ecdf_inv)
  
  print(q)
}

bid_vol_nor_ex= (nor_mean_1)
write.csv(bid_vol_nor_ex,"bid_vol_nor_ex_sstd.csv")
bid_vol_nor_ex_sstd= read.csv("bid_vol_nor_ex_sstd.csv")
bid_vol_nor_ex_sstd= bid_vol_nor_ex_sstd[,-1]
adj_bid_vol_nor_ex_sstd= scaling_factor_ex_ncop*(bid_vol_nor_ex_sstd)
adj_bid_vol_nor_ex_sstd= sqrt(adj_bid_vol_nor_ex_sstd)

