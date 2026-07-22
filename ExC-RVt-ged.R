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

spec.gjrGARCH <- ugarchspec(variance.model=list(model="sGARCH", garchOrder=c(1,1)),
                            mean.model=list(armaOrder=c(0,0), include.mean=FALSE),
                            distribution.model="ged")
fit <- ugarchfit(res_garch, spec=spec.gjrGARCH)

sigma_t <- fit@fit$sigma
residuals_ged <- res_garch / sigma_t
nu <- coef(fit)["shape"]
beta <- sqrt(gamma(1/nu) / (2^(2/nu) * gamma(3/nu)))
score <- (1 / sigma_t) * (-1 + (nu / (2 * beta^nu)) * abs(residuals_ged)^nu)

m1 <- 1000
ecdf_score <- pobs(score)
train_fast_sam <- pk_proxy[1:1000]
ecdf <- pobs(train_fast_sam)
N <- length(train_fast_sam)

u1 <- ecdf[1:(N-1)]
u2 <- ecdf[2:N]
u1_score <- ecdf_score[1:(N-1)]
u2_score <- ecdf_score[2:N]
u <- cbind(u1, u1_score, u2, u2_score)

cop <- tCopula(dim = 4, df = 5, dispstr = "un", df.fixed = FALSE)
fit.ml <- fitCopula(copula = cop, data = u, method = "ml")

rho_hat <- getSigma(fit.ml@copula)
nu_hat <- as.numeric(tail(fit.ml@copula@parameters, 1))
d <- 2

Sigma_11 <- rho_hat[1:d, 1:d]
Sigma_12 <- rho_hat[1:d, (d+1):(2*d)]
Sigma_21 <- t(Sigma_12)
Sigma_22 <- rho_hat[(d+1):(2*d), (d+1):(2*d)]

insam_est <- numeric(m1)

for (q in 1:m1) {
  u_score <- ecdf_score[q]
  u_1 <- ecdf[q]
  v1 <- qt(u_1, df=nu_hat)
  v2 <- qt(u_score, df=nu_hat)
  v <- c(v1, v2)
  
  B <- Sigma_21 %*% solve(Sigma_11)
  mean_1 <- as.vector(B %*% v)
  Omega <- Sigma_22 - Sigma_21 %*% solve(Sigma_11) %*% Sigma_12
  lambda <- as.numeric(nu_hat + t(v) %*% solve(Sigma_11) %*% v)
  R_tilde <- (lambda / (nu_hat + d)) * Omega
  nu_tilde <- nu_hat + d
  
  n_sim <- 1000
  Z <- mvrnorm(n=n_sim, mu=rep(0, d), Sigma=R_tilde)
  V <- rchisq(n_sim, df=nu_tilde)
  
  y1<- (Z[,1]/sqrt(V / nu_tilde))+ mean_1[1]
  y2<- (Z[,2]/sqrt(V / nu_tilde)) + mean_1[2]
  Y<- cbind(y1,y2)
  
  U_next <- pt(Y, df=nu_tilde)
  U_next_vol <- U_next[,1]
  
  my_ecdf_inv <- numeric(n_sim)
  for(i in 1:n_sim){
    my_ecdf_inv[i] <- quantile(train_fast_sam, probs=U_next_vol[i])
  }
  insam_est[q] <- mean(my_ecdf_inv)
}

bid_insam_est_ex_cop <- insam_est
write.csv(bid_insam_est_ex_cop, "bid_insam_est_ext_tcop.csv")
insam_est_ex_tcop= read.csv("bid_insam_est_ext_tcop.csv")
insam_est_ex_tcop= insam_est_ex_tcop[,-1]
scaling_factor_ex_tcop= var(log_ret[1:1000])/mean(insam_est_ex_tcop)


m <- 1949
t_cop_mean <- numeric(m)

for(q in 1:m){
  start <- q
  end <- 999 + q
  gar_fast1 <- log_ret[start:end]
  fit <- auto.arima(gar_fast1, d=0, max.p=3, max.q=0)
  res_garch <- fit$residuals
  
  spec.gjrGARCH <- ugarchspec(
    variance.model = list(model="sGARCH", garchOrder=c(1,1)),
    mean.model = list(armaOrder=c(0,0), include.mean=FALSE),
    distribution.model="ged"
  )
  fit_garch <- ugarchfit(res_garch, spec=spec.gjrGARCH)
  sigma_t <- fit_garch@fit$sigma
  residuals_std <- res_garch / sigma_t
  
  nu <- coef(fit_garch)["shape"]
  beta <- sqrt(gamma(1/nu) / (2^(2/nu) * gamma(3/nu)))
  sco_roll <- (1 / sigma_t) * (-1 + (nu / (2 * beta^nu)) * abs(residuals_std)^nu)
  ecdf_score <- pobs(sco_roll)
  
  train_fast1 <- pk_proxy[start:end]
  ecdf <- pobs(train_fast1)
  N<- length(train_fast1)
  u1 <- ecdf[1:(N-1)]
  u2 <- ecdf[2:N]
  u1_score <- ecdf_score[1:(N-1)]
  u2_score <- ecdf_score[2:N]
  
  u <- cbind(u1, u1_score, u2, u2_score)
  
  cop <- tCopula(dim = 4, df = 5, dispstr = "un", df.fixed = FALSE)
  fit.ml <- fitCopula(copula = cop, data = u, method = "ml")
  
  rho_hat <- getSigma(fit.ml@copula)
  nu_hat <- as.numeric(tail(fit.ml@copula@parameters, 1))
  d <- 2
  
  Sigma_11 <- rho_hat[1:d, 1:d]
  Sigma_12 <- rho_hat[1:d, (d+1):(2*d)]
  Sigma_21 <- t(Sigma_12)
  Sigma_22 <- rho_hat[(d+1):(2*d), (d+1):(2*d)]
  
  u_score <- ecdf_score[1000]
  u_1 <- ecdf[1000]
  v1 <- qt(u_1, df=nu_hat)
  v2 <- qt(u_score, df=nu_hat)
  v <- c(v1, v2)
  
  B <- Sigma_21 %*% solve(Sigma_11)
  mean <- as.vector(B %*% v)
  Omega <- Sigma_22 - Sigma_21 %*% solve(Sigma_11) %*% Sigma_12
  lambda <- as.numeric(nu_hat + t(v) %*% solve(Sigma_11) %*% v)
  R_tilde <- (lambda / (nu_hat + d)) * Omega
  nu_tilde <- nu_hat + d
  
  n_sim <- 1000
  Z <- mvrnorm(n=n_sim, mu=rep(0, d), Sigma=R_tilde)
  V <- rchisq(n_sim, df=nu_tilde)
  
  
  
  y1 <- (Z[,1]/sqrt(V / nu_tilde)) + mean[1]
  y2 <- (Z[,2]/sqrt(V / nu_tilde)) + mean[2]
  Y <- cbind(y1, y2)
  U_next <- pt(Y, df=nu_tilde)
  U_next_vol <- U_next[,1]
  
  my_ecdf_inv <- numeric(n_sim)
  for(i in 1:n_sim){
    my_ecdf_inv[i] <- quantile(train_fast1, probs=U_next_vol[i])
  }
  
  t_cop_mean[q] <- mean(my_ecdf_inv)
  print(q)
}

write.csv(t_cop_mean, "bid_vol_tcop_ex.csv")
bid_vol_nor_ex_tcop= read.csv("bid_vol_tcop_ex.csv")
bid_vol_nor_ex_tcop= bid_vol_nor_ex_tcop[,-1]
adj_bid_vol_nor_ex_tcop= scaling_factor_ex_tcop*(bid_vol_nor_ex_tcop)
adj_bid_vol_nor_ex_tcop= sqrt(adj_bid_vol_nor_ex_tcop)
