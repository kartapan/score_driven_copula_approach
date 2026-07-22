rm(list=ls()) 
library(dplyr)
library(MSGARCH)
library(rugarch)
library(copula)
library(GAS)
library(esback)
library(forecast)
library(dplyr)
library(MSGARCH)
library(rugarch)
library(copula)
library(GAS)
library(esback)
library(forecast)
library(dplyr)
library(MSGARCH)
library(rugarch)
library(copula)
library(GAS)
library(esback)
library(forecast)


setwd("C:/Users/Tapan Kar/Dropbox/Crypto new/Crypto_QF")

data <- read.csv("Bitcoin_new_data.csv")


l= length(data$close)
log_ret= c(rep(0,l))

for(i in 2:l){
  log_ret[i]= log(data$close[i]/data$close[i-1])*100
}
log_ret= log_ret[-1]

high= data$high
low= data$low

# Parkinson estimator
pk_proxy= {(log(high)-log(low))^2}/(4*log(2))
pk_proxy= pk_proxy[-1]

# Range estimator for CARR model
log_range= c(rep(0,l))

for(i in 1:l){
  log_range[i]= log(high[i])-log(low[(i)])
}

log_range=log_range[-1]

range= sqrt(log_range)

m1= 1000
insam_est= c(rep(0,m1))

train_fast_sam= pk_proxy[1:1000]
ecdf= pobs(train_fast_sam)
N= length(train_fast_sam)
#ecdf= (N/(N+1))*ecd
u1= ecdf[1:(N-1)] 
u2= ecdf[2:N]
u= cbind(u1,u2)
fit.ml= fitCopula(normalCopula(), u, method="mpl")

n <- 1000
for (q in 1:1000) {
  #q = 1
  u_1 <- ecdf[q]
  U <- cCopula(cbind(u_1, runif(n)), copula = fit.ml@copula, inverse = TRUE)
  rea= U[,2]
  my_ecdf_inv_1 = c(rep(0,n))
  for(i in 1:n){
    my_ecdf_inv_1[i] <- quantile(train_fast_sam, probs = rea[i])
  }
  insam_est[q]= mean(my_ecdf_inv_1)
}

insam_est= insam_est
write.csv(insam_est,"insam_est_new.csv")
insam_est= read.csv("insam_est_new.csv")
insam_est= insam_est[,-1]
scaling_factor= var(log_ret[1:1000])/mean(insam_est)


m= 1949
# Rolling window forecast for C-RV Model with normal copula

nor_mean_1= c(rep(0,m))

# benchmark model

for(q in 1:m){
  
  start= q
  end= 999+q
  
  train_fast1= pk_proxy[start:end]
  ecdf= pobs(train_fast1)
  N= length(train_fast1)
  #ecdf= (N/(N+1))*ecd
  u1= ecdf[1:(N-1)] 
  u2= ecdf[2:N]
  u= cbind(u1,u2)
  fit.ml= fitCopula(normalCopula(), u, method="mpl")
  n <- 1000
  u_1 <- ecdf[1000]
  U <- cCopula(cbind(u_1, runif(n)), copula = fit.ml@copula, inverse = TRUE)
  rea= U[,2]
  my_ecdf_inv_1 = c(rep(0,n))
  for(i in 1:n){
    my_ecdf_inv_1[i] <- quantile(train_fast1, probs = rea[i])
  }
  nor_mean_1[q]= mean(my_ecdf_inv_1)
  print(q)
}

bid_vol_nor= (nor_mean_1)
write.csv(bid_vol_nor,"bid_vol_nor_new.csv")
bid_vol_nor= read.csv("bid_vol_nor_new.csv")
bid_vol_nor= bid_vol_nor[,-1]
adj_bid_vol_nor= scaling_factor*(bid_vol_nor)
adj_bid_vol_nor= sqrt(adj_bid_vol_nor)




#  Rolling window forecast for MSGARCH Model
msgarch_var_01= c(rep(0,m))
msgarch_es_01= c(rep(0,m))
msgarch_var_05= c(rep(0,m))
msgarch_es_05= c(rep(0,m))
msgarch_var_025= c(rep(0,m))
msgarch_es_025= c(rep(0,m))
msgarch_vol= c(rep(0,m))

for(q in 1:m){
  
  start= q
  end= 999+q
  
  gar_fast1= log_ret[start:end]
  
  fit <- auto.arima(gar_fast1,d=0,max.p = 3,max.q = 0)
  pre_mean_garch= (predict(fit, 1))
  res_garch= fit$residuals
  
  
  ms2.garch.n= CreateSpec(variance.spec = list(model = "sGARCH"),
                          distribution.spec = list(distribution = "sstd"),
                          switch.spec = list(K = 2))
  fit.ml <- FitMCMC(spec = ms2.garch.n, data = res_garch)
  
  ms_garch= predict(fit.ml,nahead = 1)
  msgarch_vol[q]= ms_garch$vol
  
  e_forecast_01= Risk(fit.ml, alpha = 0.01, nahead = 1)
  e_forecast_05= Risk(fit.ml, alpha = 0.05, nahead = 1)
  e_forecast_025= Risk(fit.ml, alpha = 0.025, nahead = 1)
  
  msgarch_var_01[q]= e_forecast_01$VaR
  msgarch_es_01[q]= e_forecast_01$ES
  msgarch_var_05[q]= e_forecast_05$VaR
  msgarch_es_05[q]= e_forecast_05$ES
  
  msgarch_var_025[q]= e_forecast_025$VaR
  msgarch_es_025[q]= e_forecast_025$ES
  
  print(q)
  
}

bid_msgarch_var_01=  msgarch_var_01
bid_msgarch_es_01=  msgarch_es_01
bid_msgarch_var_05=  msgarch_var_05
bid_msgarch_es_05=  msgarch_es_05

bid_msgarch_var_025=  msgarch_var_025
bid_msgarch_es_025=  msgarch_es_025

msgarch_vol= msgarch_vol

write.csv(msgarch_vol,"msgarch_vol_new.csv")

write.csv(bid_msgarch_var_01,"bid_msgarch_var_01_new.csv")
write.csv(bid_msgarch_es_01,"bid_msgarch_es_01_new.csv")

write.csv(bid_msgarch_var_05,"bid_msgarch_var_05_new.csv")
write.csv(bid_msgarch_es_05,"bid_msgarch_es_05_new.csv")

write.csv(bid_msgarch_var_025,"bid_msgarch_var_025_new.csv")
write.csv(bid_msgarch_es_025,"bid_msgarch_es_025_new.csv")

msgarch_vol= read.csv("msgarch_vol_new.csv")
msgarch_vol= msgarch_vol[,-1]

bid_msgarch_var_01= read.csv("bid_msgarch_var_01_new.csv")
bid_msgarch_var_01= bid_msgarch_var_01[,-1]
bid_msgarch_es_01= read.csv("bid_msgarch_es_01_new.csv")
bid_msgarch_es_01= bid_msgarch_es_01[,-1]

bid_msgarch_var_05= read.csv("bid_msgarch_var_05_new.csv")
bid_msgarch_var_05= bid_msgarch_var_05[,-1]
bid_msgarch_es_05= read.csv("bid_msgarch_es_05_new.csv")
bid_msgarch_es_05= bid_msgarch_es_05[,-1]

bid_msgarch_var_025= read.csv("bid_msgarch_var_025_new.csv")
bid_msgarch_var_025= bid_msgarch_var_025[,-1]
bid_msgarch_es_025= read.csv("bid_msgarch_es_025_new.csv")
bid_msgarch_es_025= bid_msgarch_es_025[,-1]


# GAS Model

gas_var_01= c(rep(0,m))
gas_es_01= c(rep(0,m))
gas_var_05= c(rep(0,m))
gas_es_05= c(rep(0,m))
gas_var_025= c(rep(0,m))
gas_es_025= c(rep(0,m))
gas_vol= c(rep(0,m))

for(q in 1:m){
  
  start= q
  end= 999+q
  
  gar_fast1= log_ret[start:end]
  fit <- auto.arima(gar_fast1,d=0,max.p = 3,max.q = 0)
  pre_mean_garch= (predict(fit, 1))
  res_garch= fit$residuals
  
  
  GASSpec <- UniGASSpec(Dist = "sstd", GASPar = list(scale = TRUE))
  Fit <- UniGASFit(GASSpec,res_garch)
  gas_var_for_01 <- quantile(Fit, probs = 0.01)
  gas_es_for_01 <- ES(Fit, probs = 0.01)
  gas_var_for_025 <- quantile(Fit, probs = 0.025)
  gas_es_for_025 <- ES(Fit, probs = 0.025)
  gas_var_for_05 <- quantile(Fit, probs = 0.05)
  gas_es_for_05 <- ES(Fit, probs = 0.05)
  
  gas_var_01[q]= as.numeric(tail(gas_var_for_01,1))
  gas_var_025[q]= as.numeric(tail(gas_var_for_025,1))
  gas_var_05[q]= as.numeric(tail(gas_var_for_05,1))
  gas_es_01[q]= as.numeric(tail(gas_es_for_01,1))
  gas_es_025[q]= as.numeric(tail(gas_es_for_025,1))
  gas_es_05[q]= as.numeric(tail(gas_es_for_05,1))
  
  print(q)
}

bid_gas_var_01=  gas_var_01
bid_gas_es_01=  gas_es_01
bid_gas_var_05=  gas_var_05
bid_gas_es_05=  gas_es_05
bid_gas_var_025=  gas_var_025
bid_gas_es_025=  gas_es_025

write.csv(bid_gas_var_01,"bid_gas_var_01_new.csv")
write.csv(bid_gas_es_01,"bid_gas_es_01_new.csv")
write.csv(bid_gas_var_05,"bid_gas_var_05_new.csv")
write.csv(bid_gas_es_05,"bid_gas_es_05_new.csv")
write.csv(bid_gas_var_025,"bid_gas_var_025_new.csv")
write.csv(bid_gas_es_025,"bid_gas_es_025_new.csv")

bid_gas_var_01= read.csv("bid_gas_var_01_new.csv")
bid_gas_var_01= bid_gas_var_01[,-1]
bid_gas_es_01= read.csv("bid_gas_es_01_new.csv")
bid_gas_es_01= bid_gas_es_01[,-1]
bid_gas_var_05= read.csv("bid_gas_var_05_new.csv")
bid_gas_var_05= bid_gas_var_05[,-1]
bid_gas_es_05= read.csv("bid_gas_es_05_new.csv")
bid_gas_es_05= bid_gas_es_05[,-1]
bid_gas_var_025= read.csv("bid_gas_var_025_new.csv")
bid_gas_var_025= bid_gas_var_025[,-1]
bid_gas_es_025= read.csv("bid_gas_es_025_new.csv")
bid_gas_es_025= bid_gas_es_025[,-1]


# In sample estimate For C-RV with t copula and the scaling factor estimation

m1= 1000
insam_est_t= c(rep(0,m1))

train_fast_sam= pk_proxy[1:1000]
ecdf= pobs(train_fast_sam)
N= length(train_fast_sam)
#ecdf= (N/(N+1))*ecd
u1_t= ecdf[1:(N-1)] 
u2_t= ecdf[2:N]
u_t= cbind(u1_t,u2_t)
fit.ml= fitCopula(tCopula(), u_t, method="mpl",estimate.variance=FALSE)

n <- 1000
for (q in 1:1000) {
  
  u_t <- ecdf[q]
  U_t <- cCopula(cbind(u_t, runif(n)), copula = fit.ml@copula, inverse = TRUE)
  rea= U_t[,2]
  my_ecdf_inv_t = c(rep(0,n))
  for(i in 1:n){
    my_ecdf_inv_t[i] <- quantile(train_fast_sam, probs = rea[i])
  }
  insam_est_t[q]= mean(my_ecdf_inv_t)
}

insam_est_t= insam_est_t
write.csv(insam_est_t,"insam_est_t_new.csv")
insam_est_t= read.csv("insam_est_t_new.csv")
insam_est_t= insam_est_t[,-1]
scaling_factor_t= var(log_ret[1:1000])/mean(insam_est_t)


# Rolling window forecast for C-RV Model with t copula

t_mean_1= c(rep(0,m))

for(q in 1:m){
  
  start= q
  end= 999+q
  
  train_fast1= pk_proxy[start:end]
  ecdf= pobs(train_fast1)
  N= length(train_fast1)
  u1= ecdf[1:(N-1)]
  u2= ecdf[2:N]
  u= cbind(u1,u2)
  fit.ml= fitCopula(tCopula(), u, method="mpl",estimate.variance=FALSE)
  
  n <- 1000
  u_1 <- ecdf[1000]
  U <- cCopula(cbind(u_1, runif(n)), copula = fit.ml@copula, inverse = TRUE)
  rea= U[,2]
  my_ecdf_inv_1 = c(rep(0,n))
  for(i in 1:n){
    my_ecdf_inv_1[i] <- quantile(train_fast1, probs = rea[i])
  }
  t_mean_1[q]= mean(my_ecdf_inv_1)
  
  print(q)
}

bid_t_vol= (t_mean_1)
write.csv(bid_t_vol,"bid_t_vol_new.csv")
bid_t_vol= read.csv("bid_t_vol_new.csv")
bid_t_vol= bid_t_vol[,-1]
adj_bid_vol_t= (scaling_factor_t*bid_t_vol)
adj_bid_vol_t= sqrt(adj_bid_vol_t)


# in sample estimate CARR model and scaling factor

in_sam_ran= range[1:1000]
spec.gjrGARCH_range = ugarchspec(variance.model=list(model="sGARCH", garchOrder=c(1,1)), mean.model=list(armaOrder=c(0,0), include.mean=FALSE),distribution.model="norm")
e_garch_range <- ugarchfit(in_sam_ran, spec=spec.gjrGARCH_range)
est_range= e_garch_range@fit$var
scaling_carr= sd(log_ret[1:1000])/mean(est_range)


# Rolling window forecast by CARR model
carr_vol= c(rep(0,m))

for(q in 1:m){
  
  start= q
  end= 999+q
  
  train_fast1= range[start:end]
  spec.gjrGARCH_range = ugarchspec(variance.model=list(model="sGARCH", garchOrder=c(1,1)), mean.model=list(armaOrder=c(0,0), include.mean=FALSE),distribution.model="norm")
  e_garch_range <- ugarchfit(train_fast1, spec=spec.gjrGARCH_range)
  predi_garch_range= ugarchforecast(e_garch_range,n.ahead=1,data=train_fast1)
  fore= (predi_garch_range@forecast)
  carr_vol[q]= as.numeric(fore$sigma)
}

bid_carr_vol= (carr_vol)
write.csv(bid_carr_vol,"bid_carr_vol_new.csv")
bid_carr_vol= read.csv("bid_carr_vol_new.csv")
bid_carr_vol= bid_carr_vol[,-1]
bid_carr_vol= (bid_carr_vol)^2
adj_bid_carr_vol= scaling_carr*(bid_carr_vol)