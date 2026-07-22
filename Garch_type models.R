rm(list=ls()) 
library(dplyr)
library(MSGARCH)  
library(rugarch)
library(copula)
library(GAS)
#library(RobGARCHBoot)
library(esback)
library(forecast)


setwd("C:/Users/Tapan Kar/Documents/Bitcoin_copula")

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


# Rolling window forecast for GARCH-sstd Model

m= 1949
pre_garch_fast1=c(rep(0,m))
fit_mean_garch= c(rep(0,m))

for(q in 1:m){
  
  start= q
  end= 999+q
  
  gar_fast1= log_ret[start:end]
  fit <- auto.arima(gar_fast1,d=0,max.p = 3,max.q = 0)
  pre_mean_garch= (predict(fit, 1))
  res_garch= fit$residuals
  fit_mean_garch[q]= as.numeric(pre_mean_garch$pred)
  spec.gjrGARCH = ugarchspec(variance.model=list(model="sGARCH", garchOrder=c(1,1)), mean.model=list(armaOrder=c(0,0), include.mean=FALSE), distribution.model="sstd")
  e_garch <- ugarchfit(res_garch, spec=spec.gjrGARCH)
  e_forecast= ugarchforecast(e_garch,n.ahead=1,data=res_garch)
  fore= e_forecast@forecast
  pre_garch_fast1[q]= as.numeric(fore$sigmaFor)
  
}

garch_mean= fit_mean_garch
bid_garch= pre_garch_fast1
write.csv(bid_garch,"bid_garch.csv")
write.csv(garch_mean,"garch_mean.csv")
bid_garch= read.csv("bid_garch.csv")
bid_garch= bid_garch[,-1]
bid_mean= read.csv("garch_mean.csv")
bid_mean= bid_mean[,-1]

# Rolling window forecast for NAGARCH-sstd Model


pre_nagarch_fast1= c(rep(0,m))

for(q in 1:m){
  
  start= q
  end= 999+q
  
  gar_fast1= log_ret[start:end]
  fit <- auto.arima(gar_fast1,d=0,max.p = 3,max.q = 0)
  pre_mean_garch= (predict(fit, 1))
  res_garch= fit$residuals
  
  spec.gjrGARCH = ugarchspec(variance.model=list(model="fGARCH", garchOrder=c(1,1),submodel= "NAGARCH"), mean.model=list(armaOrder=c(0,0), include.mean=FALSE), distribution.model="sstd")
  e_garch <- ugarchfit(res_garch, spec=spec.gjrGARCH,solver = "hybrid")
  e_forecast= ugarchforecast(e_garch,n.ahead=1,data=res_garch)
  fore= e_forecast@forecast
  pre_nagarch_fast1[q]= as.numeric(fore$sigmaFor)
  
  print(q)
}

bid_nagarch= pre_nagarch_fast1
write.csv(bid_nagarch,"bid_nagarch.csv")
bid_nagarch= read.csv("bid_nagarch.csv")
bid_nagarch= bid_nagarch[,-1]

#GJR-GARCH-sstd Model

pre_gjrgarch_fast1=c(rep(0,m))
for(q in 1:m){
  
  start= q
  end= 999+q
  
  gar_fast1= log_ret[start:end]
  fit <- auto.arima(gar_fast1,d=0,max.p = 3,max.q = 0)
  res_gjrgarch= fit$residuals
  spec.garch = ugarchspec(variance.model=list(model="gjrGARCH", garchOrder=c(1,1)), mean.model=list(armaOrder=c(0,0), include.mean=FALSE), distribution.model="sstd")
  e_gjrgarch <- ugarchfit(res_gjrgarch, spec=spec.garch)
  e_forecast= ugarchforecast(e_gjrgarch,n.ahead=1,data=res_gjrgarch)
  fore= e_forecast@forecast
  pre_gjrgarch_fast1[q]= as.numeric(fore$sigmaFor)
  
  print(q)
}

bid_gjrgarch= pre_gjrgarch_fast1
write.csv(bid_gjrgarch,"bid_gjrgarch.csv")
bid_gjrgarch= read.csv("bid_gjrgarch.csv")
bid_gjrgarch= bid_gjrgarch[,-1]

# GARCH-ged Model

pre_garch_fast1=c(rep(0,m))
fit_mean_garch= c(rep(0,m))

for(q in 1:m){
  
  start= q
  end= 999+q
  
  gar_fast1= log_ret[start:end]
  fit <- auto.arima(gar_fast1,d=0,max.p = 3,max.q = 0)
  pre_mean_garch= (predict(fit, 1))
  res_garch= fit$residuals
  fit_mean_garch[q]= as.numeric(pre_mean_garch$pred)
  spec.gjrGARCH = ugarchspec(variance.model=list(model="sGARCH", garchOrder=c(1,1)), mean.model=list(armaOrder=c(0,0), include.mean=FALSE), distribution.model="ged")
  e_garch <- ugarchfit(res_garch, spec=spec.gjrGARCH)
  e_forecast= ugarchforecast(e_garch,n.ahead=1,data=res_garch)
  fore= e_forecast@forecast
  pre_garch_fast1[q]= as.numeric(fore$sigmaFor)
  
}

garch_mean_ged= fit_mean_garch
bid_garch_ged= pre_garch_fast1
write.csv(bid_garch_ged,"bid_garch_ged.csv")
write.csv(garch_mean_ged,"garch_mean_ged.csv")
bid_garch_ged= read.csv("bid_garch_ged.csv")
bid_garch_ged= bid_garch_ged[,-1]
bid_mean_ged= read.csv("garch_mean_ged.csv")
bid_mean_ged= bid_mean_ged[,-1]

# Rolling window forecast for NAGARCH-ged Model


pre_nagarch_fast1= c(rep(0,m))

for(q in 1:m){
  
  start= q
  end= 999+q
  
  gar_fast1= log_ret[start:end]
  fit <- auto.arima(gar_fast1,d=0,max.p = 3,max.q = 0)
  pre_mean_garch= (predict(fit, 1))
  res_garch= fit$residuals
  
  spec.gjrGARCH = ugarchspec(variance.model=list(model="fGARCH", garchOrder=c(1,1),submodel= "NAGARCH"), mean.model=list(armaOrder=c(0,0), include.mean=FALSE), distribution.model="ged")
  e_garch <- ugarchfit(res_garch, spec=spec.gjrGARCH,solver = "hybrid")
  e_forecast= ugarchforecast(e_garch,n.ahead=1,data=res_garch)
  fore= e_forecast@forecast
  pre_nagarch_fast1[q]= as.numeric(fore$sigmaFor)
  
}

bid_nagarch_ged= pre_nagarch_fast1
write.csv(bid_nagarch_ged,"bid_nagarch_ged.csv")
bid_nagarch_ged= read.csv("bid_nagarch_ged.csv")
bid_nagarch_ged= bid_nagarch_ged[,-1]

#GJR-GARCH-ged Model

pre_gjrgarch_fast1=c(rep(0,m))
for(q in 1:m){
  
  start= q
  end= 999+q
  
  gar_fast1= log_ret[start:end]
  fit <- auto.arima(gar_fast1,d=0,max.p = 3,max.q = 0)
  res_gjrgarch= fit$residuals
  spec.garch = ugarchspec(variance.model=list(model="gjrGARCH", garchOrder=c(1,1)), mean.model=list(armaOrder=c(0,0), include.mean=FALSE), distribution.model="ged")
  e_gjrgarch <- ugarchfit(res_gjrgarch, spec=spec.garch)
  e_forecast= ugarchforecast(e_gjrgarch,n.ahead=1,data=res_gjrgarch)
  fore= e_forecast@forecast
  pre_gjrgarch_fast1[q]= as.numeric(fore$sigmaFor)
  
  print(q)
  
}

bid_gjrgarch_ged= pre_gjrgarch_fast1
write.csv(bid_gjrgarch_ged,"bid_gjrgarch_ged.csv")
bid_gjrgarch_ged= read.csv("bid_gjrgarch_ged.csv")
bid_gjrgarch_ged= bid_gjrgarch_ged[,-1]



