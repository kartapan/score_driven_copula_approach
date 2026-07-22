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


# VaR with ged on the innovations
fit_ar= auto.arima(log_ret[1:1000],d=0,max.p = 3,max.q = 0)
spec.gjrGARCH = ugarchspec(variance.model=list(model="sGARCH", garchOrder=c(1,1)), mean.model=list(armaOrder=c(0,0), include.mean=FALSE),distribution.model="ged")
e_garch <- ugarchfit(fit_ar$residuals, spec=spec.gjrGARCH)

# VaR_ged for GARCH model
VaR_ged_garch =  (bid_garch_ged)*qdist("ged", p=0.05, mu = 0, sigma = 1, 
                                       shape=coef(e_garch)["shape"])

VaR_ged_nor_cop_ex =  (adj_bid_vol_nor_ex)*qdist("ged", p=0.05, mu = 0, sigma = 1,
                                                 shape=coef(e_garch)["shape"])

VaR_ged_nor_cop_ex_tcop =  (adj_bid_vol_nor_ex_tcop)*qdist("ged", p=0.05, mu = 0, sigma = 1,
                                                           shape=coef(e_garch)["shape"])



VaR_ged_nor_cop =  (adj_bid_vol_nor)*qdist("ged", p=0.05, mu = 0, sigma = 1,
                                           shape=coef(e_garch)["shape"])

VaR_ged_t_cop =  (adj_bid_vol_t)*qdist("ged", p=0.05, mu = 0, sigma = 1, 
                                       shape=coef(e_garch)["shape"])



VaR_ged_nagarch =  (bid_nagarch_ged)*qdist("ged", p=0.05, mu = 0, sigma = 1,
                                           shape=coef(e_garch)["shape"])
VaR_ged_gjrgarch =  (bid_gjrgarch_ged)*qdist("ged", p=0.05, mu = 0, sigma = 1, 
                                             shape=coef(e_garch)["shape"])

VaR_ged_carr= (adj_bid_carr_vol)*qdist("ged", p=0.05, mu = 0, sigma = 1, 
       shape=coef(e_garch)["shape"])

# VaR assuming sstd distribution on the innovations

fit_ar= auto.arima(log_ret[1:1000],d=0,max.p = 3,max.q = 0)
spec.gjrGARCH = ugarchspec(variance.model=list(model="sGARCH", garchOrder=c(1,1)), mean.model=list(armaOrder=c(0,0), include.mean=FALSE),distribution.model="sstd")
e_garch_sstd <- ugarchfit(fit_ar$residuals, spec=spec.gjrGARCH)


# VaR_sstd for GARCH model
VaR_sstd_garch =  (bid_garch)*qdist("sstd", p=0.05, mu = 0, sigma = 1, skew=coef(e_garch_sstd)["skew"],
                                    shape=coef(e_garch_sstd)["shape"])

# VaR_sstd for NAGARCH model

VaR_sstd_nagarch =  (bid_nagarch)*qdist("sstd", p=0.05, mu = 0, sigma = 1,skew=coef(e_garch_sstd)["skew"],
                                        shape=coef(e_garch_sstd)["shape"])

# VaR_sstd for C-RV with normal copula model


VaR_sstd_nor_cop =  (adj_bid_vol_nor)*qdist("sstd", p=0.05, mu = 0, sigma = 1,skew=coef(e_garch_sstd)["skew"],
                                            shape=coef(e_garch_sstd)["shape"])

# VaR_sstd for C-RV with t copula model

VaR_sstd_t_cop =  (adj_bid_vol_t)*qdist("sstd", p=0.05, mu = 0, sigma = 1, skew=coef(e_garch_sstd)["skew"],
                                        
                                        shape=coef(e_garch_sstd)["shape"])


VaR_sstd_nor_cop_ex =  (adj_bid_vol_nor_ex_sstd)*qdist("sstd", p=0.05, mu = 0, sigma = 1, skew=coef(e_garch_sstd)["skew"],
                                                       
                                                       shape=coef(e_garch_sstd)["shape"])

VaR_sstd_nor_cop_ex_tcop =  (adj_bid_vol_nor_ex_tcop_sstd)*qdist("sstd", p=0.05, mu = 0, sigma = 1, skew=coef(e_garch_sstd)["skew"],
                                                                 
                                                                 shape=coef(e_garch_sstd)["shape"])
# VaR_sstd for CARR model

VaR_sstd_carr =  (adj_bid_carr_vol)*qdist("sstd", p=0.05, mu = 0, sigma = 1,skew=coef(e_garch_sstd)["skew"],
                                          shape=coef(e_garch_sstd)["shape"])
# VaR_sstd GJR-GARCH model
VaR_sstd_gjrgarch =  (bid_gjrgarch)*qdist("sstd", p=0.05, mu = 0, sigma = 1, skew=coef(e_garch_sstd)["skew"],
                                          shape=coef(e_garch_sstd)["shape"])



test= log_ret[1001:2949]
actual= test-bid_mean


backtest_ged_nor_cop= BacktestVaR(data = actual, VaR = VaR_ged_nor_cop, alpha = 0.05)
backtest_ged_t_cop= BacktestVaR(data = actual, VaR = VaR_ged_t_cop, alpha = 0.05)

backtest_ged_nor_cop_ex= BacktestVaR(data = actual, VaR = VaR_ged_nor_cop_ex, alpha = 0.05)
backtest_ged_nor_cop_ex_tcop= BacktestVaR(data = actual, VaR = VaR_ged_nor_cop_ex_tcop, alpha = 0.05)

backtest_ged_garch= BacktestVaR(data = actual, VaR = VaR_ged_garch, alpha = 0.05)

backtest_ged_nagarch= BacktestVaR(data = actual, VaR = VaR_ged_nagarch, alpha = 0.05)
backtest_ged_gjrgarch= BacktestVaR(data = actual, VaR = VaR_ged_gjrgarch, alpha = 0.05)
backtest_gas= BacktestVaR(data = actual, VaR = bid_gas_var_05, alpha = 0.05)
backtest_msgarch= BacktestVaR(data = actual, VaR = bid_msgarch_var_05, alpha = 0.05)

backtest_sstd_nor_cop_ex= BacktestVaR(data = actual, VaR = VaR_sstd_nor_cop_ex, alpha = 0.05)
backtest_sstd_nor_cop_ex_tcop= BacktestVaR(data = actual, VaR = VaR_sstd_nor_cop_ex_tcop, alpha = 0.05)

backtest_sstd_nor_cop= BacktestVaR(data = actual, VaR = VaR_sstd_nor_cop, alpha = 0.05)

backtest_sstd_garch= BacktestVaR(data = actual, VaR = VaR_sstd_garch, alpha = 0.05)

backtest_sstd_carr= BacktestVaR(data = actual, VaR = VaR_sstd_carr, alpha = 0.05)

backtest_sstd_t_cop= BacktestVaR(data = actual, VaR = VaR_sstd_t_cop, alpha = 0.05)

backtest_sstd_nagarch= BacktestVaR(data = actual, VaR = VaR_sstd_nagarch, alpha = 0.05)

backtest_ged_carr= BacktestVaR(data = actual, VaR = VaR_ged_carr, alpha = 0.05)


backtest_sstd_gjrgarch= BacktestVaR(data = actual, VaR = VaR_sstd_gjrgarch, alpha = 0.05)


# UC Test
uc_ged_nor_cop_ex= (backtest_ged_nor_cop_ex$LRuc["Pvalue" ])
uc_ged_nor_cop_ex_tcop= (backtest_ged_nor_cop_ex_tcop$LRuc["Pvalue" ])
uc_ged_nor_cop= (backtest_ged_nor_cop$LRuc["Pvalue" ])
uc_ged_t_cop= (backtest_ged_t_cop$LRuc["Pvalue" ])
uc_ged_garch= backtest_ged_garch$LRuc["Pvalue" ]
uc_ged_nagarch= backtest_ged_nagarch$LRuc["Pvalue" ]
uc_ged_gjrgarch= backtest_ged_gjrgarch$LRuc["Pvalue" ]
uc_ged_carr= backtest_ged_carr$LRuc["Pvalue" ]
uc_msgarch= backtest_msgarch$LRuc["Pvalue" ]

uc_gas= backtest_gas$LRuc["Pvalue" ]

uc_sstd_nor_cop_ex= (backtest_sstd_nor_cop_ex$LRuc["Pvalue" ])
uc_sstd_nor_cop_ex_tcop= (backtest_sstd_nor_cop_ex_tcop$LRuc["Pvalue" ])
uc_sstd_nor_cop= (backtest_sstd_nor_cop$LRuc["Pvalue" ])
uc_sstd_t_cop= (backtest_sstd_t_cop$LRuc["Pvalue" ])
uc_sstd_garch= backtest_sstd_garch$LRuc["Pvalue" ]
uc_sstd_nagarch= backtest_sstd_nagarch$LRuc["Pvalue" ]
uc_sstd_gjrgarch= backtest_sstd_gjrgarch$LRuc["Pvalue" ]
uc_sstd_carr= backtest_sstd_carr$LRuc["Pvalue" ]



# CC Test
cc_ged_nor_cop_ex= (backtest_ged_nor_cop_ex$LRcc["Pvalue" ])
cc_ged_nor_cop_ex_tcop= (backtest_ged_nor_cop_ex_tcop$LRcc["Pvalue" ])

cc_ged_nor_cop= (backtest_ged_nor_cop$LRcc["Pvalue" ])
cc_ged_t_cop= (backtest_ged_t_cop$LRcc["Pvalue" ])
cc_ged_garch= backtest_ged_garch$LRcc["Pvalue" ]
cc_ged_nagarch= backtest_ged_nagarch$LRcc["Pvalue" ]
cc_ged_gjrgarch= backtest_ged_gjrgarch$LRcc["Pvalue" ]
cc_ged_carr= backtest_ged_carr$LRcc["Pvalue" ]
cc_msgarch= backtest_msgarch$LRcc["Pvalue" ]

cc_gas= backtest_gas$LRcc["Pvalue" ]

cc_sstd_nor_cop_ex= (backtest_sstd_nor_cop_ex$LRcc["Pvalue" ])
cc_sstd_nor_cop_ex_tcop= (backtest_sstd_nor_cop_ex_tcop$LRcc["Pvalue" ])
cc_sstd_nor_cop= (backtest_sstd_nor_cop$LRcc["Pvalue" ])
cc_sstd_t_cop= (backtest_sstd_t_cop$LRcc["Pvalue" ])
cc_sstd_garch= backtest_sstd_garch$LRcc["Pvalue" ]
cc_sstd_nagarch= backtest_sstd_nagarch$LRcc["Pvalue" ]
cc_sstd_gjrgarch= backtest_sstd_gjrgarch$LRcc["Pvalue" ]
cc_sstd_carr= backtest_sstd_carr$LRcc["Pvalue" ]


# DQ Test

DQ_ged_nor_cop_ex= as.numeric(backtest_ged_nor_cop_ex$DQ$pvalue)
DQ_ged_nor_cop_ex_tcop= as.numeric(backtest_ged_nor_cop_ex_tcop$DQ$pvalue)
DQ_ged_nor_cop= as.numeric(backtest_ged_nor_cop$DQ$pvalue)
DQ_ged_t_cop= as.numeric(backtest_ged_t_cop$DQ$pvalue)
DQ_ged_garch=as.numeric( backtest_ged_garch$DQ$pvalue)
DQ_ged_nagarch=as.numeric( backtest_ged_nagarch$DQ$pvalue)
DQ_ged_gjrgarch=as.numeric( backtest_ged_gjrgarch$DQ$pvalue)
DQ_ged_carr=as.numeric( backtest_ged_carr$DQ$pvalue)
DQ_msgarch=as.numeric( backtest_msgarch$DQ$pvalue)

DQ_gas=as.numeric( backtest_gas$DQ$pvalue)

DQ_sstd_nor_cop_ex= as.numeric(backtest_sstd_nor_cop_ex$DQ$pvalue)
DQ_sstd_nor_cop_ex_tcop= as.numeric(backtest_sstd_nor_cop_ex_tcop$DQ$pvalue)
DQ_sstd_nor_cop= as.numeric(backtest_sstd_nor_cop$DQ$pvalue)
DQ_sstd_t_cop= as.numeric(backtest_sstd_t_cop$DQ$pvalue)
DQ_sstd_garch=as.numeric( backtest_sstd_garch$DQ$pvalue)
DQ_sstd_nagarch=as.numeric( backtest_sstd_nagarch$DQ$pvalue)
DQ_sstd_gjrgarch=as.numeric( backtest_sstd_gjrgarch$DQ$pvalue)
DQ_sstd_carr=as.numeric( backtest_sstd_carr$DQ$pvalue)



# QL Value

QL_ged_nor_cop_ex= as.numeric(backtest_ged_nor_cop_ex$Loss$Loss)
QL_ged_nor_cop_ex_tcop= as.numeric(backtest_ged_nor_cop_ex_tcop$Loss$Loss)

QL_ged_nor_cop= as.numeric(backtest_ged_nor_cop$Loss$Loss)
QL_ged_t_cop= as.numeric(backtest_ged_t_cop$Loss$Loss)
QL_ged_garch=as.numeric( backtest_ged_garch$Loss$Loss)
QL_ged_nagarch=as.numeric( backtest_ged_nagarch$Loss$Loss)
QL_ged_gjrgarch=as.numeric( backtest_ged_gjrgarch$Loss$Loss)
QL_ged_carr=as.numeric( backtest_ged_carr$Loss$Loss)
QL_msgarch=as.numeric( backtest_msgarch$Loss$Loss)

QL_gas=as.numeric( backtest_gas$Loss$Loss)

QL_sstd_nor_cop_ex= as.numeric(backtest_sstd_nor_cop_ex$Loss$Loss)
QL_sstd_nor_cop_ex_tcop= as.numeric(backtest_sstd_nor_cop_ex_tcop$Loss$Loss)
QL_sstd_nor_cop= as.numeric(backtest_sstd_nor_cop$Loss$Loss)
QL_sstd_t_cop= as.numeric(backtest_sstd_t_cop$Loss$Loss)
QL_sstd_garch=as.numeric( backtest_sstd_garch$Loss$Loss)
QL_sstd_nagarch=as.numeric( backtest_sstd_nagarch$Loss$Loss)
QL_sstd_gjrgarch=as.numeric( backtest_sstd_gjrgarch$Loss$Loss)
QL_sstd_carr=as.numeric( backtest_sstd_carr$Loss$Loss)



# AE Test

AE_ged_nor_cop_ex= as.numeric(backtest_ged_nor_cop_ex$AE)
AE_ged_nor_cop_ex_tcop= as.numeric(backtest_ged_nor_cop_ex_tcop$AE)
AE_ged_nor_cop= as.numeric(backtest_ged_nor_cop$AE)
AE_ged_t_cop= as.numeric(backtest_ged_t_cop$AE)
AE_ged_garch=as.numeric( backtest_ged_garch$AE)
AE_ged_nagarch=as.numeric( backtest_ged_nagarch$AE)
AE_ged_gjrgarch=as.numeric( backtest_ged_gjrgarch$AE)
AE_ged_carr=as.numeric( backtest_ged_carr$AE)
AE_msgarch=as.numeric( backtest_msgarch$AE)

AE_gas=as.numeric( backtest_gas$AE)

AE_sstd_nor_cop_ex= as.numeric(backtest_sstd_nor_cop_ex$AE)
AE_sstd_nor_cop_ex_tcop= as.numeric(backtest_sstd_nor_cop_ex_tcop$AE)
AE_sstd_nor_cop= as.numeric(backtest_sstd_nor_cop$AE)
AE_sstd_t_cop= as.numeric(backtest_sstd_t_cop$AE)
AE_sstd_garch=as.numeric( backtest_sstd_garch$AE)
AE_sstd_nagarch=as.numeric( backtest_sstd_nagarch$AE)
AE_sstd_gjrgarch=as.numeric( backtest_sstd_gjrgarch$AE)
AE_sstd_carr=as.numeric( backtest_sstd_carr$AE)


# Expected Shortfall and McF Test

f1 = function(x) qdist("sstd", p=x, mu = 0, sigma = 1,skew=coef(e_garch_sstd)["skew"],
                       shape=coef(e_garch_sstd)["shape"])

ES_sstd_garch = (bid_garch)*integrate(f1, 0, 0.05)$value/0.05

# McF test
mcf_sstd_garch= (ESTest(0.05, actual, ES_sstd_garch, VaR_sstd_garch, boot = TRUE))



f2 = function(x) qdist("sstd", p=x, mu = 0, sigma = 1,skew=coef(e_garch_sstd)["skew"],
                       shape=coef(e_garch_sstd)["shape"])
ES_sstd_nor_vol = (adj_bid_vol_nor)*integrate(f2, 0, 0.05)$value/0.05
# McF test
mcf_sstd_nor_cop= (ESTest(0.05, actual, ES_sstd_nor_vol, VaR_sstd_nor_cop, boot = TRUE))



f4 = function(x) qdist("sstd", p=x, mu = 0, sigma = 1,skew=coef(e_garch_sstd)["skew"],
                       shape=coef(e_garch_sstd)["shape"])
ES_sstd_t_vol = (adj_bid_vol_t)*integrate(f4, 0, 0.05)$value/0.05
# McF test

mcf_sstd_t_cop=(ESTest(0.05, actual, ES_sstd_t_vol,VaR_sstd_t_cop, boot = TRUE))

# McF test




f3 = function(x) qdist("sstd", p=x, mu = 0, sigma = 1,skew=coef(e_garch_sstd)["skew"],
                       shape=coef(e_garch_sstd)["shape"])
ES_sstd_carr = (adj_bid_carr_vol)*integrate(f3, 0, 0.05)$value/0.05
# McF test
mcf_sstd_carr= (ESTest(0.05, actual, ES_sstd_carr, VaR_sstd_carr, boot = TRUE))

f5 = function(x) qdist("sstd", p=x, mu = 0, sigma = 1,skew=coef(e_garch_sstd)["skew"],
                       shape=coef(e_garch_sstd)["shape"])
ES_sstd_nagarch = (bid_nagarch)*integrate(f5, 0, 0.05)$value/0.05
# McF test
mcf_sstd_nagarch= (ESTest(0.05, actual, ES_sstd_nagarch, VaR_sstd_nagarch, boot = TRUE))

# McF test
mcf_msgarch=(ESTest(0.05, actual, bid_msgarch_es_05, bid_msgarch_var_05, boot = TRUE))

mcf_gas =(ESTest(0.05, test, bid_gas_es_05, bid_gas_var_05, boot = TRUE))

f6 = function(x) qdist("sstd", p=x, mu = 0, sigma = 1,skew=coef(e_garch_sstd)["skew"],
                       shape=coef(e_garch_sstd)["shape"])

ES_sstd_gjrgarch = (bid_gjrgarch)*integrate(f6, 0, 0.05)$value/0.05

# McF test
mcf_sstd_gjrgarch=(ESTest(0.05, actual, ES_sstd_gjrgarch, VaR_sstd_gjrgarch, boot = TRUE))



f1_ged = function(x) qdist("ged", p=x, mu = 0, sigma = 1,
                           shape=coef(e_garch)["shape"])

ES_ged_garch = (bid_garch_ged)*integrate(f1_ged, 0, 0.05)$value/0.05

# McF test
mcf_ged_garch= (ESTest(0.05, actual, ES_ged_garch, VaR_ged_garch, boot = TRUE))



f2_ged = function(x) qdist("ged", p=x, mu = 0, sigma = 1,
                           shape=coef(e_garch)["shape"])
ES_ged_nor_vol = (adj_bid_vol_nor)*integrate(f2_ged, 0, 0.05)$value/0.05
# McF test
mcf_ged_nor_cop= (ESTest(0.05, actual, ES_ged_nor_vol, VaR_ged_nor_cop, boot = TRUE))



f4_ged = function(x) qdist("ged", p=x, mu = 0, sigma = 1,
                           shape=coef(e_garch)["shape"])
ES_ged_t_vol = (adj_bid_vol_t)*integrate(f4_ged, 0, 0.05)$value/0.05
# McF test

mcf_ged_t_cop=(ESTest(0.05, actual, ES_ged_t_vol,VaR_ged_t_cop, boot = TRUE))

f3_ged = function(x) qdist("ged", p=x, mu = 0, sigma = 1,
                           shape=coef(e_garch)["shape"])
ES_ged_carr = (adj_bid_carr_vol)*integrate(f3_ged, 0, 0.05)$value/0.05
# McF test
mcf_ged_carr= (ESTest(0.05, actual, ES_ged_carr, VaR_ged_carr, boot = TRUE))

f5_ged = function(x) qdist("ged", p=x, mu = 0, sigma = 1,
                           shape=coef(e_garch)["shape"])
ES_ged_nagarch = (bid_nagarch_ged)*integrate(f5_ged, 0, 0.05)$value/0.05
# McF test
mcf_ged_nagarch= (ESTest(0.05, actual, ES_ged_nagarch, VaR_ged_nagarch, boot = TRUE))

f6_ged = function(x) qdist("ged", p=x, mu = 0, sigma = 1,
                           shape=coef(e_garch)["shape"])

ES_ged_gjrgarch = (bid_gjrgarch_ged)*integrate(f6_ged, 0, 0.05)$value/0.05

# McF test
mcf_ged_gjrgarch=(ESTest(0.05, actual, ES_ged_gjrgarch, VaR_ged_gjrgarch, boot = TRUE))

# Expected Shortfall and McF Test

f2_sstd = function(x) qdist("sstd", p=x, mu = 0, sigma = 1,skew=coef(e_garch_sstd)["skew"],
                       shape=coef(e_garch_sstd)["shape"])
ES_sstd_nor_vol_ex = (adj_bid_vol_nor_ex)*integrate(f2_sstd, 0, 0.05)$value/0.05
# McF test
mcf_sstd_nor_cop_ex= (ESTest(0.05, actual, ES_sstd_nor_vol_ex, VaR_sstd_nor_cop_ex, boot = TRUE))

f3_sstd = function(x) qdist("sstd", p=x, mu = 0, sigma = 1,skew=coef(e_garch_sstd)["skew"],
                            shape=coef(e_garch_sstd)["shape"])
ES_sstd_nor_vol_ex_tcop = (adj_bid_vol_nor_ex_tcop)*integrate(f3_sstd, 0, 0.05)$value/0.05
# McF test
mcf_sstd_nor_cop_ex_tcop= (ESTest(0.05, actual, ES_sstd_nor_vol_ex_tcop, VaR_sstd_nor_cop_ex_tcop, boot = TRUE))

f2_ged = function(x) qdist("ged", p=x, mu = 0, sigma = 1,
                            shape=coef(e_garch)["shape"])
ES_ged_nor_vol_ex = (adj_bid_vol_nor_ex)*integrate(f2_ged, 0, 0.05)$value/0.05
# McF test
mcf_ged_nor_cop_ex= (ESTest(0.05, actual, ES_ged_nor_vol_ex, VaR_ged_nor_cop_ex, boot = TRUE))

f3_ged = function(x) qdist("ged", p=x, mu = 0, sigma = 1,
                            shape=coef(e_garch)["shape"])
ES_ged_nor_vol_ex_tcop = (adj_bid_vol_nor_ex_tcop)*integrate(f3_ged, 0, 0.05)$value/0.05
# McF test
mcf_ged_nor_cop_ex_tcop= (ESTest(0.05, actual, ES_sstd_nor_vol_ex_tcop, VaR_sstd_nor_cop_ex_tcop, boot = TRUE))



# McF Test

McF_p_ged_nor_cop_ex= mcf_ged_nor_cop_ex$p.value
McF_p_ged_nor_cop_ex_tcop= mcf_ged_nor_cop_ex_tcop$p.value

McF_p_ged_nor_cop= mcf_ged_nor_cop$p.value
McF_p_ged_t_cop= mcf_ged_t_cop$p.value
McF_p_ged_garch= mcf_ged_garch$p.value
McF_p_ged_nagarch= mcf_ged_nagarch$p.value
McF_p_ged_gjrgarch= mcf_ged_gjrgarch$p.value
McF_p_ged_carr= mcf_ged_carr$p.value
McF_p_msgarch= mcf_msgarch$p.value

McF_p_gas= mcf_gas$p.value
McF_p_sstd_nor_cop= mcf_sstd_nor_cop$p.value
McF_p_sstd_t_cop= mcf_sstd_t_cop$p.value
McF_p_sstd_garch= mcf_sstd_garch$p.value
McF_p_sstd_nagarch= mcf_sstd_nagarch$p.value
McF_p_sstd_gjrgarch= mcf_sstd_gjrgarch$p.value
McF_p_sstd_carr= mcf_sstd_carr$p.value

McF_p_sstd_nor_cop_ex= mcf_sstd_nor_cop_ex$p.value
McF_p_sstd_nor_cop_ex_tcop= mcf_sstd_nor_cop_ex_tcop$p.value

# NF Test

NF_sstd_nor_cop_ex= cc_backtest(actual, VaR_sstd_nor_cop_ex, ES_sstd_nor_vol_ex, alpha=0.05)

NF_sstd_nor_cop_ex_tcop= cc_backtest(actual, VaR_sstd_nor_cop_ex_tcop, ES_sstd_nor_vol_ex_tcop, alpha=0.05)
NF_sstd_nor_cop= cc_backtest(actual, VaR_sstd_nor_cop, ES_sstd_nor_vol, alpha=0.05)
NF_sstd_t_cop= cc_backtest(actual, VaR_sstd_t_cop, ES_sstd_t_vol, alpha=0.05)
NF_sstd_garch= cc_backtest(actual, VaR_sstd_garch, ES_sstd_garch, alpha = 0.05)
NF_sstd_gjrgarch= cc_backtest(actual, VaR_sstd_gjrgarch, ES_sstd_gjrgarch,alpha = 0.05)
NF_sstd_nagarch= cc_backtest(actual, VaR_sstd_nagarch, ES_sstd_nagarch,alpha = 0.05)
NF_sstd_carr= cc_backtest(actual, VaR_sstd_carr, ES_sstd_carr, alpha=0.05)

NF_ged_nor_cop_ex= cc_backtest(actual, VaR_ged_nor_cop_ex, ES_ged_nor_vol_ex, alpha=0.05)

NF_ged_nor_cop_ex_tcop= cc_backtest(actual, VaR_ged_nor_cop_ex_tcop, ES_ged_nor_vol_ex_tcop, alpha=0.05)
NF_msgarch= cc_backtest(actual, bid_msgarch_var_05, bid_msgarch_es_05, alpha=0.05)
NF_gas= cc_backtest(actual, bid_gas_var_05, bid_gas_es_05, alpha=0.05)

NF_ged_nor_cop= cc_backtest(actual, VaR_ged_nor_cop, ES_ged_nor_vol, alpha=0.05)
NF_ged_t_cop= cc_backtest(actual, VaR_ged_t_cop, ES_ged_t_vol, alpha=0.05)
NF_ged_garch= cc_backtest(actual, VaR_ged_garch, ES_ged_garch, alpha = 0.05)
NF_ged_gjrgarch= cc_backtest(actual, VaR_ged_gjrgarch, ES_ged_gjrgarch,alpha = 0.05)
NF_ged_nagarch= cc_backtest(actual, VaR_ged_nagarch, ES_ged_nagarch,alpha = 0.05)
NF_ged_carr= cc_backtest(actual, VaR_ged_carr, ES_ged_carr, alpha=0.05)

#NF p-value

NF_p_ged_nor_cop_ex= NF_ged_nor_cop_ex$pvalue_twosided_simple
NF_p_ged_nor_cop_ex_tcop= NF_ged_nor_cop_ex_tcop$pvalue_twosided_simple
NF_p_ged_nor_cop= NF_ged_nor_cop$pvalue_twosided_simple
NF_p_ged_t_cop= NF_ged_t_cop$pvalue_twosided_simple
NF_p_ged_garch= NF_ged_garch$pvalue_twosided_simple
NF_p_ged_nagarch= NF_ged_nagarch$pvalue_twosided_simple
NF_p_ged_gjrgarch= NF_ged_gjrgarch$pvalue_twosided_simple
NF_p_ged_carr= NF_ged_carr$pvalue_twosided_simple
NF_p_msgarch= NF_msgarch$pvalue_twosided_simple

NF_p_gas= NF_gas$pvalue_twosided_simple
NF_p_sstd_nor_cop= NF_sstd_nor_cop$pvalue_twosided_simple
NF_p_sstd_t_cop= NF_sstd_t_cop$pvalue_twosided_simple
NF_p_sstd_garch= NF_sstd_garch$pvalue_twosided_simple
NF_p_sstd_nagarch= NF_sstd_nagarch$pvalue_twosided_simple
NF_p_sstd_gjrgarch= NF_sstd_gjrgarch$pvalue_twosided_simple
NF_p_sstd_carr= NF_sstd_carr$pvalue_twosided_simple
NF_p_sstd_nor_cop_ex= NF_sstd_nor_cop_ex$pvalue_twosided_simple
NF_p_sstd_nor_cop_ex_tcop= NF_sstd_nor_cop_ex_tcop$pvalue_twosided_simple

# BD Test

BD_sstd_nor_cop_ex= esr_backtest(actual, VaR_sstd_nor_cop_ex, ES_sstd_nor_vol_ex, alpha=0.05,version = 1)
BD_sstd_nor_cop_ex_tcop= esr_backtest(actual, VaR_sstd_nor_cop_ex_tcop, ES_sstd_nor_vol_ex_tcop, alpha=0.05,version = 1)
BD_sstd_nor_cop= esr_backtest(actual, VaR_sstd_nor_cop, ES_sstd_nor_vol, alpha=0.05,version = 1)
BD_sstd_t_cop= esr_backtest(actual, VaR_sstd_t_cop, ES_sstd_t_vol, alpha=0.05,version = 1)
BD_sstd_garch= esr_backtest(actual, VaR_sstd_garch, ES_sstd_garch, alpha = 0.05,version = 1)
BD_sstd_gjrgarch= esr_backtest(actual, VaR_sstd_gjrgarch, ES_sstd_gjrgarch,alpha = 0.05,version = 1)
BD_sstd_nagarch= esr_backtest(actual, VaR_sstd_nagarch, ES_sstd_nagarch,alpha = 0.05,version = 1)
BD_sstd_carr= esr_backtest(actual, VaR_sstd_carr, ES_sstd_carr, alpha=0.05,version = 1)
BD_msgarch= esr_backtest(actual, bid_msgarch_var_05, bid_msgarch_es_05, alpha=0.05,version = 1)
BD_gas= esr_backtest(actual, bid_gas_var_05, bid_gas_es_05, alpha=0.05,version = 1)

BD_ged_nor_cop_ex= esr_backtest(actual, VaR_ged_nor_cop_ex, ES_ged_nor_vol_ex, alpha=0.05,version = 1)
BD_ged_nor_cop_ex_tcop= esr_backtest(actual, VaR_ged_nor_cop_ex_tcop, ES_ged_nor_vol_ex_tcop, alpha=0.05,version = 1)
BD_ged_nor_cop= esr_backtest(actual, VaR_ged_nor_cop, ES_ged_nor_vol, alpha=0.05,version = 1)
BD_ged_t_cop= esr_backtest(actual, VaR_ged_t_cop, ES_ged_t_vol, alpha=0.05,version = 1)
BD_ged_garch= esr_backtest(actual, VaR_ged_garch, ES_ged_garch, alpha = 0.05,version = 1)
BD_ged_gjrgarch= esr_backtest(actual, VaR_ged_gjrgarch, ES_ged_gjrgarch,alpha = 0.05,version = 1)
BD_ged_nagarch= esr_backtest(actual, VaR_ged_nagarch, ES_ged_nagarch,alpha = 0.05,version = 1)
BD_ged_carr= esr_backtest(actual, VaR_ged_carr, ES_ged_carr, alpha=0.05,version = 1)


# BD Test p-value

BD_p_ged_nor_cop_ex= BD_ged_nor_cop_ex$pvalue_twosided_asymptotic
BD_p_ged_nor_cop_ex_tcop= BD_ged_nor_cop_ex_tcop$pvalue_twosided_asymptotic
BD_p_ged_nor_cop= BD_ged_nor_cop$pvalue_twosided_asymptotic
BD_p_ged_t_cop= BD_ged_t_cop$pvalue_twosided_asymptotic
BD_p_ged_garch= BD_ged_garch$pvalue_twosided_asymptotic
BD_p_ged_nagarch= BD_ged_nagarch$pvalue_twosided_asymptotic
BD_p_ged_gjrgarch= BD_ged_gjrgarch$pvalue_twosided_asymptotic
BD_p_ged_carr= BD_ged_carr$pvalue_twosided_asymptotic
BD_p_msgarch= BD_msgarch$pvalue_twosided_asymptotic
BD_p_gas= BD_gas$pvalue_twosided_asymptotic

BD_p_sstd_nor_cop_ex= BD_sstd_nor_cop_ex$pvalue_twosided_asymptotic
BD_p_sstd_nor_cop_ex_tcop= BD_sstd_nor_cop_ex_tcop$pvalue_twosided_asymptotic
BD_p_sstd_nor_cop= BD_sstd_nor_cop$pvalue_twosided_asymptotic
BD_p_sstd_t_cop= BD_sstd_t_cop$pvalue_twosided_asymptotic
BD_p_sstd_garch= BD_sstd_garch$pvalue_twosided_asymptotic
BD_p_sstd_nagarch= BD_sstd_nagarch$pvalue_twosided_asymptotic
BD_p_sstd_gjrgarch= BD_sstd_gjrgarch$pvalue_twosided_asymptotic
BD_p_sstd_carr= BD_sstd_carr$pvalue_twosided_asymptotic


# FZL Function

FZL_sstd_nor_cop_ex= mean(FZLoss(actual, VaR_sstd_nor_cop_ex, ES_sstd_nor_vol_ex, alpha=0.05))
FZL_sstd_nor_cop_ex_tcop= mean(FZLoss(actual, VaR_sstd_nor_cop_ex_tcop, ES_sstd_nor_vol_ex_tcop, alpha=0.05))
FZL_sstd_nor_cop= mean(FZLoss(actual, VaR_sstd_nor_cop, ES_sstd_nor_vol, alpha=0.05))
FZL_sstd_t_cop= mean(FZLoss(actual, VaR_sstd_t_cop, ES_sstd_t_vol, alpha=0.05))
FZL_sstd_garch= mean(FZLoss(actual, VaR_sstd_garch, ES_sstd_garch, alpha = 0.05))
FZL_sstd_gjrgarch= mean(FZLoss(actual, VaR_sstd_gjrgarch, ES_sstd_gjrgarch,alpha = 0.05))
FZL_sstd_nagarch= mean(FZLoss(actual, VaR_sstd_nagarch, ES_sstd_nagarch,alpha = 0.05))
FZL_sstd_carr= mean(FZLoss(actual, VaR_sstd_carr, ES_sstd_carr, alpha=0.05))
FZL_msgarch= mean(FZLoss(actual, bid_msgarch_var_05, bid_msgarch_es_05, alpha=0.05))
FZL_gas= mean(FZLoss(actual, bid_gas_var_05, bid_gas_es_05, alpha=0.05))

FZL_ged_nor_cop_ex= mean(FZLoss(actual, VaR_ged_nor_cop_ex, ES_ged_nor_vol_ex, alpha=0.05))
FZL_ged_nor_cop_ex_tcop= mean(FZLoss(actual, VaR_ged_nor_cop_ex_tcop, ES_ged_nor_vol_ex_tcop, alpha=0.05))
FZL_ged_nor_cop= mean(FZLoss(actual, VaR_ged_nor_cop, ES_ged_nor_vol, alpha=0.05))
FZL_ged_t_cop= mean(FZLoss(actual, VaR_ged_t_cop, ES_ged_t_vol, alpha=0.05))
FZL_ged_garch= mean(FZLoss(actual, VaR_ged_garch, ES_ged_garch, alpha = 0.05))
FZL_ged_gjrgarch= mean(FZLoss(actual, VaR_ged_gjrgarch, ES_ged_gjrgarch,alpha = 0.05))
FZL_ged_nagarch= mean(FZLoss(actual, VaR_ged_nagarch, ES_ged_nagarch,alpha = 0.05))
FZL_ged_carr= mean(FZLoss(actual, VaR_ged_carr, ES_ged_carr, alpha=0.05))


AE = rbind(AE_ged_nor_cop_ex,AE_ged_nor_cop_ex_tcop,AE_ged_nor_cop,AE_ged_t_cop,AE_ged_garch,AE_ged_nagarch,AE_ged_gjrgarch,AE_ged_carr,AE_msgarch,AE_gas,AE_sstd_nor_cop_ex,AE_sstd_nor_cop_ex_tcop,AE_sstd_nor_cop,AE_sstd_t_cop,AE_sstd_garch,AE_sstd_nagarch,AE_sstd_gjrgarch,AE_sstd_carr)
UC= rbind(uc_ged_nor_cop_ex, uc_ged_nor_cop_ex_tcop,uc_ged_nor_cop,uc_ged_t_cop,uc_ged_garch,uc_ged_nagarch,uc_ged_gjrgarch,uc_ged_carr,uc_msgarch,uc_gas,uc_sstd_nor_cop_ex, uc_sstd_nor_cop_ex_tcop,uc_sstd_nor_cop,uc_sstd_t_cop,uc_sstd_garch,uc_sstd_nagarch,uc_sstd_gjrgarch,uc_sstd_carr)
CC= rbind(cc_ged_nor_cop_ex, cc_ged_nor_cop_ex_tcop,cc_ged_nor_cop,cc_ged_t_cop,cc_ged_garch,cc_ged_nagarch,cc_ged_gjrgarch,cc_ged_carr,cc_msgarch,cc_gas,cc_sstd_nor_cop_ex, cc_sstd_nor_cop_ex_tcop,cc_sstd_nor_cop,cc_sstd_t_cop,cc_sstd_garch,cc_sstd_nagarch,cc_sstd_gjrgarch,cc_sstd_carr)
DQ= rbind(DQ_ged_nor_cop_ex, DQ_ged_nor_cop_ex_tcop,DQ_ged_nor_cop,DQ_ged_t_cop,DQ_ged_garch,DQ_ged_nagarch,DQ_ged_gjrgarch,DQ_ged_carr,DQ_msgarch,DQ_gas,DQ_sstd_nor_cop_ex, DQ_sstd_nor_cop_ex_tcop,DQ_sstd_nor_cop,DQ_sstd_t_cop,DQ_sstd_garch,DQ_sstd_nagarch,DQ_sstd_gjrgarch,DQ_sstd_carr)
McF= rbind(McF_p_ged_nor_cop_ex,McF_p_ged_nor_cop_ex_tcop,McF_p_ged_nor_cop,McF_p_ged_t_cop,McF_p_ged_garch,McF_p_ged_nagarch,McF_p_ged_gjrgarch,McF_p_ged_carr,McF_p_msgarch,McF_p_gas,McF_p_sstd_nor_cop_ex,McF_p_sstd_nor_cop_ex_tcop,McF_p_sstd_nor_cop,McF_p_sstd_t_cop,McF_p_sstd_garch,McF_p_sstd_nagarch,McF_p_sstd_gjrgarch,McF_p_sstd_carr)
NF= rbind(NF_p_ged_nor_cop_ex, NF_p_ged_nor_cop_ex_tcop,NF_p_ged_nor_cop,NF_p_ged_t_cop,NF_p_ged_garch,NF_p_ged_nagarch,NF_p_ged_gjrgarch,NF_p_ged_carr,NF_p_msgarch,NF_p_gas,NF_p_sstd_nor_cop_ex, NF_p_sstd_nor_cop_ex_tcop,NF_p_sstd_nor_cop,NF_p_sstd_t_cop,NF_p_sstd_garch,NF_p_sstd_nagarch,NF_p_sstd_gjrgarch,NF_p_sstd_carr)
BD= rbind(BD_p_ged_nor_cop_ex, BD_p_ged_nor_cop_ex_tcop,BD_p_ged_nor_cop,BD_p_ged_t_cop,BD_p_ged_garch,BD_p_ged_nagarch,BD_p_ged_gjrgarch,BD_p_ged_carr,BD_p_msgarch,BD_p_gas,BD_p_sstd_nor_cop_ex, BD_p_sstd_nor_cop_ex_tcop,BD_p_sstd_nor_cop,BD_p_sstd_t_cop,BD_p_sstd_garch,BD_p_sstd_nagarch,BD_p_sstd_gjrgarch,BD_p_sstd_carr)
QL= rbind(QL_ged_nor_cop_ex,QL_ged_nor_cop_ex_tcop,QL_ged_nor_cop,QL_ged_t_cop,QL_ged_garch,QL_ged_nagarch,QL_ged_gjrgarch,QL_ged_carr,QL_msgarch,QL_gas,QL_sstd_nor_cop_ex,QL_sstd_nor_cop_ex_tcop,QL_sstd_nor_cop,QL_sstd_t_cop,QL_sstd_garch,QL_sstd_nagarch,QL_sstd_gjrgarch,QL_sstd_carr)
FZL= rbind(FZL_ged_nor_cop_ex,FZL_ged_nor_cop_ex_tcop,FZL_ged_nor_cop,FZL_ged_t_cop,FZL_ged_garch,FZL_ged_nagarch,FZL_ged_gjrgarch,FZL_ged_carr,FZL_msgarch,FZL_gas,FZL_sstd_nor_cop_ex,FZL_sstd_nor_cop_ex_tcop,FZL_sstd_nor_cop,FZL_sstd_t_cop,FZL_sstd_garch,FZL_sstd_nagarch,FZL_sstd_gjrgarch,FZL_sstd_carr)

Table= cbind(AE,UC,CC,DQ,McF,NF,BD,QL,FZL)

write.csv(Table, "Eth_Table_05.csv")
