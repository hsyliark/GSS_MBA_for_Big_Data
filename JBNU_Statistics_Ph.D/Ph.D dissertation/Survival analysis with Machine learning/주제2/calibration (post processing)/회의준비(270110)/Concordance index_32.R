# reference : https://www.erikdrysdale.com/survConcordance/

## Function for the concordance index (C-Index)

# Function for the i'th concordance
cindex_i <- function(So,eta,i) {
  tt_i <- So[i,1]
  dd_i <- So[i,2]
  idx.k <- which(So[,1] > tt_i)
  conc <- sum(eta[i] > eta[idx.k]  )
  disc <- sum(eta[i] < eta[idx.k]  )
  return(c(conc,disc))
}

# Wrapper for total concordance
cindex <- function(So,eta) {
  conc.disc <- c(0,0)
  for (i in which(So[,2] == 1)) {
    conc.disc <- conc.disc + cindex_i(So,eta,i)
  }
  names(conc.disc) <- c('concordant','discordant')
  return(conc.disc)
}

# Example of the 'veteran' data
library(survival)
So <- with(veteran,Surv(time,status==1))
X <- model.matrix(~factor(trt)+karno+diagtime+age+factor(prior),data=veteran)[,-1]
eta <- predict(coxph(So ~ X))
Som <- as.matrix(So)
Som[,1] <- Som[,1] + (1-Som[,2])*min(Som[,1])/2
survConcordance.fit(So, eta)[1:2]
cindex(Som, eta)
concordance(coxph(So ~ X))


## Equation (2)

sigmoid <- function(x) { 1/(1+exp(-x)) }

l_eta_i <- function(So,eta,i) {
  tt_i <- So[i,1]
  dd_i <- So[i,2]
  idx.k.i <- which(So[,1] > tt_i)
  loss.i <- sum(1 + log( sigmoid(eta[i] - eta[idx.k.i]) )/log(2) )
  return(loss.i)
}

l_eta <- function(So, eta) {
  loss <- 0
  for (i in which(So[,2] == 1)) {
    loss <- loss + l_eta_i(So,eta,i)
  }
  return(-loss / nrow(So)^2)
}


## Equation (3)

sigmoid2 <- function(x) { 1/(1+exp(x)) }

dl_eta_i <- function(eta,So,i) {
  tt_i <- So[i,1]
  dd_i <- So[i,2]
  idx.k <- which(So[,1] > tt_i)
  idx.j <- which(tt_i > So[,1] & So[,2]==1) 
  res.i <- dd_i*sum(sigmoid2(eta[i] - eta[idx.k])) - sum(sigmoid2(eta[idx.j] - eta[i]))
  return(res.i)
}

dl_eta <- function(X,eta,So) {
  grad <- rep(0, ncol(X))
  for (i in seq_along(eta)) {
    grad <- grad + X[i,] * dl_eta_i(eta, So, i)
  }
  grad <- -1 * grad / nrow(X)^2
  return(grad)
}













#--------------------------------------------------------------------------#


# real data (veteran)
library(survival) 
So <- with(veteran, Surv(time,status==1))
veteran <- veteran[order(So[,1]),] # sorting observed time=min(Y,C)
So <- So[order(So[,1]),] # sorting observed time=min(Y,C)
X <- model.matrix(~factor(trt)+karno+diagtime+age+factor(prior), data=veteran)[,-1]
eta <- predict(coxph(So ~ X))
model1 <- coxph(So ~ X)
beta_hat <- model1[["coefficients"]]
beta <- as.matrix(rep(0.5, ncol(X)))
time.sort <- sort(So[,1]) # sorting survival time
lambda <- seq(0,1,0.01) # parameter for k-fold crossvalidation

# real data (lung)
library(survival)
lung_edit <- lung
lung_edit$status <- lung_edit$status - 1
lung_edit <- na.omit(lung_edit)
lung_edit <- lung_edit[,-1]
So <- with(lung_edit, Surv(time, status==1))
lung_edit <- lung_edit[order(So[,1]),] # sorting observed time=min(Y,C)
So <- So[order(So[,1]),] # sorting observed time=min(Y,C)
X <- model.matrix(~age+sex+ph.ecog+ph.karno+pat.karno+meal.cal+wt.loss, 
                  data=lung_edit)[,-1]
X <- scale(X)
lung_edit_1 <- as.data.frame(cbind(lung_edit$time, lung_edit$status, X))
library(dplyr)
lung_edit_1 <- rename(lung_edit_1, time=V1, status=V2)
eta <- predict(coxph(So ~ X))
model1 <- coxph(So ~ X)
beta_hat <- model1[["coefficients"]]
beta <- as.matrix(rep(0.5, ncol(X)))
time.sort <- sort(So[,1]) # sorting survival time
lambda <- seq(0,1,0.01) # parameter for k-fold crossvalidation

1-mean(lung_edit$status)
time.sort0 <- quantile(So[,1])
time.sort1 <- quantile(So[,1], probs=c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5,
                                       0.6, 0.7, 0.8, 0.9))
time.sort2 <- quantile(So[,1], probs=c(0.1, 0.2, 0.5, 0.8, 0.9))
time.sort3 <- quantile(So[,1], probs=c(0.25, 0.5, 0.75))



# pbc 데이터 전처리
library(survival)

# =========================================================
# PBC
# =========================================================
df_pbc <- survival::pbc

# 원본 데이터 확인
dim(df_pbc)
str(df_pbc)

# protime 결측치 제거
df_pbc <- df_pbc[!is.na(df_pbc$protime), ]

# status 변환
# 0 : censored    -> 0
# 1 : transplant  -> 0
# 2 : death       -> 1
df_pbc$status <- as.integer(df_pbc$status == 2)

# time scaling (0~100)
df_pbc$time <- 100 * (
  (df_pbc$time - min(df_pbc$time)) /
    (max(df_pbc$time) - min(df_pbc$time))
)

# 변수 선택
bDat5 <- df_pbc[, c(
  "time",
  "status",
  "bili",
  "albumin",
  "protime",
  "edema",
  "age"
)]

# Log transformation
bDat5$log_bili <- log(bDat5$bili)
bDat5$log_protime <- log(bDat5$protime)

# 최종 변수 선택
bDat5 <- bDat5[, c(
  "time",
  "status",
  "log_bili",
  "albumin",
  "log_protime",
  "edema",
  "age"
)]

df_pbc_ <- bDat5

# =========================================================
# 전처리 결과 확인
# =========================================================
dim(df_pbc_)
head(df_pbc_)
summary(df_pbc_)
colSums(is.na(df_pbc_))

# Event / Censoring 확인
table(df_pbc_$status)

# Censoring rate (%)
mean(df_pbc_$status == 0) * 100


pbc_1 <- df_pbc_
pbc_1 <- na.omit(pbc_1)
So <- with(pbc_1, Surv(time, status==1))
pbc_1 <- pbc_1[order(So[,1]),] # sorting observed time=min(Y,C)
So <- So[order(So[,1]),] # sorting observed time=min(Y,C)
X <- model.matrix(~log_bili+albumin+log_protime+edema+age, 
                  data=pbc_1)[,-1]
X <- scale(X)
pbc_1 <- as.data.frame(cbind(pbc_1$time, pbc_1$status, X))
library(dplyr)
pbc_1 <- rename(pbc_1, time=V1, status=V2)
eta <- predict(coxph(So ~ X))
model1 <- coxph(So ~ X)
beta_hat <- model1[["coefficients"]]
beta <- as.matrix(rep(0.5, ncol(X)))
time.sort <- sort(So[,1]) # sorting survival time
lambda <- seq(0,1,0.01) # parameter for k-fold crossvalidation




# real data (pbc)
library(survival)
pbc_1 <- read.csv("C:/Users/User/Desktop/pbc_1.csv", sep=",", header=T)
pbc_1 <- na.omit(pbc_1)
So <- with(pbc_1, Surv(time, status==1))
pbc_1 <- pbc_1[order(So[,1]),] # sorting observed time=min(Y,C)
So <- So[order(So[,1]),] # sorting observed time=min(Y,C)
X <- model.matrix(~trt+age+sex+ascites+hepato+spiders+edema+
                    bili+chol+albumin+copper+alk.phos+ast+trig+
                    platelet+protime+stage, 
                  data=pbc_1)[,-1]
X <- scale(X)
pbc_1 <- as.data.frame(cbind(pbc_1$time, pbc_1$status, X))
library(dplyr)
pbc_1 <- rename(pbc_1, time=V1, status=V2)
eta <- predict(coxph(So ~ X))
model1 <- coxph(So ~ X)
beta_hat <- model1[["coefficients"]]
beta <- as.matrix(rep(0.5, ncol(X)))
time.sort <- sort(So[,1]) # sorting survival time
lambda <- seq(0,1,0.01) # parameter for k-fold crossvalidation

1-mean(pbc_1$status)
time.sort0 <- quantile(So[,1])
time.sort1 <- quantile(So[,1], probs=c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5,
                                       0.6, 0.7, 0.8, 0.9))
time.sort2 <- quantile(So[,1], probs=c(0.1, 0.2, 0.5, 0.8, 0.9))
time.sort3 <- quantile(So[,1], probs=c(0.2, 0.3, 0.6, 0.8))
time.sort4 <- quantile(So[,1], probs=c(0.25, 0.5, 0.75))



# Simulation data generation (Assuming Cox PH model)
# Modified for Random Censoring (Uniform Distribution)

lambda1 <- 0.01 # parameter for generate Y 
# [수정] lambda2는 더 이상 고정값이 아니라, 중도절단 분포의 범위를 결정하는 상수로 사용
# 이 값을 조절하여 Censoring rate(중도절단율)를 맞춥니다.
lambda2 <- 300 # C ~ Uniform(0, lambda2). 이 값을 줄이면 중도절단율이 높아지고, 늘리면 낮아집니다.

beta0 <- 1:5
beta0 <- beta0/sqrt(sum(beta0^2)) # true coefficients
Y <- c() # real survival time
C <- c() # censoring time
t <- c() # observed survival time
censor <- c() # censoring indicator
X <- matrix(, nrow=100, ncol=length(beta0)) # explanatory variables
U1 <- c() 
# U2는 runif 함수 내부에서 바로 처리하므로 변수 선언 불필요 (루프 내에서 생성)

set.seed(1004)

for (i in 1:100) {
  U1[i] <- runif(1)
  X[i,] <- rnorm(5, mean=0, sd=1)
  
  # 1. 생존 시간 Y 생성 (기존과 동일)
  Y[i] <- -(1/lambda1)*log(U1[i])*exp(-X[i,]%*%beta0)
  
  # 2. [수정됨] 중도절단 시간 C 생성 (Uniform Distribution)
  # 0부터 lambda2 사이에서 균등하게 중도절단 시간이 발생하도록 설정
  C[i] <- runif(1, min=0, max=lambda2)
  
  # 3. 관측 시간 및 중도절단 여부 결정
  t[i] <- min(Y[i], C[i])
  censor[i] <- ifelse(Y[i] <= C[i], 1, 0) # Event=1, Censored=0
}

# 결과 확인
# censoring rate 확인 (목표하는 비율이 나올 때까지 lambda2를 조절해야 함)
cat("Censoring Rate:", mean(1-censor), "\n")

dt5 <- data.frame(X=X, Y=Y, C=C, time=t, censor=censor)

# [시각적 확인] 중도절단이 시간축에 골고루 퍼졌는지 확인하는 plot
library(survival)
plot(survfit(Surv(time, censor==1)~1, data=dt5), mark.time=TRUE, 
     main="Survival Curve with Distributed Censoring", xlab="Time", ylab="Survival Probability")
points(dt5$time[dt5$censor==0], 
       survfit(Surv(time, censor==1)~1, data=dt5)$surv[match(sort(dt5$time[dt5$censor==0]), sort(dt5$time))], 
       col="red", pch=3)
legend("topright", legend=c("Censored"), col="red", pch=3)

# 이후 분석 코드는 동일
So <- with(dt5, Surv(time,censor==1))
dt5 <- dt5[order(So[,1]),] # sorting observed time=min(Y,C)
So <- So[order(So[,1]),] # sorting observed time=min(Y,C)
X <- model.matrix(~X.1+X.2+X.3+X.4+X.5, data=dt5)[,-1]
eta <- predict(coxph(So ~ X))
model1 <- coxph(So ~ X)
beta_hat <- model1[["coefficients"]]
lambda <- seq(0,1,0.01) # parameter for k-fold crossvalidation
censor_time <- dt5$time[dt5$censor==0]
dt_censor <- data.frame(censor_time=censor_time, y=1)

# case1
# censoring rate = 0.10
# lambda1 = 0.01, lambda2 = 1000
# set.seed(1004)
time.sort0 <- seq(from=10, to=500, length.out=100) # sorting survival time
time.sort1 <- seq(from=10, to=500, length.out=50) # sorting survival time
time.sort2 <- seq(from=10, to=500, length.out=20) # sorting survival time
time.sort3 <- seq(from=10, to=500, length.out=5) # sorting survival time
time.sort4 <- seq(from=30, to=50, by=2) # sorting survival time
time.sort5 <- quantile(c(30, 320), probs=c(0, 0.1, 0.3, 0.6, 1))
# case2
# censoring rate = 0.32
# lambda1 = 0.01, lambda2 = 300 
# set.seed(1004)
time.sort0 <- seq(from=10, to=200, length.out=100) # sorting survival time
time.sort1 <- seq(from=10, to=200, length.out=50) # sorting survival time
time.sort2 <- seq(from=10, to=200, length.out=20) # sorting survival time
time.sort3 <- seq(from=10, to=200, length.out=5) # sorting survival time
time.sort4 <- seq(from=30, to=50, by=2) # sorting survival time
time.sort5 <- quantile(c(30, 245), probs=c(0, 0.1, 0.3, 0.6, 1))
# case3
# censoring rate = 0.54
# lambda1 = 0.01, lambda2 = 100
# set.seed(1004)
time.sort0 <- seq(from=10, to=80, length.out=100) # sorting survival time
time.sort1 <- seq(from=10, to=80, length.out=50) # sorting survival time
time.sort2 <- seq(from=10, to=80, length.out=20) # sorting survival time
time.sort3 <- seq(from=10, to=80, length.out=5) # sorting survival time
time.sort4 <- seq(from=30, to=50, by=2) # sorting survival time
time.sort5 <- quantile(c(20, 70), probs=c(0, 0.1, 0.3, 0.6, 1))





## =========================================================================
## [Continuous Integral Approach 최종 통합 코드 (Sequential/Pairwise 통합)]
## 원전 근거: PDF p. 201 Continuous Integral Approach 이론적 유도식 반영
## =========================================================================

# 예시: 최소 관측 시간부터 최대 관측 시간 사이를 100개의 구간으로 촘촘하게 분할
time.sort_dense <- seq(from = min(So[,1]), to = max(So[,1]), length.out = 100)

# 최적화 함수 실행 시 전달
res <- my.gradient.descent.U(So, X, alpha = 0.01, lambda = 1.0, time.sort = time.sort_dense, base_h = 1.0)

## -------------------------------------------------------------------------
## 1. 기본 C-Index 및 C-tilde 함수
## -------------------------------------------------------------------------

# 1-1. C_Index_beta: 전통적인 C-index 계산 함수 (불연속 0-1 지시함수 기반)
C_Index_beta <- function(So, beta, X) {
  loss <- 0
  ip <- 0
  for (i in which(So[,2] == 1)) {
    for (j in i:nrow(So)) {
      loss <- loss + ifelse(t(beta)%*%(as.matrix(X[i,]) - as.matrix(X[j,])) > 0, 1, 0) 
      ip <- ip + 1
    }
  }
  return(loss / (ip - length(which(So[,2] == 1))))
}

# 1-2. C_Index_t_beta: 특정 시점 t에서의 전통적 C-index 계산 함수
C_Index_t_beta <- function(So, beta, X, t) {
  loss <- 0
  ip <- 0
  idx_i <- which((So[,2] == 1) & (So[,1] <= t))
  idx_j <- which(So[,1] > t)
  
  if (length(idx_i) == 0 || length(idx_j) == 0) return(0)
  
  for (i in idx_i) {
    for (j in idx_j) {
      loss <- loss + ifelse(t(beta)%*%(as.matrix(X[i,]) - as.matrix(X[j,])) > 0, 1, 0) 
      ip <- ip + 1
    }
  }
  if (ip == 0) return(0)
  return(loss / ip)
}

# 1-3. sigmoid: 기본 로지스틱 시그모이드 함수 sigma(x) [PDF p. 201]
sigmoid <- function(x) { 1 / (1 + exp(-x)) }

# 1-4. C_tilde_beta: Log-sigmoid lower bound 기반의 전체 Surrogate C-index 함수 [PDF p. 198, 201]
C_tilde_beta <- function(So, beta, X) {
  loss <- 0
  ip <- 0
  for (i in which(So[,2] == 1)) {
    for (j in i:nrow(So)) {
      loss <- loss + (1 + log(sigmoid(t(beta) %*% (as.matrix(X[i,]) - as.matrix(X[j,])))) / log(2))
      ip <- ip + 1
    }
  }
  return(loss / (ip - length(which(So[,2] == 1))))
}

# 1-5. C_tilde_t_beta: 특정 시점 t에서의 Surrogate C-index 계산 함수 [PDF p. 198, 201]
C_tilde_t_beta <- function(So, beta, X, t) {
  if (is.na(t)) return(0)
  loss <- 0
  ip <- 0
  i_idx <- which((So[,2] == 1) & (So[,1] <= t))
  j_idx <- which(So[,1] > t)
  
  if (length(i_idx) == 0 || length(j_idx) == 0) return(0)
  
  for (i in i_idx) {
    for (j in j_idx) {
      loss <- loss + (1 + log(sigmoid(t(beta) %*% (as.matrix(X[i,]) - as.matrix(X[j,])))) / log(2))
      ip <- ip + 1
    }
  }
  if (ip == 0) return(0)
  return(loss / ip)
}


## -------------------------------------------------------------------------
## 2. Continuous Integral Approach 기반 동적 대역폭, 이중 스무딩 및 적분 패널티 함수
## 원전 근거: PDF p. 201 Continuous Integral Approach
## -------------------------------------------------------------------------

# 2-1. get_risk_set_size: 특정 시점 t에서의 위험 집합 크기 D*(t) 산출 보조 함수 [PDF p. 201]
get_risk_set_size <- function(So, t) {
  i_idx <- which((So[,2] == 1) & (So[,1] <= t))
  j_idx <- which(So[,1] > t)
  d_star <- length(i_idx) * length(j_idx)
  if (d_star == 0) d_star <- 1 # 0으로 나누기 방지 안전 장치
  return(d_star)
}

# 2-2. get_adaptive_h: 동적 대역폭 h(t) 산출 보조 함수 [PDF p. 201]
# - 원리: h(t) = h_0 / sqrt(D*(t)) 형태로 설정하여 생존 분석 후반부 위험 집합 크기 감소에 따른 분산 폭발 통제
get_adaptive_h <- function(So, t, base_h = 1.0) {
  if (is.na(t)) return(base_h)
  d_star <- get_risk_set_size(So, t)
  h_t <- base_h / sqrt(d_star)
  return(max(h_t, 1e-4)) # 수치 안정성을 위한 최소 대역폭 보장
}

# 2-3. sigmoid_h: 이중 스무딩을 위한 일반화 시그모이드 함수 sigma_{h(t)}(u) [PDF p. 201]
sigmoid_h <- function(u, h_t = 1.0) {
  return(1 / (1 + exp(-u / h_t)))
}

# 2-4. der_t_C_tilde_t_h_beta: Step 1 & Step 2 (시간 의존적 미분 가능 함수 및 시간 미분 계산) [PDF p. 201]
# - 원리: 불연속 지시함수를 시그모이드로 근사(이중 스무딩)하고, 몫의 미분법(Quotient Rule)을 적용하여 C'_{t, h(t)}(beta)를 산출
der_t_C_tilde_t_h_beta <- function(So, beta, X, t, base_h = 1.0) {
  if (is.na(t)) return(0)
  n <- nrow(X)
  T_obs <- So[,1]
  status <- So[,2]
  
  h_t <- get_adaptive_h(So, t, base_h = base_h)
  
  N_val <- 0
  D_val <- 0
  N_prime <- 0
  D_prime <- 0
  
  for (i in 1:n) {
    if (status[i] != 1) next
    sigma_ti <- sigmoid_h(t - T_obs[i], h_t)
    
    for (j in 1:n) {
      sigma_tj <- sigmoid_h(T_obs[j] - t, h_t)
      W_ij <- sigma_ti * sigma_tj
      
      # W_ij의 시간 미분 W'_ij(t) 공식 [PDF p. 201]
      W_prime_ij <- (status[i] / h_t) * W_ij * (sigma_tj - sigma_ti)
      
      if (abs(W_ij) < 1e-8 && abs(W_prime_ij) < 1e-8) next
      
      diff_x <- as.matrix(X[i,]) - as.matrix(X[j,])
      s_ij <- 1 + log(sigmoid(t(beta) %*% diff_x)) / log(2)
      
      N_val <- N_val + W_ij * s_ij
      D_val <- D_val + W_ij
      N_prime <- N_prime + W_prime_ij * s_ij
      D_prime <- D_prime + W_prime_ij
    }
  }
  
  if (D_val == 0) return(0)
  
  # 몫의 미분법(Quotient Rule) 적용 [PDF p. 201]
  C_prime_t <- (N_prime * D_val - N_val * D_prime) / (D_val^2)
  return(as.numeric(C_prime_t))
}

# 2-5. sum_C_tilde_t_beta: Step 3 (수치 적분 / 리만 합을 통한 적분 패널티 P(beta) 산출) [PDF p. 201]
# - 촘촘하게 설정된 time.sort(적분 그리드)를 활용하여 Riemann sum 적분 수행
sum_C_tilde_t_beta <- function(So, beta, X, time.sort, base_h = 1.0) {
  n_time <- length(time.sort)
  if (n_time < 2) return(0)
  
  integral_loss <- 0
  
  for (m in 1:(n_time - 1)) {
    t_m <- time.sort[m]
    t_next <- time.sort[m+1]
    dt_m <- t_next - t_m
    t_mid <- (t_m + t_next) / 2 # 구간 중점에서의 미분값 평가
    
    c_prime_val <- der_t_C_tilde_t_h_beta(So, beta, X, t_mid, base_h = base_h)
    integral_loss <- integral_loss + dt_m * (c_prime_val^2)
  }
  
  return(integral_loss)
}

# 2-6. U_beta: 전체 목적함수 정의 함수 U(beta) = -C_tilde(beta) + lambda * P(beta) [PDF p. 201]
U_beta <- function(So, beta, X, lambda, time.sort, base_h = 1.0) {
  loss_U <- -C_tilde_beta(So, beta, X) + 
    lambda * sum_C_tilde_t_beta(So, beta, X, time.sort, base_h = base_h)
  return(loss_U)
}


## -------------------------------------------------------------------------
## 3. 도함수(Gradient) 계산 함수 (Continuous Integral Approach 도함수 반영)
## 원전 근거: PDF p. 201 하단 도함수 유도식
## -------------------------------------------------------------------------

# 3-1. der_C_tilde_beta: 기본 Surrogate C-index에 대한 beta 편미분 도함수 [PDF p. 198, 201]
der_C_tilde_beta <- function(So, beta, X) {
  loss <- 0
  ip <- 0
  for (i in which(So[,2] == 1)) {
    for (j in i:nrow(So)) {
      loss <- loss - (as.matrix(X[j,]) - as.matrix(X[i,])) %*% sigmoid(t(beta) %*% (as.matrix(X[j,]) - as.matrix(X[i,])))
      ip <- ip + 1
    }
  }
  return(loss / (ip - length(which(So[,2] == 1))) / log(2))
}

# 3-2. sum_der_C_tilde_t_beta: 적분 패널티 P(beta)에 대한 beta 편미분 도함수 [PDF p. 201]
# - 원리: PDF p. 201 하단에 명시된 연속 적분 패널티의 편미분 유도식을 촘촘한 그리드 기반 리만 합 형태로 계산
sum_der_C_tilde_t_beta <- function(So, beta, X, time.sort, base_h = 1.0) {
  p <- ncol(X)
  grad_loss <- matrix(0, nrow = p, ncol = 1)
  n_time <- length(time.sort)
  if (n_time < 2) return(grad_loss)
  
  n <- nrow(X)
  T_obs <- So[,1]
  status <- So[,2]
  
  for (m in 1:(n_time - 1)) {
    t_m <- time.sort[m]
    t_next <- time.sort[m+1]
    dt_m <- t_next - t_m
    t_mid <- (t_m + t_next) / 2
    
    h_t <- get_adaptive_h(So, t_mid, base_h = base_h)
    c_prime_val <- der_t_C_tilde_t_h_beta(So, beta, X, t_mid, base_h = base_h)
    if (abs(c_prime_val) < 1e-8) next
    
    N_val <- 0
    D_val <- 0
    N_prime <- 0
    D_prime <- 0
    
    sum_term_1 <- matrix(0, nrow = p, ncol = 1)
    sum_term_2 <- matrix(0, nrow = p, ncol = 1)
    
    for (i in 1:n) {
      if (status[i] != 1) next
      sigma_ti <- sigmoid_h(t_mid - T_obs[i], h_t)
      
      for (j in 1:n) {
        sigma_tj <- sigmoid_h(T_obs[j] - t_mid, h_t)
        W_ij <- sigma_ti * sigma_tj
        W_prime_ij <- (status[i] / h_t) * W_ij * (sigma_tj - sigma_ti)
        
        if (abs(W_ij) < 1e-8 && abs(W_prime_ij) < 1e-8) next
        
        diff_x <- as.matrix(X[i,]) - as.matrix(X[j,])
        s_ij <- as.numeric(1 + log(sigmoid(t(beta) %*% diff_x)) / log(2))
        
        # S_ij(beta)의 beta에 대한 편미분 [PDF p. 201]
        diff_xj_xi <- as.matrix(X[j,]) - as.matrix(X[i,])
        sig_val <- as.numeric(sigmoid(t(beta) %*% diff_xj_xi))
        grad_s_ij <- - (1 / log(2)) * diff_xj_xi * sig_val
        
        N_val <- N_val + W_ij * s_ij
        D_val <- D_val + W_ij
        N_prime <- N_prime + W_prime_ij * s_ij
        D_prime <- D_prime + W_prime_ij
        
        sum_term_1 <- sum_term_1 + W_prime_ij * grad_s_ij
        sum_term_2 <- sum_term_2 + W_ij * grad_s_ij
      }
    }
    
    if (D_val == 0) next
    
    bracket_term <- (sum_term_1 / D_val) - (D_prime * sum_term_2 / (D_val^2))
    grad_loss <- grad_loss + 2 * dt_m * c_prime_val * bracket_term
  }
  
  return(grad_loss)
}

# 3-3. der_U_beta: 전체 목적함수 U(beta)의 최종 도함수(Gradient) 계산 함수 [PDF p. 201]
der_U_beta <- function(So, beta, X, lambda, time.sort, base_h = 1.0) {
  der_loss_Q <- -der_C_tilde_beta(So, beta, X) + 
    lambda * sum_der_C_tilde_t_beta(So, beta, X, time.sort, base_h = base_h)
  return(der_loss_Q)
}


## -------------------------------------------------------------------------
## 4. 경사하강법 최적화 알고리즘
## -------------------------------------------------------------------------

# 4-1. my.gradient.descent.U: 경사하강법 최적화 함수 [PDF p. 202]
my.gradient.descent.U <- function(So, X, alpha, lambda, time.sort, base_h = 1.0) {
  X <- as.matrix(X)
  beta.old <- rep(0.5, ncol(X))
  beta.old <- beta.old / sqrt(sum(beta.old^2)) # L2 Norm 유닛 벡터 정규화 초기화
  
  iteration <- c()
  difference <- c()
  c_index <- c()
  c_tilde <- c()
  sum_C_tilde_t <- c()
  
  for (i in 1:10000) {
    grad <- der_U_beta(So, beta.old, X, lambda, time.sort, base_h = base_h)
    beta.new <- as.vector(beta.old - alpha * grad)
    diff <- sqrt(sum((beta.new - beta.old)^2))
    
    # 방어 코드: 발산 또는 NaN 발생 시 즉시 중단
    if (is.na(diff) || is.nan(diff)) {
      cat("Warning: Algorithm diverged or NaN produced at iteration", i, "\n")
      break
    }
    
    Cindex <- C_Index_beta(So, beta.new, X)
    Ctilde <- C_tilde_beta(So, beta.new, X)
    Ctil <- sum_C_tilde_t_beta(So, beta.new, X, time.sort, base_h = base_h)
    
    iteration <- c(iteration, i)
    difference <- c(difference, diff)
    c_index <- c(c_index, Cindex)
    c_tilde <- c(c_tilde, Ctilde)
    sum_C_tilde_t <- c(sum_C_tilde_t, Ctil)
    
    cat("( iteration , difference, C_Index, C_tilde, Integral_Loss ) = (", 
        i, ",", diff, ",", Cindex, ",", Ctilde, ",", Ctil, ")\n")
    
    if (diff < 1E-4) break # 수렴 기준 충족 시 종료 (l2 norm < 1e-4) [PDF p. 202]
    beta.old <- beta.new
  }
  
  c_index_t <- c()
  c_tilde_t <- c()
  for (j in 1:length(So[,1])) {
    c_index_t[j] <- C_Index_t_beta(So, beta.new, X, So[,1][j])
    c_tilde_t[j] <- C_tilde_t_beta(So, beta.new, X, So[,1][j])
  }
  
  cat("Continuous Integral Algorithm completed...\n\n")
  return(list(beta.new=beta.new, iteration=iteration, difference=difference,
              c_index=c_index, c_tilde=c_tilde, sum_C_tilde_t=sum_C_tilde_t,
              time=So[,1], c_index_t=c_index_t, c_tilde_t=c_tilde_t))
} 


## -------------------------------------------------------------------------
## 5. 미니배치 경사하강법 알고리즘
## -------------------------------------------------------------------------

# 5-1. my.mini.gradient.U: 미니배치 경사하강법 최적화 함수 [PDF p. 202]
my.mini.gradient.U <- function(So, X, alpha, lambda, k, time.sort, base_h = 1.0) {
  X <- as.matrix(X)
  beta.old <- rep(0.5, ncol(X))
  beta.old <- beta.old / sqrt(sum(beta.old^2))
  
  iteration <- c()
  difference <- c()
  c_index <- c()
  c_tilde <- c()
  sum_C_tilde_t <- c()
  
  n <- nrow(X)
  
  for (i in 1:10000) {
    # 1. 데이터 무작위 셔플링 [PDF p. 202]
    idx <- sample(1:n, n, replace = FALSE)
    grad <- rep(0, ncol(X))
    
    # 2. 각 배치별 그라디언트 누적 계산 [PDF p. 202]
    for (j in 0:(k - 1)) {
      batch.idx <- idx[(1:n) %% k == j]
      if (length(batch.idx) == 0) next
      
      batch.So <- So[batch.idx, , drop = FALSE]
      batch.X <- X[batch.idx, , drop = FALSE]
      
      grad <- grad + der_U_beta(batch.So, beta.old, batch.X, lambda, time.sort, base_h = base_h)
      cat("( batch ) = ", j + 1, "\n")
    }
    
    # 3. 평균 그라디언트 산출 및 계수 갱신 [PDF p. 202]
    mean_grad <- grad / k
    beta.new <- as.vector(beta.old - alpha * mean_grad)
    diff <- sqrt(sum((beta.new - beta.old)^2))  
    
    if (is.na(diff) || is.nan(diff)) {
      cat("Warning: Algorithm diverged or NaN produced at iteration", i, "\n")
      break
    }
    
    Cindex <- C_Index_beta(So, beta.new, X)
    Ctilde <- C_tilde_beta(So, beta.new, X)
    Ctil <- sum_C_tilde_t_beta(So, beta.new, X, time.sort, base_h = base_h)
    
    iteration <- c(iteration, i)
    difference <- c(difference, diff)
    c_index <- c(c_index, Cindex)
    c_tilde <- c(c_tilde, Ctilde)
    sum_C_tilde_t <- c(sum_C_tilde_t, Ctil)
    
    cat("( iteration , difference, C_Index, C_tilde, Integral_Loss ) = (", 
        i, ",", diff, ",", Cindex, ",", Ctilde, ",", Ctil, ")\n")
    
    if (diff < 1E-4) break # 수렴 기준 충족 시 종료 [PDF p. 202]
    beta.old <- beta.new
  }
  
  c_index_t <- c()
  c_tilde_t <- c()
  for (j in 1:length(So[,1])) {
    c_index_t[j] <- C_Index_t_beta(So, beta.new, X, So[,1][j])
    c_tilde_t[j] <- C_tilde_t_beta(So, beta.new, X, So[,1][j])
  }
  
  cat("Continuous Integral Mini-batch algorithm converged...\n\n")
  
  return(list(beta.new = beta.new, iteration = iteration, difference = difference,
              c_index = c_index, c_tilde = c_tilde, sum_C_tilde_t = sum_C_tilde_t,
              time = So[,1], c_index_t = c_index_t, c_tilde_t = c_tilde_t))
}
  
 
#-------------------------------------------# 


res1 <- my.mini.gradient.U(So, X, alpha=0.2, lambda=3, k=5, time.sort1)
res2 <- my.mini.gradient.U(So, X, alpha=0.2, lambda=3, k=5, time.sort2)

beta_hat
C_Index_beta(So, beta_hat, X)
C_tilde_beta(So, beta_hat, X)

# real data (veteran)
time.sort1 <- quantile(So[,1], probs=c(0.05, 0.2, 0.3, 0.5, 0.7))
time.sort2 <- quantile(So[,1], probs=c(0.1, 0.2, 0.5, 0.8))
time.sort3 <- quantile(So[,1], probs=c(0.25, 0.5, 0.75))

risk.score_cox <- predict(object=coxph(So ~ X), newdata=veteran, type="risk")

res1 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=0, time.sort1)
res1$beta.new
risk.score_01 <- exp(X%*%res1$beta.new)
res2 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=5, time.sort1)
res2$beta.new
risk.score_02 <- exp(X%*%res2$beta.new)
res3 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=10, time.sort1)
res3$beta.new
risk.score_03 <- exp(X%*%res3$beta.new)
res4 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=20, time.sort1)
res4$beta.new
risk.score_04 <- exp(X%*%res4$beta.new)

res5 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=0, time.sort2)
res5$beta.new
risk.score_05 <- exp(X%*%res5$beta.new)
res6 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=5, time.sort2)
res6$beta.new
risk.score_06 <- exp(X%*%res6$beta.new) 
res7 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=10, time.sort2)
res7$beta.new
risk.score_07 <- exp(X%*%res7$beta.new)
res8 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=20, time.sort2)
res8$beta.new
risk.score_08 <- exp(X%*%res8$beta.new)

res9 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=0, time.sort3)
res9$beta.new
risk.score_09 <- exp(X%*%res9$beta.new)
res10 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=5, time.sort3)
res10$beta.new
risk.score_10 <- exp(X%*%res10$beta.new)
res11 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=10, time.sort3)
res11$beta.new
risk.score_11 <- exp(X%*%res11$beta.new)
res12 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=20, time.sort3)
res12$beta.new
risk.score_12 <- exp(X%*%res12$beta.new)


# Select time.sort (sequential)
library(timeROC)

# time.sort0 <- c(1.578192, 5.416312, 13.177687, 22.983575, 
#                 28.395851, 32.750467, 37.345431, 47.272982, 
#                 93.786251, 163.198885, 354.002373, 556.044253)
time.sort_dense <- seq(from = min(So[,1]), to = max(So[,1]), length.out = 25)

risk.score_cox <- predict(object=coxph(So ~ X), newdata=pbc_1, type="risk")
coxph(So ~ X)$coefficients
C_Index_beta(So, coxph(So ~ X)$coefficients, X)
C_tilde_beta(So, coxph(So ~ X)$coefficients, X)
ROC.00 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_cox,
                  cause=1,weighting="marginal",times=So[,1])
case00 <- ROC.00[["AUC"]]
mean(case00, na.rm=T)
sd(case00, na.rm=T)

res01 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=0, time.sort_dense, base_h = 1.0)
res01$beta.new 
risk.score_01 <- exp(X%*%res01$beta.new)
C_Index_beta(So, res01$beta.new, X)
C_tilde_beta(So, res01$beta.new, X)
ROC.01 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_01,
                  cause=1,weighting="marginal",times=So[,1])
case01 <- ROC.01[["AUC"]]
mean(case01, na.rm=T)
sd(case01, na.rm=T)

res02 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=0.05, time.sort_dense, base_h = 1.0)
res02$beta.new
risk.score_02 <- exp(X%*%res02$beta.new)
C_Index_beta(So, res02$beta.new, X)
C_tilde_beta(So, res02$beta.new, X)
ROC.02 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_02,
                  cause=1,weighting="marginal",times=So[,1])
case02 <- ROC.02[["AUC"]]
mean(case02, na.rm=T)
sd(case02, na.rm=T)

res03 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=0.1, time.sort_dense, base_h = 1.0)
res03$beta.new
risk.score_03 <- exp(X%*%res03$beta.new)
C_Index_beta(So, res03$beta.new, X)
C_tilde_beta(So, res03$beta.new, X)
ROC.03 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_03,
                  cause=1,weighting="marginal",times=So[,1])
case03 <- ROC.03[["AUC"]]
mean(case03, na.rm=T)
sd(case03, na.rm=T)

res04 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=0.5, time.sort_dense, base_h = 1.0)
res04$beta.new
risk.score_04 <- exp(X%*%res04$beta.new)
C_Index_beta(So, res04$beta.new, X)
C_tilde_beta(So, res04$beta.new, X)
ROC.04 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_04,
                  cause=1,weighting="marginal",times=So[,1])
case04 <- ROC.04[["AUC"]]
mean(case04, na.rm=T)
sd(case04, na.rm=T)

res05 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=1, time.sort_dense, base_h = 1.0)
res05$beta.new
risk.score_05 <- exp(X%*%res05$beta.new)
C_Index_beta(So, res05$beta.new, X)
C_tilde_beta(So, res05$beta.new, X)
ROC.05 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_05,
                  cause=1,weighting="marginal",times=So[,1])
case05 <- ROC.05[["AUC"]]
mean(case05, na.rm=T)
sd(case05, na.rm=T)

res06 <- my.gradient.descent.U(So, X, alpha=0.005, lambda=2, time.sort_dense, base_h = 1.0)
res06$beta.new
risk.score_06 <- exp(X%*%res06$beta.new)
C_Index_beta(So, res06$beta.new, X)
C_tilde_beta(So, res06$beta.new, X)
ROC.06 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_06,
                  cause=1,weighting="marginal",times=So[,1])
case06 <- ROC.06[["AUC"]]
mean(case06, na.rm=T)
sd(case06, na.rm=T)

res07 <- my.gradient.descent.U(So, X, alpha=0.005, lambda=4, time.sort_dense, base_h = 1.0)
res07$beta.new
risk.score_07 <- exp(X%*%res07$beta.new)
C_Index_beta(So, res07$beta.new, X)
C_tilde_beta(So, res07$beta.new, X)
ROC.07 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_07,
                  cause=1,weighting="marginal",times=So[,1])
case07 <- ROC.07[["AUC"]]
mean(case07, na.rm=T)
sd(case07, na.rm=T)

res08 <- my.gradient.descent.U(So, X, alpha=0.005, lambda=8, time.sort_dense, base_h = 1.0)
res08$beta.new
risk.score_08 <- exp(X%*%res08$beta.new)
C_Index_beta(So, res08$beta.new, X)
C_tilde_beta(So, res08$beta.new, X)
ROC.08 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_08,
                  cause=1,weighting="marginal",times=So[,1])
case08 <- ROC.08[["AUC"]]
mean(case08, na.rm=T)
sd(case08, na.rm=T)

res09 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=16, time.sort_dense, base_h = 1.0)
res09$beta.new
risk.score_09 <- exp(X%*%res09$beta.new)
C_Index_beta(So, res09$beta.new, X)
C_tilde_beta(So, res09$beta.new, X)
ROC.09 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_09,
                  cause=1,weighting="marginal",times=So[,1])
case09 <- ROC.09[["AUC"]]
mean(case09, na.rm=T)
sd(case09, na.rm=T)

res10 <- my.gradient.descent.U(So, X, alpha=0.001, lambda=32, time.sort_dense, base_h = 1.0)
res10$beta.new
risk.score_10 <- exp(X%*%res10$beta.new)
C_Index_beta(So, res10$beta.new, X)
C_tilde_beta(So, res10$beta.new, X)
ROC.10 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_10,
                  cause=1,weighting="marginal",times=So[,1])
case10 <- ROC.10[["AUC"]]
mean(case10, na.rm=T)
sd(case10, na.rm=T)

res11 <- my.gradient.descent.U(So, X, alpha=0.0005, lambda=64, time.sort_dense, base_h = 1.0)
res11$beta.new
risk.score_11 <- exp(X%*%res11$beta.new)
C_Index_beta(So, res11$beta.new, X)
C_tilde_beta(So, res11$beta.new, X)
ROC.11 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_11,
                  cause=1,weighting="marginal",times=So[,1])
case11 <- ROC.11[["AUC"]]
mean(case11, na.rm=T)
sd(case11, na.rm=T)

res12 <- my.gradient.descent.U(So, X, alpha=0.0005, lambda=128, time.sort_dense, base_h = 1.0)
res12$beta.new
risk.score_12 <- exp(X%*%res12$beta.new)
C_Index_beta(So, res12$beta.new, X)
C_tilde_beta(So, res12$beta.new, X)
ROC.12 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_12,
                  cause=1,weighting="marginal",times=So[,1])
case12 <- ROC.12[["AUC"]]
mean(case12, na.rm=T)
sd(case12, na.rm=T)

res13 <- my.gradient.descent.U(So, X, alpha=0.0001, lambda=256, time.sort_dense, base_h = 1.0)
res13$beta.new
risk.score_13 <- exp(X%*%res13$beta.new)
C_Index_beta(So, res13$beta.new, X)
C_tilde_beta(So, res13$beta.new, X)
ROC.13 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_13,
                  cause=1,weighting="marginal",times=So[,1])
case13 <- ROC.13[["AUC"]]
mean(case13, na.rm=T)
sd(case13, na.rm=T)

res14 <- my.gradient.descent.U(So, X, alpha=0.0001, lambda=512, time.sort_dense, base_h = 1.0)
res14$beta.new
risk.score_14 <- exp(X%*%res14$beta.new)
C_Index_beta(So, res14$beta.new, X)
C_tilde_beta(So, res14$beta.new, X)
ROC.14 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_14,
                  cause=1,weighting="marginal",times=So[,1])
case14 <- ROC.14[["AUC"]]
mean(case14, na.rm=T)
sd(case14, na.rm=T)


library(reshape)
dt <- data.frame(time=ROC.00[["times"]], censor=pbc_1$status, case00=case00,
                 case01=case01, case02=case02, case03=case03, case04=case04,
                 case05=case05, case06=case06, case07=case07, case08=case08,
                 case09=case09, case10=case10, case11=case11, case12=case12,
                 case13=case13, case14=case14)
dt <- na.omit(dt)
dt1 <- melt(data = dt,
            id.vars = c("time", "censor"),
            measure.vars = c("case00", "case01", "case02",
                             "case03", "case04", "case05",
                             "case06", "case07", "case08",
                             "case09", "case10", "case11",
                             "case12", "case13", "case14"))
colnames(dt1) <- c("time", "censor", "case", "AUC")
dt2 <- na.omit(dt1)
aggregate(dt2$AUC, list(dt2$case), FUN=mean, na.action = na.omit)

library(ggplot2) 
ggplot(dt2, aes(x=time, y=AUC, group=case, color=case)) +
  geom_point(aes(x=time, y=1, color=as.factor(censor))) +
  geom_line(aes(group=case, color=case, linetype=case)) +
  geom_vline(xintercept=time.sort_dense, col="darkgreen", linetype="dashed") +
  ggtitle("Time dependent AUC with risk score (gradient descent)") +
  xlab("time") + ylab("AUC") +
  #scale_x_continuous(limits = c(0, 300)) +
  #scale_y_continuous(limits = c(0.8, 1.0)) +
  theme(plot.title = element_text(hjust = 0.5))


library(reshape)
dt <- data.frame(time=ROC.00[["times"]], censor=dt5$censor, case00=case00,
                 case01=case01, case02=case02, case03=case03, case04=case04,
                 case05=case05, case06=case06, case07=case07, case08=case08)
dt <- na.omit(dt)
dt1 <- melt(data = dt,
            id.vars = c("time", "censor"),
            measure.vars = c("case00", "case01", "case02",
                             "case03", "case04", "case05", 
                             "case06", "case07", "case08"))
colnames(dt1) <- c("time", "censor", "case", "AUC")
dt2 <- na.omit(dt1)
aggregate(dt2$AUC, list(dt2$case), FUN=mean, na.action = na.omit)

library(ggplot2)
ggplot(dt2, aes(x=time, y=AUC, group=case, color=case)) +
  geom_point(aes(x=time, y=1, color=as.factor(censor))) +
  geom_line(aes(group=case, color=case, linetype=case)) +
  geom_vline(xintercept=time.sort0, col="darkgreen", linetype="dashed") +
  ggtitle("Time dependent AUC with risk score (gradient descent)") +
  xlab("time") + ylab("AUC") +
  #scale_x_continuous(limits = c(0, 270)) +
  #scale_y_continuous(limits = c(0.65, 0.85)) +
  theme(plot.title = element_text(hjust = 0.5))





# Select time.sort (pairwise)
library(timeROC)

time.sort0 <- c(1.578192, 5.416312, 13.177687, 22.983575, 
                28.395851, 32.750467, 37.345431, 47.272982, 
                93.786251, 163.198885, 354.002373, 556.044253)

risk.score_cox <- predict(object=coxph(So ~ X), newdata=dt5, type="risk")
coxph(So ~ X)$coefficients
C_Index_beta(So, coxph(So ~ X)$coefficients, X)
C_tilde_beta(So, coxph(So ~ X)$coefficients, X)
ROC.00 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_cox,
                  cause=1,weighting="marginal",times=So[,1])
case00 <- ROC.00[["AUC"]]
mean(case00, na.rm=T)
sd(case00, na.rm=T)

res01 <- my.gradient.descent.U.pair(So, X, alpha=0.001, lambda=0, time.sort0)
res01$beta.new
risk.score_01 <- exp(X%*%res01$beta.new)
C_Index_beta(So, res01$beta.new, X)
C_tilde_beta(So, res01$beta.new, X)
ROC.01 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_01,
                  cause=1,weighting="marginal",times=So[,1])
case01 <- ROC.01[["AUC"]]
mean(case01, na.rm=T)
sd(case01, na.rm=T)

res02 <- my.gradient.descent.U.pair(So, X, alpha=0.001, lambda=0.05, time.sort0)
res02$beta.new
risk.score_02 <- exp(X%*%res02$beta.new)
C_Index_beta(So, res02$beta.new, X)
C_tilde_beta(So, res02$beta.new, X)
ROC.02 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_02,
                  cause=1,weighting="marginal",times=So[,1])
case02 <- ROC.02[["AUC"]]
mean(case02, na.rm=T)
sd(case02, na.rm=T)

res03 <- my.gradient.descent.U.pair(So, X, alpha=0.001, lambda=0.1, time.sort0)
res03$beta.new
risk.score_03 <- exp(X%*%res03$beta.new)
C_Index_beta(So, res03$beta.new, X)
C_tilde_beta(So, res03$beta.new, X)
ROC.03 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_03,
                  cause=1,weighting="marginal",times=So[,1])
case03 <- ROC.03[["AUC"]]
mean(case03, na.rm=T)
sd(case03, na.rm=T)

res04 <- my.gradient.descent.U.pair(So, X, alpha=0.001, lambda=0.5, time.sort0)
res04$beta.new
risk.score_04 <- exp(X%*%res04$beta.new)
C_Index_beta(So, res04$beta.new, X)
C_tilde_beta(So, res04$beta.new, X)
ROC.04 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_04,
                  cause=1,weighting="marginal",times=So[,1])
case04 <- ROC.04[["AUC"]]
mean(case04, na.rm=T)
sd(case04, na.rm=T)

res05 <- my.gradient.descent.U.pair(So, X, alpha=0.001, lambda=1, time.sort0)
res05$beta.new
risk.score_05 <- exp(X%*%res05$beta.new)
C_Index_beta(So, res05$beta.new, X)
C_tilde_beta(So, res05$beta.new, X)
ROC.05 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_05,
                  cause=1,weighting="marginal",times=So[,1])
case05 <- ROC.05[["AUC"]]
mean(case05, na.rm=T)
sd(case05, na.rm=T)

res06 <- my.gradient.descent.U.pair(So, X, alpha=0.001, lambda=2, time.sort0)
res06$beta.new
risk.score_06 <- exp(X%*%res06$beta.new)
C_Index_beta(So, res06$beta.new, X)
C_tilde_beta(So, res06$beta.new, X)
ROC.06 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_06,
                  cause=1,weighting="marginal",times=So[,1])
case06 <- ROC.06[["AUC"]]
mean(case06, na.rm=T)
sd(case06, na.rm=T)

res07 <- my.gradient.descent.U.pair(So, X, alpha=0.001, lambda=4, time.sort0)
res07$beta.new
risk.score_07 <- exp(X%*%res07$beta.new)
C_Index_beta(So, res07$beta.new, X)
C_tilde_beta(So, res07$beta.new, X)
ROC.07 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_07,
                  cause=1,weighting="marginal",times=So[,1])
case07 <- ROC.07[["AUC"]]
mean(case07, na.rm=T)
sd(case07, na.rm=T)

res08 <- my.gradient.descent.U.pair(So, X, alpha=0.001, lambda=8, time.sort0)
res08$beta.new
risk.score_08 <- exp(X%*%res08$beta.new)
C_Index_beta(So, res08$beta.new, X)
C_tilde_beta(So, res08$beta.new, X)
ROC.08 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_08,
                  cause=1,weighting="marginal",times=So[,1])
case08 <- ROC.08[["AUC"]]
mean(case08, na.rm=T)
sd(case08, na.rm=T)

res09 <- my.gradient.descent.U.pair(So, X, alpha=0.001, lambda=16, time.sort0)
res09$beta.new
risk.score_09 <- exp(X%*%res09$beta.new)
C_Index_beta(So, res09$beta.new, X)
C_tilde_beta(So, res09$beta.new, X)
ROC.09 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_09,
                  cause=1,weighting="marginal",times=So[,1])
case09 <- ROC.09[["AUC"]]
mean(case09, na.rm=T)
sd(case09, na.rm=T)

res10 <- my.gradient.descent.U.pair(So, X, alpha=0.001, lambda=32, time.sort0)
res10$beta.new
risk.score_10 <- exp(X%*%res10$beta.new)
C_Index_beta(So, res10$beta.new, X)
C_tilde_beta(So, res10$beta.new, X)
ROC.10 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_10,
                  cause=1,weighting="marginal",times=So[,1])
case10 <- ROC.10[["AUC"]]
mean(case10, na.rm=T)
sd(case10, na.rm=T)


library(reshape)
dt <- data.frame(time=ROC.00[["times"]], censor=dt5$censor, case00=case00,
                 case01=case01, case02=case02, case03=case03, case04=case04,
                 case05=case05, case06=case06, case07=case07, case08=case08,
                 case09=case09, case10=case10)
dt <- na.omit(dt)
dt1 <- melt(data = dt,
            id.vars = c("time", "censor"),
            measure.vars = c("case00", "case01", "case02",
                             "case03", "case04", "case05",
                             "case06", "case07", "case08",
                             "case09", "case10"))
colnames(dt1) <- c("time", "censor", "case", "AUC")
dt2 <- na.omit(dt1)
aggregate(dt2$AUC, list(dt2$case), FUN=mean, na.action = na.omit)


library(ggplot2)
ggplot(dt2, aes(x=time, y=AUC, group=case, color=case)) +
  geom_point(aes(x=time, y=1, color=as.factor(censor))) +
  geom_line(aes(group=case, color=case, linetype=case)) +
  geom_vline(xintercept=time.sort0, col="darkgreen", linetype="dashed") +
  ggtitle("Time dependent AUC with risk score (gradient descent)") +
  xlab("time") + ylab("AUC") +
  #scale_x_continuous(limits = c(3000, 4530)) +
  #scale_y_continuous(limits = c(0.7, 0.95)) +
  theme(plot.title = element_text(hjust = 0.5))

library(reshape)
dt <- data.frame(time=ROC.00[["times"]], censor=dt5$censor, case00=case00,
                 case01=case01, case02=case02, case03=case03, case04=case04,
                 case05=case05, case06=case06, case07=case07, case08=case08)
dt <- na.omit(dt)
dt1 <- melt(data = dt,
            id.vars = c("time", "censor"),
            measure.vars = c("case00", "case01", "case02",
                             "case03", "case04", "case05", 
                             "case06", "case07", "case08"))
colnames(dt1) <- c("time", "censor", "case", "AUC")
dt2 <- na.omit(dt1)
aggregate(dt2$AUC, list(dt2$case), FUN=mean, na.action = na.omit)

library(ggplot2)
ggplot(dt2, aes(x=time, y=AUC, group=case, color=case)) +
  geom_point(aes(x=time, y=1, color=as.factor(censor))) +
  geom_line(aes(group=case, color=case, linetype=case)) +
  geom_vline(xintercept=time.sort0, col="darkgreen", linetype="dashed") +
  ggtitle("Time dependent AUC with risk score (gradient descent)") +
  xlab("time") + ylab("AUC") +
  #scale_x_continuous(limits = c(0, 300)) +
  #scale_y_continuous(limits = c(0.65, 0.85)) +
  theme(plot.title = element_text(hjust = 0.5))



















# change lambda
risk.score_cox <- predict(object=coxph(So ~ X), newdata=dt5, type="risk")
res1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=0, time.sort3)
res1$beta.new
risk.score_01 <- exp(X%*%res1$beta.new)
res2 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=50, time.sort3)
res2$beta.new
risk.score_02 <- exp(X%*%res2$beta.new)
res3 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=100, time.sort3)
res3$beta.new
risk.score_03 <- exp(X%*%res3$beta.new)

# change number of sorting time point
risk.score_cox <- predict(object=coxph(So ~ X), newdata=dt5, type="risk")
res1 <- my.gradient.descent.U(So, X, alpha=0.2, lambda=3, time.sort0)
res1$beta.new
risk.score_01 <- exp(X%*%res1$beta.new)
res2 <- my.gradient.descent.U(So, X, alpha=0.2, lambda=3, time.sort1)
res2$beta.new
risk.score_02 <- exp(X%*%res2$beta.new)
res3 <- my.gradient.descent.U(So, X, alpha=0.2, lambda=3, time.sort2)
res3$beta.new
risk.score_03 <- exp(X%*%res3$beta.new)
res4 <- my.gradient.descent.U(So, X, alpha=0.2, lambda=3, time.sort3)
res4$beta.new
risk.score_04 <- exp(X%*%res4$beta.new)

# change lambda with restricted time point area
risk.score_cox <- predict(object=coxph(So ~ X), newdata=dt5, type="risk")
res1 <- my.gradient.descent.U(So, X, alpha=0.2, lambda=0, time.sort4)
res1$beta.new
risk.score_01 <- exp(X%*%res1$beta.new)
res2 <- my.gradient.descent.U(So, X, alpha=0.2, lambda=3, time.sort4)
res2$beta.new
risk.score_02 <- exp(X%*%res2$beta.new)
res3 <- my.gradient.descent.U(So, X, alpha=0.2, lambda=5, time.sort4)
res3$beta.new
risk.score_03 <- exp(X%*%res3$beta.new)

library(ggplot2)
dat <- data.frame(iteration=res3$iteration, difference=res3$difference,
                  c_index=res3$c_index, c_tilde=res3$c_tilde, 
                  sum_C_tilde_t=res3$sum_C_tilde_t)
ggplot(data=dat, aes(x=iteration, y=sum_C_tilde_t)) +
  geom_line() +
  geom_point() +
  ggtitle('gradient descent algorithm') +
  theme(plot.title = element_text(hjust = 0.5, size=12, face='bold'))

diff_c_index_t <- c()
diff_c_tilde_t <- c()
for (i in 2:length(res3$time)) {
  diff_c_index_t[i] <- res3$c_index_t[i] - res3$c_index_t[i-1]
  diff_c_tilde_t[i] <- res3$c_tilde_t[i] - res3$c_tilde_t[i-1]
}
diff_c_index_t_2 <- diff_c_index_t^2
diff_c_tilde_t_2 <- diff_c_tilde_t^2

dat1 <- data.frame(time=res3$time, c_index_t=res3$c_index_t,
                  c_tilde_t=res3$c_tilde_t)
ggplot(data=dat1, aes(x=time, y=c_tilde_t)) +
  geom_line() +
  geom_point() +
  ggtitle('gradient descent algorithm') +
  theme(plot.title = element_text(hjust = 0.5, size=12, face='bold'))

dat2 <- data.frame(diff_c_index_t=diff_c_index_t,
                   diff_c_tilde_t=diff_c_tilde_t,
                   diff_c_index_t_2=diff_c_index_t_2,
                   diff_c_tilde_t_2=diff_c_tilde_t_2,
                   time=res3$time)

ggplot(data=dat2, aes(x=diff_c_index_t, y=diff_c_tilde_t)) +
  geom_line() +
  geom_point() +
  geom_abline(intercept=0, slope=1, colour="red") +
  ggtitle('gradient descent algorithm') +
  theme(plot.title = element_text(hjust = 0.5, size=12, face='bold'))

ggplot(data=dat2) +
  geom_line(aes(x=time, y=diff_c_index_t, color="diff_c_index_t")) +
  geom_line(aes(x=time, y=diff_c_tilde_t, color="diff_c_tilde_t")) +
  ggtitle('gradient descent algorithm') +
  theme(plot.title = element_text(hjust = 0.5, size=12, face='bold'))

ggplot(data=dat2, aes(x=diff_c_index_t_2, y=diff_c_tilde_t_2)) +
  geom_line() +
  geom_point() +
  geom_abline(intercept=0, slope=1, colour="red") +
  ggtitle('gradient descent algorithm') +
  theme(plot.title = element_text(hjust = 0.5, size=12, face='bold'))

ggplot(data=dat2) +
  geom_line(aes(x=time, y=diff_c_index_t_2, color="diff_c_index_t_2")) +
  geom_line(aes(x=time, y=diff_c_tilde_t_2, color="diff_c_tilde_t_2")) +
  ggtitle('gradient descent algorithm') +
  theme(plot.title = element_text(hjust = 0.5, size=12, face='bold'))




#---------------------------------------------------------------------------------------#

library(survival)
So <- with(veteran, Surv(time,status==1))
X <- model.matrix(~factor(trt)+karno+diagtime+age+factor(prior), data=veteran)[,-1]
eta <- predict(coxph(So ~ X))
model1 <- coxph(So ~ X)
risk.score_cox <- predict(object=coxph(So ~ X), newdata=veteran, type="risk") # risk score
beta_hat <- model1[["coefficients"]]
beta <- as.matrix(rep(0.5, ncol(X)))
time.sort <- sort(So[,1]) # sorting survival time
lambda <- seq(0,1,0.01) # parameter for k-fold crossvalidation


# alpha=0.01, lambda=0, k=5, number of sorting time=2 (case01)
time.sort_01 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=2)
res01 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=0, k=5, time.sort_01)
risk.score_01 <- exp(X%*%res01$beta.new)
res01_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=0, time.sort_01)
risk.score_01_1 <- exp(X%*%res01_1$beta.new)

# alpha=0.01, lambda=0, k=5, number of sorting time=10 (case02)
time.sort_02 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=10)
res02 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=0, k=5, time.sort_02)
risk.score_02 <- exp(X%*%res02$beta.new)
res02_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=0, time.sort_02)
risk.score_02_1 <- exp(X%*%res02_1$beta.new)

# alpha=0.01, lambda=0, k=5, number of sorting time=100 (case03)
time.sort_03 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=100)
res03 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=0, k=5, time.sort_03)
risk.score_03 <- exp(X%*%res03$beta.new)
res03_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=0, time.sort_03)
risk.score_03_1 <- exp(X%*%res03_1$beta.new)


# alpha=0.01, lambda=0.1, k=5, number of sorting time=2 (case04)
time.sort_04 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=2)
res04 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=0.1, k=5, time.sort_04)
risk.score_04 <- exp(X%*%res04$beta.new)
res04_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=0.1, time.sort_04)
risk.score_04_1 <- exp(X%*%res04_1$beta.new)

# alpha=0.01, lambda=0.1, k=5, number of sorting time=10 (case05)
time.sort_05 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=10)
res05 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=0.1, k=5, time.sort_05)
risk.score_05 <- exp(X%*%res05$beta.new)
res05_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=0.1, time.sort_05)
risk.score_05_1 <- exp(X%*%res05_1$beta.new)

# alpha=0.01, lambda=0.1, k=5, number of sorting time=100 (case06)
time.sort_06 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=100)
res06 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=0.1, k=5, time.sort_06)
risk.score_06 <- exp(X%*%res06$beta.new)
res06_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=0.1, time.sort_06)
risk.score_06_1 <- exp(X%*%res06_1$beta.new)


# alpha=0.01, lambda=1, k=5, number of sorting time=2 (case07)
time.sort_07 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=2)
res07 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=1, k=5, time.sort_07)
risk.score_07 <- exp(X%*%res07$beta.new)
res07_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=1, time.sort_07)
risk.score_07_1 <- exp(X%*%res07_1$beta.new)

# alpha=0.01, lambda=1, k=5, number of sorting time=10 (case08)
time.sort_08 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=10)
res08 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=1, k=5, time.sort_08)
risk.score_08 <- exp(X%*%res08$beta.new)
res08_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=1, time.sort_08)
risk.score_08_1 <- exp(X%*%res08_1$beta.new)

# alpha=0.01, lambda=1, k=5, number of sorting time=100 (case09)
time.sort_09 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=100)
res09 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=1, k=5, time.sort_09)
risk.score_09 <- exp(X%*%res09$beta.new)
res09_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=1, time.sort_09)
risk.score_09_1 <- exp(X%*%res09_1$beta.new)


# alpha=0.01, lambda=10, k=5, number of sorting time=2 (case10)
time.sort_10 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=2)
res10 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=10, k=5, time.sort_10)
risk.score_10 <- exp(X%*%res10$beta.new)
res10_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=10, time.sort_10)
risk.score_10_1 <- exp(X%*%res10_1$beta.new)

# alpha=0.01, lambda=10, k=5, number of sorting time=10 (case11)
time.sort_11 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=10)
res11 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=10, k=5, time.sort_11)
risk.score_11 <- exp(X%*%res11$beta.new)
res11_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=10, time.sort_11)
risk.score_11_1 <- exp(X%*%res11_1$beta.new)

# alpha=0.01, lambda=10, k=5, number of sorting time=100 (case12)
time.sort_12 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=100)
res12 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=10, k=5, time.sort_12)
risk.score_12 <- exp(X%*%res12$beta.new)
res12_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=10, time.sort_12)
risk.score_12_1 <- exp(X%*%res12_1$beta.new)


## Time-dependent AUC


# Loading packages

library(survival) 
library(timeROC)
library(nsROC)
library(timereg)
library(ggplot2)
library(reshape)
library(plyr)
library(tidyverse)
library(coxed)
library(gridExtra)
library(mgcv)


# Time dependent AUC (Cumulative/Dynamic time-dependent ROC curve)

# gradient descent

case00 <- c()
case01 <- c()
case02 <- c()
case03 <- c()
case04 <- c()
case05 <- c()
case06 <- c()
case07 <- c()
case08 <- c()
case09 <- c()
case10 <- c()
case11 <- c()
case12 <- c()
time.set <- seq(1,999,length.out=20)
for (i in time.set) {
  case00[i] <- cdROC(stime=So[,1],status=So[,2],marker=risk.score_cox,
                     predict.time=i)[["auc"]]
  case01[i] <- cdROC(stime=So[,1],status=So[,2],marker=risk.score_01,
                     predict.time=i)[["auc"]]
  case02[i] <- cdROC(stime=So[,1],status=So[,2],marker=risk.score_02,
                     predict.time=i)[["auc"]]
  case03[i] <- cdROC(stime=So[,1],status=So[,2],marker=risk.score_03,
                     predict.time=i)[["auc"]]
  case04[i] <- cdROC(stime=So[,1],status=So[,2],marker=risk.score_04,
                     predict.time=i)[["auc"]]
  case05[i] <- cdROC(stime=So[,1],status=So[,2],marker=risk.score_05,
                     predict.time=i)[["auc"]]
  case06[i] <- cdROC(stime=So[,1],status=So[,2],marker=risk.score_06,
                     predict.time=i)[["auc"]]
  case07[i] <- cdROC(stime=So[,1],status=So[,2],marker=risk.score_07,
                     predict.time=i)[["auc"]]
  case08[i] <- cdROC(stime=So[,1],status=So[,2],marker=risk.score_08,
                     predict.time=i)[["auc"]]
  case09[i] <- cdROC(stime=So[,1],status=So[,2],marker=risk.score_09,
                     predict.time=i)[["auc"]]
  case10[i] <- cdROC(stime=So[,1],status=So[,2],marker=risk.score_10,
                     predict.time=i)[["auc"]]
  case11[i] <- cdROC(stime=So[,1],status=So[,2],marker=risk.score_11,
                     predict.time=i)[["auc"]]
  case12[i] <- cdROC(stime=So[,1],status=So[,2],marker=risk.score_12,
                     predict.time=i)[["auc"]]
}
case00 <- case00[!is.na(case00)]
case01 <- case01[!is.na(case01)]
case02 <- case02[!is.na(case02)]
case03 <- case03[!is.na(case03)]
case04 <- case04[!is.na(case04)]
case05 <- case05[!is.na(case05)]
case06 <- case06[!is.na(case06)]
case07 <- case07[!is.na(case07)]
case08 <- case08[!is.na(case08)]
case09 <- case09[!is.na(case09)]
case10 <- case10[!is.na(case10)]
case11 <- case11[!is.na(case11)]
case12 <- case12[!is.na(case12)]



ROC.00 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_cox,
                  cause=1,weighting="marginal",times=So[,1])
case00 <- ROC.00[["AUC"]]

ROC.td01 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_01,
                    cause=1,weighting="marginal",times=So[,1])
case01 <- ROC.td01[["AUC"]]

ROC.td02 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_02,
                    cause=1,weighting="marginal",times=So[,1])
case02 <- ROC.td02[["AUC"]]

ROC.td03 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_03,
                    cause=1,weighting="marginal",times=So[,1])
case03 <- ROC.td03[["AUC"]]

ROC.td04 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_04,
                    cause=1,weighting="marginal",times=So[,1])
case04 <- ROC.td04[["AUC"]]

ROC.td05 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_05,
                    cause=1,weighting="marginal",times=So[,1])
case05 <- ROC.td05[["AUC"]]

ROC.td06 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_06,
                    cause=1,weighting="marginal",times=So[,1])
case06 <- ROC.td06[["AUC"]]

ROC.td07 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_07,
                    cause=1,weighting="marginal",times=So[,1])
case07 <- ROC.td07[["AUC"]]

ROC.td08 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_08,
                    cause=1,weighting="marginal",times=So[,1])
case08 <- ROC.td08[["AUC"]]

ROC.td09 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_09,
                    cause=1,weighting="marginal",times=So[,1])
case09 <- ROC.td09[["AUC"]]

ROC.td10 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_10,
                    cause=1,weighting="marginal",times=So[,1])
case10 <- ROC.td10[["AUC"]]

ROC.td11 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_11,
                    cause=1,weighting="marginal",times=So[,1])
case11 <- ROC.td11[["AUC"]]

ROC.td12 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_12,
                    cause=1,weighting="marginal",times=So[,1])
case12 <- ROC.td12[["AUC"]]


dt <- data.frame(time=ROC.00[["times"]], censor=dt5$censor, case00=case00,
                 case01=case01, case02=case02, case03=case03, case04=case04,
                 case05=case05, case06=case06, case07=case07, case08=case08,
                 case09=case09, case10=case10, case11=case11, case12=case12)

dt <- data.frame(time=veteran$time, censor=veteran$status, case00=case00,
                 case01=case01, case02=case02, case03=case03, case04=case04,
                 case05=case05, case06=case06, case07=case07, case08=case08,
                 case09=case09, case10=case10, case11=case11, case12=case12)

dt <- data.frame(time=time.set, case00=case00,
                 case01=case01, case02=case02, case03=case03, case04=case04,
                 case05=case05, case06=case06, case07=case07, case08=case08,
                 case09=case09, case10=case10, case11=case11, case12=case12)

dt <- data.frame(time=1:999, case00=case00,
                 case01=case01, case02=case02, case03=case03, case04=case04,
                 case05=case05, case06=case06, case07=case07, case08=case08,
                 case09=case09, case10=case10, case11=case11, case12=case12)
dt$censor <- ifelse(dt$time == 25 | dt$time == 83
                    | dt$time == 87 | dt$time == 97
                    | dt$time == 100 | dt$time == 103
                    | dt$time == 123 | dt$ time == 182
                    | dt$time == 231, 0, 1)
dt <- na.omit(dt)
dt1 <- melt(data = dt,
            id.vars = c("time", "censor"),
            measure.vars = c("case00", "case01", "case02",
                             "case03", "case04", "case05",
                             "case06", "case07", "case08",
                             "case09", "case10", "case11",
                             "case12"))
colnames(dt1) <- c("time", "censor", "case", "AUC")
dt2 <- na.omit(dt1)
aggregate(dt2$AUC, list(dt2$case), FUN=mean, na.action = na.omit)

dt1 <- data.frame(time=rep(ROC.00[["times"]],13),
                  censor=rep(dt5$censor,13),
                  case=c(rep("case00",137), rep("case01",137), rep("case02",137),
                         rep("case03",137), rep("case04",137),
                         rep("case05",137), rep("case06",137),
                         rep("case07",137), rep("case08",137),
                         rep("case09",137), rep("case10",137),
                         rep("case11",137), rep("case12",137)),
                  AUC=c(case00, case01, case02, case03, case04, case05, case06,
                        case07, case08, case09, case10, case11, case12))

dt1 <- data.frame(time=rep(veteran$time,13),
                  censor=rep(veteran$status,13),
                  case=c(rep("case00",137), rep("case01",137), rep("case02",137),
                         rep("case03",137), rep("case04",137),
                         rep("case05",137), rep("case06",137),
                         rep("case07",137), rep("case08",137),
                         rep("case09",137), rep("case10",137),
                         rep("case11",137), rep("case12",137)),
                  AUC=c(case00, case01, case02, case03, case04, case05, case06,
                        case07, case08, case09, case10, case11, case12))

dt1 <- data.frame(time=rep(time.set,13),
                  case=c(rep("case00",20), rep("case01",20), rep("case02",20),
                         rep("case03",20), rep("case04",20),
                         rep("case05",20), rep("case06",20),
                         rep("case07",20), rep("case08",20),
                         rep("case09",20), rep("case10",20),
                         rep("case11",20), rep("case12",20)),
                  AUC=c(case00, case01, case02, case03, case04, case05, case06,
                        case07, case08, case09, case10, case11, case12))

dt2 <- na.omit(dt1)

aggregate(dt2$AUC, list(dt2$case), FUN=mean, na.action = na.omit)

ggplot(dt2_12, aes(x=time, y=AUC, group=case, color=case)) +
  geom_point(aes(x=time, y=1, color=as.factor(censor))) +
  geom_line(aes(group=case, color=case, linetype=case)) +
  geom_vline(xintercept=time.sort3, col="darkgreen", linetype="dashed") +
  ggtitle("Time dependent AUC with risk score (gradient descent)") +
  xlab("time") + ylab("AUC") +
  #scale_x_continuous(limits = c(0, 200)) +
  theme(plot.title = element_text(hjust = 0.5))

ggplot(dt2_12, aes(x=time, y=AUC, group=case, color=case)) +
  geom_point(aes(x=time, y=1, color="green")) +
  geom_line(aes(group=case, color=case, linetype=case)) +
  geom_vline(xintercept=time.sort3, col="darkgreen", linetype="dashed") +
  ggtitle("Time dependent AUC with risk score (gradient descent)") +
  xlab("time") + ylab("AUC") +
  scale_x_continuous(limits = c(0, 200)) +
  theme(plot.title = element_text(hjust = 0.5))

dt2_1 <- dt2[dt2$case=="case00" | dt2$case=="case01" | 
               dt2$case=="case02" | dt2$case=="case03" |
               dt2$case=="case04",] 
dt2_01 <- dt2[dt2$case=="case00" | dt2$case=="case01",]
dt2_02 <- dt2[dt2$case=="case01" | dt2$case=="case02",]
dt2_03 <- dt2[dt2$case=="case01" | dt2$case=="case03",]
dt2_04 <- dt2[dt2$case=="case01" | dt2$case=="case04",]

dt2_2 <- dt2[dt2$case=="case00" | dt2$case=="case05" | 
               dt2$case=="case06" | dt2$case=="case07" |
               dt2$case=="case08",]
dt2_05 <- dt2[dt2$case=="case00" | dt2$case=="case05",]
dt2_06 <- dt2[dt2$case=="case05" | dt2$case=="case06",]
dt2_07 <- dt2[dt2$case=="case05" | dt2$case=="case07",]
dt2_08 <- dt2[dt2$case=="case05" | dt2$case=="case08",]

dt2_3 <- dt2[dt2$case=="case00" | dt2$case=="case09" | 
               dt2$case=="case10" | dt2$case=="case11" |
               dt2$case=="case12",]
dt2_09 <- dt2[dt2$case=="case00" | dt2$case=="case09",]
dt2_10 <- dt2[dt2$case=="case09" | dt2$case=="case10",]
dt2_11 <- dt2[dt2$case=="case09" | dt2$case=="case11",]
dt2_12 <- dt2[dt2$case=="case09" | dt2$case=="case12",]



















# gradient descent

ROC.td00_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_cox,
                      cause=1,weighting="marginal",times=So[,1])
case00_1 <- ROC.td00_1[["AUC"]]

ROC.td01_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_01_1,
                      cause=1,weighting="marginal",times=So[,1])
case01_1 <- ROC.td01_1[["AUC"]]

ROC.td02_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_02_1,
                      cause=1,weighting="marginal",times=So[,1])
case02_1 <- ROC.td02_1[["AUC"]]

ROC.td03_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_03_1,
                      cause=1,weighting="marginal",times=So[,1])
case03_1 <- ROC.td03_1[["AUC"]]

ROC.td04_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_04_1,
                      cause=1,weighting="marginal",times=So[,1])
case04_1 <- ROC.td04_1[["AUC"]]

ROC.td05_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_05_1,
                      cause=1,weighting="marginal",times=So[,1])
case05_1 <- ROC.td05_1[["AUC"]]

ROC.td06_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_06_1,
                      cause=1,weighting="marginal",times=So[,1])
case06_1 <- ROC.td06_1[["AUC"]]

ROC.td07_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_07_1,
                      cause=1,weighting="marginal",times=So[,1])
case07_1 <- ROC.td07_1[["AUC"]]

ROC.td08_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_08_1,
                      cause=1,weighting="marginal",times=So[,1])
case08_1 <- ROC.td08_1[["AUC"]]

ROC.td09_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_09_1,
                      cause=1,weighting="marginal",times=So[,1])
case09_1 <- ROC.td09_1[["AUC"]]

ROC.td10_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_10_1,
                      cause=1,weighting="marginal",times=So[,1])
case10_1 <- ROC.td10_1[["AUC"]]

ROC.td11_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_11_1,
                      cause=1,weighting="marginal",times=So[,1])
case11_1 <- ROC.td11_1[["AUC"]]

ROC.td12_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_12_1,
                      cause=1,weighting="marginal",times=So[,1])
case12_1 <- ROC.td12_1[["AUC"]]

dt_1 <- data.frame(time=ROC.td00_1[["times"]], case00_1=case00_1,
                   case01=case01_1, case02=case02_1, case03=case03_1, case04=case04_1,
                   case05=case05_1, case06=case06_1, case07=case07_1, case08=case08_1,
                   case09=case09_1, case10=case10_1, case11=case11_1, case12=case12_1)
dt1_1 <- data.frame(time=rep(ROC.td00_1[["times"]],13),
                    case=c(rep("case00_1",137), rep("case01_1",137), rep("case02_1",137),
                           rep("case03_1",137), rep("case04_1",137),
                           rep("case05_1",137), rep("case06_1",137),
                           rep("case07_1",137), rep("case08_1",137),
                           rep("case09_1",137), rep("case10_1",137),
                           rep("case11_1",137), rep("case12_1",137)),
                    AUC=c(case00_1, case01_1, case02_1, case03_1, 
                          case04_1, case05_1, case06_1, case07_1, 
                          case08_1, case09_1, case10_1, case11_1, case12_1))

dt2_1 <- na.omit(dt1_1)

aggregate(dt2_1$AUC, list(dt2_1$case), FUN=mean, na.action = na.omit)

ggplot(dt1_1, aes(x=time, y=AUC, group=case, color=case)) +
  geom_line() +
  ggtitle("Time dependent AUC with risk score (gradient descent)") +
  xlab("time") + ylab("AUC") +
  theme(plot.title = element_text(hjust = 0.5))


# ROC curve

TP1 <- ROC.td[["TP"]][,colnames(ROC.td[["TP"]])=="t=11"]
FP1 <- ROC.td[["FP"]][,colnames(ROC.td[["FP"]])=="t=11"]
TP2 <- ROC.td[["TP"]][,colnames(ROC.td[["TP"]])=="t=25"]
FP2 <- ROC.td[["FP"]][,colnames(ROC.td[["FP"]])=="t=25"]
TP3 <- ROC.td[["TP"]][,colnames(ROC.td[["TP"]])=="t=36"]
FP3 <- ROC.td[["FP"]][,colnames(ROC.td[["FP"]])=="t=36"]
TP4 <- ROC.td[["TP"]][,colnames(ROC.td[["TP"]])=="t=411"]
FP4 <- ROC.td[["FP"]][,colnames(ROC.td[["FP"]])=="t=411"]
TP5 <- ROC.td[["TP"]][,colnames(ROC.td[["TP"]])=="t=587"]
FP5 <- ROC.td[["FP"]][,colnames(ROC.td[["FP"]])=="t=587"]
TP <- c(TP1,TP2,TP3,TP4,TP5)
FP <- c(FP1,FP2,FP3,FP4,FP5)

time.survival <- c(rep("t=11",138),rep("t=25",552),rep("t=36",138),
                   rep("t=411",138),rep("t=587",138))
dt.ROC <- data.frame(times=time.survival,TP=TP,FP=FP)

ggplot(data=dt.ROC)+
  geom_line(mapping=aes(x=FP,
                        y=TP,
                        group=times,
                        color=times),
            size=1) +
  ggtitle("Time dependent ROC curve (veteran data)") +
  xlab("False Positive Rate") + ylab("True Positive Rate") +
  theme(plot.title = element_text(hjust = 0.5))


# Make AUC data

# uncensored
uncensored.density <- density(So[,1][So[,2]==1])
data5_1 <- data.frame(time=uncensored.density[["x"]], 
                      density=uncensored.density[["y"]])
data5_1$density.adjusted <- (max(na.omit(ROC.td[["AUC"]]))-min(na.omit(ROC.td[["AUC"]])))*
  (uncensored.density[["y"]]-min(uncensored.density[["y"]]))/
  (max(uncensored.density[["y"]])-min(uncensored.density[["y"]]))+min(na.omit(ROC.td[["AUC"]]))

# censored
censored.density <- density(So[,1][So[,2]==0])
data5_2 <- data.frame(time=censored.density[["x"]], 
                      density=censored.density[["y"]])
data5_2$density.adjusted <- (max(na.omit(ROC.td[["AUC"]]))-min(na.omit(ROC.td[["AUC"]])))*
  (censored.density[["y"]]-min(censored.density[["y"]]))/
  (max(censored.density[["y"]])-min(censored.density[["y"]]))+min(na.omit(ROC.td[["AUC"]]))

res.AUC <- data.frame(time=ROC.td[["times"]],
                      AUC=ROC.td[["AUC"]])
res.AUC <- melt(data = res.AUC, 
                id.vars = "time", 
                measure.vars = c("AUC"))
res.AUC$status <- sort(So)[,2]


# Time dependent AUC plot with ggplot2

res.AUC$censor <- ifelse(So[,2]==1,
                         1,min(na.omit(ROC.td[["AUC"]])))
ggplot() +
  geom_line(data=res.AUC, aes(x=time, y=value,
                              group=variable, color=variable)) +
  geom_point(data=res.AUC, aes(x=time, y=censor, color=as.factor(So[,2]))) +
  geom_line(data=data5_1, aes(x=time, y=density.adjusted), 
            size=1, colour='black') +
  geom_line(data=data5_2, aes(x=time, y=density.adjusted), 
            size=1, colour='orange') +
  scale_x_continuous(limits = c(0, max(So[,1]))) +
  geom_vline(xintercept = min(So[,1][So[,2]==1]),
             linetype="dotted", color = "blue", size=1) +
  ggtitle("Time dependent AUC with risk score (alpha=0.01, lambda=0.1, k=5, time.sort : 2)") +
  xlab("time") + ylab("AUC") +
  theme(plot.title = element_text(hjust = 0.5))



#----------------#







library(survival)
So <- with(veteran, Surv(time,status==1))
X <- model.matrix(~factor(trt)+karno+diagtime+age+factor(prior), data=veteran)[,-1]
eta <- predict(coxph(So ~ X))
model1 <- coxph(So ~ X)
risk.score_cox <- predict(object=coxph(So ~ X), newdata=veteran, type="risk") # risk score
beta_hat <- model1[["coefficients"]]
beta <- as.matrix(rep(0.5, ncol(X)))
time.sort <- sort(So[,1]) # sorting survival time
lambda <- seq(0,1,0.01) # parameter for k-fold crossvalidation



# Assume parametric basis distribution is Exponential distribution... 
lambda1 <- 0.003 # parameter for generate Y  
lambda2 <- 0.2/lambda1 # parameter for generate C 
beta0 <- 1:5 # true coefficients
Y <- c() # real survival time
C <- c() # censoring time
t <- c() # observed survival time
censor <- c() # censoring indicator
X <- matrix(, nrow=100, ncol=length(beta0)) # explanatory variables
U1 <- c() # random variable from U(0,1) for generate Y
U2 <- c() # random variable from U(0,1) for generate C 

for (i in 1:100) {
  U1[i] <- runif(1)
  U2[i] <- runif(1)
  X[i,] <- rnorm(5,mean=0,sd=1)
  Y[i] <- -(1/lambda1)*log(U1[i])*exp(-X[i,]%*%beta0)
  C[i] <- (lambda2)*(1-U2[i])
  t[i] <- min(Y[i],C[i])
  censor[i] <- ifelse(Y[i]<=C[i],1,0)
}

mean(1-censor) # censoring rate

dt5 <- data.frame(X=X, Y=Y, C=C, time=t, censor=censor)
head(dt5,10)

library(survival)
So <- with(dt5, Surv(time,censor==1))
X <- model.matrix(~X.1+X.2+X.3+X.4+X.5, data=dt5)[,-1]
eta <- predict(coxph(So ~ X))
model1 <- coxph(So ~ X)
risk.score_cox <- predict(object=coxph(So ~ X), newdata=dt5, type="risk") # risk score
beta_hat <- model1[["coefficients"]]
beta <- as.matrix(rep(0.5, ncol(X)))
time.sort <- sort(So[,1]) # sorting survival time
lambda <- seq(0,1,0.01) # parameter for k-fold crossvalidation



# alpha=0.01, lambda=0, k=5, number of sorting time=100 (case01)
time.sort_01 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=100)
res01 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=0, k=5, time.sort_01)
risk.score_01 <- exp(X%*%res01$beta.new)
res01_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=0, time.sort_01)
risk.score_01_1 <- exp(X%*%res01_1$beta.new)

# alpha=0.01, lambda=1, k=5, number of sorting time=100 (case02)
time.sort_02 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=100)
res02 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=1, k=5, time.sort_02)
risk.score_02 <- exp(X%*%res02$beta.new)
res02_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=1, time.sort_02)
risk.score_02_1 <- exp(X%*%res02_1$beta.new)

# alpha=0.01, lambda=10, k=5, number of sorting time=100 (case03)
time.sort_03 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=100)
res03 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=10, k=5, time.sort_03)
risk.score_03 <- exp(X%*%res03$beta.new)
res03_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=10, time.sort_03)
risk.score_03_1 <- exp(X%*%res03_1$beta.new)

# alpha=0.01, lambda=20, k=5, number of sorting time=100 (case04)
time.sort_04 <- seq(from=min(So[,1]), to=max(So[,1]), length.out=100)
res04 <- my.mini.gradient.U(So, X, alpha=0.01, lambda=20, k=5, time.sort_04)
risk.score_04 <- exp(X%*%res04$beta.new)
res04_1 <- my.gradient.descent.U(So, X, alpha=0.01, lambda=20, time.sort_04)
risk.score_04_1 <- exp(X%*%res04_1$beta.new)



## Time-dependent AUC


# Loading packages

library(survival) 
library(timeROC)
library(timereg)
library(ggplot2)
library(reshape)
library(plyr)
library(tidyverse)
library(coxed)
library(gridExtra)
library(mgcv)


# Time dependent AUC (Cumulative/Dynamic time-dependent ROC curve)

# mini-batch gradient descent

ROC.00 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_cox,
                    cause=1,weighting="marginal",times=So[,1])
case00 <- ROC.00[["AUC"]]

ROC.td01 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_01,
                    cause=1,weighting="marginal",times=So[,1])
case01 <- ROC.td01[["AUC"]]

ROC.td02 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_02,
                    cause=1,weighting="marginal",times=So[,1])
case02 <- ROC.td02[["AUC"]]

ROC.td03 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_03,
                    cause=1,weighting="marginal",times=So[,1])
case03 <- ROC.td03[["AUC"]]

ROC.td04 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_04,
                    cause=1,weighting="marginal",times=So[,1])
case04 <- ROC.td04[["AUC"]]


dt <- data.frame(time=ROC.00[["times"]], case00=case00,
                 case01=case01, case02=case02, case03=case03,
                 case04=case04)
dt1 <- data.frame(time=rep(ROC.00[["times"]],5),
                  case=c(rep("case00",100), rep("case01",100), rep("case02",100),
                         rep("case03",100), rep("case04",100)),
                  AUC=c(case00, case01, case02, case03, case04))

dt2 <- na.omit(dt1)

aggregate(dt2$AUC, list(dt2$case), FUN=mean, na.action = na.omit)

ggplot(dt1, aes(x=time, y=AUC, group=case, color=case)) +
  geom_line() +
  ggtitle("Time dependent AUC with risk score (mini-batch gradient descent)") +
  xlab("time") + ylab("AUC") +
  theme(plot.title = element_text(hjust = 0.5))

# gradient descent

ROC.td00_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_cox,
                  cause=1,weighting="marginal",times=So[,1])
case00_1 <- ROC.td00_1[["AUC"]]

ROC.td01_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_01_1,
                    cause=1,weighting="marginal",times=So[,1])
case01_1 <- ROC.td01_1[["AUC"]]

ROC.td02_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_02_1,
                    cause=1,weighting="marginal",times=So[,1])
case02_1 <- ROC.td02_1[["AUC"]]

ROC.td03_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_03_1,
                    cause=1,weighting="marginal",times=So[,1])
case03_1 <- ROC.td03_1[["AUC"]]

ROC.td04_1 <- timeROC(T=So[,1],delta=So[,2],marker=risk.score_04_1,
                      cause=1,weighting="marginal",times=So[,1])
case04_1 <- ROC.td04_1[["AUC"]]


dt_1 <- data.frame(time=ROC.td00_1[["times"]], case00_1=case00_1,
                 case01=case01_1, case02=case02_1, case03=case03_1,
                 case04=case04_1)
dt1_1 <- data.frame(time=rep(ROC.td00_1[["times"]],5),
                  case=c(rep("case00_1",100), rep("case01_1",100), rep("case02_1",100),
                         rep("case03_1",100), rep("case04_1",100)),
                  AUC=c(case00_1, case01_1, case02_1, case03_1, case04_1))

dt2_1 <- na.omit(dt1_1)

aggregate(dt2_1$AUC, list(dt2_1$case), FUN=mean, na.action = na.omit)

ggplot(dt1_1, aes(x=time, y=AUC, group=case, color=case)) +
  geom_line() +
  ggtitle("Time dependent AUC with risk score (gradient descent)") +
  xlab("time") + ylab("AUC") +
  theme(plot.title = element_text(hjust = 0.5))


# ROC curve

TP1 <- ROC.td[["TP"]][,colnames(ROC.td[["TP"]])=="t=11"]
FP1 <- ROC.td[["FP"]][,colnames(ROC.td[["FP"]])=="t=11"]
TP2 <- ROC.td[["TP"]][,colnames(ROC.td[["TP"]])=="t=25"]
FP2 <- ROC.td[["FP"]][,colnames(ROC.td[["FP"]])=="t=25"]
TP3 <- ROC.td[["TP"]][,colnames(ROC.td[["TP"]])=="t=36"]
FP3 <- ROC.td[["FP"]][,colnames(ROC.td[["FP"]])=="t=36"]
TP4 <- ROC.td[["TP"]][,colnames(ROC.td[["TP"]])=="t=411"]
FP4 <- ROC.td[["FP"]][,colnames(ROC.td[["FP"]])=="t=411"]
TP5 <- ROC.td[["TP"]][,colnames(ROC.td[["TP"]])=="t=587"]
FP5 <- ROC.td[["FP"]][,colnames(ROC.td[["FP"]])=="t=587"]
TP <- c(TP1,TP2,TP3,TP4,TP5)
FP <- c(FP1,FP2,FP3,FP4,FP5)

time.survival <- c(rep("t=11",138),rep("t=25",552),rep("t=36",138),
                   rep("t=411",138),rep("t=587",138))
dt.ROC <- data.frame(times=time.survival,TP=TP,FP=FP)

ggplot(data=dt.ROC)+
  geom_line(mapping=aes(x=FP,
                        y=TP,
                        group=times,
                        color=times),
            size=1) +
  ggtitle("Time dependent ROC curve (veteran data)") +
  xlab("False Positive Rate") + ylab("True Positive Rate") +
  theme(plot.title = element_text(hjust = 0.5))


# Make AUC data

# uncensored
uncensored.density <- density(So[,1][So[,2]==1])
data5_1 <- data.frame(time=uncensored.density[["x"]], 
                      density=uncensored.density[["y"]])
data5_1$density.adjusted <- (max(na.omit(ROC.td[["AUC"]]))-min(na.omit(ROC.td[["AUC"]])))*
  (uncensored.density[["y"]]-min(uncensored.density[["y"]]))/
  (max(uncensored.density[["y"]])-min(uncensored.density[["y"]]))+min(na.omit(ROC.td[["AUC"]]))

# censored
censored.density <- density(So[,1][So[,2]==0])
data5_2 <- data.frame(time=censored.density[["x"]], 
                      density=censored.density[["y"]])
data5_2$density.adjusted <- (max(na.omit(ROC.td[["AUC"]]))-min(na.omit(ROC.td[["AUC"]])))*
  (censored.density[["y"]]-min(censored.density[["y"]]))/
  (max(censored.density[["y"]])-min(censored.density[["y"]]))+min(na.omit(ROC.td[["AUC"]]))

res.AUC <- data.frame(time=ROC.td[["times"]],
                      AUC=ROC.td[["AUC"]])
res.AUC <- melt(data = res.AUC, 
                id.vars = "time", 
                measure.vars = c("AUC"))
res.AUC$status <- sort(So)[,2]


# Time dependent AUC plot with ggplot2

res.AUC$censor <- ifelse(So[,2]==1,
                      1,min(na.omit(ROC.td[["AUC"]])))
ggplot() +
  geom_line(data=res.AUC, aes(x=time, y=value,
                           group=variable, color=variable)) +
  geom_point(data=res.AUC, aes(x=time, y=censor, color=as.factor(So[,2]))) +
  geom_line(data=data5_1, aes(x=time, y=density.adjusted), 
            size=1, colour='black') +
  geom_line(data=data5_2, aes(x=time, y=density.adjusted), 
            size=1, colour='orange') +
  scale_x_continuous(limits = c(0, max(So[,1]))) +
  geom_vline(xintercept = min(So[,1][So[,2]==1]),
             linetype="dotted", color = "blue", size=1) +
  ggtitle("Time dependent AUC with risk score (alpha=0.01, lambda=0.1, k=5, time.sort : 2)") +
  xlab("time") + ylab("AUC") +
  theme(plot.title = element_text(hjust = 0.5))
