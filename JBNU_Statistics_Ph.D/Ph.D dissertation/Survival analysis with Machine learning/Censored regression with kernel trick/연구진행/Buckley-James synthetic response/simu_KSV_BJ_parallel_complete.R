################################################################################
# 박사학위논문 제1주제: 중도절단 생존자료에 대한 앙상블 커널 능형 회귀 모의실험
# (KSV vs KSV+BJ Doubly Robust Synthetic Response 비교 / Polynomial & Gaussian 커널 / 병렬 처리)
#
# [주요 보강 및 기존 코드(simu211005) 대비 수정 내역]
#  1. KSV + Buckley-James (Doubly Robust / Augmented KSV) 인조변수 모듈 추가
#     - 중심화 Gaussian KRR + GCV 기반 파일럿 평균함수 추정 (n > 250 시 고속 Nystrom 적용)
#     - 잔차 Kaplan-Meier(Efron tail completion 포함) + 벡터화 조건부 기댓값 계산
#     - 이산형 망원합(telescoping) 항등식을 보존하는 KSV+BJ (Y^DR) 계산식 구현
#  2. 기존 R 코드 5가지 버그 완전 수정
#     - [버그 1] Sub-sampling(PKRS/GKRS) 최종 적합 시 y.train.s 대신 실제 y.train이
#                혼입되던 오류 및 rmse2.c <- h2_2.c$rmse1 오타 수정
#     - [버그 2] Train/Test 데이터 생성 시 동일 난수 시드(seed=i) 공유 문제 수정
#                (Train: seed = rep_id, Test: seed = rep_id + 100000L 분리)
#     - [버그 3] Random Forest(PKRR/GKRR) 내부 boot.rmse1/boot.rmse2 초기화 누락 및
#                p=1/m=1 차원 축소(drop=FALSE 미지정) 오류 수정
#     - [버그 4] 논문 본문(3.3절, 6.1절)과 일치하도록 Polynomial 커널 및
#                Gaussian 커널 통합 구현 + 모형식 선택 옵션(dgp.mode) 제공
#     - [버그 5] cv.kernel()의 5-fold 분할식 (1:n) %/% k == i (정수 나눗셈 오류로
#                표본 일부만 검증에 사용됨) -> ((seq_len(n) - 1) %% k) + 1 (나머지 연산) 수정
#  3. 병렬 처리(parallel / foreach / doParallel) 및 공통 난수(Paired Comparison) 적용
#     - 1회 반복(rep_id)당 생성된 동일 데이터로 16개 방법론을 동시 평가하여 속도 향상 및 분산 축소
#     - Windows / macOS / Linux 환경 모두 호환되는 PSOCK 클러스터 기반 병렬화 구현
################################################################################

## ============================================================================
## 0. 필수 패키지 로드 및 설치 안내
## ============================================================================
required.pkgs <- c("survival", "parallel", "foreach", "doParallel", "ggplot2")
missing.pkgs  <- required.pkgs[!vapply(required.pkgs, requireNamespace,
                                       logical(1), quietly = TRUE)]
if (length(missing.pkgs) > 0) {
  stop("다음 패키지를 먼저 설치해주세요: ", paste(missing.pkgs, collapse = ", "),
       "\n설치 명령어: install.packages(c(",
       paste(sprintf('"%s"', missing.pkgs), collapse = ", "), "))")
}

library(survival)
library(parallel)
library(foreach)
library(doParallel)
library(ggplot2)


## ============================================================================
## 1. 중도절단 분포 생존함수 추정: Kaplan-Meier 추정량 (기존 km.surv 유지)
## ============================================================================
# 입력:
#   time : 관측 생존시간 벡터 T_i = min(Y_i, C_i)
#   cens : 사건 지시변수 벡터 delta_i = I(Y_i <= C_i) (1=사건 발생, 0=중도절단)
# 출력:
#   est  : 각 관측 시점 T_i에서의 중도절단 생존함수 추정값 S_C(T_i) = 1 - G_hat(T_i)
# 참고:
#   분모가 0이 되는 현상을 완화하기 위해 (1 + n_y)/(2 + n_y) 평활 KM 형태를 사용
km.surv <- function(time, cens) {
  n  <- length(time)
  Y  <- matrix(rep(time, times = n), ncol = n)      # 행 i: time[i]
  IY <- (Y > matrix(rep(time, each = n), ncol = n)) # IY[i,j] = 1 iff time[i] > time[j]
  ny <- colSums(IY)                                 # time[j]보다 큰 관측치 수 (위험집합 크기 - 1)
  ny <- (1 + ny) / (2 + ny)                         # 평활 KM 승수
  NY <- matrix(rep(ny, times = n), ncol = n)
  # I[i,j] = 1 iff (cens[i] == 0 [중도절단]) AND (time[i] <= time[j])
  I  <- (matrix(rep(cens, times = n), ncol = n) + IY == 0)
  est <- apply(NY^I, 2, prod)
  return(as.numeric(est))
}


## ============================================================================
## 2. KSV + Buckley-James (Doubly Robust / Augmented KSV) 인조변수 생성 모듈
## ============================================================================

## 2-1. 고속 중심화 Gaussian KRR 파일럿 추정기 (GCV 기반 lambda 자동 선택)
##   - Buckley-James 평균함수 m_hat(X) 추정에 사용
##   - n <= max.landmarks(기본 250): 전체 커널 행렬 고유값 분해(exact KRR)
##   - n >  max.landmarks(예: test data u=1000): Nystrom 랜드마크 근사 + Thin SVD
##     -> 연산 복잡도를 O(n^3)에서 O(n * M^2)로 낮추어 테스트셋에서도 수십 ms 내 완료
fit.pilot.krr.gcv <- function(X, y,
                              lambda.grid   = 10^seq(-3, 2, length.out = 25),
                              max.landmarks = 250L) {
  X <- as.matrix(X)
  y <- as.numeric(y)
  n <- nrow(X)
  p <- ncol(X)

  # (1) 설명변수 표준화 (상수열로 인한 0 나눗셈 방어)
  x.mean <- colMeans(X)
  x.sd   <- apply(X, 2, sd)
  x.sd[x.sd == 0 | is.na(x.sd)] <- 1
  X.std  <- scale(X, center = x.mean, scale = x.sd)

  # (2) 반응변수 중심화 (커널 능형 회귀의 0 수축 편향 방지)
  y.bar <- mean(y)
  y.cen <- y - y.bar
  sigma <- 1 / p

  if (n <= max.landmarks) {
    # --- [경로 A] Exact Full Gaussian KRR (n <= 250) ---
    D   <- as.matrix(dist(X.std, method = "euclidean"))
    K   <- exp(-sigma * D^2)
    eig <- eigen(K, symmetric = TRUE)
    U   <- eig$vectors
    d   <- pmax(eig$values, 0)
    Uty <- as.numeric(crossprod(U, y.cen))

    # 모든 lambda 후보에 대해 GCV 고속 평가
    gcv.vals <- numeric(length(lambda.grid))
    for (l in seq_along(lambda.grid)) {
      lam    <- lambda.grid[l]
      shrink <- d / (d + lam)
      yhat.c <- as.numeric(U %*% (shrink * Uty))
      rss    <- sum((y.cen - yhat.c)^2)
      df.eff <- sum(shrink)
      denom  <- (1 - df.eff / n)^2
      gcv.vals[l] <- if (denom > 1e-8) (rss / n) / denom else Inf
    }

    best.lam <- lambda.grid[which.min(gcv.vals)]
    m.hat    <- y.bar + as.numeric(U %*% ((d / (d + best.lam)) * Uty))

  } else {
    # --- [경로 B] 고속 Nystrom Landmark Gaussian KRR (n > 250) ---
    # 균등 간격 인덱스 선택으로 재현성 확보 (별도 난수 소모 없음)
    lm.idx <- unique(round(seq(1, n, length.out = max.landmarks)))
    X.lm   <- X.std[lm.idx, , drop = FALSE]

    # K_mm 및 K_nm 계산 (유클리드 거리 제곱 행렬)
    D.mm <- as.matrix(dist(X.lm, method = "euclidean"))
    K.mm <- exp(-sigma * D.mm^2)

    sq.all <- rowSums(X.std^2)
    sq.lm  <- rowSums(X.lm^2)
    D2.nm  <- pmax(outer(sq.all, sq.lm, "+") - 2 * (X.std %*% t(X.lm)), 0)
    K.nm   <- exp(-sigma * D2.nm)

    # K_mm = V * diag(ev) * V^T -> 특징 행렬 Phi = K_nm * V * ev^{-1/2}
    eig.m <- eigen(K.mm, symmetric = TRUE)
    keep  <- which(eig.m$values > 1e-10)
    V.m   <- eig.m$vectors[, keep, drop = FALSE]
    ev.m  <- eig.m$values[keep]

    Phi   <- K.nm %*% sweep(V.m, 2, 1 / sqrt(ev.m), "*")
    sv    <- svd(Phi, nu = ncol(Phi), nv = 0)
    U     <- sv$u
    d     <- sv$d^2
    Uty   <- as.numeric(crossprod(U, y.cen))

    gcv.vals <- numeric(length(lambda.grid))
    for (l in seq_along(lambda.grid)) {
      lam    <- lambda.grid[l]
      shrink <- d / (d + lam)
      yhat.c <- as.numeric(U %*% (shrink * Uty))
      rss    <- sum((y.cen - yhat.c)^2)
      df.eff <- sum(shrink)
      denom  <- (1 - df.eff / n)^2
      gcv.vals[l] <- if (denom > 1e-8) (rss / n) / denom else Inf
    }

    best.lam <- lambda.grid[which.min(gcv.vals)]
    m.hat    <- y.bar + as.numeric(U %*% ((d / (d + best.lam)) * Uty))
  }

  return(list(m.hat = m.hat, best.lam = best.lam))
}


## 2-2. Buckley-James 잔차 Kaplan-Meier 기반 조건부 기댓값 함수 E[e | e > r] 생성기
##   - 가법 모형 Y_i = m(X_i) + e_i 가정 하에 잔차 e_i = T_i - m_hat(X_i) 분포를
##     Kaplan-Meier로 비모수 추정
##   - Efron tail completion: 최대 잔차가 중도절단(delta=0)인 경우 사건으로 간주하여
##     확률 질량의 합이 정확히 1이 되도록 보정
##   - findInterval() + 역누적합(reverse cumsum)을 사용하여 O(log n) 고속 벡터화 계산
build.bj.resid.condexp <- function(resid, delta) {
  n     <- length(resid)
  ord   <- order(resid)
  e.ord <- resid[ord]
  d.ord <- delta[ord]

  # Efron tail completion
  if (d.ord[n] == 0) {
    d.ord[n] <- 1
  }

  # survival::survfit을 이용한 잔차 KM 생존함수 추정 (동점 자동 처리)
  km.fit   <- survival::survfit(survival::Surv(e.ord, d.ord) ~ 1)
  e.uniq   <- km.fit$time
  S.e      <- km.fit$surv
  S.e.prev <- c(1, S.e[-length(S.e)])
  w.all    <- S.e.prev - S.e

  # 양의 확률 질량(점프)을 갖는 지점만 추출 및 정규화
  pos    <- which(w.all > 1e-12)
  e.mass <- e.uniq[pos]
  w.mass <- w.all[pos]
  w.mass <- w.mass / sum(w.mass)

  L      <- length(e.mass)
  rev.w  <- rev(cumsum(rev(w.mass)))           # sum_{j >= k} w_j
  rev.we <- rev(cumsum(rev(w.mass * e.mass)))  # sum_{j >= k} w_j * e_j

  # 임의의 잔차 임계값 벡터 r에 대해 E[e | e > r]을 반환하는 함수
  cond.exp.fn <- function(r) {
    r   <- as.numeric(r)
    idx <- findInterval(r, e.mass) + 1L        # e.mass[idx] > r 인 최소 인덱스
    out <- numeric(length(r))

    in.range <- (idx <= L)
    if (any(in.range)) {
      vi <- idx[in.range]
      out[in.range] <- rev.we[vi] / rev.w[vi]
    }
    # r >= max(e.mass)인 오른쪽 극단 꼬리에서는 자연 하한 r (즉 Q(u, x) = u) 부여
    if (any(!in.range)) {
      out[!in.range] <- r[!in.range]
    }
    return(out)
  }

  return(list(cond.exp.fn = cond.exp.fn, e.mass = e.mass, w.mass = w.mass))
}


## 2-3. [핵심 함수] KSV / 순수 BJ / KSV+BJ(Doubly Robust) 인조변수 일괄 생성 함수
##   이산형 Doubly Robust 공식 (논문 식 A.8):
##     Y_i^{DR} = delta_i * T_i / S_C(T_i)
##                + (1 - delta_i) * Q_hat(T_i, X_i) / S_C(T_i)
##                - sum_{c_(k) <= T_i} Q_hat(c_(k), X_i) * [1/S_C(c_(k)) - 1/S_C(c_(k)-)]
##
##   여기서 S_C(t) = 1 - G_hat(t)에 동일한 하한 min.sc를 적용하면,
##   망원합 항등식 sum_{c_(k) <= T_i} d(1/S_C(c_(k))) = 1/S_C(T_i) - 1 이 정확히 보존됨.
make.ksv.bj.synthetic <- function(time, delta, X,
                                  max.iter  = 5L,
                                  tol       = 1e-4,
                                  min.sc    = 0.05,
                                  clip.zero = FALSE) {
  time  <- as.numeric(time)
  delta <- as.numeric(delta)
  X     <- as.matrix(X)
  n     <- length(time)

  # Step 1. 중도절단 생존함수 S_C(t) = 1 - G_hat(t) 추정 및 기존 KSV 인조변수 생성
  g.sc  <- km.surv(time, delta)
  y.ksv <- ifelse(time <= quantile(time, probs = 0.98), time * delta / g.sc, 0)
  y.ksv <- ifelse(y.ksv < 0, 0, y.ksv)

  # 중도절단이 전혀 없는 경우 (0% censoring): 모든 인조변수 = 관측 생존시간
  if (all(delta == 1)) {
    return(list(y.dr = time, y.ksv = time, y.bj = time, S.c = rep(1, n), m.hat = time))
  }

  # Step 2. Buckley-James 반복 추정 (초기값: 기존 KSV에 대한 고속 Gaussian KRR)
  pilot <- fit.pilot.krr.gcv(X, y.ksv)
  m.hat <- pilot$m.hat
  y.bj  <- time

  for (iter in seq_len(max.iter)) {
    resid.obj <- build.bj.resid.condexp(time - m.hat, delta)
    Q.at.T    <- m.hat + resid.obj$cond.exp.fn(time - m.hat)
    y.bj.new  <- delta * time + (1 - delta) * Q.at.T

    pilot.new <- fit.pilot.krr.gcv(X, y.bj.new)
    m.hat.new <- pilot.new$m.hat

    rel.diff <- sqrt(mean((m.hat.new - m.hat)^2)) / (sd(time) + 1e-8)
    m.hat    <- m.hat.new
    y.bj     <- y.bj.new
    if (rel.diff < tol) break
  }

  # 수렴된 m.hat으로 최종 조건부 기댓값 함수 확정
  resid.obj <- build.bj.resid.condexp(time - m.hat, delta)
  Q.at.T    <- m.hat + resid.obj$cond.exp.fn(time - m.hat)
  y.bj      <- delta * time + (1 - delta) * Q.at.T

  # Step 3. 이산형 KSV+BJ (Doubly Robust) 적분항 및 최종 인조변수 계산
  cens.idx  <- which(delta == 0)
  c.times   <- sort(unique(time[cens.idx]))         # 고유 중도절단 시점 c_(1) < ... < c_(m)
  c.match   <- match(c.times, time)
  Sc.c      <- g.sc[c.match]

  # 꼬리 발산 방지 하한 적용 (Sc.c와 Sc.T에 동일 적용하여 망원합 보존)
  Sc.c.safe <- pmax(Sc.c, min.sc)
  Sc.T.safe <- pmax(g.sc, min.sc)

  # 이산 증분: d(1 / S_C(c_(k))) = 1/S_C(c_(k)) - 1/S_C(c_(k)-)
  Sc.c.prev <- c(1, Sc.c.safe[-length(Sc.c.safe)])
  d.inv.Sc  <- (1 / Sc.c.safe) - (1 / Sc.c.prev)

  # n x m 행렬 연산으로 모든 관측치 i의 적분항 일괄 산출
  R.mat    <- outer(-m.hat, c.times, "+")           # c_(k) - m_hat(X_i)
  E.mat    <- matrix(resid.obj$cond.exp.fn(as.vector(R.mat)),
                     nrow = n, ncol = length(c.times))
  Q.mat    <- E.mat + m.hat                         # Q_hat(c_(k), X_i)
  Ind.mat  <- outer(time, c.times, ">=")            # I(c_(k) <= T_i)
  int.term <- as.numeric((Q.mat * Ind.mat) %*% d.inv.Sc)

  # 최종 KSV+BJ 인조변수
  y.dr <- (delta * time) / Sc.T.safe +
          ((1 - delta) * Q.at.T) / Sc.T.safe -
          int.term

  if (clip.zero) {
    y.dr <- ifelse(y.dr < 0, 0, y.dr)
  }

  return(list(
    y.dr  = y.dr,
    y.ksv = y.ksv,
    y.bj  = y.bj,
    S.c   = Sc.T.safe,
    m.hat = m.hat
  ))
}


## ============================================================================
## 3. 모의실험 데이터 생성기 및 중도절단 모수(a) 자동 보정 함수
## ============================================================================

## 3-1. 목표 중도절단율(target.rate)에 해당하는 C ~ N(a, 1^2)의 평균 a 자동 탐색
##   - dgp.mode = "dissertation" : mu_i = 1 + sum_{j=1}^p (x_ij / 10)^j  (논문 6.1절)
##   - dgp.mode = "quadratic"    : mu_i = 10 + sum_{j=1}^p (x_ij / 10)^2 (기존 R 스크립트)
calibrate.censoring.a <- function(p, target.rate,
                                  dgp.mode = c("dissertation", "quadratic"),
                                  N.mc     = 100000L,
                                  seed     = 2026L) {
  dgp.mode <- match.arg(dgp.mode)
  if (target.rate <= 0) {
    return(if (dgp.mode == "dissertation") 20 else 30) # 사실상 0% 중도절단
  }

  set.seed(seed)
  X <- matrix(runif(N.mc * p, -10, 10), nrow = N.mc, ncol = p)
  if (dgp.mode == "dissertation") {
    powers <- matrix(rep(seq_len(p), each = N.mc), nrow = N.mc, ncol = p)
    mu     <- 1 + rowSums((X / 10)^powers)
  } else {
    mu     <- 10 + rowSums((X / 10)^2)
  }
  y <- pmax(0, rnorm(N.mc, mean = mu, sd = 1))
  z <- rnorm(N.mc, mean = 0, sd = 1) # C = pmax(0, a + z)

  # P(Y > C) - target.rate = 0 의 근 탐색
  obj.fn <- function(a) {
    cen <- pmax(0, a + z)
    mean(y > cen) - target.rate
  }
  root <- uniroot(obj.fn, interval = c(-5, 40), tol = 1e-4)
  return(root$root)
}

## 3-2. 통합 모의실험 데이터 생성 함수 (기존 열 순서 유지: ys, x1..xp, y)
dat.gen <- function(n, a, p,
                    dgp.mode      = c("dissertation", "quadratic"),
                    response.type = c("KSV_BJ", "KSV", "BJ"),
                    seed          = NULL,
                    min.sc        = 0.05,
                    clip.zero     = FALSE) {
  dgp.mode      <- match.arg(dgp.mode)
  response.type <- match.arg(response.type)
  if (!is.null(seed)) set.seed(seed)

  # (1) 설명변수 생성: x_ij ~ U(-10, 10)
  X <- matrix(runif(n * p, -10, 10), nrow = n, ncol = p)
  colnames(X) <- paste0("x", seq_len(p))

  # (2) 비선형 평균함수 mu_i 및 실제 생존시간 Y_i 생성
  if (dgp.mode == "dissertation") {
    powers <- matrix(rep(seq_len(p), each = n), nrow = n, ncol = p)
    mu.i   <- 1 + rowSums((X / 10)^powers)
  } else {
    mu.i   <- 10 + rowSums((X / 10)^2)
  }
  y.i <- pmax(0, rnorm(n, mean = mu.i, sd = 1))

  # (3) 중도절단시간 C_i ~ N(a, 1^2) 및 관측자료 (T_i, delta_i) 생성
  cen   <- pmax(0, rnorm(n, mean = a, sd = 1))
  pre.T <- pmin(y.i, cen)
  delta <- as.numeric(y.i <= cen)

  # (4) 인조변수 생성 (KSV / KSV+BJ / 순수 BJ 선택)
  syn <- make.ksv.bj.synthetic(time = pre.T, delta = delta, X = X,
                               max.iter = 5L, min.sc = min.sc, clip.zero = clip.zero)
  y.i.s <- switch(response.type,
                  "KSV_BJ" = syn$y.dr,
                  "KSV"    = syn$y.ksv,
                  "BJ"     = syn$y.bj)

  dat.sim <- data.frame(ys = y.i.s, X, y = y.i)
  return(dat.sim)
}


## ============================================================================
## 4. 커널 행렬(Polynomial / Gaussian) 및 커널 능형 회귀(KRR) 핵심 함수
## ============================================================================

## 4-1. 통합 커널 행렬 생성 함수 (논문 3.3절 p.28~30 수식 정확 구현)
##   - kernel.type = "poly"     : k(x_i, x_j) = [(1 / p^2) * (x_i^T x_j) + 1]^3
##   - kernel.type = "gaussian" : k(x_i, x_j) = exp(-(1 / p) * ||x_i - x_j||^2)
##   - drop = FALSE 적용으로 설명변수가 1개(m=1 또는 p=1)일 때도 행렬 구조 안전 유지
make.kernel.matrix <- function(dat.train, dat.test,
                               kernel.type = c("poly", "gaussian")) {
  kernel.type <- match.arg(kernel.type)

  data1 <- as.data.frame(dat.train)
  data2 <- as.data.frame(dat.test)
  n     <- nrow(data1)

  X.train   <- as.matrix(data1[, c(-1, -ncol(data1)), drop = FALSE])
  y.train.s <- as.matrix(data1[, 1, drop = FALSE])
  y.train   <- as.matrix(data1[, ncol(data1), drop = FALSE])

  X.test    <- as.matrix(data2[, c(-1, -ncol(data2)), drop = FALSE])
  y.test.s  <- as.matrix(data2[, 1, drop = FALSE])
  y.test    <- as.matrix(data2[, ncol(data2), drop = FALSE])

  X1 <- rbind(X.train, X.test)
  p  <- ncol(X1)
  n1 <- nrow(X1)

  if (kernel.type == "poly") {
    # Polynomial kernel: alpha = 1/p^2, beta = 1, gamma = 3
    alpha <- 1 / (p^2)
    K     <- (alpha * tcrossprod(X1) + 1)^3
  } else {
    # Gaussian (RBF) kernel: sigma = 1/p
    sigma <- 1 / p
    D     <- as.matrix(dist(X1, method = "euclidean", p = 2))
    K     <- exp(-sigma * D^2)
  }

  K.train <- K[1:n, 1:n, drop = FALSE]
  K.test  <- K[1:n, (n + 1):n1, drop = FALSE]

  return(list(
    K.train   = K.train,
    K.test    = K.test,
    K         = K,
    y.train.s = y.train.s,
    y.test.s  = y.test.s,
    y.train   = y.train,
    y.test    = y.test
  ))
}

## 4-2. 커널 능형 회귀 계수 추정: d_hat = (K + lambda * I_n)^{-1} y
##   - Polynomial 커널에서 극소 lambda 시 간헐적 수치 특이성(near-singular) 방어 포함
my.kernel.regression <- function(y, K, lambda) {
  if (lambda <= 0) {
    stop("lambda는 양수여야 합니다.")
  }
  y <- as.matrix(y)
  K <- as.matrix(K)
  n <- nrow(K)
  A <- K + lambda * diag(1, nrow = n, ncol = n)

  d.hat <- tryCatch(
    solve(A, y),
    error = function(e) {
      # 수치 특이성 발생 시 미세 jitter 추가 후 재계산
      solve(A + 1e-6 * diag(1, nrow = n, ncol = n), y)
    }
  )

  y.hat <- as.numeric(K %*% d.hat)
  y.hat <- ifelse(y.hat < 0, 0, y.hat) # 생존시간 비음수 조건
  return(list(d.hat = d.hat, y.hat = y.hat))
}

## 4-3. 학습(Fitting) 함수
fit.kernel <- function(y.train.s, y.train, K.train, lambda) {
  y.train.s <- as.numeric(y.train.s)
  y.train   <- as.numeric(y.train)
  g         <- my.kernel.regression(y.train.s, K.train, lambda)
  y.pred    <- g$y.hat

  rmse1 <- sqrt(mean((y.train.s - y.pred)^2)) # Synthetic 기준 RMSE
  rmse2 <- sqrt(mean((y.train   - y.pred)^2)) # Original  기준 RMSE

  return(list(d.hat = g$d.hat, y.pred = y.pred, rmse1 = rmse1, rmse2 = rmse2))
}

## 4-4. 예측(Prediction) 함수
pred.kernel <- function(y.test.s, y.test, K.test, d.hat) {
  y.test.s <- as.numeric(y.test.s)
  y.test   <- as.numeric(y.test)
  y.hat    <- as.numeric(crossprod(K.test, d.hat)) # t(K.test) %*% d.hat
  y.hat    <- ifelse(y.hat < 0, 0, y.hat)

  rmse1 <- sqrt(mean((y.test.s - y.hat)^2))
  rmse2 <- sqrt(mean((y.test   - y.hat)^2))

  return(list(y.hat = y.hat, rmse1 = rmse1, rmse2 = rmse2))
}

## 4-5. K-fold 교차검증 함수
##   [버그 5 수정] 기존 (1:n) %/% k == i (정수 나눗셈) -> 나머지 연산으로 전체 n개 균등 분할
cv.kernel <- function(y.train.s, y.train, K.train, k = 5L, grid.l) {
  if (any(grid.l <= 0)) stop("모든 lambda 후보는 양수여야 합니다.")

  K.sim   <- as.matrix(K.train)
  y.sim.s <- as.numeric(y.train.s)
  y.sim   <- as.numeric(y.train)
  n       <- nrow(K.sim)
  r       <- length(grid.l)

  # 무작위 셔플 후 1..k fold에 전체 n개 관측치를 빠짐없이 균등 배정
  perm    <- sample.int(n, n, replace = FALSE)
  fold.id <- rep(seq_len(k), length.out = n)

  cv.rmse1 <- matrix(NA_real_, nrow = r, ncol = k)
  cv.rmse2 <- matrix(NA_real_, nrow = r, ncol = k)

  for (i in seq_len(k)) {
    test.idx  <- perm[fold.id == i]
    train.idx <- perm[fold.id != i]

    K.tr  <- K.sim[train.idx, train.idx, drop = FALSE]
    K.te  <- K.sim[train.idx, test.idx,  drop = FALSE]
    ys.tr <- y.sim.s[train.idx]
    ys.te <- y.sim.s[test.idx]
    y.tr  <- y.sim[train.idx]
    y.te  <- y.sim[test.idx]

    for (j in seq_len(r)) {
      a1 <- fit.kernel(ys.tr, y.tr, K.tr, grid.l[j])
      a2 <- pred.kernel(ys.te, y.te, K.te, a1$d.hat)
      cv.rmse1[j, i] <- a2$rmse1
      cv.rmse2[j, i] <- a2$rmse2
    }
  }

  return(list(lambda = grid.l, cv.rmse1 = cv.rmse1, cv.rmse2 = cv.rmse2))
}


## ============================================================================
## 5. 단일 커널에 대한 4가지 방법론(KR / KRS / KRB / KRR) 평가 함수
## ============================================================================
# 입력:
#   train.sim, test.sim     : 학습/테스트 데이터프레임 (ys, x1..xp, y)
#   kernel.type             : "poly" 또는 "gaussian"
#   grid.l                  : 능형 모수 lambda 탐색 그리드
#   n.sub                   : Sub-sampling 반복 횟수 (논문 기본 50)
#   n.oob                   : Bagging/RF OOB lambda 탐색용 붓스트랩 횟수 (논문 기본 50)
#   n.boot                  : Bagging/RF 최종 앙상블 붓스트랩 횟수 (논문 기본 100)
#   tune.on.synthetic.only  : FALSE(기본, 기존 논문 코드와 동일한 이중 튜닝:
#                             RMSE1은 cv.rmse1, RMSE2는 cv.rmse2로 lambda 선택)
#                             TRUE(현실적 튜닝: 실제 y를 참조하지 않고 오직
#                             y.train.s만으로 lambda 선택 후 RMSE1/RMSE2 동시 평가)
evaluate.four.methods <- function(train.sim, test.sim,
                                  kernel.type            = c("poly", "gaussian"),
                                  grid.l                 = 10^seq(-3, 2, length.out = 10),
                                  n.sub                  = 50L,
                                  n.oob                  = 50L,
                                  n.boot                 = 100L,
                                  tune.on.synthetic.only = FALSE) {
  kernel.type <- match.arg(kernel.type)

  u         <- make.kernel.matrix(train.sim, test.sim, kernel.type = kernel.type)
  K.train   <- u$K.train
  K.test    <- u$K.test
  K.all     <- u$K
  y.train.s <- as.numeric(u$y.train.s)
  y.test.s  <- as.numeric(u$y.test.s)
  y.train   <- as.numeric(u$y.train)
  y.test    <- as.numeric(u$y.test)

  n  <- nrow(train.sim)
  n1 <- nrow(train.sim) + nrow(test.sim)
  n.lam <- length(grid.l)

  train.X <- as.matrix(train.sim[, c(-1, -ncol(train.sim)), drop = FALSE])
  test.X  <- as.matrix(test.sim[,  c(-1, -ncol(test.sim)),  drop = FALSE])
  p       <- ncol(train.X)
  m.rf    <- max(1L, as.integer(round(sqrt(p)))) # Random Forest 변수 선택 개수

  # --------------------------------------------------------------------------
  # 방법 1: 일반 Kernel Ridge Regression (KR) - 5-fold CV
  # --------------------------------------------------------------------------
  h.cv       <- cv.kernel(y.train.s, y.train, K.train, k = 5L, grid.l = grid.l)
  mean.cv1   <- rowMeans(h.cv$cv.rmse1)
  best.lam1  <- max(grid.l[mean.cv1 == min(mean.cv1)])
  best.lam2  <- if (tune.on.synthetic.only) {
    best.lam1
  } else {
    mean.cv2 <- rowMeans(h.cv$cv.rmse2)
    max(grid.l[mean.cv2 == min(mean.cv2)])
  }

  fit.kr1 <- fit.kernel(y.train.s, y.train, K.train, best.lam1)
  prd.kr1 <- pred.kernel(y.test.s, y.test, K.test, fit.kr1$d.hat)
  KR1     <- prd.kr1$rmse1

  if (best.lam2 == best.lam1) {
    KR2 <- prd.kr1$rmse2
  } else {
    fit.kr2 <- fit.kernel(y.train.s, y.train, K.train, best.lam2)
    prd.kr2 <- pred.kernel(y.test.s, y.test, K.test, fit.kr2$d.hat)
    KR2     <- prd.kr2$rmse2
  }

  # --------------------------------------------------------------------------
  # 방법 2: Sub-sampling Kernel Ridge Regression (KRS, Huh 2015)
  #   [버그 1 수정]
  #     - 기존 코드에서 최종 적합 시 y.train[res.index] 사용 -> y.train.s[res.index]로 교정
  #     - 기존 코드에서 rmse2.c <- h2_2.c$rmse1 오타 -> h2_2.c$rmse2로 교정
  # --------------------------------------------------------------------------
  sub.size     <- round(0.7 * n)
  res.rmse1.c  <- numeric(n.sub)
  res.lam1.c   <- numeric(n.sub)
  res.index1.c <- matrix(0L, nrow = sub.size, ncol = n.sub)

  res.rmse2.c  <- numeric(n.sub)
  res.lam2.c   <- numeric(n.sub)
  res.index2.c <- matrix(0L, nrow = sub.size, ncol = n.sub)

  for (j in seq_len(n.sub)) {
    idx.sub <- sample.int(n, sub.size, replace = FALSE)
    Kc.tr   <- K.train[idx.sub,  idx.sub, drop = FALSE]
    Kc.te   <- K.train[idx.sub, -idx.sub, drop = FALSE]
    ys.tr   <- y.train.s[idx.sub]
    ys.te   <- y.train.s[-idx.sub]
    y.tr    <- y.train[idx.sub]
    y.te    <- y.train[-idx.sub]

    hc <- cv.kernel(ys.tr, y.tr, Kc.tr, k = 5L, grid.l = grid.l)

    # Synthetic 기준 (KRS1)
    m1.c <- rowMeans(hc$cv.rmse1)
    l1.c <- max(grid.l[m1.c == min(m1.c)])
    f1.c <- fit.kernel(ys.tr, y.tr, Kc.tr, l1.c)
    p1.c <- pred.kernel(ys.te, y.te, Kc.te, f1.c$d.hat)

    res.rmse1.c[j]   <- p1.c$rmse1
    res.lam1.c[j]    <- l1.c
    res.index1.c[,j] <- idx.sub

    # Original 기준 (KRS2)
    if (tune.on.synthetic.only) {
      res.rmse2.c[j]   <- p1.c$rmse1
      res.lam2.c[j]    <- l1.c
      res.index2.c[,j] <- idx.sub
    } else {
      m2.c <- rowMeans(hc$cv.rmse2)
      l2.c <- max(grid.l[m2.c == min(m2.c)])
      f2.c <- fit.kernel(ys.tr, y.tr, Kc.tr, l2.c)
      p2.c <- pred.kernel(ys.te, y.te, Kc.te, f2.c$d.hat)

      res.rmse2.c[j]   <- p2.c$rmse2  # [버그 1 수정] 기존 rmse1 -> rmse2
      res.lam2.c[j]    <- l2.c
      res.index2.c[,j] <- idx.sub
    }
  }

  # 최적 Sub-sample 선택 후 최종 적합 (반드시 인조변수 y.train.s 사용!)
  best.sub1 <- which.min(res.rmse1.c)
  idx.fin1  <- res.index1.c[, best.sub1]
  lam.fin1  <- res.lam1.c[best.sub1]
  fit.krs1  <- fit.kernel(y.train.s[idx.fin1], y.train[idx.fin1],
                          K.all[idx.fin1, idx.fin1, drop = FALSE], lam.fin1)
  prd.krs1  <- pred.kernel(y.test.s, y.test,
                           K.all[idx.fin1, (n + 1):n1, drop = FALSE], fit.krs1$d.hat)
  KRS1      <- prd.krs1$rmse1

  if (tune.on.synthetic.only) {
    KRS2 <- prd.krs1$rmse2
  } else {
    best.sub2 <- which.min(res.rmse2.c)
    idx.fin2  <- res.index2.c[, best.sub2]
    lam.fin2  <- res.lam2.c[best.sub2]
    fit.krs2  <- fit.kernel(y.train.s[idx.fin2], y.train[idx.fin2],
                            K.all[idx.fin2, idx.fin2, drop = FALSE], lam.fin2)
    prd.krs2  <- pred.kernel(y.test.s, y.test,
                             K.all[idx.fin2, (n + 1):n1, drop = FALSE], fit.krs2$d.hat)
    KRS2      <- prd.krs2$rmse2
  }

  # --------------------------------------------------------------------------
  # 방법 3: Bagging Kernel Ridge Regression (KRB) - OOB lambda 탐색 + 100 붓스트랩
  # --------------------------------------------------------------------------
  oob.rmse1 <- matrix(NA_real_, nrow = n.oob, ncol = n.lam)
  oob.rmse2 <- matrix(NA_real_, nrow = n.oob, ncol = n.lam)

  for (b in seq_len(n.oob)) {
    b.idx   <- sample.int(n, n, replace = TRUE)
    oob.idx <- setdiff(seq_len(n), unique(b.idx))
    if (length(oob.idx) == 0L) next # 극히 드문 빈 OOB 방어

    Kb.tr <- K.train[b.idx, b.idx,   drop = FALSE]
    Kb.te <- K.train[b.idx, oob.idx, drop = FALSE]
    ys.tr <- y.train.s[b.idx]
    ys.te <- y.train.s[oob.idx]
    y.tr  <- y.train[b.idx]
    y.te  <- y.train[oob.idx]

    for (j in seq_len(n.lam)) {
      fb <- fit.kernel(ys.tr, y.tr, Kb.tr, grid.l[j])
      pb <- pred.kernel(ys.te, y.te, Kb.te, fb$d.hat)
      oob.rmse1[b, j] <- pb$rmse1
      oob.rmse2[b, j] <- pb$rmse2
    }
  }

  m.oob1     <- colMeans(oob.rmse1, na.rm = TRUE)
  best.blam1 <- max(grid.l[m.oob1 == min(m.oob1)])
  best.blam2 <- if (tune.on.synthetic.only) {
    best.blam1
  } else {
    m.oob2 <- colMeans(oob.rmse2, na.rm = TRUE)
    max(grid.l[m.oob2 == min(m.oob2)])
  }

  boots.y1 <- matrix(0, nrow = nrow(test.sim), ncol = n.boot)
  boots.y2 <- matrix(0, nrow = nrow(test.sim), ncol = n.boot)

  for (r in seq_len(n.boot)) {
    b.idx <- sample.int(n, n, replace = TRUE)
    Kb.tr <- K.all[b.idx, b.idx,       drop = FALSE]
    Kb.te <- K.all[b.idx, (n + 1):n1,  drop = FALSE]
    ys.tr <- y.train.s[b.idx]
    y.tr  <- y.train[b.idx]

    fb1 <- fit.kernel(ys.tr, y.tr, Kb.tr, best.blam1)
    pb1 <- pred.kernel(y.test.s, y.test, Kb.te, fb1$d.hat)
    boots.y1[, r] <- pb1$y.hat

    if (best.blam2 == best.blam1) {
      boots.y2[, r] <- pb1$y.hat
    } else {
      fb2 <- fit.kernel(ys.tr, y.tr, Kb.tr, best.blam2)
      pb2 <- pred.kernel(y.test.s, y.test, Kb.te, fb2$d.hat)
      boots.y2[, r] <- pb2$y.hat
    }
  }

  yhat.bag1 <- pmax(0, rowMeans(boots.y1))
  yhat.bag2 <- pmax(0, rowMeans(boots.y2))
  KRB1      <- sqrt(mean((y.test.s - yhat.bag1)^2))
  KRB2      <- sqrt(mean((y.test   - yhat.bag2)^2))

  # --------------------------------------------------------------------------
  # 방법 4: Random Forest Kernel Ridge Regression (KRR) - m = round(sqrt(p))
  #   [버그 3 수정] boot.rmse1/boot.rmse2 행렬 명시 초기화 & drop=FALSE 안전 인덱싱
  # --------------------------------------------------------------------------
  rf.oob1 <- matrix(NA_real_, nrow = n.oob, ncol = n.lam)
  rf.oob2 <- matrix(NA_real_, nrow = n.oob, ncol = n.lam)

  for (b in seq_len(n.oob)) {
    rf.vars <- sample.int(p, m.rf, replace = FALSE)
    b.idx   <- sample.int(n, n, replace = TRUE)
    oob.idx <- setdiff(seq_len(n), unique(b.idx))
    if (length(oob.idx) == 0L) next

    tr.sub <- data.frame(ys = y.train.s[b.idx],
                         train.X[b.idx, rf.vars, drop = FALSE],
                         y  = y.train[b.idx])
    te.sub <- data.frame(ys = y.train.s[oob.idx],
                         train.X[oob.idx, rf.vars, drop = FALSE],
                         y  = y.train[oob.idx])

    u.rf <- make.kernel.matrix(tr.sub, te.sub, kernel.type = kernel.type)

    for (j in seq_len(n.lam)) {
      fb <- fit.kernel(u.rf$y.train.s, u.rf$y.train, u.rf$K.train, grid.l[j])
      pb <- pred.kernel(u.rf$y.test.s, u.rf$y.test, u.rf$K.test, fb$d.hat)
      rf.oob1[b, j] <- pb$rmse1
      rf.oob2[b, j] <- pb$rmse2
    }
  }

  m.rf1      <- colMeans(rf.oob1, na.rm = TRUE)
  best.rlam1 <- max(grid.l[m.rf1 == min(m.rf1)])
  best.rlam2 <- if (tune.on.synthetic.only) {
    best.rlam1
  } else {
    m.rf2 <- colMeans(rf.oob2, na.rm = TRUE)
    max(grid.l[m.rf2 == min(m.rf2)])
  }

  rf.y1 <- matrix(0, nrow = nrow(test.sim), ncol = n.boot)
  rf.y2 <- matrix(0, nrow = nrow(test.sim), ncol = n.boot)

  for (r in seq_len(n.boot)) {
    rf.vars <- sample.int(p, m.rf, replace = FALSE)
    b.idx   <- sample.int(n, n, replace = TRUE)

    tr.sub <- data.frame(ys = y.train.s[b.idx],
                         train.X[b.idx, rf.vars, drop = FALSE],
                         y  = y.train[b.idx])
    te.sub <- data.frame(ys = y.test.s,
                         test.X[, rf.vars, drop = FALSE],
                         y  = y.test)

    u.rf <- make.kernel.matrix(tr.sub, te.sub, kernel.type = kernel.type)

    fb1 <- fit.kernel(u.rf$y.train.s, u.rf$y.train, u.rf$K.train, best.rlam1)
    pb1 <- pred.kernel(u.rf$y.test.s, u.rf$y.test, u.rf$K.test, fb1$d.hat)
    rf.y1[, r] <- pb1$y.hat

    if (best.rlam2 == best.rlam1) {
      rf.y2[, r] <- pb1$y.hat
    } else {
      fb2 <- fit.kernel(u.rf$y.train.s, u.rf$y.train, u.rf$K.train, best.rlam2)
      pb2 <- pred.kernel(u.rf$y.test.s, u.rf$y.test, u.rf$K.test, fb2$d.hat)
      rf.y2[, r] <- pb2$y.hat
    }
  }

  yhat.rf1 <- pmax(0, rowMeans(rf.y1))
  yhat.rf2 <- pmax(0, rowMeans(rf.y2))
  KRR1     <- sqrt(mean((y.test.s - yhat.rf1)^2))
  KRR2     <- sqrt(mean((y.test   - yhat.rf2)^2))

  return(c(KR1 = KR1, KRS1 = KRS1, KRB1 = KRB1, KRR1 = KRR1,
           KR2 = KR2, KRS2 = KRS2, KRB2 = KRB2, KRR2 = KRR2))
}


## ============================================================================
## 6. 병렬 처리 모의실험 실행 함수 (Polynomial + Gaussian 16개 방법론 일괄 실행)
## ============================================================================
# [버그 2 수정] Train 시드 = rep_id, Test 시드 = rep_id + 100000L 로 완전 분리
# [효율 개선]  1회 반복에서 생성한 동일 데이터로 Polynomial/Gaussian 16개 방법론 동시 평가
run.simulation.parallel <- function(n.train                = 100L,
                                    n.test                 = 1000L,
                                    p                      = 3L,
                                    a                      = NULL,
                                    target.cens            = 0.30,
                                    dgp.mode               = c("dissertation", "quadratic"),
                                    response.type          = c("KSV_BJ", "KSV", "BJ"),
                                    n.rep                  = 100L,
                                    n.cores                = max(1L, parallel::detectCores() - 1L),
                                    n.sub                  = 50L,
                                    n.oob                  = 50L,
                                    n.boot                 = 100L,
                                    min.sc                 = 0.05,
                                    clip.zero              = FALSE,
                                    tune.on.synthetic.only = FALSE) {
  dgp.mode      <- match.arg(dgp.mode)
  response.type <- match.arg(response.type)

  # 중도절단 모수 a가 미지정이면 목표 중도절단율에 맞춰 자동 보정
  if (is.null(a)) {
    a <- calibrate.censoring.a(p = p, target.rate = target.cens, dgp.mode = dgp.mode)
  }

  cat(sprintf("\n[Simulation Start] response=%s | dgp=%s | p=%d | n=%d | cens=%.0f%% (a=%.3f) | reps=%d | cores=%d\n",
              response.type, dgp.mode, p, n.train, target.cens * 100, a, n.rep, n.cores))
  t0 <- proc.time()

  # 단일 반복(rep_id) 실행 함수
  run.one.rep <- function(rep_id) {
    # Train / Test 독립 난수 시드 생성 ([버그 2 수정])
    train.sim <- dat.gen(n = n.train, a = a, p = p, dgp.mode = dgp.mode,
                         response.type = response.type, seed = rep_id,
                         min.sc = min.sc, clip.zero = clip.zero)
    test.sim  <- dat.gen(n = n.test,  a = a, p = p, dgp.mode = dgp.mode,
                         response.type = response.type, seed = rep_id + 100000L,
                         min.sc = min.sc, clip.zero = clip.zero)

    # 내부 CV/Bootstrap 재현성을 위한 시드 고정
    set.seed(rep_id + 200000L)
    res.poly  <- evaluate.four.methods(train.sim, test.sim, kernel.type = "poly",
                                       n.sub = n.sub, n.oob = n.oob, n.boot = n.boot,
                                       tune.on.synthetic.only = tune.on.synthetic.only)

    set.seed(rep_id + 300000L)
    res.gauss <- evaluate.four.methods(train.sim, test.sim, kernel.type = "gaussian",
                                       n.sub = n.sub, n.oob = n.oob, n.boot = n.boot,
                                       tune.on.synthetic.only = tune.on.synthetic.only)

    # 논문 6.1절 Figure 6.1~6.16과 동일한 16개 방법론 명칭 및 순서 구성
    methods.16 <- c(
      "a.PKR1", "b.PKRS1", "c.PKRB1", "d.PKRR1",
      "e.GKR1", "f.GKRS1", "g.GKRB1", "h.GKRR1",
      "i.PKR2", "j.PKRS2", "k.PKRB2", "l.PKRR2",
      "m.GKR2", "n.GKRS2", "o.GKRB2", "p.GKRR2"
    )
    vals.16 <- c(
      res.poly["KR1"],  res.poly["KRS1"],  res.poly["KRB1"],  res.poly["KRR1"],
      res.gauss["KR1"], res.gauss["KRS1"], res.gauss["KRB1"], res.gauss["KRR1"],
      res.poly["KR2"],  res.poly["KRS2"],  res.poly["KRB2"],  res.poly["KRR2"],
      res.gauss["KR2"], res.gauss["KRS2"], res.gauss["KRB2"], res.gauss["KRR2"]
    )

    data.frame(
      rep           = rep_id,
      RMSE          = as.numeric(vals.16),
      method        = methods.16,
      number        = as.character(n.train),
      p             = p,
      cens_rate     = target.cens,
      response_type = response.type,
      stringsAsFactors = FALSE
    )
  }

  # 병렬 / 순차 실행 분기
  if (n.cores > 1L) {
    cl <- parallel::makeCluster(n.cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    doParallel::registerDoParallel(cl)

    # 워커 노드에 필요한 사용자 정의 함수 일괄 내보내기 (Windows PSOCK 필수)
    export.fns <- c(
      "km.surv", "fit.pilot.krr.gcv", "build.bj.resid.condexp",
      "make.ksv.bj.synthetic", "calibrate.censoring.a", "dat.gen",
      "make.kernel.matrix", "my.kernel.regression",
      "fit.kernel", "pred.kernel", "cv.kernel", "evaluate.four.methods"
    )

    raw.df <- foreach::foreach(
      rep_id    = seq_len(n.rep),
      .combine  = rbind,
      .packages = c("survival"),
      .export   = export.fns
    ) %dopar% {
      run.one.rep(rep_id)
    }
  } else {
    res.list <- lapply(seq_len(n.rep), run.one.rep)
    raw.df   <- do.call(rbind, res.list)
  }

  # 요약 통계표 생성 (논문 6.1절 하단 표 형식: mean, sd, median, IQR)
  method.levels <- unique(raw.df$method)
  raw.df$method <- factor(raw.df$method, levels = method.levels)

  summary.df <- do.call(rbind, lapply(method.levels, function(m) {
    v <- raw.df$RMSE[raw.df$method == m]
    data.frame(
      response_type = response.type,
      p             = p,
      cens_rate     = target.cens,
      n             = n.train,
      method        = m,
      mean          = round(mean(v, na.rm = TRUE), 3),
      sd            = round(sd(v,   na.rm = TRUE), 3),
      median        = round(median(v, na.rm = TRUE), 3),
      IQR           = round(IQR(v,  na.rm = TRUE), 3),
      stringsAsFactors = FALSE
    )
  }))

  elapsed <- (proc.time() - t0)["elapsed"]
  cat(sprintf("[Simulation Done] 소요 시간: %.1f 초\n", elapsed))

  return(list(raw = raw.df, summary = summary.df, a = a))
}


## ============================================================================
## 7. 시각화(Boxplot) 및 실증자료 분석(6.2절) 병렬 실행 함수
## ============================================================================

## 7-1. 논문 Figure 6.1~6.16 스타일 Boxplot 생성 (n=50, 100, 200 통합 비교)
plot.sim.boxplot <- function(raw.combined, title.text = "") {
  df <- raw.combined
  df$number <- factor(
    df$number,
    levels = c("50", "100", "200"),
    labels = c("1(50)", "2(100)", "3(200)")
  )
  ggplot(df, aes(x = number, y = RMSE, fill = number)) +
    geom_boxplot(outlier.size = 0.8) +
    facet_wrap(~ method, ncol = 16) +
    labs(title = title.text, x = "Sample Size (n)", y = "RMSE", fill = "number") +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text  = element_text(size = 8, face = "bold")
    )
}

## 7-2. 기존 KSV vs 보강 KSV+BJ 직접 비교 Boxplot (특정 n, p, cens 조건)
plot.ksv.vs.dr <- function(raw.ksv, raw.dr, eval.type = c("RMSE2", "RMSE1"), title.text = "") {
  eval.type <- match.arg(eval.type)
  df <- rbind(raw.ksv, raw.dr)

  # RMSE2 (실제 Y 기준: i~p) 또는 RMSE1 (인조변수 기준: a~h) 필터링
  if (eval.type == "RMSE2") {
    df <- df[grepl("2$", as.character(df$method)), ]
  } else {
    df <- df[grepl("1$", as.character(df$method)), ]
  }

  df$response_type <- factor(df$response_type, levels = c("KSV", "KSV_BJ"))

  ggplot(df, aes(x = response_type, y = RMSE, fill = response_type)) +
    geom_boxplot(outlier.size = 0.8) +
    facet_wrap(~ method, nrow = 1) +
    labs(title = title.text, x = "Synthetic Response Type",
         y = paste0("Test ", eval.type), fill = "Response") +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

## 7-3. 실증자료 분석(논문 6.2절: UIS, PBC, Cancer, Retinopathy, Bfeed) 병렬 실행 함수
##   - 논문 6.2절과 동일하게 train:test = 7:3 무작위 분할 100회 반복, Gaussian 커널 4개 방법론 비교
run.real.data.parallel <- function(time, delta, X,
                                   response.type = c("KSV_BJ", "KSV"),
                                   train.ratio   = 0.7,
                                   n.rep         = 100L,
                                   n.cores       = max(1L, parallel::detectCores() - 1L),
                                   n.sub         = 50L,
                                   n.oob         = 50L,
                                   n.boot        = 100L,
                                   min.sc        = 0.05) {
  response.type <- match.arg(response.type)
  time  <- as.numeric(time)
  delta <- as.numeric(delta)
  X     <- as.matrix(X)
  n     <- length(time)

  run.one.split <- function(rep_id) {
    set.seed(rep_id)
    tr.idx <- sample.int(n, size = round(train.ratio * n), replace = FALSE)
    te.idx <- setdiff(seq_len(n), tr.idx)

    # 학습/테스트 각각 독립적으로 인조변수 생성 (데이터 누수 방지)
    syn.tr <- make.ksv.bj.synthetic(time[tr.idx], delta[tr.idx], X[tr.idx, , drop = FALSE],
                                    max.iter = 5L, min.sc = min.sc, clip.zero = TRUE)
    syn.te <- make.ksv.bj.synthetic(time[te.idx], delta[te.idx], X[te.idx, , drop = FALSE],
                                    max.iter = 5L, min.sc = min.sc, clip.zero = TRUE)

    ys.tr <- if (response.type == "KSV_BJ") syn.tr$y.dr else syn.tr$y.ksv
    ys.te <- if (response.type == "KSV_BJ") syn.te$y.dr else syn.te$y.ksv

    # 실증자료는 실제 Y를 모르므로 마지막 열에 더미(time)를 두고 RMSE1(synthetic 기준)만 사용
    dat.tr <- data.frame(ys = ys.tr, X[tr.idx, , drop = FALSE], y = time[tr.idx])
    dat.te <- data.frame(ys = ys.te, X[te.idx, , drop = FALSE], y = time[te.idx])

    set.seed(rep_id + 500000L)
    res.g <- evaluate.four.methods(dat.tr, dat.te, kernel.type = "gaussian",
                                   n.sub = n.sub, n.oob = n.oob, n.boot = n.boot,
                                   tune.on.synthetic.only = TRUE)

    data.frame(
      rep           = rep_id,
      RMSE          = as.numeric(res.g[c("KR1", "KRS1", "KRB1", "KRR1")]),
      method        = c("a.GKR1", "b.GKRS1", "c.GKRB1", "d.GKRR1"),
      response_type = response.type,
      stringsAsFactors = FALSE
    )
  }

  if (n.cores > 1L) {
    cl <- parallel::makeCluster(n.cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    doParallel::registerDoParallel(cl)

    export.fns <- c(
      "km.surv", "fit.pilot.krr.gcv", "build.bj.resid.condexp",
      "make.ksv.bj.synthetic", "make.kernel.matrix", "my.kernel.regression",
      "fit.kernel", "pred.kernel", "cv.kernel", "evaluate.four.methods"
    )

    raw.df <- foreach::foreach(
      rep_id    = seq_len(n.rep),
      .combine  = rbind,
      .packages = c("survival"),
      .export   = export.fns
    ) %dopar% {
      run.one.split(rep_id)
    }
  } else {
    raw.df <- do.call(rbind, lapply(seq_len(n.rep), run.one.split))
  }

  methods.4  <- c("a.GKR1", "b.GKRS1", "c.GKRB1", "d.GKRR1")
  summary.df <- do.call(rbind, lapply(methods.4, function(m) {
    v <- raw.df$RMSE[raw.df$method == m]
    data.frame(response_type = response.type, method = m,
               mean = round(mean(v), 3), sd = round(sd(v), 3),
               stringsAsFactors = FALSE)
  }))

  return(list(raw = raw.df, summary = summary.df))
}


## ============================================================================
## 8. 실행 예시 (1단계: 빠른 정상 작동 검증 -> 2단계: 전체 모의실험 배치 실행)
## ============================================================================

if (FALSE) {
  ## --------------------------------------------------------------------------
  ## [Step 1] 인조변수 분산 축소 효과 즉시 확인 (약 1초 소요)
  ## --------------------------------------------------------------------------
  a.50 <- calibrate.censoring.a(p = 3, target.rate = 0.50, dgp.mode = "dissertation")
  d.ksv <- dat.gen(n = 200, a = a.50, p = 3, dgp.mode = "dissertation",
                   response.type = "KSV", seed = 42)
  d.dr  <- dat.gen(n = 200, a = a.50, p = 3, dgp.mode = "dissertation",
                   response.type = "KSV_BJ", seed = 42)

  cat("True Y      | mean =", round(mean(d.ksv$y),  3), "sd =", round(sd(d.ksv$y),  3), "\n")
  cat("KSV         | mean =", round(mean(d.ksv$ys), 3), "sd =", round(sd(d.ksv$ys), 3),
      "RMSE vs Y =", round(sqrt(mean((d.ksv$ys - d.ksv$y)^2)), 3), "\n")
  cat("KSV+BJ (DR) | mean =", round(mean(d.dr$ys),  3), "sd =", round(sd(d.dr$ys),  3),
      "RMSE vs Y =", round(sqrt(mean((d.dr$ys  - d.dr$y)^2)),  3), "\n")

  ## --------------------------------------------------------------------------
  ## [Step 2] 소규모 파일럿 테스트 (n.rep = 5, 병렬 실행 검증용)
  ## --------------------------------------------------------------------------
  test.ksv <- run.simulation.parallel(
    n.train = 50, n.test = 1000, p = 3, target.cens = 0.30,
    dgp.mode = "dissertation", response.type = "KSV",
    n.rep = 5, n.cores = 4, n.sub = 10, n.oob = 10, n.boot = 20
  )
  test.dr <- run.simulation.parallel(
    n.train = 50, n.test = 1000, p = 3, target.cens = 0.30,
    dgp.mode = "dissertation", response.type = "KSV_BJ",
    n.rep = 5, n.cores = 4, n.sub = 10, n.oob = 10, n.boot = 20
  )
  print(test.ksv$summary)
  print(test.dr$summary)
  print(plot.ksv.vs.dr(test.ksv$raw, test.dr$raw, eval.type = "RMSE2",
                       title.text = "p=3, n=50, Censoring 30%: KSV vs KSV+BJ"))

  ## --------------------------------------------------------------------------
  ## [Step 3] 본 모의실험 전체 배치 실행 (논문 6.1절 기준: p=3,5,7,9 / cens=0,10,30,50%)
  ##          * 결과 CSV 및 Boxplot PNG 자동 저장
  ## --------------------------------------------------------------------------
  out.dir <- "C:/GSS_MBA_for_Big_Data/JBNU_Statistics_Ph.D/Ph.D dissertation/Survival analysis with Machine learning/Censored regression with kernel trick/연구진행/Buckley-James estimate/결과 정리/모의실험"
  dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)

  p.list     <- c(3L, 5L, 7L, 9L)
  cens.list  <- c(0.00, 0.10, 0.30, 0.50)
  n.list     <- c(50L, 100L, 200L)
  resp.list  <- c("KSV_BJ")
  dgp.mode   <- "dissertation"  # 기존 R 스크립트 모형식 사용 시 "quadratic"으로 변경
  use.cores  <- max(1L, parallel::detectCores() - 1L)

  all.summary <- list()

  for (resp in resp.list) {
    for (p.val in p.list) {
      for (c.rate in cens.list) {
        # 해당 (p, cens_rate)에 대한 중도절단 모수 a를 1회만 보정하여 n=50,100,200에 동일 적용
        a.val <- calibrate.censoring.a(p = p.val, target.rate = c.rate, dgp.mode = dgp.mode)

        raw.n.list <- list()
        sum.n.list <- list()

        for (n.val in n.list) {
          res <- run.simulation.parallel(
            n.train       = n.val,
            n.test        = 1000L,
            p             = p.val,
            a             = a.val,
            target.cens   = c.rate,
            dgp.mode      = dgp.mode,
            response.type = resp,
            n.rep         = 100L,
            n.cores       = use.cores,
            tune.on.synthetic.only = TRUE   # <-- 추가 (훈련/튜닝 시 Y^DR만 사용)
          )
          raw.n.list[[as.character(n.val)]] <- res$raw
          sum.n.list[[as.character(n.val)]] <- res$summary
        }

        raw.comb <- do.call(rbind, raw.n.list)
        sum.comb <- do.call(rbind, sum.n.list)

        tag <- sprintf("%s_p%d_cen%02d", resp, p.val, round(c.rate * 100))
        write.csv(raw.comb, file.path(out.dir, paste0("raw_", tag, ".csv")),     row.names = FALSE)
        write.csv(sum.comb, file.path(out.dir, paste0("summary_", tag, ".csv")), row.names = FALSE)

        p.box <- plot.sim.boxplot(
          raw.comb,
          title.text = sprintf("%s | p = %d, Censoring = %.0f%%", resp, p.val, c.rate * 100)
        )
        ggsave(filename = file.path(out.dir, paste0("boxplot_", tag, ".png")),
               plot = p.box, width = 14, height = 5, dpi = 300)

        all.summary[[tag]] <- sum.comb
      }
    }
  }

  # 전체 시나리오 통합 요약표 저장
  master.summary <- do.call(rbind, all.summary)
  write.csv(master.summary, file.path(out.dir, "ALL_SIMULATION_SUMMARY.csv"), row.names = FALSE)
}





### KSV+BJ 기반 모의실험 시
# (수정 1) KSV+BJ 단독 지정
resp.list  <- c("KSV_BJ")

# (수정 2) run.simulation.parallel() 호출부에 한 줄 추가
res <- run.simulation.parallel(
  n.train                = n.val,
  n.test                 = 1000L,
  p                      = p.val,
  a                      = a.val,
  target.cens            = c.rate,
  dgp.mode               = dgp.mode,
  response.type          = resp,
  n.rep                  = 100L,
  n.cores                = use.cores,
  tune.on.synthetic.only = TRUE   # <-- 추가 (훈련/튜닝 시 Y^DR만 사용)
)


## ============================================================================
## Overleaf image1/ 업로드용 PNG 32장 자동 생성 스크립트
##  - Boxplot 16장 : p3cen0.png ~ p9cen50.png
##  - 요약표  16장 : tabp3cen0.png ~ tabp9cen50.png
## ============================================================================
library(ggplot2) 

# 1. 모의실험 CSV 저장 경로 및 Overleaf 업로드용 image1 출력 폴더
sim.dir <- "C:/GSS_MBA_for_Big_Data/JBNU_Statistics_Ph.D/Ph.D dissertation/Survival analysis with Machine learning/Censored regression with kernel trick/연구진행/Buckley-James estimate/결과 정리/모의실험"
img.dir <- file.path(sim.dir, "image1")
dir.create(img.dir, showWarnings = FALSE, recursive = TRUE)

p.list    <- c(3L, 5L, 7L, 9L)
cens.list <- c(0L, 10L, 30L, 50L)

method.levels <- c(
  "a.PKR1", "b.PKRS1", "c.PKRB1", "d.PKRR1",
  "e.GKR1", "f.GKRS1", "g.GKRB1", "h.GKRR1",
  "i.PKR2", "j.PKRS2", "k.PKRB2", "l.PKRR2",
  "m.GKR2", "n.GKRS2", "o.GKRB2", "p.GKRR2"
)
header.labels <- c(
  "PKR\n1", "PKRS\n1", "PKRB\n1", "PKRR\n1",
  "GKR\n1", "GKRS\n1", "GKRB\n1", "GKRR\n1",
  "PKR\n2", "PKRS\n2", "PKRB\n2", "PKRR\n2",
  "GKR\n2", "GKRS\n2", "GKRB\n2", "GKRR\n2"
)

# 2. (A) Boxplot PNG 생성 함수 -> p{p}cen{c}.png
save.boxplot.png <- function(raw.csv, out.png) {
  raw.df <- read.csv(raw.csv, stringsAsFactors = FALSE)
  raw.df$method <- factor(raw.df$method, levels = method.levels)
  raw.df$number <- factor(
    as.character(raw.df$number),
    levels = c("50", "100", "200"),
    labels = c("1(50)", "2(100)", "3(200)")
  )
  
  p.box <- ggplot(raw.df, aes(x = number, y = RMSE, fill = number)) +
    geom_boxplot(outlier.size = 0.7, linewidth = 0.35) +
    facet_wrap(~ method, ncol = 16) +
    labs(x = "number", y = "RMSE", fill = "number") +
    theme_gray(base_size = 10) +
    theme(
      axis.text.x     = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7.5),
      axis.title.x    = element_text(size = 9.5, margin = margin(t = 2)),
      axis.title.y    = element_text(size = 10),
      strip.text      = element_text(size = 7.8, face = "bold"),
      legend.position = "right",
      legend.title    = element_text(size = 9),
      legend.text     = element_text(size = 8.5),
      panel.spacing   = unit(0.18, "lines"),
      plot.margin     = margin(t = 5, r = 6, b = 4, l = 6)
    )
  
  ggsave(filename = out.png, plot = p.box,
         width = 14, height = 4.6, units = "in", dpi = 300, bg = "white")
}

# 3. (B) 요약표 PNG 생성 함수 -> tabp{p}cen{c}.png
save.table.png <- function(sum.csv, out.png) {
  sum.df <- read.csv(sum.csv, stringsAsFactors = FALSE)
  
  col.x <- c(0.60, 1.70, 2.25 + seq_len(16) - 0.5)
  col.w <- c(1.15, 1.00, rep(1.00, 16))
  x.min <- col.x[1] - col.w[1] / 2
  x.max <- col.x[18] + col.w[18] / 2
  
  hdr.df <- data.frame(
    x     = col.x[3:18],
    y     = 7.2,
    label = header.labels,
    stringsAsFactors = FALSE
  )
  
  n.vals     <- c(50L, 100L, 200L)
  row.y.mean <- c(6, 4, 2)
  row.y.sd   <- c(5, 3, 1)
  blocks     <- list(1:4, 5:8, 9:12, 13:16) # 커널(2) x 평가기준(2) 4개 블록별 최소 mean 볼드
  
  cell.list <- list()
  for (k in seq_along(n.vals)) {
    nv  <- n.vals[k]
    sub <- sum.df[sum.df$n == nv, ]
    sub <- sub[match(method.levels, sub$method), ]
    
    is.best <- rep(FALSE, 16)
    for (blk in blocks) {
      m.blk <- sub$mean[blk]
      is.best[blk] <- (m.blk == min(m.blk, na.rm = TRUE))
    }
    
    cell.list[[length(cell.list) + 1]] <- data.frame(
      x = col.x[2], y = row.y.mean[k], label = "mean", face = "plain", stringsAsFactors = FALSE
    )
    cell.list[[length(cell.list) + 1]] <- data.frame(
      x = col.x[2], y = row.y.sd[k],   label = "sd",   face = "plain", stringsAsFactors = FALSE
    )
    cell.list[[length(cell.list) + 1]] <- data.frame(
      x = col.x[3:18], y = row.y.mean[k],
      label = sprintf("%.3f", sub$mean),
      face  = ifelse(is.best, "bold", "plain"),
      stringsAsFactors = FALSE
    )
    cell.list[[length(cell.list) + 1]] <- data.frame(
      x = col.x[3:18], y = row.y.sd[k],
      label = sprintf("%.3f", sub$sd),
      face  = "plain",
      stringsAsFactors = FALSE
    )
  }
  
  cells.df <- do.call(rbind, cell.list)
  nlab.df  <- data.frame(
    x     = col.x[1],
    y     = c(5.5, 3.5, 1.5),
    label = c("n=50", "n=100", "n=200"),
    stringsAsFactors = FALSE
  )
  
  # 테두리선 좌표용 데이터프레임
  h.major <- data.frame(x = x.min, xend = x.max,
                        y = c(0.5, 2.5, 4.5, 6.5, 7.9))
  h.minor <- data.frame(x = col.x[1] + col.w[1] / 2, xend = x.max,
                        y = c(1.5, 3.5, 5.5))
  v.all   <- data.frame(x = c(x.min, col.x[1] + col.w[1] / 2, col.x[2] + col.w[2] / 2,
                              col.x[3:18] + col.w[3:18] / 2),
                        y = 0.5, yend = 7.9)
  v.blk   <- data.frame(x = c(x.min, col.x[2] + col.w[2] / 2,
                              col.x[6] + 0.5, col.x[10] + 0.5, col.x[14] + 0.5, x.max),
                        y = 0.5, yend = 7.9)
  
  p.tab <- ggplot() +
    annotate("rect", xmin = x.min, xmax = x.max, ymin = 6.5, ymax = 7.9,
             fill = "grey92", color = NA) +
    annotate("rect", xmin = x.min, xmax = x.max, ymin = 2.5, ymax = 4.5,
             fill = "grey97", color = NA) +
    geom_segment(data = h.major, aes(x = x, xend = xend, y = y, yend = y),
                 color = "grey30", linewidth = 0.45) +
    geom_segment(data = h.minor, aes(x = x, xend = xend, y = y, yend = y),
                 color = "grey75", linewidth = 0.25) +
    geom_segment(data = v.all,   aes(x = x, xend = x, y = y, yend = yend),
                 color = "grey70", linewidth = 0.25) +
    geom_segment(data = v.blk,   aes(x = x, xend = x, y = y, yend = yend),
                 color = "grey30", linewidth = 0.45) +
    geom_text(data = hdr.df,   aes(x = x, y = y, label = label),
              size = 3.0, fontface = "bold", lineheight = 0.92) +
    geom_text(data = nlab.df,  aes(x = x, y = y, label = label),
              size = 3.1, fontface = "bold") +
    geom_text(data = cells.df, aes(x = x, y = y, label = label, fontface = face),
              size = 3.0) +
    coord_cartesian(xlim = c(x.min, x.max), ylim = c(0.4, 8.0), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(t = 2, r = 6, b = 4, l = 6))
  
  ggsave(filename = out.png, plot = p.tab,
         width = 14, height = 2.5, units = "in", dpi = 300, bg = "white")
}

# 4. 전체 16개 시나리오 일괄 생성 (총 32개 PNG)
for (p.val in p.list) {
  for (c.pct in cens.list) {
    # 입력 CSV는 cen00/cen10/cen30/cen50 형식
    csv.tag <- sprintf("KSV_BJ_p%d_cen%02d", p.val, c.pct)
    raw.csv <- file.path(sim.dir, paste0("raw_", csv.tag, ".csv"))
    sum.csv <- file.path(sim.dir, paste0("summary_", csv.tag, ".csv"))
    
    if (!file.exists(raw.csv) || !file.exists(sum.csv)) {
      cat(sprintf("[대기] 아직 CSV 없음: %s\n", csv.tag))
      next
    }
    
    # 출력 PNG는 Overleaf 규칙대로 p3cen0.png / tabp3cen0.png 형식
    box.png <- file.path(img.dir, sprintf("p%dcen%d.png",    p.val, c.pct))
    tab.png <- file.path(img.dir, sprintf("tabp%dcen%d.png", p.val, c.pct))
    
    save.boxplot.png(raw.csv, box.png)
    save.table.png(sum.csv, tab.png)
    cat(sprintf("[완료] %s, %s\n", basename(box.png), basename(tab.png)))
  }
}







### 실증분석
## ============================================================================
## 논문 6.2절 실증자료 5종 일괄 분석 스크립트 (CSV 로드 -> KSV+BJ 병렬 실행)
## ============================================================================

# 1. 핵심 함수 스크립트 로드 (0~7절 함수 메모리 적재)
source("simu_KSV_BJ_parallel_complete_3.R", encoding = "UTF-8")

# 2. 경로 및 병렬 코어 설정 (Windows PSOCK 자동 적용)
data.dir <- "C:/GSS_MBA_for_Big_Data/JBNU_Statistics_Ph.D/Ph.D dissertation/Survival analysis with Machine learning/Censored regression with kernel trick/연구진행/Buckley-James estimate/결과 정리/실증분석/사용 데이터"                       # CSV 파일이 들어 있는 폴더 경로
out.dir  <- "C:/GSS_MBA_for_Big_Data/JBNU_Statistics_Ph.D/Ph.D dissertation/Survival analysis with Machine learning/Censored regression with kernel trick/연구진행/Buckley-James estimate/결과 정리/실증분석" # 결과 저장 폴더
dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)

use.cores <- max(1L, parallel::detectCores() - 2L)

# [선택 옵션] 설명변수 표준화 여부
# - FALSE: 기존 논문 6.2절과 동일하게 CSV 원스케일 그대로 Gaussian 커널 계산
# - TRUE : 변수 간 단위 차이(예: PBC의 alk.phos vs edema)를 제거한 비교용
standardize.X <- FALSE

# 3. 5개 실증자료 명세 (파일명, 반응변수, 설명변수 정확히 지정)
real.specs <- list(
  UIS = list(
    file  = "uis2.csv",
    time  = "time",
    delta = "censor",
    xcols = c("age", "beck", "hercoc", "ivhx", "ndrugtx", "race", "treat", "lot")
  ),
  PBC = list(
    file  = "pbc.csv",
    time  = "time",
    delta = "status",
    xcols = c("trt", "age", "sex", "ascites", "hepato", "spiders", "edema",
              "bili", "chol", "albumin", "copper", "alk.phos", "ast", "trig",
              "platelet", "protime", "stage")
  ),
  Cancer = list(
    file  = "cancer.csv",
    time  = "time",
    delta = "status",
    xcols = c("age", "sex", "ph.ecog", "ph.karno", "pat.karno", "meal.cal", "wt.loss")
  ),
  Retinopathy = list(
    file  = "retinopathy.csv",
    time  = "futime",
    delta = "status",
    xcols = c("laser", "eye", "age", "type", "trt", "risk")
  ),
  Bfeed = list(
    file  = "bfeed.csv",
    time  = "duration",
    delta = "delta",
    xcols = c("race", "poverty", "smoke", "alcohol", "agemth", "ybirth", "yschool", "pc3mth")
  )
)

# 4. 5개 데이터 순차(내부 100회 분할은 병렬) 실행
table61.rows <- list()

for (ds.name in names(real.specs)) {
  spec <- real.specs[[ds.name]]
  csv.path <- file.path(data.dir, spec$file)
  
  # (1) CSV 로드 및 필수 열 추출
  df <- read.csv(csv.path, stringsAsFactors = FALSE, check.names = TRUE)
  use.cols <- c(spec$time, spec$delta, spec$xcols)
  df <- na.omit(df[, use.cols, drop = FALSE])
  
  # [참고] UIS를 기존 논문처럼 398건으로 맞추고 싶다면 아래 주석 해제 후 조건 지정
  # if (ds.name == "UIS") df <- df[order(df$time)[1:398], ]
  
  time.vec  <- as.numeric(df[[spec$time]])
  delta.vec <- as.numeric(df[[spec$delta]])
  X.mat     <- as.matrix(df[, spec$xcols, drop = FALSE])
  storage.mode(X.mat) <- "numeric"
  
  if (standardize.X) {
    X.mat <- scale(X.mat)
  }
  
  # 안전 검증 (0/1 코딩 및 NA 여부 확인)
  stopifnot(all(delta.vec %in% c(0, 1)), !anyNA(time.vec), !anyNA(X.mat))
  
  n.obs     <- nrow(X.mat)
  p.dim     <- ncol(X.mat)
  cens.rate <- mean(delta.vec == 0)
  
  cat(sprintf("\n==================== [%s] ====================\n", ds.name))
  cat(sprintf("File: %s | n = %d | p = %d | Censoring = %.2f%% | cores = %d\n",
              spec$file, n.obs, p.dim, cens.rate * 100, use.cores))
  
  raw.path  <- file.path(out.dir, paste0("raw_", ds.name, "_KSV_BJ.csv"))
  sum.path  <- file.path(out.dir, paste0("summary_", ds.name, "_KSV_BJ.csv"))
  plot.path <- file.path(out.dir, paste0("boxplot_", ds.name, "_KSV_BJ.png"))
  
  # (2) KSV+BJ 기반 실증분석 실행 (train:test = 7:3, 100회 반복, Gaussian 커널 4개 방법론)
  t0 <- proc.time()
  res <- run.real.data.parallel(
    time          = time.vec,
    delta         = delta.vec,
    X             = X.mat,
    response.type = "KSV_BJ",
    train.ratio   = 0.7,
    n.rep         = 100L,
    n.cores       = use.cores,
    n.sub         = 50L,
    n.oob         = 50L,
    n.boot        = 100L,
    min.sc        = 0.05
  )
  elapsed <- (proc.time() - t0)["elapsed"]
  cat(sprintf("[%s 완료] 소요 시간: %.1f 초\n", ds.name, elapsed))
  print(res$summary)
  
  # (3) 개별 CSV 및 Boxplot PNG 저장
  write.csv(res$raw,     raw.path, row.names = FALSE)
  write.csv(res$summary, sum.path, row.names = FALSE)
  
  p.box <- ggplot(res$raw, aes(x = method, y = RMSE, fill = method)) +
    geom_boxplot() +
    labs(title = paste0("Real data analysis: ", ds.name, " data (KSV+BJ)"),
         x = "method", y = "RMSE") +
    theme_bw(base_size = 11)
  ggsave(filename = plot.path, plot = p.box, width = 8, height = 4.5, dpi = 300)
  
  # (4) 논문 Table 6.1 형식 행(mean / sd) 적재
  s <- res$summary
  m.order <- c("a.GKR1", "b.GKRS1", "c.GKRB1", "d.GKRR1")
  s <- s[match(m.order, s$method), ]
  
  table61.rows[[paste0(ds.name, "_mean")]] <- data.frame(
    data   = ds.name,
    stat   = "mean",
    GKR1   = s$mean[1],
    GKRS1  = s$mean[2],
    GKRB1  = s$mean[3],
    GKRR1  = s$mean[4],
    cens_rate = round(cens.rate, 3),
    p      = p.dim,
    n      = n.obs,
    stringsAsFactors = FALSE
  )
  table61.rows[[paste0(ds.name, "_sd")]] <- data.frame(
    data   = ds.name,
    stat   = "sd",
    GKR1   = s$sd[1],
    GKRS1  = s$sd[2],
    GKRB1  = s$sd[3],
    GKRR1  = s$sd[4],
    cens_rate = NA,
    p      = NA,
    n      = NA,
    stringsAsFactors = FALSE
  )
}

# 5. 논문 Table 6.1 통합 요약표 최종 저장 및 출력
table61.df <- do.call(rbind, table61.rows)
rownames(table61.df) <- NULL
write.csv(table61.df,
          file.path(out.dir, "TABLE_6_1_REAL_DATA_KSV_BJ.csv"),
          row.names = FALSE)

cat("\n==================== [Table 6.1 최종 요약] ====================\n")
print(table61.df)

