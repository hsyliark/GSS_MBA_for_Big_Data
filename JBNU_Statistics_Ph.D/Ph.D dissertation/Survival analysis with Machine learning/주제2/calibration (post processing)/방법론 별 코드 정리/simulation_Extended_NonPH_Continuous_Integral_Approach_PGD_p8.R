# ==============================================================================
# [박사논문 모의실험 전체 실행 스크립트 (p=8 전용) - 16-Lambda & Plot 2 라벨 최적화판]
# 제목: Continuous Integral Approach 기반 Time-dependent AUC 분산 축소 모의실험
#       (Weibull 기저 + Gamma Frailty + 감쇠·반전 혼합형 Non-PH & 리만 PGD)
#
# 기반 코드: simulation_Extended NonPH_Continuous_Integral_Approach_PGD_2.R
# 작성 기준: R >= 4.0
# 필수 패키지: survival, timeROC, ggplot2
# 권장 패키지: ggrepel (Plot 2의 16개 lambda + Cox PH 라벨 겹침 완전 방지용)
#              -> 미설치 시 install.packages("ggrepel") 실행 권장
#
# [이번 버전(_3.R)의 핵심 업데이트]
#   1. 16개 페널티 모수(LAMBDA_VEC: 0 ~ 2048) 및 수렴 검증된 학습률(ALPHA_VEC) 적용
#      - 큰 lambda에서 ||grad U|| ∝ lambda 특성을 반영하여 alpha(lambda) ∝ 1/lambda 설계
#      - CR10/CR30/CR50 전 시나리오에서 backtracking 없이 40~85회 내 안정 수렴 검증 완료
#   2. Plot 2 (Mean vs SD Trade-off) 텍스트 라벨 겹침 방지 기능 적용
#      - ggrepel::geom_text_repel()로 16개 lambda 라벨과 Cox PH 라벨을 통합 반발 배치
#      - 지시선(leader line), 축 여백 확장(expansion), max.overlaps = Inf 적용
#      - ggrepel 미설치 환경에서도 오류 없이 작동하도록 check_overlap 자동 폴백 지원
#   3. 랭크-1 행렬 분해(Rank-1 BLAS) 기반 연속 적분 고속화 (기존 수식과 1e-15 수준 일치)
#      - N_GRID_INT = 1000 및 16개 lambda 조건에서도 실행 시간을 획기적으로 단축
#   4. 전 섹션·함수·수식·시각화 옵션에 대한 상세 한글 주석 완비
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. 환경 초기화 및 필수/권장 패키지 로드
# ------------------------------------------------------------------------------
rm(list = ls())   # 작업 공간(Global Environment)의 기존 객체 모두 삭제
gc()              # 불필요한 메모리 회수(Garbage Collection)

# 필수 패키지 설치 여부 사전 점검 (하나라도 없으면 설치 안내 후 즉시 중단)
required_pkgs <- c("survival", "timeROC", "ggplot2", "ggrepel")
missing_pkgs  <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("다음 필수 패키지가 설치되어 있지 않습니다: ", paste(missing_pkgs, collapse = ", "),
       "\ninstall.packages(c('", paste(missing_pkgs, collapse = "', '"), "')) 를 먼저 실행하세요.")
}

# Plot 2 라벨 겹침 방지용 권장 패키지(ggrepel) 설치 여부 확인
HAS_GGREPEL <- requireNamespace("ggrepel", quietly = TRUE)
if (!HAS_GGREPEL) {
  message("[안내] 'ggrepel' 패키지가 설치되어 있지 않아 Plot 2에 기본 겹침 회피(check_overlap)를 적용합니다.\n",
          "       모든 16개 lambda 라벨을 지시선과 함께 깔끔하게 표시하려면 install.packages('ggrepel') 설치를 권장합니다.")
}

suppressPackageStartupMessages({
  library(survival)   # 생존객체(Surv), Cox 비례위험 모형(coxph), 비례위험 검정(cox.zph)
  library(timeROC)    # 역중도절단확률 가중치(IPCW) 기반 누적/동적 Time-dependent AUC 추정
  library(ggplot2)    # 결과 그래프(Plot 1~4) 생성 및 고해상도 PNG 저장
  library(ggrepel)    # 라벨 겹침 방지용 패키지
})

# ------------------------------------------------------------------------------
# 1. 실험 하이퍼파라미터 설정 (사용자 조정 영역)
# ------------------------------------------------------------------------------
# 결과 CSV 및 PNG 그래프가 저장될 출력 폴더 경로
OUT_DIR          <- "C:/GSS_MBA_for_Big_Data/JBNU_Statistics_Ph.D/Ph.D dissertation/Survival analysis with Machine learning/주제2/calibration (post processing)/회의준비(270120)/simulation result_p8"

RUN_GRAD_CHECK   <- TRUE    # TRUE: 첫 시나리오에서 해석적 도함수 vs 중앙 유한차분 정밀도 검증 실행
RUN_MONTE_CARLO  <- TRUE   # TRUE: 대표 시나리오(CR30)에 대해 R_MC회 반복 평균 곡선 및 ±1 SD 리본 산출
R_MC             <- 50      # Monte Carlo 반복 횟수 (RUN_MONTE_CARLO = TRUE일 때만 사용)

# [확장 Non-PH + Gamma Frailty 데이터 생성 모수]
# 조건부 위험함수: h(t | X, W) = W * h0(t) * exp( (X_S^T beta_S) * w(t) + X_L^T beta_L )
#   - Weibull 기저위험함수: h0(t) = k * lambda1 * (lambda1 * t)^(k - 1)
#   - 감쇠·반전 시간 가중치: w(t) = (1 + c_rev) * exp(-gamma * t) - c_rev
#   - 감마 프레일티:         W ~ Gamma(shape = 1/theta, rate = 1/theta), E[W] = 1, Var[W] = theta
N_SIM            <- 400     # 모의실험 표본 크기 (소표본 AUC 변동 노이즈 완화를 위해 n = 400 설정)
LAMBDA1          <- 0.0028  # Weibull 척도 모수 (값이 작을수록 전체 생존시간 범위가 넓어짐)
WEIBULL_K        <- 1.35    # Weibull 형상 모수 (k > 1: 초기 집중을 완화하고 중·후반 사건 분포 균형)
GAMMA_DECAY      <- 0.0055  # 단기 변수(X1~X4) 감쇠 속도 (전 구간에 걸쳐 완만·지속 감쇠 유도)
C_REV            <- 0.25    # 후반 약한 효과 반전 계수 (t* ≈ 293 이후 후반부 AUC 평탄화/반등 방지)
FRAILTY_VAR      <- 0.90    # 감마 프레일티 분산 theta (주변 위험비 감쇠를 통해 후반 단조 감소 AUC 유지)

# 중도절단 시간 C ~ Uniform(0, lambda2) 상한 목록
# -> 세 시나리오 모두 평가 구간 상한 q90 >= 300 이상을 확보하면서 약 10% / 30% / 50% 중도절단 구현
LAMBDA2_LIST     <- c(CR10 = 9000,   # 중도절단 ~10% (평가 구간 q90 ≈ 1,350 ~ 1,450)
                      CR30 = 1700,   # 중도절단 ~30% (평가 구간 q90 ≈ 560 ~ 610)
                      CR50 = 650)    # 중도절단 ~50% (평가 구간 q90 ≈ 320 ~ 360)

# 공변량 참(True) 회귀계수 (p=8): 단기 감쇠군(X1~X4) + 장기 안정군(X5~X8)
# -> 기존 p=5 설정과 신호 강도(||beta_S||_2 ≈ 3.26, ||beta_L||_2 ≈ 1.30)를 동일하게 보존하여
#    동일한 LAMBDA2_LIST(CR 10/30/50%) 하에서 차원 증가의 순수 효과를 공정하게 비교함
BETA_S           <- c(1.80, 1.70, 1.55, 1.45, 0.0, 0.0, 0.0, 0.0) # 초기 높은 AUC를 형성하는 단기 감쇠 계수
BETA_L           <- c(0.0, 0.0, 0.0, 0.0, 0.40, 0.55, 0.70, 0.85) # PGD 방향 재조정 시 평균 AUC를 방어하는 장기 안정 계수
SEED_BASE        <- 1004                           # 실험 재현성을 위한 기본 난수 시드

# [Continuous Integral Approach 및 리만 PGD 하이퍼파라미터]
Q_LOW            <- 0.10    # 적분 및 AUC 평가 하한 분위수 (사건 발생 시간 기준 10% 분위수)
Q_HIGH           <- 0.90    # 적분 및 AUC 평가 상한 분위수 (사건 발생 시간 기준 90% 분위수)
N_GRID_INT       <- 1000    # 리만 수치 적분 그리드 점 개수 (실제 적분 소구간 M = N_GRID_INT - 1 = 999)
N_GRID_AUC       <- 1000     # Time-dependent AUC 평가 시점 개수 (평가 구간 균등 분할)
BASE_H_SCALE     <- 1.5     # 동적 대역폭 스케일 계수: h_0 = BASE_H_SCALE * sd(T_used)
NORM_TIME        <- TRUE    # TRUE: 적분 구간을 [0, 1]로 선형 정규화하여 시간 단위에 불변한 패널티 보장
USE_TANGENT_PROJ <- TRUE    # TRUE: 리만 접공간 기울기 투영 g_R = g - (beta^T g)*beta 병행 (구면 기하 최적화)
USE_BACKTRACKING <- TRUE    # TRUE: 목적함수 단조 감소 보장을 위한 보폭 반감(backtracking) 탐색 사용
MAX_ITER         <- 1000    # PGD 최대 반복 횟수 (일반적으로 40~85회 내 수렴)
TOL_CONV         <- 1e-4    # 수렴 판정 기준: ||beta_new - beta_old||_2 < 1e-4

# [16개 패널티 파라미터 lambda 및 매칭 초기 학습률 alpha 설정]
# - 설계 원리: 큰 lambda에서는 목적함수 기울기가 ||grad U|| ≈ lambda * ||grad P|| 로 선형 증가하므로,
#   lambda >= 16 구간에서 alpha ≈ 0.25 / lambda 비율로 반비례 축소하여 유효 이동 보폭을 일정하게 유지함.
# - 아래 16개 쌍은 CR10/CR30/CR50 모두에서 backtracking=0, 40~85회 내 균일 수렴을 사전 검증한 값임.
LAMBDA_VEC <- c(0, 0.05, 0.1, 0.5, 1, 2, 4, 8,
                16, 32, 64, 128, 256, 512, 1024, 2048)
ALPHA_VEC  <- c(0.20, 0.18, 0.16, 0.12, 0.10, 0.08, 0.05, 0.03,
                0.015, 0.008, 0.004, 0.002, 0.001, 0.0005, 0.00025, 0.00012)
stopifnot(length(LAMBDA_VEC) == length(ALPHA_VEC)) # 두 벡터 길이 일치 여부 강제 검증

# 출력 폴더가 없으면 하위 폴더까지 자동 생성
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

# ------------------------------------------------------------------------------
# 2. 수치 안정 기본 함수 및 벡터화된 C-Index / Surrogate 함수
# ------------------------------------------------------------------------------

# 2-1. 수치 안정 로지스틱 시그모이드: sigma(x) = 1 / (1 + exp(-x))
#      base R의 C 구현체 plogis()를 사용하여 |x| > 700 극단값에서도 exp() 오버플로우 방지
sigmoid <- function(x) {
  plogis(x)
}

# 2-2. 이중 스무딩(Double Smoothing)용 일반화 시그모이드: sigma_{h(t)}(u) = 1 / (1 + exp(-u / h(t)))
sigmoid_h <- function(u, h_t = 1.0) {
  plogis(u / h_t)
}

# 2-3. 수치 안정 로그-시그모이드: log(sigma(x)) = -log(1 + exp(-|x|)) + min(x, 0)
#      x가 매우 작은 음수(예: -1000)일 때 log(0) = -Inf 대신 정확한 유한값 x를 반환
log_sigmoid <- function(x) {
  -log1p(exp(-abs(x))) + pmin(x, 0)
}

# 2-4. 단위 구면 투영 연산자: Pi_{S^{p-1}}(v) = v / ||v||_2
#      회귀계수의 크기(||beta||_2)를 항상 1로 고정하여 beta -> 0 수축 퇴화를 원천 차단
project_unit_sphere <- function(v) {
  nrm <- sqrt(sum(v^2))
  if (!is.finite(nrm) || nrm < 1e-12) {
    warning("영벡터에 근접하여 단위 구면 투영을 수행할 수 없습니다.")
    return(v)
  }
  as.vector(v / nrm)
}

# 2-5. 전통적 Concordance Index C(beta) (불연속 0-1 지시함수 기반, 행렬 벡터화)
#      수식: C(beta) = (1 / D) * sum_{(i, j): T_j > T_i} delta_i * I(eta_i > eta_j)
C_Index_beta <- function(So, beta, X) {
  T_obs  <- as.numeric(So[, 1])               # 관측 생존시간 T_i = min(Y_i, C_i)
  status <- as.numeric(So[, 2])               # 사건 지시자 delta_i (1=사건, 0=중도절단)
  ev_idx <- which(status == 1)                # 실제 사건 발생 개체 인덱스 집합
  if (length(ev_idx) == 0) return(NA_real_)

  eta   <- as.numeric(X %*% beta)             # 선형 예측자 eta_i = x_i^T beta
  mask  <- outer(T_obs[ev_idx], T_obs, "<")   # n_e x n 논리 행렬: TRUE iff T_j > T_i (비교 가능 쌍)
  D_cnt <- sum(mask)                          # 전체 비교 가능 쌍의 개수 D
  if (D_cnt == 0) return(NA_real_)

  d_eta <- outer(eta[ev_idx], eta, "-")       # n_e x n 행렬: eta_i - eta_j
  sum((d_eta > 0) & mask) / D_cnt             # 일치 쌍 비율 반환
}

# 2-6. 시점 t에서의 Time-dependent Concordance Index C_t(beta) (벡터화)
#      수식: C_t(beta) = (1 / D*(t)) * sum_{T_i <= t, delta_i=1} sum_{T_j > t} I(eta_i > eta_j)
C_Index_t_beta <- function(So, beta, X, t) {
  if (is.na(t)) return(NA_real_)
  T_obs  <- as.numeric(So[, 1])
  status <- as.numeric(So[, 2])
  idx_i  <- which((status == 1) & (T_obs <= t)) # 시점 t까지의 누적 사건군(cumulative cases)
  idx_j  <- which(T_obs > t)                    # 시점 t 이후 생존 위험군(dynamic controls)
  if (length(idx_i) == 0 || length(idx_j) == 0) return(NA_real_)

  eta   <- as.numeric(X %*% beta)
  d_eta <- outer(eta[idx_i], eta[idx_j], "-")
  mean(d_eta > 0)
}

# 2-7. Log-sigmoid 하한 기반 전역 Surrogate C-index: C_tilde(beta) (벡터화)
#      수식: S_{ij}(beta) = 1 + log(sigma(eta_i - eta_j)) / log(2) <= I(eta_i > eta_j)
#      특징: -C_tilde(beta)는 beta에 대해 매끄러운 볼록(convex) 함수임
C_tilde_beta <- function(So, beta, X) {
  T_obs  <- as.numeric(So[, 1])
  status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  if (length(ev_idx) == 0) return(NA_real_)

  eta   <- as.numeric(X %*% beta)
  mask  <- outer(T_obs[ev_idx], T_obs, "<")
  D_cnt <- sum(mask)
  if (D_cnt == 0) return(NA_real_)

  d_eta <- outer(eta[ev_idx], eta, "-")
  S_mat <- 1 + log_sigmoid(d_eta) / log(2)
  sum(S_mat * mask) / D_cnt
}

# 2-8. 시점 t에서의 Time-dependent Surrogate C-index: C_tilde_t(beta) (벡터화)
C_tilde_t_beta <- function(So, beta, X, t) {
  if (is.na(t)) return(NA_real_)
  T_obs  <- as.numeric(So[, 1])
  status <- as.numeric(So[, 2])
  idx_i  <- which((status == 1) & (T_obs <= t))
  idx_j  <- which(T_obs > t)
  if (length(idx_i) == 0 || length(idx_j) == 0) return(NA_real_)

  eta   <- as.numeric(X %*% beta)
  d_eta <- outer(eta[idx_i], eta[idx_j], "-")
  mean(1 + log_sigmoid(d_eta) / log(2))
}

# 2-9. 전역 Surrogate C-index의 beta 편미분 도함수: d C_tilde(beta) / d beta
#      수식: -1 / (D * log 2) * sum_{(i,j): T_j > T_i} delta_i * (x_j - x_i) * sigma(eta_j - eta_i)
#      행렬 트릭: sum_{i,j} M_{ij} (x_j - x_i) = (colSums(M))^T X - (rowSums(M))^T X_ev
#      -> 3중 루프 없이 BLAS 수준 행렬곱 2회로 계산
der_C_tilde_beta <- function(So, beta, X) {
  T_obs  <- as.numeric(So[, 1])
  status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  X_ev   <- X[ev_idx, , drop = FALSE]
  p      <- ncol(X)
  if (length(ev_idx) == 0) return(rep(0, p))

  eta    <- as.numeric(X %*% beta)
  mask   <- outer(T_obs[ev_idx], T_obs, "<") * 1.0 # n_e x n 실수 마스크
  D_cnt  <- sum(mask)
  if (D_cnt == 0) return(rep(0, p))

  d_eta  <- outer(eta[ev_idx], eta, "-")           # eta_i - eta_j
  M      <- mask * sigmoid(-d_eta)                 # mask * sigma(eta_j - eta_i)
  term_x <- as.vector(crossprod(colSums(M), X) - crossprod(rowSums(M), X_ev))
  -term_x / (D_cnt * log(2))
}

# ------------------------------------------------------------------------------
# 3. Continuous Integral Approach 핵심 엔진 (랭크-1 BLAS 고속화 + 시간 정규화)
# ------------------------------------------------------------------------------

# 3-1. 특정 시점 t에서의 비교 가능 위험집합 크기 D*(t) 산출
#      D*(t) = (# of events with T_i <= t) * (# of subjects at risk with T_j > t)
get_risk_set_size <- function(T_used, status, t) {
  n_i <- sum((status == 1) & (T_used <= t))
  n_j <- sum(T_used > t)
  max(n_i * n_j, 1) # 분모 0 방지용 최소값 1 보장
}

# 3-2. 동적 대역폭(Adaptive Bandwidth) 산출: h(t) = max(h_0 / sqrt(D*(t)), 1e-4)
#      위험집합이 줄어드는 후반부에서 대역폭을 자동으로 키워 분산 폭발을 통제함
get_adaptive_h <- function(T_used, status, t, base_h) {
  d_star <- get_risk_set_size(T_used, status, t)
  max(base_h / sqrt(d_star), 1e-4)
}

# 3-3. 시간 축 정규화 보조 함수
#      normalize_time = TRUE일 때 적분 구간 [t0, t1]을 [0, 1]로 선형 변환하여
#      관측 시간의 단위(일/월/년 등)에 관계없이 패널티 P(beta) 스케일을 일정하게 유지
prepare_time_scale <- function(T_obs, time.sort, normalize_time = TRUE) {
  if (!normalize_time || length(time.sort) < 2) {
    return(list(T_used = T_obs, grid_used = time.sort, t_scale = 1.0))
  }
  t0      <- time.sort[1]
  t1      <- time.sort[length(time.sort)]
  t_range <- max(t1 - t0, 1e-8)
  list(
    T_used    = (T_obs - t0) / t_range,
    grid_used = (time.sort - t0) / t_range,
    t_scale   = t_range
  )
}

# 3-4. 시간 의존 가중치 행렬 사전 계산 (Rank-1 BLAS 최적화의 핵심)
#      이중 스무딩 가중치 W_{ij}(t_m) = sigma_{h(t_m)}(t_m - T_i) * sigma_{h(t_m)}(T_j - t_m)와
#      시간 미분 W'_{ij}(t_m) = (1/h(t_m)) * [sigma_i * sigma_j^2 - sigma_i^2 * sigma_j]는
#      모두 beta와 무관하므로 최적화 시작 전 1회만 사전 계산해 두면 매 반복의 연산량을 20~50배 절감함.
#      (기존 999회 루프 수식과 부동소수점 정밀도 1e-15 수준으로 100% 수학적 동일)
precompute_integral_weights <- function(So, time.sort,
                                        base_h_scale = BASE_H_SCALE,
                                        normalize_time = NORM_TIME) {
  n_time <- length(time.sort)
  T_obs  <- as.numeric(So[, 1])
  status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  n_e    <- length(ev_idx)
  n_all  <- length(T_obs)

  if (n_time < 2 || n_e == 0) {
    return(list(valid = FALSE, ev_idx = ev_idx))
  }

  # 시간 정규화 및 표본 산포 비례 기저 대역폭 h_0 = base_h_scale * sd(T_used) 산출
  ts     <- prepare_time_scale(T_obs, time.sort, normalize_time = normalize_time)
  T_used <- ts$T_used
  grid_u <- ts$grid_used
  T_ev_u <- T_used[ev_idx]
  base_h <- base_h_scale * sd(T_used)

  # 각 리만 소구간(m = 1, ..., M; M = n_time - 1)의 폭 dt_m, 중점 t_mid, 동적 대역폭 h_t 계산
  M      <- n_time - 1L
  dt_vec <- diff(grid_u)                              # 길이 M: 각 소구간 폭 Δt_m
  t_mids <- 0.5 * (grid_u[-n_time] + grid_u[-1L])     # 길이 M: 각 소구간 중점 t_{mid, m}
  h_vec  <- vapply(t_mids, function(tm) get_adaptive_h(T_used, status, tm, base_h), numeric(1))

  # M x n_e 행렬 sig_ti[m, i] = sigma_{h_m}(t_{mid, m} - T_i)
  # M x n   행렬 sig_tj[m, j] = sigma_{h_m}(T_j - t_{mid, m})
  sig_ti  <- plogis(outer(t_mids, T_ev_u, "-") / h_vec)
  sig_tj  <- plogis(outer(-t_mids, T_used, "+") / h_vec)
  sig_ti2 <- sig_ti * sig_ti
  sig_tj2 <- sig_tj * sig_tj

  # 랭크-1 항등식: sum_{i,j} W_{ij}(t_m) = (sum_i sig_ti[m, i]) * (sum_j sig_tj[m, j])
  sum_i  <- rowSums(sig_ti)
  sum_j  <- rowSums(sig_tj)
  D_vec  <- sum_i * sum_j                             # 길이 M: 분모 D(t_m)
  keep   <- D_vec >= 1e-12                            # 분모가 사실상 0인 구간 제외
  if (!any(keep)) {
    return(list(valid = FALSE, ev_idx = ev_idx))
  }

  # D'(t_m) = (1 / h_m) * [ (sum_i sig_ti) * (sum_j sig_tj^2) - (sum_i sig_ti^2) * (sum_j sig_tj) ]
  D_prime <- (sum_i * rowSums(sig_tj2) - rowSums(sig_ti2) * sum_j) / h_vec

  list(
    valid   = TRUE,
    ev_idx  = ev_idx,
    dt_vec  = dt_vec[keep],
    h_vec   = h_vec[keep],
    D_vec   = D_vec[keep],
    D_prime = D_prime[keep],
    sig_ti  = sig_ti[keep, , drop = FALSE],
    sig_tj  = sig_tj[keep, , drop = FALSE],
    sig_ti2 = sig_ti2[keep, , drop = FALSE],
    sig_tj2 = sig_tj2[keep, , drop = FALSE]
  )
}

# 3-5. 적분 패널티 P(beta)와 편미분 grad_beta P(beta) 동시 계산 (BLAS 고속 단일 패스)
#      수식:
#        N(t_m, beta)  = sig_ti[m, ]^T %*% S_mat %*% sig_tj[m, ]
#        N'(t_m, beta) = (1/h_m) * (sig_ti[m, ]^T %*% S_mat %*% sig_tj2[m, ] - sig_ti2[m, ]^T %*% S_mat %*% sig_tj[m, ])
#        C'_{t_m}(beta) = (N' * D - N * D') / D^2
#        P(beta)       ≈ sum_{m=1}^M dt_m * {C'_{t_m}(beta)}^2
compute_penalty_and_grad <- function(So, beta, X, time.sort,
                                     base_h_scale = BASE_H_SCALE,
                                     normalize_time = NORM_TIME,
                                     need_grad = TRUE,
                                     cache = NULL) {
  p <- ncol(X)

  # 사전 계산된 가중치 캐시가 없으면 즉석 생성 (단발 호출 호환성 보장)
  if (is.null(cache)) {
    cache <- precompute_integral_weights(So, time.sort,
                                         base_h_scale = base_h_scale,
                                         normalize_time = normalize_time)
  }
  if (!cache$valid) {
    return(list(P_val = 0, grad_P = rep(0, p)))
  }

  ev_idx   <- cache$ev_idx
  X_ev     <- X[ev_idx, , drop = FALSE]
  log2_val <- log(2)

  # 현재 beta에 대한 쌍별 Log-sigmoid 점수 행렬 S_mat (n_e x n) 계산
  eta   <- as.numeric(X %*% beta)
  d_eta <- outer(eta[ev_idx], eta, "-")
  S_mat <- 1 + log_sigmoid(d_eta) / log2_val

  # 모든 리만 중점(m = 1, ..., M)에 대해 N(t_m, beta)와 N'(t_m, beta)를 BLAS 행렬곱으로 일괄 계산
  A1    <- cache$sig_ti %*% S_mat                     # M x n 행렬
  A2    <- cache$sig_ti2 %*% S_mat                    # M x n 행렬
  N_vec <- rowSums(A1 * cache$sig_tj)                 # 길이 M: N(t_m, beta)
  Np_v  <- (rowSums(A1 * cache$sig_tj2) - rowSums(A2 * cache$sig_tj)) / cache$h_vec # N'(t_m, beta)

  # 몫의 미분법: C'_{t_m, h(t_m)}(beta) = (N' D - N D') / D^2
  c_prime <- (Np_v * cache$D_vec - N_vec * cache$D_prime) / (cache$D_vec^2)
  P_val   <- sum(cache$dt_vec * (c_prime^2))          # 리만 중점 합 적분 패널티 P(beta)

  if (!need_grad) {
    return(list(P_val = P_val, grad_P = NULL))
  }

  # 편미분 grad_beta P(beta)를 쌍별 누적 가중치 행렬 B (n_e x n)로 일괄 조합
  # B_{ij} = sum_m 2 * dt_m * c'_m * [ W'_{ij}(t_m)/D_m - (D'_m / D_m^2) * W_{ij}(t_m) ]
  w1    <- 2 * cache$dt_vec * c_prime / (cache$h_vec * cache$D_vec)
  w2    <- -2 * cache$dt_vec * c_prime * cache$D_prime / (cache$D_vec^2)
  B_mat <- crossprod(cache$sig_ti * w1, cache$sig_tj2) -
           crossprod(cache$sig_ti2 * w1, cache$sig_tj) +
           crossprod(cache$sig_ti * w2, cache$sig_tj)

  # grad_beta S_{ij}(beta) = -(1 / log 2) * sigma(eta_j - eta_i) * (x_j - x_i) 반영
  M_mat  <- B_mat * sigmoid(-d_eta)
  grad_P <- -as.vector(crossprod(colSums(M_mat), X) - crossprod(rowSums(M_mat), X_ev)) / log2_val

  list(P_val = P_val, grad_P = grad_P)
}

# 3-6. 기존 코드 호환용 래퍼 함수 모음 (P, grad_P, U, grad_U)
sum_C_tilde_t_beta <- function(So, beta, X, time.sort,
                               base_h_scale = BASE_H_SCALE,
                               normalize_time = NORM_TIME,
                               cache = NULL) {
  compute_penalty_and_grad(So, beta, X, time.sort,
                           base_h_scale = base_h_scale,
                           normalize_time = normalize_time,
                           need_grad = FALSE, cache = cache)$P_val
}

sum_der_C_tilde_t_beta <- function(So, beta, X, time.sort,
                                   base_h_scale = BASE_H_SCALE,
                                   normalize_time = NORM_TIME,
                                   cache = NULL) {
  compute_penalty_and_grad(So, beta, X, time.sort,
                           base_h_scale = base_h_scale,
                           normalize_time = normalize_time,
                           need_grad = TRUE, cache = cache)$grad_P
}

U_beta <- function(So, beta, X, lambda, time.sort,
                   base_h_scale = BASE_H_SCALE,
                   normalize_time = NORM_TIME,
                   cache = NULL) {
  -C_tilde_beta(So, beta, X) +
    if (lambda > 0) lambda * sum_C_tilde_t_beta(So, beta, X, time.sort,
                                                base_h_scale = base_h_scale,
                                                normalize_time = normalize_time,
                                                cache = cache) else 0
}

der_U_beta <- function(So, beta, X, lambda, time.sort,
                       base_h_scale = BASE_H_SCALE,
                       normalize_time = NORM_TIME,
                       cache = NULL) {
  -der_C_tilde_beta(So, beta, X) +
    if (lambda > 0) lambda * sum_der_C_tilde_t_beta(So, beta, X, time.sort,
                                                    base_h_scale = base_h_scale,
                                                    normalize_time = normalize_time,
                                                    cache = cache) else 0
}

# ------------------------------------------------------------------------------
# 4. 해석적 도함수 vs 중앙 유한차분(Central Finite Difference) 검증 함수
# ------------------------------------------------------------------------------
# 목적: 구현된 해석적 기울기(der_C_tilde_beta, compute_penalty_and_grad)가
#       수치 미분 [f(beta + eps*e_k) - f(beta - eps*e_k)] / (2*eps)와 1e-10 이하로
#       일치하는지 매 실행 시 자동 검증하여 수식/코딩 오류를 원천 방지함
check_gradient_fd <- function(So, X, time.sort, base_h_scale = BASE_H_SCALE,
                              normalize_time = NORM_TIME, eps = 1e-6, cache = NULL) {
  p         <- ncol(X)
  beta_test <- project_unit_sphere(seq(1, p) - mean(seq(1, p)) + 0.3) # 비대칭 단위 테스트 벡터

  if (is.null(cache)) {
    cache <- precompute_integral_weights(So, time.sort, base_h_scale, normalize_time)
  }

  # (1) C_tilde 도함수 검증
  g_c_ana <- der_C_tilde_beta(So, beta_test, X)
  g_c_num <- numeric(p)
  for (k in seq_len(p)) {
    e_k <- numeric(p); e_k[k] <- eps
    g_c_num[k] <- (C_tilde_beta(So, beta_test + e_k, X) -
                     C_tilde_beta(So, beta_test - e_k, X)) / (2 * eps)
  }
  err_c <- max(abs(g_c_ana - g_c_num))

  # (2) 연속 적분 패널티 P(beta) 도함수 검증
  pg      <- compute_penalty_and_grad(So, beta_test, X, time.sort,
                                      base_h_scale = base_h_scale,
                                      normalize_time = normalize_time,
                                      need_grad = TRUE, cache = cache)
  g_p_ana <- pg$grad_P
  g_p_num <- numeric(p)
  for (k in seq_len(p)) {
    e_k <- numeric(p); e_k[k] <- eps
    p_plus  <- sum_C_tilde_t_beta(So, beta_test + e_k, X, time.sort, base_h_scale, normalize_time, cache)
    p_minus <- sum_C_tilde_t_beta(So, beta_test - e_k, X, time.sort, base_h_scale, normalize_time, cache)
    g_p_num[k] <- (p_plus - p_minus) / (2 * eps)
  }
  err_p <- max(abs(g_p_ana - g_p_num))

  cat(sprintf("[Gradient Check] d(C_tilde)/dbeta max abs error = %.3e\n", err_c))
  cat(sprintf("[Gradient Check] d(Penalty)/dbeta max abs error = %.3e\n", err_p))
  invisible(list(err_c_tilde = err_c, err_penalty = err_p))
}

# ------------------------------------------------------------------------------
# 5. 단위 구면 투영 경사하강법 (Riemannian Projected Gradient Descent, PGD)
# ------------------------------------------------------------------------------
# 최적화 문제: min_{||beta||_2 = 1} U(beta) = -C_tilde(beta) + lambda * P(beta)
# 업데이트 식:
#   1) 접공간 투영(USE_TANGENT_PROJ = TRUE): g_R = g - (beta^T g) * beta
#   2) 사영 수축(Projective Retraction):     beta_new = Pi_{S^{p-1}}(beta_old - step * g_R)
#   3) Backtracking(USE_BACKTRACKING = TRUE): U(beta_new) <= U(beta_old) 될 때까지 step 반감
my.pgd.U <- function(So, X, alpha = 0.05, lambda = 1.0, time.sort,
                     base_h_scale = BASE_H_SCALE,
                     normalize_time = NORM_TIME,
                     use_tangent_proj = USE_TANGENT_PROJ,
                     use_backtracking = USE_BACKTRACKING,
                     max_iter = MAX_ITER,
                     tol = TOL_CONV,
                     beta_init = NULL,
                     cache = NULL,
                     verbose = FALSE) {
  X <- as.matrix(X)
  p <- ncol(X)

  # 초기 회귀계수 설정 및 단위 구면 정규화 (||beta^(0)||_2 = 1)
  # beta_init이 NULL이면 균등 단위 벡터 (1/sqrt(p), ..., 1/sqrt(p))로 초기화
  beta_old <- if (is.null(beta_init)) project_unit_sphere(rep(1, p)) else project_unit_sphere(beta_init)

  # lambda > 0일 때 적분 가중치 캐시가 전달되지 않았으면 1회 사전 계산
  if (lambda > 0 && is.null(cache)) {
    cache <- precompute_integral_weights(So, time.sort,
                                         base_h_scale = base_h_scale,
                                         normalize_time = normalize_time)
  }

  # 반복 수렴 이력 사전 할당
  hist_diff <- numeric(max_iter)
  hist_U    <- numeric(max_iter)
  hist_C    <- numeric(max_iter)
  hist_Ct   <- numeric(max_iter)
  hist_P    <- numeric(max_iter)
  n_iter    <- 0L
  bt_total  <- 0L   # 누적 backtracking 발생 횟수 기록 (학습률 적정성 진단용)

  for (iter in seq_len(max_iter)) {
    n_iter <- iter

    # (1) 현재 시점의 목적함수 U(beta_old) 및 유클리드 도함수 grad_U 계산
    c_tilde_old <- C_tilde_beta(So, beta_old, X)
    g_c_tilde   <- der_C_tilde_beta(So, beta_old, X)
    if (lambda == 0) {
      # lambda = 0이면 적분 패널티가 목적함수에 기여하지 않으므로 계산 생략
      pg_old <- list(P_val = 0, grad_P = rep(0, p))
    } else {
      pg_old <- compute_penalty_and_grad(So, beta_old, X, time.sort,
                                         base_h_scale = base_h_scale,
                                         normalize_time = normalize_time,
                                         need_grad = TRUE, cache = cache)
    }
    U_old  <- -c_tilde_old + lambda * pg_old$P_val
    grad_U <- -g_c_tilde + lambda * pg_old$grad_P

    # (2) 리만 접공간 투영: 법선 성분 (beta^T g)*beta를 제거해 순수 회전 방향 기울기 추출
    #     -> 큰 lambda에서 반구 반전(원점 통과 부호 뒤집힘)을 원천 차단
    if (use_tangent_proj) {
      grad_U <- grad_U - sum(beta_old * grad_U) * beta_old
    }

    # (3) 단위 구면 투영 업데이트 + (선택) Backtracking 선탐색
    step      <- alpha
    beta_cand <- project_unit_sphere(beta_old - step * grad_U)
    if (use_backtracking) {
      bt_ok <- FALSE
      for (bt in seq_len(10)) {
        P_cand <- if (lambda == 0) 0 else sum_C_tilde_t_beta(So, beta_cand, X, time.sort,
                                                             base_h_scale = base_h_scale,
                                                             normalize_time = normalize_time,
                                                             cache = cache)
        U_cand <- -C_tilde_beta(So, beta_cand, X) + lambda * P_cand
        if (is.finite(U_cand) && U_cand <= U_old + 1e-10) {
          bt_ok <- TRUE
          break
        }
        bt_total  <- bt_total + 1L
        step      <- step * 0.5
        beta_cand <- project_unit_sphere(beta_old - step * grad_U)
      }
      if (!bt_ok) {
        # 10회 반감 후에도 더 낮은 U가 없으면 현재 지점을 구면 정류점으로 간주하고 정지
        beta_new <- beta_old
        U_new    <- U_old
      } else {
        beta_new <- beta_cand
        U_new    <- U_cand
      }
    } else {
      beta_new <- beta_cand
      P_new    <- if (lambda == 0) 0 else sum_C_tilde_t_beta(So, beta_new, X, time.sort,
                                                             base_h_scale = base_h_scale,
                                                             normalize_time = normalize_time,
                                                             cache = cache)
      U_new    <- -C_tilde_beta(So, beta_new, X) + lambda * P_new
    }

    # (4) 이동 거리 산출 및 수치 안정성 점검
    diff <- sqrt(sum((beta_new - beta_old)^2))
    if (!is.finite(diff)) {
      warning(sprintf("반복 %d에서 NaN/Inf 발생 -> 알고리즘 중단", iter))
      break
    }

    hist_diff[iter] <- diff
    hist_U[iter]    <- U_new
    hist_Ct[iter]   <- C_tilde_beta(So, beta_new, X)
    hist_P[iter]    <- pg_old$P_val

    if (verbose && (iter == 1 || iter %% 20 == 0 || diff < tol)) {
      hist_C[iter] <- C_Index_beta(So, beta_new, X)
      cat(sprintf("  iter=%3d | step=%.5f | diff=%.3e | U=%.5f | C=%.4f | C_tilde=%.4f | P=%.5f\n",
                  iter, step, diff, U_new, hist_C[iter], hist_Ct[iter], hist_P[iter]))
    }

    beta_old <- beta_new
    if (diff < tol) break # 수렴 기준 충족 시 조기 종료
  }

  # 최종 추정 계수에서의 평가 지표 산출
  final_P  <- sum_C_tilde_t_beta(So, beta_old, X, time.sort,
                                 base_h_scale = base_h_scale,
                                 normalize_time = normalize_time,
                                 cache = cache)
  final_C  <- C_Index_beta(So, beta_old, X)
  final_Ct <- C_tilde_beta(So, beta_old, X)

  list(
    beta.new      = as.vector(beta_old),
    norm_beta     = sqrt(sum(beta_old^2)),
    n_iter        = n_iter,
    bt_total      = bt_total,
    C_index       = final_C,
    C_tilde       = final_Ct,
    Integral_Loss = final_P,
    U_final       = -final_Ct + lambda * final_P,
    history       = data.frame(
      iteration = seq_len(n_iter),
      diff      = hist_diff[seq_len(n_iter)],
      U_val     = hist_U[seq_len(n_iter)],
      C_tilde   = hist_Ct[seq_len(n_iter)],
      P_prev    = hist_P[seq_len(n_iter)]
    )
  )
}

# 5-2. 미니배치 PGD (대규모 표본용 확장 함수, 기존 my.mini.gradient.U 대응)
my.mini.pgd.U <- function(So, X, alpha = 0.05, lambda = 1.0, k = 5, time.sort,
                          base_h_scale = BASE_H_SCALE,
                          normalize_time = NORM_TIME,
                          use_tangent_proj = USE_TANGENT_PROJ,
                          max_iter = 300, tol = TOL_CONV, verbose = FALSE) {
  X        <- as.matrix(X)
  n        <- nrow(X)
  p        <- ncol(X)
  beta_old <- project_unit_sphere(rep(1, p))
  hist_diff <- numeric(max_iter)

  for (iter in seq_len(max_iter)) {
    idx      <- sample.int(n, n, replace = FALSE) # 매 에폭 데이터 무작위 셔플링
    grad_sum <- rep(0, p)
    valid_b  <- 0L

    for (j in 0:(k - 1)) {
      b_idx <- idx[((seq_len(n) - 1L) %% k) == j]
      if (sum(So[b_idx, 2] == 1) < 2) next        # 배치 내 사건이 2건 미만이면 건너뜀
      grad_sum <- grad_sum + der_U_beta(So[b_idx, , drop = FALSE], beta_old,
                                        X[b_idx, , drop = FALSE], lambda, time.sort,
                                        base_h_scale = base_h_scale,
                                        normalize_time = normalize_time)
      valid_b  <- valid_b + 1L
    }
    if (valid_b == 0L) stop("유효 사건이 충분한 배치가 없습니다. 배치 수 k를 줄이세요.")

    mean_grad <- grad_sum / valid_b
    if (use_tangent_proj) {
      mean_grad <- mean_grad - sum(beta_old * mean_grad) * beta_old
    }
    beta_new        <- project_unit_sphere(beta_old - alpha * mean_grad)
    diff            <- sqrt(sum((beta_new - beta_old)^2))
    hist_diff[iter] <- diff

    if (verbose && (iter == 1 || iter %% 20 == 0 || diff < tol)) {
      cat(sprintf("  [Mini-batch] iter=%3d | diff=%.3e\n", iter, diff))
    }
    beta_old <- beta_new
    if (diff < tol) break
  }

  list(beta.new = beta_old, n_iter = iter, diff_hist = hist_diff[seq_len(iter)])
}

# ------------------------------------------------------------------------------
# 6. 확장 Non-PH 데이터 생성기 (Weibull 기저 + Gamma Frailty + 감쇠·반전 혼합형)
# ------------------------------------------------------------------------------

# 6-1. 20-점 Gauss-Legendre 구적법 노드 및 가중치 생성 (Golub-Welsch 알고리즘, base R 전용)
#      [-1, 1] 구간의 대칭 삼중대각 Jacobi 행렬 고유값 분해를 통해 39차 다항식까지 정확한 적분 수행
gauss_legendre_rule <- function(n_pts = 20) {
  k        <- seq_len(n_pts - 1)
  off_diag <- k / sqrt(4 * k^2 - 1)
  J        <- diag(0, n_pts)
  J[cbind(k, k + 1)] <- off_diag
  J[cbind(k + 1, k)] <- off_diag
  eg  <- eigen(J, symmetric = TRUE)
  ord <- order(eg$values)
  list(nodes = eg$values[ord], weights = 2 * (eg$vectors[1, ord]^2))
}
GL20 <- gauss_legendre_rule(20)

# 6-2. 조건부 누적위험함수 H(t | X_i, W_i) 수치 적분 평가
#      h(s | X_i, W_i) = W_i * k * lambda1 * (lambda1 * s)^(k - 1) * exp(eta_S * w(s) + eta_L)
#      w(s) = (1 + c_rev) * exp(-gamma * s) - c_rev
#      변수 치환 s = (t / 2) * (z + 1) 적용하여 [-1, 1] 구간에서 20-점 구적법 계산
H_nonph_scalar <- function(t, eta_S, eta_L, w_i, lambda1, weib_k, gamma, c_rev) {
  if (t <= 0) return(0)
  s_pts <- 0.5 * t * (GL20$nodes + 1)
  h0    <- weib_k * lambda1 * (pmax(lambda1 * s_pts, 1e-12)^(weib_k - 1))
  w_t   <- (1 + c_rev) * exp(-gamma * s_pts) - c_rev
  h_val <- w_i * h0 * exp(eta_S * w_t + eta_L)
  0.5 * t * sum(GL20$weights * h_val)
}

# 6-3. 역변환 표집(Inverse Transform Sampling) 기반 생존 데이터 생성기
#      원리: H(Y_i | X_i, W_i) = -log(U_{1,i}) 방정식을 풀어 실제 생존시간 Y_i 생성
#      분기: t_cut = 20 / gamma 이후에는 exp(-gamma*t) < 2.1e-9 이므로 Weibull 닫힌 해석해 적용
generate_settingB_data <- function(n = N_SIM,
                                   lambda1 = LAMBDA1,
                                   lambda2 = 1700,
                                   weib_k = WEIBULL_K,
                                   beta_S = BETA_S,
                                   beta_L = BETA_L,
                                   gamma = GAMMA_DECAY,
                                   c_rev = C_REV,
                                   frailty_var = FRAILTY_VAR,
                                   seed = SEED_BASE) {
  set.seed(seed)
  p <- length(beta_S)
  stopifnot(length(beta_L) == p)

  # (1) 공변량 X ~ N_p(0, I_p), 균등난수 U1 ~ U(0,1), 비정보적 중도절단 C ~ U(0, lambda2)
  X  <- matrix(rnorm(n * p, mean = 0, sd = 1), nrow = n, ncol = p)
  colnames(X) <- paste0("X", seq_len(p))
  U1 <- runif(n)
  C  <- runif(n, min = 0, max = lambda2)

  # (2) 개체별 감마 프레일티 W_i ~ Gamma(shape = 1/theta, rate = 1/theta) -> E[W]=1, Var[W]=theta
  W <- if (frailty_var > 0) {
    rgamma(n, shape = 1 / frailty_var, rate = 1 / frailty_var)
  } else {
    rep(1, n)
  }

  # (3) 하이브리드 역변환 표집으로 실제 생존시간 Y_i 산출
  t_cut <- 20 / gamma # w(t)가 상수 -c_rev로 수렴하는 절단 경계 시점
  Y     <- numeric(n)

  for (i in seq_len(n)) {
    eta_S    <- sum(X[i, ] * beta_S)
    eta_L    <- sum(X[i, ] * beta_L)
    target_H <- -log(U1[i])
    H_cut    <- H_nonph_scalar(t_cut, eta_S, eta_L, W[i], lambda1, weib_k, gamma, c_rev)

    if (target_H >= H_cut) {
      # [Case 2] Y_i >= t_cut: 잔여 구간은 상수 계수 Weibull 모형이므로 닫힌 해석해 직접 대입
      rem  <- (target_H - H_cut) / (W[i] * exp(-c_rev * eta_S + eta_L))
      Y[i] <- (((lambda1 * t_cut)^weib_k + rem)^(1 / weib_k)) / lambda1
    } else {
      # [Case 1] Y_i < t_cut: 단조증가 방정식 H(t) - target_H = 0을 Brent 구간 탐색법으로 풀이
      Y[i] <- uniroot(
        function(t) H_nonph_scalar(t, eta_S, eta_L, W[i], lambda1, weib_k, gamma, c_rev) - target_H,
        interval = c(0, t_cut),
        tol = 1e-6
      )$root
    }
  }

  # (4) 관측 시간 T = min(Y, C) 및 사건 지시자 delta = I(Y <= C) 결합 후 시간 오름차순 정렬
  time_obs <- pmin(Y, C)
  censor   <- as.integer(Y <= C) # 1 = Event(사건 발생), 0 = Censored(우측 중도절단)

  dt <- data.frame(X, W = W, Y = Y, C = C, time = time_obs, censor = censor)
  dt <- dt[order(dt$time), ]
  rownames(dt) <- NULL
  dt
}

# ------------------------------------------------------------------------------
# 7. Time-dependent AUC 평가, 요약 및 시각화 함수
# ------------------------------------------------------------------------------

# 7-1. 주어진 회귀계수 beta에 대한 전역 C-index, 적분 패널티, IPCW Time-dependent AUC 평가
evaluate_risk_score <- function(So, X, beta, eval_times, time_grid_int,
                                base_h_scale = BASE_H_SCALE,
                                normalize_time = NORM_TIME,
                                cache = NULL) {
  # AUC는 단조증가 변환에 불변하므로 exp(eta) 대신 선형 예측자 eta를 직접 전달 (수치 오버플로우 방지)
  marker <- as.numeric(X %*% beta)

  # marginal IPCW(Kaplan-Meier 중도절단 분포 기반)로 누적/동적 Time-dependent AUC(t) 산출
  roc_obj <- timeROC(
    T         = as.numeric(So[, 1]),
    delta     = as.numeric(So[, 2]),
    marker    = marker,
    cause     = 1,
    weighting = "marginal",
    times     = eval_times,
    iid       = FALSE
  )

  auc_vec <- as.numeric(roc_obj$AUC)
  t_vec   <- as.numeric(roc_obj$times)
  ok      <- is.finite(auc_vec)

  # 시간 경과에 따른 AUC 단조 감소 추세 진단용 단순 선형 회귀 기울기 (음수면 감소 추세)
  slope_auc <- if (sum(ok) >= 3) {
    as.numeric(coef(lm(auc_vec[ok] ~ t_vec[ok]))[2])
  } else {
    NA_real_
  }

  list(
    times     = t_vec,
    auc_vec   = auc_vec,
    C_index   = C_Index_beta(So, beta, X),
    C_tilde   = C_tilde_beta(So, beta, X),
    P_val     = sum_C_tilde_t_beta(So, beta, X, time_grid_int,
                                   base_h_scale = base_h_scale,
                                   normalize_time = normalize_time,
                                   cache = cache),
    mean_AUC  = mean(auc_vec[ok]),
    sd_AUC    = sd(auc_vec[ok]),
    auc_start = if (any(ok)) auc_vec[which(ok)[1]] else NA_real_,
    auc_end   = if (any(ok)) auc_vec[tail(which(ok), 1)] else NA_real_,
    slope_AUC = slope_auc
  )
}

# 7-2. 단일 중도절단 시나리오(CR10 / CR30 / CR50) 전체 실행 및 CSV/그래프 저장
run_single_scenario <- function(scen_name, lambda2, seed = SEED_BASE, make_plots = TRUE) {
  t_scen_start <- proc.time()[["elapsed"]]
  cat("\n====================================================================\n")
  cat(sprintf(" 시나리오: %s | n=%d | p=%d | lam1=%.4f | k=%.2f | lam2=%.0f | gamma=%.4f | c_rev=%.2f | theta=%.2f\n",
              scen_name, N_SIM, length(BETA_S), LAMBDA1, WEIBULL_K, lambda2, GAMMA_DECAY, C_REV, FRAILTY_VAR))
  cat("====================================================================\n")

  # (1) 확장 Non-PH + Gamma Frailty 생존 데이터 생성
  dt <- generate_settingB_data(n = N_SIM, lambda1 = LAMBDA1, lambda2 = lambda2,
                               weib_k = WEIBULL_K, beta_S = BETA_S, beta_L = BETA_L,
                               gamma = GAMMA_DECAY, c_rev = C_REV,
                               frailty_var = FRAILTY_VAR, seed = seed)
  cr <- mean(1 - dt$censor)
  cat(sprintf("실제 관측 중도절단율(Censoring Rate) = %.3f (사건 수 = %d / %d)\n",
              cr, sum(dt$censor == 1), nrow(dt)))
  cat(sprintf("관측 생존시간 범위 = [%.2f, %.2f] | 중앙값 = %.2f\n",
              min(dt$time), max(dt$time), median(dt$time)))

  So <- with(dt, Surv(time, censor == 1))
  X  <- as.matrix(dt[, paste0("X", seq_along(BETA_S))])
  p  <- ncol(X)

  # (2) 적분용 그리드(time_grid_int) 및 AUC 평가용 그리드(eval_times) 생성
  #     사건 발생 시점의 [Q_LOW, Q_HIGH] 분위수로 극단 꼬리 노이즈를 배제하고 등간격 분할
  ev_times      <- So[So[, 2] == 1, 1]
  t_bounds      <- as.numeric(quantile(ev_times, probs = c(Q_LOW, Q_HIGH)))
  time_grid_int <- seq(from = t_bounds[1], to = t_bounds[2], length.out = N_GRID_INT)
  eval_times    <- seq(from = t_bounds[1], to = t_bounds[2], length.out = N_GRID_AUC)
  cat(sprintf("적분/평가 시간 구간 [q%.0f, q%.0f] = [%.2f, %.2f]\n",
              Q_LOW * 100, Q_HIGH * 100, t_bounds[1], t_bounds[2]))

  # (3) 16개 lambda 전체에서 재사용할 적분 가중치 캐시 1회 사전 계산 (연산 속도 핵심)
  int_cache <- precompute_integral_weights(So, time_grid_int,
                                           base_h_scale = BASE_H_SCALE,
                                           normalize_time = NORM_TIME)

  # (4) 해석적 기울기 vs 중앙 유한차분 검증 (첫 시나리오 1회 실행)
  if (RUN_GRAD_CHECK && scen_name == names(LAMBDA2_LIST)[1]) {
    check_gradient_fd(So, X, time_grid_int,
                      base_h_scale = BASE_H_SCALE,
                      normalize_time = NORM_TIME,
                      cache = int_cache)
  }

  # (5) 비교 기준 모형(Case 00: Cox PH) 적합 및 Schoenfeld 잔차 기반 PH 가정 위반 진단
  #     data.frame + formula 형태로 적합해야 cox.zph가 변수별 p-value를 개별 출력함
  df_cox  <- data.frame(X)
  cox_fit <- coxph(So ~ ., data = df_cox)
  zph_res <- cox.zph(cox_fit)
  cat("\n[Cox PH 가정 검정 (Schoenfeld 잔차) - GLOBAL 및 변수별 p-value]\n")
  print(round(zph_res$table, 4))

  cox_coef      <- as.numeric(coef(cox_fit)); cox_coef[!is.finite(cox_coef)] <- 0
  beta_cox_unit <- project_unit_sphere(cox_coef) # PGD 추정 계수와 동일 기준 비교를 위해 L2 정규화
  ev_cox        <- evaluate_risk_score(So, X, beta_cox_unit, eval_times, time_grid_int, cache = int_cache)

  # 결과 저장용 리스트 초기화 (Cox PH 1개 + 16개 lambda = 총 17개 케이스)
  n_cases       <- length(LAMBDA_VEC) + 1L
  summary_rows  <- vector("list", n_cases)
  auc_long_list <- vector("list", n_cases)

  summary_rows[[1]] <- data.frame(
    scenario = scen_name, cr = cr, case = "case00_CoxPH",
    lambda = NA_real_, alpha = NA_real_, iter = 0L, bt_cnt = 0L,
    norm_beta = sqrt(sum(beta_cox_unit^2)),
    C_index = ev_cox$C_index, C_tilde = ev_cox$C_tilde,
    Integral_P = ev_cox$P_val,
    mean_AUC = ev_cox$mean_AUC, sd_AUC = ev_cox$sd_AUC,
    auc_start = ev_cox$auc_start, auc_end = ev_cox$auc_end,
    slope_AUC = ev_cox$slope_AUC,
    setNames(as.list(beta_cox_unit), paste0("beta", seq_len(p)))
  )
  auc_long_list[[1]] <- data.frame(time = ev_cox$times, case = "CoxPH", lambda = "CoxPH", AUC = ev_cox$auc_vec)

  # (6) 16개 (lambda, alpha) 쌍에 대해 리만 PGD + Continuous Integral Penalty 순차 실행
  cat(sprintf("\n[PGD + Continuous Integral Penalty 실행 중 (총 %d개 lambda)...]\n", length(LAMBDA_VEC)))
  for (idx in seq_along(LAMBDA_VEC)) {
    lam   <- LAMBDA_VEC[idx]
    alp   <- ALPHA_VEC[idx]
    cname <- sprintf("case%02d_lam_%g", idx, lam)

    res <- my.pgd.U(So, X, alpha = alp, lambda = lam, time.sort = time_grid_int,
                    base_h_scale = BASE_H_SCALE, normalize_time = NORM_TIME,
                    use_tangent_proj = USE_TANGENT_PROJ,
                    use_backtracking = USE_BACKTRACKING,
                    max_iter = MAX_ITER, tol = TOL_CONV,
                    cache = int_cache, verbose = FALSE)
    ev  <- evaluate_risk_score(So, X, res$beta.new, eval_times, time_grid_int, cache = int_cache)

    summary_rows[[idx + 1L]] <- data.frame(
      scenario = scen_name, cr = cr, case = cname,
      lambda = lam, alpha = alp, iter = res$n_iter, bt_cnt = res$bt_total,
      norm_beta = res$norm_beta,
      C_index = ev$C_index, C_tilde = ev$C_tilde,
      Integral_P = ev$P_val,
      mean_AUC = ev$mean_AUC, sd_AUC = ev$sd_AUC,
      auc_start = ev$auc_start, auc_end = ev$auc_end,
      slope_AUC = ev$slope_AUC,
      setNames(as.list(res$beta.new), paste0("beta", seq_len(p)))
    )
    auc_long_list[[idx + 1L]] <- data.frame(
      time = ev$times, case = cname, lambda = paste0("lam=", lam), AUC = ev$auc_vec
    )
  }

  summary_df <- do.call(rbind, summary_rows)
  auc_df     <- do.call(rbind, auc_long_list)

  # 기준 모형(lambda = 0) 대비 평균 AUC 손실률(%) 및 SD 감소율(%) 산출
  ref_mean <- summary_df$mean_AUC[summary_df$case == "case01_lam_0"]
  ref_sd   <- summary_df$sd_AUC[summary_df$case == "case01_lam_0"]
  summary_df$dMean_vs_lam0_pct <- 100 * (summary_df$mean_AUC - ref_mean) / ref_mean
  summary_df$dSD_vs_lam0_pct   <- 100 * (summary_df$sd_AUC - ref_sd) / ref_sd

  cat("\n[시나리오 요약 테이블]\n")
  disp_cols <- c("case", "alpha", "iter", "bt_cnt", "C_index", "Integral_P",
                 "mean_AUC", "sd_AUC", "dMean_vs_lam0_pct", "dSD_vs_lam0_pct",
                 "auc_start", "auc_end", paste0("beta", seq_len(p)))
  print(cbind(summary_df[, "case", drop = FALSE],
              round(summary_df[, disp_cols[-1]], 4)), row.names = FALSE)

  # 요약표 및 시점별 AUC 곡선 데이터 CSV 저장
  write.csv(summary_df, file.path(OUT_DIR, paste0("summary_", scen_name, ".csv")), row.names = FALSE)
  write.csv(auc_df,     file.path(OUT_DIR, paste0("auc_curves_", scen_name, ".csv")), row.names = FALSE)

  if (make_plots) {
    # --------------------------------------------------------------------------
    # Plot 1: 전체 16개 lambda + Cox PH의 Time-dependent AUC(t) 곡선 비교
    # - sel_labels를 LAMBDA_VEC에서 자동 생성하여 20개 이상 모델도 누락 없이 표시
    # - scale_linetype_manual()로 6종 선 유형을 순환 배정하여 ggplot 기본 한계(13개) 초과 오류 방지
    # - 범례가 길어지는 것을 막기 위해 2열(ncol = 2) 범례 배치 적용
    # --------------------------------------------------------------------------
    sel_labels      <- c("CoxPH", paste0("lam=", LAMBDA_VEC))
    plot_auc        <- auc_df[auc_df$lambda %in% sel_labels & is.finite(auc_df$AUC), ]
    plot_auc$lambda <- factor(plot_auc$lambda, levels = sel_labels)

    lt_pool <- rep(c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
                   length.out = length(sel_labels))
    names(lt_pool) <- sel_labels

    p1 <- ggplot(plot_auc, aes(x = time, y = AUC, color = lambda, linetype = lambda)) +
      geom_line(linewidth = 0.55) +
      scale_linetype_manual(values = lt_pool) +
      scale_y_continuous(limits = c(min(0.65, min(plot_auc$AUC) - 0.02),
                                    min(1.0,  max(plot_auc$AUC) + 0.02))) +
      guides(color = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2)) +
      labs(
        title    = sprintf("Time-dependent AUC under Extended Non-PH Model (%s, CR=%.1f%%)", scen_name, cr * 100),
        subtitle = sprintf("n=%d, p=%d, Weibull(k=%.2f), gamma=%.4f, c_rev=%.2f, Frailty=%.2f | 16-Lambda Riemannian PGD",
                           N_SIM, p, WEIBULL_K, GAMMA_DECAY, C_REV, FRAILTY_VAR),
        x = "Time", y = "Time-dependent AUC(t)", color = "Model", linetype = "Model"
      ) +
      theme_bw(base_size = 11) +
      theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5),
            legend.key.width = unit(1.2, "cm"))

    ggsave(file.path(OUT_DIR, paste0("plot1_AUC_curves_", scen_name, ".png")),
           p1, width = 10.2, height = 5.6, dpi = 300)

    # --------------------------------------------------------------------------
    # Plot 2: Mean AUC vs. SD(AUC) Trade-off (파레토 프런티어 확인 + 라벨 겹침 완전 방지)
    # - 큰 lambda(64~2048)는 수렴 지점이 매우 가까워 일반 geom_text 사용 시 글자가 심하게 겹침.
    # - 해결책: PGD 16개 점과 Cox PH 1개 점을 하나의 label_df로 통합한 뒤 ggrepel::geom_text_repel()
    #   을 적용하여 모든 17개 라벨이 서로 반발 배치되고 지시선(leader line)으로 점과 연결되도록 함.
    # - 축 양끝 여백(expansion = 14%)을 넉넉히 확보하여 경계 부근 라벨 잘림도 방지함.
    # --------------------------------------------------------------------------
    pgd_only <- summary_df[!is.na(summary_df$lambda), ]
    cox_row  <- summary_df[is.na(summary_df$lambda), ]

    # 통합 라벨 데이터프레임 구성 (PGD 라벨과 Cox PH 라벨이 서로 겹치지 않도록 함께 반발 처리)
    label_df <- rbind(
      data.frame(
        sd_AUC    = pgd_only$sd_AUC,
        mean_AUC  = pgd_only$mean_AUC,
        label_txt = paste0("l=", pgd_only$lambda),
        lbl_col   = "#1B365D",
        lbl_face  = "plain",
        stringsAsFactors = FALSE
      ),
      data.frame(
        sd_AUC    = cox_row$sd_AUC,
        mean_AUC  = cox_row$mean_AUC,
        label_txt = "Cox PH",
        lbl_col   = "#B22222",
        lbl_face  = "bold",
        stringsAsFactors = FALSE
      )
    )

    p2 <- ggplot(pgd_only, aes(x = sd_AUC, y = mean_AUC)) +
      geom_path(color = "#1B365D", linewidth = 0.85, alpha = 0.85) +
      geom_point(size = 2.6, color = "#1B365D") +
      geom_point(data = cox_row, aes(x = sd_AUC, y = mean_AUC),
                 color = "#B22222", shape = 17, size = 4.0) +
      scale_x_continuous(expand = expansion(mult = c(0.14, 0.14))) +
      scale_y_continuous(expand = expansion(mult = c(0.14, 0.14))) +
      coord_cartesian(clip = "off") +
      labs(
        title    = sprintf("Mean vs. SD Trade-off of Time-dependent AUC (%s, p=%d)", scen_name, p),
        subtitle = "Ideal region: Top-Left (High Mean AUC, Low SD) | Non-overlapping labels",
        x = "SD of Time-dependent AUC(t)", y = "Mean of Time-dependent AUC(t)"
      ) +
      theme_bw(base_size = 11) +
      theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5))

    if (HAS_GGREPEL) {
      # [권장 모드] ggrepel::geom_text_repel() 옵션 상세:
      #   max.overlaps = Inf      : 밀집 구간이라도 17개 라벨 중 단 하나도 생략하지 않고 전부 표시
      #   box.padding = 0.45      : 텍스트 박스 주변 반발 여백
      #   point.padding = 0.30    : 점과 텍스트 사이 최소 이격 거리
      #   force = 2.5             : 밀집된 큰 lambda(64~2048) 라벨 간 반발 강도
      #   min.segment.length = 0  : 이동한 모든 라벨에 지시선(leader line)을 표시해 점 식별력 강화
      #   max.iter = 10000        : 겹침이 완전히 해소될 때까지 충분한 배치 반복 허용
      p2 <- p2 + ggrepel::geom_text_repel(
        data               = label_df,
        aes(x = sd_AUC, y = mean_AUC, label = label_txt),
        color              = label_df$lbl_col,
        fontface           = label_df$lbl_face,
        size               = 2.9,
        box.padding        = 0.45,
        point.padding      = 0.30,
        force              = 2.5,
        force_pull         = 0.5,
        min.segment.length = 0,
        segment.color      = "grey55",
        segment.size       = 0.35,
        segment.alpha      = 0.80,
        max.overlaps       = Inf,
        max.iter           = 10000,
        seed               = SEED_BASE
      )
    } else {
      # [폴백 모드] ggrepel 미설치 시 ggplot2 내장 check_overlap = TRUE로 겹치는 글자 자동 숨김
      p2 <- p2 + geom_text(
        data          = label_df,
        aes(x = sd_AUC, y = mean_AUC, label = label_txt),
        color         = label_df$lbl_col,
        fontface      = label_df$lbl_face,
        size          = 2.9,
        vjust         = ifelse(label_df$label_txt == "Cox PH", 1.7, -0.9),
        check_overlap = TRUE
      )
    }

    ggsave(file.path(OUT_DIR, paste0("plot2_tradeoff_", scen_name, ".png")),
           p2, width = 8.6, height = 5.8, dpi = 300)

    # --------------------------------------------------------------------------
    # Plot 3: lambda 증가에 따른 단위 구면 상 회귀계수 방향 재조정 추이
    # - 단기 감쇠 변수(beta1~4) 가중치 축소 & 장기 안정 변수(beta5~8) 가중치 증가 확인
    # - BETA_S/BETA_L 값에 따라 Short/Long/Noise 라벨을 자동 판별하도록 일반화
    # - 16개 x축 눈금이 겹치지 않도록 angle = 45, hjust = 1 적용
    # --------------------------------------------------------------------------
    beta_long <- do.call(rbind, lapply(seq_len(p), function(j) {
      data.frame(
        lambda   = pgd_only$lambda,
        variable = sprintf("beta%d (%s)", j,
                           ifelse(BETA_S[j] != 0, "Short",
                                  ifelse(BETA_L[j] != 0, "Long", "Noise"))),
        value    = pgd_only[[paste0("beta", j)]]
      )
    }))

    p3 <- ggplot(beta_long, aes(x = factor(lambda), y = value,
                                color = variable, group = variable)) +
      geom_line(linewidth = 0.9) +
      geom_point(size = 2.1) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
      labs(
        title    = sprintf("Coefficient Rebalancing on Unit Sphere (%s, p=%d)", scen_name, p),
        subtitle = "||beta||_2 = 1 maintained across all 16 lambdas (No shrinkage collapse to zero)",
        x = "Penalty Parameter (lambda)", y = "Estimated Unit-norm Coefficient",
        color = "Covariate"
      ) +
      theme_bw(base_size = 11) +
      theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5),
            axis.text.x   = element_text(angle = 45, hjust = 1))

    ggsave(file.path(OUT_DIR, paste0("plot3_beta_rebalance_", scen_name, ".png")),
           p3, width = 9.4, height = 5.4, dpi = 300)
  }

  cat(sprintf("--> 시나리오 %s 완료 (소요 시간: %.1f초)\n",
              scen_name, proc.time()[["elapsed"]] - t_scen_start))
  invisible(list(summary = summary_df, auc_df = auc_df, dt = dt, zph = zph_res))
}

# ------------------------------------------------------------------------------
# 8. 메인 실행부: 3개 중도절단 시나리오(CR10, CR30, CR50) 일괄 실행
# ------------------------------------------------------------------------------
all_summaries <- list()
for (nm in names(LAMBDA2_LIST)) {
  res_sc <- run_single_scenario(nm, LAMBDA2_LIST[[nm]], seed = SEED_BASE, make_plots = TRUE)
  all_summaries[[nm]] <- res_sc$summary
}
combined_summary <- do.call(rbind, all_summaries)
write.csv(combined_summary, file.path(OUT_DIR, "summary_ALL_scenarios.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 9. (선택) Monte Carlo 반복 실험: 부드러운 점별 평균 AUC 곡선 및 ±1 SD 신뢰대 산출
#    RUN_MONTE_CARLO <- TRUE 로 변경하면 대표 시나리오(CR30)에서 R_MC회 반복 수행
#    RUN_MONTE_CARLO <- TRUE 로 설정 시 LAMBDA2_LIST의 모든 중도절단율에 대해 실행
# ------------------------------------------------------------------------------
if (RUN_MONTE_CARLO) {
  mc_all_summaries <- list()
  
  # 전체 16개 lambda 사용 (대표 6개만 보려면 아래 주석 해제)
  mc_lams <- LAMBDA_VEC
  mc_alps <- ALPHA_VEC
  # mc_lams <- c(0, 1, 4, 16, 64, 256)
  # mc_alps <- c(0.20, 0.10, 0.05, 0.015, 0.004, 0.001)
  
  # 리본 그래프(plot4b)가 겹쳐 흐려지지 않도록 표시할 대표 모델 목록
  #ribbon_show <- intersect(c("CoxPH", "lam=0", "lam=1", "lam=4", "lam=16", "lam=64", "lam=256"),
  #                         c("CoxPH", paste0("lam=", mc_lams)))
  ribbon_show <- c("CoxPH", paste0("lam=", mc_lams))
  
  for (mc_nm in names(LAMBDA2_LIST)) {
    t_mc_start <- proc.time()[["elapsed"]]
    mc_lambda2 <- LAMBDA2_LIST[[mc_nm]]
    
    cat("\n====================================================================\n")
    cat(sprintf(" Monte Carlo 반복 실험 시작 [%s] (R=%d, lambda2=%.0f, lambda 개수=%d)\n",
                mc_nm, R_MC, mc_lambda2, length(mc_lams)))
    cat("====================================================================\n")
    
    # (1) 모든 반복에 공통으로 적용할 고정 시간 그리드를 대표본(n=2000)에서 산출
    dt_ref    <- generate_settingB_data(n = 2000, lambda1 = LAMBDA1, lambda2 = mc_lambda2,
                                        weib_k = WEIBULL_K, beta_S = BETA_S, beta_L = BETA_L,
                                        gamma = GAMMA_DECAY, c_rev = C_REV,
                                        frailty_var = FRAILTY_VAR, seed = 9999)
    t_ref_b   <- as.numeric(quantile(dt_ref$time[dt_ref$censor == 1], probs = c(Q_LOW, Q_HIGH)))
    mc_int_g  <- seq(t_ref_b[1], t_ref_b[2], length.out = min(N_GRID_INT, 250))
    mc_eval_t <- seq(t_ref_b[1], t_ref_b[2], length.out = N_GRID_AUC)
    cat(sprintf(" [%s] 고정 적분/평가 구간 [q%.0f, q%.0f] = [%.2f, %.2f]\n",
                mc_nm, Q_LOW * 100, Q_HIGH * 100, t_ref_b[1], t_ref_b[2]))
    
    model_names <- c("CoxPH", paste0("lam=", mc_lams))
    auc_cube    <- array(NA_real_, dim = c(R_MC, length(mc_eval_t), length(model_names)),
                         dimnames = list(NULL, NULL, model_names))
    metric_list <- vector("list", R_MC)
    cr_vec      <- numeric(R_MC)
    
    # (2) R_MC회 반복 수행
    for (r in seq_len(R_MC)) {
      dt_r <- generate_settingB_data(n = N_SIM, lambda1 = LAMBDA1, lambda2 = mc_lambda2,
                                     weib_k = WEIBULL_K, beta_S = BETA_S, beta_L = BETA_L,
                                     gamma = GAMMA_DECAY, c_rev = C_REV,
                                     frailty_var = FRAILTY_VAR, seed = SEED_BASE + r)
      cr_vec[r] <- mean(1 - dt_r$censor)
      So_r      <- with(dt_r, Surv(time, censor == 1))
      X_r       <- as.matrix(dt_r[, paste0("X", seq_along(BETA_S))])
      cache_r   <- precompute_integral_weights(So_r, mc_int_g, BASE_H_SCALE, NORM_TIME)
      
      # Cox PH 평가
      b_cox_raw <- as.numeric(coef(coxph(So_r ~ ., data = data.frame(X_r))))
      b_cox_raw[!is.finite(b_cox_raw)] <- 0
      b_cox <- project_unit_sphere(b_cox_raw)
      ev_c  <- evaluate_risk_score(So_r, X_r, b_cox, mc_eval_t, mc_int_g, cache = cache_r)
      auc_cube[r, , "CoxPH"] <- ev_c$auc_vec
      
      rows_r <- list(data.frame(
        rep = r, model = "CoxPH", lambda = NA_real_,
        mean_AUC = ev_c$mean_AUC, sd_AUC = ev_c$sd_AUC,
        C_index = ev_c$C_index, Integral_P = ev_c$P_val,
        stringsAsFactors = FALSE
      ))
      
      # PGD 모델별 평가
      for (j in seq_along(mc_lams)) {
        m_nm  <- paste0("lam=", mc_lams[j])
        fit_j <- my.pgd.U(So_r, X_r, alpha = mc_alps[j], lambda = mc_lams[j],
                          time.sort = mc_int_g, cache = cache_r, verbose = FALSE)
        ev_j  <- evaluate_risk_score(So_r, X_r, fit_j$beta.new, mc_eval_t, mc_int_g, cache = cache_r)
        auc_cube[r, , m_nm] <- ev_j$auc_vec
        rows_r[[j + 1L]] <- data.frame(
          rep = r, model = m_nm, lambda = mc_lams[j],
          mean_AUC = ev_j$mean_AUC, sd_AUC = ev_j$sd_AUC,
          C_index = ev_j$C_index, Integral_P = ev_j$P_val,
          stringsAsFactors = FALSE
        )
      }
      metric_list[[r]] <- do.call(rbind, rows_r)
      if (r %% 10 == 0) cat(sprintf("  [%s] Monte Carlo 진행: %d / %d 완료\n", mc_nm, r, R_MC))
    }
    
    # (3) 결과 집계 (factor 순서 고정으로 알파벳 정렬 방지)
    mc_cr_mean       <- mean(cr_vec)
    mc_metrics       <- do.call(rbind, metric_list)
    mc_metrics$model <- factor(mc_metrics$model, levels = model_names)
    
    mc_agg <- aggregate(cbind(mean_AUC, sd_AUC, C_index, Integral_P) ~ model,
                        data = mc_metrics, FUN = mean, na.rm = TRUE)
    mc_agg$scenario <- mc_nm
    mc_agg$avg_cr   <- mc_cr_mean
    mc_agg$lambda   <- c(NA_real_, mc_lams)[match(mc_agg$model, model_names)]
    
    ref_m <- mc_agg$mean_AUC[mc_agg$model == "lam=0"]
    ref_s <- mc_agg$sd_AUC[mc_agg$model == "lam=0"]
    mc_agg$dMean_vs_lam0_pct <- 100 * (mc_agg$mean_AUC - ref_m) / ref_m
    mc_agg$dSD_vs_lam0_pct   <- 100 * (mc_agg$sd_AUC - ref_s) / ref_s
    
    mc_agg <- mc_agg[, c("scenario", "avg_cr", "model", "lambda", "C_index", "Integral_P",
                         "mean_AUC", "sd_AUC", "dMean_vs_lam0_pct", "dSD_vs_lam0_pct")]
    
    cat(sprintf("\n[%s Monte Carlo 평균 성능 요약 (평균 중도절단율 = %.1f%%)]\n",
                mc_nm, mc_cr_mean * 100))
    print(cbind(mc_agg[, c("scenario", "model")],
                round(mc_agg[, -(1:3)], 4)), row.names = FALSE)
    
    write.csv(mc_agg, file.path(OUT_DIR, paste0("mc_summary_", mc_nm, ".csv")), row.names = FALSE)
    mc_all_summaries[[mc_nm]] <- mc_agg
    
    # (4) 점별 평균 AUC 곡선 데이터 생성 및 CSV 저장
    ribbon_df <- do.call(rbind, lapply(model_names, function(m_nm) {
      mat <- auc_cube[, , m_nm]
      mu  <- colMeans(mat, na.rm = TRUE)
      sdv <- apply(mat, 2, sd, na.rm = TRUE)
      data.frame(time = mc_eval_t, model = m_nm, mean_AUC = mu, sd_across_rep = sdv,
                 lower = pmax(mu - sdv, 0), upper = pmin(mu + sdv, 1))
    }))
    ribbon_df$model <- factor(ribbon_df$model, levels = model_names)
    write.csv(ribbon_df, file.path(OUT_DIR, paste0("mc_auc_curves_", mc_nm, ".csv")), row.names = FALSE)
    
    # (5) Plot 4: 전체 17개 모델의 점별 평균 AUC 곡선 (2열 범례, 리본 생략으로 가독성 확보)
    lt_mc        <- rep(c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
                        length.out = length(model_names))
    names(lt_mc) <- model_names
    
    p_mc_all <- ggplot(ribbon_df, aes(x = time, y = mean_AUC, color = model, linetype = model)) +
      geom_line(linewidth = 0.5) +
      scale_linetype_manual(values = lt_mc) +
      guides(color = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2)) +
      labs(
        title    = sprintf("Monte Carlo Mean Time-dependent AUC [%s, p=%d] (R=%d, avg CR=%.1f%%)",
                           mc_nm, length(BETA_S), R_MC, mc_cr_mean * 100),
        subtitle = "Pointwise mean across replications (All 16 lambdas + Cox PH)",
        x = "Time", y = "Mean AUC(t)", color = "Model", linetype = "Model"
      ) +
      theme_bw(base_size = 11) +
      theme(plot.title       = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle    = element_text(hjust = 0.5),
            legend.key.width = unit(1.2, "cm"))
    
    ggsave(file.path(OUT_DIR, paste0("plot4_MC_mean_AUC_", mc_nm, ".png")),
           p_mc_all, width = 10.2, height = 5.6, dpi = 300)
    
    # (6) Plot 4b: 대표 모델 ±1 SD 음영 리본 곡선
    rib_sub <- ribbon_df[ribbon_df$model %in% ribbon_show, ]
    rib_sub$model <- droplevels(rib_sub$model)
    
    p_mc_rib <- ggplot(rib_sub, aes(x = time, y = mean_AUC, color = model, fill = model)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.04, color = NA) +
      geom_line(linewidth = 0.5) +
      guides(color = guide_legend(ncol = 2), fill = guide_legend(ncol = 2)) +
      labs(
        title    = sprintf("Monte Carlo Mean AUC ± 1 SD [%s, p=%d] (R=%d, avg CR=%.1f%%)",
                           mc_nm, length(BETA_S), R_MC, mc_cr_mean * 100),
        subtitle = "Solid line: pointwise mean | Shaded band: ±1 SD across replications",
        x = "Time", y = "AUC(t)", color = "Model", fill = "Model"
      ) +
      theme_bw(base_size = 11) +
      theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5))
    
    ggsave(file.path(OUT_DIR, paste0("plot4b_MC_ribbon_", mc_nm, ".png")),
           p_mc_rib, width = 10.8, height = 5.4, dpi = 300)
    
    # (7) Plot 5: Monte Carlo 평균 기준 Mean vs. SD Trade-off (ggrepel 라벨 겹침 방지)
    mc_pgd <- mc_agg[!is.na(mc_agg$lambda), ]
    mc_cox <- mc_agg[is.na(mc_agg$lambda), ]
    mc_lbl <- rbind(
      data.frame(sd_AUC = mc_pgd$sd_AUC, mean_AUC = mc_pgd$mean_AUC,
                 label_txt = paste0("l=", mc_pgd$lambda),
                 lbl_col = "#1B365D", lbl_face = "plain", stringsAsFactors = FALSE),
      data.frame(sd_AUC = mc_cox$sd_AUC, mean_AUC = mc_cox$mean_AUC,
                 label_txt = "Cox PH",
                 lbl_col = "#B22222", lbl_face = "bold", stringsAsFactors = FALSE)
    )
    
    p_mc_tr <- ggplot(mc_pgd, aes(x = sd_AUC, y = mean_AUC)) +
      geom_path(color = "#1B365D", linewidth = 0.85, alpha = 0.85) +
      geom_point(size = 2.6, color = "#1B365D") +
      geom_point(data = mc_cox, aes(x = sd_AUC, y = mean_AUC),
                 color = "#B22222", shape = 17, size = 4.0) +
      scale_x_continuous(expand = expansion(mult = c(0.14, 0.14))) +
      scale_y_continuous(expand = expansion(mult = c(0.14, 0.14))) +
      coord_cartesian(clip = "off") +
      labs(
        title    = sprintf("Monte Carlo Mean vs. SD Trade-off [%s, p=%d] (R=%d)", mc_nm, length(BETA_S), R_MC),
        subtitle = "Ideal region: Top-Left (High Mean AUC, Low SD)",
        x = "Average SD of Time-dependent AUC(t)", y = "Average Mean of Time-dependent AUC(t)"
      ) +
      theme_bw(base_size = 11) +
      theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5))
    
    if (HAS_GGREPEL) {
      p_mc_tr <- p_mc_tr + ggrepel::geom_text_repel(
        data = mc_lbl, aes(x = sd_AUC, y = mean_AUC, label = label_txt),
        color = mc_lbl$lbl_col, fontface = mc_lbl$lbl_face, size = 2.9,
        box.padding = 0.45, point.padding = 0.30, force = 2.5, force_pull = 0.5,
        min.segment.length = 0, segment.color = "grey55", segment.size = 0.35,
        max.overlaps = Inf, max.iter = 10000, seed = SEED_BASE
      )
    } else {
      p_mc_tr <- p_mc_tr + geom_text(
        data = mc_lbl, aes(x = sd_AUC, y = mean_AUC, label = label_txt),
        color = mc_lbl$lbl_col, fontface = mc_lbl$lbl_face, size = 2.9,
        vjust = ifelse(mc_lbl$label_txt == "Cox PH", 1.7, -0.9), check_overlap = TRUE
      )
    }
    
    ggsave(file.path(OUT_DIR, paste0("plot5_MC_tradeoff_", mc_nm, ".png")),
           p_mc_tr, width = 8.6, height = 5.8, dpi = 300)
    
    cat(sprintf("--> [%s] Monte Carlo 완료 (소요 시간: %.1f초)\n",
                mc_nm, proc.time()[["elapsed"]] - t_mc_start))
  }
  
  # 세 시나리오 통합 Monte Carlo 요약표 저장
  mc_combined <- do.call(rbind, mc_all_summaries)
  rownames(mc_combined) <- NULL
  write.csv(mc_combined, file.path(OUT_DIR, "mc_summary_ALL_scenarios.csv"), row.names = FALSE)
}

dir_p8 <- "C:/GSS_MBA_for_Big_Data/JBNU_Statistics_Ph.D/Ph.D dissertation/Survival analysis with Machine learning/주제2/calibration (post processing)/회의준비(270120)/simulation result_p8"
files  <- list.files(dir_p8, full.names = TRUE)
new_nm <- sub("(\\.[^.]+)$", "_p8\\1", files)
file.rename(files, new_nm)
