# ==============================================================================
# [박사논문 모의실험 전체 실행 스크립트]
# 제목: Continuous Integral Approach 기반 Time-dependent AUC 분산 축소 모의실험
#       (Setting B: 단기 감쇠 + 장기 안정 혼합형 데이터 생성 & 단위 구면 투영 PGD)
#
# 기반 코드: Concordance index_33.R (확장 및 수치 안정화/벡터화 통합본)
# 작성 기준: R >= 4.0 (필수 패키지: survival, timeROC, ggplot2)
#
# [주요 개선 사항 (기존 Concordance index_33.R 대비)]
#   1. Setting B(단기 감쇠 + 장기 안정 혼합형, Non-PH) 데이터 생성기 탑재
#      -> 초기 AUC는 높고 시간이 지날수록 단조 감소하는 현실적 시나리오 구현
#   2. 단위 구면 투영 경사하강법(Projected Gradient Descent, PGD) 탑재
#      -> beta -> 0 으로의 퇴화(shrinkage collapse) 원천 차단 (||beta||_2 = 1)
#   3. 시간 정규화(t_norm in [0, 1]) 및 표본 산포 비례 대역폭(base_h_scale * sd(T))
#      -> 시간 스케일 변화에 불변하는 적분 패널티 및 수치 미분 안정성 확보
#   4. 수치 안정 Log-sigmoid (plogis / log1p) 및 행렬 벡터화 구현
#      -> exp() 오버플로우 방지 및 반복 연산 속도 약 100~1000배 향상
#   5. 표본 크기 확대(n=400), 안정적 분위수 평가 구간([q10, q85]),
#      Monte Carlo 반복 평균(선택)으로 부드러운 Time-dependent AUC 곡선 도출
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. 환경 초기화 및 필수 패키지 로드
# ------------------------------------------------------------------------------
rm(list = ls())
gc()

required_pkgs <- c("survival", "timeROC", "ggplot2")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("다음 필수 패키지가 설치되어 있지 않습니다: ", paste(missing_pkgs, collapse = ", "),
       "\ninstall.packages(c('", paste(missing_pkgs, collapse = "', '"), "')) 를 먼저 실행하세요.")
}

suppressPackageStartupMessages({
  library(survival)
  library(timeROC)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# 1. 실험 하이퍼파라미터 설정 (사용자 조정 영역)
# ------------------------------------------------------------------------------
OUT_DIR          <- "results_sim_settingB"   # 결과 CSV 및 그래프 저장 폴더
RUN_GRAD_CHECK   <- TRUE                     # 해석적 도함수 vs 유한차분 도함수 검증 여부
RUN_MONTE_CARLO  <- FALSE                    # TRUE로 변경 시 Monte Carlo 반복 실험 수행
R_MC             <- 50                       # Monte Carlo 반복 횟수 (RUN_MONTE_CARLO=TRUE 시)

# [Setting B 데이터 생성 파라미터]
# 모형: h(t | X) = lambda1 * exp( (X_S^T beta_S) * exp(-gamma * t) + X_L^T beta_L )
N_SIM            <- 400                      # 표본 크기 (기존 n=100 -> 400으로 확대하여 분산 노이즈 완화)
LAMBDA1          <- 0.01                     # 기저 위험률 (Exponential baseline hazard)
LAMBDA2_LIST     <- c(CR10 = 1000,           # 중도절단 ~10% (C ~ Uniform(0, 1000))
                      CR31 = 300,            # 중도절단 ~31% (C ~ Uniform(0, 300))
                      CR54 = 100)            # 중도절단 ~54% (C ~ Uniform(0, 100))
                                             # (참고: ~50% 목표 시 LAMBDA2 = 120 사용 가능)
BETA_S           <- c(2.0, 1.8, 0.0, 0.0, 0.0)   # 단기 감쇠 효과 계수 (X1, X2)
BETA_L           <- c(0.0, 0.0, 0.25, 0.40, 0.55)# 장기 안정 효과 계수 (X3, X4, X5)
GAMMA_DECAY      <- 0.025                    # 단기 효과 지수 감쇠 속도 (클수록 AUC 급감)
SEED_BASE        <- 1004                     # 재현성 시드 번호

# [Continuous Integral Approach 및 PGD 파라미터]
Q_LOW            <- 0.10                     # 적분 및 AUC 평가 하한 분위수 (사건 시간 기준)
Q_HIGH           <- 0.85                     # 적분 및 AUC 평가 상한 분위수 (사건 시간 기준)
N_GRID_INT       <- 60                       # 리만 수치 적분 그리드 점 개수 (M = N_GRID_INT - 1 구간)
N_GRID_AUC       <- 40                       # Time-dependent AUC 평가 시점 개수 (균등 분할)
BASE_H_SCALE     <- 1.5                      # 동적 대역폭 계수: h_0 = BASE_H_SCALE * sd(T_used)
NORM_TIME        <- TRUE                     # TRUE: 적분 구간 시간을 [0, 1]로 정규화 (시간 단위 불변)
USE_TANGENT_PROJ <- FALSE                    # TRUE: 리만 접공간 기울기 투영(Riemannian GD) 병행
USE_BACKTRACKING <- TRUE                     # TRUE: 목적함수 발산 방지용 간이 backtracking 탐색
MAX_ITER         <- 600                      # 최대 반복 횟수 (PGD는 통상 20~80회 내 수렴)
TOL_CONV         <- 1e-4                     # 수렴 기준: ||beta_new - beta_old||_2 < TOL_CONV

# penalty parameter lambda 및 매칭 learning rate alpha 설정
LAMBDA_VEC <- c(0, 0.05, 0.1, 0.5, 1, 2, 5, 10, 20, 50, 
                100, 200, 500, 1000)
ALPHA_VEC  <- c(0.20, 0.15, 0.15, 0.10, 0.10, 0.08, 0.05, 0.05, 0.02, 0.01,
                0.005, 0.002, 0.001, 0.0005)
stopifnot(length(LAMBDA_VEC) == length(ALPHA_VEC))

if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

# ------------------------------------------------------------------------------
# 2. 수치 안정 기본 함수 및 벡터화된 C-Index / Surrogate 함수
# ------------------------------------------------------------------------------

# 2-1. 수치 안정 로지스틱 시그모이드 sigma(x) = 1 / (1 + exp(-x))
#      plogis()는 C 레벨 구현으로 극단값(|x| > 700)에서도 오버플로우가 없음
sigmoid <- function(x) {
  plogis(x)
}

# 2-2. 이중 스무딩용 일반화 시그모이드 sigma_{h(t)}(u) = 1 / (1 + exp(-u / h(t)))
sigmoid_h <- function(u, h_t = 1.0) {
  plogis(u / h_t)
}

# 2-3. 수치 안정 로그-시그모이드 log(sigma(x)) = -log(1 + exp(-|x|)) + min(x, 0)
#      x가 -1000 수준이어도 log(0) = -Inf 대신 정확한 유한값 -1000 반환
log_sigmoid <- function(x) {
  -log1p(exp(-abs(x))) + pmin(x, 0)
}

# 2-4. 단위 구면 투영 연산자 Pi_{S^{p-1}}(v) = v / ||v||_2
project_unit_sphere <- function(v) {
  nrm <- sqrt(sum(v^2))
  if (!is.finite(nrm) || nrm < 1e-12) {
    warning("영벡터에 근접하여 투영을 수행할 수 없습니다. 기존 방향 유지 안전장치가 필요합니다.")
    return(v)
  }
  as.vector(v / nrm)
}

# 2-5. 전통적 Concordance Index C(beta) (벡터화, 동점 및 미정렬 데이터 안전 처리)
#      비교 가능 쌍(comparable pair): delta_i = 1 이고 T_j > T_i 인 모든 (i, j)
C_Index_beta <- function(So, beta, X) {
  T_obs  <- as.numeric(So[, 1])
  status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  if (length(ev_idx) == 0) return(NA_real_)

  eta    <- as.numeric(X %*% beta)
  mask   <- outer(T_obs[ev_idx], T_obs, "<")          # TRUE iff T_j > T_i
  D_cnt  <- sum(mask)
  if (D_cnt == 0) return(NA_real_)

  d_eta  <- outer(eta[ev_idx], eta, "-")              # eta_i - eta_j
  # 동점(eta_i == eta_j)은 엄격 부등호 기준 0 처리 (기존 코드 정의 유지)
  sum((d_eta > 0) & mask) / D_cnt
}

# 2-6. 시점 t에서의 Time-dependent Concordance Index C_t(beta) (벡터화)
C_Index_t_beta <- function(So, beta, X, t) {
  if (is.na(t)) return(NA_real_)
  T_obs  <- as.numeric(So[, 1])
  status <- as.numeric(So[, 2])
  idx_i  <- which((status == 1) & (T_obs <= t))
  idx_j  <- which(T_obs > t)
  if (length(idx_i) == 0 || length(idx_j) == 0) return(NA_real_)

  eta   <- as.numeric(X %*% beta)
  d_eta <- outer(eta[idx_i], eta[idx_j], "-")
  mean(d_eta > 0)
}

# 2-7. Log-sigmoid 하한 기반 Surrogate C-index C_tilde(beta) (벡터화)
#      S_{ij}(beta) = 1 + log(sigma(beta^T (x_i - x_j))) / log(2)
C_tilde_beta <- function(So, beta, X) {
  T_obs  <- as.numeric(So[, 1])
  status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  if (length(ev_idx) == 0) return(NA_real_)

  eta    <- as.numeric(X %*% beta)
  mask   <- outer(T_obs[ev_idx], T_obs, "<")          # TRUE iff T_j > T_i
  D_cnt  <- sum(mask)
  if (D_cnt == 0) return(NA_real_)

  d_eta  <- outer(eta[ev_idx], eta, "-")
  S_mat  <- 1 + log_sigmoid(d_eta) / log(2)
  sum(S_mat * mask) / D_cnt
}

# 2-8. 시점 t에서의 Time-dependent Surrogate C-index C_tilde_t(beta) (벡터화)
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

# 2-9. Surrogate C-index 도함수 d C_tilde(beta) / d beta (벡터화)
#      공식: -1 / (D * log 2) * sum_{T_j > T_i} delta_i * (x_j - x_i) * sigma(eta_j - eta_i)
#      행렬 트릭: sum_{i,j} M_{ij} (x_j - x_i) = (colSums(M))^T X - (rowSums(M))^T X_ev
der_C_tilde_beta <- function(So, beta, X) {
  T_obs  <- as.numeric(So[, 1])
  status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  X_ev   <- X[ev_idx, , drop = FALSE]
  p      <- ncol(X)
  if (length(ev_idx) == 0) return(rep(0, p))

  eta     <- as.numeric(X %*% beta)
  mask    <- outer(T_obs[ev_idx], T_obs, "<") * 1.0   # n_e x n
  D_cnt   <- sum(mask)
  if (D_cnt == 0) return(rep(0, p))

  d_eta   <- outer(eta[ev_idx], eta, "-")             # eta_i - eta_j
  M       <- mask * sigmoid(-d_eta)                   # mask * sigma(eta_j - eta_i)
  term_x  <- as.vector(crossprod(colSums(M), X) - crossprod(rowSums(M), X_ev))
  -term_x / (D_cnt * log(2))
}

# ------------------------------------------------------------------------------
# 3. Continuous Integral Approach 핵심 함수 (벡터화 + 시간 정규화 + 동적 대역폭)
# ------------------------------------------------------------------------------

# 3-1. 특정 시점 t에서의 위험집합 크기 D*(t) = (# event <= t) * (# at risk > t)
get_risk_set_size <- function(T_used, status, t) {
  n_i <- sum((status == 1) & (T_used <= t))
  n_j <- sum(T_used > t)
  max(n_i * n_j, 1)
}

# 3-2. 동적 대역폭 h(t) = max(base_h / sqrt(D*(t)), 1e-4)
#      base_h는 T_used의 표준편차에 비례하도록 설정(base_h_scale * sd(T_used))하여
#      시간 축 스케일과 스무딩 폭의 불일치를 방지함
get_adaptive_h <- function(T_used, status, t, base_h) {
  d_star <- get_risk_set_size(T_used, status, t)
  max(base_h / sqrt(d_star), 1e-4)
}

# 3-3. 시간 축 정규화 보조 함수
#      normalize_time = TRUE 일 때 t_norm = (t - t_min) / (t_max - t_min) in [0, 1]
#      -> 적분 패널티 P(beta)가 관측 시간 단위(일/월/년)에 무관해짐
prepare_time_scale <- function(T_obs, time.sort, normalize_time = TRUE) {
  if (!normalize_time || length(time.sort) < 2) {
    return(list(T_used = T_obs, grid_used = time.sort, t_scale = 1.0))
  }
  t0 <- time.sort[1]
  t1 <- time.sort[length(time.sort)]
  t_range <- max(t1 - t0, 1e-8)
  list(
    T_used    = (T_obs - t0) / t_range,
    grid_used = (time.sort - t0) / t_range,
    t_scale   = t_range
  )
}

# 3-4. 적분 패널티 P(beta)와 그 편미분 grad_beta P(beta) 동시 계산 (고속 단일 패스)
#      수식:
#        P(beta) ≈ sum_{m=1}^M dt_m * {C'_{t_mid, h(t_mid)}(beta)}^2
#        grad_beta P(beta) ≈ 2 * sum_{m=1}^M dt_m * C'_{t_mid} *
#                            [ (sum W'_ij * grad S_ij)/D - D'*(sum W_ij * grad S_ij)/D^2 ]
compute_penalty_and_grad <- function(So, beta, X, time.sort,
                                     base_h_scale = 1.5,
                                     normalize_time = TRUE,
                                     need_grad = TRUE) {
  p      <- ncol(X)
  n_time <- length(time.sort)
  if (n_time < 2) {
    return(list(P_val = 0, grad_P = rep(0, p)))
  }

  T_obs  <- as.numeric(So[, 1])
  status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  if (length(ev_idx) == 0) {
    return(list(P_val = 0, grad_P = rep(0, p)))
  }

  # 시간 축 정규화 및 표본 산포 비례 base_h 계산
  ts       <- prepare_time_scale(T_obs, time.sort, normalize_time = normalize_time)
  T_used   <- ts$T_used
  grid_u   <- ts$grid_used
  T_ev_u   <- T_used[ev_idx]
  X_ev     <- X[ev_idx, , drop = FALSE]
  base_h   <- base_h_scale * sd(T_used)

  # 루프 외부에서 beta 의존 행렬 1회 사전 계산 (속도 최적화의 핵심)
  log2_val <- log(2)
  eta      <- as.numeric(X %*% beta)
  d_eta    <- outer(eta[ev_idx], eta, "-")         # n_e x n : eta_i - eta_j
  S_mat    <- 1 + log_sigmoid(d_eta) / log2_val    # S_{ij}(beta)
  sig_neg  <- sigmoid(-d_eta)                      # sigma(eta_j - eta_i)

  P_val    <- 0
  grad_P   <- rep(0, p)

  for (m in seq_len(n_time - 1)) {
    dt_m  <- grid_u[m + 1] - grid_u[m]
    t_mid <- 0.5 * (grid_u[m] + grid_u[m + 1])     # 리만 중점 근사
    h_t   <- get_adaptive_h(T_used, status, t_mid, base_h)

    # 이중 스무딩 가중치 행렬 W_{ij}(t_mid) 및 시간 미분 W'_{ij}(t_mid)
    # (status[ev_idx] == 1 이므로 delta_i^2 = delta_i = 1)
    sig_ti <- sigmoid_h(t_mid - T_ev_u, h_t)       # 길이 n_e
    sig_tj <- sigmoid_h(T_used - t_mid, h_t)       # 길이 n

    W_mat  <- tcrossprod(sig_ti, sig_tj)           # n_e x n : sig_ti[i] * sig_tj[j]
    D_val  <- sum(W_mat)
    if (D_val < 1e-12) next

    # W'_{ij}(t) = (1/h_t) * W_{ij}(t) * (sigma_h(T_j - t) - sigma_h(t - T_i))
    diff_sig <- outer(sig_ti, sig_tj, function(a, b) b - a)
    Wp_mat   <- (W_mat / h_t) * diff_sig

    N_val    <- sum(W_mat * S_mat)
    D_prime  <- sum(Wp_mat)
    N_prime  <- sum(Wp_mat * S_mat)

    # 몫의 미분법: C'_{t, h(t)}(beta) = (N' D - N D') / D^2
    c_prime  <- (N_prime * D_val - N_val * D_prime) / (D_val^2)
    P_val    <- P_val + dt_m * (c_prime^2)

    if (need_grad && abs(c_prime) >= 1e-12) {
      # grad_S_ij = -(1/log2) * sigma(eta_j - eta_i) * (x_j - x_i)
      M1 <- Wp_mat * sig_neg
      M2 <- W_mat  * sig_neg
      t1 <- -as.vector(crossprod(colSums(M1), X) - crossprod(rowSums(M1), X_ev)) / (log2_val * D_val)
      t2 <- -as.vector(crossprod(colSums(M2), X) - crossprod(rowSums(M2), X_ev)) / (log2_val * (D_val^2))
      bracket <- t1 - D_prime * t2
      grad_P  <- grad_P + 2 * dt_m * c_prime * bracket
    }
  }

  list(P_val = P_val, grad_P = grad_P)
}

# 3-5. 기존 코드 호환용 래퍼 함수들
sum_C_tilde_t_beta <- function(So, beta, X, time.sort,
                               base_h_scale = BASE_H_SCALE,
                               normalize_time = NORM_TIME) {
  compute_penalty_and_grad(So, beta, X, time.sort,
                           base_h_scale = base_h_scale,
                           normalize_time = normalize_time,
                           need_grad = FALSE)$P_val
}

sum_der_C_tilde_t_beta <- function(So, beta, X, time.sort,
                                   base_h_scale = BASE_H_SCALE,
                                   normalize_time = NORM_TIME) {
  compute_penalty_and_grad(So, beta, X, time.sort,
                           base_h_scale = base_h_scale,
                           normalize_time = normalize_time,
                           need_grad = TRUE)$grad_P
}

U_beta <- function(So, beta, X, lambda, time.sort,
                   base_h_scale = BASE_H_SCALE,
                   normalize_time = NORM_TIME) {
  -C_tilde_beta(So, beta, X) +
    lambda * sum_C_tilde_t_beta(So, beta, X, time.sort,
                                base_h_scale = base_h_scale,
                                normalize_time = normalize_time)
}

der_U_beta <- function(So, beta, X, lambda, time.sort,
                       base_h_scale = BASE_H_SCALE,
                       normalize_time = NORM_TIME) {
  -der_C_tilde_beta(So, beta, X) +
    lambda * sum_der_C_tilde_t_beta(So, beta, X, time.sort,
                                    base_h_scale = base_h_scale,
                                    normalize_time = normalize_time)
}

# ------------------------------------------------------------------------------
# 4. 해석적 도함수 vs 중앙 유한차분(Finite Difference) 검증 함수
# ------------------------------------------------------------------------------
check_gradient_fd <- function(So, X, time.sort, base_h_scale = 1.5,
                              normalize_time = TRUE, eps = 1e-6) {
  p <- ncol(X)
  beta_test <- project_unit_sphere(seq(1, p) - mean(seq(1, p)) + 0.3)

  # (1) C_tilde 도함수 검증
  g_c_ana <- der_C_tilde_beta(So, beta_test, X)
  g_c_num <- numeric(p)
  for (k in seq_len(p)) {
    e_k <- numeric(p); e_k[k] <- eps
    g_c_num[k] <- (C_tilde_beta(So, beta_test + e_k, X) -
                     C_tilde_beta(So, beta_test - e_k, X)) / (2 * eps)
  }
  err_c <- max(abs(g_c_ana - g_c_num))

  # (2) 적분 패널티 P 도함수 검증
  pg      <- compute_penalty_and_grad(So, beta_test, X, time.sort,
                                      base_h_scale = base_h_scale,
                                      normalize_time = normalize_time,
                                      need_grad = TRUE)
  g_p_ana <- pg$grad_P
  g_p_num <- numeric(p)
  for (k in seq_len(p)) {
    e_k <- numeric(p); e_k[k] <- eps
    p_plus  <- sum_C_tilde_t_beta(So, beta_test + e_k, X, time.sort, base_h_scale, normalize_time)
    p_minus <- sum_C_tilde_t_beta(So, beta_test - e_k, X, time.sort, base_h_scale, normalize_time)
    g_p_num[k] <- (p_plus - p_minus) / (2 * eps)
  }
  err_p <- max(abs(g_p_ana - g_p_num))

  cat(sprintf("[Gradient Check] d(C_tilde)/dbeta max abs error = %.3e\n", err_c))
  cat(sprintf("[Gradient Check] d(Penalty)/dbeta max abs error = %.3e\n", err_p))
  invisible(list(err_c_tilde = err_c, err_penalty = err_p))
}

# ------------------------------------------------------------------------------
# 5. 단위 구면 투영 경사하강법 (Projected Gradient Descent, PGD)
# ------------------------------------------------------------------------------

# 5-1. 전체 배치 PGD (기존 my.gradient.descent.U 업그레이드 버전)
my.pgd.U <- function(So, X, alpha = 0.05, lambda = 1.0, time.sort,
                     base_h_scale = BASE_H_SCALE,
                     normalize_time = NORM_TIME,
                     use_tangent_proj = USE_TANGENT_PROJ,
                     use_backtracking = USE_BACKTRACKING,
                     max_iter = MAX_ITER,
                     tol = TOL_CONV,
                     beta_init = NULL,
                     verbose = FALSE) {
  X <- as.matrix(X)
  p <- ncol(X)

  # 초기값 설정 및 단위 구면 정규화 (||beta^(0)||_2 = 1)
  if (is.null(beta_init)) {
    beta_old <- project_unit_sphere(rep(1, p))
  } else {
    beta_old <- project_unit_sphere(beta_init)
  }

  # 이력 기록 벡터 (최대 길이 사전 할당)
  hist_diff <- numeric(max_iter)
  hist_U    <- numeric(max_iter)
  hist_C    <- numeric(max_iter)
  hist_Ct   <- numeric(max_iter)
  hist_P    <- numeric(max_iter)
  n_iter    <- 0L

  for (iter in seq_len(max_iter)) {
    n_iter <- iter

    # 1) 현재 목적함수 및 도함수 계산 (단일 패스로 고속 처리)
    c_tilde_old <- C_tilde_beta(So, beta_old, X)
    g_c_tilde   <- der_C_tilde_beta(So, beta_old, X)
    pg_old      <- compute_penalty_and_grad(So, beta_old, X, time.sort,
                                            base_h_scale = base_h_scale,
                                            normalize_time = normalize_time,
                                            need_grad = TRUE)
    U_old       <- -c_tilde_old + lambda * pg_old$P_val
    grad_U      <- -g_c_tilde + lambda * pg_old$grad_P

    # 2) (선택) 리만 접공간 투영: g_R = g - (beta^T g) * beta
    if (use_tangent_proj) {
      grad_U <- grad_U - sum(beta_old * grad_U) * beta_old
    }

    # 3) 경사하강 업데이트 + 단위 구면 투영 (backtracking 선택 적용)
    step <- alpha
    beta_cand <- project_unit_sphere(beta_old - step * grad_U)
    if (use_backtracking) {
      bt_ok <- FALSE
      for (bt in seq_len(10)) {
        U_cand <- -C_tilde_beta(So, beta_cand, X) +
          lambda * sum_C_tilde_t_beta(So, beta_cand, X, time.sort,
                                      base_h_scale = base_h_scale,
                                      normalize_time = normalize_time)
        if (is.finite(U_cand) && U_cand <= U_old + 1e-10) {
          bt_ok <- TRUE
          break
        }
        step <- step * 0.5
        beta_cand <- project_unit_sphere(beta_old - step * grad_U)
      }
      if (!bt_ok) {
        # 감소 방향을 찾지 못하면 현재 구면 상 정류점 근처로 판단하고 종료
        beta_new <- beta_old
        U_new    <- U_old
      } else {
        beta_new <- beta_cand
        U_new    <- U_cand
      }
    } else {
      beta_new <- beta_cand
      U_new    <- -C_tilde_beta(So, beta_new, X) +
        lambda * sum_C_tilde_t_beta(So, beta_new, X, time.sort,
                                    base_h_scale = base_h_scale,
                                    normalize_time = normalize_time)
    }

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
      cat(sprintf("  iter=%3d | step=%.4f | diff=%.3e | U=%.5f | C=%.4f | C_tilde=%.4f | P=%.5f\n",
                  iter, step, diff, U_new, hist_C[iter], hist_Ct[iter], hist_P[iter]))
    }

    beta_old <- beta_new
    if (diff < tol) break
  }

  final_P <- sum_C_tilde_t_beta(So, beta_old, X, time.sort,
                                base_h_scale = base_h_scale,
                                normalize_time = normalize_time)
  final_C  <- C_Index_beta(So, beta_old, X)
  final_Ct <- C_tilde_beta(So, beta_old, X)

  list(
    beta.new      = as.vector(beta_old),
    norm_beta     = sqrt(sum(beta_old^2)),
    n_iter        = n_iter,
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

# 5-2. 미니배치 PGD (대규모 데이터용 확장 함수, 기존 my.mini.gradient.U 대응)
my.mini.pgd.U <- function(So, X, alpha = 0.05, lambda = 1.0, k = 5, time.sort,
                          base_h_scale = BASE_H_SCALE,
                          normalize_time = NORM_TIME,
                          max_iter = 300, tol = TOL_CONV, verbose = FALSE) {
  X <- as.matrix(X)
  n <- nrow(X)
  p <- ncol(X)
  beta_old <- project_unit_sphere(rep(1, p))
  hist_diff <- numeric(max_iter)

  for (iter in seq_len(max_iter)) {
    idx <- sample.int(n, n, replace = FALSE)
    grad_sum <- rep(0, p)
    valid_b  <- 0L

    for (j in 0:(k - 1)) {
      b_idx <- idx[((seq_len(n) - 1L) %% k) == j]
      if (sum(So[b_idx, 2] == 1) < 2) next
      grad_sum <- grad_sum + der_U_beta(So[b_idx, , drop = FALSE], beta_old,
                                        X[b_idx, , drop = FALSE], lambda, time.sort,
                                        base_h_scale = base_h_scale,
                                        normalize_time = normalize_time)
      valid_b <- valid_b + 1L
    }
    if (valid_b == 0L) stop("유효 사건이 충분한 배치가 없습니다. 배치 수 k를 줄이세요.")

    mean_grad <- grad_sum / valid_b
    beta_new  <- project_unit_sphere(beta_old - alpha * mean_grad)
    diff      <- sqrt(sum((beta_new - beta_old)^2))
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
# 6. Setting B (단기 감쇠 + 장기 안정 혼합형) 데이터 생성기
# ------------------------------------------------------------------------------

# 6-1. 16-점 Gauss-Legendre 구적법 노드 및 가중치 산출 (Golub-Welsch, base R 전용)
gauss_legendre_rule <- function(n_pts = 16) {
  k <- seq_len(n_pts - 1)
  off_diag <- k / sqrt(4 * k^2 - 1)
  J <- diag(0, n_pts)
  J[cbind(k, k + 1)] <- off_diag
  J[cbind(k + 1, k)] <- off_diag
  eg <- eigen(J, symmetric = TRUE)
  ord <- order(eg$values)
  list(nodes = eg$values[ord], weights = 2 * (eg$vectors[1, ord]^2))
}
GL16 <- gauss_legendre_rule(16)

# 6-2. Setting B 누적위험함수 H(t | X_i) = int_0^t lambda1 * exp(eta_S*exp(-gamma*s) + eta_L) ds
H_settingB_scalar <- function(t, eta_S, eta_L, lambda1, gamma) {
  if (t <= 0) return(0)
  s_pts <- 0.5 * t * (GL16$nodes + 1)
  h_val <- lambda1 * exp(eta_S * exp(-gamma * s_pts) + eta_L)
  0.5 * t * sum(GL16$weights * h_val)
}

# 6-3. 역변환 표집(Inverse Transform Sampling) 기반 생존 데이터 생성
generate_settingB_data <- function(n = N_SIM, lambda1 = LAMBDA1, lambda2 = 300,
                                   beta_S = BETA_S, beta_L = BETA_L,
                                   gamma = GAMMA_DECAY, seed = SEED_BASE) {
  set.seed(seed)
  p  <- length(beta_S)
  stopifnot(length(beta_L) == p)

  X  <- matrix(rnorm(n * p, mean = 0, sd = 1), nrow = n, ncol = p)
  colnames(X) <- paste0("X", seq_len(p))
  U1 <- runif(n)
  C  <- runif(n, min = 0, max = lambda2) # 비정보적 균등 중도절단 C ~ Uniform(0, lambda2)

  # t_cut 이후에는 exp(-gamma * t) < exp(-20) ≈ 2.06e-9 이므로 해석적 정확 해로 분기
  t_cut <- 20 / gamma
  Y     <- numeric(n)

  for (i in seq_len(n)) {
    eta_S    <- sum(X[i, ] * beta_S)
    eta_L    <- sum(X[i, ] * beta_L)
    target_H <- -log(U1[i])
    H_cut    <- H_settingB_scalar(t_cut, eta_S, eta_L, lambda1, gamma)

    if (target_H >= H_cut) {
      # 구간 [t_cut, inf)에서는 위험률이 lambda1 * exp(eta_L)로 상수
      Y[i] <- t_cut + (target_H - H_cut) / (lambda1 * exp(eta_L))
    } else {
      Y[i] <- uniroot(
        function(t) H_settingB_scalar(t, eta_S, eta_L, lambda1, gamma) - target_H,
        interval = c(0, t_cut),
        tol = 1e-6
      )$root
    }
  }

  time_obs <- pmin(Y, C)
  censor   <- as.integer(Y <= C)   # 1 = Event, 0 = Censored

  dt <- data.frame(X, Y = Y, C = C, time = time_obs, censor = censor)
  dt <- dt[order(dt$time), ]
  rownames(dt) <- NULL
  dt
}

# ------------------------------------------------------------------------------
# 7. Time-dependent AUC 평가 및 결과 정리 보조 함수
# ------------------------------------------------------------------------------
evaluate_risk_score <- function(So, X, beta, eval_times, time_grid_int,
                                base_h_scale = BASE_H_SCALE,
                                normalize_time = NORM_TIME) {
  # AUC는 단조증가 변환에 불변하므로 exp(eta) 대신 선형 예측자 eta 사용 (오버플로우 방지)
  marker <- as.numeric(X %*% beta)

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

  # 단조 감소 여부 점검용 단순 선형 기울기 (음수면 전반적으로 감소 추세)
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
                                   normalize_time = normalize_time),
    mean_AUC  = mean(auc_vec[ok]),
    sd_AUC    = sd(auc_vec[ok]),
    auc_start = if (any(ok)) auc_vec[which(ok)[1]] else NA_real_,
    auc_end   = if (any(ok)) auc_vec[tail(which(ok), 1)] else NA_real_,
    slope_AUC = slope_auc
  )
}

# 단일 시나리오(주어진 lambda2) 전체 실행 함수
run_single_scenario <- function(scen_name, lambda2, seed = SEED_BASE, make_plots = TRUE) {
  cat("\n====================================================================\n")
  cat(sprintf(" 시나리오: %s | n=%d | lambda1=%.3f | lambda2=%.0f | gamma=%.3f\n",
              scen_name, N_SIM, LAMBDA1, lambda2, GAMMA_DECAY))
  cat("====================================================================\n")

  dt <- generate_settingB_data(n = N_SIM, lambda1 = LAMBDA1, lambda2 = lambda2,
                               beta_S = BETA_S, beta_L = BETA_L,
                               gamma = GAMMA_DECAY, seed = seed)
  cr <- mean(1 - dt$censor)
  cat(sprintf("실제 관측 중도절단율(Censoring Rate) = %.3f (사건 수 = %d / %d)\n",
              cr, sum(dt$censor == 1), nrow(dt)))

  So <- with(dt, Surv(time, censor == 1))
  X  <- as.matrix(dt[, paste0("X", seq_along(BETA_S))])
  p  <- ncol(X)

  # 안정적 분위수 평가 구간 설정 (극단 꼬리 분산 폭발 방지)
  ev_times <- So[So[, 2] == 1, 1]
  t_bounds <- as.numeric(quantile(ev_times, probs = c(Q_LOW, Q_HIGH)))
  time_grid_int <- seq(from = t_bounds[1], to = t_bounds[2], length.out = N_GRID_INT)
  eval_times    <- seq(from = t_bounds[1], to = t_bounds[2], length.out = N_GRID_AUC)
  cat(sprintf("적분/평가 시간 구간 [q%.0f, q%.0f] = [%.2f, %.2f]\n",
              Q_LOW * 100, Q_HIGH * 100, t_bounds[1], t_bounds[2]))

  # (선택) 해석적 도함수 vs 유한차분 검증
  if (RUN_GRAD_CHECK && scen_name == names(LAMBDA2_LIST)[1]) {
    check_gradient_fd(So, X, time_grid_int,
                      base_h_scale = BASE_H_SCALE,
                      normalize_time = NORM_TIME)
  }

  # 비례위험 가정 진단 (Setting B에서는 X1, X2에서 유의한 PH 위반 기대)
  # 주의: coxph(So ~ X)처럼 행렬을 직접 전달하면 cox.zph가 X 전체를 1개 항으로 묶으므로
  #       data.frame + formula 형태로 적합해야 변수별 p-value를 개별 확인할 수 있음
  df_cox  <- data.frame(X)
  cox_fit <- coxph(So ~ ., data = df_cox)
  zph_res <- cox.zph(cox_fit)
  cat("\n[Cox PH 가정 검정 (Schoenfeld 잔차) - GLOBAL 및 변수별 p-value]\n")
  print(round(zph_res$table, 4))

  # Case 00: Cox PH (단위 구면 정규화 계수로 비교 통일)
  cox_coef <- as.numeric(coef(cox_fit)); cox_coef[!is.finite(cox_coef)] <- 0
  beta_cox_unit <- project_unit_sphere(cox_coef)
  ev_cox <- evaluate_risk_score(So, X, beta_cox_unit, eval_times, time_grid_int)

  n_cases <- length(LAMBDA_VEC) + 1L
  summary_rows <- vector("list", n_cases)
  auc_long_list <- vector("list", n_cases)

  # Cox 결과 저장
  summary_rows[[1]] <- data.frame(
    scenario = scen_name, cr = cr, case = "case00_CoxPH",
    lambda = NA_real_, alpha = NA_real_, iter = 0L,
    norm_beta = sqrt(sum(beta_cox_unit^2)),
    C_index = ev_cox$C_index, C_tilde = ev_cox$C_tilde,
    Integral_P = ev_cox$P_val,
    mean_AUC = ev_cox$mean_AUC, sd_AUC = ev_cox$sd_AUC,
    auc_start = ev_cox$auc_start, auc_end = ev_cox$auc_end,
    slope_AUC = ev_cox$slope_AUC,
    setNames(as.list(beta_cox_unit), paste0("beta", seq_len(p)))
  )
  auc_long_list[[1]] <- data.frame(time = ev_cox$times, case = "CoxPH", lambda = "CoxPH", AUC = ev_cox$auc_vec)

  # Case 01 ~ K: PGD + Continuous Integral Penalty
  cat("\n[PGD + Continuous Integral Penalty 실행 중...]\n")
  for (idx in seq_along(LAMBDA_VEC)) {
    lam <- LAMBDA_VEC[idx]
    alp <- ALPHA_VEC[idx]
    cname <- sprintf("case%02d_lam_%g", idx, lam)

    res <- my.pgd.U(So, X, alpha = alp, lambda = lam, time.sort = time_grid_int,
                    base_h_scale = BASE_H_SCALE, normalize_time = NORM_TIME,
                    use_tangent_proj = USE_TANGENT_PROJ,
                    use_backtracking = USE_BACKTRACKING,
                    max_iter = MAX_ITER, tol = TOL_CONV, verbose = FALSE)
    ev <- evaluate_risk_score(So, X, res$beta.new, eval_times, time_grid_int)

    summary_rows[[idx + 1L]] <- data.frame(
      scenario = scen_name, cr = cr, case = cname,
      lambda = lam, alpha = alp, iter = res$n_iter,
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

  # lambda=0 대비 평균 AUC 손실률 및 SD 감소율 계산
  ref_mean <- summary_df$mean_AUC[summary_df$case == "case01_lam_0"]
  ref_sd   <- summary_df$sd_AUC[summary_df$case == "case01_lam_0"]
  summary_df$dMean_vs_lam0_pct <- 100 * (summary_df$mean_AUC - ref_mean) / ref_mean
  summary_df$dSD_vs_lam0_pct   <- 100 * (summary_df$sd_AUC - ref_sd) / ref_sd

  cat("\n[시나리오 요약 테이블]\n")
  disp_cols <- c("case", "iter", "norm_beta", "C_index", "Integral_P",
                 "mean_AUC", "sd_AUC", "dMean_vs_lam0_pct", "dSD_vs_lam0_pct",
                 "auc_start", "auc_end", paste0("beta", seq_len(p)))
  print(cbind(summary_df[, "case", drop = FALSE],
              round(summary_df[, disp_cols[-1]], 4)), row.names = FALSE)

  # CSV 저장
  write.csv(summary_df, file.path(OUT_DIR, paste0("summary_", scen_name, ".csv")), row.names = FALSE)
  write.csv(auc_df,     file.path(OUT_DIR, paste0("auc_curves_", scen_name, ".csv")), row.names = FALSE)

  if (make_plots) {
    # Plot 1: 주요 lambda별 Time-dependent AUC 곡선
    sel_labels <- c("CoxPH", "lam=0", "lam=1", "lam=5", "lam=10", "lam=50")
    plot_auc   <- auc_df[auc_df$lambda %in% sel_labels & is.finite(auc_df$AUC), ]
    plot_auc$lambda <- factor(plot_auc$lambda, levels = sel_labels)

    p1 <- ggplot(plot_auc, aes(x = time, y = AUC, color = lambda, linetype = lambda)) +
      geom_line(linewidth = 0.95) +
      geom_point(size = 1.1, alpha = 0.7) +
      scale_y_continuous(limits = c(min(0.65, min(plot_auc$AUC) - 0.02),
                                    min(1.0,  max(plot_auc$AUC) + 0.02))) +
      labs(
        title    = sprintf("Time-dependent AUC under Setting B (%s, CR=%.1f%%)", scen_name, cr * 100),
        subtitle = sprintf("n=%d, gamma=%.3f, Unit-sphere PGD, Time-normalized Integral Penalty", N_SIM, GAMMA_DECAY),
        x = "Time", y = "Cumulative/Dynamic AUC(t)", color = "Model", linetype = "Model"
      ) +
      theme_bw(base_size = 11) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5))

    ggsave(file.path(OUT_DIR, paste0("plot1_AUC_curves_", scen_name, ".png")),
           p1, width = 8.5, height = 5.2, dpi = 300)

    # Plot 2: Mean AUC vs SD(AUC) Trade-off (파레토 프런티어 확인)
    pgd_only <- summary_df[!is.na(summary_df$lambda), ]
    cox_row  <- summary_df[is.na(summary_df$lambda), ]

    p2 <- ggplot(pgd_only, aes(x = sd_AUC, y = mean_AUC)) +
      geom_path(color = "#1B365D", linewidth = 0.9) +
      geom_point(size = 3, color = "#1B365D") +
      geom_text(aes(label = paste0("l=", lambda)), vjust = -0.9, size = 3.0) +
      geom_point(data = cox_row, aes(x = sd_AUC, y = mean_AUC),
                 color = "#B22222", shape = 17, size = 4) +
      geom_text(data = cox_row, aes(x = sd_AUC, y = mean_AUC, label = "Cox PH"),
                vjust = 1.6, color = "#B22222", size = 3.2, fontface = "bold") +
      labs(
        title    = sprintf("Mean vs. SD Trade-off of Time-dependent AUC (%s)", scen_name),
        subtitle = "Ideal region: Top-Left (High Mean AUC, Low SD)",
        x = "SD of Time-dependent AUC(t)", y = "Mean of Time-dependent AUC(t)"
      ) +
      theme_bw(base_size = 11) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5))

    ggsave(file.path(OUT_DIR, paste0("plot2_tradeoff_", scen_name, ".png")),
           p2, width = 7.5, height = 5.2, dpi = 300)

    # Plot 3: lambda 증가에 따른 회귀계수 방향 재조정 (단기 X1,X2 vs 장기 X3,X4,X5)
    beta_long <- do.call(rbind, lapply(seq_len(p), function(j) {
      data.frame(
        lambda   = pgd_only$lambda,
        variable = sprintf("beta%d (%s)", j, ifelse(j <= 2, "Short", "Long")),
        value    = pgd_only[[paste0("beta", j)]]
      )
    }))

    p3 <- ggplot(beta_long, aes(x = factor(lambda), y = value,
                                color = variable, group = variable)) +
      geom_line(linewidth = 0.9) +
      geom_point(size = 2.2) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
      labs(
        title    = sprintf("Coefficient Rebalancing on Unit Sphere (%s)", scen_name),
        subtitle = "||beta||_2 = 1 maintained (No shrinkage collapse to zero)",
        x = "Penalty Parameter (lambda)", y = "Estimated Unit-norm Coefficient",
        color = "Covariate"
      ) +
      theme_bw(base_size = 11) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5),
            axis.text.x = element_text(angle = 30, hjust = 1))

    ggsave(file.path(OUT_DIR, paste0("plot3_beta_rebalance_", scen_name, ".png")),
           p3, width = 8.5, height = 5.2, dpi = 300)
  }

  invisible(list(summary = summary_df, auc_df = auc_df, dt = dt, zph = zph_res))
}

# ------------------------------------------------------------------------------
# 8. 메인 실행부: 3개 중도절단 시나리오 실행
# ------------------------------------------------------------------------------
all_summaries <- list()
for (nm in names(LAMBDA2_LIST)) {
  res_sc <- run_single_scenario(nm, LAMBDA2_LIST[[nm]], seed = SEED_BASE, make_plots = TRUE)
  all_summaries[[nm]] <- res_sc$summary
}
combined_summary <- do.call(rbind, all_summaries)
write.csv(combined_summary, file.path(OUT_DIR, "summary_ALL_scenarios.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 9. (선택) Monte Carlo 반복 실험: 부드러운 평균 AUC 곡선 및 ±1 SD 신뢰대 산출
#    RUN_MONTE_CARLO <- TRUE 로 변경하면 실행됨 (R_MC = 50 권장)
# ------------------------------------------------------------------------------
if (RUN_MONTE_CARLO) {
  cat("\n====================================================================\n")
  cat(sprintf(" Monte Carlo 반복 실험 시작 (R=%d, 대표 시나리오: CR31, lambda2=300)\n", R_MC))
  cat("====================================================================\n")

  mc_lambda2 <- 300
  mc_lams    <- c(0, 1, 5, 10, 20)
  mc_alps    <- c(0.20, 0.10, 0.05, 0.05, 0.02)

  # 모든 반복에 공통으로 적용할 고정 평가 시간 그리드 산출
  dt_ref     <- generate_settingB_data(n = 2000, lambda1 = LAMBDA1, lambda2 = mc_lambda2,
                                       beta_S = BETA_S, beta_L = BETA_L,
                                       gamma = GAMMA_DECAY, seed = 9999)
  t_ref_b    <- as.numeric(quantile(dt_ref$time[dt_ref$censor == 1], probs = c(Q_LOW, Q_HIGH)))
  mc_int_g   <- seq(t_ref_b[1], t_ref_b[2], length.out = N_GRID_INT)
  mc_eval_t  <- seq(t_ref_b[1], t_ref_b[2], length.out = N_GRID_AUC)

  model_names <- c("CoxPH", paste0("lam=", mc_lams))
  auc_cube    <- array(NA_real_, dim = c(R_MC, length(mc_eval_t), length(model_names)),
                       dimnames = list(NULL, NULL, model_names))
  metric_list <- vector("list", R_MC)

  for (r in seq_len(R_MC)) {
    dt_r <- generate_settingB_data(n = N_SIM, lambda1 = LAMBDA1, lambda2 = mc_lambda2,
                                   beta_S = BETA_S, beta_L = BETA_L,
                                   gamma = GAMMA_DECAY, seed = SEED_BASE + r)
    So_r <- with(dt_r, Surv(time, censor == 1))
    X_r  <- as.matrix(dt_r[, paste0("X", seq_along(BETA_S))])

    b_cox_raw <- as.numeric(coef(coxph(So_r ~ ., data = data.frame(X_r)))); b_cox_raw[!is.finite(b_cox_raw)] <- 0
    b_cox <- project_unit_sphere(b_cox_raw)
    ev_c  <- evaluate_risk_score(So_r, X_r, b_cox, mc_eval_t, mc_int_g)
    auc_cube[r, , "CoxPH"] <- ev_c$auc_vec

    rows_r <- list(data.frame(rep = r, model = "CoxPH",
                              mean_AUC = ev_c$mean_AUC, sd_AUC = ev_c$sd_AUC,
                              C_index = ev_c$C_index))

    for (j in seq_along(mc_lams)) {
      m_nm <- paste0("lam=", mc_lams[j])
      fit_j <- my.pgd.U(So_r, X_r, alpha = mc_alps[j], lambda = mc_lams[j],
                        time.sort = mc_int_g, verbose = FALSE)
      ev_j <- evaluate_risk_score(So_r, X_r, fit_j$beta.new, mc_eval_t, mc_int_g)
      auc_cube[r, , m_nm] <- ev_j$auc_vec
      rows_r[[j + 1L]] <- data.frame(rep = r, model = m_nm,
                                     mean_AUC = ev_j$mean_AUC, sd_AUC = ev_j$sd_AUC,
                                     C_index = ev_j$C_index)
    }
    metric_list[[r]] <- do.call(rbind, rows_r)
    if (r %% 10 == 0) cat(sprintf("  Monte Carlo 진행: %d / %d 완료\n", r, R_MC))
  }

  mc_metrics <- do.call(rbind, metric_list)
  mc_agg <- aggregate(cbind(mean_AUC, sd_AUC, C_index) ~ model, data = mc_metrics, FUN = mean)
  cat("\n[Monte Carlo 평균 성능 요약]\n")
  print(mc_agg, row.names = FALSE)
  write.csv(mc_agg, file.path(OUT_DIR, "mc_summary_CR31.csv"), row.names = FALSE)

  # 평균 AUC 곡선 및 ±1 SD 리본 그래프 저장
  ribbon_df <- do.call(rbind, lapply(model_names, function(m_nm) {
    mat <- auc_cube[, , m_nm]
    mu  <- colMeans(mat, na.rm = TRUE)
    sdv <- apply(mat, 2, sd, na.rm = TRUE)
    data.frame(time = mc_eval_t, model = m_nm, mean_AUC = mu,
               lower = pmax(mu - sdv, 0), upper = pmin(mu + sdv, 1))
  }))
  ribbon_df$model <- factor(ribbon_df$model, levels = model_names)

  p_mc <- ggplot(ribbon_df, aes(x = time, y = mean_AUC, color = model, fill = model)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.12, color = NA) +
    geom_line(linewidth = 0.95) +
    labs(
      title    = sprintf("Monte Carlo Mean Time-dependent AUC (R=%d, Setting B, CR~31%%)", R_MC),
      subtitle = "Solid line: pointwise mean | Shaded band: ±1 SD across replications",
      x = "Time", y = "AUC(t)", color = "Model", fill = "Model"
    ) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5))

  ggsave(file.path(OUT_DIR, "plot4_MC_mean_AUC_CR31.png"),
         p_mc, width = 8.8, height = 5.4, dpi = 300)
}

cat("\n모든 모의실험 및 시각화가 완료되었습니다. 저장 위치:", normalizePath(OUT_DIR), "\n")
