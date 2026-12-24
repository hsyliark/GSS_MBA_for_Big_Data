# ==============================================================================
# [박사논문 실증분석 전체 실행 스크립트]
# 제목: Continuous Integral Approach 기반 Time-dependent AUC 분산 축소 실증분석
#       (CSV 외부 데이터 및 R 내장 생존 데이터셋 범용 지원 + 단위 구면 투영 PGD)
#
# 기반 코드: simulation_settingB_PGD.R & Concordance index_33.R
# 작성 기준: R >= 4.0 (필수 패키지: survival, timeROC, ggplot2)
#
# [지원 데이터 소스 (DATA_SOURCE 변수로 즉시 전환)]
#   1. "csv"     : 사용자 지정 CSV 파일 로드 (예: pbc_1.csv 등)
#   2. "pbc"     : survival::pbc (Mayo Clinic PBC, 결측 제거 시 n=276)
#   3. "lung"    : survival::lung (NCCTG Lung Cancer, 결측 제거 시 n=167)
#   4. "veteran" : survival::veteran (VA Lung Cancer, n=137)
#
# [주요 기능]
#   - 더미 인코딩(model.matrix) + 영분산 열 자동 제거 + 훈련셋 기준 Z-표준화(누수 차단)
#   - Cox PH 모형 적합 및 Schoenfeld 잔차 기반 비례위험 가정 검정(cox.zph)
#   - 층화 Train/Test 분할 평가(선택) 및 5-Fold 층화 교차검증(선택)
#   - 단위 구면 투영 경사하강법(PGD) + 시간 정규화 Continuous Integral Penalty
#   - CSV 요약표, AUC 곡선, Mean vs SD 트레이드오프, 계수 재조정, PH 진단 그래프 자동 저장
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
# 1. 실증분석 설정 영역 (분석할 데이터에 맞게 수정)
# ------------------------------------------------------------------------------
DATA_SOURCE     <- "pbc"                        # "csv", "pbc", "lung", "veteran" 중 선택

# [CSV 사용 시 설정 (DATA_SOURCE == "csv")]
CSV_PATH        <- "C:/Users/User/Desktop/pbc_1.csv"  # 불러올 CSV 경로
CSV_ENCODING    <- "UTF-8"                      # 한글 깨짐 시 "CP949" 또는 "EUC-KR"로 변경
TIME_COL        <- "time"                       # 생존/관측 시간 열 이름
STATUS_COL      <- "status"                     # 사건/중도절단 지시자 열 이름
EVENT_CODE      <- 1                            # 관심 사건(Event) 코드 (예: 사망=1 또는 2)
COVAR_COLS      <- NULL                         # NULL이면 id/time/status 제외 전 변수 사용
                                                # 직접 지정 예: c("trt","age","sex","bili",...)
FACTOR_COLS     <- NULL                         # 숫자 코딩이지만 범주형 처리할 열 (예: c("trt","stage"))
DROP_ID_COLS    <- c("id", "ID", "Id", "X")     # 자동 제외할 식별자 열 이름 후보

# [내장 PBC 데이터 사건 정의 옵션]
#   "death"               : status == 2 (사망만 사건, 0=중도절단 및 1=간이식은 중도절단 처리)
#   "death_or_transplant" : status %in% c(1, 2) (사망 또는 간이식을 복합 사건으로 처리)
PBC_EVENT_MODE  <- "death"

# [데이터 분할 및 교차검증 옵션]
USE_TRAIN_TEST_SPLIT <- TRUE                    # TRUE: 70:30 층화 분할(일반화 평가) / FALSE: 전체 데이터 평가
TRAIN_RATIO          <- 0.70                    # 훈련 데이터 비율
SPLIT_SEED           <- 1004                    # 분할 재현성 시드
RUN_CV               <- FALSE                   # TRUE: 훈련셋 대상 K-Fold 층화 교차검증 수행
K_FOLDS              <- 5                       # 교차검증 폴드 수
RUN_GRAD_CHECK       <- TRUE                    # 해석적 도함수 vs 중앙 유한차분 검증

# [Continuous Integral Approach 및 PGD 하이퍼파라미터]
Q_LOW            <- 0.10                        # 적분 및 AUC 평가 하한 분위수 (사건 시간 기준)
Q_HIGH           <- 0.85                        # 적분 및 AUC 평가 상한 분위수 (사건 시간 기준)
N_GRID_INT       <- 60                          # 리만 수치 적분 그리드 점 개수
N_GRID_AUC       <- 40                          # Time-dependent AUC 평가 시점 개수
BASE_H_SCALE     <- 1.5                         # 동적 대역폭 계수: h_0 = BASE_H_SCALE * sd(T_used)
NORM_TIME        <- TRUE                        # TRUE: [0,1] 정규화 (일/월/년 단위 불변 -> PBC 등 고스케일 데이터 필수)
USE_TANGENT_PROJ <- FALSE                       # TRUE: 리만 접공간 투영(Riemannian GD) 사용
USE_BACKTRACKING <- TRUE                        # TRUE: 목적함수 단조 감소 보장 backtracking 탐색
MAX_ITER         <- 800                         # 최대 반복 횟수
TOL_CONV         <- 1e-4                        # 수렴 기준

LAMBDA_VEC <- c(0, 0.05, 0.1, 0.5, 1, 2, 5, 10, 20, 50, 
                100, 200, 500, 1000)
ALPHA_VEC  <- c(0.20, 0.15, 0.15, 0.10, 0.10, 0.08, 0.05, 0.05, 0.02, 0.01,
                0.005, 0.002, 0.001, 0.0005)
stopifnot(length(LAMBDA_VEC) == length(ALPHA_VEC))

OUT_DIR <- paste0("results_empirical_", DATA_SOURCE)
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

# ------------------------------------------------------------------------------
# 2. 데이터 로드 및 전처리 함수
# ------------------------------------------------------------------------------
load_survival_dataset <- function(source_type = DATA_SOURCE) {
  if (source_type == "csv") {
    if (!file.exists(CSV_PATH)) {
      stop("지정한 CSV 파일을 찾을 수 없습니다: ", CSV_PATH)
    }
    raw_df <- read.csv(CSV_PATH, header = TRUE, sep = ",",
                       stringsAsFactors = FALSE, check.names = FALSE,
                       fileEncoding = CSV_ENCODING)
    if (!all(c(TIME_COL, STATUS_COL) %in% names(raw_df))) {
      stop("CSV에 TIME_COL('", TIME_COL, "') 또는 STATUS_COL('", STATUS_COL, "')이 없습니다.")
    }
    time_v   <- as.numeric(raw_df[[TIME_COL]])
    status_v <- as.integer(raw_df[[STATUS_COL]] == EVENT_CODE)

    if (is.null(COVAR_COLS)) {
      cov_names <- setdiff(names(raw_df), c(TIME_COL, STATUS_COL, DROP_ID_COLS))
    } else {
      cov_names <- COVAR_COLS
    }
    cov_df <- raw_df[, cov_names, drop = FALSE]
    data_label <- paste0("CSV (", basename(CSV_PATH), ")")

  } else if (source_type == "pbc") {
    data("pbc", package = "survival", envir = environment())
    raw_df <- get("pbc", envir = environment())
    time_v <- as.numeric(raw_df$time)
    status_v <- if (PBC_EVENT_MODE == "death") {
      as.integer(raw_df$status == 2) # Mayo PBC: 0=censored, 1=transplant, 2=dead
    } else {
      as.integer(raw_df$status %in% c(1, 2))
    }
    cov_names <- c("trt", "age", "sex", "ascites", "hepato", "spiders", "edema",
                   "bili", "chol", "albumin", "copper", "alk.phos", "ast",
                   "trig", "platelet", "protime", "stage")
    cov_df <- raw_df[, cov_names, drop = FALSE]
    # 임상 변수 범주형 지정 (필요 시 numeric으로 유지 가능)
    cov_df$trt <- factor(cov_df$trt)
    cov_df$sex <- factor(cov_df$sex)
    data_label <- sprintf("survival::pbc (%s)", PBC_EVENT_MODE)

  } else if (source_type == "lung") {
    data("lung", package = "survival", envir = environment())
    raw_df <- get("lung", envir = environment())
    time_v   <- as.numeric(raw_df$time)
    status_v <- as.integer(raw_df$status == 2) # survival::lung: 1=censored, 2=dead
    cov_names <- c("age", "sex", "ph.ecog", "ph.karno", "pat.karno", "meal.cal", "wt.loss")
    cov_df <- raw_df[, cov_names, drop = FALSE]
    cov_df$sex <- factor(cov_df$sex)
    data_label <- "survival::lung"

  } else if (source_type == "veteran") {
    data("veteran", package = "survival", envir = environment())
    raw_df <- get("veteran", envir = environment())
    time_v   <- as.numeric(raw_df$time)
    status_v <- as.integer(raw_df$status == 1)
    cov_names <- c("trt", "celltype", "karno", "diagtime", "age", "prior")
    cov_df <- raw_df[, cov_names, drop = FALSE]
    cov_df$trt   <- factor(cov_df$trt)
    cov_df$prior <- factor(cov_df$prior)
    data_label <- "survival::veteran"

  } else {
    stop("지원하지 않는 DATA_SOURCE입니다: ", source_type)
  }

  # 사용자 지정 범주형 변환 (CSV에서 숫자 코딩된 명목형 변수 대응)
  if (!is.null(FACTOR_COLS)) {
    for (fc in intersect(FACTOR_COLS, names(cov_df))) {
      cov_df[[fc]] <- factor(cov_df[[fc]])
    }
  }
  # 문자형 열은 자동 factor 변환
  for (cn in names(cov_df)) {
    if (is.character(cov_df[[cn]]) || is.logical(cov_df[[cn]])) {
      cov_df[[cn]] <- factor(cov_df[[cn]])
    }
  }

  # 결합 후 결측치 및 비양수 생존시간 제거
  full_df <- data.frame(time = time_v, status = status_v, cov_df, check.names = FALSE)
  n_raw   <- nrow(full_df)
  full_df <- na.omit(full_df)
  full_df <- full_df[is.finite(full_df$time) & full_df$time > 0, , drop = FALSE]
  full_df <- full_df[order(full_df$time), , drop = FALSE]
  rownames(full_df) <- NULL

  # 설계행렬(Design Matrix) 생성 (절편 제외, 범주형 더미 인코딩)
  cov_clean <- full_df[, setdiff(names(full_df), c("time", "status")), drop = FALSE]
  # 단일 수준 factor 제거 (model.matrix 오류 방지)
  valid_cov <- vapply(cov_clean, function(col) length(unique(col)) > 1L, logical(1))
  if (any(!valid_cov)) {
    cat("단일 값만 존재하는 변수 제거:", paste(names(cov_clean)[!valid_cov], collapse = ", "), "\n")
    cov_clean <- cov_clean[, valid_cov, drop = FALSE]
  }
  X_raw <- model.matrix(~ ., data = cov_clean)[, -1, drop = FALSE]

  # 동점(ties) 및 데이터 요약 출력
  n_ties <- sum(duplicated(full_df$time[full_df$status == 1]))
  cat("====================================================================\n")
  cat(sprintf(" 데이터셋: %s\n", data_label))
  cat(sprintf(" 원본 n=%d -> 결측/비양수 제거 후 n=%d | 공변량(더미 포함) p=%d\n",
              n_raw, nrow(full_df), ncol(X_raw)))
  cat(sprintf(" 사건 수=%d (%.1f%%) | 중도절단율=%.1f%% | 사건시간 동점 수=%d\n",
              sum(full_df$status == 1), 100 * mean(full_df$status == 1),
              100 * mean(1 - full_df$status), n_ties))
  cat(sprintf(" 관측 시간 범위: [%.2f, %.2f] | 중앙값=%.2f\n",
              min(full_df$time), max(full_df$time), median(full_df$time)))
  cat("====================================================================\n")

  list(
    label  = data_label,
    time   = full_df$time,
    status = full_df$status,
    X_raw  = X_raw
  )
}

# 훈련 데이터 기준 Z-표준화 (단위 구면 PGD에서 변수 스케일 편향 차단 + 데이터 누수 방지)
standardize_train_test <- function(X_train, X_test = NULL) {
  sds <- apply(X_train, 2, sd)
  keep <- is.finite(sds) & sds > 1e-12
  if (any(!keep)) {
    cat("표준편차 0 열 제거:", paste(colnames(X_train)[!keep], collapse = ", "), "\n")
    X_train <- X_train[, keep, drop = FALSE]
    if (!is.null(X_test)) X_test <- X_test[, keep, drop = FALSE]
    sds <- sds[keep]
  }
  mu <- colMeans(X_train)
  X_tr_sc <- as.matrix(scale(X_train, center = mu, scale = sds))
  attr(X_tr_sc, 'scaled:center') <- NULL; attr(X_tr_sc, 'scaled:scale') <- NULL
  X_te_sc <- if (!is.null(X_test)) {
    tmp_sc <- as.matrix(scale(X_test, center = mu, scale = sds))
    attr(tmp_sc, 'scaled:center') <- NULL; attr(tmp_sc, 'scaled:scale') <- NULL
    tmp_sc
  } else NULL
  list(X_train = X_tr_sc, X_test = X_te_sc, center = mu, scale = sds)
}

# 층화(Stratified) Train/Test 분할 (사건 비율 유지)
stratified_split <- function(status, train_ratio = 0.7, seed = 1004) {
  set.seed(seed)
  idx1 <- which(status == 1)
  idx0 <- which(status == 0)
  tr1  <- sample(idx1, size = round(length(idx1) * train_ratio))
  tr0  <- sample(idx0, size = round(length(idx0) * train_ratio))
  sort(c(tr1, tr0))
}

# 층화 K-Fold 인덱스 생성
make_stratified_folds <- function(status, k = 5, seed = 1004) {
  set.seed(seed)
  folds <- integer(length(status))
  idx1  <- sample(which(status == 1))
  idx0  <- sample(which(status == 0))
  folds[idx1] <- rep_len(seq_len(k), length(idx1))
  folds[idx0] <- rep_len(seq_len(k), length(idx0))
  folds
}

# ------------------------------------------------------------------------------
# 3. Continuous Integral Approach + PGD 핵심 엔진 (독립 실행형 내장)
# ------------------------------------------------------------------------------
sigmoid     <- function(x) plogis(x)
sigmoid_h   <- function(u, h_t = 1.0) plogis(u / h_t)
log_sigmoid <- function(x) -log1p(exp(-abs(x))) + pmin(x, 0)

project_unit_sphere <- function(v) {
  nrm <- sqrt(sum(v^2))
  if (!is.finite(nrm) || nrm < 1e-12) return(v)
  as.vector(v / nrm)
}

C_Index_beta <- function(So, beta, X) {
  T_obs <- as.numeric(So[, 1]); status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  if (length(ev_idx) == 0) return(NA_real_)
  eta   <- as.numeric(X %*% beta)
  mask  <- outer(T_obs[ev_idx], T_obs, "<")
  D_cnt <- sum(mask)
  if (D_cnt == 0) return(NA_real_)
  sum((outer(eta[ev_idx], eta, "-") > 0) & mask) / D_cnt
}

C_tilde_beta <- function(So, beta, X) {
  T_obs <- as.numeric(So[, 1]); status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  if (length(ev_idx) == 0) return(NA_real_)
  eta   <- as.numeric(X %*% beta)
  mask  <- outer(T_obs[ev_idx], T_obs, "<")
  D_cnt <- sum(mask)
  if (D_cnt == 0) return(NA_real_)
  S_mat <- 1 + log_sigmoid(outer(eta[ev_idx], eta, "-")) / log(2)
  sum(S_mat * mask) / D_cnt
}

der_C_tilde_beta <- function(So, beta, X) {
  T_obs <- as.numeric(So[, 1]); status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  p <- ncol(X)
  if (length(ev_idx) == 0) return(rep(0, p))
  X_ev  <- X[ev_idx, , drop = FALSE]
  eta   <- as.numeric(X %*% beta)
  mask  <- outer(T_obs[ev_idx], T_obs, "<") * 1.0
  D_cnt <- sum(mask)
  if (D_cnt == 0) return(rep(0, p))
  M <- mask * sigmoid(-outer(eta[ev_idx], eta, "-"))
  -as.vector(crossprod(colSums(M), X) - crossprod(rowSums(M), X_ev)) / (D_cnt * log(2))
}

get_adaptive_h <- function(T_used, status, t, base_h) {
  d_star <- max(sum((status == 1) & (T_used <= t)) * sum(T_used > t), 1)
  max(base_h / sqrt(d_star), 1e-4)
}

prepare_time_scale <- function(T_obs, time.sort, normalize_time = TRUE) {
  if (!normalize_time || length(time.sort) < 2) {
    return(list(T_used = T_obs, grid_used = time.sort, t_scale = 1.0))
  }
  t0 <- time.sort[1]; t1 <- time.sort[length(time.sort)]
  t_range <- max(t1 - t0, 1e-8)
  list(T_used = (T_obs - t0) / t_range, grid_used = (time.sort - t0) / t_range, t_scale = t_range)
}

compute_penalty_and_grad <- function(So, beta, X, time.sort,
                                     base_h_scale = BASE_H_SCALE,
                                     normalize_time = NORM_TIME,
                                     need_grad = TRUE) {
  p <- ncol(X); n_time <- length(time.sort)
  if (n_time < 2) return(list(P_val = 0, grad_P = rep(0, p)))

  T_obs <- as.numeric(So[, 1]); status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  if (length(ev_idx) == 0) return(list(P_val = 0, grad_P = rep(0, p)))

  ts     <- prepare_time_scale(T_obs, time.sort, normalize_time = normalize_time)
  T_used <- ts$T_used; grid_u <- ts$grid_used
  T_ev_u <- T_used[ev_idx]; X_ev <- X[ev_idx, , drop = FALSE]
  base_h <- base_h_scale * sd(T_used)

  log2_val <- log(2)
  eta      <- as.numeric(X %*% beta)
  d_eta    <- outer(eta[ev_idx], eta, "-")
  S_mat    <- 1 + log_sigmoid(d_eta) / log2_val
  sig_neg  <- sigmoid(-d_eta)

  P_val  <- 0
  grad_P <- rep(0, p)

  for (m in seq_len(n_time - 1)) {
    dt_m  <- grid_u[m + 1] - grid_u[m]
    t_mid <- 0.5 * (grid_u[m] + grid_u[m + 1])
    h_t   <- get_adaptive_h(T_used, status, t_mid, base_h)

    sig_ti <- sigmoid_h(t_mid - T_ev_u, h_t)
    sig_tj <- sigmoid_h(T_used - t_mid, h_t)
    W_mat  <- tcrossprod(sig_ti, sig_tj)
    D_val  <- sum(W_mat)
    if (D_val < 1e-12) next

    Wp_mat  <- (W_mat / h_t) * outer(sig_ti, sig_tj, function(a, b) b - a)
    N_val   <- sum(W_mat * S_mat)
    D_prime <- sum(Wp_mat)
    N_prime <- sum(Wp_mat * S_mat)
    c_prime <- (N_prime * D_val - N_val * D_prime) / (D_val^2)
    P_val   <- P_val + dt_m * (c_prime^2)

    if (need_grad && abs(c_prime) >= 1e-12) {
      M1 <- Wp_mat * sig_neg
      M2 <- W_mat  * sig_neg
      t1 <- -as.vector(crossprod(colSums(M1), X) - crossprod(rowSums(M1), X_ev)) / (log2_val * D_val)
      t2 <- -as.vector(crossprod(colSums(M2), X) - crossprod(rowSums(M2), X_ev)) / (log2_val * (D_val^2))
      grad_P <- grad_P + 2 * dt_m * c_prime * (t1 - D_prime * t2)
    }
  }
  list(P_val = P_val, grad_P = grad_P)
}

sum_C_tilde_t_beta <- function(So, beta, X, time.sort,
                               base_h_scale = BASE_H_SCALE,
                               normalize_time = NORM_TIME) {
  compute_penalty_and_grad(So, beta, X, time.sort, base_h_scale, normalize_time, FALSE)$P_val
}

check_gradient_fd <- function(So, X, time.sort, base_h_scale = BASE_H_SCALE,
                              normalize_time = NORM_TIME, eps = 1e-6) {
  p <- ncol(X)
  beta_test <- project_unit_sphere(seq(1, p) - mean(seq(1, p)) + 0.3)
  g_p_ana   <- compute_penalty_and_grad(So, beta_test, X, time.sort,
                                        base_h_scale, normalize_time, TRUE)$grad_P
  g_p_num <- vapply(seq_len(p), function(k) {
    ek <- numeric(p); ek[k] <- eps
    (sum_C_tilde_t_beta(So, beta_test + ek, X, time.sort, base_h_scale, normalize_time) -
       sum_C_tilde_t_beta(So, beta_test - ek, X, time.sort, base_h_scale, normalize_time)) / (2 * eps)
  }, numeric(1))
  cat(sprintf("[Gradient Check] d(Penalty)/dbeta max abs error = %.3e\n", max(abs(g_p_ana - g_p_num))))
}

my.pgd.U <- function(So, X, alpha = 0.05, lambda = 1.0, time.sort,
                     base_h_scale = BASE_H_SCALE,
                     normalize_time = NORM_TIME,
                     use_tangent_proj = USE_TANGENT_PROJ,
                     use_backtracking = USE_BACKTRACKING,
                     max_iter = MAX_ITER, tol = TOL_CONV,
                     beta_init = NULL, verbose = FALSE) {
  X <- as.matrix(X); p <- ncol(X)
  # 실데이터에서는 초기값으로 단위 구면 정규화 Cox 계수(warm start) 사용 가능
  beta_old <- if (is.null(beta_init)) project_unit_sphere(rep(1, p)) else project_unit_sphere(beta_init)

  n_iter <- 0L
  for (iter in seq_len(max_iter)) {
    n_iter <- iter
    c_old  <- C_tilde_beta(So, beta_old, X)
    gc_old <- der_C_tilde_beta(So, beta_old, X)
    pg_old <- compute_penalty_and_grad(So, beta_old, X, time.sort,
                                       base_h_scale, normalize_time, TRUE)
    U_old  <- -c_old + lambda * pg_old$P_val
    grad_U <- -gc_old + lambda * pg_old$grad_P
    if (use_tangent_proj) {
      grad_U <- grad_U - sum(beta_old * grad_U) * beta_old
    }

    step <- alpha
    beta_cand <- project_unit_sphere(beta_old - step * grad_U)
    if (use_backtracking) {
      bt_ok <- FALSE
      for (bt in seq_len(10)) {
        U_cand <- -C_tilde_beta(So, beta_cand, X) +
          lambda * sum_C_tilde_t_beta(So, beta_cand, X, time.sort, base_h_scale, normalize_time)
        if (is.finite(U_cand) && U_cand <= U_old + 1e-10) { bt_ok <- TRUE; break }
        step <- step * 0.5
        beta_cand <- project_unit_sphere(beta_old - step * grad_U)
      }
      beta_new <- if (bt_ok) beta_cand else beta_old
    } else {
      beta_new <- beta_cand
    }

    diff <- sqrt(sum((beta_new - beta_old)^2))
    if (!is.finite(diff)) break
    if (verbose && (iter == 1 || iter %% 25 == 0 || diff < tol)) {
      cat(sprintf("  iter=%3d | step=%.4f | diff=%.3e | U=%.5f\n", iter, step, diff, U_old))
    }
    beta_old <- beta_new
    if (diff < tol) break
  }

  final_P  <- sum_C_tilde_t_beta(So, beta_old, X, time.sort, base_h_scale, normalize_time)
  final_C  <- C_Index_beta(So, beta_old, X)
  final_Ct <- C_tilde_beta(So, beta_old, X)

  list(beta.new = as.vector(beta_old), norm_beta = sqrt(sum(beta_old^2)),
       n_iter = n_iter, C_index = final_C, C_tilde = final_Ct,
       Integral_Loss = final_P, U_final = -final_Ct + lambda * final_P)
}

evaluate_risk_score <- function(So, X, beta, eval_times, time_grid_int) {
  marker  <- as.numeric(X %*% beta)
  roc_obj <- timeROC(T = as.numeric(So[, 1]), delta = as.numeric(So[, 2]),
                     marker = marker, cause = 1, weighting = "marginal",
                     times = eval_times, iid = FALSE)
  auc_vec <- as.numeric(roc_obj$AUC)
  t_vec   <- as.numeric(roc_obj$times)
  ok      <- is.finite(auc_vec)

  list(
    times    = t_vec,
    auc_vec  = auc_vec,
    C_index  = C_Index_beta(So, beta, X),
    C_tilde  = C_tilde_beta(So, beta, X),
    P_val    = sum_C_tilde_t_beta(So, beta, X, time_grid_int),
    mean_AUC = mean(auc_vec[ok]),
    sd_AUC   = sd(auc_vec[ok]),
    n_valid  = sum(ok)
  )
}

# ------------------------------------------------------------------------------
# 4. 실데이터 로드, 분할, 표준화 및 비례위험 가정(PH) 진단
# ------------------------------------------------------------------------------
ds <- load_survival_dataset(DATA_SOURCE)

if (USE_TRAIN_TEST_SPLIT) {
  tr_idx <- stratified_split(ds$status, train_ratio = TRAIN_RATIO, seed = SPLIT_SEED)
  te_idx <- setdiff(seq_along(ds$time), tr_idx)

  sc <- standardize_train_test(ds$X_raw[tr_idx, , drop = FALSE],
                               ds$X_raw[te_idx, , drop = FALSE])
  X_tr  <- sc$X_train; T_tr <- ds$time[tr_idx]; st_tr <- ds$status[tr_idx]
  X_te  <- sc$X_test;  T_te <- ds$time[te_idx]; st_te <- ds$status[te_idx]

  # 시간 정렬 유지 (시각화 및 C-index 안전)
  ord_tr <- order(T_tr); X_tr <- X_tr[ord_tr, , drop = FALSE]; T_tr <- T_tr[ord_tr]; st_tr <- st_tr[ord_tr]
  ord_te <- order(T_te); X_te <- X_te[ord_te, , drop = FALSE]; T_te <- T_te[ord_te]; st_te <- st_te[ord_te]

  So_tr <- Surv(T_tr, st_tr == 1)
  So_te <- Surv(T_te, st_te == 1)
  cat(sprintf("[분할 완료] Train n=%d (사건 %d) | Test n=%d (사건 %d)\n",
              nrow(X_tr), sum(st_tr == 1), nrow(X_te), sum(st_te == 1)))
} else {
  sc    <- standardize_train_test(ds$X_raw)
  X_tr  <- sc$X_train; T_tr <- ds$time; st_tr <- ds$status
  X_te  <- X_tr;       T_te <- T_tr;    st_te <- st_tr
  So_tr <- Surv(T_tr, st_tr == 1)
  So_te <- So_tr
  cat("[전체 데이터 모드] Train == Test (In-sample 평가)\n")
}

cov_names_final <- colnames(X_tr)
p <- ncol(X_tr)

# 적분 시간 그리드 (훈련셋 사건 시간 분위수 [Q_LOW, Q_HIGH])
tr_bounds     <- as.numeric(quantile(T_tr[st_tr == 1], probs = c(Q_LOW, Q_HIGH)))
time_grid_int <- seq(tr_bounds[1], tr_bounds[2], length.out = N_GRID_INT)

# 평가 시간 그리드 (테스트셋 사건 시간이 안정적으로 존재하는 교집합 구간)
te_bounds     <- as.numeric(quantile(T_te[st_te == 1], probs = c(Q_LOW, Q_HIGH)))
eval_low      <- max(tr_bounds[1], te_bounds[1])
eval_high     <- min(tr_bounds[2], te_bounds[2])
if (eval_low >= eval_high) { eval_low <- te_bounds[1]; eval_high <- te_bounds[2] }
eval_times    <- seq(eval_low, eval_high, length.out = N_GRID_AUC)
cat(sprintf("적분 구간: [%.1f, %.1f] | AUC 평가 구간: [%.1f, %.1f]\n",
            tr_bounds[1], tr_bounds[2], eval_low, eval_high))

if (RUN_GRAD_CHECK) {
  check_gradient_fd(So_tr, X_tr, time_grid_int)
}

# Cox PH 적합 및 Schoenfeld 잔차 비례위험 가정 검정 (어느 변수가 시간 의존적인지 확인)
# 주의: 행렬을 직접 전달하지 않고 data.frame + formula로 적합해야 변수별 PH 검정 행이 출력됨
df_cox_tr <- as.data.frame(X_tr)
names(df_cox_tr) <- paste0("V", seq_len(p)) # 특수문자 열 이름에 의한 수식 파싱 오류 방지
cox_fit <- coxph(So_tr ~ ., data = df_cox_tr)
zph_fit <- cox.zph(cox_fit)
rownames(zph_fit$table)[seq_len(p)] <- cov_names_final
cat("\n[비례위험(PH) 가정 검정 결과 - p < 0.05 변수는 시간 의존적 효과 존재 가능]\n")
print(round(zph_fit$table, 4))
write.csv(as.data.frame(zph_fit$table),
          file.path(OUT_DIR, "cox_zph_diagnostics.csv"))

# Schoenfeld 잔차 진단 플롯 저장 (최대 6개 주요 변수 또는 GLOBAL 유의 변수)
png(file.path(OUT_DIR, "plot4_cox_zph_diagnostics.png"), width = 1100, height = 800, res = 130)
zph_pvals <- zph_fit$table[seq_len(p), "p"]
top_idx   <- order(zph_pvals)[seq_len(min(4, p))]
par(mfrow = c(2, 2))
for (k in top_idx) {
  tryCatch({
    plot(zph_fit[k], main = sprintf("PH Check: %s (p=%.4f)", cov_names_final[k], zph_pvals[k]))
    abline(h = 0, col = "red", lty = 2)
  }, error = function(e) {
    plot.new(); title(main = sprintf("%s (plot skipped)", cov_names_final[k]))
  })
}
par(mfrow = c(1, 1))
dev.off()

# ------------------------------------------------------------------------------
# 5. Cox PH 및 PGD + Continuous Integral Penalty 모델 비교 실행
# ------------------------------------------------------------------------------
cox_coef <- as.numeric(coef(cox_fit)); cox_coef[!is.finite(cox_coef)] <- 0
beta_cox_unit <- project_unit_sphere(cox_coef)
ev_cox_tr     <- evaluate_risk_score(So_tr, X_tr, beta_cox_unit, eval_times, time_grid_int)
ev_cox_te     <- evaluate_risk_score(So_te, X_te, beta_cox_unit, eval_times, time_grid_int)

n_cases       <- length(LAMBDA_VEC) + 1L
summary_list  <- vector("list", n_cases)
auc_long_list <- vector("list", n_cases)

summary_list[[1]] <- data.frame(
  case = "case00_CoxPH", lambda = NA_real_, alpha = NA_real_, iter = 0L,
  norm_beta = sqrt(sum(beta_cox_unit^2)),
  tr_C_index = ev_cox_tr$C_index, tr_Integral_P = ev_cox_tr$P_val,
  tr_mean_AUC = ev_cox_tr$mean_AUC, tr_sd_AUC = ev_cox_tr$sd_AUC,
  te_C_index = ev_cox_te$C_index,
  te_mean_AUC = ev_cox_te$mean_AUC, te_sd_AUC = ev_cox_te$sd_AUC,
  setNames(as.list(beta_cox_unit), cov_names_final),
  check.names = FALSE
)
auc_long_list[[1]] <- data.frame(
  time = ev_cox_te$times, case = "CoxPH", lambda = "CoxPH", AUC = ev_cox_te$auc_vec
)

cat("\n[실증분석 PGD + Continuous Integral Penalty 실행 중...]\n")
for (idx in seq_along(LAMBDA_VEC)) {
  lam   <- LAMBDA_VEC[idx]
  alp   <- ALPHA_VEC[idx]
  cname <- sprintf("case%02d_lam_%g", idx, lam)

  # 수렴 안정성을 위해 정규화 Cox 계수를 warm-start 초기값으로 활용 (NULL 시 균등 벡터)
  fit_p <- my.pgd.U(So_tr, X_tr, alpha = alp, lambda = lam,
                    time.sort = time_grid_int,
                    base_h_scale = BASE_H_SCALE,
                    normalize_time = NORM_TIME,
                    use_tangent_proj = USE_TANGENT_PROJ,
                    use_backtracking = USE_BACKTRACKING,
                    max_iter = MAX_ITER, tol = TOL_CONV,
                    beta_init = beta_cox_unit, verbose = FALSE)

  ev_tr <- evaluate_risk_score(So_tr, X_tr, fit_p$beta.new, eval_times, time_grid_int)
  ev_te <- evaluate_risk_score(So_te, X_te, fit_p$beta.new, eval_times, time_grid_int)

  summary_list[[idx + 1L]] <- data.frame(
    case = cname, lambda = lam, alpha = alp, iter = fit_p$n_iter,
    norm_beta = fit_p$norm_beta,
    tr_C_index = ev_tr$C_index, tr_Integral_P = ev_tr$P_val,
    tr_mean_AUC = ev_tr$mean_AUC, tr_sd_AUC = ev_tr$sd_AUC,
    te_C_index = ev_te$C_index,
    te_mean_AUC = ev_te$mean_AUC, te_sd_AUC = ev_te$sd_AUC,
    setNames(as.list(fit_p$beta.new), cov_names_final),
    check.names = FALSE
  )
  auc_long_list[[idx + 1L]] <- data.frame(
    time = ev_te$times, case = cname, lambda = paste0("lam=", lam), AUC = ev_te$auc_vec
  )
}

summary_df <- do.call(rbind, summary_list)
auc_df     <- do.call(rbind, auc_long_list)

# lambda=0 대비 평가셋 평균 AUC 손실률 및 SD 감소율
ref_m <- summary_df$te_mean_AUC[summary_df$case == "case01_lam_0"]
ref_s <- summary_df$te_sd_AUC[summary_df$case == "case01_lam_0"]
summary_df$dMean_vs_lam0_pct <- 100 * (summary_df$te_mean_AUC - ref_m) / ref_m
summary_df$dSD_vs_lam0_pct   <- 100 * (summary_df$te_sd_AUC - ref_s) / ref_s

cat("\n[실증분석 요약 테이블 (주요 성능 지표)]\n")
key_cols <- c("case", "iter", "tr_C_index", "tr_Integral_P",
              "te_C_index", "te_mean_AUC", "te_sd_AUC",
              "dMean_vs_lam0_pct", "dSD_vs_lam0_pct")
print(cbind(summary_df[, "case", drop = FALSE],
            round(summary_df[, key_cols[-1]], 4)), row.names = FALSE)

write.csv(summary_df, file.path(OUT_DIR, "empirical_summary.csv"), row.names = FALSE)
write.csv(auc_df,     file.path(OUT_DIR, "empirical_auc_curves.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 6. 시각화 생성 및 저장 (AUC 곡선, Trade-off, 계수 재조정)
# ------------------------------------------------------------------------------
eval_tag <- if (USE_TRAIN_TEST_SPLIT) "Out-of-sample Test Set" else "In-sample Full Data"

# Plot 1: Time-dependent AUC 곡선 비교 + 사건/중도절단 시점 표시
sel_labels <- c("CoxPH", "lam=0", "lam=1", "lam=5", "lam=10", "lam=50")
plot_auc   <- auc_df[auc_df$lambda %in% sel_labels & is.finite(auc_df$AUC), ]
plot_auc$lambda <- factor(plot_auc$lambda, levels = sel_labels)

rug_df <- data.frame(
  time   = T_te[T_te >= eval_low & T_te <= eval_high],
  status = factor(st_te[T_te >= eval_low & T_te <= eval_high],
                  levels = c(0, 1), labels = c("Censored", "Event"))
)

p1 <- ggplot(plot_auc, aes(x = time, y = AUC, color = lambda, linetype = lambda)) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 1.1, alpha = 0.7) +
  geom_rug(data = rug_df[rug_df$status == "Event", ],
           aes(x = time), sides = "b", color = "grey30", alpha = 0.35, inherit.aes = FALSE) +
  geom_rug(data = rug_df[rug_df$status == "Censored", ],
           aes(x = time), sides = "t", color = "#D95F02", alpha = 0.45, inherit.aes = FALSE) +
  labs(
    title    = sprintf("Time-dependent AUC: %s (%s)", ds$label, eval_tag),
    subtitle = "Bottom rug: observed events | Top rug: censored observations",
    x = "Time", y = "Cumulative/Dynamic AUC(t)", color = "Model", linetype = "Model"
  ) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5))

ggsave(file.path(OUT_DIR, "plot1_empirical_AUC_curves.png"), p1, width = 8.8, height = 5.4, dpi = 300)

# Plot 2: Mean AUC vs SD(AUC) Trade-off
pgd_only <- summary_df[!is.na(summary_df$lambda), ]
cox_row  <- summary_df[is.na(summary_df$lambda), ]

p2 <- ggplot(pgd_only, aes(x = te_sd_AUC, y = te_mean_AUC)) +
  geom_path(color = "#1B365D", linewidth = 0.9) +
  geom_point(size = 3, color = "#1B365D") +
  geom_text(aes(label = paste0("l=", lambda)), vjust = -0.9, size = 3.0) +
  geom_point(data = cox_row, aes(x = te_sd_AUC, y = te_mean_AUC),
             color = "#B22222", shape = 17, size = 4) +
  geom_text(data = cox_row, aes(x = te_sd_AUC, y = te_mean_AUC, label = "Cox PH"),
            vjust = 1.6, color = "#B22222", size = 3.2, fontface = "bold") +
  labs(
    title    = sprintf("Mean vs. SD Trade-off (%s, %s)", ds$label, eval_tag),
    subtitle = "Ideal direction: Top-Left (Minimal Mean AUC loss, Large SD reduction)",
    x = "SD of Time-dependent AUC(t)", y = "Mean of Time-dependent AUC(t)"
  ) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5))

ggsave(file.path(OUT_DIR, "plot2_empirical_tradeoff.png"), p2, width = 7.6, height = 5.2, dpi = 300)

# Plot 3: 주요 변수별 표준화 회귀계수 변화 (Cox PH vs lambda=0 vs lambda=10 vs lambda=50)
lam_lo  <- LAMBDA_VEC[1]
lam_hi  <- LAMBDA_VEC[length(LAMBDA_VEC)]
lam_mid <- LAMBDA_VEC[which.min(abs(LAMBDA_VEC - 10))]
b_cox   <- as.numeric(cox_row[, cov_names_final])
b_lo    <- as.numeric(pgd_only[pgd_only$lambda == lam_lo, cov_names_final][1, ])
b_mid   <- as.numeric(pgd_only[pgd_only$lambda == lam_mid, cov_names_final][1, ])
b_hi    <- as.numeric(pgd_only[pgd_only$lambda == lam_hi, cov_names_final][1, ])
delta_shift <- abs(b_hi - b_lo)
show_vars   <- cov_names_final[order(delta_shift, decreasing = TRUE)[seq_len(min(12, p))]]
lbl_lo  <- paste0("lam=", lam_lo); lbl_mid <- paste0("lam=", lam_mid); lbl_hi <- paste0("lam=", lam_hi)

comp_long <- rbind(
  data.frame(variable = show_vars, model = "CoxPH",  value = b_cox[match(show_vars, cov_names_final)]),
  data.frame(variable = show_vars, model = lbl_lo,   value = b_lo[match(show_vars, cov_names_final)]),
  data.frame(variable = show_vars, model = lbl_mid,  value = b_mid[match(show_vars, cov_names_final)]),
  data.frame(variable = show_vars, model = lbl_hi,   value = b_hi[match(show_vars, cov_names_final)])
)
comp_long$model <- factor(comp_long$model, levels = unique(c("CoxPH", lbl_lo, lbl_mid, lbl_hi)))

p3 <- ggplot(comp_long, aes(x = reorder(variable, abs(value)), y = value, fill = model)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  coord_flip() +
  labs(
    title    = sprintf("Standardized Unit-norm Coefficients (%s)", ds$label),
    subtitle = "Top variables with largest weight rebalancing under Continuous Integral Penalty",
    x = "Covariate", y = "Estimated Coefficient (||beta||_2 = 1)", fill = "Model"
  ) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5))

ggsave(file.path(OUT_DIR, "plot3_empirical_beta_shift.png"), p3, width = 8.8, height = 5.6, dpi = 300)

# ------------------------------------------------------------------------------
# 7. (선택) K-Fold 층화 교차검증으로 최적 lambda 탐색 (RUN_CV <- TRUE 시 실행)
# ------------------------------------------------------------------------------
if (RUN_CV) {
  cat("\n====================================================================\n")
  cat(sprintf(" %d-Fold 층화 교차검증 시작 (최적 lambda 탐색)\n", K_FOLDS))
  cat("====================================================================\n")

  folds <- make_stratified_folds(st_tr, k = K_FOLDS, seed = SPLIT_SEED)
  cv_records <- list()
  rc <- 0L

  for (fk in seq_len(K_FOLDS)) {
    val_i <- which(folds == fk)
    trn_i <- setdiff(seq_len(nrow(X_tr)), val_i)
    So_f_tr <- Surv(T_tr[trn_i], st_tr[trn_i] == 1)
    So_f_va <- Surv(T_tr[val_i], st_tr[val_i] == 1)
    X_f_tr  <- X_tr[trn_i, , drop = FALSE]
    X_f_va  <- X_tr[val_i, , drop = FALSE]

    df_f_tr <- as.data.frame(X_f_tr); names(df_f_tr) <- paste0('V', seq_len(ncol(X_f_tr)))
    bc_f <- as.numeric(coef(coxph(So_f_tr ~ ., data = df_f_tr))); bc_f[!is.finite(bc_f)] <- 0
    b_cox_f <- project_unit_sphere(bc_f)
    for (idx in seq_along(LAMBDA_VEC)) {
      lam <- LAMBDA_VEC[idx]; alp <- ALPHA_VEC[idx]
      fit_f <- my.pgd.U(So_f_tr, X_f_tr, alpha = alp, lambda = lam,
                        time.sort = time_grid_int, beta_init = b_cox_f, verbose = FALSE)
      ev_va <- evaluate_risk_score(So_f_va, X_f_va, fit_f$beta.new, eval_times, time_grid_int)
      rc <- rc + 1L
      cv_records[[rc]] <- data.frame(
        fold = fk, lambda = lam,
        val_mean_AUC = ev_va$mean_AUC, val_sd_AUC = ev_va$sd_AUC,
        val_C_index = ev_va$C_index
      )
    }
    cat(sprintf("  Fold %d / %d 완료\n", fk, K_FOLDS))
  }

  cv_df  <- do.call(rbind, cv_records)
  cv_agg <- aggregate(cbind(val_mean_AUC, val_sd_AUC, val_C_index) ~ lambda,
                      data = cv_df, FUN = mean, na.rm = TRUE)
  # 안정성-성능 균형 점수 예시: Mean(AUC) - 0.5 * SD(AUC) (연구 목적에 맞게 가중치 조정)
  cv_agg$score_mean_minus_halfSD <- cv_agg$val_mean_AUC - 0.5 * cv_agg$val_sd_AUC
  best_lam <- cv_agg$lambda[which.max(cv_agg$score_mean_minus_halfSD)]

  cat("\n[교차검증 평균 결과]\n")
  print(round(cv_agg, 4), row.names = FALSE)
  cat(sprintf("\n--> 제안 최적 lambda (Mean - 0.5*SD 기준): lambda = %g\n", best_lam))
  write.csv(cv_agg, file.path(OUT_DIR, "cv_summary.csv"), row.names = FALSE)
}

cat("\n모든 실증분석 및 시각화가 완료되었습니다. 저장 위치:", normalizePath(OUT_DIR), "\n")
