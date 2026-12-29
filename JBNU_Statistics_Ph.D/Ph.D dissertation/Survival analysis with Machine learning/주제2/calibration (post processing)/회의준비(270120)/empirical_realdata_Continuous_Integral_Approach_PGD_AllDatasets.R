# ==============================================================================
# [박사논문 실증분석 전체 실행 스크립트 - 14+ R 내장 생존자료 & CSV 범용 통합판]
# 제목: Continuous Integral Approach 기반 Time-dependent AUC 분산 축소 실증분석
#       (16-Lambda 리만 PGD + Rank-1 BLAS 고속 적분 + 다중 실데이터 일괄/개별 실행)
#
# 기반 코드: simulation_Extended_NonPH_Continuous_Integral_Approach_PGD_2.R
# 작성 기준: R >= 4.0
# 필수 패키지: survival, MASS, timeROC, ggplot2, ggrepel
# 선택 패키지: pec (cost 자료), timereg (TRACE 자료) -> 설치되어 있으면 자동 지원
#
# [지원 데이터셋 총 17종 (TARGET_DATASETS 벡터로 단일/복수/일괄 실행 전환)]
#   * 기본 내장 (survival / MASS — 별도 패키지 설치 불필요, 총 14종):
#     1.  "pbc"         : Mayo Clinic 원발성 담즙성 간경변증(PBC) 전체 17개 변수 (n≈276)
#     2.  "pbc5"        : Mayo PBC 5대 핵심 예후인자(log 변환 모형, n=416)
#     3.  "lung"        : NCCTG 진행성 폐암 코호트 (n≈167)
#     4.  "veteran"     : 미국 재향군인병원(VA) 폐암 임상시험 (n=137)
#     5.  "gbsg"        : 독일 유방암 연구그룹(GBSG) 임상시험 (n=686) ★PH 위반 대표
#     6.  "colon"       : 대장암 보조항암요법 임상시험 사망 자료 (n≈888)
#     7.  "mgus"        : 단클론 감마글로불린병증(MGUS) 초기 코호트 (n≈176)
#     8.  "mgus2"       : MGUS 확장 자연사 코호트 (n≈1,338)
#     9.  "retinopathy" : 당뇨병성 망막병증(DRS) 연구 (n=394)
#     10. "melanoma"    : 덴마크 악성흑색종 수술 후 코호트 (MASS::Melanoma, n=205)
#     11. "rotterdam"   : 네덜란드 로테르담 유방암 코호트 (n=2,982, 대규모)
#     12. "aids2"       : 호주 AIDS 생존 코호트 (MASS::Aids2, n≈2,812, 대규모)
#     13. "nwtco"       : 미국 소아 윌름스 종양 연구(NWTS) (n=4,028, 대규모)
#     14. "flchain"     : 혈청 유리경쇄(FLC) 사망 코호트 (n≈6,521, 대규모)
#   * 선택 CRAN 패키지 내장 (총 2종):
#     15. "cost"        : 코펜하겐 뇌졸중 코호트 (pec::cost, n=518)
#     16. "trace"       : 덴마크 급성심근경색 코호트 (timereg::TRACE, n=1,878)
#   * 외부 사용자 파일 (총 1종):
#     17. "csv"         : 사용자 지정 CSV 파일 로드 (예: pbc_1.csv 등 임의의 생존자료)
#
# [모의실험 스크립트와의 완전한 방법론적 일관성]
#   - 동일한 16개 (LAMBDA_VEC, ALPHA_VEC) 모수 체계 (lambda = 0 ~ 2048)
#   - 동일한 Rank-1 BLAS 고속 연속 적분 엔진 + 시간 정규화([0, 1]) + 동적 대역폭
#   - 동일한 리만 접공간 투영 + 단위 구면 투영 PGD + Backtracking 단조 감소 탐색
#   - 동일한 결과표/시각화 체계(Plot 1 AUC 곡선, Plot 2 ggrepel Trade-off,
#     Plot 3 계수 재조정, Plot 4 Cox PH Schoenfeld 잔차 진단, Plot 5 반복 분할 평균 곡선)
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. 환경 초기화 및 필수/권장 패키지 로드
# ------------------------------------------------------------------------------
rm(list = ls())   # 작업 공간의 기존 객체 초기화
gc()              # 가비지 컬렉션 수행

# 필수 패키지 점검 (survival, MASS는 R 기본 권장 패키지)
required_pkgs <- c("survival", "MASS", "timeROC", "ggplot2", "ggrepel")
missing_pkgs  <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("다음 필수 패키지가 설치되어 있지 않습니다: ", paste(missing_pkgs, collapse = ", "),
       "\ninstall.packages(c('", paste(missing_pkgs, collapse = "', '"), "')) 를 먼저 실행하세요.")
}

# Plot 2 라벨 겹침 완전 방지용 ggrepel 패키지 확인
HAS_GGREPEL <- requireNamespace("ggrepel", quietly = TRUE)
if (!HAS_GGREPEL) {
  message("[안내] 'ggrepel' 패키지가 설치되어 있지 않아 Plot 2에 check_overlap 폴백을 사용합니다.\n",
          "       install.packages('ggrepel') 설치 시 16개 lambda 라벨을 지시선과 함께 전부 표시합니다.")
}

install.packages(c("pec", "timereg"))

suppressPackageStartupMessages({
  library(survival)   # 생존객체(Surv), Cox PH 적합(coxph), PH 가정 검정(cox.zph)
  library(MASS)       # Melanoma, Aids2 내장 생존자료
  library(timeROC)    # IPCW 기반 누적/동적 Time-dependent AUC 추정
  library(ggplot2)    # Plot 1~5 시각화 및 고해상도 PNG 저장
  if (HAS_GGREPEL) library(ggrepel)
  library(pec)
  library(timereg)
})

# ------------------------------------------------------------------------------
# 1. 실증분석 하이퍼파라미터 및 데이터셋 선택 영역 (사용자 조정 영역)
# ------------------------------------------------------------------------------
# 결과 CSV 및 PNG 그래프가 저장될 상위 출력 폴더 (데이터셋별 하위 폴더 자동 생성)
OUT_DIR <- "C:/GSS_MBA_for_Big_Data/JBNU_Statistics_Ph.D/Ph.D dissertation/Survival analysis with Machine learning/주제2/calibration (post processing)/회의준비(270120)/realdata result_large6"

# [실행할 데이터셋 목록 지정]
# - 기본값: 별도 패키지 없이 바로 실행 가능하고 표본 크기가 적정한 10개 대표 생존자료 일괄 실행
# - 단일 데이터만 실행하려면 예: TARGET_DATASETS <- c("pbc5") 또는 c("csv")
# - 대규모/선택 패키지 포함 시 예: c("pbc", "gbsg", "rotterdam", "aids2", "nwtco", "flchain", "cost", "trace", "csv")
TARGET_DATASETS <- c(
  "pbc",          # 1. Mayo PBC 전체 17개 변수 (n≈276)
  "pbc5",         # 2. Mayo PBC 5대 핵심 예후인자 log 변환 (n=416)
  "lung",         # 3. NCCTG 진행성 폐암 (n≈167)
  "veteran",      # 4. VA 폐암 임상시험 (n=137)
  "gbsg",         # 5. 독일 유방암 GBSG (n=686)
  "colon",        # 6. 대장암 보조항암요법 사망 (n≈888)
  "mgus",         # 7. MGUS 초기 코호트 (n≈176)
  "mgus2",        # 8. MGUS 확장 코호트 (n≈1,338)
  "retinopathy",  # 9. 당뇨병성 망막병증 DRS (n=394)
  "melanoma"      # 10. 덴마크 악성흑색종 (n=205)
)
#TARGET_DATASETS <- c("nwtco", "cost", "flchain", "rotterdam", "trace", "aids2") # 대형 자료 실증분석

# [특정 내장 데이터 세부 전처리 옵션]
PBC_EVENT_MODE      <- "death"  # "pbc"/"pbc5" 사건 정의: "death"(status==2) 또는 "death_or_transplant"(1,2)
PBC5_SCALE_TIME_100 <- FALSE    # TRUE: pbc5의 시간을 0~100으로 Min-Max 스케일링 (FALSE: 원래 일(day) 단위)
COLON_ETYPE         <- 2        # "colon" 사건 유형: 2 = 사망(Death), 1 = 재발(Recurrence)

# [외부 CSV 파일 설정 (TARGET_DATASETS에 "csv"를 포함할 때 사용)]
CSV_PATH        <- "C:/Users/User/Desktop/pbc_1.csv"  # 불러올 CSV 파일 전체 경로
CSV_LABEL       <- "Custom_CSV"                       # 출력 폴더/그래프 제목에 표시할 데이터 이름
CSV_ENCODING    <- "UTF-8"                            # 한글 깨짐 발생 시 "CP949" 또는 "EUC-KR"로 변경
CSV_TIME_COL    <- "time"                             # 관측 생존시간 열 이름
CSV_STATUS_COL  <- "status"                           # 사건/중도절단 지시자 열 이름
CSV_EVENT_CODE  <- 1                                  # 관심 사건(Event)을 나타내는 코드 값 (예: 1 또는 2)
CSV_COVAR_COLS  <- NULL                               # NULL이면 id/time/status 제외 전 변수 자동 사용
                                                      # 직접 지정 예: c("log_bili","albumin","log_protime","edema","age")
CSV_FACTOR_COLS <- NULL                               # 숫자 코딩이지만 범주형(더미) 처리할 열 이름 벡터 (예: c("trt","stage"))
CSV_DROP_COLS   <- c("id", "ID", "Id", "pid", "X", "")# 공변량에서 자동 제외할 식별자/행번호 열 후보

# [데이터 분할, 대규모 표본 제어 및 반복 분할(Monte Carlo 대응) 옵션]
USE_TRAIN_TEST_SPLIT <- FALSE    # TRUE: 70:30 층화 분할(Out-of-sample 평가) / FALSE: 전체 데이터 In-sample 평가
TRAIN_RATIO          <- 0.70    # 훈련 데이터 비율 (사건/중도절단 비율을 유지하는 층화 추출)
SPLIT_SEED           <- 1004    # 분할 재현성 시드
USE_COX_WARM_START   <- TRUE    # TRUE: 정규화 Cox 계수로 PGD 초기화(실데이터 수렴 안정) / FALSE: 균등 단위 벡터
MAX_N_SUBSAMPLE      <- NULL    # NULL: 전체 표본 사용 / 숫자(예: 1500) 지정 시 대규모 자료(rotterdam, flchain 등) 층화 축소
#MAX_N_SUBSAMPLE      <- 1000

RUN_GRAD_CHECK       <- TRUE    # TRUE: 첫 데이터셋에서 해석적 도함수 vs 중앙 유한차분 정밀도 자동 검증
RUN_REPEATED_SPLIT   <- TRUE   # TRUE: 모의실험의 Monte Carlo에 대응하는 반복 층화 분할 평가(R_SPLIT회) 수행
R_SPLIT              <- 30      # 반복 분할 횟수 (RUN_REPEATED_SPLIT = TRUE일 때 사용)

# [Continuous Integral Approach 및 리만 PGD 하이퍼파라미터 — 모의실험 스크립트와 동일]
Q_LOW            <- 0.10        # 적분 및 AUC 평가 하한 분위수 (사건 시간 기준 10% 분위수)
Q_HIGH           <- 0.90        # 적분 및 AUC 평가 상한 분위수 (사건 시간 기준 90% 분위수)
N_GRID_INT       <- 1000         # 리만 수치 적분 그리드 점 개수 (1000으로 상향 가능; 500에서도 0.01% 이내 정밀도)
N_GRID_AUC       <- 1000         # Time-dependent AUC 평가 시점 개수 (평가 구간 균등 분할)
AUTO_CAP_LARGE_N <- TRUE        # TRUE: 훈련 표본 n_tr > 1500인 초거대 자료에서 적분 그리드를 250으로 자동 조절(메모리/시간 보호)
BASE_H_SCALE     <- 1.5         # 동적 대역폭 스케일 계수: h_0 = BASE_H_SCALE * sd(T_used)
NORM_TIME        <- TRUE        # TRUE: 적분 구간을 [0, 1]로 선형 정규화 (일/월/년 단위 불변 -> 실데이터 필수)
USE_TANGENT_PROJ <- TRUE        # TRUE: 리만 접공간 기울기 투영 g_R = g - (beta^T g)*beta 병행
USE_BACKTRACKING <- TRUE        # TRUE: 목적함수 단조 감소 보장을 위한 보폭 반감 탐색 사용
MAX_ITER         <- 1000        # PGD 최대 반복 횟수
TOL_CONV         <- 1e-4        # 수렴 판정 기준: ||beta_new - beta_old||_2 < 1e-4

# [16개 패널티 파라미터 lambda 및 매칭 초기 학습률 alpha — 모의실험 스크립트와 100% 동일]
LAMBDA_VEC <- c(0, 0.05, 0.1, 0.5, 1, 2, 4, 8,
                16, 32, 64, 128, 256, 512, 1024, 2048)
ALPHA_VEC  <- c(0.20, 0.18, 0.16, 0.12, 0.10, 0.08, 0.05, 0.03,
                0.015, 0.008, 0.004, 0.002, 0.001, 0.0005, 0.00025, 0.00012)
stopifnot(length(LAMBDA_VEC) == length(ALPHA_VEC))

if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

# ------------------------------------------------------------------------------
# 2. 수치 안정 기본 함수 및 벡터화된 C-Index / Surrogate 함수
# ------------------------------------------------------------------------------

# 2-1. 수치 안정 로지스틱 시그모이드: sigma(x) = 1 / (1 + exp(-x))
sigmoid <- function(x) plogis(x)

# 2-2. 이중 스무딩용 일반화 시그모이드: sigma_{h(t)}(u) = 1 / (1 + exp(-u / h(t)))
sigmoid_h <- function(u, h_t = 1.0) plogis(u / h_t)

# 2-3. 수치 안정 로그-시그모이드: log(sigma(x)) = -log(1 + exp(-|x|)) + min(x, 0)
log_sigmoid <- function(x) -log1p(exp(-abs(x))) + pmin(x, 0)

# 2-4. 단위 구면 투영 연산자: Pi_{S^{p-1}}(v) = v / ||v||_2
#      회귀계수 크기(||beta||_2 = 1)를 고정해 lambda 증가에 따른 beta -> 0 퇴화 원천 차단
project_unit_sphere <- function(v) {
  nrm <- sqrt(sum(v^2))
  if (!is.finite(nrm) || nrm < 1e-12) {
    warning("영벡터에 근접하여 단위 구면 투영을 수행할 수 없습니다.")
    return(v)
  }
  as.vector(v / nrm)
}

# 2-5. 전통적 Concordance Index C(beta) (벡터화)
C_Index_beta <- function(So, beta, X) {
  T_obs  <- as.numeric(So[, 1])
  status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  if (length(ev_idx) == 0) return(NA_real_)

  eta   <- as.numeric(X %*% beta)
  mask  <- outer(T_obs[ev_idx], T_obs, "<") # TRUE iff T_j > T_i (동점 시간 제외)
  D_cnt <- sum(mask)
  if (D_cnt == 0) return(NA_real_)

  d_eta <- outer(eta[ev_idx], eta, "-")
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

# 2-7. Log-sigmoid 하한 기반 전역 Surrogate C-index C_tilde(beta) (벡터화)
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

# 2-9. 전역 Surrogate C-index의 beta 편미분 도함수 d C_tilde(beta) / d beta (BLAS 벡터화)
der_C_tilde_beta <- function(So, beta, X) {
  T_obs  <- as.numeric(So[, 1])
  status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  X_ev   <- X[ev_idx, , drop = FALSE]
  p      <- ncol(X)
  if (length(ev_idx) == 0) return(rep(0, p))

  eta    <- as.numeric(X %*% beta)
  mask   <- outer(T_obs[ev_idx], T_obs, "<") * 1.0
  D_cnt  <- sum(mask)
  if (D_cnt == 0) return(rep(0, p))

  d_eta  <- outer(eta[ev_idx], eta, "-")
  M      <- mask * sigmoid(-d_eta)
  term_x <- as.vector(crossprod(colSums(M), X) - crossprod(rowSums(M), X_ev))
  -term_x / (D_cnt * log(2))
}

# ------------------------------------------------------------------------------
# 3. Continuous Integral Approach 핵심 엔진 (Rank-1 BLAS 고속화 + 시간 정규화)
# ------------------------------------------------------------------------------

# 3-1. 특정 시점 t에서의 위험집합 크기 D*(t) 산출
get_risk_set_size <- function(T_used, status, t) {
  n_i <- sum((status == 1) & (T_used <= t))
  n_j <- sum(T_used > t)
  max(n_i * n_j, 1)
}

# 3-2. 동적 대역폭 h(t) = max(base_h / sqrt(D*(t)), 1e-4)
get_adaptive_h <- function(T_used, status, t, base_h) {
  d_star <- get_risk_set_size(T_used, status, t)
  max(base_h / sqrt(d_star), 1e-4)
}

# 3-3. 시간 축 정규화: 적분 구간 [t0, t1] -> [0, 1] 선형 매핑
#      실데이터마다 시간 단위(일/월/년)가 크게 다르므로 반드시 정규화하여 패널티 스케일을 통일함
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

# 3-4. 이중 스무딩 시간 가중치 사전 계산 (Rank-1 BLAS 캐시)
#      beta에 무관한 시그모이드 가중치 행렬(sig_ti, sig_tj)과 분모(D, D')를 1회만 계산하여
#      16개 lambda 전체 최적화 과정에서 재사용함
precompute_integral_weights <- function(So, time.sort,
                                        base_h_scale = BASE_H_SCALE,
                                        normalize_time = NORM_TIME) {
  n_time <- length(time.sort)
  T_obs  <- as.numeric(So[, 1])
  status <- as.numeric(So[, 2])
  ev_idx <- which(status == 1)
  n_e    <- length(ev_idx)

  if (n_time < 2 || n_e == 0) {
    return(list(valid = FALSE, ev_idx = ev_idx))
  }

  ts     <- prepare_time_scale(T_obs, time.sort, normalize_time = normalize_time)
  T_used <- ts$T_used
  grid_u <- ts$grid_used
  T_ev_u <- T_used[ev_idx]
  base_h <- base_h_scale * sd(T_used)

  dt_vec <- diff(grid_u)
  t_mids <- 0.5 * (grid_u[-n_time] + grid_u[-1L])
  h_vec  <- vapply(t_mids, function(tm) get_adaptive_h(T_used, status, tm, base_h), numeric(1))

  sig_ti  <- plogis(outer(t_mids, T_ev_u, "-") / h_vec)  # M x n_e
  sig_tj  <- plogis(outer(-t_mids, T_used, "+") / h_vec) # M x n
  sig_ti2 <- sig_ti * sig_ti
  sig_tj2 <- sig_tj * sig_tj

  sum_i  <- rowSums(sig_ti)
  sum_j  <- rowSums(sig_tj)
  D_vec  <- sum_i * sum_j
  keep   <- D_vec >= 1e-12
  if (!any(keep)) {
    return(list(valid = FALSE, ev_idx = ev_idx))
  }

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

# 3-5. 적분 패널티 P(beta) 및 편미분 grad_beta P(beta) 동시 계산 (BLAS 단일 패스)
compute_penalty_and_grad <- function(So, beta, X, time.sort,
                                     base_h_scale = BASE_H_SCALE,
                                     normalize_time = NORM_TIME,
                                     need_grad = TRUE,
                                     cache = NULL) {
  p <- ncol(X)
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

  eta   <- as.numeric(X %*% beta)
  d_eta <- outer(eta[ev_idx], eta, "-")
  S_mat <- 1 + log_sigmoid(d_eta) / log2_val

  A1    <- cache$sig_ti %*% S_mat
  A2    <- cache$sig_ti2 %*% S_mat
  N_vec <- rowSums(A1 * cache$sig_tj)
  Np_v  <- (rowSums(A1 * cache$sig_tj2) - rowSums(A2 * cache$sig_tj)) / cache$h_vec

  c_prime <- (Np_v * cache$D_vec - N_vec * cache$D_prime) / (cache$D_vec^2)
  P_val   <- sum(cache$dt_vec * (c_prime^2))

  if (!need_grad) {
    return(list(P_val = P_val, grad_P = NULL))
  }

  w1    <- 2 * cache$dt_vec * c_prime / (cache$h_vec * cache$D_vec)
  w2    <- -2 * cache$dt_vec * c_prime * cache$D_prime / (cache$D_vec^2)
  B_mat <- crossprod(cache$sig_ti * w1, cache$sig_tj2) -
           crossprod(cache$sig_ti2 * w1, cache$sig_tj) +
           crossprod(cache$sig_ti * w2, cache$sig_tj)

  M_mat  <- B_mat * sigmoid(-d_eta)
  grad_P <- -as.vector(crossprod(colSums(M_mat), X) - crossprod(rowSums(M_mat), X_ev)) / log2_val

  list(P_val = P_val, grad_P = grad_P)
}

# 3-6. 기존 코드 호환용 래퍼 함수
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

# ------------------------------------------------------------------------------
# 4. 해석적 도함수 vs 중앙 유한차분(Finite Difference) 검증 함수
# ------------------------------------------------------------------------------
check_gradient_fd <- function(So, X, time.sort, base_h_scale = BASE_H_SCALE,
                              normalize_time = NORM_TIME, eps = 1e-6, cache = NULL) {
  p         <- ncol(X)
  beta_test <- project_unit_sphere(seq(1, p) - mean(seq(1, p)) + 0.3)

  if (is.null(cache)) {
    cache <- precompute_integral_weights(So, time.sort, base_h_scale, normalize_time)
  }

  g_c_ana <- der_C_tilde_beta(So, beta_test, X)
  g_c_num <- vapply(seq_len(p), function(k) {
    ek <- numeric(p); ek[k] <- eps
    (C_tilde_beta(So, beta_test + ek, X) - C_tilde_beta(So, beta_test - ek, X)) / (2 * eps)
  }, numeric(1))
  err_c <- max(abs(g_c_ana - g_c_num))

  g_p_ana <- compute_penalty_and_grad(So, beta_test, X, time.sort,
                                      base_h_scale, normalize_time, TRUE, cache)$grad_P
  g_p_num <- vapply(seq_len(p), function(k) {
    ek <- numeric(p); ek[k] <- eps
    (sum_C_tilde_t_beta(So, beta_test + ek, X, time.sort, base_h_scale, normalize_time, cache) -
       sum_C_tilde_t_beta(So, beta_test - ek, X, time.sort, base_h_scale, normalize_time, cache)) / (2 * eps)
  }, numeric(1))
  err_p <- max(abs(g_p_ana - g_p_num))

  cat(sprintf("[Gradient Check] d(C_tilde)/dbeta max abs error = %.3e\n", err_c))
  cat(sprintf("[Gradient Check] d(Penalty)/dbeta max abs error = %.3e\n", err_p))
  invisible(list(err_c_tilde = err_c, err_penalty = err_p))
}

# ------------------------------------------------------------------------------
# 5. 리만 단위 구면 투영 경사하강법 (Riemannian PGD)
# ------------------------------------------------------------------------------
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
  X        <- as.matrix(X)
  p        <- ncol(X)
  beta_old <- if (is.null(beta_init)) project_unit_sphere(rep(1, p)) else project_unit_sphere(beta_init)

  if (lambda > 0 && is.null(cache)) {
    cache <- precompute_integral_weights(So, time.sort,
                                         base_h_scale = base_h_scale,
                                         normalize_time = normalize_time)
  }

  n_iter   <- 0L
  bt_total <- 0L

  for (iter in seq_len(max_iter)) {
    n_iter <- iter

    c_old  <- C_tilde_beta(So, beta_old, X)
    gc_old <- der_C_tilde_beta(So, beta_old, X)
    if (lambda == 0) {
      pg_old <- list(P_val = 0, grad_P = rep(0, p))
    } else {
      pg_old <- compute_penalty_and_grad(So, beta_old, X, time.sort,
                                         base_h_scale = base_h_scale,
                                         normalize_time = normalize_time,
                                         need_grad = TRUE, cache = cache)
    }

    U_old  <- -c_old + lambda * pg_old$P_val
    grad_U <- -gc_old + lambda * pg_old$grad_P

    # 리만 접공간 투영: 법선 성분 제거로 큰 lambda 구간에서도 반구 반전 방지
    if (use_tangent_proj) {
      grad_U <- grad_U - sum(beta_old * grad_U) * beta_old
    }

    # 사영 수축(Projective Retraction) 및 Backtracking 단조 감소 탐색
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
      beta_new <- if (bt_ok) beta_cand else beta_old
    } else {
      beta_new <- beta_cand
    }

    diff <- sqrt(sum((beta_new - beta_old)^2))
    if (!is.finite(diff)) {
      warning(sprintf("반복 %d에서 NaN/Inf 발생 -> 알고리즘 중단", iter))
      break
    }
    if (verbose && (iter == 1 || iter %% 25 == 0 || diff < tol)) {
      cat(sprintf("  iter=%3d | step=%.5f | diff=%.3e | U=%.5f\n", iter, step, diff, U_old))
    }

    beta_old <- beta_new
    if (diff < tol) break
  }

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
    U_final       = -final_Ct + lambda * final_P
  )
}

# ------------------------------------------------------------------------------
# 6. 실데이터 카탈로그 로더 (16개 R 패키지 내장 생존자료 + 외부 CSV 범용 지원)
# ------------------------------------------------------------------------------

# 6-1. 패키지 네임스페이스 안전 데이터 로드 도우미
#      survival >= 3.x의 lazy-loading(cancer 번들 포함) 및 일반 CRAN 패키지 data() 모두 대응
fetch_pkg_dataset <- function(pkg, obj_name) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("'%s' 데이터셋을 사용하려면 '%s' 패키지가 필요합니다. install.packages('%s') 실행 후 재시도하세요.",
                 obj_name, pkg, pkg))
  }
  ns <- asNamespace(pkg)
  if (exists(obj_name, envir = ns, inherits = FALSE)) {
    return(get(obj_name, envir = ns, inherits = FALSE))
  }
  e <- new.env(parent = emptyenv())
  suppressWarnings(data(list = obj_name, package = pkg, envir = e))
  if (exists(obj_name, envir = e, inherits = FALSE)) {
    return(get(obj_name, envir = e, inherits = FALSE))
  }
  if (pkg == "survival") {
    suppressWarnings(data(list = "cancer", package = "survival", envir = e))
    if (exists(obj_name, envir = e, inherits = FALSE)) {
      return(get(obj_name, envir = e, inherits = FALSE))
    }
  }
  stop(sprintf("'%s' 패키지에서 '%s' 객체를 찾을 수 없습니다.", pkg, obj_name))
}

# 6-2. 통합 생존 데이터셋 로더 & 공통 전처리 파이프라인
#      - 모든 데이터셋을 동일한 반환 구조 list(name, label, time, status, X_raw)로 정규화함
#      - 결측치 제거, 비양수 시간(pbc5 0~100 스케일 시 >=0 허용) 정리, 단일 수준 변수 제거,
#        범주형 더미 인코딩(model.matrix), 시간 오름차순 정렬을 일괄 수행
load_survival_dataset <- function(source_type) {
  allow_zero_time <- FALSE # 기본값: time > 0 (pbc5 0~100 스케일 또는 CSV 0 포함 시 자동 조정)

  if (source_type == "csv") {
    # [17] 외부 사용자 CSV 파일 로드
    if (!file.exists(CSV_PATH)) {
      stop("지정한 CSV 파일을 찾을 수 없습니다: ", CSV_PATH)
    }
    raw_df <- read.csv(CSV_PATH, header = TRUE, sep = ",",
                       stringsAsFactors = FALSE, check.names = FALSE,
                       fileEncoding = CSV_ENCODING)
    if (!all(c(CSV_TIME_COL, CSV_STATUS_COL) %in% names(raw_df))) {
      stop(sprintf("CSV에 시간 열('%s') 또는 상태 열('%s')이 존재하지 않습니다.",
                   CSV_TIME_COL, CSV_STATUS_COL))
    }
    time_v   <- as.numeric(raw_df[[CSV_TIME_COL]])
    status_v <- as.integer(raw_df[[CSV_STATUS_COL]] == CSV_EVENT_CODE)

    cov_names <- if (is.null(CSV_COVAR_COLS)) {
      setdiff(names(raw_df), c(CSV_TIME_COL, CSV_STATUS_COL, CSV_DROP_COLS))
    } else {
      CSV_COVAR_COLS
    }
    cov_df <- raw_df[, cov_names, drop = FALSE]
    if (!is.null(CSV_FACTOR_COLS)) {
      for (fc in intersect(CSV_FACTOR_COLS, names(cov_df))) {
        cov_df[[fc]] <- factor(cov_df[[fc]])
      }
    }
    allow_zero_time <- TRUE
    data_label      <- sprintf("%s (%s)", CSV_LABEL, basename(CSV_PATH))

  } else if (source_type == "pbc") {
    # [1] Mayo Clinic PBC 전체 17개 공변량 (survival::pbc)
    raw_df   <- fetch_pkg_dataset("survival", "pbc")
    time_v   <- as.numeric(raw_df$time)
    status_v <- if (PBC_EVENT_MODE == "death") {
      as.integer(raw_df$status == 2) # 0=중도절단, 1=간이식(중도절단 취급), 2=사망(사건)
    } else {
      as.integer(raw_df$status %in% c(1, 2))
    }
    cov_df <- raw_df[, c("trt", "age", "sex", "ascites", "hepato", "spiders", "edema",
                         "bili", "chol", "albumin", "copper", "alk.phos", "ast",
                         "trig", "platelet", "protime", "stage"), drop = FALSE]
    cov_df$trt <- factor(cov_df$trt)
    cov_df$sex <- factor(cov_df$sex)
    data_label <- sprintf("survival::pbc 17-var (%s)", PBC_EVENT_MODE)

  } else if (source_type == "pbc5") {
    # [2] Mayo Clinic PBC 5대 핵심 예후인자 모형 (Fleming & Harrington 표준 log 변환)
    raw_df   <- fetch_pkg_dataset("survival", "pbc")
    raw_df   <- raw_df[!is.na(raw_df$protime), , drop = FALSE] # n = 416
    time_v   <- as.numeric(raw_df$time)
    if (PBC5_SCALE_TIME_100) {
      time_v          <- 100 * (time_v - min(time_v)) / (max(time_v) - min(time_v))
      allow_zero_time <- TRUE
    }
    status_v <- if (PBC_EVENT_MODE == "death") {
      as.integer(raw_df$status == 2)
    } else {
      as.integer(raw_df$status %in% c(1, 2))
    }
    cov_df <- data.frame(
      log_bili    = log(raw_df$bili),
      albumin     = raw_df$albumin,
      log_protime = log(raw_df$protime),
      edema       = raw_df$edema,
      age         = raw_df$age
    )
    data_label <- sprintf("survival::pbc 5-var log (%s)", PBC_EVENT_MODE)

  } else if (source_type == "lung") {
    # [3] NCCTG 진행성 폐암 코호트 (survival::lung)
    raw_df     <- fetch_pkg_dataset("survival", "lung")
    time_v     <- as.numeric(raw_df$time)
    status_v   <- as.integer(raw_df$status == 2) # 1=중도절단, 2=사망
    cov_df     <- raw_df[, c("age", "sex", "ph.ecog", "ph.karno", "pat.karno",
                             "meal.cal", "wt.loss"), drop = FALSE]
    cov_df$sex <- factor(cov_df$sex)
    data_label <- "survival::lung (NCCTG Lung Cancer)"

  } else if (source_type == "veteran") {
    # [4] 미국 재향군인병원(VA) 폐암 임상시험 (survival::veteran)
    raw_df       <- fetch_pkg_dataset("survival", "veteran")
    time_v       <- as.numeric(raw_df$time)
    status_v     <- as.integer(raw_df$status == 1)
    cov_df       <- raw_df[, c("trt", "celltype", "karno", "diagtime", "age", "prior"), drop = FALSE]
    cov_df$trt   <- factor(cov_df$trt)
    cov_df$prior <- factor(cov_df$prior)
    data_label   <- "survival::veteran (VA Lung Cancer)"

  } else if (source_type == "gbsg") {
    # [5] 독일 유방암 연구그룹(GBSG) 무재발 생존 자료 (survival::gbsg)
    raw_df        <- fetch_pkg_dataset("survival", "gbsg")
    time_v        <- as.numeric(raw_df$rfstime)
    status_v      <- as.integer(raw_df$status == 1) # 1=재발 또는 사망
    cov_df        <- raw_df[, c("age", "meno", "size", "grade", "nodes",
                                "pgr", "er", "hormon"), drop = FALSE]
    cov_df$meno   <- factor(cov_df$meno)
    cov_df$grade  <- factor(cov_df$grade)
    cov_df$hormon <- factor(cov_df$hormon)
    data_label    <- "survival::gbsg (German Breast Cancer RFS)"

  } else if (source_type == "colon") {
    # [6] 대장암 보조항암요법 임상시험 (survival::colon; 환자당 2행이므로 etype 필터 필수)
    raw_df        <- fetch_pkg_dataset("survival", "colon")
    raw_df        <- raw_df[raw_df$etype == COLON_ETYPE, , drop = FALSE]
    time_v        <- as.numeric(raw_df$time)
    status_v      <- as.integer(raw_df$status == 1)
    # node4는 nodes > 4의 파생 지표이므로 다중공선성 방지를 위해 제외
    cov_df        <- raw_df[, c("rx", "sex", "age", "obstruct", "perfor", "adhere",
                                "nodes", "differ", "extent", "surg"), drop = FALSE]
    cov_df$rx     <- factor(cov_df$rx)
    cov_df$sex    <- factor(cov_df$sex)
    cov_df$differ <- factor(cov_df$differ)
    cov_df$extent <- factor(cov_df$extent)
    data_label    <- sprintf("survival::colon (etype=%d)", COLON_ETYPE)

  } else if (source_type == "mgus") {
    # [7] MGUS 초기 코호트 (survival::mgus; 기저 시점 공변량만 사용, pcdx/pctime 제외)
    raw_df     <- fetch_pkg_dataset("survival", "mgus")
    time_v     <- as.numeric(raw_df$futime)
    status_v   <- as.integer(raw_df$death == 1)
    cov_df     <- raw_df[, c("age", "sex", "dxyr", "alb", "creat", "hgb", "mspike"), drop = FALSE]
    cov_df$sex <- factor(cov_df$sex)
    data_label <- "survival::mgus (MGUS Cohort 1)"

  } else if (source_type == "mgus2") {
    # [8] MGUS 확장 자연사 코호트 (survival::mgus2; ptime/pstat 미래정보 제외)
    raw_df     <- fetch_pkg_dataset("survival", "mgus2")
    time_v     <- as.numeric(raw_df$futime)
    status_v   <- as.integer(raw_df$death == 1)
    cov_df     <- raw_df[, c("age", "sex", "dxyr", "hgb", "creat", "mspike"), drop = FALSE]
    cov_df$sex <- factor(cov_df$sex)
    data_label <- "survival::mgus2 (MGUS Cohort 2)"

  } else if (source_type == "retinopathy") {
    # [9] 당뇨병성 망막병증(DRS) 시력 상실 시간 자료 (survival::retinopathy)
    raw_df       <- fetch_pkg_dataset("survival", "retinopathy")
    time_v       <- as.numeric(raw_df$futime)
    status_v     <- as.integer(raw_df$status == 1)
    cov_df       <- raw_df[, c("laser", "eye", "age", "type", "trt", "risk"), drop = FALSE]
    cov_df$laser <- factor(cov_df$laser)
    cov_df$eye   <- factor(cov_df$eye)
    cov_df$type  <- factor(cov_df$type)
    cov_df$trt   <- factor(cov_df$trt)
    data_label   <- "survival::retinopathy (Diabetic Retinopathy)"

  } else if (source_type == "melanoma") {
    # [10] 덴마크 악성흑색종 수술 후 코호트 (MASS::Melanoma)
    raw_df       <- fetch_pkg_dataset("MASS", "Melanoma")
    time_v       <- as.numeric(raw_df$time)
    status_v     <- as.integer(raw_df$status == 1) # 1=흑색종 사망, 2=생존, 3=타원인 사망(중도절단)
    cov_df       <- raw_df[, c("sex", "age", "year", "thickness", "ulcer"), drop = FALSE]
    cov_df$sex   <- factor(cov_df$sex)
    cov_df$ulcer <- factor(cov_df$ulcer)
    data_label   <- "MASS::Melanoma (Malignant Melanoma)"

  } else if (source_type == "rotterdam") {
    # [11] 네덜란드 로테르담 유방암 코호트 (survival::rotterdam; rtime/recur 제외)
    raw_df        <- fetch_pkg_dataset("survival", "rotterdam")
    time_v        <- as.numeric(raw_df$dtime)
    status_v      <- as.integer(raw_df$death == 1)
    cov_df        <- raw_df[, c("year", "age", "meno", "size", "grade", "nodes",
                                "pgr", "er", "hormon", "chemo"), drop = FALSE]
    cov_df$meno   <- factor(cov_df$meno)
    cov_df$size   <- factor(cov_df$size)
    cov_df$grade  <- factor(cov_df$grade)
    cov_df$hormon <- factor(cov_df$hormon)
    cov_df$chemo  <- factor(cov_df$chemo)
    data_label    <- "survival::rotterdam (Rotterdam Breast Cancer)"

  } else if (source_type == "aids2") {
    # [12] 호주 AIDS 생존 코호트 (MASS::Aids2; 생존기간 = death - diag)
    raw_df         <- fetch_pkg_dataset("MASS", "Aids2")
    time_v         <- as.numeric(raw_df$death - raw_df$diag)
    status_v       <- as.integer(as.character(raw_df$status) == "D") # "D"=사망, "A"=생존
    cov_df         <- raw_df[, c("state", "sex", "T.categ", "age"), drop = FALSE]
    cov_df$state   <- factor(cov_df$state)
    cov_df$sex     <- factor(cov_df$sex)
    cov_df$T.categ <- factor(cov_df$T.categ)
    data_label     <- "MASS::Aids2 (Australian AIDS Survival)"

  } else if (source_type == "nwtco") {
    # [13] 미국 소아 윌름스 종양 연구(NWTS) (survival::nwtco)
    raw_df        <- fetch_pkg_dataset("survival", "nwtco")
    time_v        <- as.numeric(raw_df$edrel)
    status_v      <- as.integer(raw_df$rel == 1) # 1=재발
    cov_df        <- raw_df[, c("instit", "histol", "stage", "study", "age"), drop = FALSE]
    cov_df$instit <- factor(cov_df$instit)
    cov_df$histol <- factor(cov_df$histol)
    cov_df$stage  <- factor(cov_df$stage)
    cov_df$study  <- factor(cov_df$study)
    data_label    <- "survival::nwtco (National Wilms Tumor)"

  } else if (source_type == "flchain") {
    # [14] 올름스테드 카운티 혈청 유리경쇄(FLC) 사망 코호트 (survival::flchain)
    raw_df      <- fetch_pkg_dataset("survival", "flchain")
    time_v      <- as.numeric(raw_df$futime)
    status_v    <- as.integer(raw_df$death == 1)
    # chapter(사후 사인) 및 flc.grp(kappa+lambda 파생 구간) 제외
    cov_df      <- raw_df[, c("age", "sex", "sample.yr", "kappa", "lambda",
                              "creatinine", "mgus"), drop = FALSE]
    names(cov_df)[names(cov_df) == "lambda"] <- "flc_lambda"   # <-- 이 한 줄 추가
    cov_df$sex  <- factor(cov_df$sex)
    cov_df$mgus <- factor(cov_df$mgus)
    data_label  <- "survival::flchain (Free Light Chain)"

  } else if (source_type == "cost") {
    # [15] 코펜하겐 뇌졸중 코호트 (pec::cost — pec 패키지 설치 시 사용 가능)
    raw_df     <- fetch_pkg_dataset("pec", "cost")
    time_v     <- as.numeric(raw_df$time)
    status_v   <- as.integer(raw_df$status == 1)
    cov_df     <- raw_df[, setdiff(names(raw_df), c("time", "status")), drop = FALSE]
    data_label <- "pec::cost (Copenhagen Stroke Study)"

  } else if (source_type == "trace") {
    # [16] 덴마크 급성심근경색 코호트 (timereg::TRACE — timereg 패키지 설치 시 사용 가능)
    raw_df          <- fetch_pkg_dataset("timereg", "TRACE")
    time_v          <- as.numeric(raw_df$time)
    status_v        <- as.integer(raw_df$status == 9) # TRACE: 9=사망, 0=중도절단
    cov_df          <- raw_df[, c("age", "sex", "wmi", "chf", "diabetes", "vf"), drop = FALSE]
    cov_df$sex      <- factor(cov_df$sex)
    cov_df$chf      <- factor(cov_df$chf)
    cov_df$diabetes <- factor(cov_df$diabetes)
    cov_df$vf       <- factor(cov_df$vf)
    data_label      <- "timereg::TRACE (Acute Myocardial Infarction)"

  } else {
    stop("지원하지 않는 데이터셋 이름입니다: ", source_type)
  }

  # 문자형·논리형 변수를 factor로 자동 변환
  for (cn in names(cov_df)) {
    if (is.character(cov_df[[cn]]) || is.logical(cov_df[[cn]])) {
      cov_df[[cn]] <- factor(cov_df[[cn]])
    }
  }

  # 결측치 및 비유효 생존시간 제거 후 시간 오름차순 정렬
  full_df <- data.frame(time = time_v, status = status_v, cov_df, check.names = FALSE)
  n_raw   <- nrow(full_df)
  full_df <- na.omit(full_df)
  if (allow_zero_time) {
    full_df <- full_df[is.finite(full_df$time) & full_df$time >= 0, , drop = FALSE]
  } else {
    full_df <- full_df[is.finite(full_df$time) & full_df$time > 0, , drop = FALSE]
  }

  # (선택) 초거대 데이터셋에 대한 층화 표본 축소(MAX_N_SUBSAMPLE 지정 시에만 작동)
  if (!is.null(MAX_N_SUBSAMPLE) && nrow(full_df) > MAX_N_SUBSAMPLE) {
    set.seed(SPLIT_SEED)
    idx1 <- which(full_df$status == 1)
    idx0 <- which(full_df$status == 0)
    n1   <- round(MAX_N_SUBSAMPLE * length(idx1) / nrow(full_df))
    n0   <- MAX_N_SUBSAMPLE - n1
    sub_i   <- sort(c(sample(idx1, min(n1, length(idx1))),
                      sample(idx0, min(n0, length(idx0)))))
    full_df <- full_df[sub_i, , drop = FALSE]
    cat(sprintf("[안내] %s 표본 크기가 커서 층화 서브샘플링 적용: n -> %d\n", source_type, nrow(full_df)))
  }

  full_df <- full_df[order(full_df$time), , drop = FALSE]
  rownames(full_df) <- NULL

  # 설계행렬(Design Matrix) 생성: 절편 제거 및 범주형 더미 인코딩
  cov_clean <- full_df[, setdiff(names(full_df), c("time", "status")), drop = FALSE]
  valid_cov <- vapply(cov_clean, function(col) length(unique(col)) > 1L, logical(1))
  if (any(!valid_cov)) {
    cat("단일 값 변수 제거:", paste(names(cov_clean)[!valid_cov], collapse = ", "), "\n")
    cov_clean <- cov_clean[, valid_cov, drop = FALSE]
  }
  X_raw  <- model.matrix(~ ., data = cov_clean)[, -1, drop = FALSE]
  n_ties <- sum(duplicated(full_df$time[full_df$status == 1]))

  cat("\n====================================================================\n")
  cat(sprintf(" 데이터셋 [%s]: %s\n", source_type, data_label))
  cat(sprintf(" 원본 n=%d -> 전처리 후 n=%d | 공변량(더미 포함) p=%d\n",
              n_raw, nrow(full_df), ncol(X_raw)))
  cat(sprintf(" 사건 수=%d (%.1f%%) | 중도절단율=%.1f%% | 사건시간 동점 수=%d\n",
              sum(full_df$status == 1), 100 * mean(full_df$status == 1),
              100 * mean(1 - full_df$status), n_ties))
  cat(sprintf(" 관측 시간 범위: [%.2f, %.2f] | 중앙값=%.2f\n",
              min(full_df$time), max(full_df$time), median(full_df$time)))
  cat("====================================================================\n")

  list(
    name   = source_type,
    label  = data_label,
    time   = full_df$time,
    status = full_df$status,
    X_raw  = X_raw
  )
}

# 6-3. 훈련셋 기준 Z-표준화 (단위 구면 PGD에서 변수 스케일 편향 차단 + 테스트셋 누수 방지)
standardize_train_test <- function(X_train, X_test = NULL) {
  sds  <- apply(X_train, 2, sd)
  keep <- is.finite(sds) & sds > 1e-12
  if (any(!keep)) {
    cat("표준편차 0 열 제거:", paste(colnames(X_train)[!keep], collapse = ", "), "\n")
    X_train <- X_train[, keep, drop = FALSE]
    if (!is.null(X_test)) X_test <- X_test[, keep, drop = FALSE]
    sds <- sds[keep]
  }
  mu <- colMeans(X_train)
  X_tr_sc <- as.matrix(scale(X_train, center = mu, scale = sds))
  attr(X_tr_sc, "scaled:center") <- NULL
  attr(X_tr_sc, "scaled:scale")  <- NULL

  X_te_sc <- if (!is.null(X_test)) {
    tmp_sc <- as.matrix(scale(X_test, center = mu, scale = sds))
    attr(tmp_sc, "scaled:center") <- NULL
    attr(tmp_sc, "scaled:scale")  <- NULL
    tmp_sc
  } else {
    NULL
  }
  list(X_train = X_tr_sc, X_test = X_te_sc, center = mu, scale = sds)
}

# 6-4. 사건/중도절단 비율을 보존하는 층화(Stratified) Train/Test 분할
stratified_split <- function(status, train_ratio = 0.70, seed = 1004) {
  set.seed(seed)
  idx1 <- which(status == 1)
  idx0 <- which(status == 0)
  tr1  <- sample(idx1, size = round(length(idx1) * train_ratio))
  tr0  <- sample(idx0, size = round(length(idx0) * train_ratio))
  sort(c(tr1, tr0))
}

# ------------------------------------------------------------------------------
# 7. 평가, 단일 실데이터 분석 실행 및 5종 시각화 함수
# ------------------------------------------------------------------------------

# 7-1. 회귀계수 beta에 대한 C-index, 적분 패널티, IPCW Time-dependent AUC 산출
evaluate_risk_score <- function(So, X, beta, eval_times, time_grid_int,
                                base_h_scale = BASE_H_SCALE,
                                normalize_time = NORM_TIME,
                                cache = NULL) {
  marker  <- as.numeric(X %*% beta)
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
    mean_AUC  = if (any(ok)) mean(auc_vec[ok]) else NA_real_,
    sd_AUC    = if (sum(ok) >= 2) sd(auc_vec[ok]) else NA_real_,
    auc_start = if (any(ok)) auc_vec[which(ok)[1]] else NA_real_,
    auc_end   = if (any(ok)) auc_vec[tail(which(ok), 1)] else NA_real_,
    slope_AUC = slope_auc,
    n_valid   = sum(ok)
  )
}

# 7-2. 단일 실데이터에 대해 모의실험과 동일한 전체 분석 파이프라인 수행
run_single_real_dataset <- function(ds_name, is_first_ds = FALSE, make_plots = TRUE) {
  t_start <- proc.time()[["elapsed"]]
  ds      <- load_survival_dataset(ds_name)

  # 데이터셋 전용 하위 저장 폴더 생성 (예: .../empirical result/gbsg/)
  sub_dir <- file.path(OUT_DIR, ifelse(ds_name == "csv", CSV_LABEL, ds_name))
  if (!dir.exists(sub_dir)) dir.create(sub_dir, recursive = TRUE)

  # (1) 층화 Train/Test 분할 및 훈련셋 기준 Z-표준화
  if (USE_TRAIN_TEST_SPLIT) {
    tr_idx <- stratified_split(ds$status, train_ratio = TRAIN_RATIO, seed = SPLIT_SEED)
    te_idx <- setdiff(seq_along(ds$time), tr_idx)

    sc   <- standardize_train_test(ds$X_raw[tr_idx, , drop = FALSE],
                                   ds$X_raw[te_idx, , drop = FALSE])
    X_tr <- sc$X_train; T_tr <- ds$time[tr_idx]; st_tr <- ds$status[tr_idx]
    X_te <- sc$X_test;  T_te <- ds$time[te_idx]; st_te <- ds$status[te_idx]

    # 관측 시간 오름차순 정렬 보장
    ord_tr <- order(T_tr); X_tr <- X_tr[ord_tr, , drop = FALSE]; T_tr <- T_tr[ord_tr]; st_tr <- st_tr[ord_tr]
    ord_te <- order(T_te); X_te <- X_te[ord_te, , drop = FALSE]; T_te <- T_te[ord_te]; st_te <- st_te[ord_te]

    So_tr <- Surv(T_tr, st_tr == 1)
    So_te <- Surv(T_te, st_te == 1)
    cat(sprintf("[분할 완료] Train n=%d (사건 %d) | Test n=%d (사건 %d)\n",
                nrow(X_tr), sum(st_tr == 1), nrow(X_te), sum(st_te == 1)))
    if (sum(st_te == 1) < 25) {
      message(sprintf("[참고] '%s' 테스트셋 사건 수(%d건)가 다소 적습니다. 곡선이 거칠면 USE_TRAIN_TEST_SPLIT <- FALSE 또는 RUN_REPEATED_SPLIT <- TRUE를 권장합니다.",
                      ds_name, sum(st_te == 1)))
    }
  } else {
    sc    <- standardize_train_test(ds$X_raw)
    X_tr  <- sc$X_train; T_tr <- ds$time; st_tr <- ds$status
    X_te  <- X_tr;       T_te <- T_tr;    st_te <- st_tr
    So_tr <- Surv(T_tr, st_tr == 1)
    So_te <- So_tr
    cat("[전체 데이터 모드] Train == Test (모의실험과 동일한 In-sample 평가)\n")
  }

  cov_names <- colnames(X_tr)
  p         <- ncol(X_tr)

  # (2) 적분 그리드(time_grid_int) 및 AUC 평가 그리드(eval_times) 산출
  #     초거대 데이터(n_tr > 1500)는 AUTO_CAP_LARGE_N 옵션에 따라 적분 그리드를 안전 캡 적용
  n_grid_int_eff <- if (AUTO_CAP_LARGE_N && nrow(X_tr) > 1500) min(N_GRID_INT, 250L) else N_GRID_INT
  tr_bounds      <- as.numeric(quantile(T_tr[st_tr == 1], probs = c(Q_LOW, Q_HIGH)))
  time_grid_int  <- seq(tr_bounds[1], tr_bounds[2], length.out = n_grid_int_eff)

  te_bounds <- as.numeric(quantile(T_te[st_te == 1], probs = c(Q_LOW, Q_HIGH)))
  eval_low  <- max(tr_bounds[1], te_bounds[1])
  eval_high <- min(tr_bounds[2], te_bounds[2])
  if (eval_low >= eval_high) {
    eval_low  <- te_bounds[1]
    eval_high <- te_bounds[2]
  }
  eval_times <- seq(eval_low, eval_high, length.out = N_GRID_AUC)
  cat(sprintf("적분 구간 [q%.0f, q%.0f]: [%.2f, %.2f] (격자 %d) | 평가 구간: [%.2f, %.2f] (시점 %d)\n",
              Q_LOW * 100, Q_HIGH * 100, tr_bounds[1], tr_bounds[2], n_grid_int_eff,
              eval_low, eval_high, N_GRID_AUC))

  # (3) 훈련셋 기준 적분 가중치 Rank-1 캐시 1회 사전 계산
  int_cache_tr <- precompute_integral_weights(So_tr, time_grid_int,
                                              base_h_scale = BASE_H_SCALE,
                                              normalize_time = NORM_TIME)
  int_cache_te <- if (USE_TRAIN_TEST_SPLIT) {
    precompute_integral_weights(So_te, time_grid_int,
                                base_h_scale = BASE_H_SCALE,
                                normalize_time = NORM_TIME)
  } else {
    int_cache_tr
  }

  # (4) 해석적 기울기 vs 중앙 유한차분 정밀도 검증 (첫 데이터셋 1회 실행)
  if (RUN_GRAD_CHECK && is_first_ds) {
    check_gradient_fd(So_tr, X_tr, time_grid_int,
                      base_h_scale = BASE_H_SCALE,
                      normalize_time = NORM_TIME,
                      cache = int_cache_tr)
  }

  # (5) 기준 모형(Case 00: Cox PH) 적합 및 Schoenfeld 잔차 기반 비례위험 가정 검정(cox.zph)
  #     열 이름 특수문자 파싱 오류 방지를 위해 임시 열 이름 V1..Vp 부여 후 결과 표에 원래 이름 복원
  df_cox_tr        <- as.data.frame(X_tr)
  names(df_cox_tr) <- paste0("V", seq_len(p))
  cox_fit          <- coxph(So_tr ~ ., data = df_cox_tr)

  zph_fit <- tryCatch({
    zf <- cox.zph(cox_fit)
    if (nrow(zf$table) >= p) rownames(zf$table)[seq_len(p)] <- cov_names
    zf
  }, error = function(e) {
    message("[주의] cox.zph 계산 건너뜀: ", conditionMessage(e))
    NULL
  })

  if (!is.null(zph_fit)) {
    cat("\n[비례위험(PH) 가정 검정 (Schoenfeld 잔차) — p < 0.05 변수는 시간 의존적 효과 존재 가능]\n")
    print(round(zph_fit$table, 4))
    write.csv(as.data.frame(zph_fit$table), file.path(sub_dir, "cox_zph_diagnostics.csv"))

    # Plot 4: 비례위험 위반 정도가 가장 큰 상위 4개 변수 Schoenfeld 잔차 플롯 저장
    if (make_plots) {
      png(file.path(sub_dir, paste0("plot4_cox_zph_", ds_name, ".png")),
          width = 1100, height = 820, res = 130)
      zph_pvals <- zph_fit$table[seq_len(min(p, nrow(zph_fit$table) - 1L)), "p"]
      top_idx   <- order(zph_pvals)[seq_len(min(4L, length(zph_pvals)))]
      par(mfrow = c(2, 2))
      for (k in top_idx) {
        tryCatch({
          plot(zph_fit[k], main = sprintf("PH Check: %s (p=%.4f)", cov_names[k], zph_pvals[k]))
          abline(h = 0, col = "red", lty = 2)
        }, error = function(e) {
          plot.new(); title(main = sprintf("%s (plot skipped)", cov_names[k]))
        })
      }
      par(mfrow = c(1, 1))
      dev.off()
    }
  }

  # Cox 계수 단위 구면 정규화 및 성능 평가
  cox_coef      <- as.numeric(coef(cox_fit)); cox_coef[!is.finite(cox_coef)] <- 0
  beta_cox_unit <- project_unit_sphere(cox_coef)
  ev_cox_tr     <- evaluate_risk_score(So_tr, X_tr, beta_cox_unit, eval_times, time_grid_int, cache = int_cache_tr)
  ev_cox_te     <- evaluate_risk_score(So_te, X_te, beta_cox_unit, eval_times, time_grid_int, cache = int_cache_te)

  # (6) 16개 (lambda, alpha) 쌍에 대해 리만 PGD + Continuous Integral Penalty 일괄 실행
  n_cases       <- length(LAMBDA_VEC) + 1L
  summary_list  <- vector("list", n_cases)
  auc_long_list <- vector("list", n_cases)

  summary_list[[1]] <- data.frame(
    dataset = ds_name, n_total = length(ds$time), cr = mean(1 - ds$status),
    case = "case00_CoxPH", lambda = NA_real_, alpha = NA_real_, iter = 0L, bt_cnt = 0L,
    norm_beta = sqrt(sum(beta_cox_unit^2)),
    tr_C_index = ev_cox_tr$C_index, tr_Integral_P = ev_cox_tr$P_val,
    tr_mean_AUC = ev_cox_tr$mean_AUC, tr_sd_AUC = ev_cox_tr$sd_AUC,
    te_C_index = ev_cox_te$C_index,
    te_mean_AUC = ev_cox_te$mean_AUC, te_sd_AUC = ev_cox_te$sd_AUC,
    te_auc_start = ev_cox_te$auc_start, te_auc_end = ev_cox_te$auc_end,
    te_slope_AUC = ev_cox_te$slope_AUC,
    setNames(as.list(beta_cox_unit), cov_names),
    check.names = FALSE
  )
  auc_long_list[[1]] <- data.frame(
    time = ev_cox_te$times, case = "CoxPH", lambda = "CoxPH", AUC = ev_cox_te$auc_vec
  )

  init_vec <- if (USE_COX_WARM_START) beta_cox_unit else NULL
  cat(sprintf("\n[%s] 리만 PGD + Continuous Integral Penalty 실행 중 (총 %d개 lambda)...\n",
              ds_name, length(LAMBDA_VEC)))

  for (idx in seq_along(LAMBDA_VEC)) {
    lam   <- LAMBDA_VEC[idx]
    alp   <- ALPHA_VEC[idx]
    cname <- sprintf("case%02d_lam_%g", idx, lam)

    fit_p <- my.pgd.U(So_tr, X_tr, alpha = alp, lambda = lam,
                      time.sort = time_grid_int,
                      base_h_scale = BASE_H_SCALE,
                      normalize_time = NORM_TIME,
                      use_tangent_proj = USE_TANGENT_PROJ,
                      use_backtracking = USE_BACKTRACKING,
                      max_iter = MAX_ITER, tol = TOL_CONV,
                      beta_init = init_vec, cache = int_cache_tr, verbose = FALSE)

    ev_tr <- evaluate_risk_score(So_tr, X_tr, fit_p$beta.new, eval_times, time_grid_int, cache = int_cache_tr)
    ev_te <- evaluate_risk_score(So_te, X_te, fit_p$beta.new, eval_times, time_grid_int, cache = int_cache_te)

    summary_list[[idx + 1L]] <- data.frame(
      dataset = ds_name, n_total = length(ds$time), cr = mean(1 - ds$status),
      case = cname, lambda = lam, alpha = alp, iter = fit_p$n_iter, bt_cnt = fit_p$bt_total,
      norm_beta = fit_p$norm_beta,
      tr_C_index = ev_tr$C_index, tr_Integral_P = ev_tr$P_val,
      tr_mean_AUC = ev_tr$mean_AUC, tr_sd_AUC = ev_tr$sd_AUC,
      te_C_index = ev_te$C_index,
      te_mean_AUC = ev_te$mean_AUC, te_sd_AUC = ev_te$sd_AUC,
      te_auc_start = ev_te$auc_start, te_auc_end = ev_te$auc_end,
      te_slope_AUC = ev_te$slope_AUC,
      setNames(as.list(fit_p$beta.new), cov_names),
      check.names = FALSE
    )
    auc_long_list[[idx + 1L]] <- data.frame(
      time = ev_te$times, case = cname, lambda = paste0("lam=", lam), AUC = ev_te$auc_vec
    )
  }

  summary_df <- do.call(rbind, summary_list)
  auc_df     <- do.call(rbind, auc_long_list)

  # 기준 모형(lambda = 0) 대비 평가셋 평균 AUC 변화율(%) 및 SD 변화율(%) 산출
  ref_m <- summary_df$te_mean_AUC[summary_df$case == "case01_lam_0"]
  ref_s <- summary_df$te_sd_AUC[summary_df$case == "case01_lam_0"]
  summary_df$dMean_vs_lam0_pct <- 100 * (summary_df$te_mean_AUC - ref_m) / ref_m
  summary_df$dSD_vs_lam0_pct   <- 100 * (summary_df$te_sd_AUC - ref_s) / ref_s

  cat(sprintf("\n[%s 요약 테이블]\n", ds_name))
  key_cols <- c("case", "alpha", "iter", "bt_cnt", "tr_C_index", "tr_Integral_P",
                "te_C_index", "te_mean_AUC", "te_sd_AUC",
                "dMean_vs_lam0_pct", "dSD_vs_lam0_pct")
  print(cbind(summary_df[, "case", drop = FALSE],
              round(summary_df[, key_cols[-1]], 4)), row.names = FALSE)

  write.csv(summary_df, file.path(sub_dir, paste0("summary_", ds_name, ".csv")), row.names = FALSE)
  write.csv(auc_df,     file.path(sub_dir, paste0("auc_curves_", ds_name, ".csv")), row.names = FALSE)

  # (7) 시각화 3종 저장 (모의실험 스크립트와 동일한 디자인·ggrepel 겹침 방지 적용)
  if (make_plots) {
    eval_tag <- if (USE_TRAIN_TEST_SPLIT) "Out-of-sample Test Set" else "In-sample Full Data"

    # Plot 1: 전체 16개 lambda + Cox PH의 Time-dependent AUC 곡선 + 사건/중도절단 Rug 표시
    sel_labels      <- c("CoxPH", paste0("lam=", LAMBDA_VEC))
    plot_auc        <- auc_df[auc_df$lambda %in% sel_labels & is.finite(auc_df$AUC), ]
    plot_auc$lambda <- factor(plot_auc$lambda, levels = sel_labels)

    lt_pool <- rep(c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
                   length.out = length(sel_labels))
    names(lt_pool) <- sel_labels

    rug_df <- data.frame(
      time   = T_te[T_te >= eval_low & T_te <= eval_high],
      status = factor(st_te[T_te >= eval_low & T_te <= eval_high],
                      levels = c(0, 1), labels = c("Censored", "Event"))
    )

    p1 <- ggplot(plot_auc, aes(x = time, y = AUC, color = lambda, linetype = lambda)) +
      geom_line(linewidth = 0.55) +
      scale_linetype_manual(values = lt_pool) +
      geom_rug(data = rug_df[rug_df$status == "Event", ],
               aes(x = time), sides = "b", color = "grey30", alpha = 0.35, inherit.aes = FALSE) +
      geom_rug(data = rug_df[rug_df$status == "Censored", ],
               aes(x = time), sides = "t", color = "#D95F02", alpha = 0.45, inherit.aes = FALSE) +
      guides(color = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2)) +
      labs(
        title    = sprintf("Time-dependent AUC: %s (%s)", ds$label, eval_tag),
        subtitle = sprintf("n=%d, CR=%.1f%% | Bottom rug: Event | Top rug: Censored",
                           length(ds$time), 100 * mean(1 - ds$status)),
        x = "Time", y = "Time-dependent AUC(t)", color = "Model", linetype = "Model"
      ) +
      theme_bw(base_size = 11) +
      theme(plot.title       = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle    = element_text(hjust = 0.5),
            legend.key.width = unit(1.2, "cm"))

    ggsave(file.path(sub_dir, paste0("plot1_AUC_curves_", ds_name, ".png")),
           p1, width = 10.2, height = 5.6, dpi = 300)

    # Plot 2: Mean AUC vs. SD(AUC) Trade-off (ggrepel 라벨 겹침 완전 방지)
    pgd_only <- summary_df[!is.na(summary_df$lambda), ]
    cox_row  <- summary_df[is.na(summary_df$lambda), ]

    label_df <- rbind(
      data.frame(
        sd_AUC    = pgd_only$te_sd_AUC,
        mean_AUC  = pgd_only$te_mean_AUC,
        label_txt = paste0("l=", pgd_only$lambda),
        lbl_col   = "#1B365D",
        lbl_face  = "plain",
        stringsAsFactors = FALSE
      ),
      data.frame(
        sd_AUC    = cox_row$te_sd_AUC,
        mean_AUC  = cox_row$te_mean_AUC,
        label_txt = "Cox PH",
        lbl_col   = "#B22222",
        lbl_face  = "bold",
        stringsAsFactors = FALSE
      )
    )

    p2 <- ggplot(pgd_only, aes(x = te_sd_AUC, y = te_mean_AUC)) +
      geom_path(color = "#1B365D", linewidth = 0.85, alpha = 0.85) +
      geom_point(size = 2.6, color = "#1B365D") +
      geom_point(data = cox_row, aes(x = te_sd_AUC, y = te_mean_AUC),
                 color = "#B22222", shape = 17, size = 4.0) +
      scale_x_continuous(expand = expansion(mult = c(0.14, 0.14))) +
      scale_y_continuous(expand = expansion(mult = c(0.14, 0.14))) +
      coord_cartesian(clip = "off") +
      labs(
        title    = sprintf("Mean vs. SD Trade-off: %s (%s)", ds$label, eval_tag),
        subtitle = "Ideal region: Top-Left (High Mean AUC, Low SD) | Non-overlapping labels",
        x = "SD of Time-dependent AUC(t)", y = "Mean of Time-dependent AUC(t)"
      ) +
      theme_bw(base_size = 11) +
      theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5))

    if (HAS_GGREPEL) {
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
        seed               = SPLIT_SEED
      )
    } else {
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

    ggsave(file.path(sub_dir, paste0("plot2_tradeoff_", ds_name, ".png")),
           p2, width = 8.6, height = 5.8, dpi = 300)

    # Plot 3: lambda 증가에 따른 단위 구면 상 주요 공변량 회귀계수 방향 재조정 추이
    #         (공변량이 많으면 lambda=0 대비 변화 폭이 가장 큰 상위 10개 변수를 표시)
    b_l0   <- as.numeric(pgd_only[1, cov_names])
    b_lmax <- as.numeric(pgd_only[nrow(pgd_only), cov_names])
    top_v  <- cov_names[order(abs(b_lmax - b_l0), decreasing = TRUE)[seq_len(min(10L, p))]]

    beta_long <- do.call(rbind, lapply(top_v, function(vn) {
      data.frame(lambda = pgd_only$lambda, variable = vn, value = pgd_only[[vn]])
    }))

    p3 <- ggplot(beta_long, aes(x = factor(lambda), y = value,
                                color = variable, group = variable)) +
      geom_line(linewidth = 0.85) +
      geom_point(size = 2.0) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
      labs(
        title    = sprintf("Coefficient Rebalancing on Unit Sphere: %s", ds$label),
        subtitle = sprintf("||beta||_2 = 1 maintained | Showing top %d variables by weight shift", length(top_v)),
        x = "Penalty Parameter (lambda)", y = "Estimated Standardized Coefficient",
        color = "Covariate"
      ) +
      theme_bw(base_size = 11) +
      theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5),
            axis.text.x   = element_text(angle = 45, hjust = 1))

    ggsave(file.path(sub_dir, paste0("plot3_beta_rebalance_", ds_name, ".png")),
           p3, width = 9.6, height = 5.4, dpi = 300)
  }

  # (8) [선택] 반복 층화 분할 평가 (모의실험 Section 9의 Monte Carlo 반복에 대응)
  #     RUN_REPEATED_SPLIT <- TRUE일 때 R_SPLIT회 랜덤 70:30 분할로 안정적인 평균 Out-of-sample 곡선 산출
  if (RUN_REPEATED_SPLIT) {
    cat(sprintf("\n[%s] 반복 층화 분할 평가 시작 (R = %d회)...\n", ds_name, R_SPLIT))
    rep_lams <- c(0, 0.05, 0.1, 0.5, 1, 2, 4, 8,
                  16, 32, 64, 128, 256, 512, 1024, 2048)
    rep_alps <- c(0.20, 0.18, 0.16, 0.12, 0.10, 0.08, 0.05, 0.03,
                  0.015, 0.008, 0.004, 0.002, 0.001, 0.0005, 0.00025, 0.00012)

    # 전체 사건 시간 기준 공통 고정 평가 시간 그리드 설정
    g_bounds   <- as.numeric(quantile(ds$time[ds$status == 1], probs = c(Q_LOW, Q_HIGH)))
    rep_int_g  <- seq(g_bounds[1], g_bounds[2], length.out = min(n_grid_int_eff, 200L))
    rep_eval_t <- seq(g_bounds[1], g_bounds[2], length.out = min(N_GRID_AUC, 200L))

    model_names <- c("CoxPH", paste0("lam=", rep_lams))
    auc_cube    <- array(NA_real_, dim = c(R_SPLIT, length(rep_eval_t), length(model_names)),
                         dimnames = list(NULL, NULL, model_names))
    rep_metrics <- vector("list", R_SPLIT)

    for (r in seq_len(R_SPLIT)) {
      tr_i <- stratified_split(ds$status, train_ratio = TRAIN_RATIO, seed = SPLIT_SEED + r)
      te_i <- setdiff(seq_along(ds$time), tr_i)
      sc_r <- standardize_train_test(ds$X_raw[tr_i, , drop = FALSE],
                                     ds$X_raw[te_i, , drop = FALSE])
      Xtr_r <- sc_r$X_train; Ttr_r <- ds$time[tr_i]; str_r <- ds$status[tr_i]
      Xte_r <- sc_r$X_test;  Tte_r <- ds$time[te_i]; ste_r <- ds$status[te_i]

      o1 <- order(Ttr_r); Xtr_r <- Xtr_r[o1, , drop = FALSE]; Ttr_r <- Ttr_r[o1]; str_r <- str_r[o1]
      o2 <- order(Tte_r); Xte_r <- Xte_r[o2, , drop = FALSE]; Tte_r <- Tte_r[o2]; ste_r <- ste_r[o2]
      Sotr_r <- Surv(Ttr_r, str_r == 1)
      Sote_r <- Surv(Tte_r, ste_r == 1)
      ca_tr  <- precompute_integral_weights(Sotr_r, rep_int_g, BASE_H_SCALE, NORM_TIME)

      df_c <- as.data.frame(Xtr_r); names(df_c) <- paste0("V", seq_len(ncol(Xtr_r)))
      bc_r <- as.numeric(coef(coxph(Sotr_r ~ ., data = df_c))); bc_r[!is.finite(bc_r)] <- 0
      b_cox_r <- project_unit_sphere(bc_r)
      ev_c    <- evaluate_risk_score(Sote_r, Xte_r, b_cox_r, rep_eval_t, rep_int_g)
      auc_cube[r, , "CoxPH"] <- ev_c$auc_vec

      rows_r <- list(data.frame(rep = r, model = "CoxPH",
                                mean_AUC = ev_c$mean_AUC, sd_AUC = ev_c$sd_AUC,
                                C_index = ev_c$C_index))

      for (j in seq_along(rep_lams)) {
        m_nm  <- paste0("lam=", rep_lams[j])
        fit_j <- my.pgd.U(Sotr_r, Xtr_r, alpha = rep_alps[j], lambda = rep_lams[j],
                          time.sort = rep_int_g,
                          beta_init = if (USE_COX_WARM_START) b_cox_r else NULL,
                          cache = ca_tr, verbose = FALSE)
        ev_j  <- evaluate_risk_score(Sote_r, Xte_r, fit_j$beta.new, rep_eval_t, rep_int_g)
        auc_cube[r, , m_nm] <- ev_j$auc_vec
        rows_r[[j + 1L]] <- data.frame(rep = r, model = m_nm,
                                       mean_AUC = ev_j$mean_AUC, sd_AUC = ev_j$sd_AUC,
                                       C_index = ev_j$C_index)
      }
      rep_metrics[[r]] <- do.call(rbind, rows_r)
      if (r %% 10 == 0) cat(sprintf("  [%s] 반복 분할 진행: %d / %d 완료\n", ds_name, r, R_SPLIT))
    }

    rep_df  <- do.call(rbind, rep_metrics)
    rep_agg <- aggregate(cbind(mean_AUC, sd_AUC, C_index) ~ model, data = rep_df, FUN = mean, na.rm = TRUE)
    cat(sprintf("\n[%s 반복 분할(R=%d) Out-of-sample 평균 성능]\n", ds_name, R_SPLIT))
    print(rep_agg, row.names = FALSE)
    write.csv(rep_agg, file.path(sub_dir, paste0("repeated_split_summary_", ds_name, ".csv")), row.names = FALSE)

    if (make_plots) {
      ribbon_df <- do.call(rbind, lapply(model_names, function(m_nm) {
        mat <- auc_cube[, , m_nm]
        mu  <- colMeans(mat, na.rm = TRUE)
        sdv <- apply(mat, 2, sd, na.rm = TRUE)
        data.frame(time = rep_eval_t, model = m_nm, mean_AUC = mu,
                   lower = pmax(mu - sdv, 0), upper = pmin(mu + sdv, 1))
      }))
      ribbon_df$model <- factor(ribbon_df$model, levels = model_names)

      p_rep <- ggplot(ribbon_df, aes(x = time, y = mean_AUC, color = model, fill = model)) +
        geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.04, color = NA) +
        geom_line(linewidth = 0.5) +
        labs(
          title    = sprintf("Repeated Split Mean Out-of-sample AUC: %s (R=%d)", ds$label, R_SPLIT),
          subtitle = "Solid line: pointwise mean | Shaded band: ±1 SD across random 70:30 splits",
          x = "Time", y = "AUC(t)", color = "Model", fill = "Model"
        ) +
        theme_bw(base_size = 11) +
        theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
              plot.subtitle = element_text(hjust = 0.5))

      ggsave(file.path(sub_dir, paste0("plot5_repeated_split_AUC_", ds_name, ".png")),
             p_rep, width = 9.0, height = 5.4, dpi = 300)
    }
  }

  cat(sprintf("--> [%s] 실증분석 완료 (소요 시간: %.1f초)\n",
              ds_name, proc.time()[["elapsed"]] - t_start))

  # 데이터셋 간 통합 비교용 공통 열만 추출해 반환 (각 데이터셋마다 공변량 열이 다르므로)
  common_cols <- c("dataset", "n_total", "cr", "case", "lambda", "alpha", "iter", "bt_cnt",
                   "tr_C_index", "tr_Integral_P", "tr_mean_AUC", "tr_sd_AUC",
                   "te_C_index", "te_mean_AUC", "te_sd_AUC",
                   "dMean_vs_lam0_pct", "dSD_vs_lam0_pct",
                   "te_auc_start", "te_auc_end", "te_slope_AUC")
  invisible(list(common_summary = summary_df[, common_cols], full_summary = summary_df, auc_df = auc_df))
}

# ------------------------------------------------------------------------------
# 8. 메인 실행부: 지정된 TARGET_DATASETS 전체 일괄 실행 및 통합 비교표 생성
# ------------------------------------------------------------------------------
all_common_list <- list()
for (i in seq_along(TARGET_DATASETS)) {
  ds_nm <- TARGET_DATASETS[i]
  res_i <- tryCatch(
    run_single_real_dataset(ds_nm, is_first_ds = (i == 1L), make_plots = TRUE),
    error = function(e) {
      message(sprintf("[오류] '%s' 처리 중 문제가 발생하여 건너뜁니다: %s", ds_nm, conditionMessage(e)))
      NULL
    }
  )
  if (!is.null(res_i)) {
    all_common_list[[ds_nm]] <- res_i$common_summary
  }
}

# 성공적으로 완료된 모든 데이터셋의 통합 결과표 저장
if (length(all_common_list) > 0) {
  master_summary <- do.call(rbind, all_common_list)
  rownames(master_summary) <- NULL
  write.csv(master_summary, file.path(OUT_DIR, "summary_ALL_real_datasets.csv"), row.names = FALSE)

  # 데이터셋별 요약 하이라이트: Cox PH, lam=0, 그리고 가장 낮은 SD를 달성한 최적 lambda 비교표
  highlight_rows <- lapply(names(all_common_list), function(nm) {
    df_nm  <- all_common_list[[nm]]
    r_cox  <- df_nm[df_nm$case == "case00_CoxPH", ]
    r_l0   <- df_nm[df_nm$case == "case01_lam_0", ]
    pgd_ok <- df_nm[!is.na(df_nm$lambda) & df_nm$lambda > 0 & is.finite(df_nm$te_sd_AUC), ]
    r_best <- pgd_ok[which.min(pgd_ok$te_sd_AUC), ]
    data.frame(
      dataset          = nm,
      n_total          = r_cox$n_total,
      CR_pct           = round(100 * r_cox$cr, 1),
      Cox_meanAUC      = round(r_cox$te_mean_AUC, 4),
      Cox_sdAUC        = round(r_cox$te_sd_AUC, 4),
      lam0_meanAUC     = round(r_l0$te_mean_AUC, 4),
      lam0_sdAUC       = round(r_l0$te_sd_AUC, 4),
      bestSD_lam       = r_best$lambda,
      bestSD_meanAUC   = round(r_best$te_mean_AUC, 4),
      bestSD_sdAUC     = round(r_best$te_sd_AUC, 4),
      dMean_pct        = round(r_best$dMean_vs_lam0_pct, 2),
      dSD_pct          = round(r_best$dSD_vs_lam0_pct, 2)
    )
  })
  overview_df <- do.call(rbind, highlight_rows)
  cat("\n====================================================================\n")
  cat(" [전체 실데이터셋 통합 비교 요약 (Cox PH vs lam=0 vs 최소 SD lambda)]\n")
  cat("====================================================================\n")
  print(overview_df, row.names = FALSE)
  write.csv(overview_df, file.path(OUT_DIR, "overview_ALL_real_datasets.csv"), row.names = FALSE)
}

cat("\n모든 실증분석 및 시각화가 완료되었습니다. 저장 위치:", normalizePath(OUT_DIR), "\n")
