# ==============================================================================
# 적응형 가중 형태 보존 예측(Adaptive CP) 종합 백테스팅 코드
# ==============================================================================

# 1. 필수 패키지 로드
if(!require(ggplot2)) install.packages("ggplot2")
if(!require(patchwork)) install.packages("patchwork")
library(quantmod)
library(zoo)
library(ggplot2)
library(patchwork)

# ---------------------------------------------------------
# STEP 1. 데이터 수집 및 전처리
# ---------------------------------------------------------
cat("\n[1/4] 데이터 수집 및 전처리 진행 중...\n")
getSymbols("^GSPC", src = "yahoo", from = "2018-01-01", to = "2023-12-31")
sp500_price <- Ad(GSPC)
sp500_return <- diff(log(sp500_price))
colnames(sp500_return) <- "Log_Return"

sp500_return$Residual <- abs(sp500_return$Log_Return)
k_days <- 10
sp500_return$Moving_Var <- rollapply(sp500_return$Log_Return, width = k_days, FUN = var, fill = NA, align = "right")
analysis_data <- na.omit(sp500_return)

var_threshold <- quantile(analysis_data$Moving_Var, 0.80, na.rm = TRUE)

# ---------------------------------------------------------
# STEP 2. 가중 분위수(Weighted Quantile) 산출 함수
# ---------------------------------------------------------
get_weighted_quantile <- function(x, w, prob) {
  ord <- order(x)
  x_sort <- x[ord]
  w_sort <- w[ord]
  cum_w <- cumsum(w_sort)
  idx <- which(cum_w >= prob)[1]
  if(is.na(idx)) return(max(x_sort))
  return(x_sort[idx])
}

# ---------------------------------------------------------
# STEP 3. 하이퍼파라미터 세팅 및 롤링 백테스팅
# ---------------------------------------------------------
cat("[2/4] 모델별 롤링 백테스팅 연산 중 (시간이 소요될 수 있습니다)...\n")

target_candidates <- c("Fixed_0.99", "0.50", "0.60", "0.70", "0.80", "0.90", "0.99") 
alpha <- 0.10
n_train <- 250 

df_res <- as.numeric(analysis_data$Residual)
df_var <- as.numeric(analysis_data$Moving_Var)
df_actual_ret <- as.numeric(analysis_data$Log_Return) 
date_vector <- as.Date(index(analysis_data))
N <- length(df_res)
max_var <- max(df_var, na.rm = TRUE)

final_results <- data.frame()
plot_data_long <- data.frame()

for(target in target_candidates) {
  coverages <- numeric(N)
  widths <- numeric(N)
  
  if(target != "Fixed_0.99") {
    num_target <- as.numeric(target)
    gamma_val <- -log(num_target) / max_var
  }
  
  for(t in (n_train + 1):N) {
    past_var <- df_var[(t - n_train):(t - 1)]
    past_res <- df_res[(t - n_train):(t - 1)]
    
    if(target == "Fixed_0.99") {
      w_i <- 0.99^((n_train):1)
      w_next <- 1 
    } else {
      rho_t <- exp(-gamma_val * past_var)
      w_i <- rev(cumprod(rev(rho_t))) 
      w_next <- 1
    }
    
    w_sum <- sum(w_i) + w_next
    w_tilde_past <- w_i / w_sum
    w_tilde_next <- w_next / w_sum
    
    x_dist <- c(past_res, Inf)
    w_dist <- c(w_tilde_past, w_tilde_next)
    
    q_val <- get_weighted_quantile(x_dist, w_dist, 1 - alpha)
    actual_res <- df_res[t]
    
    coverages[t] <- ifelse(actual_res <= q_val, 1, 0)
    widths[t] <- 2 * q_val 
  }
  
  test_idx <- (n_train + 1):N
  test_cov <- coverages[test_idx]
  test_wid <- widths[test_idx]
  
  overall_cov <- mean(test_cov)
  overall_wid <- mean(test_wid)
  
  crisis_idx <- which(df_var[test_idx] >= var_threshold)
  crisis_cov <- mean(test_cov[crisis_idx])
  crisis_wid <- mean(test_wid[crisis_idx])
  
  model_name <- ifelse(target == "Fixed_0.99", "[기존] 고정형(Rho=0.99)", sprintf("[본 연구] 적응형(Target=%.2f)", as.numeric(target)))
  
  # 표 분리를 위해 고유 ID(Target_ID) 열을 추가로 저장합니다.
  final_results <- rbind(final_results, data.frame(
    Target_ID = target, 
    Model = model_name,
    Overall_Coverage = round(overall_cov, 4),
    Overall_Width = round(overall_wid, 4),
    Crisis_Coverage = round(crisis_cov, 4),
    Crisis_Width = round(crisis_wid, 4)
  ))
  
  temp_df <- data.frame(
    Date = date_vector[test_idx],
    Actual_Return = df_actual_ret[test_idx],
    Bound = widths[test_idx] / 2,
    Target = target
  )
  plot_data_long <- rbind(plot_data_long, temp_df)
}

cat("\n[3/4] 백테스팅 완료! 연구 1, 2에 맞추어 표를 분리 출력합니다.\n")

# ---------- 테이블 1 (연구 1용: 적응형 0.50~0.99 민감도 분석) ----------
table_study1 <- subset(final_results, Target_ID != "Fixed_0.99")
table_study1 <- table_study1[, -1] # 필터링용 Target_ID 컬럼 숨기기
cat("\n================ [표 1] 연구 1: 감쇄 파라미터 변화에 따른 구간 예측 성능 (민감도 분석) =================\n")
print(table_study1)
cat("========================================================================================================\n")

# ----------  테이블 2 (연구 2용: 고정형 0.99 vs 최적 타겟 0.80 비교) ----------
table_study2 <- subset(final_results, Target_ID %in% c("Fixed_0.99", "0.80"))
table_study2 <- table_study2[, -1] 
cat("\n================ [표 2] 연구 2: 기존 고정형 모형(0.99) vs 제안 적응형 모형(Target 0.80) 비교 =============\n")
print(table_study2)
cat("==========================================================================================================\n")


# ---------------------------------------------------------
# STEP 4. 그래프 렌더링 및 저장
# ---------------------------------------------------------
cat("\n[4/4] 논문용 그래프를 렌더링하고 이미지 파일로 저장합니다...\n")

paper_theme <- theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
    panel.border = element_rect(colour = "black", fill=NA, linewidth=0.5),
    strip.text = element_text(face = "bold", size = 11),
    strip.background = element_rect(fill = "grey90", colour = "black", linewidth = 0.5)
  )

# =====================================================================
#  [연구 1] 감쇄 파라미터(0.50 ~ 0.99)에 따른 6분할 그리드 시각화
# =====================================================================
df_multi <- subset(plot_data_long, Target %in% c("0.50", "0.60", "0.70", "0.80", "0.90", "0.99"))

df_multi$Target_Label <- factor(df_multi$Target, 
                                levels = c("0.99", "0.90", "0.80", "0.70", "0.60", "0.50"),
                                labels = c("Target 0.99", "Target 0.90", "Target 0.80", "Target 0.70", "Target 0.60", "Target 0.50"))

multi_plot <- ggplot(df_multi, aes(x = Date)) +
  geom_line(aes(y = Actual_Return), color = "black", linewidth = 0.2) +
  geom_ribbon(aes(ymin = -Bound, ymax = Bound, fill = Target_Label), alpha = 0.15) +
  geom_line(aes(y = Bound, color = Target_Label), linewidth = 0.4, linetype = "dashed") +
  geom_line(aes(y = -Bound, color = Target_Label), linewidth = 0.4, linetype = "dashed") +
  coord_cartesian(ylim = c(-0.15, 0.15)) +
  facet_wrap(~Target_Label, ncol = 3) + 
  labs(x = "Date", y = "Log Return") +
  paper_theme +
  theme(legend.position = "none") 

# 저장되는 파일명도 Study1으로 변경
ggsave("Study1_Parameter_Grid.png", plot = multi_plot, width = 14, height = 9, dpi = 300)

# =====================================================================
#  [연구 2] 기존 고정형(Rho=0.99) vs 최적화된 적응형(Target 0.80) 1:1 비교
# =====================================================================
df_fixed <- subset(plot_data_long, Target == "Fixed_0.99")
df_adapt_80 <- subset(plot_data_long, Target == "0.80") # 0.90에서 0.80으로 변경

p1 <- ggplot(df_fixed, aes(x = Date)) +
  geom_line(aes(y = Actual_Return), color = "black", linewidth = 0.2) +
  geom_ribbon(aes(ymin = -Bound, ymax = Bound), fill = "red", alpha = 0.15) +
  geom_line(aes(y = Bound), color = "red", linewidth = 0.4, linetype = "dashed") +
  geom_line(aes(y = -Bound), color = "red", linewidth = 0.4, linetype = "dashed") +
  coord_cartesian(ylim = c(-0.15, 0.15)) + 
  labs(title = "Fixed CP (Rho = 0.99)", x = "Date", y = "Log Return") +
  paper_theme

p2 <- ggplot(df_adapt_80, aes(x = Date)) +
  geom_line(aes(y = Actual_Return), color = "black", linewidth = 0.2) +
  geom_ribbon(aes(ymin = -Bound, ymax = Bound), fill = "blue", alpha = 0.15) +
  geom_line(aes(y = Bound), color = "blue", linewidth = 0.4, linetype = "dashed") +
  geom_line(aes(y = -Bound), color = "blue", linewidth = 0.4, linetype = "dashed") +
  coord_cartesian(ylim = c(-0.15, 0.15)) +
  labs(title = "Adaptive CP (Target = 0.80)", x = "Date", y = "Log Return") + # 제목도 0.80으로 변경
  paper_theme

comparison_plot <- p1 + p2 
# 저장되는 파일명도 Study2로 변경
ggsave("Study2_Comparison_Plot.png", plot = comparison_plot, width = 12, height = 5, dpi = 300)