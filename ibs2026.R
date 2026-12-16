#目录位置
###批量数据改名字
library(readxl)
library(data.table)
library(data.table)
library(GenomicRanges)
library(BSgenome.Hsapiens.NCBI.GRCh38)
library(SNPlocs.Hsapiens.dbSNP144.GRCh38)
library(MungeSumstats)
# Step 1: 从Excel中读取蛋白列表（第二列），确保正好94个
excel_path <- "C:/Users/Administrator/Desktop/wang_biedong/ibs_zuxue/GWAS_MR/zuihouchayi_danbai.csv.xlsx"
library(readxl)
# 读取第二列数据（假设没有列名）
protein_list <- read_excel(excel_path, col_names = FALSE)[[2]]
##单个改rsid
file_path <- "F:/ubk/ubk1/ADAMTS13/ADAMTS13_simple.csv"
formatted_data <- read.csv(file_path, stringsAsFactors = FALSE)
setDT(formatted_data)  # 就地转换为 data.table，不复制数据，效率高
# 1. 从 ID38 提取 chr 和 pos。1：299：
formatted_data[, c("chr", "pos") := {
  split_id <- strsplit(ID38, ":")
  chr <- sapply(split_id, function(x) x[1])
  pos <- sapply(split_id, function(x) x[2])
  list(chr = chr, pos = as.integer(pos))
}]
# 2. 构建 GRanges 对象用于查询 dbSNP
# 1. 确保染色体格式正确
formatted_data[, chr := paste0("chr", chr)]  # 强制添加"chr"前缀
formatted_data[, chr := sub("^chr", "", chr)]  # 删除可能存在的"chr"
# 2. 重建GRanges对象（确认seqnames带"chr"）
gr <- GRanges(
  seqnames = formatted_data$chr,  # 现在应为"chr1","chr2"...
  ranges = IRanges(start = formatted_data$pos, width = 1),
  strand = "*"  # 显式指定链信息
)
# 3. 获取 dbSNP 的 GRanges 注释信息
rsids <- snpsByOverlaps(SNPlocs.Hsapiens.dbSNP144.GRCh38, gr)  # 使用你构建的gr对象
rsid_dt <- as.data.table(rsids)# 4. 将结果转换为方便处理的格式
#转变X和Y染色体
# 步骤1：转换染色体编号（X/Y→23）
rsid_dt[, seqnames := fcase(
  seqnames %in% c("X","Y"), "23",
  seqnames == "MT", "MT",
  default = as.character(seqnames)
)]
# 步骤2：修改列名为#chrom（注意特殊字符的处理）
setnames(rsid_dt, "seqnames", "chrom")  # 使用setnames安全修改列名

setnames(rsid_dt, "RefSNP_id", "rsid")  # 修改列名
# 验证结果
head(rsid_dt[, .(`chrom`, pos, rsid)])  # 查看前几行
table(rsid_dt$`chrom`)  # 检查染色体分布
##删除没有匹配的rsid行，保留最后的
# 1. 确保关键列数据类型一致
formatted_data[, `:=`(
  `chrom` = as.character(`chrom`),
  pos = as.integer(pos)
)]

rsid_dt[, `:=`(
  `chrom` = as.character(`chrom`),
  pos = as.integer(pos)
)]
# 2. 使用更新连接合并rsid（高效方法）
formatted_data[rsid_dt, rsid := i.rsid, on = c("chrom", "pos")]
formatted_data <- formatted_data[!is.na(rsid)]# 3. 删除没有rsid的记录/
write.csv(formatted_data, file ="F:/ubk/ubk1/ADAMTS13/ADAMTS13_RSID.csv", row.names = FALSE)
# 3. 检查文件是否存在
if (file.exists("F:/ubk/ubk1/ADAMTS13/ADAMTS13_RSID.csv")) {
  print("✅ 文件已成功导出")
} else {
  print("❌ 导出失败")
}


file_path <- "F:/ubk/ubk1/ADAMTS13/ADAMTS13_simple.csv"
simple_data <- read.csv(file_path, stringsAsFactors = FALSE)
file_path <- "F:/ubk/ubk1/ADAMTS13/ADAMTS13_RSID.csv"
RSID_data <- read.csv(file_path, stringsAsFactors = FALSE)
file_path <- "F:/ubk/ubk1/ADAMTS13/ADAMTS13_merged.csv"
merged_data <- read.csv(file_path, stringsAsFactors = FALSE)


#蛋白组学结局清洗
#目录位置
setwd("C:/Users/Administrator/Desktop/wang_biedong")# 设置工作目录（如果需要）
##疾病结局清洗
#读取协变量
file_path <- "C:/Users/Administrator/Desktop/wang_biedong/xiebianliang_data_selected.csv"
xiebianliang_data_selected_data <- read.csv(file_path, stringsAsFactors = FALSE)
library(tidyverse)
library(lubridate)
library(readr)
library(dplyr)
library(stringr)
#读取结局变量
file_path <- "C:/Users/Administrator/Desktop/wang_biedong/jieju/icd10_outcome.csv"
icd10_outcome_data <- read.csv(file_path, stringsAsFactors = FALSE)
# 重新读取数据并指定编码
icd10_outcome_data <- read.csv(file_path, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
#把采血时间加入到结果
# 提取需要合并的列,并放在eid后面
icd10_outcome_data <- icd10_outcome_data %>%
  left_join(select(xiebianliang_data_selected_data, eid, Blood.collection.time), by = "eid") %>%
  select(eid, Blood.collection.time, everything())
# 清理 p41270 列中的不可见字符
icd10_outcome_data$p41270_cleaned <- gsub("[^[:alnum:]|]", "", icd10_outcome_data$p41270)
# 检查是否能检测到 K85
detected_k85 <- sum(grepl("K85", icd10_outcome_data$p41270_cleaned, ignore.case = FALSE))
# 输出结果
cat("Detected K85 instances:", detected_k85, "\n")
# 筛选出包含 K85 的行
filtered_data <- icd10_outcome_data %>%
  filter(grepl("K85", p41270_cleaned, ignore.case = FALSE))
# 创建新数据框
icd10_outcome <- data.frame(
  eid = integer(),
  p53_0 = character(),
  p191 = character(),
  p40000 = character(),
  disease_name = character(),
  disease_date = character(),
  stringsAsFactors = FALSE
)

# 遍历每一行数据
for (i in 1:nrow(filtered_data)) {
  # 检查p41270列是否包含K64类的ICD-10编码
  if (grepl("K85", filtered_data$p41270[i])) {
    # 分割p41270中的ICD-10编码
    icd_codes <- unlist(strsplit(filtered_data$p41270[i], "\\|"))
    
    # 检查每个ICD-10编码是否包含K64
    for (j in 1:length(icd_codes)) {
      if (grepl("K85", icd_codes[j])) {
        # 获取对应的日期列名
        date_col <- paste0("p41280_a", j-1)
        
        # 创建新行
        new_row <- data.frame(
          eid = filtered_data$eid[i],
          p53_0 = filtered_data$p53_i0[i],
          p191 = ifelse(is.na(filtered_data$p191[i]), "", filtered_data$p191[i]),
          p40000 = ifelse(is.na(filtered_data$p40000_i0[i]), "", filtered_data$p40000_i0[i]),
          disease_name = icd_codes[j],
          disease_date = ifelse(is.na(filtered_data[i, date_col]), "", filtered_data[i, date_col]),
          stringsAsFactors = FALSE
        )
        
        # 添加到新数据框
        icd10_outcome <- rbind(icd10_outcome, new_row)
      }
    }
  }
}

# 查看结果
head(icd10_outcome)
#开始对所有含有K85的结果进行分类
# 假设 xin_outcome 是你的数据框
icd10_outcome <- icd10_outcome %>%
  mutate(
    entry_date = as.Date(p53_0),  # 入组时间
    disease_date = as.Date(disease_date),  # 疾病发生时间
    lost_date = ifelse(is.na(p191) | p191 == "", NA, as.Date(p191)),  # 失访时间
    death_date = ifelse(is.na(p40000) | p40000 == "", NA, as.Date(p40000)),  # 死亡时间
    end_date = pmin(lost_date, death_date, na.rm = TRUE),  # 最早的终点事件日期
    days_diff = ifelse(!is.na(entry_date) & !is.na(disease_date),
                       as.numeric(disease_date - entry_date), NA),  # 计算疾病发生时间和入组时间之间的天数差
    follow_up_time = NA_real_,  # 初始化随访时间为NA
    onset_category = NA_character_  # 初始化疾病状态类别为NA
  ) %>%
  rowwise() %>%
  mutate(
    # 判断是否有疾病发生且疾病发生在入组之后
    has_disease_after_entry = !is.na(disease_date) && disease_date > entry_date,
    
    # 根据疾病发生时间和入组时间的关系分类
    onset_category = case_when(
      is.na(disease_date) ~ "No event",  # 没有疾病记录
      days_diff < -90 ~ "Onset 1",  # 入组前超过90天发病
      days_diff >= -90 & days_diff <= 90 ~ "Onset 2",  # 入组前后90天内发病
      days_diff > 90 ~ "Onset 3"  # 入组后超过90天发病
    ),
    
    # 计算随访时间
    follow_up_time = case_when(
      !is.na(disease_date) & disease_date < end_date ~ as.numeric(difftime(disease_date, entry_date, units = "days")) / 365.25,
      !is.na(end_date) ~ as.numeric(difftime(end_date, entry_date, units = "days")) / 365.25,
      TRUE ~ as.numeric(difftime(as.Date("2022-10-31"), entry_date, units = "days")) / 365.25
    )
  )

# 移除中间变量
icd10_outcome <- icd10_outcome %>%
  select(-entry_date, -disease_date, -lost_date, -death_date, -end_date, -days_diff, -has_disease_after_entry)
###开始合并蛋白组学数据
#蛋白组学数据
file_path <- "C:/Users/Administrator/Desktop/wang_biedong/danbaichabu.csv"
danbaichabu_data <- read.csv(file_path, stringsAsFactors = FALSE)
# 假设 icd10_outcome 和 danbaichabu_data 都已经存在，并且包含 eid 列
# 第一步：创建一个命名向量用于匹配
temp_match <- setNames(icd10_outcome$onset_category, icd10_outcome$eid)
# 第二步：匹配并添加新列，默认 NA 表示没有匹配
danbaichabu_data$onset_category <- temp_match[as.character(danbaichabu_data$eid)]
# 第三步：将 NA 替换为 "No bing"
danbaichabu_data$onset_category[is.na(danbaichabu_data$onset_category)] <- "No bing"
# 第四步：将 onset_category 移动到 eid 后面
# 获取当前所有列名
col_names <- names(danbaichabu_data)
# 找出 eid 的位置
eid_index <- which(names(danbaichabu_data) == "eid")
# 将 onset_category 插入到 eid 后面
new_order <- c(
  col_names[col_names != "onset_category"],   # 排除 onset_category 的列
  "onset_category"                            # 最后加上它
)
# 实际上更准确的做法是：
new_order <- append(
  x = names(danbaichabu_data),
  values = "onset_category",
  after = eid_index
)
# 重新排序数据框的列
danbaichabu_data <- danbaichabu_data[, new_order]
#去除基线前的数据
danbaichabu_data <- danbaichabu_data[danbaichabu_data$onset_category != "Onset 1", ]
####将协变量放进蛋白组学数据里面
file_path <- "C:/Users/Administrator/Desktop/wang_biedong/xiebianliang_data_selected.csv"
xiebianliang_data_selected_data <- read.csv(file_path, stringsAsFactors = FALSE)
# 加载必要的库
library(dplyr)
# 第一步：获取 xiebianliang_data_selected_data 中除 eid 外的所有列名
new_columns <- names(xiebianliang_data_selected_data)[names(xiebianliang_data_selected_data) != "eid"]
# 第二步：只保留需要合并的列（eid + 所有新列）
xiebianliang_subset <- xiebianliang_data_selected_data %>%
  select(eid, all_of(new_columns))  # 确保只取我们想合并的列
# 第三步：按 eid 左连接两个数据集
danbaichabu_data <- danbaichabu_data %>%
  left_join(xiebianliang_subset, by = "eid")
# 第四步：重新排序列，将 eid 放第一位，接着是 xiebianliang 的所有列，最后是原有其它列
danbaichabu_data <- danbaichabu_data %>%
  select(eid, all_of(new_columns), everything())
####计算各列的缺失值及百分比
missing_df <- data.frame(
  column = names(danbaichabu_data),
  missing_count = colSums(is.na(danbaichabu_data)),
  total = nrow(danbaichabu_data),
  missing_percent = round(colMeans(is.na(danbaichabu_data)) * 100, 2)
)

print(missing_df)
####对合并后的相关协变量进行多重插补
# Step 1: 安装 mice 包（如果尚未安装）
#if (!require("mice")) {
# install.packages("mice")
#}

library(mice)
library(dplyr)
# Step 3: 提取需要插补的变量子集
vars_to_impute <- c(
  "smoking_status_0", "drinking_status_0", "ethnicity_0",
  "discoast_0", "BMI_category", "tdi", "score_diet",
  "physical_activity", "household_income"
)

# 确保因子变量是 factor 类型（mice 需要正确识别变量类型）
danbaichabu_data <- danbaichabu_data %>%
  mutate(
    smoking_status_0 = as.factor(smoking_status_0),
    drinking_status_0 = as.factor(drinking_status_0),
    ethnicity_0 = as.factor(ethnicity_0),
    BMI_category = as.factor(BMI_category),
    household_income = as.factor(household_income),
    physical_activity = as.factor(physical_activity)
  )

# Step 4: 设置随机种子以确保结果可重复
set.seed(123)

# Step 5: 构建插补模型
# m = 插补数据集数量（通常取 5）
# method = 插补方法（自动检测或手动设置）
# maxit = 迭代次数（默认为 10）

imputation_model <- mice(
  data = danbaichabu_data[, vars_to_impute],
  m = 5,                 # 创建 5 组插补数据
  method = "cart",       # 使用分类与回归树（CART）进行插补，适用于混合类型变量
  maxit = 10,            # 最大迭代次数
  seed = 123,
  print = FALSE          # 不打印每一步信息
)

# Step 6: 查看插补过程摘要（可选）
summary(imputation_model)

# Step 7: 提取完整插补后的数据集列表（是一个 list）
imputed_datasets <- complete(imputation_model, action = "long", include = FALSE)

# Step 8: 如果你只需要一份合并后的完整数据集（例如第一组插补结果）
danbaichabu_imputed <- complete(imputation_model, 1)

# Step 9: 将插补后的数据合并回原数据框中（保留其他未插补列）
danbaichabu_data_imputed <- danbaichabu_data %>%
  select(-all_of(vars_to_impute)) %>%   # 删除原始含 NA 的列
  bind_cols(danbaichabu_imputed)        # 添加插补后的列

# Step 10: 再次检查缺失值（应为 0）
cat("\n【插补后缺失值统计】\n")
print(sapply(danbaichabu_data_imputed, function(x) sum(is.na(x))))
###查看一下插补后的缺失值咋样
missing_df <- data.frame(
  column = names(danbaichabu_data_imputed),
  missing_count = colSums(is.na(danbaichabu_data_imputed)),
  total = nrow(danbaichabu_data_imputed),
  missing_percent = round(colMeans(is.na(danbaichabu_data_imputed)) * 100, 2)
)

print(missing_df)
####对插补后的数据进行基线表的绘制，p值和描述性统计都需要有
# 加载必要的包
library(tidyverse)
library(gtsummary)

# 选择需要的变量
selected_vars <- c("gender", "smoking_status_0", "drinking_status_0", 
                   "ethnicity_0", "age_0", "discoast_0", "BMI_category", 
                   "education_cleaned", "tdi", "score_diet", "physical_activity", 
                   "score_pattern", "Employment.status", "household_income", 
                   "diabetes.x", "Cardiovascular.disease.y", "hypertension.x")

# 创建基线特征表格
baseline_table <- danbaichabu_data_imputed %>%
  # 选择变量
  select(all_of(selected_vars), onset_category) %>%
  # 创建汇总表
  tbl_summary(
    by = onset_category,  # 按onset_category分组
    type = list(
      c("age_0", "discoast_0", "tdi") ~ "continuous",  # 指定连续变量
      all_categorical() ~ "categorical"  # 其余为分类变量
    ),
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",  # 连续变量: 均值(标准差)
      all_categorical() ~ "{n} ({p}%)"    # 分类变量: 频数(百分比)
    ),
    digits = all_continuous() ~ 2  # 保留2位小数
  ) %>%
  # 添加p值
  add_p(
    test = list(
      all_continuous() ~ "t.test",  # 连续变量用t检验
      all_categorical() ~ "chisq.test"  # 分类变量用卡方检验
    ),
    test.args = all_tests("t.test") ~ list(var.equal = TRUE)  # 假设方差相等
  ) %>%
  # 添加总体列
  add_overall() %>%
  # 修改表头
  modify_header(
    label ~ "**变量**",
    stat_0 ~ "**总体**\nN = {N}",
    p.value ~ "**P值**"
  ) %>%
  # 加粗变量名
  bold_labels() %>%
  # 修改表格标题
  modify_caption("表1. 按onset_category分组的基线特征比较")

# 显示表格
baseline_table
#保存为word文件
#install.packages("flextable")
library(flextable)
baseline_table %>% as_flex_table() %>% flextable::save_as_docx(path = "基线特征表.docx")
####建立模型进行cox回归预测分析
##先把数据拆分出来，分为结局，蛋白，协变量
file_path <- "C:/Users/Administrator/Desktop/wang_biedong/danbaichabu.csv"
danbaichabu1_data <- read.csv(file_path, stringsAsFactors = FALSE)
#提取结局数据+跟踪时间
disesae_outcome <- danbaichabu_data_imputed %>%
  select(eid, onset_category) %>%
  rename(disease_outcome = onset_category)
# 方法1：使用left_join合并（推荐）
disesae_outcome <- disesae_outcome %>%
  left_join(
    select(icd10_outcome, eid, follow_up_time),  # 只选择eid和follow_up_time列
    by = "eid",
    suffix = c("", "_new")  # 避免列名冲突（可选）
  ) %>%
  rename(follow_up_time_merged = follow_up_time)  # 重命名新列（可选）
#对于其他eid进行随访时间计算
# 加载必要的包
library(dplyr)
library(lubridate)

# 假设 disease_outcome 是包含所有患者的数据框
# 包含的日期列可能有：p53_0（入组时间）、p191（失访时间）、p40000（死亡时间）

calculate_follow_up_time <- function(data) {
  data %>%
    mutate(
      # 显式保留 eid（即使不参与计算）
      eid = eid,
      
      # 转换日期列为Date类型
      entry_date = as.Date(ifelse(is.na(p53_i0) | p53_i0 == "", NA, p53_i0)),
      lost_date = as.Date(ifelse(is.na(p191) | p191 == "", NA, p191)),
      death_date = as.Date(ifelse(is.na(p40000_i0) | p40000_i0 == "", NA, p40000_i0)),
      
      end_date = pmin(lost_date, death_date, na.rm = TRUE),
      
      follow_up_time = case_when(
        !is.na(end_date) ~ as.numeric(difftime(end_date, entry_date, units = "days")) / 365.25,
        TRUE ~ as.numeric(difftime(as.Date("2022-12-31"), entry_date, units = "days")) / 365.25
      ),
      
      .keep = "used"  # 只保留 used 的列（但因为我们加了 eid，它也会保留）
    )
}
# 应用函数计算随访时间
# 应用函数并插入 follow_up_time 到 eid 列之后
icd10_outcome_data_with_followup <- icd10_outcome_data %>%
  calculate_follow_up_time() %>%
  relocate(follow_up_time, .after = "eid")
#加上eid和将没病的人随访时间补进来
# Step 1: 提取 icd10_outcome_data_with_followup 中的 eid 和 follow_up_time
follow_up_info <- icd10_outcome_data_with_followup %>%
  select(eid, follow_up_time)
# Step 2: 提取 disesae_outcome 中 disease_outcome == "No bing" 的部分
no_bing_cases <- disesae_outcome %>%
  filter(disease_outcome == "No bing")
# Step 3: 将 no_bing_cases 和 follow_up_info 按 eid 左连接，获取对应的 follow_up_time
updated_no_bing <- no_bing_cases %>%
  left_join(follow_up_info, by = "eid") %>%  # 按 eid 匹配随访时间
  mutate(
    # 将新的 follow_up_time 填入 follow_up_time_merged 列
    follow_up_time_merged = follow_up_time,
    .keep = "unused"  # 可选：删除临时列 follow_up_time
  )
# Step 4: 提取 disesae_outcome 中 disease_outcome != "No bing" 的部分
other_cases <- disesae_outcome %>%
  filter(disease_outcome != "No bing")
# Step 5: 合并更新后的 no_bing_case 和 other_case，形成最终结果
disesae_outcome <- bind_rows(updated_no_bing, other_cases) %>%
  arrange(eid)  # 按 eid 排序便于查看


#提取所需要用到的协变量数据
disesae_xie <- danbaichabu_data_imputed %>%
  select(
    eid,
    gender,
    smoking_status_0,
    drinking_status_0,
    ethnicity_0,
    age_0,
    discoast_0,
    BMI_category,
    education_cleaned,
    tdi,
    score_diet,
    physical_activity,
    score_pattern,
    Employment.status,
    household_income,
    diabetes.x,
    Cardiovascular.disease.y,
    hypertension.x
  )
#蛋白数据提取
# 获取 danbaichabu1_data 的列名
cols_to_keep <- names(danbaichabu1_data)
disease_danbai <- danbaichabu_data_imputed %>%
  select(all_of(cols_to_keep))
####提取好各个数据开始进行cox回归，建立好相关的模型
library(dplyr)
library(survival)
library(broom)
library(ggplot2)
library(ggrepel)
library(grid)
#install.packages("gridExtra")
library(gridExtra)

# Step 1: 合并数据框并创建生存对象
cox_data <- disesae_outcome %>%
  inner_join(disease_danbai, by = "eid") %>%
  inner_join(disesae_xie, by = "eid")

# 设置事件变量：不是 "No bing" 的为发病事件（event = 1）
cox_data <- cox_data %>%
  mutate(event = ifelse(disease_outcome != "No bing", 1, 0))

# 创建生存对象
cox_data$surv_obj <- Surv(time = cox_data$follow_up_time_merged, event = cox_data$event)

# ✅ 提取所有蛋白质列名（即 disesae_danbai 中除 eid 外的所有列）
protein_vars <- names(disease_danbai)[names(disease_danbai) != "eid"]

# Step 2: 构建四个 Cox 模型，逐步调整协变量

# Model 1: 不调整任何协变量
model1 <- coxph(surv_obj ~ ., data = select(cox_data, surv_obj, all_of(protein_vars)))

# Model 2: 调整人口学变量
covars_model2 <- c("gender", "age_0", "ethnicity_0", "discoast_0",
                   "education_cleaned", "tdi", "Employment.status", "household_income")
model2 <- coxph(surv_obj ~ ., data = select(cox_data, surv_obj, all_of(protein_vars), all_of(covars_model2)))

# Model 3: 加入生活方式因素
covars_model3 <- c("smoking_status_0", "drinking_status_0", "BMI_category",
                   "score_diet", "physical_activity", "score_pattern")
model3 <- coxph(surv_obj ~ ., data = select(cox_data, surv_obj, all_of(protein_vars),
                                            all_of(c(covars_model2, covars_model3))))

# Model 4: 加入基础疾病因素
covars_model4 <- c("diabetes.x", "Cardiovascular.disease.y", "hypertension.x")
model4 <- coxph(surv_obj ~ ., data = select(cox_data, surv_obj, all_of(protein_vars),
                                            all_of(c(covars_model2, covars_model3, covars_model4))))

# Step 3: 提取结果 + 校正 p 值 + 添加 -log10(FDR)
extract_results <- function(model) {
  tidy(model, exponentiate = TRUE) %>%
    filter(!str_detect(term, "surv_obj")) %>%  # 去掉无关行
    filter(term != "(Intercept)") %>%          # 去掉截距项
    rename(HR = estimate,
           fdr_adjusted = FDR,
           Model2_Characteristics = term) %>%
    mutate(
      log10_p = -log10(fdr_adjusted),
      diff_expr = ifelse(fdr_adjusted < 0.05 & HR > 1, "Red (p < 0.05, HR > 1)",
                         ifelse(fdr_adjusted < 0.05 & HR < 1, "Blue (p < 0.05, HR < 1)", "Not significant")),
      label = ""
    )
}

# 提取每个模型的结果
results_list <- list(
  model1 = extract_results(model1),
  model2 = extract_results(model2),
  model3 = extract_results(model3),
  model4 = extract_results(model4)
)

# 定义绘图函数
plot_volcano_with_annotations <- function(data, model_name) {
  # 筛选出最显著的 10 个点（p 值最小）
  top_10_significant <- head(data[order(data$fdr_adjusted), ], 10)
  
  # 筛选出 HR 最大的 10 个点
  top_10_hr_max <- head(data[order(-data$HR), ], 10)
  
  # 筛选出 HR 最小的 10 个点
  top_10_hr_min <- head(data[order(data$HR), ], 10)
  
  # 合并这三组数据
  selected_points <- rbind(top_10_significant, top_10_hr_max, top_10_hr_min)
  
  # 去除重复的行
  selected_points <- unique(selected_points)
  
  # 更新标签列
  data$label <- ifelse(data$Model2_Characteristics %in% selected_points$Model2_Characteristics,
                       data$Model2_Characteristics, "")
  
  nature_colors <- c("Red (p < 0.05, HR > 1)" = "red",
                     "Blue (p < 0.05, HR < 1)" = "blue",
                     "Not significant" = "#999999")
  
  # 绘制火山图
  p_volcano <- ggplot(data, aes(x = HR, y = log10_p, color = diff_expr)) +
    geom_point(alpha = 0.8, size = 1.5, shape = 19) +
    scale_color_manual(values = nature_colors) +
    labs(x = "HR", y = "-Log10(p-value)", title = paste0("Volcano Plot - ", model_name)) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      legend.position = "none"
    ) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
    geom_vline(xintercept = 1, linetype = "dashed", color = "black") +
    geom_text_repel(aes(label = label),
                    max.overlaps = Inf,
                    size = 3.5,
                    segment.color = "gray50",
                    box.padding = 0.5,
                    point.padding = 0.5)
  
  # 绘制转置后的直方图
  p_fdr_hist <- ggplot(data, aes(y = log10_p)) +
    geom_histogram(bins = 100, fill = "lightblue", color = "black", orientation = "y") +
    labs(x = "N of -log10FDR") +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid = element_blank(),
      panel.background = element_rect(fill = NA, color = NA)
    )
  
  # 绘制 HR 分布曲线
  p_hr_hist <- ggplot(data, aes(x = HR)) +
    geom_histogram(bins = 100, fill = "lightblue", color = "black", orientation = "x") +
    labs(y = "N of HR", x = 'HR') +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid = element_blank(),
      panel.background = element_rect(fill = NA, color = NA)
    )
  
  # 组合图形
  grid.arrange(p_hr_hist, nullGrob(), p_volcano, p_fdr_hist,
               ncol = 2, nrow = 2,
               widths = c(3, 0.5),
               heights = c(0.5, 3))
}

# Step 5: 绘制每个模型的火山图，并可选保存图像
model_names <- c("Model 1", "Model 2", "Model 3", "Model 4")
for (i in seq_along(results_list)) {
  plot_volcano_with_annotations(results_list[[i]], model_names[i])
  
  # 可选：保存图像
  ggsave(filename = paste0("volcano_plot_", i, ".png"), width = 10, height = 8, dpi = 300)
}






# 安装 fs 包（如果尚未安装）
install.packages("fs")

library(fs)
folder_path <- "F:/ubk/ubk1"

# 统计文件数量（不包括目录）
files <- dir_ls(folder_path, type = "file")
file_count <- length(files)
print(paste("文件夹内共有", file_count, "个文件"))

# 包含子目录的文件
all_files <- dir_ls(folder_path, recurse = TRUE, type = "file")
total_count <- length(all_files)
print(paste("包含子目录共有", total_count, "个文件"))













setwd("C:/Users/Administrator/Desktop/wang_biedong")# 设置工作目录（如果需要）
file_path <- "C:/Users/Administrator/Desktop/wang_biedong/danbaizuxue.csv"
danbaizuxue_data <- read.csv(file_path, stringsAsFactors = FALSE)

##统计这个表有多少行和列
# 查看数据的行数和列数
dimensions <- dim(danbaizuxue_data)
# 输出结果
cat("数据集包含", dimensions[1], "行和", dimensions[2], "列。\n")
####计算各列的缺失值及百分比
missing_df <- data.frame(
  column = names(danbaizuxue_data),
  missing_count = colSums(is.na(danbaizuxue_data)),
  total = nrow(danbaizuxue_data),
  missing_percent = round(colMeans(is.na(danbaizuxue_data)) * 100, 2)
)
print(missing_df)
####想看一下NA值比例大于20%的
library(dplyr)
# 筛选缺失比例大于 20% 的列
missing_over_20 <- missing_df %>%
  filter(missing_percent > 20)
# 打印结果
print(missing_over_20)
####删除大于20%的蛋白，有6个cst1, ctss, endou, glipr1, npm1, pcolce
library(dplyr)
# 删除指定列
danbaizuxue_data <- danbaizuxue_data %>%
  select(-c(cst1, ctss, endou, glipr1, npm1, pcolce))
# 查看结果维度
dim(danbaizuxue_data)
#####进行最小值-0.01插补
library(dplyr)
library(purrr)
danbaizuxue_data <- danbaizuxue_data %>%
  map_df(~ {
    min_val <- min(.x, na.rm = TRUE)
    ifelse(is.na(.x), min_val - 0.01, .x)
  })
#输出文件
write.csv(danbaizuxue_data, "danbaichabu.csv", row.names = FALSE)


library(survival)
library(broom)
library(dplyr)

# Step 1: 合并数据并创建生存对象（略）
# cox_data 已经包含 surv_obj 和多个蛋白列

# Step 2: 获取所有蛋白列名
protein_vars <- names(disease_danbai)[names(disease_danbai) != "eid"]

# Step 3: 对每个蛋白单独建模并保存结果
all_results <- lapply(protein_vars, function(protein) {
  
  # 构建公式：surv_obj ~ protein
  formula <- as.formula(paste("surv_obj ~", protein))
  
  # 构建模型（注意：这里要选择只包含 eid, surv_obj 和当前蛋白的数据框）
  model_data <- select(cox_data, surv_obj, !!sym(protein))
  
  # 拟合 Cox 模型
  model <- tryCatch({
    coxph(formula, data = model_data)
  }, error = function(e) {
    message("Error with protein: ", protein, " - ", e$message)
    return(NULL)
  })
  
  if (!is.null(model)) {
    # 提取 tidy 结果（原始系数，不 exponentiate）
    result_df <- tidy(model) %>%
      select(term, estimate, std.error, statistic, p.value) %>%
      rename(coef = estimate) %>%
      filter(term != "(Intercept)") %>%
      mutate(protein = protein)
    
    return(result_df)
  } else {
    return(NULL)
  }
})

# Step 4: 合并所有结果
all_results_df <- bind_rows(all_results)

# Step 5: 添加 FDR 校正和 -log10(FDR)
all_results_df <- all_results_df %>%
  mutate(
    fdr = p.adjust(p.value, method = "fdr"),
    log10_fdr = -log10(fdr)
  )

# Step 6: 查看最终结果
print(all_results_df)

# 可选：保存为 CSV 文件
write.csv(all_results_df, "cox_all_proteins_results.csv", row.names = FALSE)


# 删除 p.value 等于 0 的行（避免 log(0) 错误）
non_zero_indices <- which(all_results_df$p.value > 0)
all_results_df <- all_results_df[non_zero_indices, , drop = FALSE]

# 计算 -log10(p.value)，用于绘图 y 轴
all_results_df$log_pvalue <- -log10(all_results_df$p.value)
all_results_df <- all_results_df[all_results_df$p.value > 0, ]
all_results_df$log_pvalue <- -log10(all_results_df$p.value)
# 添加显著性分类
all_results_df <- all_results_df %>%
  mutate(Significance = case_when(
    coef < 0 & fdr < 0.05 ~ "Inverse significant",   # 负相关且显著
    coef > 0 & fdr < 0.05 ~ "Positive significant",  # 正相关且显著
    TRUE ~ "Nonsignificant"                              # 不显著
  ))

# 只标注前50个最显著的蛋白，避免重叠过多
top_labels <- all_results_df %>%
  filter(Significance != "Nonsignificant") %>%
  arrange(p.value) %>%
  head(50)
# 定义颜色映射
color_mapping <- c(
  "Inverse significant" = "royalblue3",
  "Positive significant" = "red3",
  "Nonsignificant" = "grey"
)


library(ggplot2)
library(ggrepel)

# 美化后的火山图
volcano_plot <- ggplot(all_results_df, aes(x = coef, y = log10_fdr, color = Significance)) +
  
  # 散点图，设置点的大小和透明度
  geom_point(size = 2.5, alpha = 0.8) +
  
  # 自定义颜色映射（确保你已经定义了 color_mapping）
  scale_color_manual(values = color_mapping) +
  
  # 设置坐标轴标签和标题
  labs(
    x = "Beta coefficient",  # 横坐标标签改为 Beta coefficient
    y = "-log10(FDR)",       # 纵坐标标签
    title = "Volcano Plot of Protein Associations with Outcome"  # 图表标题
  ) +
  
  
  
  # 设置主题细节：字体、图例位置、背景颜色等
  theme(
    plot.title = element_text(hjust = 0.5, family = "Times New Roman", size = 14),  # 设置图表标题居中、字体和大小
    axis.text = element_text(family = "Times New Roman", size = 12),               # 设置坐标轴文本的字体和大小
    axis.title = element_text(family = "Times New Roman", size = 14),              # 设置坐标轴标题的字体和大小
    legend.position = "top",                                                       # 将图例放置在顶部
    legend.title = element_text(family = "Times New Roman", size = 12),            # 设置图例标题的字体和大小
    legend.text = element_text(family = "Times New Roman", size = 12),             # 设置图例文本的字体和大小
    panel.grid.major.y = element_line(color = "gray90"),                           # 设置主要网格线的颜色
    panel.grid.major.x = element_line(color = "gray90"),                           # 设置次要网格线的颜色
    panel.background = element_rect(fill = "white", colour = NA),                  # 设置绘图区背景为白色
    plot.background = element_rect(fill = "white", colour = NA)                    # 设置整个图表背景为白色
  ) +
  
  # 显著性水平的横线（FDR = 0.05）
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#000000") +
  
  # Beta = 0 的竖直线
  geom_vline(xintercept = 0, linetype = "dashed", color = "#000000") +
  
  # 添加显著蛋白名称（避免重叠）
  geom_text_repel(
    data = all_results_df %>% filter(Significance != "Nonsignificant"),
    aes(label = protein),
    size = 3,
    max.overlaps = 20,
    box.padding = unit(0.3, "lines"),
    point.padding = unit(0.5, "lines")
  )

# 打印图形
print(volcano_plot)
# 保存高质量的图形
ggsave("volcano_plot_high_quality.png", plot = volcano_plot, width = 10, height = 8, dpi = 600)
##保存所有蛋白及其差异值
write.csv(all_results_df, file = "差异蛋白.csv", row.names = FALSE)







