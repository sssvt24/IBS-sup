#目录位置
setwd("C:/Users/Administrator/Desktop/wang_biedong")# 设置工作目录（如果需要）
####利用差异蛋白的GWAS和结局的GWAS来做两样般的MR
###调整芬兰和GWAS catalog数据形式
###芬兰数据库读取
# 设置文件路径（注意Windows路径需用/或\\）
library(readr)
# 设置文件路径（注意Windows路径需用/或\\）
file_path <- "C:/Users/Administrator/Desktop/wang_biedong/ibs_zuxue/GWAS_MR/finngen_R12_K11_IBS.gz"
library(data.table)
if (file.exists(file_path)) {
  # 自动检测分隔符（TSV或CSV）
  data1 <- fread(file_path)
  cat("文件读取成功！前5行预览：\n")
  print(head(data1, 5))
} else {
  stop("文件不存在，请检查路径！")
}
# 方法1：直接使用 names() 修改列名.改芬兰数据的名字
names(data1)[names(data1) == "rsids"] <- "SNP"
names(data1)[names(data1) == "alt"] <- "1_effectallele"
names(data1)[names(data1) == "ref"] <- "1_otherallele"
names(data1)[names(data1) == "sebeta"] <- "se"
names(data1)[names(data1) == "af_alt"] <- "eaf"
###GAWS catalog数据读取
# 文件路径
file_path <- "C:/Users/Administrator/Desktop/wang_biedong/ibs_zuxue/GWAS_MR/34741163-GCST90016564-EFO_0000555.h.tsv.gz"
# 使用 gzfile 读取压缩文件
data <- read.table(gzfile(file_path), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
#改列名
names(data)[names(data) == "hm_rsid"] <- "SNP"
names(data)[names(data) == "hm_effect_allele"] <- "1_effect allele"
names(data)[names(data) == "hm_other_allele"] <- "1_other allele"
names(data)[names(data) == "standard_error"] <- "se"
names(data)[names(data) == "p_value"] <- "pval"
names(data)[names(data) == "hm_pos"] <- "pos"
names(data)[names(data) == "hm_chrom"] <- "#chrom"
names(data)[names(data) == "hm_effect_allele_frequency"] <- "eaf"
#####调整蛋白的ukbppp数据形式
#先用一个蛋白跑,再批量跑


# 解压文件
untar("F:/ubk/ubk1/ARAF_P10398_OID31260_v1_Oncology_II.tar", exdir = "F:/ubk/ubk1/ARAF_extracted")
folder_path <- "F:/ubk/ubk1/ARAF_extracted/"# 设置解压后的文件夹路径
files <- list.files(folder_path, pattern = "\\.gz$", full.names = TRUE, recursive = TRUE)
# 读取并合并所有.gz文件
library(data.table)
data_list <- lapply(files, fread)
combined_data <- rbindlist(data_list, fill = TRUE)  # 使用fill=TRUE处理列不一致的情况
# 4. 数据格式转换
# 首先复制原始数据避免修改原对象
formatted_data <- copy(combined_data)
# 转换LOG10P为pval（注意新列名为pval）
if ("LOG10P" %in% colnames(formatted_data)) {
  formatted_data[, pval := 10^(-LOG10P)]
}

# 列名映射关系
col_mapping <- c(
  "CHROM" = "#chrom",
  "GENPOS" = "pos",
  "ALLELE0" = "1_other allele",
  "ALLELE1" = "1_effect allele",
  "BETA" = "beta",
  "SE" = "se",
  "A1FREQ" = "eaf",
  "ID" = "ID38"
)

# 应用列名更改
for (old_name in names(col_mapping)) {
  if (old_name %in% colnames(formatted_data)) {
    setnames(formatted_data, old_name, col_mapping[old_name])
  }
}
# 5. rsID转换
# 设置CRAN镜像为清华源（国内加速）
#options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
# 安装核心包
#install.packages(c("MungeSumstats", "BiocManager"))
# 通过Bioconductor安装基因组包
#BiocManager::install(c("BSgenome.Hsapiens.NCBI.GRCh38", 
#"SNPlocs.Hsapiens.dbSNP144.GRCh38"))
# 安装 BiocManager（如果尚未安装）
#if (!require("BiocManager", quietly = TRUE))
# install.packages("BiocManager")
# 通过 Bioconductor 安装 MungeSumstats
#BiocManager::install("MungeSumstats")
library(MungeSumstats)
library(BSgenome.Hsapiens.NCBI.GRCh38)
library(SNPlocs.Hsapiens.dbSNP144.GRCh38)
library(GenomicRanges)
library(data.table)

# formatted_data <- fread("your_file.csv")
setDT(formatted_data)
# 1. 从 ID38 提取 chr 和 pos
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
setnames(rsid_dt, "seqnames", "#chrom")  # 使用setnames安全修改列名
setnames(rsid_dt, "RefSNP_id", "rsid")  # 修改列名
# 验证结果
head(rsid_dt[, .(`#chrom`, pos, rsid)])  # 查看前几行
table(rsid_dt$`#chrom`)  # 检查染色体分布
##删除没有匹配的rsid行，保留最后的
# 1. 确保关键列数据类型一致
formatted_data[, `:=`(
  `#chrom` = as.character(`#chrom`),
  pos = as.integer(pos)
)]

rsid_dt[, `:=`(
  `#chrom` = as.character(`#chrom`),
  pos = as.integer(pos)
)]
# 2. 使用更新连接合并rsid（高效方法）
formatted_data[rsid_dt, rsid := i.rsid, on = c("#chrom", "pos")]
formatted_data <- formatted_data[!is.na(rsid)]# 3. 删除没有rsid的记录

###开始用蛋白数据和2个结局分开做2样本的mr
# 安装 remotes（如果尚未安装）
#if (!requireNamespace("remotes", quietly = TRUE)) {
# install.packages("remotes")
#}
# 从 GitHub 安装 TwoSampleMR
#remotes::install_github("MRCIEU/TwoSampleMR")
library(TwoSampleMR)
library(dplyr)
library(ggplot2)
library(ieugwasr)


# 设置你的访问令牌
#ieugwasr::set_access_token("eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiIyNTgyMTUzNDk2QHFxLmNvbSIsImlhdCI6MTc1MTY4NDUyNSwiZXhwIjoxNzUyODk0MTI1fQ.Sa1Ibh0HO62AvJg2nSNBhUyNSxIruRdTdqj9P61JY-JPqkb8oxCUxxSb--c23VCkFKKIB8VUwv9nDPmhe43YVQ2VTDGiystyqbCwqqqbCpxHvKPWzU939xFXQtQAESLA-NqaijEi2JFqgG0RCOUYB80UNIpFfhVWst-GujAQ9tAo3B4Ix2jSU-OdaXMzyMz8xWoamhFY3JTTQoPMN5UcjZbpin5Vp8Vsoy4n-P568SRsLRTHmAQDp9QFoqP7UuaCBp7oL35fgBUne2TmlcczgWuCX5871Mm4s2RHm66Mu-tVDbznOnYg9cokNlq3qog9AXc-qBRVuEpNimCLI53QJg")
Sys.setenv(OPENGWAS_JWT="eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiIyNTgyMTUzNDk2QHFxLmNvbSIsImlhdCI6MTc1MTY4NDUyNSwiZXhwIjoxNzUyODk0MTI1fQ.Sa1Ibh0HO62AvJg2nSNBhUyNSxIruRdTdqj9P61JY-JPqkb8oxCUxxSb--c23VCkFKKIB8VUwv9nDPmhe43YVQ2VTDGiystyqbCwqqqbCpxHvKPWzU939xFXQtQAESLA-NqaijEi2JFqgG0RCOUYB80UNIpFfhVWst-GujAQ9tAo3B4Ix2jSU-OdaXMzyMz8xWoamhFY3JTTQoPMN5UcjZbpin5Vp8Vsoy4n-P568SRsLRTHmAQDp9QFoqP7UuaCBp7oL35fgBUne2TmlcczgWuCX5871Mm4s2RHm66Mu-tVDbznOnYg9cokNlq3qog9AXc-qBRVuEpNimCLI53QJg") #这个token就是保存下来一长串的值，复制进去就可以了
#exp<-extract_instruments(outcomes= c("ieu-b-40"),p1 = 5e-08)，#能提取数据就说明ok
# 验证API是否连通
ieugwasr::api_status()  # 应返回"API is healthy"
#install.packages("ieugwasr")
#蛋白作为暴露数据
exposure_dat <- as.data.frame(formatted_data) %>%  # 关键转换
  rename(
    position = pos,
    other_allele = `1_other allele`,
    effect_allele = `1_effect allele`,
    pval = pval,
    snp = rsid
  ) %>%
  mutate(
    id.exposure = "exposure",
    exposure = "exposure",
    units.exposure = "SD",
    samplesize.exposure = N
  ) %>%
  format_data(
    type = "exposure",
    snp_col = "snp",
    beta_col = "beta",
    se_col = "se",
    effect_allele_col = "effect_allele",
    other_allele_col = "other_allele",
    eaf_col = "eaf",
    pval_col = "pval",
    chr_col = "chr",
    pos_col = "position"
  )


##结局数据提取，data1是GWAS catalog
outcome1_dat <- as.data.frame(data) %>%  # 关键转换：data.table → data.frame
  rename(
    snp = SNP,
    effect_allele.outcome = `1_effect allele`,
    other_allele.outcome = `1_other allele`,
    eaf.outcome = effect_allele_frequency,
    beta.outcome = beta,
    se.outcome = se,
    pval.outcome = pval
  ) %>%
  mutate(
    id.outcome = "outcome1",
    outcome = "Disease A"
  ) %>%
  format_data(  # 此时输入已是data.frame
    type = "outcome",
    snp_col = "snp",
    beta_col = "beta.outcome",
    se_col = "se.outcome",
    effect_allele_col = "effect_allele.outcome",
    other_allele_col = "other_allele.outcome",
    eaf_col = "eaf.outcome",
    pval_col = "pval.outcome"
  )
#data2是catalog
outcome2_dat <- as.data.frame(data1) %>%  # 关键转换：data.table → data.frame
  rename(
    snp = SNP,
    effect_allele.outcome = `1_effectallele`,  # 注意列名无空格
    other_allele.outcome = `1_otherallele`,
    eaf.outcome = eaf,
    beta.outcome = beta,
    se.outcome = se,
    pval.outcome = pval
  ) %>%
  mutate(
    id.outcome = "outcome2",
    outcome = "Disease B"
  ) %>%
  format_data(  # 此时输入已是data.frame
    type = "outcome",
    snp_col = "snp",
    beta_col = "beta.outcome",
    se_col = "se.outcome",
    effect_allele_col = "effect_allele.outcome",
    other_allele_col = "other_allele.outcome",
    eaf_col = "eaf.outcome",
    pval_col = "pval.outcome"
  )


library(TwoSampleMR)
library(ggplot2)

# -----------------------------
# 1. 获取工具变量（提取与暴露显著相关的 SNPs）
# -----------------------------
# 使用 p < 5e-8 筛选强相关 SNPs
clumped_exposure <- clump_data(exposure_dat)

# 查看 clumped 数据结构
head(clumped_exposure)

# -----------------------------
# 2. 将 clumped SNPs 与各个结局数据匹配
# -----------------------------
# 结局 1：gwas数据
dat_gwas <- harmonise_data(
  exposure_dat = clumped_exposure,
  outcome_dat = outcome1_dat
)
# 结局 2：芬兰数据库
dat_fenlan <- harmonise_data(
  exposure_dat = clumped_exposure,
  outcome_dat = outcome2_dat
)


# -----------------------------
# 4. 执行 MR 分析
# -----------------------------
# 结局1分析,芬兰数据库
#install.packages('mr.raps', repos = c('https://mrcieu.r-universe.dev', 'https://cloud.r-project.org'))
library(mr.raps)
resfenlan <- mr(
  dat_fenlan,
  method_list = c(
    "mr_ivw",                # 默认逆方差加权
    "mr_egger_regression",   # 校正多效性
    "mr_weighted_median",    # 对离群值稳健
    "mr_simple_mode",        # 简单众数法 (非加权)
    "mr_weighted_mode"       # 加权众数法 (基于精度加权)
  )
)
# 计算置信区间和其他指标
resfenlan <- resfenlan %>%
  mutate(
    # 计算95%置信区间
    lo_ci = b - 1.96 * se,
    up_ci = b + 1.96 * se,
    
    # 计算OR值及其95%置信区间
    or = exp(b),
    or_lci95 = exp(lo_ci),
    or_uci95 = exp(up_ci),
    
    # 创建CI字符串表示
    CI = sprintf("[%.4f, %.4f]", lo_ci, up_ci),
    
    # 选定的变量(这里假设使用所有SNP，你可以根据实际情况修改)
    selected_variables = paste0("All ", nsnp, " SNPs"),
    
    # 计算调整后的p值(使用Bonferroni校正)
    padjusted = p.adjust(pval, method = "bonferroni")
  )

# 重新排列列，使结果更易读
resfenlan <- resfenlan %>%
  select(id.exposure, id.outcome, outcome, exposure, method, nsnp, 
         b, se, pval, padjusted, lo_ci, up_ci, CI, 
         or, or_lci95, or_uci95, selected_variables)

# 打印结果
print(resfenlan)


# GWAScatalog数据分析
resgwass <- mr(
  dat_gwas,
  method_list = c(
    "mr_ivw",                # 默认逆方差加权
    "mr_egger_regression",   # 校正多效性
    "mr_weighted_median",    # 对离群值稳健
    "mr_simple_mode",        # 简单众数法 (非加权)
    "mr_weighted_mode"       # 加权众数法 (基于精度加权)
  )
)
# 计算置信区间和其他指标
resgwass <- resgwass %>%
  mutate(
    # 计算95%置信区间
    lo_ci = b - 1.96 * se,
    up_ci = b + 1.96 * se,
    
    # 计算OR值及其95%置信区间
    or = exp(b),
    or_lci95 = exp(lo_ci),
    or_uci95 = exp(up_ci),
    
    # 创建CI字符串表示
    CI = sprintf("[%.4f, %.4f]", lo_ci, up_ci),
    
    # 选定的变量(这里假设使用所有SNP，你可以根据实际情况修改)
    selected_variables = paste0("All ", nsnp, " SNPs"),
    
    # 计算调整后的p值(使用Bonferroni校正)
    padjusted = p.adjust(pval, method = "bonferroni")
  )

# 重新排列列，使结果更易读
resgwass <- resgwass %>%
  select(id.exposure, id.outcome, outcome, exposure, method, nsnp, 
         b, se, pval, padjusted, lo_ci, up_ci, CI, 
         or, or_lci95, or_uci95, selected_variables)

# 打印结果
print(resgwass)


# -----------------------------
# 5. 多效性检验与异质性分析,1是芬兰，2是结局
# -----------------------------
# 结局1芬兰
heterogeneity_fenlan <- mr_heterogeneity(dat_fenlan)
print(heterogeneity_fenlan)
#跑离群值
mr_presso_fenlan <- run_mr_presso(dat_fenlan,NbDistribution = 1000)
print(mr_presso_fenlan)
##水平多效性检验
mr_pleiotropy_fenlan <- mr_pleiotropy_test(dat_fenlan)
print(mr_pleiotropy_fenlan)
##获取单独的每个SNP的效应值
res_single_fenlan <- mr_singlesnp(dat_fenlan)
print(res_single_fenlan)
##获取单独的每个SNP的效应值
res_single_fenlan <- mr_singlesnp(dat_fenlan)
print(res_single_fenlan)
##留一法分析
res_loo_fenlan <- mr_leaveoneout(dat_fenlan)
print(res_loo_fenlan)
###
##散点图 
#用IVW，mr-egger两种方法
res1 <- mr(dat_fenlan,method_list = c("mr_ivw","mr_egger_regression"))
p1_fenlan <- mr_scatter_plot(res1, dat_fenlan)
p1_fenlan[[1]]
library(ggplot2)
ggsave(p1[[1]], file="resfenlan.pdf", width=7, height=7)
#森林图
p2_fenlan <- mr_forest_plot(res_single_fenlan)
p2_fenlan[[1]]
##保存图片
ggsave(p2[[1]], file="p2fenlan.pdf", width=7, height=7)
##留一法图 
p3_fenlan <- mr_leaveoneout_plot(res_loo_fenlan)
p3_fenlan[[1]]
##保存图片
ggsave(p3[[1]], file="p3fenlan.pdf", width=7, height=7)
##漏斗图 
res_single_fenlan <- mr_singlesnp(dat_fenlan)
p4_fenlan <- mr_funnel_plot(res_single_fenlan)
p4_fenlan[[1]]
##保存图片
ggsave(p4[[1]], file="p4fenlan.pdf", width=7, height=7)


# 结局2gwas
heterogeneity_gwas <- mr_heterogeneity(dat_gwas)
print(heterogeneity_gwas)
#跑离群值
mr_presso_gwas <- run_mr_presso(dat_gwas,NbDistribution = 1000)
print(mr_presso_gwas)
##水平多效性检验
mr_pleiotropy_gwas <- mr_pleiotropy_test(dat_gwas)
print(mr_pleiotropy_gwas)
##获取单独的每个SNP的效应值
res_single_gwas <- mr_singlesnp(dat_gwas)
print(res_single_gwas)
##获取单独的每个SNP的效应值
res_single_gwas <- mr_singlesnp(dat_gwas)
print(res_single_gwas)
##留一法分析
res_loo_gwas <- mr_leaveoneout(dat_gwas)
print(res_loo_gwas)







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
# 检查是否能检测到 K58
detected_k58 <- sum(grepl("K58", icd10_outcome_data$p41270_cleaned, ignore.case = FALSE))
# 输出结果
cat("Detected K58 instances:", detected_k58, "\n")
# 筛选出包含 K85 的行
filtered_data <- icd10_outcome_data %>%
  filter(grepl("K58", p41270_cleaned, ignore.case = FALSE))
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
  if (grepl("K58", filtered_data$p41270[i])) {
    # 分割p41270中的ICD-10编码
    icd_codes <- unlist(strsplit(filtered_data$p41270[i], "\\|"))
    
    # 检查每个ICD-10编码是否包含K64
    for (j in 1:length(icd_codes)) {
      if (grepl("K58", icd_codes[j])) {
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
#开始对所有含有K58的结果进行分类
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
      days_diff < -0 ~ "Onset 1",  # 入组前超过90天发病
      days_diff >= -0 & days_diff <= 0 ~ "Onset 2",  # 入组前后90天内发病
      days_diff > 0 ~ "Onset 3"  # 入组后超过90天发病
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
table(icd10_outcome$onset_category)
###开始合并蛋白组学数据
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
table(danbaichabu_data$onset_category)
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
baseline_table %>% as_flex_table() %>% flextable::save_as_docx(path = "ibs基线特征表.docx")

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
write.csv(all_results_df, "cox_ibs_all_proteins_results.csv", row.names = FALSE)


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
ggsave("ibs未调整协变量.tiff", plot = volcano_plot, width = 10, height = 8, dpi = 600)
##保存所有蛋白及其差异值
write.csv(all_results_df, file = "ibs未调整差异蛋白.csv", row.names = FALSE)


##调整不同模型需要绘制火山图
# Model 2: 基础人口学变量
covars_model2 <- c("gender", "age_0", "ethnicity_0", "discoast_0",
                   "education_cleaned", "tdi", "Employment.status", "household_income")
# Step 3: 对每个蛋白单独建模并保存结果
all_results2 <- lapply(protein_vars, function(protein) {
  
  # 构建公式：surv_obj ~ protein + covariate1 + covariate2 + ...
  formula_str <- paste0("surv_obj ~ ", protein, " + ", paste(covars_model2, collapse = " + "))
  formula <- as.formula(formula_str)
  
  # 构建模型数据：必须包括所有要用到的变量！
  model_data <- cox_data %>%
    select(surv_obj, !!sym(protein), all_of(covars_model2)) %>%
    na.omit()  # 删除缺失值，防止模型出错
  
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
all_results_df2 <- bind_rows(all_results2)

# Step 5: 添加 FDR 校正和 -log10(FDR)
all_results_df2 <- all_results_df2 %>%
  mutate(
    fdr = p.adjust(p.value, method = "fdr"),
    log10_fdr = -log10(fdr)
  )

# Step 6: 查看最终结果
print(all_results_df2)

# 可选：保存为 CSV 文件
write.csv(all_results_df2, "cox_ibs2_all_proteins_results.csv", row.names = FALSE)


# 删除 p.value 等于 0 的行（避免 log(0) 错误）
non_zero_indices <- which(all_results_df2$p.value > 0)
all_results_df2 <- all_results_df2[non_zero_indices, , drop = FALSE]

# 计算 -log10(p.value)，用于绘图 y 轴
all_results_df2$log_pvalue <- -log10(all_results_df2$p.value)
all_results_df2 <- all_results_df2[all_results_df2$p.value > 0, ]
all_results_df2$log_pvalue <- -log10(all_results_df2$p.value)
# 添加显著性分类
all_results_df2 <- all_results_df2 %>%
  mutate(Significance = case_when(
    coef < 0 & fdr < 0.05 ~ "Inverse significant",   # 负相关且显著
    coef > 0 & fdr < 0.05 ~ "Positive significant",  # 正相关且显著
    TRUE ~ "Nonsignificant"                              # 不显著
  ))

# 只标注前50个最显著的蛋白，避免重叠过多
top_labels <- all_results_df2 %>%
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
##对跑出来的数据进行整理
# 筛选出 term 列为蛋白名的行
all_results_df2 <- all_results_df2[all_results_df2$term %in% protein_vars, ]
# 查看筛选后的数据框
print(all_results_df2)
# 美化后的火山图
volcano_plot2 <- ggplot(all_results_df2, aes(x = coef, y = log10_fdr, color = Significance)) +
  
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
    data = all_results_df2 %>% filter(Significance != "Nonsignificant"),
    aes(label = protein),
    size = 3,
    max.overlaps = 20,
    box.padding = unit(0.3, "lines"),
    point.padding = unit(0.5, "lines")
  )

# 打印图形
print(volcano_plot2)
# 保存高质量的图形
ggsave("ibs调整人口协变量.tiff", plot = volcano_plot2, width = 10, height = 8, dpi = 600)
##保存所有蛋白及其差异值
write.csv(all_results_df2, file = "ibs调整人口差异蛋白.csv", row.names = FALSE)


# Model 3: 人口学 + 生活方式变量
covars_model3 <- c(covars_model2, 
                   "smoking_status_0", "drinking_status_0", "BMI_category",
                   "score_diet", "physical_activity", "score_pattern")
# Step 3: 对每个蛋白单独建模并保存结果
all_results3 <- lapply(protein_vars, function(protein) {
  
  # 构建公式：surv_obj ~ protein + covariate1 + covariate2 + ...
  formula_str <- paste0("surv_obj ~ ", protein, " + ", paste(covars_model3, collapse = " + "))
  formula <- as.formula(formula_str)
  
  # 构建模型数据：必须包括所有要用到的变量！
  model_data <- cox_data %>%
    select(surv_obj, !!sym(protein), all_of(covars_model3)) %>%
    na.omit()  # 删除缺失值，防止模型出错
  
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
all_results_df3 <- bind_rows(all_results3)

# Step 5: 添加 FDR 校正和 -log10(FDR)
all_results_df3 <- all_results_df3 %>%
  mutate(
    fdr = p.adjust(p.value, method = "fdr"),
    log10_fdr = -log10(fdr)
  )

# Step 6: 查看最终结果
print(all_results_df3)

# 可选：保存为 CSV 文件
write.csv(all_results_df3, "cox_ibs3_all_proteins_results.csv", row.names = FALSE)


# 删除 p.value 等于 0 的行（避免 log(0) 错误）
non_zero_indices <- which(all_results_df3$p.value > 0)
all_results_df3 <- all_results_df3[non_zero_indices, , drop = FALSE]

# 计算 -log10(p.value)，用于绘图 y 轴
all_results_df3$log_pvalue <- -log10(all_results_df3$p.value)
all_results_df3 <- all_results_df3[all_results_df3$p.value > 0, ]
all_results_df3$log_pvalue <- -log10(all_results_df3$p.value)
# 添加显著性分类
all_results_df3 <- all_results_df3 %>%
  mutate(Significance = case_when(
    coef < 0 & fdr < 0.05 ~ "Inverse significant",   # 负相关且显著
    coef > 0 & fdr < 0.05 ~ "Positive significant",  # 正相关且显著
    TRUE ~ "Nonsignificant"                              # 不显著
  ))

# 只标注前50个最显著的蛋白，避免重叠过多
top_labels <- all_results_df3 %>%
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
##对跑出来的数据进行整理
# 筛选出 term 列为蛋白名的行
all_results_df3 <- all_results_df3[all_results_df3$term %in% protein_vars, ]
# 查看筛选后的数据框
print(all_results_df3)
# 美化后的火山图
volcano_plot3 <- ggplot(all_results_df3, aes(x = coef, y = log10_fdr, color = Significance)) +
  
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
    data = all_results_df3 %>% filter(Significance != "Nonsignificant"),
    aes(label = protein),
    size = 3,
    max.overlaps = 20,
    box.padding = unit(0.3, "lines"),
    point.padding = unit(0.5, "lines")
  )

# 打印图形
print(volcano_plot3)
# 保存高质量的图形
ggsave("ibs调整行为协变量.tiff", plot = volcano_plot3, width = 10, height = 8, dpi = 600)
##保存所有蛋白及其差异值
write.csv(all_results_df3, file = "ibs调整行为差异蛋白.csv", row.names = FALSE)

# Model 4: Model 3 + 基础疾病变量
covars_model4_add <- c("diabetes.x", "Cardiovascular.disease.y", "hypertension.x")
covars_model4 <- c(covars_model3, covars_model4_add)  # 全协变量组合
# Step 3: 对每个蛋白单独建模并保存结果
all_results4 <- lapply(protein_vars, function(protein) {
  
  # 构建公式：surv_obj ~ protein + covariate1 + covariate2 + ...
  formula_str <- paste0("surv_obj ~ ", protein, " + ", paste(covars_model4, collapse = " + "))
  formula <- as.formula(formula_str)
  
  # 构建模型数据：必须包括所有要用到的变量！
  model_data <- cox_data %>%
    select(surv_obj, !!sym(protein), all_of(covars_model4)) %>%
    na.omit()  # 删除缺失值，防止模型出错
  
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
all_results_df4 <- bind_rows(all_results4)

# Step 5: 添加 FDR 校正和 -log10(FDR)
all_results_df4 <- all_results_df4 %>%
  mutate(
    fdr = p.adjust(p.value, method = "fdr"),
    log10_fdr = -log10(fdr)
  )

# Step 6: 查看最终结果
print(all_results_df4)

# 可选：保存为 CSV 文件
write.csv(all_results_df4, "cox_ibs4_all_proteins_results.csv", row.names = FALSE)


# 删除 p.value 等于 0 的行（避免 log(0) 错误）
non_zero_indices <- which(all_results_df4$p.value > 0)
all_results_df4 <- all_results_df4[non_zero_indices, , drop = FALSE]

# 计算 -log10(p.value)，用于绘图 y 轴
all_results_df4$log_pvalue <- -log10(all_results_df4$p.value)
all_results_df4 <- all_results_df4[all_results_df4$p.value > 0, ]
all_results_df4$log_pvalue <- -log10(all_results_df4$p.value)
# 添加显著性分类
all_results_df4 <- all_results_df4 %>%
  mutate(Significance = case_when(
    coef < 0 & fdr < 0.05 ~ "Inverse significant",   # 负相关且显著
    coef > 0 & fdr < 0.05 ~ "Positive significant",  # 正相关且显著
    TRUE ~ "Nonsignificant"                              # 不显著
  ))

# 只标注前50个最显著的蛋白，避免重叠过多
top_labels <- all_results_df4 %>%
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
##对跑出来的数据进行整理
# 筛选出 term 列为蛋白名的行
all_results_df4 <- all_results_df4[all_results_df4$term %in% protein_vars, ]
# 查看筛选后的数据框
print(all_results_df4)
# 美化后的火山图
volcano_plot4 <- ggplot(all_results_df4, aes(x = coef, y = log10_fdr, color = Significance)) +
  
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
    data = all_results_df4 %>% filter(Significance != "Nonsignificant"),
    aes(label = protein),
    size = 3,
    max.overlaps = 20,
    box.padding = unit(0.3, "lines"),
    point.padding = unit(0.5, "lines")
  )

# 打印图形
print(volcano_plot4)
# 保存高质量的图形
ggsave("ibs调整疾病协变量.tiff", plot = volcano_plot4, width = 10, height = 8, dpi = 600)
##保存所有蛋白及其差异值
write.csv(all_results_df4, file = "ibs调整疾病差异蛋白.csv", row.names = FALSE)

###如果是差异蛋白过多，则是选择lasso或是弹性回归分析，和结论相关
# Step 0: 自动安装所需包（如果未安装）
if (!require("glmnet")) install.packages("glmnet")
if (!require("pROC")) install.packages("pROC")

# 加载库
library(glmnet)
library(pROC)

# Step 1: 提取显著蛋白（Inverse significant + Positive significant）
selected_proteins <- all_results_df4$term[
  all_results_df4$Significance %in% c("Inverse significant", "Positive significant")
]

# Step 2: 按 eid 合并蛋白数据和结局数据
merged_data <- merge(
  x = disease_danbai,         # 蛋白表达数据（含 eid）
  y = disesae_outcome,        # 结局数据（含 eid）
  by = "eid",                 # 按 eid 合并
  all.x = TRUE                # 只保留 disease_danbai 中的 eid 样本
)

# Step 3: 构建 X（蛋白表达）和 y（结局变量）
X <- as.matrix(merged_data[, selected_proteins])  # 筛选显著蛋白
X <- scale(X)  # 标准化非常重要！

y <- merged_data$disease_outcome  # 提取结局变量

# Step 4: Lasso 回归建模（Logistic 回归）
fit_lasso <- glmnet(x = X, y = y, family = "binomial", alpha = 1)

# 假设你已经得到了Lasso模型的结果fit_lasso，并且想要标注前50个蛋白
# Step 1: 绘制Lasso系数路径图，不加任何标签
library(glmnet)
library(ggplot2)

# 假设fit_lasso是已经存在的cv.glmnet对象
# 从fit_lasso提取数据用于ggplot2绘图
lambda <- log(fit_lasso$lambda)
coefficients <- coef(fit_lasso)
coefficients <- as.matrix(coefficients[-1,]) # 假设第一行是截距项，去掉

df <- as.data.frame(t(coefficients))
df$lambda <- lambda

# 转换数据框以适应ggplot2的要求
df_melted <- reshape2::melt(df, id.vars = "lambda")

# 使用ggplot2绘制图表
# 使用ggplot2绘制图表
# Step 2: 绘图（全部线条使用灰色，无图例，白色背景）
p <-ggplot(df_melted, aes(x = lambda, y = value, group = variable, colour = variable)) +
  geom_line() +  # 所有路径用灰色
  ggtitle("Lasso Coefficient Paths") +
  xlab("log(lambda)") +
  ylab("Coefficients") +
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),   # 去掉主网格线
    panel.grid.minor = element_blank(),   # 去掉次网格线
    panel.background = element_rect(fill = "white"),  # 设置背景为白色
    plot.background = element_rect(fill = "white"),
    legend.position = "none"              # 不显示图例
  )
# 加一条垂直线表示最佳lambda值
best_lambda <- fit_lasso$lambda.min
p <- p + geom_vline(xintercept = best_lambda, color="red", linetype="dashed")

# 使用ggsave保存图表
ggsave(filename = "lasso回归图.tiff", plot = p, width = 10, height = 8, dpi = 600)
###显示蛋白及其对应的coef
# 交叉验证选择最佳 lambda
cv_lasso <- cv.glmnet(x = X, y = y, family = "binomial", alpha = 1)
# 提取所有 lambda 值
lambda_values <- fit_lasso$lambda

# 获取 beta 系数矩阵（每一列对应一个 lambda 下的系数）
coefficients_matrix <- as.matrix(fit_lasso$beta)

# 获取变量名（蛋白名）
protein_names <- rownames(coefficients_matrix)

# 将系数矩阵转换为数据框以便查看和操作
coef_df <- data.frame(protein_names, coefficients_matrix)
colnames(coef_df) <- c("Protein", paste0("lambda_", seq_along(lambda_values)))
# 查看前几行数据
head(coef_df)
# 解释：这里我们把每个 lambda 对应的系数都放在了不同的列中，
# ---------------------------
# 步骤5：提取最佳lambda值下的系数
# ---------------------------

# 通过交叉验证找到最佳lambda值
optimal_lambda <- cv_lasso$lambda.min

# 获取该lambda下的所有系数（包含截距项）
all_coef <- coef(fit_lasso, s = optimal_lambda)

# 转换为数据框并整理格式
coef_result <- data.frame(
  Protein = rownames(all_coef),  # 蛋白名称
  Coefficient = as.numeric(all_coef)  # 对应系数
)

# 移除截距项(通常第一行是截距)
coef_result <- coef_result[-1, ]

# 筛选非零系数（LASSO筛选出的重要蛋白）
significant_proteins <- coef_result[coef_result$Coefficient != 0, ]

# 按系数绝对值从大到小排序
significant_proteins <- significant_proteins[order(abs(significant_proteins$Coefficient), decreasing = TRUE), ]

# 打印前50个重要蛋白
print(head(significant_proteins, 50))

# 保存结果到CSV文件
write.csv(significant_proteins, "重要蛋白及系数.csv", row.names = FALSE)

# ---------------------------
# 步骤6：绘制重要蛋白系数图
if(nrow(significant_proteins) > 0) {
  # 选择前20个蛋白展示
  top_n <- min(20, nrow(significant_proteins))
  top_proteins <- significant_proteins[1:top_n, ]
  
  # 创建系数条形图
  library(ggplot2)
  coef_plot <- ggplot(top_proteins, 
                      aes(x = reorder(Protein, Coefficient), 
                          y = Coefficient, 
                          fill = ifelse(Coefficient > 0, "Positive significant", "Inverse significant"))) +
    geom_bar(stat = "identity") +
    coord_flip() +
    scale_fill_manual(
      values = c("Positive significant" = "red", "Inverse significant" = "blue"),
      guide = guide_legend(title = NULL)
    ) +
    labs(title = "Important proteins of LASSO",
         subtitle = paste("Best lambda:", round(optimal_lambda, 5)),
         x = "Protein",
         y = "Coefficient") +
    theme_minimal() +
    theme(
      text = element_text(family = "Times", face = "bold", color = "#000000"), # 全局字体设置
      plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(size = 12, hjust = 0.5),
      axis.title = element_text(size = 12, face = "bold"),
      axis.text = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 10, face = "bold"),
      legend.position = "top",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  # 保存高清图片
  ggsave("重要蛋白系数图.tiff", plot = coef_plot, 
         width = 10, height = 8, dpi = 600, bg = "white")
  
  print(coef_plot)
} else {
  message("警告：没有蛋白被LASSO模型选中，请检查输入数据或调整参数")
}

# ---------------------------
# 步骤7：补充诊断图形
# ---------------------------

# 7.1 交叉验证误差曲线
plot(cv_lasso, 
     main = "LASSO交叉验证误差曲线",
     family = "Times",  # 设置新罗马字体
     col.main = "#000000",  # 标题黑色
     font.main = 2,  # 加粗
     col.lab = "#000000",  # 坐标轴标签黑色
     font.lab = 2,  # 坐标轴标签加粗
     col.axis = "#000000",  # 坐标轴刻度黑色
     font.axis = 2,  # 坐标轴刻度加粗
     cex.main = 1.2,  # 标题字号
     cex.lab = 1.1,  # 坐标轴标签字号
     lwd = 2)  # 线条加粗
grid()
abline(v = log(optimal_lambda), col = "red", lty = 2)
legend("topright", legend = c("最佳lambda"), col = "red", lty = 2)
# 保存图片（需要先创建绘图窗口）
dev.copy(tiff, "LASSO_交叉验证误差曲线.tiff", 
         width = 8, height = 6, units = "in", res = 600)
dev.off()

#####输出插补好的所有蛋白和协变量
write.csv(disease_danbai, file = "danbai_chabuhou.csv", row.names = FALSE)
write.csv(disesae_xie, file = "xiebian_chabuhou.csv", row.names = FALSE)



Sys.setenv(OPENGWAS_JWT="eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiIxMzE0ODIwMjA3OEAxNjMuY29tIiwiaWF0IjoxNzUxMjgyMzY1LCJleHAiOjE3NTI0OTE5NjV9.jqJ7qvjmsEclI3KztAMElnbUiStJwm8w2cQ16npk0jhzltEwpg79WubLNxoWUQVL5U1uLzucULThx947cuOdUSEUGIXzCcFiBBq7EE5e0xj62HqXiVG5Q03XXYBpy3rA59ppSZPwsfnLMNx84HxXNc4QdrrA5yRfXppBHHceSrUk21hrv7s5i0Z8U5aulRjxZbZYFSiZ0u5c45QD2jK5kSktQMhf4Ue_sTWanF4YuVuujbSE8Se8gODGE58n5_BavSbRmrhO6bhAjINELl3kAcebg9LMhy-WxuCqVoNIK-ejQDb0uwBXkeCXdQPWv84KxQcthi_zaL8A5Nd8IYQhfQ")
library(dplyr)
library(ieugwasr)
#查看当前token
ieugwasr::get_opengwas_jwt()
#返回用户名、账号类型，token过期时间
ieugwasr::user()
######################运行前设置TOKRN
#运行MR
library(TwoSampleMR)
#提取暴露数据的工具变量
exposure_dat <- extract_instruments(outcomes = 'ebi-a-GCST90018798')###暴露
#############本地暴露
exposure_dat <- read_exposure_data(
  filename = "exposure.F.csv",  # 暴露数据文件名
  sep = ",",                    # 文件分隔符
  snp_col = "SNP",              # SNP列名
  beta_col = "beta.exposure",   # beta值列名
  se_col = "se.exposure",       # 标准误列名
  pval_col = "pval.exposure",   # p值列名
  effect_allele_col = "effect_allele.exposure", # 效应等位基因列名
  other_allele_col = "other_allele.exposure",   # 其他等位基因列名
  eaf_col = "eaf.exposure",     # 效应等位基因频率列名
  phenotype_col = "exposure",   # 表型列名
  samplesize_col = "samplesize.exposure", # 样本量列名
  chr_col = "chr.exposure",     # 染色体列名
  pos_col = "pos.exposure",     # 位置列名
  clump = FALSE                 # 是否进行clumping
)


R2a=2*exposure_dat$beta.exposure*exposure_dat$beta.exposure*exposure_dat$eaf.exposure*(1-exposure_dat$eaf.exposure)
R2b=2*exposure_dat$se.exposure*exposure_dat$se.exposure*exposure_dat$samplesize.exposure*exposure_dat$eaf.exposure*(1-exposure_dat$eaf.exposure)
R2=R2a/(R2a+R2b)

exposure_dat$F_statistics=R2*(exposure_dat$samplesize.exposure-2)/(1-R2)

exposure_dat=exposure_dat[exposure_dat$F_statistics>10,]

exposure_dat$exposure=stringr::str_sub(exposure_dat$exposure,1,15)

write.csv(exposure_dat,"./暴露数据_IEU_KO.csv",row.names = F)
#提取结局数据（在线）
outcome_dat <- extract_outcome_data(snps=exposure_dat$SNP, outcomes="ieu-b-4961")######修改结局ID
###芬兰数据（在线和本地只能跑一个）
outcome_dat <-read_outcome_data(snps=exposure_dat$SNP,
                                filename="finngen_R10_K11_APHTA_RECUR_INCLAVO.gz", 
                                sep = "\t",
                                snp_col = "rsids",
                                beta_col = "beta",
                                se_col = "sebeta",
                                effect_allele_col = "alt",
                                other_allele_col = "ref",
                                pval_col = "pval",
                                eaf_col = "af_alt")
# 取交集
exposure_dat=exposure_dat[exposure_dat$SNP %in% outcome_dat$SNP,]

harmonised_dat <- harmonise_data(
  exposure_dat, 
  outcome_dat,
  action= 3)

## MR分析并计算PVE

mr_modified <- function(dat = harmonised_dat, prop_var_explained = T)
{
  mr_res <- mr(dat)
  
  pve <- dat %>% 
    dplyr::select(id.exposure, beta.exposure, se.exposure, samplesize.exposure) %>% 
    dplyr::group_by(id.exposure) %>% 
    dplyr::summarise(pve = sum((beta.exposure^2)/(beta.exposure^2 + samplesize.exposure*se.exposure^2)))
  
  if(prop_var_explained)
  {
    mr_res <- mr_res %>% 
      dplyr::left_join(pve, by = "id.exposure")
  }
  
  return(mr_res)
}

mr_res <- mr_modified(harmonised_dat, prop_var_explained = T)
mr_res<-generate_odds_ratios(mr_res)
write.csv(mr_res, file="mr_res.csv", row.names=F)
#  异质性 ，用处不大
# 当存在显著的异质性（p<0.05）时，结果不太可靠
heter_dat=mr_heterogeneity(harmonised_dat)
write.csv(heter_dat, file="table.heterogeneity.csv", row.names=F)

# 水平多效性检验，用处不大
#如果该截距项与0差异很大（pval < 0.05），说明存在水平多效性
pleio_dat=mr_pleiotropy_test(harmonised_dat)
write.csv(pleio_dat, file="table.pleiotropy.csv", row.names=F)


dat<-harmonised_dat

#如果MR分析中限定方法，如只用mr_egger和mr_ivw
mr(dat, method_list = c("mr_egger_regression", "mr_ivw"))

#使用随机效应模型
RE <-mr(dat,method_list=c('mr_ivw_mre'))
REOR <-generate_odds_ratios(RE)
write.csv(REOR,"./随机效应模型_OR.csv",row.names = F)
#固定效应模型
FE <-mr(dat,method_list=c('mr_ivw_fe'))
FEOR <-generate_odds_ratios(FE)
write.csv(FEOR,"./固定效应模型_OR.csv",row.names = F)
#安装完运行
library(MRPRESSO)
mr_presso(BetaOutcome ="beta.outcome", BetaExposure = "beta.exposure", SdOutcome ="se.outcome", SdExposure = "se.exposure", 
          OUTLIERtest = TRUE,DISTORTIONtest = TRUE, data = dat, NbDistribution = 1000,  
          SignifThreshold = 0.05)

#逐个剔除检验
single <- mr_leaveoneout(dat)
mr_leaveoneout_plot(single)
#散点图
mr_scatter_plot(mr_res,dat)
#森林图
res_single <- mr_singlesnp(dat)
mr_forest_plot(res_single)
#漏斗图
mr_funnel_plot(res_single)
##15. Contamination mixture法(MR分析方法之一)----------
#加做此方法之后，还是以IVW为准
#适用于snp>100个的情况

if (!requireNamespace("MendelianRandomization"))
  install.packages("MendelianRandomization")
library(TwoSampleMR)
library(MendelianRandomization)
library(ggplot2)  # 必须加载
library(ggsci) 
# 正常两样本流程
# 将mr_keep为TRUE的snp行留下来
dat<-dat[dat$mr_keep,]

# 将TwosampleMR包的数据转换成MendelianRandomization的数据
MRinput_dat<-MendelianRandomization::mr_input(bx = dat$beta.exposure, 
                                              bxse = dat$se.exposure,
                                              by = dat$beta.outcome,
                                              byse = dat$se.outcome, 
                                              exposure = dat$exposure[1],
                                              outcome = dat$outcome[1], 
                                              snps = dat$SNP,
                                              effect_allele = dat$effect_allele.exposure, 
                                              other_allele = dat$other_allele.exposure,
                                              eaf = dat$eaf.exposure)


# 开跑
res_MR<-mr_conmix(MRinput_dat,psi = 0, CIMin = NA, CIMax = NA, CIStep = 0.01, alpha = 0.05)

res_TSMR<-mr(dat,method_list = c("mr_ivw","mr_egger_regression","mr_weighted_median"))

# 结果转化函数
resConMix_to_TSMR<-function(res_mr,res_tsmr){
  res_tsmr[nrow(res_tsmr)+1,]<-NA
  res_tsmr[nrow(res_tsmr),c("id.exposure","id.outcome","outcome","exposure")]<-res_tsmr[1,c("id.exposure","id.outcome","outcome","exposure")]
  res_tsmr[nrow(res_tsmr),c("method")]<-class(res_mr)
  res_tsmr[nrow(res_tsmr),c("nsnp")]<-res_mr@SNPs
  res_tsmr[nrow(res_tsmr),c("b")]<-res_mr@Estimate
  res_tsmr[nrow(res_tsmr),c("se")]<-res_mr@Psi
  res_tsmr[nrow(res_tsmr),c("pval")]<-res_mr@Pvalue
  return(res_tsmr)
}

# 结果整合
res_total<-resConMix_to_TSMR(res_MR,res_TSMR)

# 散点图
scatter_plot<-mr_scatter_plot(res_total,dat)[[1]]+
  scale_color_lancet()+
  scale_fill_lancet()+
  theme_bw()
# 更改散点图的点的颜色
scatter_plot[["layers"]][[3]][["aes_params"]]$colour<-"black"
# 更改散点图的点的透明度
scatter_plot[["layers"]][[3]][["aes_params"]]$alpha<-0.5
# 更改散点图的横坐标名字
scatter_plot[["labels"]][["x"]]<-"SNP effect on hypothyroidism"
# 更改散点图的横坐标名字
scatter_plot[["labels"]][["y"]]<-"SNP effect on POCS"
scatter_plot
dev.off()#清空画板









