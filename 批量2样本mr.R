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
names(data1)[names(data1) == "#chrom"] <- "chrom"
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
names(data)[names(data) == "hm_chrom"] <- "chrom"

names(data)[names(data) == "hm_effect_allele_frequency"] <- "eaf"
names(data)
#####调整蛋白的ukbppp数据形式
#批量mr，2样本，不同暴露
# 加载必要的R包
library(data.table)      # 用于高效数据操作
library(MungeSumstats)   # GWAS数据格式处理
library(BSgenome.Hsapiens.NCBI.GRCh38)  # 人类基因组参考
library(SNPlocs.Hsapiens.dbSNP144.GRCh38)  # dbSNP数据库
library(GenomicRanges)   # 基因组坐标处理
library(readxl)          # 读取Excel文件
library(parallel)        # 并行计算支持

# 设置并行计算核心数（保留2个核心给系统）
num_cores <- detectCores() - 2  # 检测CPU核心数
options(mc.cores = num_cores)   # 设置并行核心数

# ======================
# 1. 读取蛋白名称列表
# ======================
# 从Excel文件读取蛋白名称（假设在第2列）
# 设置文件路径，给出一个差异蛋白的excel名单，第一行开始就是蛋白就可以
#excel_path <- "C:/Users/Administrator/Desktop/wang_biedong/ibs_zuxue/GWAS_MR/zuihouchayi_danbai.csv.xlsx"
# 直接读取第二列数据（跳过列名识别）
#protein_list <- read_excel(
  #path = excel_path,
  #col_names = FALSE,  # 不将第一行作为列名
  #range = cell_cols(2),  # 仅读取第二列
  #.name_repair = "minimal"
#)[[1]]  # 提取第一列（即原始第二列）
#stopifnot(length(protein_list) == 94)  # 确保正好94个蛋白
# 加载必要的包
library(data.table)  # 用于高效数据操作
library(archive)     # 用于解压tar文件
library(parallel)    # 并行处理

# 设置路径
#tar_dir <- "F:/ubk/ubk1"       # tar文件所在目录
# 0. 创建进度记录文件
#log_file <- "logfile.txt"
#writeLines(paste("Processing started at:", Sys.time()), con = log_file)

# 1. 定义处理单个蛋白的函数
#process_protein <- function(protein_name) {
  # 记录开始处理
 # log_msg <- paste0(Sys.time(), " - Processing: ", protein_name)
  #write(log_msg, file = log_file, append = TRUE)
  
 # tryCatch({
    # 1.1 查找匹配的tar文件（支持不同版本命名）
    #tar_files <- list.files(
    #  path = tar_dir,
    #  pattern = paste0("^", protein_name, "_.*\\.tar$"), # 匹配蛋白名开头的tar
    #  full.names = TRUE
   # )
    
   # if (length(tar_files) == 0) {
   #   msg <- paste0(protein_name, " - No matching tar file found")
    #  write(msg, file = log_file, append = TRUE)
    #  return(NULL)
  #  }
    
    # 1.2 创建蛋白专属目录（在原始tar目录下）
   # protein_folder <- file.path(tar_dir, protein_name)
   # if (!dir.exists(protein_folder)) {
   #   dir.create(protein_folder)
  #  }
   # 
    # 1.3 解压到专属目录
  #  archive_extract(tar_files[1], dir = protein_folder) # 只处理找到的第一个匹配文件
    
    # 1.4 合并所有.gz文件
  #  gz_files <- list.files(
     # path = protein_folder,
  #    pattern = "\\.gz$",
     # full.names = TRUE,
   #   recursive = TRUE  # 递归查找子目录
  #  )
    
  #  if (length(gz_files) == 0) {
   #   msg <- paste0(protein_name, " - No .gz files found after extraction")
   #   write(msg, file = log_file, append = TRUE)
   #   return(NULL)
  #  }
    
    # 并行读取并合并数据
  #  merged_data <- rbindlist(
 #     mclapply(gz_files, function(f) {
 #       dt <- tryCatch({
 #         dt <- fread(f)
 #         dt[, source_file := basename(f)]  # 添加来源标记
   #       dt
    #    }, error = function(e) {
     #     msg <- paste0(protein_name, " - Error reading ", f, ": ", e$message)
       #   write(msg, file = log_file, append = TRUE)
    #      NULL
    #    })
  #      return(dt)
 #     }),
   #   fill = TRUE  # 自动填充缺失列
    #)
    
    # 1.5 保存合并结果到蛋白目录
  #  output_file <- file.path(protein_folder, paste0(protein_name, "_merged.csv"))
#    fwrite(merged_data, output_file)
    
    # 记录成功
   # msg <- paste0(protein_name, " - Successfully processed. Output: ", output_file)
   # write(msg, file = log_file, append = TRUE)
    
  #  return(output_file)
    
 # }, error = function(e) {
    # 记录错误
  #  msg <- paste0(protein_name, " - Processing failed: ", e$message)
  #  write(msg, file = log_file, append = TRUE)
 #   return(NULL)
 # })
#}

# 2. 批量处理所有蛋白（并行）
#success_files <- mclapply(protein_list, process_protein)
##
# 3. 生成处理报告
#processed_count <- sum(!sapply(success_files, is.null))
#report <- paste(
 # "\n===== Final Report =====",
 # paste("Total proteins:", length(protein_list)),
 # paste("Successfully processed:", processed_count),
 # paste("Failed:", length(protein_list) - processed_count),
 # paste("Detailed log see:", log_file),
 # sep = "\n"
#)

#cat(report)
# 找出哪些处理成功，哪些失败
#is_success <- !sapply(success_files, is.null)
#processed_count <- sum(is_success)
# 找出失败的蛋白质名称
#failed_proteins <- protein_list[!is_success]
#print(failed_proteins)

###批量数据改名字
library(readxl)
library(data.table)

# Step 1: 从Excel中读取蛋白列表（第二列），确保正好94个
excel_path <- "C:/Users/Administrator/Desktop/wang_biedong/ibs_zuxue/GWAS_MR/zuihouchayi_danbai.csv.xlsx"
library(readxl)
# 读取第二列数据（假设没有列名）
protein_list <- read_excel(excel_path, col_names = FALSE)[[2]]
# 计算并输出蛋白名字的总数
protein_count <- length(protein_list)
cat("总共有", protein_count, "个蛋白名字\n")
# Step 2: 设置主目录路径
main_dir <- "F:/ubk/ubk1"
# Step 3: 构建每个蛋白对应的CSV文件路径
csv_paths <- sapply(protein_list, function(protein_name) {
  folder_path <- file.path(main_dir, protein_name)       # 文件夹路径
  csv_file <- paste0(protein_name, "_merged.csv")        # 文件名
  csv_path <- file.path(folder_path, csv_file)           # 完整路径
  
  if (dir.exists(folder_path) && file.exists(csv_path)) {
    return(csv_path)
  } else {
    message("⚠️ 路径不存在或文件缺失：", csv_path)
    return(NULL)
  }
})

# 过滤掉 NULL（即跳过不存在的路径）
valid_indices <- !is.null(csv_paths)
names(csv_paths) <- names(protein_list) <- protein_list  # 保持名称一致方便追踪
csv_paths <- csv_paths[valid_indices]
protein_list <- protein_list[valid_indices]

# Step 4: 列名映射关系
col_mapping <- c(
  "CHROM" = "chrom",
  "GENPOS" = "pos",
  "ALLELE0" = "1_other allele",
  "ALLELE1" = "1_effect allele",
  "BETA" = "beta",
  "SE" = "se",
  "A1FREQ" = "eaf",
  "ID" = "ID38"
)

# Step 5: 数据处理函数
process_file <- function(protein_name, csv_path) {
  tryCatch({
    # 读取数据
    dt <- fread(csv_path)
    
    # LOG10P 转换为 pval
    if ("LOG10P" %in% colnames(dt)) {
      dt[, pval := 10^(-LOG10P)]
    }
    
    # 重命名列
    for (old in names(col_mapping)) {
      if (old %in% colnames(dt)) {
        setnames(dt, old, col_mapping[[old]])
      }
    }
    
    # 构建输出路径
    output_path <- file.path(dirname(csv_path), paste0(protein_name, "_simple.csv"))
    
    # 写出结果
    fwrite(dt, output_path, na = "")
    
    message("✅ 成功处理：", protein_name)
    return(output_path)
    
  }, error = function(e) {
    message("❌ 失败处理：", protein_name, " | 错误：", e$message)
    return(NULL)
  })
}

# Step 6: 批量处理所有文件
results <- mapply(process_file, protein_list, csv_paths, SIMPLIFY = FALSE)

# Step 7: 统计成功与失败
success_files <- Filter(Negate(is.null), results)
failed_proteins <- protein_list[!(protein_list %in% names(success_files))]

# Step 8: 输出统计信息
cat("\n📊 总结：\n")
cat("共需处理：", length(protein_list), "个蛋白\n")
cat("成功处理：", length(success_files), "个蛋白\n")
cat("处理失败：", length(failed_proteins), "个蛋白\n")

if (length(failed_proteins) > 0) {
  cat("\n⚠️ 失败蛋白列表：\n")
  print(failed_proteins)
}

####批量处理，risd的转换
library(MungeSumstats)
library(BSgenome.Hsapiens.NCBI.GRCh38)
library(SNPlocs.Hsapiens.dbSNP144.GRCh38)
library(GenomicRanges)
library(data.table)

excel_path <- "C:/Users/Administrator/Desktop/wang_biedong/ibs_zuxue/GWAS_MR/zuihouchayi_danbai.csv.xlsx"
library(readxl)
# 读取第二列数据（假设没有列名）
protein_list <- read_excel(excel_path, col_names = FALSE)[[2]]

library(data.table)
library(GenomicRanges)
library(BSgenome.Hsapiens.NCBI.GRCh38)
library(SNPlocs.Hsapiens.dbSNP144.GRCh38)
library(MungeSumstats)
# 加载必要的包  稍等我找个亭子
library(readxl)
library(cli) # 用于进度显示
# 1. 读取蛋白列表 ------------------------------------------------------------
excel_path <- "C:/Users/Administrator/Desktop/wang_biedong/ibs_zuxue/GWAS_MR/zuihouchayi_danbai.csv.xlsx"
protein_list <- read_excel(excel_path, col_names = FALSE)[[2]] |> na.omit() |> as.character()

##单个改rsid
# file_path <- "F:/ubk/ubk1/ADAMTS13/ADAMTS13_simple.csv"
for (protein_name in protein_list) {
  # protein_name = 'ADAMTS13'
  file_path <- paste0("F:/ubk/ubk1/", protein_name, "/", protein_name, "_simple.csv")
  output_file <- paste0("F:/ubk/ubk1/", protein_name, "/", protein_name, "_RSID.csv")
  print (file_path)
  print (output_file)
  # formatted_data <- read.csv(file_path, stringsAsFactors = FALSE)
  # setDT(formatted_data)  # 就地转换为 data.table，不复制数据，效率高
  formatted_data <- fread(file_path, select = c("chrom", "pos", "ID38"))
  print('数据读取结束')
  # 1. 从 ID38 提取 chr 和 pos。1：299：
  # formatted_data[, c("chr", "pos") := .(tstrsplit(ID38, ":", fixed = TRUE, fill = NA)[[1]], 
  #                                       tstrsplit(ID38, ":", fixed = TRUE, fill = NA)[[2]])]
  formatted_data[, chr := as.character(chrom)]
  formatted_data[, pos := as.integer(pos)]
  print('数据提取结束')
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
  print('重建GRanges对象结束')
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
  print('转换染色体编号结束')
  # 步骤2：修改列名为#chrom（注意特殊字符的处理）
  setnames(rsid_dt, "seqnames", "chrom")  # 使用setnames安全修改列名
  setnames(rsid_dt, "RefSNP_id", "rsid")  # 修改列名
  print('修改列名结束')
  # 验证结果
  # head(rsid_dt[, .(`chrom`, pos, rsid)])  # 查看前几行
  # table(rsid_dt$`chrom`)  # 检查染色体分布
  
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
  print('验证结果结束')
  
  write.csv(formatted_data, file =output_file, row.names = FALSE)
  # 3. 检查文件是否存在
  if (file.exists(output_file)) {
    print(paste0(protein_name,' 处理完成'))
  } else {
    print(paste0(protein_name,' 处理失败'))
  }
}

library(data.table)
# 主目录和蛋白列表
# 加载必要的包  稍等我找个亭子
library(readxl)
library(cli) # 用于进度显示
# 1. 读取蛋白列表 ------------------------------------------------------------
excel_path <- "C:/Users/Administrator/Desktop/wang_biedong/ibs_zuxue/GWAS_MR/zuihouchayi_danbai.csv.xlsx"
protein_list <- read_excel(excel_path, col_names = FALSE)[[2]] |> na.omit() |> as.character()
main_dir <- "F:/ubk/ubk1"
# 循环处理每个蛋白
for (protein_name in protein_list) {
  
  # 构建输入输出路径
  simple_file <- file.path(main_dir, protein_name, paste0(protein_name, "_simple.csv"))
  rsid_file <- file.path(main_dir, protein_name, paste0(protein_name, "_RSID.csv"))
  merged_file <- file.path(main_dir, protein_name, paste0(protein_name, "_merged.csv"))
  
  # 检查文件是否存在
  if (!file.exists(simple_file)) {
    message("⚠️ simple 文件不存在：", simple_file)
    next
  }
  if (!file.exists(rsid_file)) {
    message("⚠️ rsid 文件不存在：", rsid_file)
    next
  }
  
  # 读取数据
  simple_dt <- fread(simple_file)
  rsid_dt <- fread(rsid_file)
  
  # 检查是否有 ID38 列
  if (!"ID38" %in% names(simple_dt)) {
    stop("simple 文件缺少 'ID38' 列：", simple_file)
  }
  if (!"ID38" %in% names(rsid_dt)) {
    stop("rsid 文件缺少 'ID38' 列：", rsid_file)
  }
  
  # 使用 data.table 的 join 合并数据
  merged_dt <- merge(simple_dt, rsid_dt[, .(ID38, rsid)], by = "ID38", all.x = TRUE)
  
  # 写出结果
  fwrite(merged_dt, merged_file, row.names = FALSE)
  
  # 提示完成
  message("✅ 已生成合并文件：", merged_file)
}




###批量跑mr
library(TwoSampleMR)
library(dplyr)
library(ggplot2)
library(ieugwasr)
library(mr.raps)
##读取结局数据
##结局数据提取，data是GWAS catalog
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
#data1是芬兰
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


library(dplyr)
library(ieugwasr)

# 设置路径（确保路径和文件名正确！）
plink_path <- "C:/Users/Administrator/Desktop/plink/plink.exe"
bfile_path <- "F:/g1000_eur/g1000_eur"  # 实际路径：F:\g1000_eur\g1000_eur.[bed/bim/fam]
# Step 1: 从Excel中读取蛋白列表（第二列），确保正好94个
excel_path <- "C:/Users/Administrator/Desktop/wang_biedong/ibs_zuxue/GWAS_MR/zuihouchayi_danbai.csv.xlsx"
# 读取第二列数据（假设没有列名）
protein_list <- read_excel(excel_path, col_names = FALSE)[[2]]
library(data.table)
# 主目录
main_dir <- "F:/ubk/ubk1"


library(data.table)
library(dplyr)
library(ggplot2)
library(TwoSampleMR)

# 主目录路径
main_dir <- "F:/ubk/ubk1"


# 循环处理每个蛋白
for (protein_name in protein_list) {
  # merged_file <- file.path(main_dir, protein_name, paste0(protein_name, "_merged.csv"))
  
  # 构建输出文件路径（例如：TNFRSF1A_mr_fenlan.csv）
  output_file_fenlan <- file.path(main_dir, protein_name, paste0(protein_name, '_p8loudoutugwas.pdf'))
  
  # 检查输出文件是否已存在，如果存在则跳过
  if (file.exists(output_file_fenlan)) {
    message("⏩ 已处理过：", protein_name, "（输出文件已存在，跳过）")
    next
  }
  
  # 构建输入输出路径
  file_path <- file.path(main_dir, protein_name, paste0(protein_name, "_merged.csv"))
 
  
  # 检查文件是否存在
  if (!file.exists(file_path)) {
    message("⚠️ 文件不存在：", file_path)
    next
  }
  
  # 读取数据
  formatted_data <- fread(file_path)
  
  # 确保列名正确（如果原始列名不是 effect_allele / beta 等，可以在这里调整）
  # 如果列名不一致，建议先 rename 或 setnames
  
  # 转换为 MR 格式
  exposure_dat <- as.data.frame(formatted_data) %>%
    rename(
      position = pos,
      other_allele = `1_other allele`,
      effect_allele = `1_effect allele`,
      pval = pval,
      snp = rsid
    ) %>%
    mutate(
      id.exposure = "exposure",
      exposure = protein_name,                 # 使用蛋白名作为暴露名称
      units.exposure = "SD",
      samplesize.exposure = N                  # 确保 formatted_data 中有 N 列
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
  
  
  # 添加pval列（避免警告）
  exposure_dat$pval <- exposure_dat$pval.exposure
  # 运行clumping 1e-5
  clumped_exposure <- exposure_dat %>%
    rename(rsid = SNP) %>%  # 临时重命名
    ld_clump(
      dat = .,
      clump_kb = 10000,
      clump_r2 = 0.001,
      clump_p = 1e-5,
      bfile = "F:/g1000_eur/g1000_eur",
      plink_bin = "C:/Users/Administrator/Desktop/plink/plink.exe"
    ) %>%
    rename(SNP = rsid)  # 改回原列名
  
  
  dat_gwas <- harmonise_data(
    exposure_dat = clumped_exposure,
    outcome_dat = outcome1_dat
  )
  # 结局 ：芬兰数据库
  dat_fenlan <- harmonise_data(
    exposure_dat = clumped_exposure,
    outcome_dat = outcome2_dat
  )
  #开始进行mr，芬兰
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
  # 保存处理后的数据（可选）
  
  write.csv(resfenlan, file =file.path(main_dir, protein_name, paste0(protein_name, '_mr_fenlan.csv')), row.names = FALSE)
  # 5. 多效性检验与异质性分析,1是芬兰，2是结局
  # -----------------------------
  # 结局1芬兰
  heterogeneity_fenlan <- mr_heterogeneity(dat_fenlan)
  print(heterogeneity_fenlan)
  write.csv(heterogeneity_fenlan, file =file.path(main_dir, protein_name, paste0(protein_name, '_heterogeneity_fenlan.csv')), row.names = FALSE)
  #跑离群值
  mr_presso_fenlan <- run_mr_presso(dat_fenlan,NbDistribution = 1000)
  print(mr_presso_fenlan)
  # write.csv(mr_presso_fenlan, file =file.path(main_dir, protein_name, paste0(protein_name, '_mr_presso_fenlan.csv')), row.names = FALSE)
  saveRDS(mr_presso_fenlan, file = file.path(main_dir, protein_name, paste0(protein_name, '_mr_presso_fenlan.rds')))
  ##水平多效性检验
  mr_pleiotropy_fenlan <- mr_pleiotropy_test(dat_fenlan)
  print(mr_pleiotropy_fenlan)
  write.csv(mr_pleiotropy_fenlan, file =file.path(main_dir, protein_name, paste0(protein_name, 'mr_pleiotropy_fenlan.csv')), row.names = FALSE)
  ##获取单独的每个SNP的效应值
  res_single_fenlan <- mr_singlesnp(dat_fenlan)
  print(res_single_fenlan)
  write.csv(res_single_fenlan, file =file.path(main_dir, protein_name, paste0(protein_name, 'res_single_fenlan.csv')), row.names = FALSE)
 
  ##留一法分析
  res_loo_fenlan <- mr_leaveoneout(dat_fenlan)
  print(res_loo_fenlan)
  write.csv(res_loo_fenlan, file =file.path(main_dir, protein_name, paste0(protein_name, 'res_looliuyi_fenlan.csv')), row.names = FALSE)
  ###
  ##散点图 
  #用IVW，mr-egger两种方法
  res1 <- mr(dat_fenlan,method_list = c("mr_ivw","mr_egger_regression"))
  p1_fenlan <- mr_scatter_plot(res1, dat_fenlan)
  p1_fenlan[[1]]
  library(ggplot2)
  ggsave(p1_fenlan[[1]], file=file.path(main_dir, protein_name, paste0(protein_name, "_sanxinresfenlan.pdf")), width=7, height=7)
  #森林图
  p2_fenlan <- mr_forest_plot(res_single_fenlan)
  p2_fenlan[[1]]
  ##保存图片
  ggsave(p2_fenlan[[1]], file=file.path(main_dir, protein_name, paste0(protein_name, "_senlinfenlan.pdf")), width=7, height=7)
  ##留一法图 
  p3_fenlan <- mr_leaveoneout_plot(res_loo_fenlan)
  p3_fenlan[[1]]
  ##保存图片
  ggsave(p3_fenlan[[1]], file=file.path(main_dir, protein_name, paste0(protein_name, "_liuyifenlan.pdf")), width=7, height=7)
  ##漏斗图 
  res_single_fenlan <- mr_singlesnp(dat_fenlan)
  p4_fenlan <- mr_funnel_plot(res_single_fenlan)
  p4_fenlan[[1]]
  ##保存图片
  ggsave(p4_fenlan[[1]], file=file.path(main_dir, protein_name, paste0(protein_name, "_loudoufenlan.pdf")), width=7, height=7)
  
  
  
  # 结局 2：gwas数据库
  dat_gwas <- harmonise_data(
    exposure_dat = clumped_exposure,
    outcome_dat = outcome1_dat
  )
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
  # 保存处理后的数据（可选）
  write.csv(resgwass, file =file.path(main_dir, protein_name, paste0(protein_name, '_resgwass.csv')), row.names = FALSE)
  # 结局2gwas
  heterogeneity_gwas <- mr_heterogeneity(dat_gwas)
  write.csv(heterogeneity_gwas, file =file.path(main_dir, protein_name, paste0(protein_name, '_heterogeneity_gwas.csv')), row.names = FALSE)
  #跑离群值
  mr_presso_gwas <- run_mr_presso(dat_gwas,NbDistribution = 1000)
  
  #write.csv(mr_presso_gwas, file =file.path(main_dir, protein_name, paste0(protein_name, '_mr_presso_gwas.csv')), row.names = FALSE)
  saveRDS(mr_presso_gwas, file = file.path(main_dir, protein_name, paste0(protein_name, '_mr_presso_gwas.rds')))
  ##水平多效性检验
  mr_pleiotropy_gwas <- mr_pleiotropy_test(dat_gwas)
  write.csv(mr_pleiotropy_gwas, file =file.path(main_dir, protein_name, paste0(protein_name, '_mr_pleiotropy_gwas.csv')), row.names = FALSE)
  ##获取单独的每个SNP的效应值
  res_single_gwas <- mr_singlesnp(dat_gwas)
  write.csv(res_single_gwas, file =file.path(main_dir, protein_name, paste0(protein_name, 'res_single_gwas.csv')), row.names = FALSE)
  ##留一法分析
  res_loo_gwas <- mr_leaveoneout(dat_gwas)
  write.csv(res_loo_gwas, file =file.path(main_dir, protein_name, paste0(protein_name, 'res_loo_gwasc.csv')), row.names = FALSE)
  ##散点图 
  #用IVW，mr-egger两种方法
  res1 <- mr(dat_gwas,method_list = c("mr_ivw","mr_egger_regression"))
  p5_gwas <- mr_scatter_plot(res1, dat_gwas)
  p5_gwas[[1]]
  library(ggplot2)
  ggsave(p5_gwas[[1]], file=file.path(main_dir, protein_name, paste0(protein_name, "_ressandiangwas.pdf")), width=7, height=7)
  #森林图
  p6_gwas <- mr_forest_plot(res_single_gwas)
  p6_gwas[[1]]
  ##保存图片
  ggsave(p6_gwas[[1]], file=file.path(main_dir, protein_name, paste0(protein_name, "_p6senlingwas.pdf")), width=7, height=7)
  ##留一法图 
  p7_gwas <- mr_leaveoneout_plot(res_loo_gwas)
  p7_gwas[[1]]
  ##保存图片
  ggsave(p7_gwas[[1]], file=file.path(main_dir, protein_name, paste0(protein_name, "_p7liuyishougwas.pdf")), width=7, height=7)
  ##漏斗图 
  res_single_gwas <- mr_singlesnp(dat_gwas)
  p8_gwas <- mr_funnel_plot(res_single_gwas)
  p8_gwas[[1]]
  ##保存图片
  ggsave(p8_gwas[[1]], file=file.path(main_dir, protein_name, paste0(protein_name, "_p8loudoutugwas.pdf")), width=7, height=7)
  
  # 输出提示信息
  message("✅ 处理完成：", protein_name)
  #break
}


###统计结果，级p值和adjested的p值，删除大于0.05。
# 存储结果的空数据框
results <- data.frame(
  protein = character(),
  mr_pval = numeric(),
  mr_padjusted = numeric(),
  resgwass_pval = numeric(),
  resgwass_padjusted = numeric(),
  stringsAsFactors = FALSE
)

# 遍历每个蛋白文件夹
for (protein in protein_list) {
  protein_path <- file.path(main_dir, protein)
  
  # 获取该文件夹下的所有csv文件
  files <- list.files(protein_path, pattern = "\\.csv$", full.names = TRUE)
  
  # 初始化两个变量来保存_mr_fenlan和_resgwass的数据
  mr_data <- NULL
  resgwass_data <- NULL
  
  for (file in files) {
    if (grepl("_mr_fenlan", file)) {
      mr_data <- read.csv(file)
    }
    if (grepl("_resgwass", file)) {
      resgwass_data <- read.csv(file)
    }
  }
  
  # 只有当两个文件都存在时才处理
  if (!is.null(mr_data) && !is.null(resgwass_data)) {
    
    # 提取 IVW 方法对应的行
    ivw_mr <- mr_data %>% filter(method == "Inverse variance weighted")
    ivw_res <- resgwass_data %>% filter(method == "Inverse variance weighted")
    
    # 确保只有一行
    if(nrow(ivw_mr) > 0 && nrow(ivw_res) > 0) {
      
      # 提取四个值
      p_mr <- ivw_mr$pval
      padj_mr <- ivw_mr$padjusted
      p_res <- ivw_res$pval
      padj_res <- ivw_res$padjusted
      
      # 【关键判断】只有当两个文件中的 pval 和 padjusted都 > 0.05 时才排除
      if (!( (p_mr > 0.05 & padj_mr > 0.05) & (p_res > 0.05 & padj_res > 0.05) )) {
        
        # 添加到结果中
        results <- bind_rows(results, data.frame(
          protein = protein,
          mr_pval = p_mr,
          mr_padjusted = padj_mr,
          resgwass_pval = p_res,
          resgwass_padjusted = padj_res
        ))
      }
    }
  }
}

# 输出结果到CSV文件
print(results)
##查看这些蛋白的p值和q值【异质性，多效性】和presso离群值

###---------------4个蛋白跑fenlan，1个蛋白跑gwas,反向mr-------------
# 将GWAS catalog数据转换为暴露数据
exposure1_dat <- as.data.frame(data) %>%
  rename(
    snp = SNP,
    effect_allele.exposure = `1_effect allele`,
    other_allele.exposure = `1_other allele`,
    eaf.exposure = effect_allele_frequency,
    beta.exposure = beta,
    se.exposure = se,
    pval.exposure = pval
  ) %>%
  mutate(
    id.exposure = "exposure1",
    exposure = "Disease A"
  ) %>%
  format_data(
    type = "exposure",  # 注意改为exposure
    snp_col = "snp",
    beta_col = "beta.exposure",
    se_col = "se.exposure",
    effect_allele_col = "effect_allele.exposure",
    other_allele_col = "other_allele.exposure",
    eaf_col = "eaf.exposure",
    pval_col = "pval.exposure"
  )

# 将芬兰数据转换为暴露数据
exposure2_dat <- as.data.frame(data1) %>%
  rename(
    snp = SNP,
    effect_allele.exposure = `1_effectallele`,
    other_allele.exposure = `1_otherallele`,
    eaf.exposure = eaf,
    beta.exposure = beta,
    se.exposure = se,
    pval.exposure = pval
  ) %>%
  mutate(
    id.exposure = "exposure2",
    exposure = "Disease B"
  ) %>%
  format_data(
    type = "exposure",  # 注意改为exposure
    snp_col = "snp",
    beta_col = "beta.exposure",
    se_col = "se.exposure",
    effect_allele_col = "effect_allele.exposure",
    other_allele_col = "other_allele.exposure",
    eaf_col = "eaf.exposure",
    pval_col = "pval.exposure"
  )
###----------------2样本
# 反向 MR 流程（疾病 A → BID）

# Step 1: 加载并格式化暴露数据（GWAS catalog）
exposure1_dat <- as.data.frame(data) %>%
  rename(
    snp = SNP,
    effect_allele.exposure = `1_effect allele`,
    other_allele.exposure = `1_other allele`,
    eaf.exposure = effect_allele_frequency,
    beta.exposure = beta,
    se.exposure = se,
    pval.exposure = pval
  ) %>%
  mutate(
    id.exposure = "exposure1",
    exposure = "Disease A"
  ) %>%
  format_data(
    type = "exposure",
    snp_col = "snp",
    beta_col = "beta.exposure",
    se_col = "se.exposure",
    effect_allele_col = "effect_allele.exposure",
    other_allele_col = "other_allele.exposure",
    eaf_col = "eaf.exposure",
    pval_col = "pval.exposure"
  )

# Step 2: 加载并格式化结局数据（BID）
file_path <- "F:/ubk/ubk1/BID/BID_merged.csv"
formatted_data <- fread(file_path)

outcome_bid <- as.data.frame(formatted_data) %>%
  rename(
    position = pos,
    other_allele = `1_other allele`,
    effect_allele = `1_effect allele`,
    pval = pval,
    snp = rsid
  ) %>%
  mutate(
    id.outcome = "outcome_BID",
    outcome = "BID",                 
    units.outcome = "SD",
    samplesize.outcome = N            
  ) %>%
  format_data(
    type = "outcome",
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

# Step 3: LD Clumping
clumped_exposure <- exposure1_dat %>%
  rename(rsid = SNP) %>%
  ld_clump(
    dat = .,
    clump_kb = 10000,
    clump_r2 = 0.001,
    clump_p = 1e-5,
    bfile = "F:/g1000_eur/g1000_eur",
    plink_bin = "C:/Users/Administrator/Desktop/plink/plink.exe"
  ) %>%
  rename(SNP = rsid)

# Step 4: 数据校准
dat_harmonised <- harmonise_data(
  exposure_dat = clumped_exposure,
  outcome_dat = outcome_bid
)
# Step 5: MR 分析（改）
# 检查原始对象是否为 data.table 并强制转换。。。
dat_clean <- as.data.frame(dat_harmonised)

# 清洗数据：去除 NA、Inf 和极端值
dat_clean <- dat_clean %>%
  filter(
    !is.na(beta.exposure), !is.na(beta.outcome),
    !is.infinite(beta.exposure), !is.infinite(beta.outcome),
    abs(beta.exposure) < 5,
    abs(beta.outcome) < 5
  )

# 加一点扰动（防止方差为 0）
set.seed(123)
dat_clean$beta.exposure <- dat_clean$beta.exposure + rnorm(nrow(dat_clean), 0, 0.001)
dat_clean$beta.outcome <- dat_clean$beta.outcome + rnorm(nrow(dat_clean), 0, 0.001)


# 运行 MR 分析（使用清洗后数据）
res_mr <- mr(
  dat_clean,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_simple_mode", "mr_weighted_mode")
)

# Step 5: MR 分析（与正向一致）。。。。。直接跑跑不出来# 错误于density.default(BetaIV.in, weights = weights, bw = h): 'bw'是无限值
res_mr <- mr(
  dat_harmonised,
  method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_simple_mode", "mr_weighted_mode")
)

# Step 6: 计算置信区间 & OR 值
res_mr <- res_mr %>%
  mutate(
    lo_ci = b - 1.96 * se,
    up_ci = b + 1.96 * se,
    or = exp(b),
    or_lci95 = exp(lo_ci),
    or_uci95 = exp(up_ci),
    CI = sprintf("[%.4f, %.4f]", lo_ci, up_ci),
    selected_variables = paste0("All ", nsnp, " SNPs"),
    padjusted = p.adjust(pval, method = "bonferroni")
  ) %>%
  select(id.exposure, id.outcome, outcome, exposure, method, nsnp, 
         b, se, pval, padjusted, lo_ci, up_ci, CI, 
         or, or_lci95, or_uci95, selected_variables)

# Step 7: 保存结果
write.csv(res_mr, "BID_reverse_MR_results.csv", row.names = FALSE)

# Step 8: 异质性和多效性检验
heterogeneity <- mr_heterogeneity(dat_harmonised)
write.csv(heterogeneity, "BID_reverse_MR_heterogeneity.csv", row.names = FALSE)

pleiotropy <- mr_pleiotropy_test(dat_harmonised)
write.csv(pleiotropy, "BID_reverse_MR_pleiotropy.csv", row.names = FALSE)

# Step 9: 单个 SNP 效应值
res_single <- mr_singlesnp(dat_harmonised)
write.csv(res_single, "BID_reverse_MR_singleSNP.csv", row.names = FALSE)

# Step 10: 绘图
p_scatter <- mr_scatter_plot(res_mr, dat_harmonised)
ggsave(p_scatter[[1]], filename = "BID_reverse_MR_scatter.pdf", width = 7, height = 7)

p_forest <- mr_forest_plot(res_single)
ggsave(p_forest[[1]], filename = "BID_reverse_MR_forest.pdf", width = 7, height = 7)

p_funnel <- mr_funnel_plot(res_single)
ggsave(p_funnel[[1]], filename = "BID_reverse_MR_funnel.pdf", width = 7, height = 7)

p_loo <- mr_leaveoneout_plot(mr_leaveoneout(dat_harmonised))
ggsave(p_loo[[1]], filename = "BID_reverse_MR_loo.pdf", width = 7, height = 7)




###批量反向MR###
library(TwoSampleMR)
library(dplyr)
library(ggplot2)
library(data.table)

# Step 0: 定义参数
main_dir <- "F:/ubk/ubk1"
protein_list <- c("FABP5", "HGF", "HPGDS", "SAMD9L")  # 四个蛋白
output_dir <- main_dir  # 输出目录

# Step 1: 已经格式好的芬兰数据 exposure2_dat（来自 data1）
# 将芬兰数据转换为暴露数据
exposure2_dat <- as.data.frame(data1) %>%
  rename(
    snp = SNP,
    effect_allele.exposure = `1_effectallele`,
    other_allele.exposure = `1_otherallele`,
    eaf.exposure = eaf,
    beta.exposure = beta,
    se.exposure = se,
    pval.exposure = pval
  ) %>%
  mutate(
    id.exposure = "exposure2",
    exposure = "Disease B"
  ) %>%
  format_data(
    type = "exposure",  # 注意改为exposure
    snp_col = "snp",
    beta_col = "beta.exposure",
    se_col = "se.exposure",
    effect_allele_col = "effect_allele.exposure",
    other_allele_col = "other_allele.exposure",
    eaf_col = "eaf.exposure",
    pval_col = "pval.exposure"
  )

# Step 2: 批量处理每个蛋白
for (protein_name in protein_list) {
  
  message("🔄 正在处理蛋白：", protein_name)
  
  # 构建文件路径
  file_path <- file.path(main_dir, protein_name, paste0(protein_name, "_merged.csv"))
  output_file <- file.path(output_dir, protein_name, paste0(protein_name, "_reverse_MR_results.csv"))
  
  # 检查输出文件是否已存在，避免重复计算
  if (file.exists(output_file)) {
    message("⏩ 已处理过：", protein_name, "（输出文件已存在，跳过）")
    next
  }
  
  # Step 3: 读取蛋白数据
  if (!file.exists(file_path)) {
    message("⚠️ 文件不存在：", file_path)
    next
  }
  
  formatted_data <- fread(file_path)
  
  # Step 4: 格式化为 outcome 数据
  outcome_dat <- as.data.frame(formatted_data) %>%
    rename(
      position = pos,
      other_allele = `1_other allele`,
      effect_allele = `1_effect allele`,
      pval = pval,
      snp = rsid
    ) %>%
    mutate(
      id.outcome = paste0("outcome_", protein_name),
      outcome = protein_name,
      units.outcome = "SD",
      samplesize.outcome = N
    ) %>%
    format_data(
      type = "outcome",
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
  
  # Step 5: SNP Clumping（使用芬兰数据作为暴露）
  clumped_exposure <- exposure2_dat %>%
    rename(rsid = SNP) %>%
    ld_clump(
      dat = .,
      clump_kb = 10000,
      clump_r2 = 0.001,
      clump_p = 1e-5,
      bfile = "F:/g1000_eur/g1000_eur",
      plink_bin = "C:/Users/Administrator/Desktop/plink/plink.exe"
    ) %>%
    rename(SNP = rsid)
  
  # Step 6: 数据校准
  dat_harmonised <- harmonise_data(
    exposure_dat = clumped_exposure,
    outcome_dat = outcome_dat
  )
  
  # Step 7: 数据清洗和扰动
  dat_clean <- as.data.frame(dat_harmonised) %>%
    filter(
      !is.na(beta.exposure), !is.na(beta.outcome),
      !is.infinite(beta.exposure), !is.infinite(beta.outcome),
      abs(beta.exposure) < 5,
      abs(beta.outcome) < 5
    ) %>%
    mutate(
      beta.exposure = beta.exposure + rnorm(n(), 0, 0.001),
      beta.outcome = beta.outcome + rnorm(n(), 0, 0.001)
    )
  
  
  # Step 8: MR 分析
  res_mr <- tryCatch({
    mr(
      dat_harmonised,
      method_list = c(
        "mr_ivw",
        "mr_egger_regression",
        "mr_weighted_median",
        "mr_simple_mode",
        "mr_weighted_mode"
      )
    )
  }, error = function(e) {
    message("❌ MR 分析失败：", e$message)
    return(NULL)
  })
  
  if (is.null(res_mr)) {
    message("⚠️ MR 分析跳过：", protein_name)
    next
  }
  
  # Step 9: 添加置信区间 & OR 值
  res_mr <- res_mr %>%
    mutate(
      lo_ci = b - 1.96 * se,
      up_ci = b + 1.96 * se,
      or = exp(b),
      or_lci95 = exp(lo_ci),
      or_uci95 = exp(up_ci),
      CI = sprintf("[%.4f, %.4f]", lo_ci, up_ci),
      selected_variables = paste0("All ", nsnp, " SNPs"),
      padjusted = p.adjust(pval, method = "bonferroni")
    ) %>%
    select(id.exposure, id.outcome, outcome, exposure, method, nsnp, 
           b, se, pval, padjusted, lo_ci, up_ci, CI, 
           or, or_lci95, or_uci95, selected_variables)
  
  # Step 10: 保存结果
  write.csv(res_mr, output_file, row.names = FALSE)
  
  # Step 11: 异质性和多效性检验
  heterogeneity <- mr_heterogeneity(dat_harmonised)
  write.csv(heterogeneity, file.path(output_dir, protein_name, paste0(protein_name, "_reverse_MR_heterogeneity.csv")), row.names = FALSE)
  
  pleiotropy <- mr_pleiotropy_test(dat_harmonised)
  write.csv(pleiotropy, file.path(output_dir, protein_name, paste0(protein_name, "_reverse_MR_pleiotropy.csv")), row.names = FALSE)
  
  # Step 12: 单个 SNP 效应值
  res_single <- mr_singlesnp(dat_harmonised)
  write.csv(res_single, file.path(output_dir, protein_name, paste0(protein_name, "_reverse_MR_singleSNP.csv")), row.names = FALSE)
  
  # Step 13: 绘图
  p_scatter <- mr_scatter_plot(res_mr, dat_harmonised)
  ggsave(p_scatter[[1]], filename = file.path(output_dir, protein_name, paste0(protein_name, "_reverse_MR_scatter.pdf")),
         width = 7, height = 7)
  
  p_forest <- mr_forest_plot(res_single)
  ggsave(p_forest[[1]], filename = file.path(output_dir, protein_name, paste0(protein_name, "_reverse_MR_forest.pdf")),
         width = 7, height = 7)
  
  p_funnel <- mr_funnel_plot(res_single)
  ggsave(p_funnel[[1]], filename = file.path(output_dir, protein_name, paste0(protein_name, "_reverse_MR_funnel.pdf")),
         width = 7, height = 7)
  
  p_loo <- mr_leaveoneout_plot(mr_leaveoneout(dat_harmonised))
  ggsave(p_loo[[1]], filename = file.path(output_dir, protein_name, paste0(protein_name, "_reverse_MR_loo.pdf")),
         width = 7, height = 7)
  
  message("✅ 成功完成反向 MR 分析：", protein_name)
}


###共定位分析
library(coloc)
library(dplyr)
library(ggplot2)

main_dir <- "F:/ubk/ubk1"
# 统一 SNP 列名：将 outcome1_dat 中的 "SNP" 改为 "snp"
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
#data1是芬兰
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
outcome1_dat <- outcome1_dat %>% rename(snp = SNP)
outcome2_dat <- outcome2_dat %>% rename(snp = SNP)
# 加载需要的R包
library(tidyr)    # 整理数据
library(readr)    # 读取CSV文件


# 1️⃣ 定义蛋白列表和它们对应的结局，outcome1是gwas
protein_list <- list(
  BID = "Outcome1",
  FABP5 = "Outcome2",
  HGF = "Outcome2",
  HPGDS = "Outcome2",
  SAMD9L = "Outcome2"
)
# 4. 定义样本量
outcome_N <- list(
  Outcome1 = 53400,
  Outcome2 = 407993
)

# 4. 定义共定位分析函数 ------------------------------------------------
run_coloc_and_plot <- function(protein_name, outcome_type, base_dir,
                               outcome1_df, outcome2_df) {
  
  message("\n===== 开始分析: ", protein_name, " vs ", outcome_type, " =====")
  
  # 创建蛋白专属目录
  protein_dir <- file.path(base_dir, protein_name)
  if (!dir.exists(protein_dir)) {
    dir.create(protein_dir, recursive = TRUE)
    message("创建目录: ", protein_dir)
  }
  
  # 检查输入文件是否存在
  merged_file <- file.path(protein_dir, paste0(protein_name, "_merged.csv"))
  if (!file.exists(merged_file)) {
    message("!! 错误: 输入文件不存在 - ", merged_file)
    return(NULL)
  }
  
  # 读取暴露数据(蛋白数据)
  exposure_df <- read_csv(merged_file, show_col_types = FALSE)
  
  # 整理暴露数据
  exposure_clean <- exposure_df %>%
    rename(
      snp = rsid,
      eaf.exposure = eaf,
      effect_allele.exposure = `1_effect allele`,
      other_allele.exposure = `1_other allele`
    ) %>%
    select(
      snp, beta.exposure = beta, se.exposure = se,
      pval.exposure = pval, eaf.exposure,
      effect_allele.exposure, other_allele.exposure
    )
  
  # 选择对应的结局数据
  outcome_clean <- if (outcome_type == "Outcome1") {
    outcome1_df %>% select(
      snp, beta.outcome, se.outcome, pval.outcome,
      eaf.outcome, effect_allele.outcome, other_allele.outcome
    )
  } else {
    outcome2_df %>% select(
      snp, beta.outcome, se.outcome, pval.outcome,
      eaf.outcome, effect_allele.outcome, other_allele.outcome
    )
  }
  
  # 合并数据并清洗
  shared_snps <- inner_join(exposure_clean, outcome_clean, by = "snp") %>%
    mutate(
      same_allele = effect_allele.exposure == effect_allele.outcome,
      beta.outcome = ifelse(!same_allele, -beta.outcome, beta.outcome),
      eaf.outcome = ifelse(!same_allele, 1 - eaf.outcome, eaf.outcome)
    ) %>%
    filter(
      same_allele,
      !is.na(beta.exposure), !is.na(beta.outcome),
      se.exposure > 0, se.outcome > 0,
      eaf.exposure > 0.01, eaf.exposure < 0.99  # MAF过滤
    ) %>%
    mutate(
      pval.exposure = ifelse(pval.exposure == 0, 1e-300, pval.exposure),
      pval.outcome = ifelse(pval.outcome == 0, 1e-300, pval.outcome)
    )
  
  # 检查SNP数量
  if (nrow(shared_snps) < 10) {
    message("!! 警告: 仅 ", nrow(shared_snps), " 个共享SNP，跳过分析")
    return(NULL)
  }
  
  message("✅ 有效SNP数量: ", nrow(shared_snps))
  
  # 构建coloc数据集
  dataset_exposure <- list(
    pvalues = shared_snps$pval.exposure,
    N = unique(exposure_df$N)[1],
    type = "quant",
    snp = shared_snps$snp,
    MAF = shared_snps$eaf.exposure
  )
  
  dataset_outcome <- list(
    pvalues = shared_snps$pval.outcome,
    N = outcome_N[[outcome_type]],
    type = ifelse(outcome_type == "Outcome1", "quant", "quant"),
    snp = shared_snps$snp,
    MAF = shared_snps$eaf.outcome
  )
  
  # 运行coloc分析
  res <- tryCatch({
    coloc.abf(dataset_exposure, dataset_outcome)
  }, error = function(e) {
    message("!! coloc分析失败: ", e$message)
    return(NULL)
  })
  
  if (is.null(res)) {
    message("!! 分析返回NULL结果")
    return(NULL)
  }
  
  # 打印简要结果
  message("分析结果:")
  print(res$summary)
  
  # 保存结果函数
  save_results <- function(data, suffix) {
    file_name <- file.path(protein_dir, 
                           paste0(protein_name, "_", outcome_type, "_", suffix))
    write_csv(data, file_name)
    message("保存: ", file_name)
  }
  
  # 保存主要结果
  results_summary <- tibble(
    Protein = protein_name,
    Outcome = outcome_type,
    NSnps = nrow(shared_snps),
    PP.H0 = res$summary["PP.H0.abf"],
    PP.H1 = res$summary["PP.H1.abf"],
    PP.H2 = res$summary["PP.H2.abf"],
    PP.H3 = res$summary["PP.H3.abf"],
    PP.H4 = res$summary["PP.H4.abf"],
    Date = Sys.Date()
  )
  
  save_results(results_summary, "coloc_summary.csv")
  save_results(as_tibble(res$posterior, rownames = "Hypothesis"), "posterior.csv")
  
  # 替换原来的绘图代码块为以下增强版本
  if (!is.null(res$posterior_snp)) {
    snp_results <- as_tibble(res$posterior_snp, rownames = "snp")
    
    # 添加调试信息
    message("┌─────────────────────────────────┐")
    message("│       绘图数据诊断信息         │")
    message("├─────────────────────────────────┤")
    message("│ 有效SNP数量: ", nrow(snp_results))
    message("│ PPA.H4范围: ", paste(range(snp_results$PPA.H4), collapse = " - "))
    message("└─────────────────────────────────┘")
    
    # 检查数据有效性
    if (nrow(snp_results) > 0 && any(snp_results$PPA.H4 > 0)) {
      plot_data <- snp_results %>%
        arrange(desc(PPA.H4)) %>%
        mutate(
          snp = factor(snp, levels = snp),
          label_pos = ifelse(PPA.H4 > 0.1, PPA.H4 + 0.05, NA)  # 动态标签位置
        )
      
      # 动态调整图形尺寸
      plot_height <- 6
      plot_width <- max(8, min(15, nrow(plot_data) * 0.3))
      
      p <- ggplot(plot_data, aes(x = reorder(snp, PPA.H4), y = PPA.H4)) +
        geom_col(fill = "#E64B35", width = 0.7, alpha = 0.8) +
        geom_text(aes(label = round(PPA.H4, 3), y = label_pos),
                  size = 3, color = "black", hjust = 0) +
        coord_flip() +  # 横向柱状图更易读
        labs(
          title = paste("共定位分析:", protein_name, "vs", outcome_type),
          subtitle = paste("H4概率 =", round(res$summary["PP.H4.abf"], 3)),
          x = NULL,
          y = "Posterior Probability (PPA.H4)"
        ) +
        theme_minimal() +
        theme(
          axis.text.y = element_text(size = 8),
          plot.title = element_text(face = "bold", hjust = 0.5),
          panel.grid.major.y = element_blank()
        ) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
      
      # 显示预览
      print(p)
      
      # 尝试多种保存方式
      plot_file <- file.path(protein_dir, 
                             paste0(protein_name, "_", outcome_type, "_PPA_H4.png"))
      
      tryCatch({
        ggsave(plot_file, p, width = plot_width, height = plot_height, dpi = 300)
        message("✅ 图片保存成功: ", plot_file)
      }, error = function(e) {
        message("!! ggsave保存失败，尝试使用png设备: ", e$message)
        png(plot_file, width = plot_width*100, height = plot_height*100)
        print(p)
        dev.off()
      })
    } else {
      message("!! 无有效PPA.H4数据，跳过绘图")
      # 保存调试数据
      #write_csv(snp_results, file.path(protein_dir, "DEBUG_snp_data.csv"))
    }
  }
  
  return(results_summary)
}

# 5. 执行分析 ----------------------------------------------------------
# 方法1：使用purrr的安全版本（自动跳过错误）
safe_run <- safely(run_coloc_and_plot)

all_results <- map2(names(protein_list), protein_list,
                    ~safe_run(.x, .y, main_dir, outcome1_dat, outcome2_dat)$result) %>%
  compact() %>%  # 移除NULL结果
  list_rbind()   # 合并所有结果

# 方法2：使用for循环（更易调试）
# all_results <- list()
# for (protein in names(protein_list)) {
#   outcome_type <- protein_list[[protein]]
#   res <- run_coloc_and_plot(protein, outcome_type, main_dir, 
#                            outcome1_dat, outcome2_dat)
#   if (!is.null(res)) all_results[[protein]] <- res
# }
# all_results <- bind_rows(all_results)

# 6. 保存总结果 --------------------------------------------------------
if (nrow(all_results) > 0) {
  write_csv(all_results, file.path(main_dir, "ALL_coloc_results.csv"))
  message("\n🎉 分析完成！结果已保存至: ", main_dir)
} else {
  message("\n⚠️ 未生成有效结果，请检查输入数据！")
}
# 打印最终结果
print(all_results)


#######药靶MR#######
## 加载必要的 R 包
library(data.table)
library(dplyr)
library(ggplot2)
library(MendelianRandomization)
library(ieugwasr)    
library(purrr)       
library(readr)
library(tidyr)
# ① 读取暴露数据（FABP5 的 pQTL）
file_path <- "F:/ubk/ubk1/FABP5/FABP5_merged.csv"
formatted_data <- fread(file_path)

exposure_dat <- as.data.frame(formatted_data) %>%
  rename(
    position = pos,
    other_allele = `1_other allele`,
    effect_allele = `1_effect allele`,
    pval = pval,
    snp = rsid
  ) %>%
  mutate(
    id.exposure = "exposure",
    exposure = "FABP5",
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

# 读取结局数据（芬兰疾病 B）
outcome2_dat <- as.data.frame(data1) %>%
  rename(
    snp = SNP,
    effect_allele.outcome = `1_effectallele`,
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
  format_data(
    type = "outcome",
    snp_col = "snp",
    beta_col = "beta.outcome",
    se_col = "se.outcome",
    effect_allele_col = "effect_allele.outcome",
    other_allele_col = "other_allele.outcome",
    eaf_col = "eaf.outcome",
    pval_col = "pval.outcome"
  )

# 本地 LD 数据进行 clump
library(dplyr)
library(ieugwasr)

plink_path <- "C:/Users/Administrator/Desktop/plink/plink.exe"
bfile_path <- "F:/g1000_eur/g1000_eur"  # 实际路径：F:\g1000_eur\g1000_eur.[bed/bim/fam]


clumped_exposure <- exposure_dat %>%
  rename(rsid = SNP) %>%
  ld_clump(
    dat = .,
    clump_kb = 10000,
    clump_r2 = 0.001,
    clump_p = 5e-8,              
    bfile = "F:/g1000_eur/g1000_eur",
    plink_bin = "C:/Users/Administrator/Desktop/plink/plink.exe"
  ) %>%
  rename(SNP = rsid)

###提取 FABP5 基因区域的 SNP（chr8: 82192771 - 82197010，上下游 100kb）
cis_snps <- clumped_exposure %>%
  mutate(chr = 8) %>%
  filter(
    pos.exposure >= 82192771 - 1e5,   # 上游 100kb
    pos.exposure <= 82197010 + 1e5    # 下游 100kb
  )

# 保存 cis-pQTL
write.csv(cis_snps, "FABP5_cis_pQTL.csv", row.names = FALSE)


library(dplyr)
head(cis_snps$SNP)
head(outcome2_dat$SNP)
# 提取目标 SNP
target_snps <- unique(cis_snps$SNP)
# 从 outcome2_dat 中提取匹配的 SNP（使用 SNP 列）
biof_outcome_data <- outcome2_dat %>%
  dplyr::filter(SNP %in% target_snps)
# harmonise 数据
harmonise_dat <- harmonise_data(
  exposure_dat = cis_snps,
  outcome_dat = biof_outcome_data,
  action = 1
)
write.csv(harmonise_dat, "harmonise_data_FABP5.csv", row.names = FALSE)




library(MendelianRandomization)
library(ggplot2)
library(MRPRESSO)

# 1️⃣ MR 分析（5种方法）
mr_result <- mr(harmonise_dat)
str(mr_result)

library(dplyr)

mr_result <- mr_result %>%
  mutate(
    OR = exp(b),
    OR_lower = exp(b - 1.96 * se),
    OR_upper = exp(b + 1.96 * se),
    # 如果 IVW 方法是抑制剂，取倒数
    OR = ifelse(method == "Inverse variance weighted", 1 / OR, OR),
    OR_lower = ifelse(method == "Inverse variance weighted", 1 / OR_upper, OR_lower),
    OR_upper = ifelse(method == "Inverse variance weighted", 1 / OR_lower, OR_upper)
  )
# 查看结果
print(mr_result)


library(MendelianRandomization)
library(ggplot2)
library(dplyr)
library(readr)
library(fs)  # 用于创建路径

# ① 设置输出路径
output_dir <- "DrugTargetMR_Results"
protein_name <- "FABP5"
result_dir <- file.path(output_dir, protein_name)

# 创建目录（如果不存在）
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

# 保存 MR 汇总结果
write.csv(mr_result, file.path(result_dir, paste0(protein_name, "_MR_summary.csv")), row.names = FALSE)

# ③ 异质性检验
heterogeneity <- mr_heterogeneity(harmonise_dat)
write.csv(heterogeneity, file.path(result_dir, paste0(protein_name, "_MR_heterogeneity.csv")), row.names = FALSE)

# ④ 多效性检验
pleiotropy <- mr_pleiotropy_test(harmonise_dat)
write.csv(pleiotropy, file.path(result_dir, paste0(protein_name, "_MR_pleiotropy.csv")), row.names = FALSE)

# ⑤ 单个 SNP 效应值
res_single <- mr_singlesnp(harmonise_dat)
write.csv(res_single, file.path(result_dir, paste0(protein_name, "_MR_singleSNP.csv")), row.names = FALSE)

# ⑥ 散点图（Scatter plot）→ 保存为 PDF
pdf(file.path(result_dir, paste0(protein_name, "_MR_scatter.pdf")), width = 7, height = 7)
mr_scatter_plot(mr_result, harmonise_dat)
dev.off()

# ⑦ 森林图（Forest plot）
pdf(file.path(result_dir, paste0(protein_name, "_MR_forest.pdf")), width = 7, height = 7)
mr_forest_plot(res_single)
dev.off()

# ⑧ 漏斗图（Funnel plot）
pdf(file.path(result_dir, paste0(protein_name, "_MR_funnel.pdf")), width = 7, height = 7)
mr_funnel_plot(res_single)
dev.off()

# ⑨ 留一法图（Leave-one-out plot）
pdf(file.path(result_dir, paste0(protein_name, "_MR_loo.pdf")), width = 7, height = 7)
mr_leaveoneout_plot(mr_leaveoneout(harmonise_dat))
dev.off()

