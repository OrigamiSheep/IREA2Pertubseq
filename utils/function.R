library(tidyverse)
library(Seurat)

cos.sim <- function(scaled.matrix, input.mat) {
  dot.mat <- t(scaled.matrix) %*% input.mat
  ref.l2 <- apply(scaled.matrix, 2, function(xx) sqrt(sum(xx^2)))
  query.l2 <- apply(input.mat, 2, function(xx) sqrt(sum(xx^2)))
  dot.mat / (matrix(ref.l2, ncol = 1) %*% matrix(query.l2, nrow=1))
}

#' @title Immune Response Enrichment Analysis (IREA)
#' @description
#' Enrich 86 crispr resposes using immune dictionary resource
#' @usage fun(arg1, arg2 = default, ...)
#' @param input.mat matrix, rows are gene names, columns are group ID, values are log2FC
#' @param ref.db rds file of a Seurat object of immune dictionary
#' @param expression.cutoff cut off value for average gene expression level of cells in `ref.db`, default: 0.25
#' @return a list of data.frame, containing `crispr`, `enrichment score`, `p value`.
#' @references https://doi.org/10.1038/s41586-023-06816-9
#' 
IREA <- function(input.mat, ref.db, expression.cutoff=0.25) {
  message(glue::glue("Loading {ref.db} ..."))
  seu <- qs::qread(ref.db)
  crispr <- unique(seu$gene_target)
  crispr <- setdiff(crispr, "Non-Targeting")
  input.mat <- as.matrix(input.mat)
  normalized.matrix <- as.matrix(seu[["RNA"]]@data) # [note] Seurat V5 conflict
  avg.expr <- rowMeans(normalized.matrix)
  genes.use <- names(avg.expr)[avg.expr > expression.cutoff]
  genes.use <- intersect(genes.use, rownames(input.mat))
  input.mat <- input.mat[genes.use, , drop=F]
  normalized.matrix <- normalized.matrix[genes.use, ]
  scaled.matrix <- t(scale(t(normalized.matrix)))
  message("Calculating cosine similarity ...")
  cos.mat <- cos.sim(scaled.matrix, input.mat)
  ## wilcox.test
  message("Calculating p value ...")
  res.list <- pbapply::pblapply(1:ncol(cos.mat), function(ii) {
    pbs.cells <- rownames(subset(seu@meta.data, gene_target == "Non-Targeting"))
    s2 <- cos.mat[pbs.cells, ii]
    res <- lapply(crispr, function(ct) {
      treatment.cells <- rownames(subset(seu@meta.data, gene_target == ct))
      s1 <- cos.mat[treatment.cells, ii]
      
      # 检查数据有效性
      s1_valid <- s1[!is.na(s1)]
      s2_valid <- s2[!is.na(s2)]
      
      es <- mean(s1, na.rm = TRUE) - mean(s2, na.rm = TRUE)
      
      # 检查是否有足够的观测值进行wilcox.test
      if (length(s1_valid) < 1 || length(s2_valid) < 1) {
        p.value <- NA
        warning(paste("Not enough observations for CRISPR:", ct))
      } else if (length(s1_valid) == 1 && length(s2_valid) == 1) {
        # 如果每组只有一个观测值，wilcox.test无法计算，使用t.test或设为NA
        p.value <- NA
        warning(paste("Only one observation per group for CRISPR:", ct))
      } else {
        tryCatch({
          p.value <- wilcox.test(s1_valid, s2_valid)$p.value
        }, error = function(e) {
          warning(paste("Error in wilcox.test for CRISPR:", ct, "-", e$message))
          p.value <- NA
        })
      }
      
      data.frame(
        crispr = ct,
        es = es,
        p.value = p.value
      )
    })
    res <- do.call(rbind, res)
    rownames(res) <- crispr
    res$p.adjust <- p.adjust(res$p.value, method = "fdr")
    res
  })
  names(res.list) <- colnames(cos.mat)
  return(res.list)
}

#' @title Batch Immune Response Enrichment Analysis (Batch IREA)
#' @description
#' Run IREA analysis on multiple reference databases in a directory and combine results
#' @usage IREA_batch(input.mat, ref_dir = "ref/293T/", expression.cutoff = 0.25, pattern = "Gene_.*\\.rds$")
#' @param input.mat matrix, rows are gene names, columns are group ID, values are log2FC
#' @param ref_dir character, directory containing reference database files, default: "ref/293T/"
#' @param expression.cutoff numeric, cut off value for average gene expression level of cells in reference databases, default: 0.25
#' @param pattern character, file pattern to match reference files, default: "Gene_.*\\.rds$"
#' @return a list of data.frame, containing `crispr`, `enrichment score`, `p value` (same format as IREA function)
#' @references https://doi.org/10.1038/s41586-023-06816-9
#' 
IREA_batch <- function(input.mat, ref_dir = "ref/293T/", expression.cutoff = 0.25, pattern = "Gene_.*\\.qs$") {
  
  # 检查输入参数
  if (!dir.exists(ref_dir)) {
    stop(paste("Reference directory does not exist:", ref_dir))
  }
  
  # 获取所有ref文件
  ref_files <- list.files(ref_dir, pattern = pattern, full.names = TRUE)
  
  if (length(ref_files) == 0) {
    stop(paste("No reference files found in", ref_dir, "with pattern", pattern))
  }
  
  message(paste("Found", length(ref_files), "reference files"))
  
  # 初始化合并结果
  combined_results <- list()
  failed_files <- character()
  
  for (i in seq_along(ref_files)) {
    ref_file <- ref_files[i]
    ref_name <- gsub("\\.rds$", "", basename(ref_file))
    
    message(paste("Processing", ref_name, "- file", i, "of", length(ref_files)))
    
    tryCatch({
      # 运行IREA分析
      irea_res <- IREA(input.mat = input.mat, ref.db = ref_file, expression.cutoff = expression.cutoff)
      
      # 合并结果到总结果中
      for (comparison_name in names(irea_res)) {
        if (is.null(combined_results[[comparison_name]])) {
          combined_results[[comparison_name]] <- irea_res[[comparison_name]]
        } else {
          # 合并相同比较的结果
          combined_results[[comparison_name]] <- rbind(combined_results[[comparison_name]], irea_res[[comparison_name]])
        }
      }
      
      # 清理内存
      gc()
      
    }, error = function(e) {
      warning(paste("Error processing", ref_name, ":", e$message))
      failed_files <- c(failed_files, ref_name)
    })
  }
  
  if (length(failed_files) > 0) {
    message(paste("Failed to process", length(failed_files), "files:", paste(failed_files, collapse = ", ")))
  }
  
  if (length(combined_results) == 0) {
    stop("No files were successfully processed")
  }
  
  message(paste("Successfully processed", length(ref_files) - length(failed_files), "files"))
  message(paste("Found", length(combined_results), "comparisons"))
  
  return(combined_results)
}


IREA.plot <- function(irea.res.df, n_top = 10) {
  # 筛选显著且富集分数为正的数据，并排序
  plot_df <- irea.res.df %>% 
    dplyr::filter(p.value < 0.05 & es > 0) %>% 
    arrange(desc(es)) %>%
    head(n_top) %>%
    mutate(crispr = gsub("\\_", " ", crispr))
  
  # 如果没有符合条件的数据，给出警告
  if (nrow(plot_df) == 0) {
    warning("No significant enrichment found (p < 0.05 and es > 0)")
    return(NULL)
  }
  
  # 创建基础柱状图
  p <- ggplot(plot_df) + 
    geom_col(
      aes(
        x = reorder(stringr::str_wrap(crispr, 5), es),
        y = es,
        fill = es
      ),
      position = "dodge2",
      show.legend = TRUE,
      alpha = .9
    )
  
  # 转换为极坐标
  p <- p + coord_polar()
  
  # 添加详细设置
  p <- p + 
    geom_hline(
      aes(yintercept = y), 
      data.frame(y = max(plot_df$es) * 0.5),
      color = "lightgrey"
    ) +
    geom_segment(
      aes(
        x = reorder(stringr::str_wrap(crispr, 5), es),
        y = 0,
        xend = reorder(stringr::str_wrap(crispr, 5), es),
        yend = max(es) * 0.8
      ),
      linetype = "dashed",
      color = "gray12"
    ) +
    scale_y_continuous(
      limits = c(0, max(plot_df$es) * 1.2),
      expand = c(0, 0)
    ) + 
    scale_fill_gradientn(
      "Enrichment Score",
      colours = c("#6C5B7B", "#C06C84", "#F67280", "#F8B195")
    ) +
    guides(
      fill = guide_colorbar(
        barwidth = 20, 
        barheight = .5, 
        title.position = "top", 
        title.hjust = .5
      )
    ) + 
    theme_minimal() +
    theme(
      axis.title = element_blank(),
      axis.ticks = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x = element_text(color = "gray12", size = 12),
      legend.position = "bottom"
    )
  
  return(p)
}


#' @title Single Cell Pathway Analysis (SCPA) with Auto File Matching
#' @description
#' 使用SCPA方法分析单细胞数据中的通路富集，根据基因首字母自动匹配对应的数据库文件
#' @usage SCPA_analysis(ref_dir, gene, hallmark_path = NULL, hallmark_rds = NULL, cores = 10, parallel = FALSE, file_pattern = "Gene_{letter}.qs")
#' @param ref_dir character, 包含参考数据库文件的目录路径，如"ref/293T/"
#' @param gene character vector, 目标基因名称，可以是单个基因或多个基因的向量
#' @param hallmark_path character, GMT格式的通路文件路径（可选）
#' @param hallmark_rds character, RDS格式的通路文件路径（可选）
#' @param cores numeric, 并行计算使用的核心数，默认为10
#' @param parallel logical, SCPA内部是否使用并行计算，默认为FALSE
#' @param file_pattern character, 文件名模式，{letter}会被替换为首字母，默认为"Gene_{letter}.qs"
#' @return list, 以基因名为键的SCPA分析结果列表
#' @examples
#' # 分析多个基因，自动匹配对应的数据库文件
#' result <- SCPA_analysis(
#'   ref_dir = "ref/293T/",
#'   gene = c("TP53", "MYC", "EGFR", "BRAF", "KRAS"),
#'   hallmark_rds = "resource/hsa_kegg.RDS"
#' )
#' # 返回结构：
#' # result$TP53  # TP53基因的分析结果
#' # result$MYC   # MYC基因的分析结果
#' # result$EGFR  # EGFR基因的分析结果
#' 
SCPA_analysis <- function(ref_dir, gene, hallmark_path = NULL, hallmark_rds = NULL, cores = 10, parallel = FALSE, file_pattern = "Gene_{letter}.qs") {
  
  # 检查必需的包
  required_packages <- c("SCPA", "tidyverse", "Seurat", "pbapply", "qs")
  missing_packages <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]
  if (length(missing_packages) > 0) {
    stop(paste("缺少必需的包:", paste(missing_packages, collapse = ", ")))
  }
  
  # 加载必需的包
  library(SCPA)
  library(tidyverse)
  library(Seurat)
  
  # 检查目录是否存在
  if (!dir.exists(ref_dir)) {
    stop(paste("参考目录不存在:", ref_dir))
  }
  
  # 检查通路数据
  if (is.null(hallmark_path) && is.null(hallmark_rds)) {
    stop("必须提供hallmark_path或hallmark_rds中的至少一个参数")
  }
  
  if (length(gene) == 0) {
    stop("基因参数不能为空")
  }
  
  # 读取通路数据
  message("正在加载通路数据...")
  if (!is.null(hallmark_rds)) {
    message(paste("从RDS文件加载通路:", hallmark_rds))
    if (!file.exists(hallmark_rds)) {
      stop(paste("RDS通路文件不存在:", hallmark_rds))
    }
    hallmarks <- readRDS(hallmark_rds)
  } else {
    message(paste("从GMT文件加载通路:", hallmark_path))
    if (!file.exists(hallmark_path)) {
      stop(paste("GMT通路文件不存在:", hallmark_path))
    }
    hallmarks <- clusterProfiler::read.gmt(hallmark_path)
  }
  
  # 格式化通路数据
  colnames(hallmarks) <- c("gs_name", "gene_symbol")
  hallmarks <- hallmarks %>% format_pathways()
  
  # 按基因首字母分组
  gene_first_letters <- toupper(substr(gene, 1, 1))
  gene_groups <- split(gene, gene_first_letters)
  
  message(paste("输入基因:", paste(gene, collapse = ", ")))
  message(paste("按首字母分组为:", length(gene_groups), "组"))
  for (letter in names(gene_groups)) {
    message(paste("  ", letter, "组:", paste(gene_groups[[letter]], collapse = ", ")))
  }
  
  # 检查对应的数据库文件是否存在
  available_files <- character()
  missing_files <- character()
  
  for (letter in names(gene_groups)) {
    # 构建文件名
    filename <- gsub("\\{letter\\}", letter, file_pattern)
    filepath <- file.path(ref_dir, filename)
    
    if (file.exists(filepath)) {
      available_files <- c(available_files, letter)
      message(paste("找到文件:", filename))
    } else {
      missing_files <- c(missing_files, letter)
      warning(paste("未找到文件:", filename))
    }
  }
  
  if (length(missing_files) > 0) {
    warning(paste("以下首字母组缺少对应的数据库文件:", paste(missing_files, collapse = ", ")))
    # 过滤掉缺少文件的基因组
    gene_groups <- gene_groups[available_files]
  }
  
  if (length(gene_groups) == 0) {
    stop("没有找到任何对应的数据库文件")
  }
  
  # 初始化合并结果列表
  de.pathways <- list()
  
  # 对每个首字母组进行SCPA分析
  for (letter in names(gene_groups)) {
    message(paste("\n开始分析", letter, "组基因..."))
    
    # 构建文件路径
    filename <- gsub("\\{letter\\}", letter, file_pattern)
    filepath <- file.path(ref_dir, filename)
    
    # 获取该组的基因
    genes_in_group <- gene_groups[[letter]]
    
    tryCatch({
      # 加载Seurat对象
      message(paste("正在加载数据库:", filename))
      seu <- qs::qread(filepath)
      Idents(seu) <- "gene_target"
      
      # 检查基因是否存在于数据中
      available_targets <- unique(seu$gene_target)
      missing_genes <- setdiff(genes_in_group, available_targets)
      if (length(missing_genes) > 0) {
        warning(paste("以下基因在", filename, "中不存在:", paste(missing_genes, collapse = ", ")))
        genes_in_group <- intersect(genes_in_group, available_targets)
        if (length(genes_in_group) == 0) {
          warning(paste("跳过", letter, "组：没有可用的目标基因"))
          next
        }
      }
      
      # 检查是否存在Non-Targeting对照组
      if (!"Non-Targeting" %in% available_targets) {
        warning(paste("数据库", filename, "中缺少'Non-Targeting'对照组，跳过此组"))
        next
      }
      
      message(paste("分析基因:", paste(genes_in_group, collapse = ", ")))
      
      # 运行SCPA分析
      group_results <- pbapply::pblapply(genes_in_group, function(ct) {
        message(paste("  正在分析基因:", ct))
        
        ident.1 <- ct
        ident.2 <- "Non-Targeting"
        
        # 提取表达矩阵
        mat.1 <- seurat_extract(seu, meta1 = "gene_target", value_meta1 = ident.1)
        mat.2 <- seurat_extract(seu, meta1 = "gene_target", value_meta1 = ident.2)
        
        # 运行SCPA比较
        scpa_out <- compare_pathways(samples = list(mat.1, mat.2), pathways = hallmarks, parallel = parallel)
        scpa_out$group <- ct
        
        return(scpa_out)
      }, cl = cores)
      
      names(group_results) <- genes_in_group
      
      # 将该组结果合并到总结果中
      de.pathways <- c(de.pathways, group_results)
      
      message(paste("完成", letter, "组分析，包含", length(genes_in_group), "个基因"))
      
    }, error = function(e) {
      warning(paste("分析", letter, "组时出错:", e$message))
    })
  }
  
  if (length(de.pathways) == 0) {
    stop("没有成功完成任何分析")
  }
  
  message(paste("\n所有分析完成! 成功分析了", length(de.pathways), "个基因"))
  message("分析的基因:", paste(names(de.pathways), collapse = ", "))
  
  return(de.pathways)
}

 
SCPA_list_to_df <- function(de.pathways) {
  
  # 检查输入参数
  if (!is.list(de.pathways)) {
    stop("输入必须是列表格式")
  }
  
  if (length(de.pathways) == 0) {
    stop("输入列表为空")
  }
  
  # 检查列表是否有名称
  if (is.null(names(de.pathways))) {
    warning("输入列表没有名称，将使用默认名称")
    names(de.pathways) <- paste0("Gene_", seq_along(de.pathways))
  }
  
  message("正在将SCPA结果列表转换为data.frame...")
  
  # 合并所有结果为data.frame
  de.pathways.df <- do.call(rbind, de.pathways)
  
  # 清理通路名称
  if ("Pathway" %in% colnames(de.pathways.df)) {
    de.pathways.df$Pathway <- sub("HALLMARK_", "", de.pathways.df$Pathway)
    de.pathways.df$Pathway <- stringr::str_to_title(stringr::str_to_lower(de.pathways.df$Pathway))
  }
  
  # 添加激活/抑制标签
  if ("FC" %in% colnames(de.pathways.df)) {
    de.pathways.df$sign <- ifelse(de.pathways.df$FC > 0, "Activated", "Repressed")
  }
  
  # 如果没有group列，从行名中提取基因信息
  if (!"group" %in% colnames(de.pathways.df)) {
    row_names <- rownames(de.pathways.df)
    if (!is.null(row_names)) {
      # 提取基因名称（假设行名格式为 "GeneName.RowNumber"）
      gene_names <- gsub("\\.[0-9]+$", "", row_names)
      de.pathways.df$group <- gene_names
    }
  }
  
  # 重置行名
  rownames(de.pathways.df) <- NULL
  
  message(paste("转换完成! 共", nrow(de.pathways.df), "行数据"))
  message(paste("包含", length(unique(de.pathways.df$group)), "个基因的分析结果"))
  if ("Pathway" %in% colnames(de.pathways.df)) {
    message(paste("涉及", length(unique(de.pathways.df$Pathway)), "个通路"))
  }
  
  return(de.pathways.df)
}

#' @title Visualize SCPA Results
#' @description
#' 可视化SCPA分析结果，生成热图样式的点图，展示不同基因在各通路中的富集情况
#' @usage SCPA_plot(de.pathways.df, pval_cutoff = 0.01, fc_cutoff = NULL, top_pathways = NULL, pathway_order = "avgFC")
#' @param de.pathways.df data.frame, SCPA_list_to_df函数返回的data.frame结果
#' @param pval_cutoff numeric, 显著性p值截断值，默认为0.01
#' @param fc_cutoff numeric, 折叠变化绝对值截断值，可选
#' @param top_pathways numeric, 显示前N个通路，可选
#' @param pathway_order character, 通路排序方式："avgFC"(平均折叠变化)或"alphabetical"(字母顺序)
#' @return ggplot object, 可视化图形对象
#' @examples
#' # 基本用法
#' p1 <- SCPA_plot(de.pathways.df)
#' 
#' # 自定义参数
#' p2 <- SCPA_plot(de.pathways.df, pval_cutoff = 0.05, top_pathways = 20)
#' 
SCPA_plot <- function(de.pathways.df, pval_cutoff = 0.01, fc_cutoff = NULL, top_pathways = NULL, pathway_order = "avgFC") {
  
  # 检查必要的包
  required_packages <- c("ggplot2", "dplyr")
  missing_packages <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]
  if (length(missing_packages) > 0) {
    stop(paste("缺少必需的包:", paste(missing_packages, collapse = ", ")))
  }
  
  library(ggplot2)
  library(dplyr)
  
  # 检查必要的列
  required_cols <- c("Pathway", "FC", "group", "sign")
  missing_cols <- setdiff(required_cols, colnames(de.pathways.df))
  if (length(missing_cols) > 0) {
    stop(paste("缺少必要的列:", paste(missing_cols, collapse = ", ")))
  }
  
  # 检查p值列（可能是adjPval或p.adjust或pval等）
  pval_col <- NULL
  possible_pval_cols <- c("adjPval", "p.adjust", "pval", "p.value", "padj")
  for (col in possible_pval_cols) {
    if (col %in% colnames(de.pathways.df)) {
      pval_col <- col
      break
    }
  }
  
  if (is.null(pval_col)) {
    warning("未找到p值列，将显示所有数据点")
    # 创建一个虚拟的p值列
    de.pathways.df$adjPval <- 0
    pval_col <- "adjPval"
  }
  
  message(paste("使用p值列:", pval_col))
  
  # 计算通路统计信息用于排序
  data.stat <- de.pathways.df %>% 
    group_by(Pathway) %>% 
    summarise(avgFC = mean(FC, na.rm = TRUE), .groups = 'drop') %>% 
    arrange(avgFC)
  
  # 筛选数据
  data.plot <- de.pathways.df
  
  # 应用p值截断
  if (!is.null(pval_cutoff)) {
    data.plot <- data.plot %>% filter(.data[[pval_col]] < pval_cutoff)
    message(paste("应用p值截断 <", pval_cutoff, "，剩余", nrow(data.plot), "个数据点"))
  }
  
  # 应用FC截断
  if (!is.null(fc_cutoff)) {
    data.plot <- data.plot %>% filter(abs(FC) > fc_cutoff)
    message(paste("应用FC截断 > |", fc_cutoff, "|，剩余", nrow(data.plot), "个数据点"))
  }
  
  # 选择top通路
  if (!is.null(top_pathways)) {
    if (pathway_order == "avgFC") {
      selected_pathways <- data.stat$Pathway[1:min(top_pathways, nrow(data.stat))]
    } else {
      selected_pathways <- sort(unique(data.plot$Pathway))[1:min(top_pathways, length(unique(data.plot$Pathway)))]
    }
    data.plot <- data.plot %>% filter(Pathway %in% selected_pathways)
    # 更新data.stat
    data.stat <- data.stat %>% filter(Pathway %in% selected_pathways)
    message(paste("选择前", length(selected_pathways), "个通路"))
  }
  
  # 检查是否有数据可绘制
  if (nrow(data.plot) == 0) {
    stop("筛选后没有数据可绘制，请调整筛选条件")
  }
  
  # 设置通路因子水平
  if (pathway_order == "avgFC") {
    data.plot <- data.plot %>% 
      mutate(Pathway = factor(Pathway, levels = data.stat$Pathway))
  } else {
    data.plot <- data.plot %>% 
      mutate(Pathway = factor(Pathway, levels = sort(unique(Pathway))))
  }
  
  # 创建基础图形
  p <- ggplot(data.plot, aes(x = group, y = Pathway, fill = sign, size = abs(FC))) + 
    geom_point(shape = 22, color = "black", stroke = 1) + 
    guides(
      size = guide_legend(title = "|FC|"), 
      fill = guide_legend(title = "", override.aes = list(size = 5))
    ) + 
    xlab(NULL) + 
    ylab(NULL) + 
    scale_fill_manual(values = c("Activated" = "red", "Repressed" = "blue")) + 
    theme_bw(base_size = 15) + 
    theme(
      strip.text = element_text(size = 15, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  message(paste("绘制完成! 包含", length(unique(data.plot$group)), "个基因，", 
                length(unique(data.plot$Pathway)), "个通路"))
  
  return(p)
}

