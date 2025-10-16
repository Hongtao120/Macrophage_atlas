# ====================================================================
# 从 Seurat V4 对象导出数据用于 V5 流程
# ====================================================================

library(Seurat)

#' 导出 Seurat V4 对象为 txt.gz 文件
#' @param seurat_obj Seurat V4 对象
#' @param output_dir 输出目录
#' @param export_reductions 要导出的降维数据名称向量（如 c("pca", "umap", "tsne")）
#' @param assay 要导出的 assay 名称（默认使用 DefaultAssay）
#' @param slot 要导出的数据槽（默认 "counts"）
export_seurat_v4 <- function(seurat_obj, 
                             output_dir, 
                             export_reductions = c("pca", "umap", "tsne"),
                             assay = NULL,
                             slot = "counts") {
    
    # 创建输出目录
    if (!dir.exists(output_dir)) {
        dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    }
    
    cat("========================================\n")
    cat("Exporting Seurat V4 object\n")
    cat("========================================\n")
    cat("Output directory:", output_dir, "\n")
    cat("Cells:", ncol(seurat_obj), "\n")
    cat("Features:", nrow(seurat_obj), "\n")
    cat("========================================\n\n")
    
    # 确定使用哪个 assay
    if (is.null(assay)) {
        assay <- DefaultAssay(seurat_obj)
    }
    
    cat("[1/4] Exporting expression matrix...\n")
    # 导出表达矩阵
    tryCatch({
        expr_matrix <- GetAssayData(seurat_obj, assay = assay, slot = slot)
        expr_file <- file.path(output_dir, "expression_matrix.txt.gz")
        
        cat("  Writing to:", expr_file, "\n")
        write.table(as.matrix(expr_matrix), 
                   gzfile(expr_file),
                   sep = "\t", 
                   quote = FALSE, 
                   col.names = NA)
        cat("  ✓ Expression matrix exported\n")
        cat("    - Genes:", nrow(expr_matrix), "\n")
        cat("    - Cells:", ncol(expr_matrix), "\n\n")
    }, error = function(e) {
        cat("  ✗ Error exporting expression matrix:", e$message, "\n\n")
    })
    
    cat("[2/4] Exporting metadata...\n")
    # 导出 metadata
    tryCatch({
        metadata <- seurat_obj@meta.data
        meta_file <- file.path(output_dir, "metadata.txt.gz")
        
        cat("  Writing to:", meta_file, "\n")
        write.table(metadata,
                   gzfile(meta_file),
                   sep = "\t", 
                   quote = FALSE, 
                   col.names = NA)
        cat("  ✓ Metadata exported\n")
        cat("    - Columns:", ncol(metadata), "\n")
        cat("    - Rows:", nrow(metadata), "\n\n")
    }, error = function(e) {
        cat("  ✗ Error exporting metadata:", e$message, "\n\n")
    })
    
    cat("[3/4] Checking available reductions...\n")
    available_reductions <- names(seurat_obj@reductions)
    cat("  Available:", paste(available_reductions, collapse = ", "), "\n")
    cat("  Requested:", paste(export_reductions, collapse = ", "), "\n\n")
    
    cat("[4/4] Exporting reduction data...\n")
    # 导出降维数据
    for (reduction_name in export_reductions) {
        if (reduction_name %in% available_reductions) {
            tryCatch({
                reduction_data <- Embeddings(seurat_obj, reduction = reduction_name)
                reduction_file <- file.path(output_dir, 
                                           paste0(reduction_name, ".txt.gz"))
                
                cat("  Exporting", toupper(reduction_name), "...\n")
                write.table(reduction_data,
                           gzfile(reduction_file),
                           sep = "\t", 
                           quote = FALSE, 
                           col.names = NA)
                cat("    ✓ Saved to:", reduction_file, "\n")
                cat("      - Dimensions:", ncol(reduction_data), "\n")
                cat("      - Cells:", nrow(reduction_data), "\n")
            }, error = function(e) {
                cat("    ✗ Error exporting", reduction_name, ":", e$message, "\n")
            })
        } else {
            cat("  ⊘ Skipping", reduction_name, "(not available)\n")
        }
    }
    
    cat("\n========================================\n")
    cat("✓ Export completed!\n")
    cat("========================================\n")
    cat("Output directory:", output_dir, "\n")
    cat("Files created:\n")
    files <- list.files(output_dir, pattern = "\\.txt\\.gz$")
    for (f in files) {
        file_path <- file.path(output_dir, f)
        file_size <- file.info(file_path)$size / 1024^2  # MB
        cat(sprintf("  - %s (%.2f MB)\n", f, file_size))
    }
    cat("========================================\n\n")
    
    invisible(output_dir)
}

# ====================================================================
# 使用示例
# ====================================================================

# # 假设您已经加载了 Seurat V4 对象
# seurat_obj <- readRDS("path/to/your_v4_object.rds")
# 
# # 导出数据
# export_seurat_v4(
#     seurat_obj = seurat_obj,
#     output_dir = "/storage2/huxiaoyuLab/linhongtao/Mac_atlas/GSE123456_V4Export",
#     export_reductions = c("pca", "umap", "tsne"),
#     assay = "RNA",  # 或者 NULL 使用默认 assay
#     slot = "counts"  # 或者 "data" 用于归一化后的数据
# )
# 
# # 然后在 run_analysis.R 中添加配置：
# # config <- list(
# #     ...,
# #     list(
# #         dir = file.path(base_dir, "GSE123456_V4Export"),
# #         name = "GSE123456",
# #         format = "v4_export"
# #     )
# # )

cat("\n✓ export_v4_data.R loaded successfully!\n")
cat("Available function:\n")
cat("  - export_seurat_v4(): Export Seurat V4 object to txt.gz files\n\n")
