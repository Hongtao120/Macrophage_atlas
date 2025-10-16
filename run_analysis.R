# ====================================================================
# 使用 SeuratPipeline.R 分析 Macrophage Atlas 数据
# ====================================================================

# 加载函数库
source("SeuratPipeline.R")

# ====================================================================
# 配置数据集路径
# ====================================================================

base_dir <- "/storage2/huxiaoyuLab/linhongtao/Mac_atlas"

# 定义所有数据集
# 每个数据集可以指定:
#   - dir: 数据目录路径
#   - name: 数据集名称
#   - format: (可选) 数据格式 "auto"(默认), "h5", "10x", "v4_export"
config <- list(
    list(
        dir = file.path(base_dir, "GSE166949"),
        name = "GSE166949"
        # format = "h5"  # 可选：强制使用 H5 格式
    ),
    list(
        dir = file.path(base_dir, "GSE176171"),
        name = "GSE176171"
        # format = "10x"  # 可选：强制使用 10X 格式
    ),
    list(
        dir = file.path(base_dir, "GSE228018_LD"),
        name = "GSE228018_LD"
    ),
    list(
        dir = file.path(base_dir, "GSE228018_LH"),
        name = "GSE228018_LH"
    )
    # 如果有 V4 导出的数据，可以这样添加:
    # list(
    #     dir = file.path(base_dir, "GSE123456_V4Export"),
    #     name = "GSE123456",
    #     format = "v4_export"  # 必须指定为 v4_export
    # )
)

# ====================================================================
# 运行批量分析
# ====================================================================

results <- batch_analysis(
    config = config,
    output_dir = file.path(base_dir, "output"),
    merge_samples = TRUE,        # 如果一个数据集有多个样本，是否合并
    dims = 30,                    # PCA 维度数
    resolution = 0.5,             # 聚类分辨率
    save_checkpoints = TRUE       # 是否保存检查点
)

cat("\n🎉 分析完成！\n")
cat("结果保存在:", file.path(base_dir, "output"), "\n")

# ====================================================================
# 可选：单独处理特定数据集
# ====================================================================

# # 只加载 GSE176171
# gse176171 <- load_dataset(
#     dataset_dir = file.path(base_dir, "GSE176171"),
#     dataset_name = "GSE176171",
#     merge_samples = FALSE
# )
# 
# # 处理
# gse176171_processed <- run_seurat_pipeline(
#     seurat_obj = gse176171$GSE176171,
#     obj_name = "GSE176171",
#     dims = 30,
#     resolution = 0.5
# )
# 
# # 保存
# saveRDS(gse176171_processed, 
#         file = file.path(base_dir, "output", "GSE176171_custom.rds"))
