# 测试和验证指南

## 测试当前目录结构兼容性

### 1. 测试现有数据集（自动检测）

```r
# 加载函数库
source("SeuratPipeline.R")

base_dir <- "/storage2/huxiaoyuLab/linhongtao/Mac_atlas"

# 测试单个数据集
test_gse166949 <- load_dataset(
    dataset_dir = file.path(base_dir, "GSE166949"),
    dataset_name = "GSE166949_test",
    merge_samples = TRUE,
    data_format = "auto"  # 自动检测
)

# 查看结果
print(names(test_gse166949))
print(test_gse166949$merged)
```

### 2. 测试 V4 导出格式

```r
# 首先导出一个测试数据集
source("export_v4_data.R")

# 假设您有一个 Seurat V4 对象
seurat_v4 <- readRDS("path/to/v4_object.rds")

# 导出
export_seurat_v4(
    seurat_obj = seurat_v4,
    output_dir = file.path(base_dir, "TEST_V4Export"),
    export_reductions = c("pca", "umap"),
    slot = "counts"
)

# 测试加载 V4 导出的数据
test_v4 <- load_dataset(
    dataset_dir = file.path(base_dir, "TEST_V4Export"),
    dataset_name = "TEST_V4",
    merge_samples = FALSE,
    data_format = "v4_export"  # 明确指定格式
)

# 查看结果
print(test_v4$TEST_V4)
print(test_v4$TEST_V4@meta.data)
print(names(test_v4$TEST_V4@reductions))
```

### 3. 测试批量处理

```r
# 测试配置（包含不同格式）
test_config <- list(
    list(
        dir = file.path(base_dir, "GSE166949"),
        name = "GSE166949"
        # 自动检测为 H5 格式
    ),
    list(
        dir = file.path(base_dir, "GSE176171"),
        name = "GSE176171"
        # 自动检测为 10X 格式
    ),
    list(
        dir = file.path(base_dir, "TEST_V4Export"),
        name = "TEST_V4",
        format = "v4_export"  # 明确指定
    )
)

# 运行批量分析
test_results <- batch_analysis(
    config = test_config,
    output_dir = file.path(base_dir, "test_output"),
    merge_samples = TRUE,
    dims = 30,
    resolution = 0.5,
    save_checkpoints = FALSE  # 测试时可以关闭
)

# 查看结果
for (name in names(test_results)) {
    cat("\n========================================\n")
    cat("Dataset:", name, "\n")
    cat("Cells:", ncol(test_results[[name]]), "\n")
    cat("Features:", nrow(test_results[[name]]), "\n")
    cat("Clusters:", length(unique(test_results[[name]]$seurat_clusters)), "\n")
    cat("Reductions:", paste(names(test_results[[name]]@reductions), collapse = ", "), "\n")
    cat("========================================\n")
}
```

## 验证目录结构支持

### 支持的目录结构示例

#### 结构 A: 单层 H5
```
GSE166949/
├── RUN_1/
│   └── sample.h5
└── RUN_2/
    └── sample.h5
```
✅ 自动检测为 H5，合并两个样本

#### 结构 B: 单层 10X
```
GSE176171/
├── barcodes.tsv.gz
├── features.tsv.gz
└── matrix.mtx.gz
```
✅ 自动检测为 10X，单个样本

#### 结构 C: 多样本 10X
```
GSE228018_LD/
├── LD1/
│   ├── barcodes.tsv.gz
│   ├── features.tsv.gz
│   └── matrix.mtx.gz
└── LD2/
    ├── barcodes.tsv.gz
    ├── features.tsv.gz
    └── matrix.mtx.gz
```
✅ 自动检测为 10X，合并两个样本

#### 结构 D: V4 导出（新支持）
```
GSE123456_V4Export/
├── expression_matrix.txt.gz
├── metadata.txt.gz
├── pca.txt.gz
└── umap.txt.gz
```
✅ 需指定 `format = "v4_export"`

#### 结构 E: 多样本 V4 导出（新支持）
```
GSE123456_V4Export/
├── Sample1/
│   ├── expression_matrix.txt.gz
│   ├── metadata.txt.gz
│   └── pca.txt.gz
└── Sample2/
    ├── expression_matrix.txt.gz
    ├── metadata.txt.gz
    └── umap.txt.gz
```
✅ 需指定 `format = "v4_export"`，可合并样本

## 常见问题排查

### 问题 1: V4 导出数据读取失败

**症状**：
```
Error reading V4 exported data: No expression matrix file found
```

**解决方案**：
1. 检查文件命名：必须包含 "expression" 或 "matrix" 关键词
2. 检查文件扩展名：必须是 `.txt.gz`
3. 推荐命名：
   - `expression_matrix.txt.gz` ✓
   - `matrix.txt.gz` ✓
   - `data.txt.gz` ✗ (不会被识别)

### 问题 2: 自动检测识别错误

**症状**：
V4 导出的数据被识别为其他格式

**解决方案**：
明确指定格式：
```r
list(
    dir = "path/to/data",
    name = "Dataset",
    format = "v4_export"  # 强制使用 V4 导出格式
)
```

### 问题 3: 降维数据未加载

**症状**：
```
names(seurat_obj@reductions)
# character(0)
```

**解决方案**：
1. 检查降维文件是否存在（pca.txt.gz, umap.txt.gz 等）
2. 确认文件命名正确
3. 查看日志输出确认是否有错误信息

### 问题 4: metadata 列冲突

**症状**：
```
Warning: Adding metadata columns that already exist
```

**解决方案**：
这是正常的，新数据会覆盖同名列。V4 导出的 metadata 会保留，但会添加新的 QC 指标。

## 性能对比

### 不同格式的读取速度

| 格式 | 读取速度 | 内存占用 | 推荐场景 |
|------|---------|---------|---------|
| H5 | ⭐⭐⭐⭐⭐ | 低 | 大规模数据 |
| 10X | ⭐⭐⭐⭐ | 低 | 标准流程 |
| V4 Export | ⭐⭐⭐ | 高 | 已有 V4 对象 |

### V4 导出格式注意事项

- ✅ 优点：
  - 保留所有 metadata
  - 可以包含降维结果
  - 便于数据共享
  
- ⚠️ 缺点：
  - 读取速度较慢（需要解析文本文件）
  - 内存占用较大（需要完整加载矩阵）
  - 文件体积较大

- 💡 建议：
  - 如果数据 >100k 细胞，优先使用 H5 格式
  - 如果需要保留完整 metadata，使用 V4 导出格式
  - 如果是新数据，直接使用 10X 或 H5 格式

## 完整测试脚本

```r
# ====================================================================
# 完整测试流程
# ====================================================================

source("SeuratPipeline.R")
source("export_v4_data.R")

base_dir <- "/storage2/huxiaoyuLab/linhongtao/Mac_atlas"

# 1. 测试所有现有数据集
cat("Testing existing datasets...\n")
existing_config <- list(
    list(dir = file.path(base_dir, "GSE166949"), name = "GSE166949"),
    list(dir = file.path(base_dir, "GSE176171"), name = "GSE176171"),
    list(dir = file.path(base_dir, "GSE228018_LD"), name = "GSE228018_LD"),
    list(dir = file.path(base_dir, "GSE228018_LH"), name = "GSE228018_LH")
)

# 加载测试（不运行完整分析）
for (cfg in existing_config) {
    cat("\nTesting:", cfg$name, "\n")
    result <- load_dataset(
        dataset_dir = cfg$dir,
        dataset_name = cfg$name,
        merge_samples = TRUE
    )
    if (!is.null(result)) {
        cat("✓ Success!\n")
    } else {
        cat("✗ Failed!\n")
    }
}

# 2. 如果有 V4 对象，测试导出和重新加载
# v4_obj <- readRDS("path/to/v4_object.rds")
# test_v4_dir <- file.path(base_dir, "TEST_V4Export")
# export_seurat_v4(v4_obj, test_v4_dir)
# v4_reload <- load_dataset(test_v4_dir, "TEST_V4", data_format = "v4_export")

cat("\n✓ All tests completed!\n")
```

## 提交到 SLURM

测试通过后，使用正式脚本提交任务：

```bash
cd /storage2/huxiaoyuLab/linhongtao/Mac_atlas
sbatch submit_pipeline.sh
```
