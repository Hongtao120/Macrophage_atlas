# 通用单细胞数据分析流程

## 📁 文件说明

### 核心文件
- **`SeuratPipeline.R`**: 通用函数库，包含所有核心功能
  - 支持 H5、10X、V4 导出三种格式
  - 自动检测数据格式
  - 智能样本合并
- **`run_analysis.R`**: 主分析脚本，配置数据集路径并运行分析
- **`submit_pipeline.sh`**: SLURM 提交脚本
- **`export_v4_data.R`**: Seurat V4 对象导出工具
  - 将 V4 对象导出为 txt.gz 格式
  - 包含表达矩阵、metadata、降维数据
- **`README_Pipeline.md`**: 本文档，完整使用说明
- **`TESTING.md`**: 测试和验证指南

### 旧文件（可选保留）
- `DataProcess.R`: 旧版本分析脚本
- `DataProcess_fixed.R`: 修复版本
- `Processing.sh`: 旧版 SLURM 脚本

## 🚀 快速开始

### 1. 在服务器上运行

```bash
# 进入工作目录
cd /storage2/huxiaoyuLab/linhongtao/Mac_atlas

# 提交任务到 SLURM
sbatch submit_pipeline.sh

# 查看任务状态
squeue -u $USER

# 查看日志
tail -f slurm_logs/*.out
```

### 2. 交互式运行（测试用）

```bash
# 启动 R
module load R/4.5.1
R

# 在 R 中运行
source("run_analysis.R")
```

## 📊 功能特性

### 1. 自动检测数据格式
- ✅ **H5 格式**: 自动读取 `.h5` 文件
- ✅ **10X 格式**: 自动读取 `barcodes.tsv`, `features.tsv`, `matrix.mtx`
- ✅ **V4 导出格式**: 支持从 Seurat V4 导出的 `txt.gz` 文件（表达矩阵、metadata、降维数据）
- ✅ **压缩文件**: 支持 `.gz` 压缩文件
- ✅ **多模态数据**: 自动提取 Gene Expression 数据

### 2. 智能样本合并
- 如果数据集目录下有 **≥2 个样本**，自动合并
- 可通过 `merge_samples = FALSE` 禁用合并
- 自动添加 `cell.ids` 区分不同样本

### 3. 标准 Seurat 流程
1. Join Layers (Seurat V5)
2. Normalization
3. Variable Feature Selection
4. Scaling
5. PCA
6. Clustering
7. UMAP

### 4. 质控指标
- 自动计算线粒体基因比例 (`percent.mt`)
- 添加数据来源标签 (`dataset`, `sample`, `data_type`)

### 5. 检查点机制
- 每个步骤自动保存检查点
- 便于中断后恢复
- 可选启用/禁用

## 🔧 自定义配置

### 修改数据集

编辑 `run_analysis.R`:

```r
config <- list(
    # H5 或 10X 格式（自动检测）
    list(
        dir = "/path/to/your/dataset1",
        name = "Dataset1"
    ),
    # 强制使用特定格式
    list(
        dir = "/path/to/your/dataset2",
        name = "Dataset2",
        format = "h5"  # 可选: "h5", "10x", "v4_export", "auto"（默认）
    ),
    # V4 导出格式
    list(
        dir = "/path/to/v4_exported_data",
        name = "V4Dataset",
        format = "v4_export"  # 读取 txt.gz 文件
    )
)
```

**V4 导出格式说明**：
- 如果您从 Seurat V4 对象导出了数据（表达矩阵、metadata、降维数据保存为 `.txt.gz` 文件）
- 需要在配置中明确指定 `format = "v4_export"`
- 会自动查找并加载：
  - 表达矩阵：`expression_matrix.txt.gz` 或 `matrix.txt.gz`
  - 元数据：`metadata.txt.gz` 或 `meta.txt.gz`
  - 降维数据：`pca.txt.gz`, `umap.txt.gz`, `tsne.txt.gz`（可选）

### 修改参数

```r
results <- batch_analysis(
    config = config,
    output_dir = "/path/to/output",
    merge_samples = TRUE,    # 是否合并样本
    dims = 30,               # PCA 维度
    resolution = 0.5,        # 聚类分辨率
    save_checkpoints = TRUE  # 是否保存检查点
)
```

### 单独处理某个数据集

```r
# 只加载数据（默认不过滤）
dataset <- load_dataset(
    dataset_dir = "/path/to/dataset",
    dataset_name = "MyDataset",
    merge_samples = TRUE
)

# 运行分析
processed <- run_seurat_pipeline(
    seurat_obj = dataset$merged,
    obj_name = "MyDataset",
    dims = 30,
    resolution = 0.5
)

# 保存结果
saveRDS(processed, "output/MyDataset_processed.rds")
```

### 加载数据时进行过滤（可选）

```r
# 如果需要在加载时就过滤低质量细胞和基因
dataset <- load_dataset(
    dataset_dir = "/path/to/dataset",
    dataset_name = "MyDataset",
    merge_samples = TRUE,
    min_cells = 3,      # 至少在3个细胞中表达的基因
    min_features = 200  # 至少表达200个基因的细胞
)
```

### 加载后进行质控过滤（推荐）

```r
# 加载所有数据
dataset <- load_dataset(
    dataset_dir = "/path/to/dataset",
    dataset_name = "MyDataset",
    merge_samples = TRUE
)

# 查看 QC 指标分布
VlnPlot(dataset$merged, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"))

# 根据 QC 指标过滤
dataset_filtered <- subset(dataset$merged, 
                          subset = nFeature_RNA > 200 & 
                                   nFeature_RNA < 5000 & 
                                   percent.mt < 10)

# 继续分析
processed <- run_seurat_pipeline(
    seurat_obj = dataset_filtered,
    obj_name = "MyDataset",
    dims = 30,
    resolution = 0.5
)
```

## 📂 目录结构

```
Mac_atlas/
├── GSE166949/           # 数据目录
│   ├── RUN_1/
│   │   └── *.h5
│   └── RUN_2/
│       └── *.h5
├── GSE176171/
│   ├── barcodes.tsv.gz
│   ├── features.tsv.gz
│   ├── matrix.mtx.gz
│   └── metadata.tsv
├── GSE228018_LD/        # LD 组样本
│   ├── LD1/
│   │   ├── barcodes.tsv.gz
│   │   ├── features.tsv.gz
│   │   └── matrix.mtx.gz
│   └── LD2/
│       ├── barcodes.tsv.gz
│       ├── features.tsv.gz
│       └── matrix.mtx.gz
├── GSE228018_LH/        # LH 组样本
│   ├── LH1/
│   │   ├── barcodes.tsv.gz
│   │   ├── features.tsv.gz
│   │   └── matrix.mtx.gz
│   └── LH2/
│       ├── barcodes.tsv.gz
│       ├── features.tsv.gz
│       └── matrix.mtx.gz
├── output/              # 输出目录
│   ├── GSE166949/
│   ├── GSE176171/
│   ├── GSE228018_LD/
│   ├── GSE228018_LH/
│   ├── checkpoints/     # 检查点文件
│   └── session_info.txt
├── slurm_logs/          # SLURM 日志
├── SeuratPipeline.R     # 函数库
├── run_analysis.R       # 主脚本
└── submit_pipeline.sh   # SLURM 脚本
```

## 📖 核心函数说明

### `load_dataset()`
自动检测并加载数据集

**参数**:
- `dataset_dir`: 数据集目录
- `dataset_name`: 数据集名称
- `merge_samples`: 是否合并多个样本
- `min_cells`: 最小细胞数过滤 (默认 0 = 不过滤)
- `min_features`: 最小基因数过滤 (默认 0 = 不过滤)
- `data_format`: 数据格式 ("auto", "h5", "10x", "v4_export")

**返回**: Seurat 对象或对象列表

**注意**: 默认不过滤任何细胞或基因，保留原始数据完整性。如需过滤，可设置 `min_cells` 和 `min_features` 参数。

### `run_seurat_pipeline()`
运行标准 Seurat 分析流程

**参数**:
- `seurat_obj`: Seurat 对象
- `obj_name`: 对象名称
- `dims`: PCA 维度数
- `resolution`: 聚类分辨率
- `checkpoint_dir`: 检查点目录（可选）

**返回**: 处理后的 Seurat 对象

### `batch_analysis()`
批量处理多个数据集

**参数**:
- `config`: 数据集配置列表
- `output_dir`: 输出目录
- `merge_samples`: 是否合并样本
- `dims`: PCA 维度数
- `resolution`: 聚类分辨率
- `save_checkpoints`: 是否保存检查点

**返回**: 所有处理后的 Seurat 对象列表

## 🔍 支持的数据结构

### 结构 1: 单个样本（H5）

```
dataset/
└── sample.h5
```

### 结构 2: 单个样本（10X）

```
dataset/
├── barcodes.tsv.gz
├── features.tsv.gz
└── matrix.mtx.gz
```

### 结构 3: 单个样本（V4 导出）

```
dataset/
├── expression_matrix.txt.gz    # 表达矩阵（必需）
├── metadata.txt.gz             # 细胞元数据（可选）
├── pca.txt.gz                  # PCA 降维数据（可选）
├── umap.txt.gz                 # UMAP 降维数据（可选）
└── tsne.txt.gz                 # tSNE 降维数据（可选）
```

### 结构 4: 多个样本（每个样本一个 H5）

```
dataset/
├── sample1/
│   └── data.h5
└── sample2/
    └── data.h5
```

### 结构 5: 多个样本（每个样本 10X 格式）

```
dataset/
├── sample1/
│   ├── barcodes.tsv.gz
│   ├── features.tsv.gz
│   └── matrix.mtx.gz
└── sample2/
    ├── barcodes.tsv.gz
    ├── features.tsv.gz
    └── matrix.mtx.gz
```

### 结构 6: 多个样本（每个样本 V4 导出）

```
dataset/
├── sample1/
│   ├── expression_matrix.txt.gz
│   ├── metadata.txt.gz
│   └── pca.txt.gz
└── sample2/
    ├── expression_matrix.txt.gz
    ├── metadata.txt.gz
    └── umap.txt.gz
```

## 📤 从 Seurat V4 导出数据

如果您有 Seurat V4 对象需要在此流程中处理，可以先导出为 txt.gz 格式：

```r
# 在 Seurat V4 中导出数据
library(Seurat)

# 假设您的对象名为 seurat_obj
output_dir <- "path/to/export"
dir.create(output_dir, showWarnings = FALSE)

# 1. 导出表达矩阵
expr_matrix <- GetAssayData(seurat_obj, slot = "counts")
write.table(as.matrix(expr_matrix), 
            gzfile(file.path(output_dir, "expression_matrix.txt.gz")),
            sep = "\t", quote = FALSE, col.names = NA)

# 2. 导出 metadata
write.table(seurat_obj@meta.data,
            gzfile(file.path(output_dir, "metadata.txt.gz")),
            sep = "\t", quote = FALSE, col.names = NA)

# 3. 导出降维数据（如果有）
if ("pca" %in% names(seurat_obj@reductions)) {
    write.table(Embeddings(seurat_obj, reduction = "pca"),
                gzfile(file.path(output_dir, "pca.txt.gz")),
                sep = "\t", quote = FALSE, col.names = NA)
}

if ("umap" %in% names(seurat_obj@reductions)) {
    write.table(Embeddings(seurat_obj, reduction = "umap"),
                gzfile(file.path(output_dir, "umap.txt.gz")),
                sep = "\t", quote = FALSE, col.names = NA)
}

if ("tsne" %in% names(seurat_obj@reductions)) {
    write.table(Embeddings(seurat_obj, reduction = "tsne"),
                gzfile(file.path(output_dir, "tsne.txt.gz")),
                sep = "\t", quote = FALSE, col.names = NA)
}
```

然后在 `run_analysis.R` 中配置：

```r
config <- list(
    list(
        dir = "path/to/export",
        name = "MyV4Dataset",
        format = "v4_export"
    )
)
```

## ⚠️ 注意事项

1. **细胞和基因过滤**:
   - **默认不过滤任何细胞或基因** (min_cells = 0, min_features = 0)
   - 保留原始数据的完整性
   - 如需过滤低质量细胞，可在加载时设置参数
   - 建议在后续分析中根据 QC 指标进行质控

2. **文件命名**:
   - 10X 格式文件支持 `.gz` 压缩
   - 支持 `genes.tsv` 或 `features.tsv`
   - V4 导出文件必须使用 `.txt.gz` 扩展名

3. **内存需求**:
   - 建议至少 64GB RAM
   - 不过滤细胞时内存需求更大
   - 可在 SLURM 脚本中调整 `--mem`
   - V4 导出格式读取时会占用更多内存

4. **时间限制**:
   - 默认 24 小时
   - 可在 SLURM 脚本中调整 `--time`

5. **线粒体基因**:
   - 默认模式: `^mt-|^MT-` (支持小鼠和人)
   - 可在函数中修改

6. **V4 导出格式特殊说明**:
   - 表达矩阵文件是必需的
   - metadata 和降维数据是可选的
   - 如果提供了降维数据，会自动加载到 Seurat 对象中
   - 重新运行标准流程会覆盖原有的降维结果

## 🐛 故障排查

### 问题 1: 找不到文件
```
检查文件路径是否正确
确保文件已解压或压缩为 .gz
```

### 问题 2: 内存不足
```
增加 SLURM --mem 参数
或减少 dims 参数
```

### 问题 3: 合并失败
```
设置 merge_samples = FALSE
分别处理每个样本
```

### 问题 4: JoinLayers 错误
```
确保使用 Seurat V5
检查 R 和 Seurat 版本
```

## 📧 联系方式

如有问题，请联系: linhongtao@westlake.edu.cn
