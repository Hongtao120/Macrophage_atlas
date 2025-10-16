# ====================================================================
# 通用单细胞数据分析流程
# 支持 H5 和 10X 格式，自动检测并合并样本
# ====================================================================

library(Seurat)
library(dplyr)
library(hdf5r)

# ====================================================================
# 工具函数
# ====================================================================

#' 创建目录
#' @param dir_path 目录路径
create_dir <- function(dir_path) {
    if (!dir.exists(dir_path)) {
        dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
    }
}

#' 保存检查点
#' @param obj 要保存的对象
#' @param name 检查点名称
#' @param checkpoint_dir 检查点目录
save_checkpoint <- function(obj, name, checkpoint_dir) {
    checkpoint_file <- file.path(checkpoint_dir, paste0(name, "_checkpoint.rds"))
    tryCatch({
        saveRDS(obj, file = checkpoint_file)
        cat("  ✓ Checkpoint saved:", name, "\n")
        return(TRUE)
    }, error = function(e) {
        cat("  ✗ Failed to save checkpoint:", e$message, "\n")
        return(FALSE)
    })
}

# ====================================================================
# 核心读取函数
# ====================================================================

#' 读取 H5 格式数据
#' @param h5_file H5 文件路径
#' @param project_name 项目名称
#' @param min_cells 最小细胞数 (默认 0 = 不过滤)
#' @param min_features 最小基因数 (默认 0 = 不过滤)
#' @return Seurat 对象
read_h5_data <- function(h5_file, project_name, min_cells = 0, min_features = 0) {
    if (!file.exists(h5_file)) {
        warning(paste("H5 file not found:", h5_file))
        return(NULL)
    }
    
    cat("  Reading H5 file:", basename(h5_file), "\n")
    
    tryCatch({
        data <- Read10X_h5(h5_file)
        
        # 处理多模态数据
        if (is.list(data)) {
            if ("Gene Expression" %in% names(data)) {
                cat("    Multi-modality detected, using Gene Expression\n")
                data <- data[["Gene Expression"]]
            } else {
                cat("    Multi-modality detected, using first modality:", names(data)[1], "\n")
                data <- data[[1]]
            }
        }
        
        seurat_obj <- CreateSeuratObject(
            counts = data,
            project = project_name,
            min.cells = min_cells,
            min.features = min_features
        )
        
        # 打印矩阵信息
        cat("    ✓ Seurat object created:\n")
        cat("      - Cells (columns):", ncol(seurat_obj), "\n")
        cat("      - Genes (rows):", nrow(seurat_obj), "\n")
        cat("      - Total features:", nrow(seurat_obj), "genes\n")
        cat("      - Total cells:", ncol(seurat_obj), "cells\n")
        
        # 添加 QC 指标
        seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-|^MT-")
        seurat_obj$data_type <- "H5"
        seurat_obj$file_source <- basename(h5_file)
        
        return(seurat_obj)
        
    }, error = function(e) {
        cat("    ✗ Error reading H5 file:", e$message, "\n")
        return(NULL)
    })
}

#' 读取从 Seurat V4 导出的 txt.gz 文件
#' @param data_dir 数据目录（包含 expression_matrix.txt.gz, metadata.txt.gz 等）
#' @param project_name 项目名称
#' @param min_cells 最小细胞数 (默认 0 = 不过滤)
#' @param min_features 最小基因数 (默认 0 = 不过滤)
#' @return Seurat 对象
read_v4_export_data <- function(data_dir, project_name, min_cells = 0, min_features = 0) {
    if (!dir.exists(data_dir)) {
        warning(paste("Directory not found:", data_dir))
        return(NULL)
    }
    
    cat("  Reading V4 exported data from:", basename(data_dir), "\n")
    
    tryCatch({
        # 1. 查找表达矩阵文件
        matrix_files <- list.files(data_dir, pattern = "expression_matrix.*\\.txt\\.gz$|matrix.*\\.txt\\.gz$", 
                                   full.names = TRUE, ignore.case = TRUE)
        if (length(matrix_files) == 0) {
            matrix_files <- list.files(data_dir, pattern = ".*\\.txt\\.gz$", full.names = TRUE)
            matrix_files <- matrix_files[!grepl("metadata|reduction|pca|umap|tsne", 
                                                basename(matrix_files), ignore.case = TRUE)]
        }
        
        if (length(matrix_files) == 0) {
            warning(paste("No expression matrix file found in:", data_dir))
            return(NULL)
        }
        
        matrix_file <- matrix_files[1]
        cat("    Reading expression matrix:", basename(matrix_file), "\n")
        
        # 读取表达矩阵（行为基因，列为细胞）
        expr_matrix <- read.table(gzfile(matrix_file), 
                                 header = TRUE, 
                                 row.names = 1, 
                                 sep = "\t",
                                 check.names = FALSE)
        
        # 转换为稀疏矩阵
        expr_matrix <- as(as.matrix(expr_matrix), "sparseMatrix")
        
        cat("    ✓ Matrix loaded:", nrow(expr_matrix), "genes x", ncol(expr_matrix), "cells\n")
        
        # 2. 创建 Seurat 对象
        seurat_obj <- CreateSeuratObject(
            counts = expr_matrix,
            project = project_name,
            min.cells = min_cells,
            min.features = min_features
        )
        
        # 打印矩阵信息
        cat("    ✓ Seurat object created:\n")
        cat("      - Cells (columns):", ncol(seurat_obj), "\n")
        cat("      - Genes (rows):", nrow(seurat_obj), "\n")
        cat("      - Total features:", nrow(seurat_obj), "genes\n")
        cat("      - Total cells:", ncol(seurat_obj), "cells\n")
        
        # 3. 读取 metadata（如果存在）
        metadata_files <- list.files(data_dir, pattern = "metadata.*\\.txt\\.gz$|meta.*\\.txt\\.gz$", 
                                    full.names = TRUE, ignore.case = TRUE)
        
        if (length(metadata_files) > 0) {
            cat("    Reading metadata:", basename(metadata_files[1]), "\n")
            metadata <- read.table(gzfile(metadata_files[1]), 
                                  header = TRUE, 
                                  row.names = 1, 
                                  sep = "\t",
                                  check.names = FALSE)
            
            # 匹配细胞并添加到 Seurat 对象
            common_cells <- intersect(colnames(seurat_obj), rownames(metadata))
            if (length(common_cells) > 0) {
                seurat_obj <- AddMetaData(seurat_obj, 
                                         metadata[common_cells, , drop = FALSE])
                cat("    ✓ Added", ncol(metadata), "metadata columns for", 
                    length(common_cells), "cells\n")
            }
        }
        
        # 4. 读取降维数据（PCA, UMAP, tSNE等）
        reduction_patterns <- c("pca.*\\.txt\\.gz$", "umap.*\\.txt\\.gz$", "tsne.*\\.txt\\.gz$")
        reduction_names <- c("pca", "umap", "tsne")
        
        for (i in seq_along(reduction_patterns)) {
            reduction_files <- list.files(data_dir, pattern = reduction_patterns[i], 
                                         full.names = TRUE, ignore.case = TRUE)
            
            if (length(reduction_files) > 0) {
                reduction_name <- reduction_names[i]
                cat("    Reading", toupper(reduction_name), "data:", 
                    basename(reduction_files[1]), "\n")
                
                reduction_data <- read.table(gzfile(reduction_files[1]), 
                                            header = TRUE, 
                                            row.names = 1, 
                                            sep = "\t",
                                            check.names = FALSE)
                
                # 匹配细胞
                common_cells <- intersect(colnames(seurat_obj), rownames(reduction_data))
                if (length(common_cells) > 0) {
                    # 创建 DimReduc 对象
                    reduction_obj <- CreateDimReducObject(
                        embeddings = as.matrix(reduction_data[common_cells, ]),
                        key = paste0(toupper(reduction_name), "_"),
                        assay = DefaultAssay(seurat_obj)
                    )
                    
                    seurat_obj[[reduction_name]] <- reduction_obj
                    cat("    ✓ Added", toupper(reduction_name), "with", 
                        ncol(reduction_data), "dimensions for", 
                        length(common_cells), "cells\n")
                }
            }
        }
        
        # 添加数据类型标记
        seurat_obj$data_type <- "V4_Export"
        seurat_obj$file_source <- basename(data_dir)
        
        # 计算线粒体比例（如果尚未存在）
        if (!"percent.mt" %in% colnames(seurat_obj@meta.data)) {
            seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, 
                                                               pattern = "^mt-|^MT-")
        }
        
        cat("    ✓ Final object:", ncol(seurat_obj), "cells,", 
            nrow(seurat_obj), "features\n")
        return(seurat_obj)
        
    }, error = function(e) {
        cat("    ✗ Error reading V4 exported data:", e$message, "\n")
        return(NULL)
    })
}

#' 读取 10X 格式数据（barcodes, features, matrix）
#' @param data_dir 数据目录
#' @param project_name 项目名称
#' @param min_cells 最小细胞数 (默认 0 = 不过滤)
#' @param min_features 最小基因数 (默认 0 = 不过滤)
#' @return Seurat 对象
read_10x_data <- function(data_dir, project_name, min_cells = 0, min_features = 0) {
    if (!dir.exists(data_dir)) {
        warning(paste("Directory not found:", data_dir))
        return(NULL)
    }
    
    cat("  Reading 10X data from:", basename(data_dir), "\n")
    
    # 检查必需文件
    files <- list.files(data_dir)
    has_barcodes <- any(grepl("barcodes", files, ignore.case = TRUE))
    has_features <- any(grepl("features|genes", files, ignore.case = TRUE))
    has_matrix <- any(grepl("matrix", files, ignore.case = TRUE))
    
    if (!all(c(has_barcodes, has_features, has_matrix))) {
        warning(paste("Missing required files in:", data_dir))
        return(NULL)
    }
    
    tryCatch({
        data <- Read10X(data.dir = data_dir)
        
        # 处理多模态数据
        if (is.list(data)) {
            if ("Gene Expression" %in% names(data)) {
                cat("    Multi-modality detected, using Gene Expression\n")
                data <- data[["Gene Expression"]]
            } else {
                cat("    Multi-modality detected, using first modality:", names(data)[1], "\n")
                data <- data[[1]]
            }
        }
        
        seurat_obj <- CreateSeuratObject(
            counts = data,
            project = project_name,
            min.cells = min_cells,
            min.features = min_features
        )
        
        # 打印矩阵信息
        cat("    ✓ Seurat object created:\n")
        cat("      - Cells (columns):", ncol(seurat_obj), "\n")
        cat("      - Genes (rows):", nrow(seurat_obj), "\n")
        cat("      - Total features:", nrow(seurat_obj), "genes\n")
        cat("      - Total cells:", ncol(seurat_obj), "cells\n")
        
        # 添加 QC 指标
        seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-|^MT-")
        seurat_obj$data_type <- "10X"
        seurat_obj$file_source <- basename(data_dir)
        
        return(seurat_obj)
        
    }, error = function(e) {
        cat("    ✗ Error reading 10X data:", e$message, "\n")
        return(NULL)
    })
}

# ====================================================================
# 自动检测和加载函数
# ====================================================================

#' 自动检测并加载数据集
#' @param dataset_dir 数据集目录（可包含多个样本子文件夹）
#' @param dataset_name 数据集名称
#' @param merge_samples 是否合并样本（如果有多个）
#' @param min_cells 最小细胞数 (默认 0 = 不过滤)
#' @param min_features 最小基因数 (默认 0 = 不过滤)
#' @param data_format 数据格式："auto" (自动检测), "h5", "10x", "v4_export"
#' @return Seurat 对象或 Seurat 对象列表
load_dataset <- function(dataset_dir, 
                         dataset_name, 
                         merge_samples = TRUE,
                         min_cells = 0, 
                         min_features = 0,
                         data_format = "auto") {
    
    if (!dir.exists(dataset_dir)) {
        warning(paste("Dataset directory not found:", dataset_dir))
        return(NULL)
    }
    
    cat("\n========================================\n")
    cat("Loading dataset:", dataset_name, "\n")
    cat("Directory:", dataset_dir, "\n")
    cat("Data format:", data_format, "\n")
    cat("========================================\n")
    
    # 检测子目录
    subdirs <- list.dirs(dataset_dir, full.names = TRUE, recursive = FALSE)
    
    # 检查当前目录是否直接包含数据文件
    current_files <- list.files(dataset_dir)
    has_data_in_current <- any(grepl("barcodes|features|genes|matrix|\\.h5$|\\.txt\\.gz$", 
                                      current_files, ignore.case = TRUE))
    
    seurat_list <- list()
    
    # 情况1：当前目录直接包含数据文件
    if (has_data_in_current) {
        cat("  Detected data files in main directory\n")
        
        # 强制使用指定格式
        if (data_format == "v4_export") {
            obj <- read_v4_export_data(dataset_dir, dataset_name, min_cells, min_features)
            if (!is.null(obj)) {
                seurat_list[[dataset_name]] <- obj
            }
        } else if (data_format == "h5") {
            h5_files <- list.files(dataset_dir, pattern = "\\.h5$", full.names = TRUE)
            for (h5_file in h5_files) {
                obj <- read_h5_data(h5_file, dataset_name, min_cells, min_features)
                if (!is.null(obj)) {
                    sample_name <- gsub("\\.h5$", "", basename(h5_file))
                    seurat_list[[sample_name]] <- obj
                }
            }
        } else if (data_format == "10x") {
            obj <- read_10x_data(dataset_dir, dataset_name, min_cells, min_features)
            if (!is.null(obj)) {
                seurat_list[[dataset_name]] <- obj
            }
        } else {
            # 自动检测格式
            if (any(grepl("\\.txt\\.gz$", current_files))) {
                # 检查是否为 V4 导出格式
                has_metadata <- any(grepl("metadata.*\\.txt\\.gz$", current_files, ignore.case = TRUE))
                has_matrix <- any(grepl("expression|matrix.*\\.txt\\.gz$", current_files, ignore.case = TRUE))
                
                if (has_metadata || has_matrix) {
                    cat("  Auto-detected: V4 exported format\n")
                    obj <- read_v4_export_data(dataset_dir, dataset_name, min_cells, min_features)
                    if (!is.null(obj)) {
                        seurat_list[[dataset_name]] <- obj
                    }
                }
            } else if (any(grepl("\\.h5$", current_files))) {
                h5_files <- list.files(dataset_dir, pattern = "\\.h5$", full.names = TRUE)
                for (h5_file in h5_files) {
                    obj <- read_h5_data(h5_file, dataset_name, min_cells, min_features)
                    if (!is.null(obj)) {
                        sample_name <- gsub("\\.h5$", "", basename(h5_file))
                        seurat_list[[sample_name]] <- obj
                    }
                }
            } else {
                obj <- read_10x_data(dataset_dir, dataset_name, min_cells, min_features)
                if (!is.null(obj)) {
                    seurat_list[[dataset_name]] <- obj
                }
            }
        }
    }
    
    # 情况2：存在子目录，检查每个子目录
    if (length(subdirs) > 0) {
        cat("  Found", length(subdirs), "subdirectories\n")
        
        for (subdir in subdirs) {
            sample_name <- basename(subdir)
            subdir_files <- list.files(subdir)
            
            # 强制使用指定格式
            if (data_format == "v4_export") {
                obj <- read_v4_export_data(subdir, 
                                          paste0(dataset_name, "_", sample_name),
                                          min_cells, min_features)
                if (!is.null(obj)) {
                    obj$sample <- sample_name
                    obj$dataset <- dataset_name
                    seurat_list[[sample_name]] <- obj
                }
            } else if (data_format == "h5") {
                h5_files <- list.files(subdir, pattern = "\\.h5$", full.names = TRUE)
                for (h5_file in h5_files) {
                    obj <- read_h5_data(h5_file, 
                                       paste0(dataset_name, "_", sample_name), 
                                       min_cells, min_features)
                    if (!is.null(obj)) {
                        obj$sample <- sample_name
                        obj$dataset <- dataset_name
                        h5_name <- gsub("\\.h5$", "", basename(h5_file))
                        seurat_list[[paste0(sample_name, "_", h5_name)]] <- obj
                    }
                }
            } else if (data_format == "10x") {
                obj <- read_10x_data(subdir, 
                                    paste0(dataset_name, "_", sample_name),
                                    min_cells, min_features)
                if (!is.null(obj)) {
                    obj$sample <- sample_name
                    obj$dataset <- dataset_name
                    seurat_list[[sample_name]] <- obj
                }
            } else {
                # 自动检测格式
                if (any(grepl("\\.txt\\.gz$", subdir_files))) {
                    has_metadata <- any(grepl("metadata.*\\.txt\\.gz$", subdir_files, ignore.case = TRUE))
                    has_matrix <- any(grepl("expression|matrix.*\\.txt\\.gz$", subdir_files, ignore.case = TRUE))
                    
                    if (has_metadata || has_matrix) {
                        cat("  Auto-detected V4 export in:", sample_name, "\n")
                        obj <- read_v4_export_data(subdir, 
                                                  paste0(dataset_name, "_", sample_name),
                                                  min_cells, min_features)
                        if (!is.null(obj)) {
                            obj$sample <- sample_name
                            obj$dataset <- dataset_name
                            seurat_list[[sample_name]] <- obj
                        }
                    }
                } else if (any(grepl("\\.h5$", subdir_files))) {
                    h5_files <- list.files(subdir, pattern = "\\.h5$", full.names = TRUE)
                    for (h5_file in h5_files) {
                        obj <- read_h5_data(h5_file, 
                                           paste0(dataset_name, "_", sample_name), 
                                           min_cells, min_features)
                        if (!is.null(obj)) {
                            obj$sample <- sample_name
                            obj$dataset <- dataset_name
                            h5_name <- gsub("\\.h5$", "", basename(h5_file))
                            seurat_list[[paste0(sample_name, "_", h5_name)]] <- obj
                        }
                    }
                }
                # 检测 10X 文件
                else if (any(grepl("barcodes|features|genes|matrix", subdir_files, ignore.case = TRUE))) {
                    obj <- read_10x_data(subdir, 
                                        paste0(dataset_name, "_", sample_name),
                                        min_cells, min_features)
                    if (!is.null(obj)) {
                        obj$sample <- sample_name
                        obj$dataset <- dataset_name
                        seurat_list[[sample_name]] <- obj
                    }
                }
            }
        }
    }
    
    # 检查是否成功加载数据
    if (length(seurat_list) == 0) {
        warning(paste("No data loaded from:", dataset_dir))
        return(NULL)
    }
    
    cat("  ✓ Loaded", length(seurat_list), "sample(s)\n")
    
    # 决定是否合并
    if (merge_samples && length(seurat_list) >= 2) {
        cat("  Merging", length(seurat_list), "samples...\n")
        
        tryCatch({
            merged_obj <- merge(
                seurat_list[[1]],
                y = seurat_list[-1],
                add.cell.ids = names(seurat_list),
                project = dataset_name
            )
            
            # 保留原始的 sample 和 dataset 信息
            merged_obj$dataset <- dataset_name
            
            cat("  ✓ Merged into single object:\n")
            cat("      - Total cells:", ncol(merged_obj), "\n")
            cat("      - Total genes:", nrow(merged_obj), "\n")
            cat("      - Samples merged:", length(seurat_list), "\n")
            
            return(list(merged = merged_obj))
            
        }, error = function(e) {
            cat("  ✗ Merge failed:", e$message, "\n")
            cat("  Returning individual samples\n")
            return(seurat_list)
        })
    } else {
        return(seurat_list)
    }
}

# ====================================================================
# 标准 Seurat 分析流程
# ====================================================================

#' 运行标准 Seurat 分析流程
#' @param seurat_obj Seurat 对象
#' @param obj_name 对象名称
#' @param dims PCA 维度数
#' @param resolution 聚类分辨率
#' @param checkpoint_dir 检查点目录（可选）
#' @return 处理后的 Seurat 对象
run_seurat_pipeline <- function(seurat_obj, 
                                obj_name,
                                dims = 30,
                                resolution = 0.5,
                                checkpoint_dir = NULL) {
    
    cat("\n----------------------------------------\n")
    cat("Processing:", obj_name, "\n")
    cat("----------------------------------------\n")
    cat("Input data dimensions:\n")
    cat("  - Cells:", ncol(seurat_obj), "\n")
    cat("  - Genes:", nrow(seurat_obj), "\n")
    cat("----------------------------------------\n")
    
    tryCatch({
        # 1. Join layers (Seurat V5)
        cat("  [1/7] Joining layers...\n")
        seurat_obj <- JoinLayers(seurat_obj)
        if (!is.null(checkpoint_dir)) {
            save_checkpoint(seurat_obj, paste0(obj_name, "_joined"), checkpoint_dir)
        }
        
        # 2. Normalization
        cat("  [2/7] Normalizing data...\n")
        seurat_obj <- NormalizeData(seurat_obj, verbose = FALSE)
        if (!is.null(checkpoint_dir)) {
            save_checkpoint(seurat_obj, paste0(obj_name, "_normalized"), checkpoint_dir)
        }
        
        # 3. Find variable features
        cat("  [3/7] Finding variable features...\n")
        seurat_obj <- FindVariableFeatures(seurat_obj, verbose = FALSE)
        if (!is.null(checkpoint_dir)) {
            save_checkpoint(seurat_obj, paste0(obj_name, "_variable"), checkpoint_dir)
        }
        
        # 4. Scale data
        cat("  [4/7] Scaling data...\n")
        seurat_obj <- ScaleData(seurat_obj, verbose = FALSE)
        if (!is.null(checkpoint_dir)) {
            save_checkpoint(seurat_obj, paste0(obj_name, "_scaled"), checkpoint_dir)
        }
        
        # 5. PCA
        cat("  [5/7] Running PCA...\n")
        seurat_obj <- RunPCA(seurat_obj, npcs = dims, verbose = FALSE)
        if (!is.null(checkpoint_dir)) {
            save_checkpoint(seurat_obj, paste0(obj_name, "_pca"), checkpoint_dir)
        }
        
        # 6. Clustering
        cat("  [6/7] Clustering...\n")
        seurat_obj <- FindNeighbors(seurat_obj, dims = 1:dims, verbose = FALSE)
        seurat_obj <- FindClusters(seurat_obj, resolution = resolution, verbose = FALSE)
        if (!is.null(checkpoint_dir)) {
            save_checkpoint(seurat_obj, paste0(obj_name, "_clustered"), checkpoint_dir)
        }
        
        # 7. UMAP
        cat("  [7/7] Running UMAP...\n")
        seurat_obj <- RunUMAP(seurat_obj, dims = 1:dims, verbose = FALSE)
        if (!is.null(checkpoint_dir)) {
            save_checkpoint(seurat_obj, paste0(obj_name, "_umap"), checkpoint_dir)
        }
        
        cat("  ✓ Successfully processed", obj_name, "\n")
        cat("----------------------------------------\n")
        cat("Final object summary:\n")
        cat("  - Total cells:", ncol(seurat_obj), "\n")
        cat("  - Total genes:", nrow(seurat_obj), "\n")
        cat("  - Number of clusters:", length(unique(seurat_obj$seurat_clusters)), "\n")
        cat("  - PCA dimensions used:", dims, "\n")
        cat("  - Resolution:", resolution, "\n")
        cat("----------------------------------------\n")
        
        return(seurat_obj)
        
    }, error = function(e) {
        cat("  ✗ Error processing", obj_name, ":", e$message, "\n")
        return(NULL)
    })
}

# ====================================================================
# 批量分析流程
# ====================================================================

#' 批量分析多个数据集
#' @param config 配置列表，每个元素包含 dir, name, 和可选的 format
#' @param output_dir 输出目录
#' @param merge_samples 是否合并样本
#' @param dims PCA 维度数
#' @param resolution 聚类分辨率
#' @param save_checkpoints 是否保存检查点
#' @return 处理后的 Seurat 对象列表
batch_analysis <- function(config,
                           output_dir,
                           merge_samples = TRUE,
                           dims = 30,
                           resolution = 0.5,
                           save_checkpoints = TRUE) {
    
    # 创建目录
    create_dir(output_dir)
    checkpoint_dir <- if (save_checkpoints) file.path(output_dir, "checkpoints") else NULL
    if (!is.null(checkpoint_dir)) create_dir(checkpoint_dir)
    
    all_results <- list()
    
    cat("\n")
    cat("========================================\n")
    cat("BATCH ANALYSIS STARTED\n")
    cat("========================================\n")
    cat("Number of datasets:", length(config), "\n")
    cat("Output directory:", output_dir, "\n")
    cat("========================================\n\n")
    
    # 1. 加载所有数据集
    for (i in seq_along(config)) {
        dataset <- config[[i]]
        
        cat("\n[Dataset", i, "of", length(config), "]\n")
        
        # 获取数据格式（如果指定）
        data_fmt <- if (!is.null(dataset$format)) dataset$format else "auto"
        
        loaded_data <- load_dataset(
            dataset_dir = dataset$dir,
            dataset_name = dataset$name,
            merge_samples = merge_samples,
            data_format = data_fmt
        )
        
        if (!is.null(loaded_data)) {
            for (obj_name in names(loaded_data)) {
                full_name <- paste0(dataset$name, "_", obj_name)
                all_results[[full_name]] <- loaded_data[[obj_name]]
            }
        }
    }
    
    if (length(all_results) == 0) {
        stop("No data loaded from any dataset!")
    }
    
    cat("\n========================================\n")
    cat("DATA LOADING SUMMARY\n")
    cat("========================================\n")
    cat("Total objects loaded:", length(all_results), "\n")
    for (name in names(all_results)) {
        cat(sprintf("  - %s: %d cells, %d features\n",
                   name,
                   ncol(all_results[[name]]),
                   nrow(all_results[[name]])))
    }
    cat("========================================\n\n")
    
    # 2. 处理所有对象
    cat("========================================\n")
    cat("PROCESSING PIPELINE\n")
    cat("========================================\n\n")
    
    processed_results <- list()
    
    for (obj_name in names(all_results)) {
        result <- run_seurat_pipeline(
            seurat_obj = all_results[[obj_name]],
            obj_name = obj_name,
            dims = dims,
            resolution = resolution,
            checkpoint_dir = checkpoint_dir
        )
        
        if (!is.null(result)) {
            processed_results[[obj_name]] <- result
        }
    }
    
    # 3. 保存结果
    cat("\n========================================\n")
    cat("SAVING RESULTS\n")
    cat("========================================\n\n")
    
    for (obj_name in names(processed_results)) {
        # 为每个数据集创建子目录
        dataset_output_dir <- file.path(output_dir, gsub("_.*$", "", obj_name))
        create_dir(dataset_output_dir)
        
        output_file <- file.path(dataset_output_dir, paste0(obj_name, "_processed.rds"))
        
        tryCatch({
            saveRDS(processed_results[[obj_name]], file = output_file)
            cat("  ✓ Saved:", obj_name, "\n")
        }, error = function(e) {
            cat("  ✗ Failed to save", obj_name, ":", e$message, "\n")
        })
    }
    
    # 4. 生成摘要报告
    cat("\n========================================\n")
    cat("FINAL SUMMARY\n")
    cat("========================================\n\n")
    
    for (obj_name in names(processed_results)) {
        obj <- processed_results[[obj_name]]
        cat(sprintf("%s:\n", obj_name))
        cat(sprintf("  - Cells: %d\n", ncol(obj)))
        cat(sprintf("  - Features: %d\n", nrow(obj)))
        cat(sprintf("  - Clusters: %d\n", length(unique(obj$seurat_clusters))))
        cat(sprintf("  - Median genes/cell: %.0f\n", median(obj$nFeature_RNA)))
        cat(sprintf("  - Median UMIs/cell: %.0f\n", median(obj$nCount_RNA)))
        cat(sprintf("  - Median MT%%: %.2f%%\n\n", median(obj$percent.mt)))
    }
    
    # 保存 session info
    session_file <- file.path(output_dir, "session_info.txt")
    sink(session_file)
    cat("Analysis completed at:", as.character(Sys.time()), "\n\n")
    cat("Processed datasets:\n")
    print(names(processed_results))
    cat("\n")
    sessionInfo()
    sink()
    
    cat("========================================\n")
    cat("✓ Session info saved to:", session_file, "\n")
    cat("========================================\n\n")
    
    return(processed_results)
}

# ====================================================================
# 示例使用
# ====================================================================

#' 这是一个示例，展示如何使用这些函数
#' 
#' # 定义数据集配置
#' config <- list(
#'     list(dir = "/path/to/GSE166949", name = "GSE166949"),
#'     list(dir = "/path/to/GSE176171", name = "GSE176171"),
#'     list(dir = "/path/to/GSE228018", name = "GSE228018")
#' )
#' 
#' # 运行批量分析
#' results <- batch_analysis(
#'     config = config,
#'     output_dir = "/path/to/output",
#'     merge_samples = TRUE,
#'     dims = 30,
#'     resolution = 0.5,
#'     save_checkpoints = TRUE
#' )
#' 
#' # 或者单独加载和处理
#' dataset <- load_dataset(
#'     dataset_dir = "/path/to/dataset",
#'     dataset_name = "MyDataset",
#'     merge_samples = TRUE,
#'     data_format = "auto"  # 可选: "auto", "h5", "10x", "v4_export"
#' )
#' 
#' processed <- run_seurat_pipeline(
#'     seurat_obj = dataset$merged,
#'     obj_name = "MyDataset",
#'     dims = 30,
#'     resolution = 0.5
#' )
#' 
#' # 使用 V4 导出格式
#' config_v4 <- list(
#'     list(dir = "/path/to/v4_export", name = "V4Dataset", format = "v4_export")
#' )
#' 
#' results_v4 <- batch_analysis(
#'     config = config_v4,
#'     output_dir = "/path/to/output",
#'     merge_samples = FALSE
#' )

cat("\n✓ SeuratPipeline.R loaded successfully!\n")
cat("Available functions:\n")
cat("  - load_dataset(): Auto-detect and load datasets (supports H5, 10X, V4 export)\n")
cat("  - run_seurat_pipeline(): Run standard Seurat workflow\n")
cat("  - batch_analysis(): Batch process multiple datasets\n")
cat("  - read_h5_data(): Read H5 format\n")
cat("  - read_10x_data(): Read 10X format\n")
cat("  - read_v4_export_data(): Read V4 exported txt.gz files\n\n")
