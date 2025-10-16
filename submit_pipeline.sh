#!/bin/bash
#SBATCH --job-name=scRNA_pipeline
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8
#SBATCH --time=24:00:00
#SBATCH --output=/storage2/huxiaoyuLab/linhongtao/Mac_atlas/slurm_logs/%j.out
#SBATCH --error=/storage2/huxiaoyuLab/linhongtao/Mac_atlas/slurm_logs/%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=linhongtao@westlake.edu.cn

# 创建日志目录
mkdir -p /storage2/huxiaoyuLab/linhongtao/Mac_atlas/slurm_logs

# 加载 R 模块
module load R/4.5.1

# 工作目录
WORK_DIR="/storage2/huxiaoyuLab/linhongtao/Mac_atlas"
cd ${WORK_DIR}

echo "========================================="
echo "Job Information"
echo "========================================="
echo "Job ID: ${SLURM_JOB_ID}"
echo "Job Name: ${SLURM_JOB_NAME}"
echo "Start Time: $(date)"
echo "Working Directory: ${WORK_DIR}"
echo "========================================="
echo ""

# 运行分析
Rscript ${WORK_DIR}/run_analysis.R

# 检查执行状态
EXIT_CODE=$?

echo ""
echo "========================================="
if [ ${EXIT_CODE} -eq 0 ]; then
    echo "✓ Analysis completed successfully!"
else
    echo "✗ Analysis failed with exit code: ${EXIT_CODE}"
    echo "Check error log for details"
fi
echo "End Time: $(date)"
echo "========================================="

exit ${EXIT_CODE}
