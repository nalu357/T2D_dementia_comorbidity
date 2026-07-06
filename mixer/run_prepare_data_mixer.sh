#!/bin/bash
#SBATCH -J mixer_prep
#SBATCH --output=mixer_prep.log
#SBATCH --error=mixer_prep.err
#SBATCH --cpus-per-task=5
#SBATCH --mem=64G
#SBATCH --time=05:00:00
#SBATCH -p cpu_p
#SBATCH --qos=cpu_normal

set -euo pipefail

source /home/itg/ana.arruda/tools/apps/mamba/etc/profile.d/conda.sh
source /home/itg/ana.arruda/tools/apps/mamba/etc/profile.d/mamba.sh
mamba activate g2g_venv
# (g2g_venv must have R with the data.table and optparse packages installed)

# =====================================================================================
# CONFIG
# =====================================================================================
scripts_dir="/lustre/groups/itg/teams/zeggini/projects/AD_T2D/mixer/scripts"
prep_script="${scripts_dir}/prepare_mixer_sumstats.R"

output_dir="/lustre/groups/itg/teams/zeggini/projects/AD_T2D/mixer/"
# =====================================================================================

mkdir -p "${output_dir}"

echo "Step 1: Reformatting T2D summary statistics (b37) for MiXeR"
Rscript "${prep_script}" \
  --input "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/data/T2D.txt" \
  --out "${output_dir}/T2D_b37" \
  --snp-col rsID --chr-col CHR.b37 --bp-col POS.b37 --a1-col EA --a2-col NEA \
  --beta-col beta --se-col se --n-col N --ncase-col Ncases
  
echo "Step 2: Reformatting T2D summary statistics (b38) for MiXeR"
Rscript "${prep_script}" \
  --input "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/data/T2D.txt" \
  --out "${output_dir}/T2D_b38" \
  --snp-col rsID --chr-col CHR.b38 --bp-col POS.b38 --a1-col EA --a2-col NEA \
  --beta-col beta --se-col se --n-col N --ncase-col Ncases

echo "Step 3: Reformatting AD summary statistics for MiXeR"
Rscript "${prep_script}" \
  --input "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/data/AD.txt"\
  --out "${output_dir}/AD_b37" \
  --snp-col rsID --chr-col CHR.b37 --bp-col POS.b37 --a1-col EA --a2-col NEA \
  --beta-col beta --se-col se --n-col N --ncase-col Ncases

echo "Step 4: Reformatting FTD summary statistics for MiXeR"
Rscript "${prep_script}" \
  --input "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/data/sporadic_frontotemporal_dementia_processed.txt" \
  --out "${output_dir}/FTD_b37" \
  --snp-col rsID --chr-col CHR.b37 --bp-col POS.b37 --a1-col EA --a2-col NEA \
  --beta-col beta --se-col se --n-col N --ncase-col Ncases

echo "Step 5: Reformatting LBD summary statistics for MiXeR"
Rscript "${prep_script}" \
  --input "/lustre/groups/itg/teams/zeggini/projects/AD_T2D/data/lewy_body_dementia.txt" \
  --out "${output_dir}/LBD_b38" \
  --snp-col rsID --chr-col CHR.b38 --bp-col POS.b38 --a1-col EA --a2-col NEA \
  --beta-col beta --se-col se --n-col N --ncase-col Ncases

echo "Done. Wrote:"
echo "  ${output_dir}/T2D_b37.sumstats.gz"
echo "  ${output_dir}/T2D_b38.sumstats.gz"
echo "  ${output_dir}/AD_b37.sumstats.gz"
echo "  ${output_dir}/FTD_b37.sumstats.gz"
echo "  ${output_dir}/LBD_b38.sumstats.gz"