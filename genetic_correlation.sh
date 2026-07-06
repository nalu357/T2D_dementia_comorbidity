#!/bin/bash
#SBATCH -J ldsc_t2d_neuro
#SBATCH --output=logs/ldsc_t2d_neuro_%j.log
#SBATCH --error=logs/ldsc_t2d_neuro_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH -p cpu_p
#SBATCH --qos=cpu_normal

set -euo pipefail

source /home/itg/ana.arruda/tools/apps/mamba/etc/profile.d/conda.sh
source /home/itg/ana.arruda/tools/apps/mamba/etc/profile.d/mamba.sh
mamba activate ldsc_py27

PROJECT_DIR="/lustre/groups/itg/teams/zeggini/projects/AD_T2D"
DATA_DIR="${PROJECT_DIR}/data"
LDSC_DIR="${PROJECT_DIR}/ldsc"

LDSC="/lustre/groups/itg/shared/software/ldsc/ldsc.py"
MUNGE="/lustre/groups/itg/shared/software/ldsc/munge_sumstats.py"

HM3="/lustre/groups/itg/teams/zeggini/projects/AD_T2D/ldsc/w_hm3.snplist"
REF_LD="/lustre/groups/itg/teams/zeggini/projects/AD_T2D/ldsc/eur_w_ld_chr/"
W_LD="/lustre/groups/itg/teams/zeggini/projects/AD_T2D/ldsc/eur_w_ld_chr/"

mkdir -p "${LDSC_DIR}" logs

# echo "=== Munge FTD ==="
# echo "snpid chr bp a1 a2 beta pval" > "${LDSC_DIR}/FTD.for-ldscr"
# grep -v "POS.b37" "${DATA_DIR}/sporadic_frontotemporal_dementia_processed.txt" \
#   | awk 'BEGIN{FS="\t";OFS="\t"} {print $12,$1,$2,$11,$10,$4,$3}' \
#   >> "${LDSC_DIR}/FTD.for-ldscr"
# 
# python "${MUNGE}" \
#   --sumstats "${LDSC_DIR}/FTD.for-ldscr" \
#   --out "${LDSC_DIR}/FTD.ldsc" \
#   --merge-alleles "${HM3}" \
#   --N 14989 \
#   --N-cas 3756

echo "=== Run LDSC rg: T2D vs AD ==="
python "${LDSC}" \
  --rg "${LDSC_DIR}/T2D.ldsc.sumstats.gz,${LDSC_DIR}/AD.ldsc.sumstats.gz" \
  --ref-ld-chr "${REF_LD}" \
  --w-ld-chr "${W_LD}" \
  --out "${LDSC_DIR}/T2D_vs_AD" \
  --pop-prev 0.1,0.05 \
  --samp-prev 0.134,0.344

echo "=== Run LDSC rg: T2D vs FTD ==="
python "${LDSC}" \
  --rg "${LDSC_DIR}/T2D.ldsc.sumstats.gz,${LDSC_DIR}/FTD.ldsc.sumstats.gz" \
  --ref-ld-chr "${REF_LD}" \
  --w-ld-chr "${W_LD}" \
  --out "${LDSC_DIR}/T2D_vs_FTD" \
  --pop-prev 0.1,0.009 \
  --samp-prev 0.134,0.25

echo "=== Run LDSC rg: T2D vs LBD ==="
python "${LDSC}" \
  --rg "${LDSC_DIR}/T2D.ldsc.sumstats.gz,${LDSC_DIR}/LBD.ldsc.sumstats.gz" \
  --ref-ld-chr "${REF_LD}" \
  --w-ld-chr "${W_LD}" \
  --out "${LDSC_DIR}/T2D_vs_LBD" \
  --pop-prev 0.1,0.025 \
  --samp-prev 0.134,0.392

echo "=== Extract results ==="
for pair in T2D_vs_AD T2D_vs_FTD T2D_vs_LBD
do
  sed -e '1,/Summary of Genetic Correlation Results/d' "${LDSC_DIR}/${pair}.log" \
    | sed -e '/Analysis finished/,$d' \
    > "${LDSC_DIR}/${pair}.result"
done

echo "Done."