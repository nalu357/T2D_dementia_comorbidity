#!/bin/bash
#SBATCH -J mixer_t2d_ad_fig
#SBATCH --output=mixer_t2d_ad_figures.log
#SBATCH --error=mixer_t2d_ad_figures.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH -p cpu_p
#SBATCH --qos=cpu_normal

# Run AFTER mixer_poi_asthma.job (all 20 array tasks) has completed successfully.
# Averages the 20 reps into single .json files and produces the figures, including
# the bivariate Venn diagram (POI_vs_ASTHMA.png) and the .csv tables with AIC/BIC.

set -euo pipefail

# ---- CONFIG (match the array job) ----
for trait in "FTD" "AD" "LBD" 
do
  output_dir="/lustre/groups/itg/teams/zeggini/projects/AD_T2D/mixer/${trait}"
  MIXER_SIF="/lustre/groups/itg/teams/zeggini/projects/AD_T2D/mixer/mixer.sif"
  T1="T2D"
  T2=${trait}
  # --------------------------------------
  
  cd "${output_dir}"
  # module load singularity
  
  export SINGULARITY_BIND="/lustre/groups/itg/teams/zeggini/projects/AD_T2D/:/lustre/groups/itg/teams/zeggini/projects/AD_T2D/"
  FIG="singularity exec --home ${output_dir}:/home ${MIXER_SIF} python /tools/mixer/precimed/mixer_figures.py"
  
  # 1) Combine the 20 reps (the literal '@' is expanded by mixer_figures.py).
  ${FIG} combine --json "${T1}.fit.rep@.json"            --out "${T1}.fit"
  ${FIG} combine --json "${T1}.test.rep@.json"           --out "${T1}.test"
  ${FIG} combine --json "${T2}.fit.rep@.json"            --out "${T2}.fit"
  ${FIG} combine --json "${T2}.test.rep@.json"           --out "${T2}.test"
  ${FIG} combine --json "${T1}_vs_${T2}.fit.rep@.json"   --out "${T1}_vs_${T2}.fit"
  ${FIG} combine --json "${T1}_vs_${T2}.test.rep@.json"  --out "${T1}_vs_${T2}.test"
  
  # 2) Univariate figures (use the *.fit.json for AIC/BIC, *.test.json for power curves).
  ${FIG} one --json "${T1}.fit.json" "${T2}.fit.json" \
    --out "${T1}_and_${T2}.fit"  --trait1 "${T1}" "${T2}" --statistic mean std --ext svg
  ${FIG} one --json "${T1}.test.json" "${T2}.test.json" \
    --out "${T1}_and_${T2}.test" --trait1 "${T1}" "${T2}" --statistic mean std --ext svg
  
  # 3) Bivariate figure: Venn diagram of shared vs unique polygenic components.
  ${FIG} two \
    --json-fit  "${T1}_vs_${T2}.fit.json" \
    --json-test "${T1}_vs_${T2}.test.json" \
    --out "${T1}_vs_${T2}" --trait1 "${T1}" --trait2 "${T2}" \
    --statistic mean std --ext svg
  
  echo "Done. Key outputs:"
  echo "  ${T1}_vs_${T2}.csv        (bivariate estimates: pi12, rg, Dice, AIC/BIC)"
  echo "  ${T1}_vs_${T2}.svg/.png   (Venn + stratified QQ + likelihood plot)"
  echo "  ${T1}_and_${T2}.fit.csv   (univariate polygenicity, with AIC/BIC)"
done
