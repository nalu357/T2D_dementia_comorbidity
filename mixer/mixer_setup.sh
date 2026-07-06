#!/bin/bash
# One-time MiXeR setup. Run INTERACTIVELY on a login node (needs internet) -- do NOT sbatch.
#
# Produces:
#   ${MIXER_HOME}/mixer.sif                                  -> MIXER_SIF in the run scripts
#   ${MIXER_HOME}/comorment_mixer/reference/ldsc/1000G_EUR_Phase3_plink  -> REF in the run scripts
#
# Requires: oras (https://github.com/oras-project/oras/releases) and git-lfs on PATH.
#   Check first:   oras version    &&    git lfs version
#   On the cluster you may need:  module load apptainer   (or singularity)  and possibly oras/git-lfs.

set -euo pipefail

# Install oras
mkdir -p "$HOME/bin"
cd "$HOME/bin"

VERSION="1.3.2"
curl -LO "https://github.com/oras-project/oras/releases/download/v${VERSION}/oras_${VERSION}_linux_amd64.tar.gz"
tar -zxf "oras_${VERSION}_linux_amd64.tar.gz" oras
chmod +x oras
rm "oras_${VERSION}_linux_amd64.tar.gz"

echo 'export PATH="$HOME/bin:$PATH"' >> ~/.bashrc
export PATH="$HOME/bin:$PATH"

oras version

MIXER_HOME="/lustre/groups/itg/teams/zeggini/projects/AD_T2D/mixer/"
mkdir -p "${MIXER_HOME}"
cd "${MIXER_HOME}"

# 1) Container (replace 2.2.1 with the latest non-prerelease tag from
#    https://github.com/precimed/gsa-mixer/releases if newer).
oras pull ghcr.io/precimed/gsa-mixer_sif:2.2.1
mv -f gsa-mixer.sif mixer.sif
echo "Container: ${MIXER_HOME}/mixer.sif"

# 2) Reference data (cross-trait files live under reference/ldsc/1000G_EUR_Phase3_plink).
#    git-lfs is required to pull the large .ld / .bim / .snps files.
git clone --depth 1 https://github.com/comorment/mixer.git comorment_mixer
cd comorment_mixer
git lfs install --local
git lfs pull
echo "Reference: ${MIXER_HOME}/comorment_mixer/reference/ldsc/1000G_EUR_Phase3_plink"

# 3) Sanity check the container runs.
singularity exec "${MIXER_HOME}/mixer.sif" python /tools/mixer/precimed/mixer.py --version

echo
echo "Set these in mixer_poi_asthma.job and mixer_poi_asthma_figures.sh:"
echo "  MIXER_SIF=\"${MIXER_HOME}/mixer.sif\""
echo "  REF=\"${MIXER_HOME}/comorment_mixer/reference/ldsc/1000G_EUR_Phase3_plink\""
echo
echo "Then confirm the LD filename in REF (run4 vs run1):"
echo "  ls ${MIXER_HOME}/comorment_mixer/reference/ldsc/1000G_EUR_Phase3_plink/ | grep -E '\\.ld$' | head"