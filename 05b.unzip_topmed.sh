
#!/bin/bash
set -uo pipefail

###############################################################################
# 5b. CHECK + UNZIP the TOPMed/Michigan imputation download
#
# Usage:  bash 05b.unzip_topmed.sh
#         (defaults: zips in /home/fbraddock/rdss_KC/KC_GWAS, output to
#          /home/fbraddock/rdss_KC/KC_GWAS/imputed_output; optionally give
#          <zip folder> <destination folder> as arguments)
#
# Files are extracted into <destination>/unzipped/ as chr{N}.dose.vcf.gz and
# chr{N}.info.gz, which is what 14.postimputation_qc_combined.sh expects.
#
# The ZIP password is typed when asked (it is NOT stored in the script). It is
# in the email Michigan/TOPMed sent when the job finished.
#
# Resumable: chromosomes already extracted are skipped. Needs 7z (conda env
# "unzip" in your setup).
###############################################################################

# Defaults (so "bash 05b.unzip_topmed.sh" is enough); both can still be given as arguments.
SRC="${1:-/home/fbraddock/rdss_KC/KC_GWAS}"
DEST="${2:-/home/fbraddock/rdss_KC/KC_GWAS/imputed_output}"
# md5 of all 22 zips already passed, so skip it by default (SKIP_MD5=0 to run it again)
SKIP_MD5="${SKIP_MD5:-1}"
UNZIP_DIR="${DEST}/unzipped"
echo "Zips from:  ${SRC}"
echo "Extract to: ${UNZIP_DIR}"

if ! command -v 7z >/dev/null 2>&1; then
  source "$(conda info --base)/etc/profile.d/conda.sh" 2>/dev/null && conda activate unzip 2>/dev/null || true
fi
command -v 7z >/dev/null 2>&1 || { echo "ERROR: 7z not found (conda activate unzip)"; exit 1; }

mkdir -p "${UNZIP_DIR}"

echo "Free space at the destination:"
df -h "${DEST}" | tail -1
echo "Size of the zips: $(du -shc "${SRC}"/chr_*.zip | tail -1 | cut -f1)  (extracted data is about the same size again: the VCFs are already compressed)"
echo ""

read -r -s -p "ZIP password: " ZIP_PASSWORD
echo ""

###############################################################################
# 1. md5 check
###############################################################################

echo "============================================================"
echo "Checking md5 of the zips"
echo "============================================================"
BAD=0
# SKIP_MD5=1 skips the check entirely. A zip that passes is remembered in
# ${DEST}/.md5_ok_chrN so a re-run does not re-read 774 GB.
for chr in $(seq 1 22); do
  Z="${SRC}/chr_${chr}.zip"
  M="${Z}.md5"
  MARK="${DEST}/.md5_ok_chr${chr}"
  [[ -s "${Z}" ]] || { echo "chr${chr}: MISSING ${Z}"; BAD=1; continue; }
  if [[ "${SKIP_MD5:-0}" == "1" ]]; then echo "chr${chr}: md5 skipped (SKIP_MD5=1)"; continue; fi
  if [[ -f "${MARK}" ]]; then echo "chr${chr}: md5 OK (checked before)"; continue; fi
  if [[ -s "${M}" ]]; then
    EXPECT=$(awk '{ print $1 }' "${M}" | head -1)
    ACTUAL=$(md5sum "${Z}" | awk '{ print $1 }')
    if [[ "${EXPECT}" == "${ACTUAL}" ]]; then echo "chr${chr}: md5 OK"; touch "${MARK}"
    else echo "chr${chr}: md5 MISMATCH (re-download this one)"; BAD=1; fi
  else
    echo "chr${chr}: no md5 file, skipped"
  fi
done
if [[ "${BAD}" -ne 0 ]]; then
  echo "ERROR: fix the zips above before extracting."; exit 1
fi

###############################################################################
# 2. unzip (7z can exit non-zero on NFS because it cannot set file attributes;
#    the check is whether the files exist and are non-empty)
###############################################################################

echo ""
echo "============================================================"
echo "Extracting"
echo "============================================================"
for chr in $(seq 1 22); do
  DOSE="${UNZIP_DIR}/chr${chr}.dose.vcf.gz"
  INFO="${UNZIP_DIR}/chr${chr}.info.gz"
  if [[ -s "${DOSE}" && -s "${INFO}" ]]; then echo "chr${chr}: already extracted"; continue; fi

  echo "chr${chr}: extracting..."
  7z x "${SRC}/chr_${chr}.zip" -o"${UNZIP_DIR}" -p"${ZIP_PASSWORD}" -y >/dev/null 2>&1
  if [[ -s "${DOSE}" && -s "${INFO}" ]]; then
    echo "chr${chr}: OK"
  else
    echo "ERROR: chr${chr} did not produce chr${chr}.dose.vcf.gz / chr${chr}.info.gz."
    echo "       Wrong password? Files found (removing them so a re-run starts clean):"
    find "${UNZIP_DIR}" -iname "*chr${chr}.*" -type f | head
    rm -f "${UNZIP_DIR}/chr${chr}."*
    exit 1
  fi
done

echo ""
echo "DONE. Extracted to ${UNZIP_DIR}"
echo "Next: IMPUTE_DIR=${DEST} bash 14.postimputation_qc_combined.sh"
