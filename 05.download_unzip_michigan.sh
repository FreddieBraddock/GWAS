#!/bin/bash

set -uo pipefail

OUT_DIR="/home/fbraddock/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic/output/imputation_vcf/imputed_output"

# ============================================================
# 0. Manually download Michigan imputation results from the Michigan Imputation Server
# ============================================================

# Go to michigan website and obtain the curl link for the imputation results.
# Change directory to "~/nas/FreddieBraddock/GWAS/gwas_2025/control_sporadic/output/imputation_vcf/imputed_output"
# Run download command in terminal. This will download a zip file containing the imputation results.




# ============================================================
# 1. Set Michigan ZIP password
# ============================================================

read -r -s -p "ZIP password: " ZIP_PASSWORD; echo

# ============================================================
# 2. Set up output directory
# ============================================================

mkdir -p "$OUT_DIR"
cd "$OUT_DIR"

# ============================================================
# 3. Activate conda environment containing 7z
# ============================================================

echo "Activating conda environment..."

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate unzip

# Check that 7z and plink2 are available
command -v 7z >/dev/null 2>&1 || {
    echo "ERROR: 7z was not found in the 'unzip' conda environment."
    exit 1
}

command -v plink2 >/dev/null 2>&1 || {
    echo "ERROR: plink2 was not found in PATH."
    exit 1
}

# ============================================================
# 4. Download Michigan imputation results
# ============================================================

echo ""
echo "=============================================="
echo "Downloading Michigan imputation results..."
echo "=============================================="

#curl -sL \
 #   "https://imputationserver.sph.umich.edu/get/84b8LdPolCr9eKFKvtfORBxyxLiFAxY65hNX4c5P" \
  #  | bash

#echo "Download complete."

# ============================================================
# 5. Create directory for unzipped files
# ============================================================

UNZIP_DIR="$OUT_DIR/unzipped"

mkdir -p "$UNZIP_DIR"

# ============================================================
# 6. Unzip all Michigan ZIP files using 7z
# ============================================================
#
# NOTE: on NAS/NFS-mounted output directories, 7z very commonly reports
#   "Cannot set file attribute : errno=1 : Operation not permitted"
# for every extracted file. This is 7z trying to chmod/set timestamps on
# the files it JUST wrote -- the NFS mount blocks that attribute-setting
# step, but the file DATA is extracted correctly regardless. With
# `set -e`, that non-zero 7z exit code aborts the whole script even
# though nothing is actually wrong with the extracted files -- which is
# exactly what happened at chr_10.zip.
#
# Fix: don't trust 7z's exit code. After each extraction, check that the
# expected chr{N}.dose.vcf.gz / chr{N}.info.gz files actually exist and
# are non-empty. Only treat it as a real failure if they're missing.
# This also adds resume support: any chromosome whose files are already
# present and non-empty is skipped, so re-running after a partial run
# (or now that all zips are downloaded) only processes what's missing.

echo ""
echo "=============================================="
echo "Unzipping Michigan ZIP files..."
echo "=============================================="

for zipfile in "$OUT_DIR"/*.zip; do

    [[ -e "$zipfile" ]] || continue

    filename=$(basename "$zipfile")

    # Extract the chromosome number from the zip filename (e.g. chr_10.zip -> 10)
    chr_num=$(echo "$filename" | grep -oE '[0-9]+' | head -1)

    if [[ -z "$chr_num" ]]; then
        echo ""
        echo "WARNING: could not determine chromosome number from $filename -- extracting anyway, no skip/verify."
        7z x "$zipfile" -o"$UNZIP_DIR" -p"$ZIP_PASSWORD" -y >/dev/null
        continue
    fi

    DOSE_VCF="$UNZIP_DIR/chr${chr_num}.dose.vcf.gz"
    INFO_FILE="$UNZIP_DIR/chr${chr_num}.info.gz"

    # Resume support: skip zips that are already fully extracted
    if [[ -s "$DOSE_VCF" && -s "$INFO_FILE" ]]; then
        echo ""
        echo "Skipping $filename -- chr${chr_num}.dose.vcf.gz and chr${chr_num}.info.gz already present."
        continue
    fi

    echo ""
    echo "Unzipping $filename ..."

    set +e
    7z x \
        "$zipfile" \
        -o"$UNZIP_DIR" \
        -p"$ZIP_PASSWORD" \
        -y \
        >/dev/null
    SEVENZ_STATUS=$?
    set -e

    if [[ -s "$DOSE_VCF" && -s "$INFO_FILE" ]]; then
        if [[ "$SEVENZ_STATUS" -ne 0 ]]; then
            echo "WARNING: 7z exited with status $SEVENZ_STATUS for $filename (likely NFS attribute-setting error, harmless)."
            echo "         chr${chr_num}.dose.vcf.gz and chr${chr_num}.info.gz were extracted successfully -- continuing."
        else
            echo "Finished $filename"
        fi
    else
        echo ""
        echo "ERROR: extraction of $filename did not produce chr${chr_num}.dose.vcf.gz / chr${chr_num}.info.gz."
        echo "This is a real failure (not just the attribute-setting warning). Files found for chr${chr_num}:"
        find "$UNZIP_DIR" -iname "*chr${chr_num}*" -type f
        exit 1
    fi

done

# ============================================================
# 7. Convert chromosomes 1-22 to PLINK2 format
# ============================================================
# Resume support: skip any chromosome whose chr{N}.pgen already exists.

echo ""
echo "=============================================="
echo "Converting chromosomes 1-22 to PLINK2..."
echo "=============================================="

for chr in {1..22}; do

    PGEN="$OUT_DIR/chr${chr}.pgen"

    if [[ -s "$PGEN" ]]; then
        echo ""
        echo "Skipping chromosome ${chr}: $PGEN already exists."
        continue
    fi

    echo ""
    echo "Processing chromosome ${chr}..."

    VCF="$UNZIP_DIR/chr${chr}.dose.vcf.gz"

    if [[ ! -f "$VCF" ]]; then
        echo "ERROR: Could not find:"
        echo "  $VCF"
        echo ""
        echo "Files found for chromosome ${chr}:"
        find "$UNZIP_DIR" -iname "*chr${chr}*" -type f
        exit 1
    fi

    plink2 \
        --vcf "$VCF" dosage=DS \
        --make-pgen \
        --out "$OUT_DIR/chr${chr}"

    echo "Finished chromosome ${chr}"

done

# ============================================================
# 8. Finished
# ============================================================

echo ""
echo "=============================================="
echo "DONE"
echo "=============================================="

echo ""
echo "Unzipped files:"
echo "  $UNZIP_DIR"

echo ""
echo "PLINK2 files:"
echo "  $OUT_DIR/chr1.pgen ... chr22.pgen"

echo ""
echo "Checking final status of all 22 chromosomes:"
MISSING=0
for chr in {1..22}; do
    if [[ -s "$OUT_DIR/chr${chr}.pgen" ]]; then
        echo "  chr${chr}: OK"
    else
        echo "  chr${chr}: MISSING"
        MISSING=1
    fi
done

if [[ "$MISSING" -eq 1 ]]; then
    echo ""
    echo "WARNING: one or more chromosomes are missing a .pgen file -- see above."
else
    echo ""
    echo "All chromosomes successfully processed."
fi