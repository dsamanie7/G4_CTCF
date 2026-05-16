#!/bin/bash
#SBATCH --account=x
#SBATCH --partition=x
#SBATCH --nodes=1
#SBATCH --cpus-per-task=50
#SBATCH --time=2-00:00:00
#SBATCH --mem=180G
#SBATCH --job-name=EV_UT_juicer_full
#SBATCH --output=/HIC_paper/juicer_pipeline/scripts/out/EV_UT_juicer_full.out
#SBATCH --error=/HIC_paper/juicer_pipeline/scripts/out/EV_UT_juicer_full.err

# choose working paths
OUT=/HIC_paper/juicer_pipeline/EV_UT
export OUT=/HIC_paper/juicer_pipeline/EV_UT
#mkdir -p "$OUT/fastq"

# 1)
# put FASTQ(.gz) files into $OUT/fastq (R1/R2 naming like *_R1.fastq.gz, *_R2.fastq.gz)
# NOTE: SKIPPED
# files=("$OUT"/fastq/*R[12]*fastq.gz)
# if [ ${#files[@]} -eq 0 ]; then
#     echo "Copying fastq.gz files..."
#     cp /HIC_paper/Shukla15_11.01.2025/EV_UT/EV_UT/* "$OUT/fastq/"
# fi

# 2)
# Grab the container
cd $OUT
# wget ftp://ftp-arimagenomics.sdsc.edu/pub/Juicer_pipeline_containers/juicer-1.6.sif
# curl ftp://ftp-arimagenomics.sdsc.edu/pub/Juicer_pipeline_containers/juicer-1.6.sif
# NOTE download didn't work, using singularity
module load singularity
# NOTE: Skipped
# if [ ! -f juicer-1.6.sif ]; then
#     echo "juicer-1.6.sif not found — pulling from Docker..."
#     singularity pull juicer-1.6.sif docker://arimaxiang/arima_juicer:1.6
# else
#     echo "juicer-1.6.sif already exists. Skipping download."
# fi

# -) Sanity check
# NOTE: SKIPPED
# singularity exec juicer-1.6.sif juicer.sh -h | head -n 20
# singularity exec -e \
#   -B "$OUT:/data" -B "$REF:/ref" -B "$(dirname "$RE_SITE"):/cuts" \
#   juicer-1.6.sif bash -c 'ls -lh /data/fastq'

# 3) Prepare reference assets
# - Reference FASTA + BWA index in $REF (files like hg38.fa plus hg38.fa.bwt, etc.).
# - chrom.sizes for your genome (e.g., hg38.chrom.sizes).
# - Arima restriction-site file for your genome (cut sites for GATC and GANTC), e.g. hg38_GATC_GANTC.txt. Arima provides them for human/mouse and explains the chemistry. 
export REF=/software/juicer/juicer/references
export CUT=/software/juicer/juicer/restriction_sites
GENOME_SIZE=${REF}/sizes.genome
REFERENCE=${REF}/allchrom.fa
RE_SITE=${CUT}/mm10_GATC_GANTC.txt

# Check if any directory starting with a, d, H, or s exists before deleting
# NOTE: Deleting is necesary for a clean run of the juicer thing
if compgen -G "$OUT/[adHs]*" > /dev/null; then
    echo "Deleting existing directories matching [adHs]* under $OUT ..."
    rm -rf "$OUT"/[adHs]*
else
    echo "No matching directories to delete under $OUT."
fi

# 4)
# Run singularity
export _JAVA_OPTIONS="-Xmx140g"
singularity exec -e \
  -B "$OUT:/data" -B "$REF:/ref" -B "$CUT:/cuts" \
  /HIC_paper/juicer_pipeline/EV_UT_sbatch/juicer-1.6.sif juicer.sh \
    -d /data \
    -D /opt/ \
    -p /ref/$(basename "$GENOME_SIZE") \
    -z /ref/$(basename "$REFERENCE") \
    -y /cuts/$(basename "$RE_SITE") \
    -t 50 \
  &> "$OUT/juicer.log"
