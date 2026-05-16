#!/bin/bash

#SBATCH --account=x
#SBATCH --partition=x
#SBATCH --nodes=1
#SBATCH --ntasks=48
#SBATCH --time=42:00:00
#SBATCH --job-name=EV_UT_fithic
#SBATCH --output=/48.HIC_paper/scripts/EV_UT_fithic_PBS.out
#SBATCH --error=/48.HIC_paper/scripts/EV_UT_fithic_PBS.err

cd /48.HIC_paper/


source /software/miniconda3/4.12.0/etc/profile.d/conda.sh

conda activate /miniconda3/envs/ngs_ana


norm=NONE

mm10_sizes_file=/Bioinformatics/mouse/mm10/rsem/chrNameLength.txt

hic_ana=/48.HIC_paper/fithic_juicer_EV_UT

mkdir -p $hic_ana

cp /48.HIC_paper/juicer_pipeline/EV_UT/aligned/inter_30.hic $hic_ana

cd $hic_ana 

mkdir -p $hic_ana/fithic_output_bias_iced
mkdir -p $hic_ana/fithic_filtered_results
mkdir -p $hic_ana/fichic_output_unbias
mkdir -p $hic_ana/fithic_filtered_results_unbias
mkdir -p $hic_ana/interaction_inputs
mkdir -p $hic_ana/fragments
mkdir -p $hic_ana/bias_input

### Part1. createFitHiCContacts ###

for chr in {1..19} X Y; do
    python /software/fithic/fithic/utils/createFitHiCContacts-hic.py \
        --HiCFile ./inter_30.hic  \
        --CHR1 $chr \
        --CHR2 $chr \
        --resolution 10000 \
        --datatype observed \
        --Norm $norm \
        --outFile ./interaction_inputs/inter_30.norm_${norm}.chr${chr}
    done

### Concatenate the interactions

for chr in {1..19} X Y; do
cat ./interaction_inputs/inter_30.norm_${norm}.chr${chr}.gz >> ./interaction_inputs/all_chrom.gz
done

gzip /48.HIC_paper/fithic_juicer_ZF4_Aux/iced/10000/fithic_bias_10kb.txt


### Part2. Get the genome fragments ###

python /software/fithic/fithic/utils/createFitHiCFragments-fixedsize.py \
    --chrLens $mm10_sizes_file \
    --outFile ./fragments/mm10_fsizes.binary \
    --resolution 10000


### Part3. Get the ice bias ###

source /software/miniconda3/4.12.0/etc/profile.d/conda.sh
conda activate /software/conda_environments/HiCLift

### Run HiCLift 
### HiCLift--input <hicfile> --input-format hic --output-format pairs --out-pre <prefix>


cd /48.HIC_paper/fithic_juicer_EV_UT

mkdir /48.HIC_paper/fithic_juicer_EV_UT/hiclift_test/

HiCLift --input inter_30.hic \
 --input-format juicer \
 --output-format pairs \
 --in-assembly mm10 \
 --out-assembly mm10 \
 --out-chromsizes /Bioinformatics/mouse/mm10/rsem/chrNameLength.txt \
 --out-pre /48.HIC_paper/fithic_juicer_EV_UT/hiclift_test/hiclift_test


cd /48.HIC_paper/fithic_juicer_EV_UT/hiclift_test/

gunzip hiclift_test.pairs.gz

grep -v "^#" hiclift_test.pairs |awk -v OFS='\t' '{print $1,$2,$3,$6,$4,$5,$7}' > valid_hiclift_test.pairs

cd  /48.HIC_paper/fithic_juicer_EV_UT/hiclift_test/

### build the matrix

source /software/miniconda3/4.12.0/etc/profile.d/conda.sh
conda activate hic_pro

/software/conda_environments/hic_pro/HiC-Pro_3.1.0/scripts/build_matrix --binsize 10000 --chrsizes /Bioinformatics/mouse/mm10/rsem/chrNameLength.txt --ifile /48.HIC_paper/fithic_juicer_EV_UT/hiclift_test/valid_hiclift_test.pairs --oprefix /48.HIC_paper/fithic_juicer_EV_UT/hiclift_test/valid_hiclift_test_matrix --matrix-format upper


### Run ICE

cd  /48.HIC_paper/fithic_juicer_EV_UT

mkdir -p /48.HIC_paper/fithic_juicer_EV_UT/iced
mkdir -p /48.HIC_paper/fithic_juicer_EV_UT/iced/10000

ice \
  --results_filename /48.HIC_paper/fithic_juicer_EV_UT/iced/10000/test_10000_iced.matrix \
  --filter_low_counts_perc 0.02 \
  --filter_high_counts_perc 0 \
  --max_iter 250 \
  --eps 0.1 \
  --remove-all-zeros-loci \
  --output-bias 1 \
  --base 0 \
 /48.HIC_paper/fithic_juicer_EV_UT/hiclift_test/valid_hiclift_test_matrix.matrix



### reshape the test_10000_iced.matrix.biases file so that it has the same format that fithic requieres 

python - <<'PY'
import gzip

# --- EDIT THESE PATHS ---
BED = "/48.HIC_paper/fithic_juicer_EV_UT/hiclift_test/valid_hiclift_test_matrix_abs.bed"
BIASES = "/48.HIC_paper/fithic_juicer_EV_UT/iced/10000/test_10000_iced.matrix.biases"
OUT = "/48.HIC_paper/fithic_juicer_EV_UT/iced/10000/fithic_bias_10kb.txt"

# helper for gz or plain
def fopen(p): return gzip.open(p,"rt") if p.endswith(".gz") else open(p,"r")

# read bias list
with fopen(BIASES) as f:
    biases = [float(x.strip()) for x in f if x.strip()]

# merge BED + biases
with fopen(BED) as bed, open(OUT,"w") as out:
    idx = 0
    for line in bed:
        if not line.strip():
            continue
        chrom, start, end, *_ = line.strip().split("\t")
        mid = (int(start) + int(end)) // 2
        bias = biases[idx] if idx < len(biases) else -1.0
        out.write(f"{chrom}\t{mid}\t{bias:.6g}\n")
        idx += 1

print(f"✅ Wrote merged bias file: {OUT}")
print(f"Total bins written: {idx}")
PY


### Part4. Run fithic ###

source /software/miniconda3/4.12.0/etc/profile.d/conda.sh

conda activate /miniconda3/envs/ngs_ana

norm=NONE

mm10_sizes_file=/Bioinformatics/mouse/mm10/rsem/chrNameLength.txt

hic_ana=/48.HIC_paper/fithic_juicer_EV_UT

mkdir -p $hic_ana

cp /48.HIC_paper/juicer_pipeline/EV_UT/aligned/inter_30.hic $hic_ana

cd $hic_ana 


cd /48.HIC_paper/


source /software/miniconda3/4.12.0/etc/profile.d/conda.sh

conda activate /miniconda3/envs/ngs_ana


norm=NONE

mm10_sizes_file=/Bioinformatics/mouse/mm10/rsem/chrNameLength.txt

hic_ana=/48.HIC_paper/fithic_juicer_EV_UT

cp /48.HIC_paper/juicer_pipeline/EV_UT/aligned/inter_30.hic $hic_ana

cd $hic_ana 

# Run FitHiC
    fithic \
      -i ./interaction_inputs/all_chrom.gz \
      -f ./fragments/mm10_fsizes.binary \
      -r 10000 \
      -L 20000 \
      -U 5000000 \
      -l iced_all_chrom_UL \
      -o ./fithic_output_bias_iced \
      -t /48.HIC_paper/fithic_juicer_EV_UT/iced/10000/fithic_bias_10kb.txt.gz \
      -x intraOnly



### Part5. Get the significant interactions (based on qvalue) ###

    echo chr$chr
    zcat ./fithic_output_bias_iced/iced_all_chrom_UL.spline_pass1.res10000.significances.txt.gz \
    | awk '{if($7 <= 0.001){print $_}}' \
    > ./fithic_filtered_results/iced_all_chrom_UL_significant_interactions_all_chroms_together_padjust_001.tsv

# # reformat to BED-like structures.
awk -v OFS="\t" '{print $1,$2-5000,$2+5000"\n"$3,$4-5000,$4+5000}' ./fithic_filtered_results/iced_all_chrom_UL_significant_interactions_all_chroms_together_padjust_001.tsv \
  | uniq \
  | sort -k1,1 -k2,2n \
  | uniq \
  > ./fithic_filtered_results/iced_all_chrom_UL_significant_interactions_all_chroms_together_padjust_all_windows_001.bed

# Reformat to keep side-to-side top interactions:
awk -v OFS="\t" '{print $1,$2-5000,$2+5000,$3,$4-5000,$4+5000}' ./fithic_filtered_results/iced_all_chrom_UL_significant_interactions_all_chroms_together_padjust_001.tsv \
  > ./fithic_filtered_results/iced_all_chrom_UL_significant_interactions_all_chroms_together_padjust_side_to_side_001.bed

