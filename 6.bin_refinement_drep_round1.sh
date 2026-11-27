#!/bin/bash

mkdir -p refined to_refine

conda activate metawrap-mg-1.3.2

ulimit -n 10000

parallel -j 7 \
    'sample_id=$(basename {}) && \
    metawrap bin_refinement \
        -o <working-dir>/refined/${sample_id} \
        -t 32 \
        -m 1024 \
        -A {}/metabat2_bins/ \
        -B {}/semibin2_bins/ \
        -C {}/concoct_bins/ \
        -c 50 -x 10 &> <working-dir>/refined/${sample_id}.log' \
    ::: $(ls -d <working-dir>/init_binning_outs/* | grep -v ".log")
    
conda deactivate
    
for sample in $(ls <working-dir>/refined/ | grep -v "log"); do
    for mag in <working-dir>/refined/${sample}/metawrap_50_10_bins/*.fa; do
        cp $mag <working-dir>/drep_in/"sample."${sample}"."$(basename $mag)
    done
done

ulimit -n 10000

conda run -n drep-3.6.2 dRep dereplicate \
    <working-dir>/95ani_genomes_92samples \
    --genomes <working-dir>/drep_in/*.fa \
    --processors 64 \
    --S_ani 0.95 \
    --cov_thresh 0.30
    
conda deactivate

cd 95ani_genomes_92samples
    
conda activate checkm2-1.1.0

checkm2 predict --threads 128 --input dereplicated_genomes --output-directory checkm2_out -x fa

conda deactivate

conda activate coverm-0.7.0

coverm genome \
    --read1 $(ls <working-dir>/1.valid/*_1.fastq.gz | sort -V) \
    --read2 $(ls <working-dir>/1.valid/*_2.fastq.gz | sort -V) \
    --genome-fasta-directory dereplicated_genomes \
    -x fa -t 256 \
    --min-read-aligned-percent 50 \
    --min-read-percent-identity 95 \
    --min-covered-fraction 0 \
    -m relative_abundance tpm rpkm count mean trimmed_mean reads_per_base \
    -o coverm_quant_bins_relative_abundance_tpm_rpkm_count_mean_trimmed_mean_reads_per_base.tsv
    
conda deactivate