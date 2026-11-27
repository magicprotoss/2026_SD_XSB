#!/bin/bash

conda activate gtdbtk-2.4.1
export GTDBTK_DATA_PATH="/mnt/gtdbtk-db"
gtdbtk classify_wf \
    --genome_dir dereplicated_genomes \
    --out_dir gtdbtk_out \
    --extension fa \
    --skip_ani_screen \
    --prefix tax \
    --cpus 64 \
    --pplacer_cpus 64
conda deactivate

conda activate coverm-0.7.0
coverm genome \
    --read1 $(ls ../../reads/*_1.fastq) \
    --read2 $(ls ../../reads/*_2.fastq) \
    --genome-fasta-directory dereplicated_genomes \
    -x fa -t 128 \
    --min-read-aligned-percent 50 \
    --min-read-percent-identity 95 \
    --min-covered-fraction 0 \
    -m relative_abundance tpm rpkm count \
    -o coverm_quant_bins_relative_abundance_tpm_rpkm_count.tsv
conda deactivate

conda activate gtdbtk-2.4.1

export GTDBTK_DATA_PATH="/mnt/gtdbtk-db/"

gtdbtk identify \
    --genome_dir dereplicated_genomes \
    --out_dir identify_output \
    --extension fa \
    --cpus 32
    
gtdbtk align \
    --identify_dir identify_output \
    --out_dir align_output \
    --cpus 32 \
    --skip_gtdb_refs

gunzip align_output/align/gtdbtk.bac120.user_msa.fasta.gz
gunzip align_output/align/gtdbtk.ar53.user_msa.fasta.gz

conda deactivate

conda activate qiime2-amplicon-2024.5

mkdir iqtree_arc && cd iqtree_arc

ln -s ../align_output/align/gtdbtk.ar53.user_msa.fasta .

iqtree \
    -s gtdbtk.ar53.user_msa.fasta \
    --mem 512G \
    -T 32 \
    -alrt 1000 \
    --ufboot 1000 \
    -m MFP
    
cd ..
    
mkdir iqtree_bac && cd iqtree_bac
    
ln -s ../align_output/align/gtdbtk.bac120.user_msa.fasta .

iqtree \
    -s gtdbtk.bac120.user_msa.fasta \
    --mem 512G \
    -T 32 \
    -alrt 1000 \
    --ufboot 1000 \
    -m MFP
    
conda deactivate