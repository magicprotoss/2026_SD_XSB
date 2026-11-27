#!/bin/bash

tail -n +2 exclude_mq_mags_low_cov.tsv | awk '{print $1}' | while read mag; do
    rm -v "dereplicated_genomes/${mag}.fa"
done

conda activate binchicken-0.13.5

ulimit -n 10000

binchicken coassemble \
    --forward $(ls -1 <working-dir>/1.valid/*_1.fastq.gz | sort -V) \
    --reverse $(ls -1 <working-dir>/1.valid/*_2.fastq.gz | sort -V) \
    --genomes dereplicated_genomes/*.fa \
    --assemble-unmapped \
    --kmer-precluster always \
    --num-coassembly-samples 2 \
    --max-coassembly-samples 4 \
    --max-recovery-samples 20 \
    --max-coassembly-size 9999 \
    --output round2_binchicken_coassemble_suggestion \
    --cores 256