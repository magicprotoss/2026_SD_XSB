#!/bin/bash

cd <working-dir>

conda activate megahit-1.2.9

mkdir -p megahit_outdirs megahit_outs

parallel -j 6 '
    fwd="{}"
    sample_id="$(basename "$fwd" _1.fastq.gz)"
    rev="${fwd%_1.fastq.gz}_2.fastq.gz"
    megahit_outdir="megahit_outdirs/${sample_id}"
    ulimit -n 10000
    megahit \
        -1 "${fwd}" \
        -2 "${rev}" \
        --num-cpu-threads 128 \
        --presets "meta-large" \
        --memory 0.95 \
        --out-dir ${megahit_outdir}
    mv ${megahit_outdir}/final.contigs.fa megahit_outs/${sample_id}.fasta
    mv ${megahit_outdir}/log megahit_outs/${sample_id}.log
    rm -rf ${megahit_outdir}
' ::: <valid_dir>/*_1.fastq.gz