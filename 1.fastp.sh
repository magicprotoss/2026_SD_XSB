#!/bin/bash

cd <nas-dir>

conda activate fastp-1.0.1

mkdir -p ETC.QC/valid ETC.QC/PE150

cd <data-delivery-dir>

parallel -j 7 '
  fwd="{}"
  sample_id="$(basename "$fwd" .R1.raw.fastq.gz)"
  rev="${fwd%.R1.raw.fastq.gz}.R2.raw.fastq.gz"
  fastp \
    -i "$fwd" \
    -I "$rev" \
    -o "../1.valid/${sample_id}_1.fastq.gz" \
    -O "../1.valid/${sample_id}_2.fastq.gz" \
    -h "../ETC.QC/valid/${sample_id}.html" \
    -j "../ETC.QC/valid/${sample_id}.json" \
    -R "$sample_id" \
    --thread 8 \
    --compression 9 \
    --n_base_limit 3 \
    --cut_right \
    --cut_right_window_size 4 \
    --cut_right_mean_quality 20 \
    --length_required 50 \
    --length_limit 150 \
    --average_qual 20
' ::: rawdata/*.R1.raw.fastq.gz

cd ..

conda run -n multiqc-1.30 multiqc --interactive ETC.QC/valid/ -o ETC.QC/valid/

# now prep a valid PE150 set for singlem

parallel -j 7 '
  fwd="{}"
  sample_id="$(basename "$fwd" _1.fastq.gz)"
  rev="${fwd%_1.fastq.gz}_2.fastq.gz"
  fastp \
    -i "$fwd" \
    -I "$rev" \
    -o "<singlem-inputdir>/${sample_id}_1.fastq.gz" \
    -O "<singlem-inputdir>/${sample_id}_2.fastq.gz" \
    -h "ETC.QC/PE150/${sample_id}.html" \
    -j "ETC.QC/PE150/${sample_id}.json" \
    -R "$sample_id" \
    --thread 8 \
    --compression 7 \
    --n_base_limit 3 \
    --length_required 150 \
    --length_limit 150 \
    --average_qual 20
' ::: 1.valid/*_1.fastq.gz