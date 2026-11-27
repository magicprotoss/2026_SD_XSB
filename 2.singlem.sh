#!/bin/bash

conda activate singlem-0.19.0

export SINGLEM_METAPACKAGE_PATH="/mnt/singlem-db"

singlem pipe --forward $(ls *_1.fastq.gz | sort -V) \
    --reverse $(ls *_2.fastq.gz | sort -V) \
    --taxonomic-profile <working-dir>/2.singlem/taxonomy.tsv \
    --otu-table <working-dir>/2.singlem/otutab_long.txt \
    --threads 56 \
    --force
    
singlem microbial_fraction \
    --forward $(ls *_1.fastq.gz | sort -V) \
    --reverse $(ls *_2.fastq.gz | sort -V) \
    --input-profile <working-dir>/2.singlem/taxonomy.tsv \
    --output-tsv <working-dir>/2.singlem/prokaryotic_fraction.tsv
    
cd <working-dir>/2.singlem
    
for level in phylum class order family genus species; do
    singlem summarise --input-taxonomic-profiles taxonomy.tsv \
        --output-species-by-site-relative-abundance collapsed_otutab_${level}.tsv \
        --output-species-by-site-level $level
done

# clusert OTU table to remove seqencing noise
singlem summarise --input-otu-tables otutab_long.txt --cluster \
    --output-otu-table clustered.otutab.txt
singlem summarise --input-otu-tables otutab_long.txt --cluster \
    --clustered-output-otu-table clustered_with_details.otutab.txt
    
# exract individual markers
singlem summarise --input-otu-table clustered.otutab.txt --unifrac-by-otu \
    clustered.otutab.per.spkg