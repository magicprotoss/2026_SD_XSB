#!/bin/bash

conda activate binchicken-0.13.5

binchicken single \
    --forward $(ls <working-dir>/1.valid/*_1.fastq.gz | sort -V) \
    --reverse $(ls <working-dir>/1.valid/*_2.fastq.gz | sort -V) \
    --max-recovery-samples 20 \
    --output <working-dir>/binchicken_suggestion \
    --cores 256
    
conda deactivate