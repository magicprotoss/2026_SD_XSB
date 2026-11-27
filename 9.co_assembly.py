#!/miniconda3/envs/qiime2-amplicon-2024.5/bin/python

import pandas as pd
import numpy as np
import os
import shutil
from glob import glob
from subprocess import run, STDOUT
from joblib import Parallel, delayed

co_assemble_info_fp = '<working-dir>/round2_binchicken_coassemble_suggestion/coassemble/summary.tsv'
co_assemble_info = pd.read_csv(co_assemble_info_fp, sep='\t')
co_assemble_info.set_index('coassembly', inplace=True)
co_assemblies = co_assemble_info['samples'].to_dict()
co_assemblies

co_assemble_cmds = {}

for key, value in co_assemblies.items():
    cmd = ["conda", "run", "-n", "megahit-1.2.9", "megahit"]
    input_1 = ["<working-dir>/round2_binchicken_coassemble_suggestion/coassemble/mapping/" +
               x.strip() + "_unmapped.1.fq.gz" for x in value.split(',')]
    input_2 = ["<working-dir>/round2_binchicken_coassemble_suggestion/coassemble/mapping/" +
               x.strip() + "_unmapped.2.fq.gz" for x in value.split(',')]
    cmd.extend(["-1", ",".join(input_1), "-2", ",".join(input_2)])
    cmd.extend(["--num-cpu-threads",  "128", "--min-count", "2", "--presets", "meta-large", "--memory", "0.95",
               "--out-dir", f'<working-dir>/bc_co_assemble_outdirs/{key}'])
    print(f"Co-assembly command for {key}: {' '.join(cmd)}")
    co_assemble_cmds[key] = cmd


def run_multi_co_assemble_cmd(sample, cmd):
    run_megahit = run(cmd)
    if run_megahit.returncode != 0:
        print(
            f"Error in co-assembly for {sample}.")
    shutil.move(f"<working-dir>/bc_co_assemble_outdirs/{sample}/final.contigs.fa",
                f"<working-dir>/bc_co_assemble_outs/{sample}.fasta")
    shutil.move(f"<working-dir>/bc_co_assemble_outdirs/{sample}/log",
                f"<working-dir>/bc_co_assemble_outs/{sample}.log")
    print(f"Co-assembly for {sample} completed and contigs moved.")
    shutil.rmtree(
        f"<working-dir>/bc_co_assemble_outdirs/{sample}")
    print(f"Temporary files for {sample} cleaned up.")


# now run the cmds in parallel
Parallel(n_jobs=4)(delayed(run_multi_co_assemble_cmd)(sample, cmd)
                   for sample, cmd in co_assemble_cmds.items())
