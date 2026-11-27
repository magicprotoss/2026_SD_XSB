#!/miniconda3/envs/qiime2-amplicon-2024.5/bin/python
import pandas as pd
import numpy as np
import os
import shutil
from glob import glob
from subprocess import run, STDOUT
from joblib import Parallel, delayed

valid_fqgz_dir = '<working-dir>/1.valid'
assembly_dir = '<working-dir>/megahit_outs'

assembly_fps = glob(os.path.join(assembly_dir, '*.fasta'))

assemblies = {os.path.basename(fp).replace(
    '.fasta', ''): fp for fp in assembly_fps}
    


# print(assemblies)

binchicken_suggestion_df_fp = '<working-dir>/binchicken_suggestion/coassemble/target/elusive_clusters.tsv'

binchicken_suggestion_df = pd.read_csv(binchicken_suggestion_df_fp, sep='\t')

binchicken_suggestion_df = binchicken_suggestion_df[[
    'samples', 'recover_samples']]

multi_binning_cmds = {}
for index, row in binchicken_suggestion_df.iterrows():
    sample = row['samples']
    recover_samples = row['recover_samples'].split(',')
    if sample in assemblies.keys():
        assembly_fp = assemblies[sample]
        # build fqgz fps
        fqgz_fps = []
        for recover_sample in recover_samples:
            fwd_fp = os.path.join(
                valid_fqgz_dir, recover_sample + '_1.fastq.gz')
            rev_fp = os.path.join(
                valid_fqgz_dir, recover_sample + '_2.fastq.gz')
            if os.path.exists(fwd_fp) and os.path.exists(rev_fp):
                fqgz_fps.append(fwd_fp)
                fqgz_fps.append(rev_fp)
        # build metawrap cmd
        if len(fqgz_fps) > 0:
            multi_binning_cmd = ["conda", "run", "-n", "metawrap-mg-1.3.2", "/miniconda3/envs/metawrap-mg-1.3.2/bin/metawrap_binning_bwa_men2_fastq_gz_in_add_semibin2_2_1_0_rm_bam.sh",
                                 "-o", f"<working-dir>/init_binning_outs/{sample}",
                                 "-t", "64", "-a", assembly_fp,
                                 "--metabat2", "--concoct"] + fqgz_fps
            multi_binning_cmds[sample] = multi_binning_cmd


def run_multi_binning_cmd(sample, cmd):
    with open(f"<working-dir>/init_binning_outs/{sample}.log", 'w') as log_f:
        run_metawrap_binning = run(cmd, stdout=log_f, stderr=STDOUT)
    if run_metawrap_binning.returncode != 0:
        print(
            f"Error in binning for {sample}. Please check the corresponding log file.")


# now run the cmds in parallel
Parallel(n_jobs=7)(delayed(run_multi_binning_cmd)(sample, cmd)
                   for sample, cmd in multi_binning_cmds.items())
