#!/miniconda3/envs/cross-mapping-binning-navi/bin/python
import pandas as pd
import numpy as np
import os
import shutil
from glob import glob
from subprocess import run, STDOUT
from joblib import Parallel, delayed

valid_fqgz_dir = '<working-dir>/bc_unmapped_reads'
assembly_dir = '<working-dir>/binchicken_co_assemble_to_bin'

assembly_fps = glob(os.path.join(assembly_dir, '*.fasta'))

assemblies = {os.path.basename(fp).replace(
    '.fasta', ''): fp for fp in assembly_fps}

print("Num of co_assemblies for binning this batch: " + str(len(assemblies)))

binchicken_suggestion_df_fp = '<working-dir>/round2_binchicken_coassemble_suggestion/coassemble/target/elusive_clusters.tsv'

binchicken_suggestion_df = pd.read_csv(binchicken_suggestion_df_fp, sep='\t')

binchicken_suggestion_df = binchicken_suggestion_df[[
    'coassembly', 'recover_samples']]

multi_binning_cmds = {}
for index, row in binchicken_suggestion_df.iterrows():
    sample = row['coassembly']
    recover_samples = row['recover_samples'].split(',')
    if sample in assemblies.keys():
        assembly_fp = assemblies[sample]
        # build fqgz fps
        fwd_fqgz_fps = []
        rev_fqgz_fps = []
        for recover_sample in recover_samples:
            fwd_fp = os.path.join(
                valid_fqgz_dir, recover_sample + '_1.fastq.gz')
            rev_fp = os.path.join(
                valid_fqgz_dir, recover_sample + '_2.fastq.gz')
            if os.path.exists(fwd_fp) and os.path.exists(rev_fp):
                fwd_fqgz_fps.append(fwd_fp)
                rev_fqgz_fps.append(rev_fp)
        # build metawrap cmd
        if len(fwd_fqgz_fps) == len(rev_fqgz_fps) and len(fwd_fqgz_fps) > 0:
            multi_binning_cmd = ["conda", "run", "-n", "cross-mapping-binning-navi", "cross_mapping_binning.py",
                                 "--assembly", assembly_fp,
                                 "--forward_reads"] + fwd_fqgz_fps + [
                "--reverse_reads"] + rev_fqgz_fps + [
                "--metabat2_env", "metabat2-2.18",
                "--semibin2_env", "semibin-2.1.0",
                "--vamb_env", "vamb-5.0.4",
                "--threads", "64",
                "--temp_dir", "under_outdir",
                "--output_dir", f"<working-dir>/binchicken_co_assemble_init_binning_outs/{sample}"
            ]
            multi_binning_cmds[sample] = multi_binning_cmd


def run_multi_binning_cmd(sample, cmd):
    with open(f"<working-dir>/binchicken_co_assemble_init_binning_outs/{sample}.log", 'w') as log_f:
        run_metawrap_binning = run(cmd, stdout=log_f, stderr=STDOUT)
    if run_metawrap_binning.returncode != 0:
        print(
            f"Error in binning for {sample}. Please check the corresponding log file.")


# now run the cmds in parallel
Parallel(n_jobs=7)(delayed(run_multi_binning_cmd)(sample, cmd)
                   for sample, cmd in multi_binning_cmds.items())
