# refine

conda activate metawrap-mg-1.3.2

mkdir binchicken_co_assemble_refine_outs

ulimit -n 10000

parallel -j 12 \
    'sample_id=$(basename {}) && \
    metawrap bin_refinement \
        -o <working-dir>/binchicken_co_assemble_refine_outs/${sample_id} \
        -t 32 \
        -m 1024 \
        -A {}/metabat2_bins/ \
        -B {}/semibin2_bins/ \
        -C {}/vamb_bins/ \
        -c 50 -x 10 &> <working-dir>/binchicken_co_assemble_refine_outs/${sample_id}.log' \
    ::: $(ls -d <working-dir>/binchicken_co_assemble_init_binning_outs/* | grep -v ".log")
    
################################################################################
# drep 
mkdir drep_in

for coa in $(ls <working-dir>/binchicken_co_assemble_refine_outs/ | grep -v ".log"); do
    for bin in <working-dir>/binchicken_co_assemble_refine_outs/${coa}/metawrap_50_10_bins/*.fa; do
        cp $bin drep_in/${coa}.$(basename $bin)
    done
done

cp <working-dir>/95ani_genomes_92samples/dereplicated_genomes/*.fa drep_in/

ulimit -n 10000

conda run -n drep-3.6.2 dRep dereplicate \
    <working-dir>/95ani_genomes_round2_bc_auto_coa \
    --genomes drep_in/*.fa \
    --processors 64 \
    --S_ani 0.95 \
    --cov_thresh 0.30