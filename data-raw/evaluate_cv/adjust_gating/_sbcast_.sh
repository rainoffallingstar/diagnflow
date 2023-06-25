#!/bin/bash
#SBATCH -A huber
#SBATCH -c 32
#SBATCH --mem=124000
#SBATCH -t 0-02:00:00           # runtime limit (D-HH:MM:SS)
#SBATCH -o /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/cluster_reports/%j-qc_plots_mindens_transf.out
#SBATCH -e /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/cluster_reports/%j-qc_plots_mindens_transf.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=mammen@embl.de

#cd /g/huber/users/mammen/proj/diagnFlow/
cd $TMPDIR
tar -cf /g/huber/users/mammen/proj/diagnFlow/renv.tar /g/huber/users/mammen/proj/diagnFlow/renv
sbcast /g/huber/users/mammen/proj/diagnFlow/renv.tar $TMPDIR/renv.tar
srun -n ${SLURM_JOB_NUM_NODES} --ntasks-per-node=1 "tar -xf $TMPDIR/renv.tar -C $TMPDIR/"
rm -rf /g/huber/users/mammen/proj/diagnFlow/renv.tar

tree -a -L 2

tar -cf /g/huber/users/mammen/proj/diagnFlow/R.tar /g/huber/users/mammen/proj/diagnFlow/R
sbcast /g/huber/users/mammen/proj/diagnFlow/R.tar $TMPDIR/R.tar
srun -n ${SLURM_JOB_NUM_NODES} --ntasks-per-node=1 "tar -xf $TMPDIR/R.tar -C $TMPDIR/"
rm -rf /g/huber/users/mammen/proj/diagnFlow/R.tar

sbcast /g/huber/users/mammen/proj/diagnFlow/renv.lock $TMPDIR/renv.lock
sbcast /g/huber/users/mammen/proj/diagnFlow/.Rprofile $TMPDIR/.Rprofile

sbcast /g/huber/users/mammen/proj/diagnFlow/data-raw/fcs_dlbclYN.RDS $TMPDIR/fcs_dlbclYN.RDS
sbcast /g/huber/users/mammen/proj/diagnFlow/data-raw/fcs_lymYN.RDS $TMPDIR/fcs_lymYN.RDS
sbcast /g/huber/users/mammen/proj/diagnFlow/data-raw/fcs_metadataYN.RDS $TMPDIR/fcs_metadataYN.RDS
sbcast /g/huber/users/mammen/proj/diagnFlow/data-raw/fcs_metatest.RDS $TMPDIR/fcs_metatest.RDS
sbcast /g/huber/users/mammen/proj/diagnFlow/data-raw/fcs_test.RDS $TMPDIR/fcs_test.RDS

mkdir -p $TMPDIR/evaluate_cv/qc_plots
tar -cf /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/pipelines.tar /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/pipelines
sbcast /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/pipelines.tar $TMPDIR/evaluate_cv/pipelines.tar
srun -n ${SLURM_JOB_NUM_NODES} --ntasks-per-node=1 "tar -xf $TMPDIR/evaluate_cv/pipelines.tar -C $TMPDIR/evaluate_cv/"
rm -rf /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/pipelines.tar

cd $TMPDIR
tree -a -L 2
module load R/4.0.0-foss-2020a
module load FFmpeg
R --slave --no-save --no-restore -e 'rmarkdown::render("evaluate_cv/qc_plots_mindens_transf.Rmd")'

sgather $TMPDIR/evaluate_cv/qc_plots_mindens_transf.html /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/qc_plots_mindens_transf.html

srun -n ${SLURM_JOB_NUM_NODES} --ntasks-per-node=1 "tar -cf $TMPDIR/evaluate_cv/qc_plots.tar -C $TMPDIR/evaluate_cv/qc_plots"
sgather $TMPDIR/evaluate_cv/qc_plots.tar /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/qc_plots_mindens_transf.tar
tar -xf /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/qc_plots_mindens_transf.tar /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/qc_plots/
rm -rf /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/qc_plots_mindens_transf.tar
