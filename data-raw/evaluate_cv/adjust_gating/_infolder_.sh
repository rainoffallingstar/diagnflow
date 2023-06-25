#!/bin/bash
#SBATCH -A huber
#SBATCH -c 8
#SBATCH --mem=186000
#SBATCH -t 0-05:00:00           # runtime limit (D-HH:MM:SS)
#SBATCH -o /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/adjust_gating/----cluster_reports----/%j-full_dad6e9fd.out
#SBATCH -e /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/adjust_gating/----cluster_reports----/%j-full_dad6e9fd.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=mammen@embl.de

module load R/4.2.0-foss-2021b # load R/4.0.0-foss-2020a
R --version
module load Pandoc
pandoc --version
module load FFmpeg
cd /g/huber/users/mammen/proj/diagnFlow/
R --slave --no-save --no-restore -e 'rmarkdown::render("data-raw/evaluate_cv/adjust_gating/full_dad6e9fd.Rmd")'
