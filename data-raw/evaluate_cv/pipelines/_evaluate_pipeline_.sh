#!/bin/bash
#SBATCH -A huber
#SBATCH -c 32
#SBATCH --mem=186000
#SBATCH -t 0-02:00:00           # runtime limit (D-HH:MM:SS)
#SBATCH -o /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/pipelines/----cluster_reports----/%j-full_5ede5034.out
#SBATCH -e /g/huber/users/mammen/proj/diagnFlow/data-raw/evaluate_cv/pipelines/----cluster_reports----/%j-full_5ede5034.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=mammen@embl.de


module load R/4.2.0-foss-2021b # load R/4.0.0-foss-2020a
R --version
module load Pandoc
pandoc --version
cd /g/huber/users/mammen/proj/diagnFlow/
R --slave --no-save --no-restore -e 'rmarkdown::render("data-raw/evaluate_cv/pipelines/full_5ede5034.Rmd")'
