#!/bin/bash
#SBATCH -A huber
#SBATCH -n 32
#SBATCH --mem=62000
#SBATCH -t 0-12:00:00           # runtime limit (D-HH:MM:SS)
#SBATCH -o /g/huber/users/mammen/proj/diagnFlow/knit.out
#SBATCH -e /g/huber/users/mammen/proj/diagnFlow/knit.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=mammen@embl.de

module load R/4.0.0-foss-2020a
cd /g/huber/users/mammen/proj/diagnFlow
R --slave --no-save --no-restore -e 'rmarkdown::render("data-raw/evaluate_cv/evaluate_cv.Rmd")'
