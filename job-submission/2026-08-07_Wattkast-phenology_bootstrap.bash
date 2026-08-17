#!/bin/bash
#SBATCH --job-name=Wattkast-bootstrap       
#SBATCH --output=Wattkast-bootstrap_%j.txt   
#SBATCH --ntasks=1                   
#SBATCH --time=08:00:00              
#SBATCH --partition=standard           
#SBATCH --mem=16G

Rscript /dartfs-hpc/rc/home/w/f0081kw/Wattkast-phenology/scripts/HPC-bootstrap.R
