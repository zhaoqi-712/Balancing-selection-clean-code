#!/bin/bash
# Tiny job: does a compute node reach NCBI and EBI? (the pipeline downloads assemblies itself)
#SBATCH --job-name=balsel_netcheck
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
hostname
echo -n "NCBI datasets API: "; curl -s -o /dev/null -w "%{http_code}\n" --max-time 30 https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCF_000002655.1/dataset_report
echo -n "EBI FTP: ";            curl -s -o /dev/null -w "%{http_code}\n" --max-time 30 https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/
