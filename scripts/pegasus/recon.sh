#!/usr/bin/env bash
# Print the cluster facts needed to plan the phase 2 run. Light commands only (login node safe).
set -uo pipefail
echo "== host / date";            hostname; date -Is
echo "== OS";                     cat /etc/os-release 2>/dev/null | head -3; uname -r
echo "== SLURM partitions";       sinfo -s 2>&1
echo "== partition limits";       scontrol show partition 2>&1 | grep -E "PartitionName|MaxTime|DefMemPerCPU|MaxMemPerNode|DefaultTime|State=" | paste - - - - - 2>/dev/null | head -40
echo "== node sizes (cpus, mem MB) per partition"; sinfo -o "%P %c %m %D %N" 2>&1 | head -40
echo "== my associations";       sacctmgr -n show assoc user="$USER" format=account%30,partition%20,qos%40 2>&1 | head -20
echo "== disk";                   df -h /scratch/martinlab "$HOME" /CCAS/home/"$USER" 2>&1 | sort -u
echo "== lustre quota (if any)";  lfs quota -hu "$USER" /scratch 2>&1 | head -5
echo "== scratch purge policy (motd)"; grep -i -E "purge|scratch|delete" /etc/motd 2>/dev/null | head -10
echo "== micromamba";             ls -la /CCAS/home/"$USER"/micromamba 2>&1 | head -20; command -v micromamba; ls -la "$HOME/.local/bin" "$HOME/bin" 2>/dev/null | grep -i mamba
echo "== existing envs";          ls /CCAS/home/"$USER"/micromamba/envs 2>&1
echo "== modules (java, python)"; (module avail 2>&1 | grep -i -E "java|jdk|python" | head -20) || true
echo "== test dir";               ls -la /scratch/martinlab/zhaoqi/balancing_selection/test 2>&1 | head -20
echo "== outbound https from login node"; curl -s -o /dev/null -w "%{http_code}\n" --max-time 20 https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCF_000002655.1/dataset_report; curl -s -o /dev/null -w "%{http_code}\n" --max-time 20 https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/
