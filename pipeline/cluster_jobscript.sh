#!/bin/bash
# properties = {properties}
source /home/groups/cgawad/miniconda3/etc/profile.d/conda.sh
conda activate update_scan2
export PATH=$HOME/bin_scan2:$PATH
{exec_job}
