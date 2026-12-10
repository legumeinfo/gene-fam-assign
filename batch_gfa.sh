#!/bin/bash
#SBATCH --account=legume_project
#SBATCH --time=24:00:00   # walltime limit (HH:MM:SS)
#SBATCH --nodes=1   # number of nodes
#SBATCH --ntasks-per-node=48
#SBATCH --partition=ceres    # standard node(s)
#SBATCH --job-name="gfa"
#SBATCH --mail-user=XXX # email address
#SBATCH --mail-type=BEGIN
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL

set -o errexit
set -o nounset
set -o xtrace

date   # print timestamp

# If using conda environment for dependencies:
ml miniconda
source activate gene-fam-assign 

PATH=$PWD/bin:$PATH

gfa.sh -l data/lis.protein_files -c config/gfa.conf -t legume.fam3.VLMQ

date   # print timestamp

