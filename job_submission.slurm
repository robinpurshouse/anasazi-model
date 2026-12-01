#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --mem=2G
#SBATCH --job-name=anasazi_model
#SBATCH --output=anasazi_output
#SBATCH --time=00:15:00

module load RepastHPC/2.3.1-foss-2025b

make -j4
mpirun -n 1 --bind-to none ./bin/main.exe ./props/config.props ./props/model.props
