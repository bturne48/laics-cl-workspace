#!/bin/bash
#SBATCH --job-name=laicsmice
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G

source $(conda info --base)/etc/profile.d/conda.sh
conda activate /usr/local/usrapps/guerrerolab/baturne5


python src/param.py \
  --mode smc \
  --config SMC_input/parameters_mosq.yaml \
  --demes SMC_input/demes_mosq.yaml



# RUN=/share/guerrerolab/baturne5/laics_output/real/parameters_mice_20261203_102934_532395

# # python tools/mean_tmrca_windows_by_population.py \
# #   "$RUN" \
# #   --window-size 10000 \
# #   --cores "$SLURM_CPUS_PER_TASK" \
# #   --arrangements-config "$RUN/demes_mice/task_0000/parameters.yaml" \
# #   --plot "$RUN/mean_pairwise_tmrca_by_population_and_arrangement_10kb.svg" \
# #   > "$RUN/mean_pairwise_tmrca_by_population_and_arrangement_10kb.csv"



# python tools/plot_whole_inversion_replicate_distributions.py \
#   "$RUN" \
#   --arrangements-config "$RUN/demes_mice/task_0000/parameters.yaml" \
#   --mutation-rate 5e-9 \
#   --cores "$SLURM_CPUS_PER_TASK" \
#   --empirical pender 0.007026538278 0.003411797943 0.013474286886 \
#   --empirical saturna 0.004380047890 0.003131855008 0.013444358339 \
#   --plot "$RUN/whole_inversion_replicate_distributions.svg" \
#   --summary "$RUN/whole_inversion_replicate_summary.csv" \
#   > "$RUN/whole_inversion_replicate_statistics.csv"