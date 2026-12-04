#!/bin/bash
set -euo pipefail

# Define scripts and required tools
declare -A SCRIPTS_TOOLS=(
  [fastqc_screening.sh]="fastqc"
  [trim_samples.sh]="cutadapt"
  [dedup_and_rRNA.sh]="bbduk.sh clumpify.sh repair.sh"
  [rRNA.sh]="bbduk.sh sortmerna"
  [reads_assemble.sh]="megahit metaspades.py seqkit repair.sh"
  [viral_ID_palmscan.sh]="palmscan2 transeq seqkit python pandas numpy tensorflow"
  [viral_ID_virsorter.sh]="virsorter seqkit python pandas numpy"
  [viral_ID_vibrant.sh]="VIBRANT_run.py seqkit python pandas numpy"
  [viral_table_merger.py]="python pandas numpy"
  [make_viral_fasta.py]="python biopython pandas"
  [TGC-annotation.sh]="coverm genomad prodigal cd-hit"
)

# List all conda environments
ENVS=$(conda env list | awk '{print $1}' | grep -v '^#'  | grep -v '^$')
echo "Checking these environemnts> $EVNS"

echo -e "Script\tEnvironment\tStatus"

for script in "${!SCRIPTS_TOOLS[@]}"; do
    # Convert tools string into an array
    tools=(${SCRIPTS_TOOLS[$script]})

    for env in $ENVS; do
        status="OK"
        # Run checks in a subshell, passing tools as positional parameters
        bash -c '
        source "$(conda info --base)/etc/profile.d/conda.sh"
        conda activate "$1" >/dev/null 2>&1
        shift
        for t in "$@"; do
            if [[ $t == python || $t == pandas || $t == numpy || $t == tensorflow || $t == biopython ]]; then
                python -c "import $t" >/dev/null 2>&1 || exit 1
            else
                command -v "$t" >/dev/null 2>&1 || exit 1
            fi
        done
        ' _ "$env" "${tools[@]}"

        if [[ $? -ne 0 ]]; then
            status="MISSING"
        fi
        echo -e "$script\t$env\t$status"
    done
done
