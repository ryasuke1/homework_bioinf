# Homework 3: E. coli mapping quality QC

Dataset: NCBI SRA `SRR826450`, Illumina MiSeq paired-end reads for
`Escherichia coli str. K-12 substr. MG1655`.

SRA page: <https://www.ncbi.nlm.nih.gov/sra/SRR826450>

FASTQ links used:

- <https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR826/SRR826450/SRR826450_1.fastq.gz>
- <https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR826/SRR826450/SRR826450_2.fastq.gz>

Reference genome:

- <https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz>

## Run bash algorithm

```bash
scripts/run_mapping_qc.sh --threads 4 --threshold 90 | tee logs/bash_mapping_qc.log
```

Main outputs:

- `results/SRR826450.flagstat.txt`
- `results/SRR826450.mapping_qc.tsv`
- `results/SRR826450.mapping_qc.txt`
- `logs/bash_mapping_qc.log`

Large FASTQ/SAM/BAM files are generated under `data/` and are intentionally
ignored by git.

## Run Flyte workflows

Install Flyte/Flytekit as described in `docs/framework_installation.md`, then:

```bash
source .venv/bin/activate
pyflyte run workflows/hello_world.py hello_world_wf --name bioinformatics \
  | tee logs/flyte_hello_world.log

pyflyte run workflows/mapping_qc_workflow.py mapping_quality_workflow \
  --sample SRR826450 \
  --out_dir . \
  --threads 4 \
  --threshold 90 \
  | tee logs/flyte_mapping_qc.log

python scripts/visualize_flyte_workflow.py | tee logs/flyte_visualization.log
```

Flyte outputs:

- `results/hello_world_result.txt`
- `results/SRR826450.flyte.flagstat.txt`
- `results/SRR826450.flyte.mapping_qc.tsv`
- `results/flyte_mapping_qc_dag.dot`
- `results/flyte_mapping_qc_dag.png`
- `logs/flyte_hello_world.log`
- `logs/flyte_mapping_qc.log`
- `logs/flyte_visualization.log`

The visualization method and its differences from the algorithm block scheme are
described in `docs/visualization_description.md`.
