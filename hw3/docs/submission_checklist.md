# Submission checklist

1. SRA reads link: `README.md`, `results/SRR826450.sra_source.tsv`.
2. Bash algorithm: `scripts/run_mapping_qc.sh`.
3. `samtools flagstat` result: `results/SRR826450.flagstat.txt`.
4. `flagstat` parser: `scripts/parse_flagstat.py`.
5. FASTQ/SAM/BAM/BAI: generated locally in `data/`, ignored by git because they are large.
6. Framework installation: `docs/framework_installation.md`.
7. Flyte hello world pipeline: `workflows/hello_world.py`.
8. Hello world result and log: `results/hello_world_result.txt`, `logs/flyte_hello_world.log`.
9. Visual tool screenshots: not used; DAG is rendered directly to PNG.
10. Flyte mapping QC pipeline: `workflows/mapping_qc_workflow.py`.
11. Flyte pipeline result: `results/SRR826450.flyte.mapping_qc.tsv`.
12. Flyte pipeline logs: `logs/flyte_mapping_qc.log`, `logs/flyte_visualization.log`.
13. Pipeline visualization: `results/flyte_mapping_qc_dag.png`.
14. Visualization description: `docs/visualization_description.md`.

