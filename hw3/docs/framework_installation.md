# Flyte installation notes

The framework used here is Flyte/Flytekit. The homework pipeline is written with
the classic Flytekit `@task` and `@workflow` decorators and can be run locally
with `pyflyte run`, without a Kubernetes cluster.

## macOS

```bash
brew install bwa samtools fastqc graphviz
brew install uv
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -r requirements.txt
```

## Ubuntu/Debian

```bash
sudo apt-get update
sudo apt-get install -y bwa samtools fastqc graphviz python3-venv
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

If `pip` is not available inside the virtual environment, install with uv:

```bash
uv pip install --python .venv/bin/python -r requirements.txt
```

## Hello world

```bash
source .venv/bin/activate
pyflyte run workflows/hello_world.py hello_world_wf --name bioinformatics
```

Expected result:

```text
Hello, bioinformatics!
```

## Mapping QC workflow

```bash
source .venv/bin/activate
pyflyte run workflows/mapping_qc_workflow.py mapping_quality_workflow \
  --sample SRR826450 \
  --out_dir . \
  --threads 4 \
  --threshold 90
```

Flyte can also be run on a demo cluster and inspected in FlyteConsole. In this
repository the required graphical DAG file is generated locally from Flytekit
workflow metadata:

```bash
source .venv/bin/activate
python scripts/visualize_flyte_workflow.py
```
