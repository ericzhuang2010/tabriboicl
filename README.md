# TabRiboICL

Code for the paper
"TabRiboICL for read-specific P-site prediction and a unified framework for benchmarking P-site assignment in ribosome"
by Eric Zhuang and Manoj Kandpal.

A preprint is available at https://vixra.org/abs/2611.0047

## Setup

Use Python 3.11 or 3.12. Run these from the repo folder:

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[predictor,comparators]'
tabriboicl --help
```

The Python packages are listed in [pyproject.toml](pyproject.toml).
Starting from raw reads also needs the programs in [environment.yml](environment.yml).
The Linux setup script below installs those too.

## Predict and evaluate

The paths here are examples. Use your own train/test Parquet files. Training
needs labels; the test file needs them too if you want to evaluate predictions.
To make the files from aligned reads, run `tabriboicl extract` and then
`tabriboicl split` (see below).

```bash
tabriboicl predict --model tabriboicl \
  --train data/train.parquet \
  --test data/test.parquet \
  --output results/tabriboicl/candidate_predictions.parquet \
  --top-output results/tabriboicl/read_predictions.parquet \
  --max-train-reads 13000 \
  --kv-cache false

tabriboicl evaluate \
  --test data/test.parquet \
  --predictions results/tabriboicl/candidate_predictions.parquet \
  --metrics-output results/tabriboicl/metrics.tsv
```

TabICL may download weights the first time it runs. Use `--help` for more options.
`tabriboicl baselines` runs the fixed-offset and read-length baselines.
For the other learned models, change `--model` to `xgboost` or `lightgbm`.

## Running the paper benchmark

This part needs Linux with Rscript, Git, curl, tar, and Python already installed.
Use this setup instead of the venv commands above. It also installs the external
tools' dependencies. The data prep command downloads the runs in the sample table.

```bash
bash scripts/setup_linux_p_site_offset_prediction.sh --download-refs
source scripts/local_env.sh

mkdir -p external_tools/src
git clone https://github.com/nabeel-bioinfo/Asite_IP_method \
  external_tools/src/Asite_IP_method
export ASITE_IP_SRC="$PWD/external_tools/src/Asite_IP_method"

python scripts/init_dataset.py
bash scripts/run_p_site_offset_prediction_data_prep.sh --threads 8

tabriboicl extract \
  --sample-table data/datasets/p_site_offset_prediction/landmark_riboseq/samples.tsv
tabriboicl split

TABICL_KV_CACHE=false bash scripts/run_p_site_offset_prediction_evals.sh
```

