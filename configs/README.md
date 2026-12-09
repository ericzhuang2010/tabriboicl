# Config files

- `samples.tsv`: the 31 samples, their public accessions, and the metadata needed
  for preprocessing. The protocol/library columns are here so the feature script
  doesn't need the original RunInfo files.
- `dataset.yaml`: paths and defaults. `scripts/init_dataset.py` copies this into
  the dataset folder.
- `predictors.json`: names, commands, inputs and outputs for the 11 predictors.
  The code for getting external tools to work is in `tools/`.
- `predictors/tabriboicl.json`: the TabRiboICL settings, including the prior and
  scoring steps around the TabICL classifier.
- `p_site_offset_prediction_landmark_riboseq.tsv`: experiments for the paper.
  There is one within-sample split, eight study holdouts, two organism holdouts,
  and five protocol-category holdouts, each with 11 predictors.

One confusing name: `nuclease` also includes OTTR library prep and unknown values.
It's the old column name for the mixed protocol categories used in the paper.
