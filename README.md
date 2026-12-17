# sniffer

Can the smell of gut gas predict the gut microbiome? This repo starts with a public dataset that
has both stool volatiles and shotgun metagenomes from the same people.

**[Interactive clustered heatmap](https://rec3141.github.io/sniffer/)** · **[Paired t-SNE maps of people and compounds](https://rec3141.github.io/sniffer/tsne.html)**

## Data

Wang et al. 2020, *Gut*, [doi:10.1136/gutjnl-2019-319766](https://doi.org/10.1136/gutjnl-2019-319766):
223 people with end-stage kidney disease and 69 healthy controls.

- Stool headspace GC-MS: [MetaboLights MTBLS700](https://www.ebi.ac.uk/metabolights/MTBLS700), 287 samples with raw data, 276 named compounds
- Shotgun metagenomes: [PRJNA449784](https://www.ebi.ac.uk/ena/browser/view/PRJNA449784), 292 runs (not analysed yet)

## Results so far

- **People do not fall into clear odor types.** Clusters are weak (silhouette at most 0.16 with the
  149 common compounds, 0.22 with 17 odorants). Much of the raw structure is overall signal strength,
  and removing it does not sharpen the clusters.
- **Hydrogen sulfide is measurable in the raw traces**, though it is not in the published compound
  table. A peak at 105 s has the m/z 33 to 34 ratio expected of H2S (median 0.46, reference about 0.42).
  It passes the detection rule in 284 of 287 samples; the other three peak earlier and need a manual look.
  It rises and falls with methanethiol (Spearman 0.64).
  There was no H2S standard, so amounts are relative.

## Cautions

- Controls and patients were largely run on different days, so group differences may be instrument drift.
- A third of the values in the published table are placeholders for undetected compounds.
- Compound names are the depositors' library matches. Odor class names are informal.

## Scripts

Python 3 with numpy and scipy (scikit-learn for `build_tsne.py`). Run from `scripts/`.

| Script | Does |
|---|---|
| `build_heatmap.py` | Builds `docs/index.html` |
| `build_tsne.py` | Builds `docs/tsne.html` |
| `check_clusters.py` | Cluster separation and stability against shuffled data |
| `extract_eics.py`, `.sbatch` | Extracts ion traces from the raw MTBLS700 CDF files to `eics.npz` |
| `h2s.py` | Measures H2S and methanethiol; needs `data/eics.npz`, writes `data/h2s_methanethiol.tsv` |
