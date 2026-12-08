# A harmonized single-cell RNA-seq atlas of human localized and metastatic prostate cancers and benign tissues: code

This repository holds the code of the main processing steps that made the atlas files deposited at Zenodo. The scripts do not run end to end without the steps and inputs listed under [Not included](#not-included).

## Article, data and citation

- Article: Data Descriptor submitted to Scientific Data.
- Data: Zenodo, https://doi.org/10.5281/zenodo.19500694.
- Code: release v1.1.0 of this repository, archived at Zenodo (all versions: https://doi.org/10.5281/zenodo.24514745).
- Repository: https://github.com/hanbyulcho/prostate-scrna-atlas

If you use this code or the data, cite the article and both Zenodo deposits.

## Scripts

The scripts in `pipeline/` that are run directly are listed below in run order, grouped by step. Folders are relative to `pipeline/`, and environment names refer to folders in `env/`. Every script except `verbatim_functions.R` opens with a header note.

Terms used below:

- **Re-call:** a second cell calling by emptyDrops in four studies (47 samples), on the counts left after swappedDrops removed barcode-swapped molecules
- **First atlas version:** the atlas built before the re-call (not deposited)
- **Luminal cluster** (`cluster_id` in the data deposit): the luminal cells of one sample with one Cell-type annotation cluster number, after merging clusters under 50 cells
- **Curator:** the author who decided the labels of flagged clusters and of removed cell groups

**1. Barcode swapping** (`02_qc/swap/`)

- `check_barcode_sharing.py`: tests excess barcode sharing between GEM wells (Python 3 with h5py and scipy, versions not recorded)
- `04_swappeddrops_study.R`: removes barcode-swapped molecules (`r433`)

**2. Per-sample QC and labels, run for L071, L111 and L126** (`03_annotation/per_sample/`, `r433`)

- `01_qc_doublets.R`: applies cell QC and calls doublets in one sample
- `02_cluster_annotate.R`: clusters one sample and labels the clusters with SingleR (loads `verbatim_functions.R` and `helpers.R`)

**3. Re-call** (`02_qc/recall/`, `r433`)

- `03_recall_qc_classify.R`: applies the re-calls and cell QC
- `04_doublets_cluster_annotate.R`: calls doublets, then clusters and labels the re-called cells of each sample
- `04b_restored_cells.R`: same, for samples with cells that the first atlas version removed and the curator restored

**4. Ambient RNA** (`02_qc/soupx/`, `r433`)

- `01_soupx_unit.R`: estimates the ambient-RNA fraction (SoupX) without correcting counts

**5. Copy number** (`08_copy_number/`, `r413`)

- `cnv_score.R`: computes the CNV score of each luminal cluster (`cluster_cnv_score`) from the deposited all-cell files and the 10x reference GTF. Rounded to the deposited 15 significant digits, its scores equal the deposited ones for all 815 clusters.

**6. Luminal labeling rule** (`07_luminal_labels/`)

- `ar_ne_codetection.R`: computes the fraction of each mCRPC luminal cluster's cells with AR or KLK3 detected together with CHGA, CHGB or SYP (co-detection; `r433`)
- `luminal_labels.py`: applies the article's labeling rule (Table 3) to the per-cluster values of the deposited `luminal_cells_metadata.csv`. Its `luminal_subgroup` and `label_rule_step` equal the deposited ones for all 147,666 cells (`python311`).

**7. Integration** (`05_integration/`)

- `allcells/03_run_python_integration.py`: integrates all cells and runs scib-metrics (`python311`, loads `umap_sigma_fix.py`)
- `luminal/02_r_seurat_luminal.R`: runs Seurat CCA, RPCA and Harmony (`r440_seurat`)
- `luminal/03_run_python_integration.py`: integrates luminal cells and runs scib-metrics (`python311`, loads `umap_sigma_fix.py`)

**8. Benchmark** (`06_benchmark/`, `python311`)

- `R1_rescore_scib.py`: scores the seed-0 luminal embeddings on the deposited `luminal_subgroup` labels, with the retrained scANVI given by `--scanvi-npy` (loads `umap_sigma_fix.py`). Cells labeled 'Unassigned', 'Tumor, low CNV', 'Benign, high CNV', 'BPH, high CNV' or 'Normal, high CNV' are not scored. The data deposit's `scib_luminal_raw.csv` holds its scores.
- `04_scib_tables_figures.py`: makes the score tables and diagnostic plots

**9. CELLxGENE conversion** (`13_cellxgene/`, `cxg`)

- `convert_to_cellxgene.py`: converts the all-cell and luminal objects to CELLxGENE schema 7.1.0 (loads `cxg_mappings.py`)

### Notes

- `verbatim_functions.R` holds three functions copied unchanged from the first atlas version.
- `helpers.R` and Sheet1 of `celltype_colorcode_update_17papers.xlsx` turn SingleR labels into atlas cell types.
- `umap_sigma_fix.py` corrects a sigma = inf from umap-learn 0.5.9.post2 with numba 0.62.1. Uncorrected, this value would distort the UMAPs, BBKNN graphs and kBET scores.
- To test reproducibility, we reran the UMAP step on the seed-0 scVI embedding of the 147,667 luminal-integration cells (n_neighbors 30, min_dist 0.5). With 18 OpenBLAS threads on 18 visible cores, the coordinates equaled the deposited `X_umap_scvi_seed0` exactly. With 9 OpenBLAS threads, the neighbor graph was identical, but coordinates differed by up to 14.5 units. Reruns from the 147,666 deposited cells or on other CPU models were not tested.
- The deposited luminal scANVI was retrained from the saved seed-0 scVI model on `luminal_training_class`, with the scANVI and UMAP code of `luminal/03_run_python_integration.py`.
- For release v1.0, we edited only text, such as comments, messages, file names, paths and text written into outputs. These edits change no cell's label and do not change which cells are kept or removed.
- Release v1.0.1 changed a reference option of the arm-level copy-number scripts and made `R_rules_v9.R` set the AR+NE+ and DN groups. It changed no released label.
- Release v1.1.0 goes with the revised luminal labels of the data deposit.
  - It adds `luminal_labels.py`, which applies the article's labeling rule and reproduces every deposited `luminal_subgroup` and `label_rule_step`.
  - It adds `cnv_score.R`, which reproduces every deposited `cluster_cnv_score` with R 4.1.3 (`env/r413`).
  - It removes `R_rules_v9.R`, the arm-level copy-number scripts and the label-transfer scripts. They made the earlier labels and made no value of the current deposit.
  - `ar_ne_codetection.R` reads `cluster_id` of the deposited `all_cells_metadata.csv`, so each cluster's share counts all its cells.
  - `R1_rescore_scib.py` adds `--scanvi-npy`, which gave the retrained luminal scANVI for the deposited scores.
  - Comments name seed 0 only, the seed of the deposited embeddings and scores.
  - The CELLxGENE rules follow the deposited files: seed-0 embeddings, the labeling rule's obs columns and the deposited `sample_metadata.csv`.
  - The luminal CELLxGENE file's default embedding is now the scVI UMAP, as in the deposited file.
  - As in the deposited files, L146 and L151 now take the tissue term 'prostate gland', because the deposited `sample_metadata.csv` gives them no prostate zone.
- Paths to the authors' system begin with a placeholder, such as `<PROJECT_DIR>`, or with a folder set in a `00_env.R` file (not included).
- `<LEIDEN_ENV>` is the folder of a conda environment with leidenalg 0.10.2 and python-igraph 0.11.8, which `env/` does not record.
- `04_doublets_cluster_annotate.R` and `04b_restored_cells.R` check the md5 of `verbatim_functions.R`. To run them with the released file, replace 35609a43c33765adf8123294db7914da with 568d299a151c8e1b1e0a5ed9ed189c41 in both.

## Not included

Steps and inputs not in this repository include the following.

- Cell Ranger runs and outputs, the five SingleR reference objects and the first atlas version (objects, cell metadata and per-sample processing)
- `00_env.R`, `libraries.R`, `basic.info.rds` and `01_prepare_inputs.py`
- re-call step 1, the emptyDrops check at DropletUtils defaults and step 2 (its rerun for some samples)
- other steps run for some samples only, such as the epithelial re-clustering in 14 samples
- the steps that made the cutoffs of `luminal_labels.py`, including the CNV cutoff
- the steps that made its per-cluster values, other than the CNV score and the co-detection share
- the 10x Genomics reference GRCh38-2020-A, whose `genes.gtf` gives the gene positions for `cnv_score.R`
- the merging of luminal clusters under 50 cells
- the script that retrained the luminal scANVI on `luminal_training_class`
- applying the curator's decisions and writing the deposited integrated objects and tables
- metadata curation, gene-set selection, the comparison with the original papers' labels and the other CELLxGENE steps
- the code of the article figures

## Software environments

`env/` records five environments, and `env/versions_summary.tsv` lists their key versions. Cell Ranger 7.1.0 (GRCh38-2020-A) made the count matrices, after bamtofastq (1.4.1 where recorded) for BAM input. We did not test the restore commands below.

```bash
# env/python311 (Python 3.11.1). torch 2.5.1+cpu is from the PyTorch wheel index.
python3.11 -m venv human_sc && . human_sc/bin/activate
python -m pip install --no-deps --index-url https://download.pytorch.org/whl/cpu torch==2.5.1+cpu
python -m pip install --no-deps -r env/python311/requirements.txt
# env/cxg (Python 3.11.17, cellxgene-schema package 7.1.1)
conda env create --file env/cxg/environment.yml
```

```r
install.packages("renv", repos = "https://cloud.r-project.org")
# in env/r413/ with R 4.1.3 (Bioconductor 3.14)
renv::restore(lockfile = "renv.lock")
# in env/r433/ with R 4.3.3
renv::restore(lockfile = "renv.lock", exclude = "ifnb.SeuratData")
# in env/r440_seurat/ with R 4.4.0
renv::restore(lockfile = "renv.lock", exclude = c("bluster", "BayesPrism", "panc8.SeuratData"))
```

renv cannot restore the excluded packages as recorded, and these scripts do not load them. The `env/r433` lockfile does not list Matrix, which comes with R 4.3.3. The CNV score used edgeR 3.36.0, limma 3.50.3 and DNAcopy 1.68.0 of `env/r413`. `env/r433` holds later versions of all three. In the `env/r413` lockfile, packages marked RSPM came from a package-manager mirror. Of these, edgeR and DNAcopy are Bioconductor 3.14 packages.

## Loading the deposited files

The data deposit's README.md describes each file and how to read its tables. In the two `*_integrated.h5ad` files, `X` holds the raw counts and genes are indexed by symbol. Their `obsm` holds each benchmarked method's embedding and UMAP coordinates for seed 0 (for BBKNN, UMAP coordinates only). To redraw the article's UMAPs, use `X_umap_scanvi_seed0` for all cells and `X_umap_scvi_seed0` for luminal cells.

In the two `*_cellxgene_v1.h5ad` files, `X` holds log-normalized expression and `raw.X` the raw counts. Their genes are indexed by GENCODE v48 Ensembl identifier, and the atlas cell types are in `author_cell_type`.

Python, with anndata 0.12.4:

```python
import anndata as ad

lum = ad.read_h5ad("luminal_cells_integrated.h5ad")
print(list(lum.obsm))  # embedding and UMAP keys
allc = ad.read_h5ad("all_cells_integrated.h5ad", backed="r")  # X stays on disk
```

The zellkonverter option `reader = "R"` needs no Python but does not read `raw.X`, so in R take raw counts from the integrated objects.

R, with SingleCellExperiment 1.24.0 and zellkonverter 1.17.0:

```r
library(SingleCellExperiment)
library(zellkonverter)

lum <- readH5AD("luminal_cells_integrated.h5ad", reader = "R")  # assay "X": raw counts
reducedDimNames(lum)  # embedding and UMAP keys
allc <- readH5AD("all_cells_integrated.h5ad", reader = "R", use_hdf5 = TRUE)  # counts stay on disk
```

## License

MIT (`LICENSE`).

## Contact

Open an issue in this repository or contact Hanbyul Cho (@hanbyulcho).
