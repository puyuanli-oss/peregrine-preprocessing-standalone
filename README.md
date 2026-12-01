# PEREGRINE preprocessing — isolated pipeline

This repository contains **only preprocessing code**, with no downstream PEREGRINE linking algorithms and no bundled biological datasets. It downloads or accepts raw inputs and writes preprocessing artifacts under `data/processed/`. All `data/` contents are ignored by Git.

## Installation and tests

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python -m unittest -v tests_preprocessing
```

## Run

```bash
./run_preprocess.sh all
# Offline, with local GRCh37 GTF and pre-populated data/raw/{gtex,psychic,encode}:
./run_preprocess.sh all --offline --gtf /path/to/genes.gtf.gz
```

The raw input locations are `data/raw/gtex/`, `data/raw/psychic/`, and `data/raw/encode/`. Generated artifacts are in `data/processed/` (including `annotations/`, `eqtl/`, and `tad/`). The `all` command does not run downstream linking algorithms. `--steps` selects among `gtex,psychic,encode`; annotation preparation runs in all cases.

Optional PANTHER filtering (`--use-panther`) requires placing `pantherGeneList.txt` at repository root; it is **not bundled**. The curated enhancer resource `CREbedDBenhancers_10092018` is also **not bundled** and is not necessary for the preprocessing transformations in `all`; downstream linking may require it.

## Limitations

Offline tests validate synthetic transformations, not a complete production run. Network sources and genome assembly compatibility must be verified on real inputs. PSYCHIC download currently permits partial retrieval; review its warnings before treating outputs as complete. The GTF-derived TSS representation is gene-level and may differ from transcript-level legacy exports.

## GTEx V11 local-data workflow (GRCh38)

The V11 eQTL archive is **not** downloaded by the legacy V7 downloader.
Upload `GTEx_Analysis_v11_eQTL.tar` to `data/raw/gtex/`, the original 17
PSYCHIC `*.enh_1e-4.bed` files to `data/raw/psychic/`, and the two ENCODE
`ENCFF*.bed` files to `data/raw/encode/`. Supply a **GRCh38** GTF such as
GENCODE v47 `gencode.v47.annotation.gtf.gz` (the script cannot validate the
assembly of an arbitrary `--gtf` file).

Run from a CARC Slurm compute allocation, with the virtualenv active:

```bash
./run_preprocess.sh all --offline --gtex-version v11 --gtf /path/to/gencode.v47.annotation.gtf.gz
```

The command extracts significant-pair Parquet files from the uploaded V11 TAR
if needed, converts all tissues to legacy five-column BED-like output,
processes PSYCHIC into `data/processed/psychic/`, formats ENCODE domains, and
builds annotations from the supplied GTF. A report is written to
`data/processed/preprocessing_manifest.json`.

**Scientific limitation:** V11 eQTLs and GRCh38 gene annotations are *not*
coordinate-compatible with the original hg19 ENCODE and PSYCHIC inputs. This
workflow prepares them separately; it does **not** perform liftover or
cross-assembly integration. Mouse PSYCHIC files must not be used for human
intersections. The legacy eQTL BED-like output retains equal start/end
coordinates for downstream format compatibility; it is not a conventional
nonzero-width BED interval. Do not interpret a successful run as proof of
integrated genomic compatibility.

V7 remains available with `./run_preprocess.sh all --offline --gtex-version v7 --gtf /path/to/GRCh37.gtf.gz`.

To test: `python -m unittest -v tests_preprocessing`.
