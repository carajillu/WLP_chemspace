# Data lineage

## Source database

The source data were obtained from ADCdb.

## Data extraction

- Extraction repository: `adcdb_scraper`
- Extraction output: `ADCdb_extract_2026-08-27.csv`
- Extraction date: `2026-12-02`
- ADCdb snapshot or access date: `2026-08-27`
- `adcdb_scraper` Git commit: `23476e7fa6f75b0bd279e9597cefb5740eeb75f6`

`ADCdb_extract2026-08-27.csv` is the source-preserving tabular export used for this
study. The extraction package parses ADCdb records, resolves relationships
between database entities, and organises the extracted fields into a tabular
format.

Database-provided values are retained without modification. 
The extraction workflow does not perform
analysis-specific structure exclusions, descriptor calculation, or chemical
deduplication.

This raw database contains the following columns
```python
Index(['adc_id', 'adc_name', 'adc_status', 'adc_conjugateType', 'adc_topDAR',
       'adc_wlpsmiles', 'adc_wlp_3d', 'adc_wlp_2d', 'adc_absorption',
       'adc_distribution', 'adc_metabolism', 'adc_elimination', 'adc_toxicity',
       'adc_antibody_id', 'adc_linker_id', 'adc_payload_id', 'adc_abt_id',
       'adc_plt_id', 'antibody_id', 'antibody_name', 'antibody_HC',
       'antibody_vHC', 'antibody_cHC1', 'antibody_cHC2', 'antibody_cHC3',
       'antibody_LC', 'antibody_vLC', 'antibody_cLC', 'linker_id',
       'linker_name', 'linker_type', 'linker_smiles', 'linker_3d', 'linker_2d',
       'payload_id', 'payload_name', 'payload_smiles', 'payload_class',
       'payload_3d', 'payload_2d', 'abt_id', 'abt_name', 'plt_id', 'plt_name',
       'plt_acronyms', 'match_antibody', 'match_linker', 'match_payload',
       'match_abt', 'match_plt'],
      dtype='str')
```


## Chemical-space processing

- Analysis repository: `wlp_chemspace`
- Raw analysis input: `.data/raw/ADCdb_extract.csv`
- Primary analysis notebook: `.notebooks/paper.ipynb`
- `wlp_chemspace` Git commit: `COMMIT_HASH`

All analysis-specific processing is performed in the `wlp_chemspace`
repository. This includes:

- structure parsing and validation;
- SMILES canonicalisation;
- chemical standardisation;
- classification and annotation harmonisation;
- structure-based exclusions;
- deduplication for defined analytical units;
- molecular descriptor calculation;
- molecular fingerprint calculation;
- scaffold and functional-group analysis;
- statistical analysis;
- dimensionality reduction;
- generation of manuscript and Supporting Information figures and tables.

Intermediate and diagnostic datasets are written to:

`.data/interim/`

Final analysis-ready datasets are written to:

`.data/processed/`

Main-manuscript outputs are written to:

- `.paper/main/figures/`
- `.paper/main/tables/`

Supporting Information outputs are written to:

- `.paper/si/figures/`
- `.paper/si/tables/`

## Legacy dataset

A legacy processed dataset is retained in the `adcdb_scraper` repository at:

`adcdb_scraper/.datasets/ADCdb_processed.csv.old`

This file contains chemical processing performed by an earlier version of the
workflow, including SMILES canonicalisation. It is retained for traceability
and validation only.

The legacy dataset is not treated as source data and will not be used as the
primary input to the manuscript analysis.

## Reproducibility principle

The raw extraction is treated as immutable after it is imported into
`wlp_chemspace`. All transformations required to reproduce the manuscript and
Supporting Information are performed programmatically from
`.data/raw/ADCdb_extract.csv`.

The primary notebook and package functions must preserve the original source
columns or otherwise provide an explicit mapping between source and derived
columns. Derived chemical representations must not silently overwrite
database-provided values.