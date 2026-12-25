# Hospitalizations and in-hospital deaths for mood disorders in Brazil, 2000-2024

Data and code for the article "Hospitalizations and In-Hospital Deaths for Mood Disorders in Brazil, 2000-2024: A Joinpoint and Interrupted Time-Series Analysis by Sex, Age and Region" (International Journal of Environmental Research and Public Health, manuscript ijerph-4714596).

Authors: Mabelle César da Costa, Francisco Naildo Cardoso Leitão, Laércio da Silva Paiva and Luiz Vinícius de Alcântara Sousa.

## Files

| File | Content |
|---|---|
| `extracao_TabNet_SIH_2026-12-14.txt` | Hospitalizations and in-hospital deaths for mood disorders (ICD-10 F30-F39) by region, sex, age group and year, as extracted from the DATASUS TabNet tabulations of the SIH/SUS (by place of residence) on 14 December 2026. The first block is the tidy table and the second block is the raw TabNet output. |
| `populacao_IBGE_2018_SIDRA7358.csv` | Population denominators by region, sex, age group and year from the IBGE population projections, 2018 revision (SIDRA table 7358). |
| `analise.py` | Main analysis in Python: age-standardized rates, Prais-Winsten regression, joinpoint-type segmented regression, interrupted time series for 2008, female-to-male ratio, age-specific trends for 2016-2024 and Benjamini-Hochberg correction. |
| `sensibilidade_pandemia.py` | Sensitivity analyses for the COVID-19 years: joinpoint models with an indicator for 2020-2021 and age-specific trends with 2020 and 2021 removed. It reuses the functions of `analise.py`. |
| `Reanalise_transtornos_humor_IJERPH.do` | Main analysis reproduced in Stata 16.1. |
| `Sensibilidade pandemia IJERPH 4714596.do` | Sensitivity analyses reproduced in Stata 16.1. |

## How to run

Python 3 with numpy, pandas, scipy and statsmodels:

```
python analise.py extracao_TabNet_SIH_2026-12-14.txt populacao_IBGE_2018_SIDRA7358.csv output
python sensibilidade_pandemia.py analise.py extracao_TabNet_SIH_2026-12-14.txt populacao_IBGE_2018_SIDRA7358.csv output
```

The first command builds the analysis dataset from the two input files and writes it to `output/banco_reextraido_TabNet_SIDRA.csv`, together with the tables and a JSON file with all estimates. The second command writes the two sensitivity tables to the same folder.

The Stata do-files read the same dataset saved as `banco_transtornos_humor_2000_2024.dta`. To create it from the CSV written by `analise.py`:

```
import delimited "output/banco_reextraido_TabNet_SIDRA.csv", clear varnames(1) encoding(utf-8)
rename (int obi pop) (internacoes obitos populacao)
save "banco_transtornos_humor_2000_2024.dta"
```

## Data sources

Hospital data: Ministry of Health of Brazil, Hospital Information System of the Unified Health System (SIH/SUS), DATASUS TabNet, https://tabnet.datasus.gov.br. Years 2000 to 2007 are tabulated by year of processing and years 2008 to 2024 by year of admission.

Population: Brazilian Institute of Geography and Statistics (IBGE), Population Projections for Brazil and Federative Units, 2018 revision, SIDRA table 7358, https://sidra.ibge.gov.br/tabela/7358.

Both sources are public and contain only aggregated counts. Please cite DATASUS and IBGE when using these files.

## License

The code is released under the MIT License (see `LICENSE`). The data files are copies of public records from DATASUS and IBGE and remain subject to the terms of those sources.

## Contact

Luiz Vinícius de Alcântara Sousa, Centro Universitário FMABC, Santo André, SP, Brazil. luiz.alcantara@fmabc.net
