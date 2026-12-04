# PyHillFit data format

This folder contains data from the paper:
[Crumb et al. Journal of Pharmacological & Toxicological Methods (2016): An evaluation of 30 clinical drugs against the CiPA proposed ion channel panel](https://www.ncbi.nlm.nih.gov/pubmed/27060526)

The tables have comma separated values with this format on each line (plus a header line):
['Drug','Channel','Experiment','Concentration(uM)','%Inhibition']

Please note, the dose/concentration should be given in micro-Molar as the fitting algorithm converts to pIC50.

## Which file to use

**Use `modified_crumb_data.csv` for fitting with `--capped-data`** (`crumb_data.csv` will be rejected with that flag; without it, either file can be used with the default uncapped Gaussian likelihood).
It is identical to `crumb_data.csv` except that the single response outside [0,100]% inhibition (Amitriptyline, Kv4.3, experiment 4, 0.036 uM: -2.6%) has been capped to 0.
PyHillFit uses a censored likelihood when called with `--capped-data` that treats exact 0s and 100s as censored observations (rounded up to zero, or down to 100).

`crumb_data.csv` is kept as the direct export of the original publication's data.

## Sub-folder
The sub-folder contains some scripts that were used to generate these .csv files from the raw data in the original publication.

Raw data is in in `Spreadsheet_of_data.xlsx` (Excel format) which is then exported to .csv

It is analysed by running 'assemble_python_input_file.m' to create the file
```
crumb_data.csv
```

It can be loaded, for instance, by using 'pandas' in the file [Crumb_data/Crumb_data_loading.py](Crumb_data/Crumb_data_loading.py).
