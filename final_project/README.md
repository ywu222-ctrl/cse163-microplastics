# Analyzing Microplastic Pollution in the Northwestern Mediterranean

Celine Wu — CSE 163 Final Project

Repository: [ywu222-ctrl/cse163-microplastics](https://github.com/ywu222-ctrl/cse163-microplastics)

The final program belongs in the repository's `final_project/` folder. The
earlier EDA files are separate. This folder can also be run as a standalone
download: start in the directory containing `analysis.py`.

## Data

The project uses one dataset, NOAA NCEI accession **0253923**, collected by
the University of Barcelona team and citizen scientists. The original
workbook contains 124 measurements and 10 columns, covering October 9, 2020,
through May 23, 2021 at 12 coordinate locations.

- [NOAA metadata and sampling information](https://www.ncei.noaa.gov/access/metadata/landing-page/bin/iso?id=gov.noaa.nodc%3A0253923)
- [Original Excel file mirrored on GitHub](https://github.com/ywu222-ctrl/cse163-microplastics/raw/refs/heads/main/NOAA_0253923_original.xlsx)
- [Original NOAA Excel file, as a backup](https://www.ncei.noaa.gov/data/oceans/archive/arc0203/0253923/1.1/data/0-data/MP_data_Sanchez_Vidal_S2N.xlsx)

An unchanged copy is included at `data/NOAA_0253923_original.xlsx`. If it is
missing, download the Excel file from either link and save it at that exact
path. The GitHub mirror is the same data, not another dataset.

Read `Data_Dictionary` for the column definitions. The measurements are in
`MP_data_S2N`. The program does not edit the workbook. Its SHA-256 is:

```text
eab85595f14f80b35a642112e9922263535f4b7b6e8ccc89282a51135b9f4166
```

## Files

- `data_processing.py`: loads and checks records, creates stable site labels,
  selects common months, and computes sample and equal-month summaries.
- `analysis.py`: the runnable program. It calculates rankings, the
  exploratory month test, sensitivity checks, and all tables and figures.
- `testing.py`: 27 tests using small examples with answers checked by hand.
- `requirements.txt`: the tested Python package versions.
- `data/NOAA_0253923_original.xlsx`: the original measurements and dictionary.
- `report.pdf`: final report with the methods, findings, and limitations.
- `tables/`: 23 generated CSV files, including the 17 earlier EDA outputs.
- `figures/`: seven generated PNG figures, including the four EDA plots.

`data_processing.py` is imported by the other modules; it does not need to be
run on its own. Both `analysis.py` and `testing.py` use the main-method
pattern.

## Setup and run

The program was tested with **Python 3.12.14**. Use Python 3.12 and the
versions in `requirements.txt` to reproduce this run.

1. Download or clone the repository. In a terminal, enter the final folder:

   ```bash
   git clone https://github.com/ywu222-ctrl/cse163-microplastics.git
   cd cse163-microplastics/final_project
   ```

   If using a standalone download instead, enter the extracted directory
   containing `analysis.py`, `data_processing.py`, and `data/`.

2. Create an environment, activate it, and install the packages:

   ```bash
   python3.12 -m venv .venv
   source .venv/bin/activate
   python -m pip install -r requirements.txt
   ```

   On Windows, use `py -3.12 -m venv .venv` and activate with
   `.venv\Scripts\activate` instead.

3. Generate the results, run the tests, and check code style:

   ```bash
   python analysis.py
   python testing.py
   python -m flake8 data_processing.py analysis.py testing.py
   ```

The scripts find data relative to their own location. There is no need to
edit a path inside the code. `analysis.py` creates or updates `tables/` and
`figures/` beside the script. Existing generated files with the same names
are replaced, but the Excel workbook is not changed.

The permutation calculation uses **9,999 resamples** and **seed 163**. It may
take a short time. SciPy 1.18.1 and NumPy 2.5.5 produced the reported run;
versions can matter for a seeded resampling result. Expected main checks are
124 source rows, 12 sites, 65 common-month records, an 8-by-4 monthly table,
Friedman statistic 2.3924050633, and conditional p-value 0.5168. The tests
should print `All 27 tests passed.`

## How to read the results

The same three research questions are studied: differences between sites,
changes across January–April 2021, and persistence of relatively high sites.
The main repeated-site comparison uses S01, S02, S03, S04, S05, S07, S10, and
S12, each observed in all four months.

### Original samples and equal-month summaries

`site_summary.csv` describes all original samples at each site. Its `median`
column is the ordinary sample median. Sites differ in sample count and
coverage, so these values do not give equal weight to months.

`monthly_medians.csv` has one median per site and month. In
`common_site_summary.csv`, `median_of_monthly_medians` is the median of a
site's four monthly medians, not the median of its original samples.
`month_across_site_summary.csv` summarizes the eight site medians separately
for each month. It gives mean, sample standard deviation, minimum, first
quartile, median, third quartile, and maximum, plus the number of sites.

`adjacent_month_changes.csv` counts how many sites increase, decrease, or
stay exactly equal between each adjacent month pair. `data_checks.csv`
also calculates single-sample site-month counts overall and for each month.

Equal weighting does not make the values equally precise. Some site-months
contain only one sample. `common_sampling_counts.csv` and its heatmap show
the underlying counts. There are 9 single-sample cells out of 32; April has
5 out of 8. All actual concentrations are positive, so the concentration
boxplots use a log axis. The plotting function uses a linear axis if input
contains a real zero, rather than dropping it.

### Statistical interpretation

SciPy is used for the Friedman statistic, the paired permutation test, and
Spearman rank correlations. The month test swaps month labels within sites.
Its null is no systematic month difference at the same sites. This requires
independent sites and exchangeable month labels under the null. Nearby sites
and consecutive months make those assumptions uncertain. The conditional
p-value is exploratory; it does not establish that months are equivalent or
that the assumptions hold. Spearman coefficients describe agreement between
rankings; their default p-values are not used.

### Two different maximum-removal checks

`full_data_maximum_sensitivity.csv` compares all 12 sites before and after
removing one maximum from all 124 records. `largest_full_sample.csv`
identifies that record: S04 on October 17, 2020, at 37.48133333 pieces/m3.
S04's sample median changes from 2.647 to 1.564666667 and its median rank
changes from 1 to 5. The remaining record count is 11 instead of 12; that
also changes how the median is selected. This check does not prove that the
removed sample was wrong or identify a pollution cause.

The shared January–April data have a different maximum: S04 on February 28,
2021, at 26.67666667 pieces/m3. Removing it leaves no February sample at S04.
`largest_sample_removed.csv` preserves that missing cell. It is not filled
with zero, and the complete-panel month test is not rerun on it.

`largest_sample_rank_bounds.csv` gives conservative lower and upper counts
of months in the top two. It allows missing values to rank above or below
known values; it does not invent concentrations. These bounds may be loose
and are not confidence intervals. S04 is definitely in the top two in 2
months and could be in the top two in 3. The ordinary ranking includes all
ties at second place, so a month can have more than two qualifying sites.

Mean-versus-median and leave-one-month-out comparisons remain in
`hotspot_sensitivity.csv`. The short observation period cannot establish
year-round seasonality, long-term trends, permanent hotspots, pollution
sources, or harm to animals or people.

## Resources and assistance

Resources include Celine Wu's proposal and EDA, NOAA's workbook and metadata,
the original de Haan et al. (2022) study listed in the workbook, CSE 163
course materials and code-quality guide, and the pandas, matplotlib,
seaborn, NumPy, and SciPy documentation. OpenAI Codex assisted with code,
tests, interpretation checks, and writing.
