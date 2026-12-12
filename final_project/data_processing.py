"""Celine Wu
CSE 163 Final Project
Load, check, and summarize NOAA 0253923 microplastic observations.
"""

from pathlib import Path

import pandas as pd


MONTHS = ["2021-01", "2021-02", "2021-03", "2021-04"]
COLUMN_NAMES = {
    "Date": "date",
    "Latitude": "latitude",
    "Longitude": "longitude",
    "Microplastics measurement": "concentration",
    "Unit": "unit",
    "Sampling Method": "sampling_method",
    "Short Reference": "short_reference",
    "Long Reference": "long_reference",
    "DOI": "doi",
    "ORGANIZATION": "organization"
}


def load_data(file_path: Path) -> pd.DataFrame:
    """Return the MP_data_S2N worksheet at file_path with shorter columns."""
    data = pd.read_excel(file_path, sheet_name="MP_data_S2N")
    data.columns = data.columns.str.strip()
    return data.rename(columns=COLUMN_NAMES)


def clean_data(data: pd.DataFrame) -> pd.DataFrame:
    """Return valid records with site and month labels; leave data unchanged.

    Required columns are date, latitude, longitude, and concentration.
    Remove exact duplicates and rows with missing or invalid required values.
    Keep real zero concentrations. Site labels follow sorted coordinates.
    """
    data = data.copy()
    data["date"] = pd.to_datetime(data["date"], errors="coerce")
    numeric = ["latitude", "longitude", "concentration"]
    for column in numeric:
        data[column] = pd.to_numeric(data[column], errors="coerce")
    data[numeric] = data[numeric].replace(
        [float("inf"), -float("inf")], float("nan")
    )
    data = data.drop_duplicates()
    data = data.dropna(subset=["date"] + numeric)
    valid_latitude = data["latitude"].between(-90, 90)
    valid_longitude = data["longitude"].between(-180, 180)
    valid_concentration = data["concentration"] >= 0
    data = data[valid_latitude & valid_longitude & valid_concentration].copy()
    sites = data[["latitude", "longitude"]].drop_duplicates()
    sites = sites.sort_values(["latitude", "longitude"])
    site_labels = []
    for number in range(1, len(sites) + 1):
        site_labels.append("S" + str(number).zfill(2))
    sites["site"] = site_labels
    data = data.merge(sites, on=["latitude", "longitude"], how="left")
    data["month"] = data["date"].dt.strftime("%Y-%m")
    return data


def select_common_data(data: pd.DataFrame,
                       months: list[str]) -> pd.DataFrame:
    """Return selected-month records at sites observed in every given month.

    data must contain site and month columns. Keep all samples from qualifying
    site-months, including more than one observation in the same month.
    """
    selected = data[data["month"].isin(months)]
    counts = selected.groupby("site")["month"].nunique()
    sites = counts[counts == len(months)].index
    return selected[selected["site"].isin(sites)].copy()


def monthly_concentrations(data: pd.DataFrame, months: list[str],
                           method: str = "median") -> pd.DataFrame:
    """Return site-by-month concentration medians, or means if requested.

    data must contain site, month, and concentration. Follow the given month
    order and leave unobserved combinations missing, without dropping sites.
    """
    grouped = data.groupby(["site", "month"])["concentration"].agg(method)
    table = grouped.unstack("month")
    table = table.reindex(columns=months)
    return table.sort_index()


def common_site_summary(table: pd.DataFrame) -> pd.DataFrame:
    """Summarize each site's monthly medians in a complete site-month table.

    Return the number of months and median, minimum, and maximum of monthly
    medians. These are not medians of all original samples. Raise ValueError
    if table is empty or has missing cells.
    """
    if table.empty or table.isna().any().any():
        raise ValueError("Site summaries need a complete site-month table.")
    result = pd.DataFrame(index=table.index)
    result["months_observed"] = table.count(axis=1)
    result["median_of_monthly_medians"] = table.median(axis=1)
    result["minimum_monthly_median"] = table.min(axis=1)
    result["maximum_monthly_median"] = table.max(axis=1)
    return result


def month_across_site_summary(table: pd.DataFrame) -> pd.DataFrame:
    """Return count and seven numerical summaries across sites per month.

    Each value in table must be a site's monthly median. Standard deviation
    uses the sample formula; quartiles use pandas' default interpolation.
    Raise ValueError if table is empty or has missing cells.
    """
    if table.empty or table.isna().any().any():
        raise ValueError("Month summaries need a complete site-month table.")
    result = table.describe().T
    result = result.rename(columns={
        "count": "sites_with_data", "25%": "q1", "50%": "median",
        "75%": "q3"
    })
    result["sites_with_data"] = result["sites_with_data"].astype(int)
    return result[["sites_with_data", "mean", "std", "min", "q1",
                   "median", "q3", "max"]]


def adjacent_month_changes(table: pd.DataFrame) -> pd.DataFrame:
    """Count increasing, decreasing, and equal site medians between months.

    Follow the column order in the complete monthly-median table. Return one
    row per adjacent pair. Unchanged means exactly equal, without rounding.
    Raise ValueError if table is empty or contains a missing value.
    """
    if table.empty or table.isna().any().any():
        raise ValueError("Month changes need a complete site-month table.")
    rows = []
    months = table.columns.tolist()
    for index in range(len(months) - 1):
        first = months[index]
        second = months[index + 1]
        changes = table[second] - table[first]
        rows.append([first, second, int((changes > 0).sum()),
                     int((changes < 0).sum()), int((changes == 0).sum())])
    return pd.DataFrame(
        rows, columns=["from_month", "to_month", "sites_increasing",
                       "sites_decreasing", "sites_unchanged"]
    )


def save_data_checks(raw: pd.DataFrame, data: pd.DataFrame,
                     common: pd.DataFrame, table: pd.DataFrame,
                     folder: Path) -> None:
    """Save missing-value counts and data checks for the given tables."""
    raw.isna().sum().rename("missing").to_csv(folder / "missing_values.csv")
    checks = pd.Series({
        "source_rows": len(raw), "source_columns": len(raw.columns),
        "missing_cells": int(raw.isna().sum().sum()),
        "duplicate_rows": int(raw.duplicated().sum()),
        "duplicate_location_dates": int(raw.duplicated(
            ["date", "latitude", "longitude"]).sum()),
        "removed_rows": len(raw) - len(data),
        "sites": data["site"].nunique(), "common_rows": len(common),
        "common_sites": len(table), "common_months": len(table.columns),
        "missing_monthly_medians": int(table.isna().sum().sum())
    }, name="value")
    counts = pd.crosstab(common["site"], common["month"])
    checks["single_sample_site_months"] = int((counts == 1).sum().sum())
    for month in counts.columns:
        single_sample_sites = int((counts[month] == 1).sum())
        checks["single_sample_sites_" + month] = single_sample_sites
    checks.to_csv(folder / "data_checks.csv")


def save_summaries(data: pd.DataFrame, folder: Path) -> None:
    """Save numerical and category summaries of the cleaned source data."""
    numeric = data[["concentration", "latitude", "longitude"]]
    numeric.describe().T.to_csv(folder / "numeric_summary.csv")
    categories = []
    category_columns = ["site", "month", "unit", "sampling_method",
                        "short_reference", "long_reference", "doi",
                        "organization"]
    for column in category_columns:
        for value, count in data[column].value_counts().sort_index().items():
            categories.append([column, value, count])
    category_counts = pd.DataFrame(
        categories, columns=["variable", "value", "count"]
    )
    category_counts.to_csv(folder / "category_counts.csv", index=False)
    grouped = data.groupby("site")
    sites = grouped[["latitude", "longitude"]].first()
    sites["samples"] = grouped["concentration"].count()
    sites["median"] = grouped["concentration"].median()
    sites.to_csv(folder / "site_summary.csv")
    coverage = pd.crosstab(data["site"], data["month"])
    coverage.to_csv(folder / "sampling_coverage.csv")
    grouped["concentration"].describe().to_csv(
        folder / "site_concentrations.csv"
    )
