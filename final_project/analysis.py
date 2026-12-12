"""Celine Wu
CSE 163 Final Project
Compare coastal microplastic concentrations and relative hotspots.
Run this file to reproduce tables and figures without editing the source data.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats

from data_processing import MONTHS
from data_processing import adjacent_month_changes
from data_processing import clean_data
from data_processing import common_site_summary
from data_processing import load_data
from data_processing import month_across_site_summary
from data_processing import monthly_concentrations
from data_processing import save_data_checks
from data_processing import save_summaries
from data_processing import select_common_data


plt.switch_backend("Agg")
BASE = Path(__file__).resolve().parent
DATA_FILE = BASE / "data" / "NOAA_0253923_original.xlsx"
SEED = 163
RESAMPLES = 9999


def rank_sites(table: pd.DataFrame) -> pd.DataFrame:
    """Rank each month's sites high to low; use the minimum rank for ties."""
    return table.rank(axis=0, ascending=False, method="min")


def hotspot_counts(table: pd.DataFrame) -> pd.Series:
    """Count months in the top two ranks, including all ties at the cutoff."""
    ranks = rank_sites(table)
    in_top_two = ranks <= 2
    counts = in_top_two.sum(axis=1)
    return counts.rename("top_two_months")


def hotspot_count_bounds(table: pd.DataFrame) -> pd.DataFrame:
    """Return conservative top-two count bounds when table has missing cells.

    table has sites in rows and months in columns. A known concentration can
    move down by at most the number of missing sites in that month. A missing
    concentration may or may not be in the top two. Do not replace missing
    concentrations. These possible ranges are not confidence intervals.
    """
    bounds = pd.DataFrame(
        0, index=table.index,
        columns=["minimum_top_two_months", "maximum_top_two_months"]
    )
    ranks = rank_sites(table)
    for month in table.columns:
        missing_sites = int(table[month].isna().sum())
        for site in table.index:
            if pd.isna(table.loc[site, month]):
                bounds.loc[site, "maximum_top_two_months"] += 1
            else:
                best_rank = ranks.loc[site, month]
                worst_rank = best_rank + missing_sites
                if best_rank <= 2:
                    bounds.loc[site, "maximum_top_two_months"] += 1
                if worst_rank <= 2:
                    bounds.loc[site, "minimum_top_two_months"] += 1
    return bounds


def full_data_max_removal(
        data: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compare full-sample site medians before and after deleting one maximum.

    data must contain site, date, and concentration. Return a site table of
    sample counts, medians and ranks, followed by the removed sample. Keep
    tied ranks. If maxima are tied, remove the first one, not all of them.
    """
    if data.empty:
        raise ValueError("Maximum-removal comparison needs observations.")
    largest = data["concentration"].idxmax()
    remaining = data.drop(index=largest)
    original = data.groupby("site")["concentration"]
    after = remaining.groupby("site")["concentration"]
    comparison = pd.DataFrame(index=original.median().index)
    comparison["original_samples"] = original.count()
    comparison["original_sample_median"] = original.median()
    comparison["original_median_rank"] = original.median().rank(
        ascending=False, method="min"
    )
    comparison["samples_after_removal"] = after.count().reindex(
        comparison.index, fill_value=0
    )
    comparison["sample_median_after_removal"] = after.median()
    comparison["median_rank_after_removal"] = after.median().rank(
        ascending=False, method="min"
    )
    removed = data.loc[[largest], ["site", "date", "concentration"]].copy()
    return comparison, removed


def ranking_correlations(table: pd.DataFrame) -> pd.DataFrame:
    """Return descriptive Spearman coefficients without default p-values."""
    result = pd.DataFrame(index=table.columns, columns=table.columns,
                          dtype=float)
    for first in table.columns:
        for second in table.columns:
            coefficient = stats.spearmanr(table[first], table[second])
            result.loc[first, second] = coefficient.statistic
    return result


def friedman_statistic(january: list[float] | np.ndarray,
                       february: list[float] | np.ndarray,
                       march: list[float] | np.ndarray,
                       april: list[float] | np.ndarray) -> float:
    """Return the Friedman statistic for four equally ordered site samples."""
    result = stats.friedmanchisquare(january, february, march, april)
    return float(result.statistic)


def month_test(table: pd.DataFrame,
               resamples: int = RESAMPLES) -> tuple[float, float]:
    """Return the Friedman statistic and conditional permutation p-value.

    table must contain finite, complete monthly medians for MONTHS, with sites
    in the same order. Swap month labels within sites using the given number
    of resamples and SEED. This requires independent sites and exchangeable
    month labels under the null; neither assumption is established here.
    """
    if table.empty or table.isna().any().any():
        raise ValueError("The month test needs complete site-month values.")
    samples = []
    for month in MONTHS:
        samples.append(table[month].to_numpy())
    result = stats.permutation_test(
        samples, friedman_statistic, permutation_type="samples",
        vectorized=False, n_resamples=resamples, alternative="greater",
        rng=SEED
    )
    return float(result.statistic), float(result.pvalue)


def save_monthly_results(common: pd.DataFrame, table: pd.DataFrame,
                         folder: Path) -> None:
    """Save common records, monthly values, ranks, and site/month summaries."""
    common.to_csv(folder / "common_month_records.csv", index=False)
    pd.crosstab(common["site"], common["month"]).to_csv(
        folder / "common_sampling_counts.csv"
    )
    table.to_csv(folder / "monthly_medians.csv")
    rank_sites(table).to_csv(folder / "monthly_ranks.csv")
    ranking_correlations(table).to_csv(folder / "rank_correlations.csv")
    common_site_summary(table).to_csv(folder / "common_site_summary.csv")
    month_across_site_summary(table).to_csv(
        folder / "month_across_site_summary.csv"
    )
    adjacent_month_changes(table).to_csv(
        folder / "adjacent_month_changes.csv", index=False
    )


def save_sensitivity_results(common: pd.DataFrame, table: pd.DataFrame,
                             folder: Path) -> None:
    """Save mean/median, omitted-month, and common-maximum comparisons."""
    sensitivity = hotspot_counts(table).to_frame("median_top_two_months")
    means = monthly_concentrations(common, MONTHS, "mean")
    means.to_csv(folder / "monthly_means.csv")
    sensitivity["mean_top_two_months"] = hotspot_counts(means)
    for month in MONTHS:
        sensitivity["omit_" + month] = hotspot_counts(
            table.drop(columns=month)
        )
    sensitivity.to_csv(folder / "hotspot_sensitivity.csv")
    largest = common["concentration"].idxmax()
    reduced = monthly_concentrations(common.drop(index=largest), MONTHS)
    reduced.to_csv(folder / "largest_sample_removed.csv")
    common.loc[[largest], ["site", "date", "concentration"]].to_csv(
        folder / "largest_common_sample.csv", index=False
    )
    bounds = hotspot_count_bounds(reduced)
    bounds["original_top_two_months"] = hotspot_counts(table)
    bounds.to_csv(folder / "largest_sample_rank_bounds.csv")


def save_tables(raw: pd.DataFrame, data: pd.DataFrame,
                common: pd.DataFrame, table: pd.DataFrame,
                folder: Path) -> None:
    """Save all the tables used in the report."""
    save_data_checks(raw, data, common, table, folder)
    save_summaries(data, folder)
    save_monthly_results(common, table, folder)
    save_sensitivity_results(common, table, folder)
    comparison, removed = full_data_max_removal(data)
    comparison.to_csv(folder / "full_data_maximum_sensitivity.csv")
    removed.to_csv(folder / "largest_full_sample.csv", index=False)


def plot_locations(data: pd.DataFrame, folder: Path) -> None:
    """Make a coordinate plot; points identify sites, not a coastline map."""
    sites = data.groupby("site")[["latitude", "longitude"]].first()
    fig, axes = plt.subplots(1, 2, figsize=(7, 4.4))
    axes[0].scatter(sites["longitude"], sites["latitude"],
                    color="#23778a", s=40)
    cluster = sites[sites["longitude"].between(2.18, 2.23)]
    axes[1].scatter(cluster["longitude"], cluster["latitude"],
                    color="#23778a", s=40)
    for site, row in sites.iterrows():
        if site in cluster.index:
            ax = axes[1]
        else:
            ax = axes[0]
        ax.annotate(site, (row["longitude"], row["latitude"]),
                    xytext=(5, 4), textcoords="offset points", fontsize=12)
    axes[0].annotate("S04-S08", (2.21, 41.40), xytext=(-50, 15),
                     textcoords="offset points", fontsize=12)
    for ax in axes:
        ax.set(xlabel="Longitude (degrees east)",
               ylabel="Latitude (degrees north)")
        ax.margins(0.18)
    axes[0].set_title("All 12 sampling locations")
    axes[1].set_title("Detail of the central cluster")
    fig.tight_layout()
    fig.savefig(folder / "sampling_locations.png", dpi=180)
    plt.close(fig)


def plot_concentrations(data: pd.DataFrame, common: pd.DataFrame,
                        folder: Path) -> None:
    """Compare raw concentrations and the equal-month median summaries."""
    fig, axes = plt.subplots(2, 1, figsize=(7, 6.4), sharey=True)
    sns.boxplot(data=data, x="site", y="concentration", ax=axes[0],
                order=sorted(data["site"].unique()), color="#88b7c0")
    table = monthly_concentrations(common, MONTHS)
    # Make a long table so seaborn can draw a separate box for each site.
    points = table.reset_index().melt(
        id_vars="site", value_name="concentration"
    )
    sns.boxplot(data=points, x="site", y="concentration", ax=axes[1],
                color="#b6cda1")
    sns.stripplot(data=points, x="site", y="concentration", ax=axes[1],
                  color="#25343b", size=4, jitter=False)
    axes[0].set_title("All samples (12 sites)")
    axes[1].set_title("Monthly medians (8 sites)")
    for ax in axes:
        ax.set(xlabel="Site", ylabel="Microplastics (pieces/m³)")
        # Keep zero values visible if a different valid input contains them.
        if (data["concentration"] > 0).all():
            ax.set_yscale("log")
        ax.tick_params(axis="x", rotation=45)
    fig.suptitle("Concentration differs within and between sites")
    fig.tight_layout()
    fig.savefig(folder / "site_concentrations.png", dpi=180)
    plt.close(fig)


def plot_months(table: pd.DataFrame, folder: Path) -> None:
    """Plot each site's four monthly medians without pooling sites."""
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for site in table.index:
        ax.plot(table.columns, table.loc[site], marker="o", label=site)
    ax.set(xlabel="Month", ylabel="Microplastics (pieces/m³)",
           title="Monthly median concentration at eight repeated sites")
    ax.legend(title="Site", bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.tight_layout()
    fig.savefig(folder / "monthly_concentrations.png", dpi=180)
    plt.close(fig)


def plot_ranks(table: pd.DataFrame, folder: Path) -> None:
    """Show relative ranks; rank 1 is highest and is not a safety threshold."""
    fig, ax = plt.subplots(figsize=(7, 4.8))
    sns.heatmap(rank_sites(table), annot=True, fmt=".0f", cmap="YlGnBu_r",
                vmin=1, vmax=len(table), linewidths=0.5, ax=ax,
                cbar_kws={"label": "Rank (1 = highest)"})
    ax.set(xlabel="Month", ylabel="Site",
           title="High-concentration locations change across months")
    fig.tight_layout()
    fig.savefig(folder / "monthly_ranks.png", dpi=180)
    plt.close(fig)


def plot_common_site_medians(table: pd.DataFrame, folder: Path) -> None:
    """Plot each site's median of monthly medians from the complete table."""
    summary = common_site_summary(table)
    fig, ax = plt.subplots(figsize=(7, 3.1))
    ax.bar(summary.index, summary["median_of_monthly_medians"],
           color="#23778a")
    ax.set(xlabel="Site",
           ylabel="Median of monthly medians\n(pieces/m³)",
           title="Site concentrations with equal month weighting")
    fig.tight_layout()
    fig.savefig(folder / "common_site_medians.png", dpi=180)
    plt.close(fig)


def plot_full_max_removal(data: pd.DataFrame, folder: Path) -> None:
    """Plot full-sample site medians before and after removing one maximum."""
    comparison, _ = full_data_max_removal(data)
    values = comparison[["original_sample_median",
                         "sample_median_after_removal"]]
    values = values.rename(columns={
        "original_sample_median": "All samples",
        "sample_median_after_removal": "One maximum removed"
    })
    fig, ax = plt.subplots(figsize=(7, 4.6))
    values.plot.bar(ax=ax, color=["#23778a", "#c7884b"], rot=45)
    ax.set(xlabel="Site", ylabel="Sample median (pieces/m³)",
           title="Full-data site medians after one sample is removed")
    ax.legend(title="Samples used")
    fig.tight_layout()
    fig.savefig(folder / "full_data_maximum_sensitivity.png", dpi=180)
    plt.close(fig)


def plot_sampling_counts(common: pd.DataFrame, folder: Path) -> None:
    """Plot sample counts at each site-month in the common-month subset."""
    counts = pd.crosstab(common["site"], common["month"])
    counts = counts.reindex(columns=MONTHS)
    fig, ax = plt.subplots(figsize=(7, 4.8))
    sns.heatmap(counts, annot=True, fmt="d", cmap="Blues", vmin=0,
                linewidths=0.5, ax=ax,
                cbar_kws={"label": "Samples in site-month"})
    ax.set(xlabel="Month", ylabel="Site",
           title="Sampling effort at the eight common sites")
    fig.tight_layout()
    fig.savefig(folder / "common_sampling_counts.png", dpi=180)
    plt.close(fig)


def configure_plots() -> None:
    """Set readable fonts for figures about seven inches wide."""
    sns.set_theme(style="whitegrid")
    plt.rcParams.update({
        "font.size": 12, "axes.labelsize": 12, "axes.titlesize": 13,
        "xtick.labelsize": 12, "ytick.labelsize": 12,
        "legend.fontsize": 12, "legend.title_fontsize": 12
    })


def main() -> None:
    """Reproduce the final project's tables and figures from the workbook."""
    tables = BASE / "tables"
    figures = BASE / "figures"
    tables.mkdir(exist_ok=True)
    figures.mkdir(exist_ok=True)
    raw = load_data(DATA_FILE)
    data = clean_data(raw)
    common = select_common_data(data, MONTHS)
    table = monthly_concentrations(common, MONTHS)
    if table.isna().any().any() or len(table) < 2:
        raise ValueError("Month comparisons need complete repeated sites.")
    save_tables(raw, data, common, table, tables)
    statistic, p_value = month_test(table)
    tests = pd.DataFrame({
        "measure": ["friedman_statistic", "conditional_permutation_p",
                    "permutations", "seed"],
        "value": [statistic, p_value, RESAMPLES, SEED]
    })
    tests.to_csv(tables / "exploratory_month_test.csv", index=False)
    configure_plots()
    plot_locations(data, figures)
    plot_concentrations(data, common, figures)
    plot_months(table, figures)
    plot_ranks(table, figures)
    plot_common_site_medians(table, figures)
    plot_full_max_removal(data, figures)
    plot_sampling_counts(common, figures)
    print("Raw rows and columns:", raw.shape)
    print("Clean rows:", len(data), "Sites:", data["site"].nunique())
    print("Missing values:", int(raw.isna().sum().sum()))
    print("Common-month records:", len(common), "Table:", table.shape)
    print("Friedman statistic:", statistic)
    print("Conditional permutation p-value:", p_value)
    print("Interpretation depends on unverified statistical assumptions.")
    print("Top-two count bounds are possible ranges, "
          "not confidence intervals.")
    print("Tables and figures saved beside analysis.py.")


if __name__ == "__main__":
    main()
