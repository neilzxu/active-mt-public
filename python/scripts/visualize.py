from typing import List, Optional, Tuple

import argparse
import os
import dill

# import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
# from matplotlib.lines import Line2D

import numpy as np
import pandas as pd
import seaborn as sns


def load_dill_object(file_path):
    with open(file_path, "rb") as file:
        dill_obj = dill.load(file)
    return dill_obj


def create_df(directory_path):
    return pd.read_hdf(f"{directory_path}/results.h5", key="results")


def plot_true_discoveries(data, out_dir):
    """Plot the number of true discoveries averaged over the seed column
    against the correlation rho, with different series for different methods.
    Also plot the average budget for entries where the 'method' is 'active' on
    a secondary axis. Include 95% simulation CI bars using Seaborn's built-in
    functionality.

    Parameters:
    - data: pandas DataFrame containing the columns 'alt', 'discoveries', 'seed', 'rho', 'method', 'T', 'c'
    """

    # Compute true discoveries
    true_disc_series = data.apply(
        lambda row: np.logical_and(row["alt"], row["discoveries"]).sum(), axis=1
    )
    data["true_discoveries"] = true_disc_series
    data["fdp"] = data.apply(
        lambda row: (row["discoveries"].sum() - row["true_discoveries"])
        / max(row["discoveries"].sum(), 1),
        axis=1,
    )

    # Have one experiment used to calculate all baseline eBH TD values.
    # Otherwise, the TD line looks bumpy, which doesn't make sense (should be straight).
    min_rho = data["rho"].min()
    zero_rho_ebh_cond = (data["rho"] == min_rho) & (data["method"] == "all")
    zero_rho_ebh_td = data[zero_rho_ebh_cond].values

    rand_td_map = {
        B: data[
            (data["rho"] == min_rho) & (data["method"] == "rand") & (data["B"] == B)
        ].values
        for B in pd.unique(data["B"])
        if B < 1.0
    }
    for rho in pd.unique(data["rho"]):
        if rho != min_rho:
            for B in pd.unique(data["B"]):
                if B < 1.0:
                    rho_rand_cond = (
                        (data["rho"] == rho)
                        & (data["B"] == B)
                        & (data["method"] == "rand")
                    ).values
                    data[rho_rand_cond] = rand_td_map[B]
                    data.loc[rho_rand_cond, "rho"] = rho

            rho_ebh_cond = ((data["rho"] == rho) & (data["method"] == "all")).values
            data[rho_ebh_cond] = zero_rho_ebh_td
            data.loc[rho_ebh_cond, "rho"] = rho

    data["budget"] = data.apply(
        lambda row: row["T"].sum() if row["T"] is not None else row["K"], axis=1
    )

    data["name"] = np.where(
        data["method"] == "active",
        "$\\gamma=" + data["c"].apply(lambda x: f"{x:g}") + "$",
        data["method"],
    )
    data["name"] = np.where(data["name"] == "all", "all ($\\gamma=0$)", data["name"])
    # Sort the 'name' column alphabetically for consistent legend ordering
    data = data.sort_values(by="name")
    unique_names = data["name"].unique()

    other_names = ["prox-filt", "all ($\\gamma=0$)", "rand"]

    # Determine hue based on 'method' and sort them
    c_names = list(sorted([name for name in unique_names if name not in other_names]))
    palette = sns.color_palette("Blues", len(c_names))[::-1]
    palette_dict = {name: palette[i] for i, name in enumerate(c_names)}

    # Set color palette such that 'all' and 'PF' has a distinct color
    palette_dict["all ($\\gamma=0$)"] = "black"
    palette_dict["prox-filt"] = "green"
    palette_dict["rand"] = "orange"

    sorted_names = other_names + c_names

    def set_style_options(
        ax, fig, sorted_names, legend_title, log_scale, legend_plot_split,
        method_markersize=None
    ):

        handles, labels = ax.get_legend_handles_labels()
        if sorted_names is not None:
            labels, handles = zip(
                *sorted(zip(labels, handles), key=lambda t: sorted_names.index(t[0]))
            )
        ax.get_legend().remove()
        fig.legend(
            list(handles),
            list(labels),
            title=legend_title,
            ncol=1,
            loc="center",
            bbox_to_anchor=[0, 0, legend_plot_split, 1],
            fontsize=10,
            frameon=False,
            handletextpad=0.2,  # Adjust padding here
            labelspacing=0.5,
        )  # Reduce spacing between labels

        if log_scale:
            ax.set_xscale("log")
        else:
            # Set minor tick style only when using linear scale
            ax.xaxis.set_minor_locator(ticker.AutoMinorLocator(2))
            ax.yaxis.set_minor_locator(ticker.AutoMinorLocator(2))
            ax.tick_params(which="minor", length=0)  # Set minor ticks super short
        ax.grid(
            True, which="both", color="#D3D3D3", linestyle="-", linewidth=0.5
        )  # Set gridlines to light grey
        ax.spines["top"].set_color("black")  # Add black outline
        ax.spines["right"].set_color("black")
        ax.spines["left"].set_color("black")
        ax.spines["bottom"].set_color("black")
        fig.tight_layout(rect=(legend_plot_split, 0, 0.99, 1), pad=0.1)

    figsize = (3.5, 2.3)

    default_sns_kwargs = {"palette": palette_dict, "markersize": 3}

    def plot_with_x_axis(
        data: pd.DataFrame,
        x_axis: str,
        out_suffix: str,
        xlabel: str,
        hue_label: str = "name",
        legend_title: str = "Method",
        legend_plot_split: float = 0.3,
        figsize: tuple[float, float] = figsize,
        sorted_names: list[str] = sorted_names,
        seaborn_kwargs: Optional[dict] = default_sns_kwargs,
        method_markersize: Optional[dict] = None,
    ):
        """Helper function to plot data with specified x-axis and filter."""

        # Plot using seaborn
        fig, ax1 = plt.subplots(figsize=figsize)
        sns.lineplot(
            data=data,
            x=x_axis,
            y="true_discoveries",
            hue=hue_label,
            marker="o",
            ax=ax1,
            errorbar=("ci", 0.95),
            **seaborn_kwargs,
        )

        ax1.set_xlabel(xlabel)
        ax1.set_ylabel("Avg. true discoveries")
        set_style_options(
            ax1, fig, sorted_names, legend_title, x_axis == "B", legend_plot_split,
            method_markersize
        )
        fig.savefig(f"{out_dir}/{x_axis}_vs_td_{out_suffix}.pdf", dpi=300)

        fig2, ax2 = plt.subplots(figsize=figsize)
        sns.lineplot(
            data=data,
            x=x_axis,
            y="budget",
            hue=hue_label,
            marker="o",
            ax=ax2,
            errorbar=("ci", 0.95),
            **seaborn_kwargs,
        )
        ax2.set_xlabel(xlabel)
        ax2.set_ylabel("Avg. queries")
        set_style_options(
            ax2, fig2, sorted_names, legend_title, x_axis == "B", legend_plot_split,
            method_markersize
        )
        fig2.savefig(f"{out_dir}/{x_axis}_vs_cost_{out_suffix}.pdf", dpi=300)

        # Calculate discoveries per average query for each x_axis
        avg_budget_per_x = data.groupby(["name", x_axis])["budget"].mean()
        data["d_p_avgq"] = data.apply(
            lambda row: row["true_discoveries"]
            / avg_budget_per_x[(row["name"], row[x_axis])],
            axis=1,
        )

        fig3, ax3 = plt.subplots(figsize=figsize)
        sns.lineplot(
            data=data,
            x=x_axis,
            y="d_p_avgq",
            hue=hue_label,
            marker="o",
            ax=ax3,
            **seaborn_kwargs,
        )
        ax3.set_xlabel(xlabel)
        ax3.set_ylabel("Avg. true discov. / query")
        set_style_options(
            ax3, fig3, sorted_names, legend_title, x_axis == "B", legend_plot_split,
            method_markersize
        )
        fig3.savefig(f"{out_dir}/{x_axis}_vs_dpq_{out_suffix}.pdf", dpi=300)

        fig4, ax4 = plt.subplots(figsize=figsize)
        sns.lineplot(
            data=data,
            x=x_axis,
            y="fdp",
            hue=hue_label,
            marker="o",
            ax=ax4,
            **seaborn_kwargs,
        )
        ax4.set_xlabel(xlabel)
        ax4.set_ylabel("Avg. FDP")
        set_style_options(
            ax4, fig4, sorted_names, legend_title, x_axis == "B", legend_plot_split,
            method_markersize
        )
        fig4.savefig(f"{out_dir}/{x_axis}_vs_fdp_{out_suffix}.pdf", dpi=300)

        for f in [fig, fig2, fig3, fig4]:
            plt.close(f)

    # Plot with rho as x-axis and B=0.1
    # rho_data = data[data["B"] == 0.1].copy()
    # plot_with_x_axis(rho_data, "rho", "rho", "Corr. mag. ($\\rho$)")

    # Plot with B as x-axis and rho=0.3
    budget_data = data[(data["rho"] == 0.3) | (data["method"] == "all")].copy()
    plot_with_x_axis(budget_data, "B", "B", "Budget ($B$)")

    B_selection = [0.1, 0.2, 0.4]
    B_methods = ["prox-filt", "$\\gamma=0.5$", "rand"]
    B_mask = (data["B"].isin(B_selection)) & (data["name"].isin(B_methods)) | (
        data["method"] == "all"
    )
    B_df = data[B_mask].copy()

    dark_colors = sns.dark_palette("cyan", len(B_selection) + 1)[1:][::-1]
    dark_colors = sns.color_palette("magma", len(B_selection) + 1)[1:][::-1]
    B_palette_dict = {
        **(dict(zip(B_selection, dark_colors))),
        **{1.0: "black"},
    }
    B_dashes_dict = {
        "prox-filt": (1, 0),  # solid pattern
        "active": (1.5, 1.25),  # long dash pattern
        "rand": (0.5, 1.5),
        # "all ($B=1$)": (0.5, 0.5),  # same style as rand
    }
    B_markers_dict = {
        "prox-filt": "^",  # Triangle marker
        "active": "o",  # Diamond marker
        "rand": ".",
        # "all ($B=1$)": ".",
    }

    def name_fn(method, B):
        if method == "all":
            return "rand" # rename all to rand, b/c it is the same as rand with B=1
        else:
            return method

    budget_label = "Budget ($B$)"
    B_df[budget_label] = B_df["B"]
    B_df["Method"] = B_df.apply(lambda row: name_fn(row["method"], row["B"]), axis=1)

    # Define custom marker sizes for specific methods
    B_markersize_dict = {
        "prox-filt": 8,  # Larger marker size for prox-filt
    }

    plot_with_x_axis(
        B_df,
        "rho",
        "rho_B_method",
        "Correlation ($\\rho$)",
        hue_label=budget_label,
        legend_title=None,
        legend_plot_split=0.35,
        figsize=(4.0, 2.3),
        sorted_names=None,
        seaborn_kwargs={
            "markeredgewidth": 0.25,
            "palette": B_palette_dict,
            "style": "Method",
            "dashes": B_dashes_dict,
            "markers": B_markers_dict,
            "markersize": 0,
            "linewidth": 3,
        },
        method_markersize=B_markersize_dict,
    )

    # Budget diagnostic plot
    fig, ax = plt.subplots(figsize=figsize)
    data["emp. B"] = data["budget"] / data["K"]
    sns.lineplot(
        data=data[data["method"] != "all"],
        x="B",
        y="emp. B",
        hue="name",
        palette=palette_dict,
        marker="o",
        markersize=3,
        ax=ax,
    )
    ax.set_xlabel("Desired $B$")
    ax.set_ylabel("Empirical $B$")
    set_style_options(ax, fig, sorted_names, "Method", False, 0.3, None)
    fig.savefig(f"{out_dir}/B_diagnostic.pdf", dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Load dill files and stack arrays")
    parser.add_argument(
        "--in_dir", type=str, help="Path to the directory containing dill files"
    )
    parser.add_argument(
        "--out_dir", type=str, help="Path to the directory for output figures"
    )
    args = parser.parse_args()

    df = create_df(args.in_dir)

    if not os.path.exists(args.out_dir):
        os.makedirs(args.out_dir)
    plot_true_discoveries(df, f"{args.out_dir}/rho_vs_td.png")
    plot_budget(df, f"{args.out_dir}/rho_vs_cost.png")


if __name__ == "__main__":
    main()
