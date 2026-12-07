"""Generate the manuscript tables, MWAS figure from saved results."""
import argparse
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, MultipleLocator
from design import REPS, OUTPUT, cells

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.1,
        "axes.labelsize": 9.6,
        "axes.titlesize": 10,
        "axes.titleweight": "semibold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "axes.axisbelow": True,
        "grid.color": "#dedede",
        "grid.linewidth": 0.55,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "axes.titlepad": 5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
    }
)
# Line style and marker shape retain method identity in grayscale.
STYLES = {
    "BH": ("BH (two-sided)", "#252525", "o", "-"),
    "BH (one-sided)": ("BH (one-sided)", "#506b79", "s", "--"),
    "Storey-BH": ("Storey-BH (two-sided)", "#ab6a15", "^", "-."),
    "Storey-BH (one-sided)": ("Storey-BH (upper-tail)", "#805220", "<", "--"),
    "rho-BH.DD (no side)": (r"$\rho$-BH.DD (no covariates)", "#b87ba8", "v", "--"),
    "rho-BH.DD": (r"$\rho$-BH.DD", "#7a1668", "D", "-"),
    "rho-BH.OR": (r"$\rho$-BH.OR", "#c44532", "*", "--"),
    "LAWS": ("LAWS", "#139195", ">", "-."),
    "CAMT": ("CAMT", "#1c57a0", "<", ":"),
    "Clfdr": ("Clfdr", "#438444", "P", ":"),
    "e-BH": ("e-BH", "#a7841d", "X", (0, (4, 2))),
}
METHODS = list(STYLES)
OUT = OUTPUT / "figures"
RES = OUTPUT / "results"


def draw(ax, data, field, xfield, names, dodge):
    data = data.sort_values(xfield)
    gap = np.diff(np.unique(data[xfield])).min()
    for j, name in enumerate(names):
        group = data[data.method == name]
        if group.empty:
            continue
        label, color, marker, line = STYLES[name]
        offset = (j / (len(names) - 1) - 0.5) * 0.30 * gap if dodge else 0
        ax.plot(
            group[xfield] + offset,
            group[field],
            color=color,
            marker=marker,
            linestyle=line,
            linewidth=1.25 if name == "rho-BH.DD" else 0.95,
            markersize=3.6,
            markeredgewidth=0.4,
            alpha=0.97,
            clip_on=False,
        )
    ax.grid(axis="y")


def legend(fig, names, ncol, bottom):
    handles = [
        Line2D(
            [],
            [],
            label=STYLES[n][0],
            color=STYLES[n][1],
            marker=STYLES[n][2],
            linestyle=STYLES[n][3],
            lw=1.3,
            ms=4.5,
        )
        for n in names
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.51, bottom),
        ncol=ncol,
        fontsize=8.4,
        frameon=False,
        handlelength=2.4,
        handletextpad=0.36,
        columnspacing=1.4,
        labelspacing=0.55,
    )


def save(fig, name):
    fig.savefig(OUT / name, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


MWAS_METHODS = ["BH", "CAMT", "LAWS", "rho-BH.DD", "Clfdr", "e-BH"]


def mean_mwas_curves():
    rows = pd.read_csv(RES / "mwas_joint_replicates.csv")
    keys = ["rep", "alpha", "method"]
    expected = pd.MultiIndex.from_product(
        [range(1, 101), np.arange(1, 21) / 200, sorted(MWAS_METHODS)], names=keys
    )
    if not rows.set_index(keys).index.sort_values().equals(expected):
        raise ValueError("Incomplete or duplicate MWAS method-level repetitions.")
    if not pd.api.types.is_integer_dtype(rows.rejections) or not rows.rejections.between(0, 2492).all():
        raise ValueError("Invalid MWAS rejection count.")
    for field, base in (("sign_seed", 64001000), ("split_seed", 64002000), ("calibration_seed", 64003000)):
        if not rows[field].eq(base + rows.rep).all():
            raise ValueError(f"Unexpected {field} in the MWAS repetitions.")
    summary = rows.groupby(["alpha", "method"], as_index=False).agg(
        repetitions=("rep", "size"), mean_rejections=("rejections", "mean"),
        sd_rejections=("rejections", "std"),
    )
    summary["mcse"] = summary.sd_rejections / np.sqrt(summary.repetitions)
    summary.to_csv(RES / "mwas_joint_summary.csv", index=False)
    return summary


def real(mwas):
    names = MWAS_METHODS
    fig, ax = plt.subplots(figsize=(5.25, 3.10))
    fig.subplots_adjust(left=0.12, right=0.97, top=0.95, bottom=0.34)
    draw(ax, mwas, "mean_rejections", "alpha", names, False)
    ax.set_xlabel("Nominal FDR level")
    ax.set_ylabel("Mean number of rejected OTUs")
    ax.set_xticks([0.005, 0.025, 0.05, 0.075, 0.1], [".005", ".025", ".05", ".075", ".10"])
    ax.set_xlim(0.001, 0.104)
    ax.set_ylim(-0.035 * mwas.mean_rejections.max(), 1.08 * mwas.mean_rejections.max())
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
    legend(fig, names, 3, 0.015)
    save(fig, "figure1.pdf")


def tables():
    # Only data rows are input by TeX; captions and column labels stay in the manuscript.
    signs = pd.read_csv(RES / "mwas_sign_summary.csv").iloc[0]
    row = f"MWAS & {signs.runs:.0f} & {signs.mean_rejections:.2f} & {signs.sd_rejections:.2f} & {signs.mean_pairwise_jaccard:.3f}"
    (RES / "table4_rows.tex").write_text(
        r"\newcommand{\MwasSensitivityRow}{%" + "\n" + row + r" \\}" + "\n"
    )
    t = pd.read_csv(RES / "real_split_summary.csv").set_index("dataset").loc["MWAS"]
    if t.splits != 20:
        raise ValueError("The split-sensitivity table requires all 20 MWAS partitions.")
    row = f"MWAS & {t.mean_mhat:,.2f} & {t.sd_mhat:.2f} & {t.mean_pi:.5f} & {t.sd_pi:.5f}"
    (RES / "table5_rows.tex").write_text(
        r"\newcommand{\SplitSummaryRows}{%" + "\n" + row + r" \\}" + "\n"
    )


SIMULATION_LABELS = {
    "BH": "BH (two-sided)",
    "BH (one-sided)": "BH (upper-tail)",
    "Storey-BH": "Storey-BH (two-sided)",
    "Storey-BH (one-sided)": "Storey-BH (upper-tail)",
    "CAMT": "CAMT",
    "LAWS": "LAWS",
    "Clfdr": "Clfdr",
    "e-BH": "e-BH",
    "rho-BH.DD (no side)": r"$\rho$-BH.DD (no covariates)",
    "rho-BH.DD": r"$\rho$-BH.DD (with covariates)",
    "rho-BH.OR": r"$\rho$-BH.OR (oracle)",
}
PANEL_MACROS = {
    "Moderate, Medium": "ModerateMediumRows",
    "Moderate, High": "ModerateHighRows",
    "Strong, Medium": "StrongMediumRows",
    "Strong, High": "StrongHighRows",
    "Signal strength": "SignalStrengthRows",
    "Block probability": "BlockProbabilityRows",
}


def percent(value):
    if 0 < value < 0.00005:
        return r"$<0.01$"
    return f"{100 * value:.2f}"


def simulation_tables(sim):
    """Mark the highest unrounded mean power among the data-driven methods."""
    keys = ["cell", "panel", "value", "method"]
    expected = pd.MultiIndex.from_tuples(
        [(c.id, c.panel, c.value, m) for c in cells() for m in SIMULATION_LABELS], names=keys
    )
    actual = sim.set_index(keys, verify_integrity=True).index
    if not actual.sort_values().equals(expected.sort_values()) or not sim.n.eq(REPS).all():
        raise ValueError("The simulation tables require every method and all repetitions in each setting.")
    if not sim[["fdr", "power"]].apply(lambda col: col.between(0, 1).all()).all():
        raise ValueError("Simulation performance must be finite and between zero and one.")

    rows = []
    for panel, macro in PANEL_MACROS.items():
        group = sim.loc[sim.panel == panel]
        fdr = group.pivot(index="method", columns="value", values="fdr")
        power = group.pivot(index="method", columns="value", values="power")
        data_driven_power = power.drop(index="rho-BH.OR")
        maxima = data_driven_power.max()
        ticks = [f"{v:g}" for v in power.columns]
        rows.append("\\newcommand{\\" + macro + "}{%")
        rows.extend([" & ".join(["Method", *ticks, *ticks]) + r" \\", r"\midrule"])
        for method, label in SIMULATION_LABELS.items():
            if method in ("CAMT", "rho-BH.DD (no side)", "rho-BH.OR"):
                rows.append(r"\addlinespace[2pt]")
            powers = [
                r"\textbf{" + percent(v) + "}"
                if method in data_driven_power.index and v == maxima.at[x]
                else percent(v)
                for x, v in power.loc[method].items()
            ]
            entries = [label, *fdr.loc[method].map(percent), *powers]
            rows.append(" & ".join(entries) + r" \\")
        rows.append("}")
    (RES / "simulation_tables.tex").write_text("\n".join(rows) + "\n")


def manuscript_numbers(sim, mwas):
    """Keep numerical examples in the text synchronized with the tables and MWAS figure."""
    lookup = sim.set_index(["cell", "method"])
    nums = {}
    for prefix, cell, methods in [
        (
            "Bi",
            1,
            {
                "BHExample": "BH",
                "OneExample": "BH (one-sided)",
                "StoreyExample": "Storey-BH",
                "UpperStoreyExample": "Storey-BH (one-sided)",
                "PooledExample": "rho-BH.DD (no side)",
                "DDExample": "rho-BH.DD",
                "OracleExample": "rho-BH.OR",
            },
        ),
        ("Bi", 5, {"BHHigh": "BH", "DDHigh": "rho-BH.DD"}),
        (
            "Uni",
            21,
            {
                "BH": "BH",
                "One": "BH (one-sided)",
                "Storey": "Storey-BH",
                "UpperStorey": "Storey-BH (one-sided)",
                "Pooled": "rho-BH.DD (no side)",
                "DD": "rho-BH.DD",
                "Oracle": "rho-BH.OR",
            },
        ),
        ("Block", 28, {"Pooled": "rho-BH.DD (no side)", "DD": "rho-BH.DD"}),
    ]:
        for name, method in methods.items():
            nums[prefix + name] = percent(lookup.loc[(cell, method), "power"]) + r"\%"
    for prefix, experiment in [("Bi", "bivariate"), ("Uni", "univariate")]:
        values = sim[(sim.experiment == experiment) & (sim.method == "rho-BH.DD")].fdr
        nums[prefix + "FdrMin"] = percent(values.min()) + r"\%"
        nums[prefix + "FdrMax"] = percent(values.max()) + r"\%"
    rejections = mwas[np.isclose(mwas.alpha, 0.05)].set_index("method").mean_rejections
    for name, method in {
        "MwasDD": "rho-BH.DD", "MwasBH": "BH", "MwasLaws": "LAWS",
        "MwasCAMT": "CAMT", "MwasCl": "Clfdr", "MwasE": "e-BH",
    }.items():
        nums[name] = f"{rejections.loc[method]:,.2f}".rstrip("0").rstrip(".")
    high = mwas[np.isclose(mwas.alpha, 0.10)].set_index("method").mean_rejections
    nums["MwasDDHigh"] = f"{high.loc['rho-BH.DD']:.2f}".rstrip("0").rstrip(".")
    nums["MwasCAMTHigh"] = f"{high.loc['CAMT']:.2f}".rstrip("0").rstrip(".")
    signs = pd.read_csv(RES / "mwas_sign_summary.csv").iloc[0]
    nums.update(
        MwasSignMean=f"{signs.mean_rejections:.2f}",
        MwasSignSD=f"{signs.sd_rejections:.2f}",
        MwasJaccard=f"{signs.mean_pairwise_jaccard:.3f}",
    )
    (RES / "main_numbers.tex").write_text(
        "".join("\\newcommand{\\" + name + "}{" + v + "}\n" for name, v in nums.items())
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["simulation", "mwas", "all"])
    stage = parser.parse_args().stage
    OUT.mkdir(parents=True, exist_ok=True)
    if stage in ("simulation", "all"):
        sim = pd.read_csv(RES / "simulation_summary.csv")
        simulation_tables(sim)
    if stage in ("mwas", "all"):
        mwas = mean_mwas_curves()
        real(mwas)
        tables()
    if stage == "all":
        manuscript_numbers(sim, mwas)
