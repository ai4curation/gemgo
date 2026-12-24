"""Draw the reaction-agreement figure from the pinned summary fixture.

The four models in tests/fixtures/summary.yaml are those of the paper's
figure, and the code is the paper's (scripts/make_figures.py), reading the
fixture in place of the paper's supplementary copy, which is identical for
these models.

Usage: just figures
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import yaml

HERE = Path(__file__).resolve().parent.parent
SUMMARY = HERE / "tests/fixtures/summary.yaml"
OUT = HERE / "docs/figures"

# Categorical slots in fixed order (validated: dataviz validate_palette.js)
SLOT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300"]
AGREE = "#e1e0d9"  # neutral, recedes
OTHER = "#898781"  # muted
INK = "#0b0b0b"
INK2 = "#52514e"
AXIS = "#c3c2b7"
# Label colour inside a fill: white, except near-black on yellow and light fills
INSIDE = {SLOT[3]: INK, AGREE: INK, SLOT[4]: INK, SLOT[2]: INK}

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.size": 7.5,
        "axes.edgecolor": AXIS,
        "axes.labelcolor": INK2,
        "xtick.color": INK2,
        "ytick.color": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlesize": 8,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "svg.fonttype": "none",
        "svg.hashsalt": "gemgo",
        "xtick.labelsize": 6.8,
    }
)
WIDTH = 5.5  # inches, fits the text block


MODELS = ["iML1515", "iMM904", "Recon3D", "iRP911"]
SPECIES = {
    "iML1515": r"$\it{E.\ coli}$",
    "iMM904": r"$\it{S.\ cerevisiae}$",
    "Recon3D": "human",
    "iRP911": r"$\it{M.\ extorquens}$",
}
RXN_CATS = [
    ("AGREE", "Agree", AGREE),
    ("MODEL_EXTRA", "Extra model reactions", SLOT[0]),
    ("ANNOTATION_ON_OTHER_GENES", "Annotated reaction on other genes", SLOT[1]),
    ("PARTIAL_OVERLAP", "Both", SLOT[2]),
    ("EC_ONLY", "Only EC agrees", SLOT[3]),
    ("DISJOINT", "No reaction in common", SLOT[4]),
    ("UNCOMPARABLE", "Cannot be compared", OTHER),
]
# Genes outside an agreement fraction: nothing annotated, or nothing comparable.
OUTSIDE_FRACTION = {"NO_ANNOTATED_REACTION", "UNCOMPARABLE"}
EC_CATS = [
    ("EXACT", "EC agrees"),
    ("SAME_CLASS_EC_DIFF", "Same class,\ndifferent EC"),
    ("CLASS_CHANGE", "Class change"),
    ("GEM_MISSING_EC", "No EC in model"),
]


def reaction_summary():
    return {m["model"]: m for m in yaml.safe_load(SUMMARY.read_text())["models"]}


def gene_categories(model, source="uniprot"):
    """Category counts over genes annotated with at least one reaction by the source."""
    c = dict(model["sources"][source]["gene_categories"])
    c.pop("NO_ANNOTATED_REACTION", None)
    c["AGREE"] = c.get("AGREE", 0) + c.pop("AGREE_WHERE_COMPARABLE", 0)
    return c


def fig_alignment():
    summ = reaction_summary()
    fig, (a, b) = plt.subplots(
        2, 1, figsize=(WIDTH, 3.9), gridspec_kw={"height_ratios": [1.0, 1.05]}
    )
    for i, m in enumerate(MODELS):
        c = gene_categories(summ[m])
        n = sum(c.values())
        left = 0.0
        known = {k for k, _, _ in RXN_CATS}
        other = sum(v for k, v in c.items() if k not in known)
        for key, _, col in RXN_CATS + [("_other", "Other", OTHER)]:
            v = other if key == "_other" else c.get(key, 0)
            if not v:
                continue
            w = 100 * v / n
            a.barh(
                i, w, left=left, color=col, height=0.62, edgecolor="white", linewidth=1
            )
            if w >= 4.5:
                a.text(
                    left + w / 2,
                    i,
                    f"{v}",
                    ha="center",
                    va="center",
                    fontsize=6.5,
                    color=INSIDE.get(col, "white"),
                )
            left += w
        a.text(
            101,
            i,
            f"{100 * c.get('AGREE', 0) / n:.0f}% agree\n(n = {n:,})",
            va="center",
            fontsize=6.5,
            color=INK2,
        )
    a.set_yticks(range(len(MODELS)), [f"{m}\n{SPECIES[m]}" for m in MODELS])
    for t, m in zip(a.get_yticklabels(), MODELS):
        t.set_linespacing(1.1)
    a.invert_yaxis()
    a.set_xlim(0, 100)
    a.set_xlabel("Share of genes with a UniProt catalytic activity (%)")
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for _, _, c in RXN_CATS]
    a.legend(
        handles,
        [lab for _, lab, _ in RXN_CATS],
        ncol=3,
        frameon=False,
        fontsize=6.3,
        loc="lower left",
        bbox_to_anchor=(-0.02, 1.02),
        handlelength=1,
        columnspacing=0.8,
    )
    a.text(-0.16, 1.30, "a", transform=a.transAxes, fontweight="bold", fontsize=9)

    # b: for each EC category, the share of genes that agree at reaction level
    width = 0.19
    for j, m in enumerate(MODELS):
        x = summ[m]["sources"]["uniprot"]["ec_category_by_reaction_category"]
        for i, (ec, _) in enumerate(EC_CATS):
            row = x.get(ec, {})
            n = sum(v for k, v in row.items() if k not in OUTSIDE_FRACTION)
            ag = row.get("AGREE", 0) + row.get("AGREE_WHERE_COMPARABLE", 0)
            pct = 100 * ag / n if n else 0
            xpos = i + (j - 1.5) * width
            b.bar(
                xpos,
                pct,
                width=width * 0.92,
                color=SLOT[0] if ec != "EXACT" else AGREE,
                edgecolor=INK2 if ec == "EXACT" else SLOT[0],
                linewidth=0.4,
            )
            b.text(
                xpos,
                pct + 1.5,
                m.replace("Recon3D", "R3D"),
                rotation=90,
                ha="center",
                va="bottom",
                fontsize=5.6,
                color=INK2,
            )
    b.set_xticks(range(len(EC_CATS)), [lab for _, lab in EC_CATS])
    b.set_ylim(0, 112)
    b.set_ylabel("Agree at reaction level (%)")
    b.tick_params(axis="x", length=0)
    b.text(-0.16, 1.06, "b", transform=b.transAxes, fontweight="bold", fontsize=9)
    fig.tight_layout(h_pad=1.4)
    fig.savefig(OUT / "fig_alignment.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    fig_alignment()
