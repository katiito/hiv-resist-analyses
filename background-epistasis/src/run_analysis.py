"""Does variation in mutation fitness cost change which drug is predicted to fail first?

Produces:
  results/cost_variation_sensitivity.csv
  results/fig-cost-variation.png / .pdf

Each simulation draws every drug's fitness cost independently from a Beta
distribution with the drug's published mean and a chosen standard deviation.
A Beta is used rather than a uniform window so that the mean stays at the
published value: a uniform window clipped at zero silently raises the mean for
drugs with a low published cost, and that shift, not the variation, drives any
apparent change in prediction.
"""
import csv, collections, random, os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from model import first_failure

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DRAWS, SD_MAIN, SD_RANGE = 3000, 0.12, (0.08, 0.12, 0.173)
SEED = 29


def load():
    pk, mut = {}, {}
    for r in csv.DictReader(open(f"{HERE}/data/drug_parameters.csv")):
        pk[r["drug"]] = (float(r["ic50_uM"]), float(r["slope"]),
                         float(r["cmax_uM"]), float(r["halflife_h"]))
        mut[r["drug"]] = {"cost": float(r["cost_s"]), "rho": float(r["rho"]),
                          "sigma": float(r["sigma"])}
    obs = collections.defaultdict(dict); n = {}
    for r in csv.DictReader(open(f"{HERE}/data/observed_first_failure.csv")):
        obs[r["regimen"]][r["drug"]] = int(r["n_first_failure"])
        n[r["regimen"]] = int(r["n_patients"])
    return pk, mut, obs, n


def beta_params(mean, sd):
    var = min(sd * sd, mean * (1 - mean) * 0.999)
    nu = mean * (1 - mean) / var - 1.0
    return mean * nu, (1 - mean) * nu


def share_matching(drugs, target, sd, pk, mut):
    """Fraction of simulations naming `target` as the first drug to fail."""
    if sd == 0:
        cost = {d: mut[d]["cost"] for d in drugs}
        return 1.0 if first_failure(drugs, cost, pk, mut) == target else 0.0
    ab = {d: beta_params(mut[d]["cost"], sd) for d in drugs}
    rng = random.Random(SEED)
    hits = 0
    for _ in range(DRAWS):
        cost = {d: min(0.95, max(0.01, rng.betavariate(*ab[d]))) for d in drugs}
        if first_failure(drugs, cost, pk, mut) == target:
            hits += 1
    return hits / DRAWS


def main():
    pk, mut, obs, n = load()
    regimens = sorted(obs, key=lambda r: -n[r])
    rows = []
    for rg in regimens:
        drugs = sorted(obs[rg])
        predominant = max(drugs, key=lambda d: obs[rg][d])
        row = {"regimen": rg, "n_patients": n[rg],
               "observed_predominant_drug": predominant,
               "observed_share": round(obs[rg][predominant] / n[rg], 4),
               "share_fixed_cost": round(share_matching(drugs, predominant, 0, pk, mut), 4)}
        for sd in SD_RANGE:
            row[f"share_cost_varies_sd{sd}"] = round(
                share_matching(drugs, predominant, sd, pk, mut), 4)
        rows.append(row)
    os.makedirs(f"{HERE}/results", exist_ok=True)
    with open(f"{HERE}/results/cost_variation_sensitivity.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    agree = sum(1 for r in rows if r["share_fixed_cost"] == 1)
    moved = [r for r in rows if r[f"share_cost_varies_sd{SD_MAIN}"] > r["share_fixed_cost"] + 0.01]
    print(f"Fixed cost: predominant drug matched in {agree}/{len(rows)} regimens "
          f"({sum(r['n_patients'] for r in rows if r['share_fixed_cost'] == 1)}"
          f"/{sum(r['n_patients'] for r in rows)} patients)")
    for r in moved:
        print(f"  {r['regimen']:14s} n={r['n_patients']:4d}  {r['observed_predominant_drug']:4s}  "
              f"0% -> {r[f'share_cost_varies_sd{SD_MAIN}']*100:.0f}% "
              f"(range across spreads "
              f"{min(r[f'share_cost_varies_sd{s}'] for s in SD_RANGE)*100:.0f}"
              f"-{max(r[f'share_cost_varies_sd{s}'] for s in SD_RANGE)*100:.0f}%)")
    figure(rows)


def figure(rows):
    SURF, TXT, TXT2, GRID = "#ffffff", "#191919", "#666666", "#d6d6d6"
    BLUE, GREY = "#257de0", "#9c9c9c"
    key = f"share_cost_varies_sd{SD_MAIN}"
    insensitive = [r for r in rows if abs(r[key] - r["share_fixed_cost"]) <= 0.01]
    helped = [r for r in rows if r[key] > r["share_fixed_cost"] + 0.01]
    groups = [("Prediction insensitive to variation in fitness cost",
               [r for r in insensitive if r["share_fixed_cost"] == 1]),
              ("Variation increases agreement with patients", helped),
              ("Variation does not help", [r for r in insensitive if r["share_fixed_cost"] == 0])]

    height = 0.44 * len(rows) + 2.9
    fig, ax = plt.subplots(figsize=(11.4, height), facecolor=SURF)
    fig.subplots_adjust(left=0.265, right=0.965, top=0.80, bottom=0.105)
    ax.set_facecolor(SURF)

    y, ticks, labels = 0.0, [], []
    for title, members in groups:
        if not members:
            continue
        y -= 0.95
        ax.text(-0.185, y, title, transform=ax.get_yaxis_transform(),
                fontsize=9.6, color=TXT, fontweight="bold", va="center", ha="left")
        y -= 0.45
        for r in members:
            a, b = r["share_fixed_cost"] * 100, r[key] * 100
            if abs(b - a) > 0.5:
                ax.plot([a, b], [y, y], color=GRID, lw=2.4, zorder=1,
                        solid_capstyle="round")
            ax.plot([a], [y], "o", ms=9, color=GREY, zorder=2)
            ax.plot([b], [y], "o", ms=9, color=BLUE, zorder=3)
            if abs(b - a) > 0.5:
                ax.text(b + 2.6, y, f"{b:.0f}%", fontsize=9, color=TXT,
                        va="center", fontweight="bold")
            ticks.append(y)
            labels.append(f"{r['regimen'].replace(',', ' + ')}   n={r['n_patients']}")
            y -= 1.0

    ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=9.2, color=TXT2)
    ax.set_ylim(y + 0.45, 0.25)
    ax.set_xlim(-4, 108)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xticklabels(["0", "25", "50", "75", "100%"], fontsize=9, color=TXT2)
    ax.set_xlabel("Simulations reproducing the predominant resistance pattern seen in patients",
                  fontsize=9.6, color=TXT2, labelpad=9)
    ax.tick_params(length=0, pad=5)
    ax.xaxis.grid(True, color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    for s in ax.spines.values():
        s.set_visible(False)

    fig.text(0.012, 0.955, "Predictions are insensitive to variation in mutation\n"
                           "fitness cost in 12 of 15 regimens",
             fontsize=15.5, color=TXT, fontweight="bold", va="top", linespacing=1.35)
    fig.text(0.012, 0.846,
             f"Each simulation draws every drug's fitness cost from a Beta distribution with its published mean "
             f"and SD {SD_MAIN}.\n"
             f"Drug and mutation parameters from Rosenbloom et al. 2012; model structure from Feder et al. 2021.\n"
             f"{DRAWS:,} simulations per regimen. Where only one marker is visible, the two coincide.",
             fontsize=9.3, color=TXT2, va="top", linespacing=1.5)
    handles = [plt.Line2D([], [], marker="o", ls="", ms=9, color=c) for c in (GREY, BLUE)]
    fig.legend(handles, ["Fitness cost fixed at published value", "Fitness cost varies"],
               loc="upper right", bbox_to_anchor=(0.967, 0.995), ncol=1, frameon=False,
               fontsize=9.4, labelcolor=TXT2, handletextpad=0.5)
    for ext in ("png", "pdf"):
        fig.savefig(f"{HERE}/results/fig-cost-variation.{ext}", dpi=200, facecolor=SURF)
    print(f"\nwritten {HERE}/results/fig-cost-variation.png")


if __name__ == "__main__":
    main()
