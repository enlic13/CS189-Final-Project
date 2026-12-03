import argparse
import pathlib
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--input", default="results/results.csv")
ap.add_argument("--prefix", default="", help="prefix for output file names")
ap.add_argument("--label", default="", help="dataset label for figure titles")
args = ap.parse_args()

df = pd.read_csv(args.input)
fig_dir = pathlib.Path("results/figures")
fig_dir.mkdir(exist_ok=True)

keys = ["algorithm", "condition", "partial", "match", "mismatch", "gap"]
cols = ["precision", "recall", "f1", "coverage", "n_gaps", "mean_gap_len", "score"]
summary = df.groupby(keys)[cols].mean().reset_index()
summary.to_csv(f"results/{args.prefix}summary.csv", index=False)

# best config per algorithm / condition (ties: first row wins)
grp = ["algorithm", "condition", "partial"]
best = summary.loc[summary.groupby(grp)["f1"].idxmax()]
best.to_csv(f"results/{args.prefix}best_configs.csv", index=False)
print(best[grp + ["match", "mismatch", "gap", "f1"]].to_string(index=False))

# F1 heatmaps (mismatch x gap), match fixed at +1
sub = summary[summary["match"] == 1]
conds = list(df["condition"].unique())
for algo in df["algorithm"].unique():
    for partial in sorted(df["partial"].unique()):
        fig, axes = plt.subplots(1, len(conds), figsize=(3 * len(conds), 3), squeeze=False)
        for ax, cond in zip(axes[0], conds):
            d = sub[(sub.algorithm == algo) & (sub.condition == cond) & (sub.partial == partial)]
            piv = d.pivot(index="mismatch", columns="gap", values="f1")
            im = ax.imshow(piv.values, vmin=0, vmax=1, cmap="viridis")
            ax.set_xticks(range(len(piv.columns)), piv.columns)
            ax.set_yticks(range(len(piv.index)), piv.index)
            ax.set_title(cond); ax.set_xlabel("gap")
            ax.set_ylabel("mismatch" if ax is axes[0][0] else "")
        fig.suptitle(f"{args.label + ': ' if args.label else ''}{algo} alignment, {'partial' if partial else 'full-length'} similarity: mean F1 (match reward = +1)")
        fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.8)
        fig.savefig(fig_dir / f"{args.prefix}f1_{algo}_{'partial' if partial else 'full'}.png", dpi=150, bbox_inches="tight")
        plt.close(fig)
print("figures in", fig_dir)