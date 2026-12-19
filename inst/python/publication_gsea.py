"""Study-specific preranked GSEA. Input rows retain S6 order for pandas ties."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd


def score(weights, positions):
    selected = weights[positions]
    if selected.sum() == 0:
        raise ValueError("Zero total weight in sampled set")
    increments = selected / selected.sum()
    misses = (positions - np.arange(len(positions))) / (len(weights) - len(positions))
    cumulative = increments.cumsum()
    high = (cumulative - misses).max()
    low = (cumulative - increments - misses).min()
    return high if abs(high) >= abs(low) else low


def analyze(folder, stage, draws):
    frame = pd.read_csv(folder / "values.csv", float_precision="round_trip")
    values = frame.iloc[:, 1:7].to_numpy() + 1.0
    frame["logFC"] = values[:, :3].mean(1) - values[:, 3:].mean(1)
    frame = frame.sort_values("logFC", ascending=False, kind="quicksort")
    w = frame.logFC.abs().to_numpy()
    members = pd.read_csv(folder / "members.csv", dtype=str)
    curves, summary, hits = {}, [], []
    for term, group in members.groupby("term", sort=False):
        mask = frame.ID.isin(group.protein).to_numpy()
        n, k = len(w), int(mask.sum())
        if not 0 < k < n or not w[mask].sum():
            raise ValueError(f"No informative ranked hits for {term} in {stage}")
        curve = np.where(mask, w / w[mask].sum(), -1.0 / (n-k)).cumsum()
        curves[term] = curve
        peak = curve.argmax() if curve.max() >= -curve.min() else curve.argmin()
        es = curve[peak]
        pos = np.flatnonzero(mask)
        core = pos <= peak if es >= 0 else pos >= peak
        hits.append(pd.DataFrame(dict(stage=stage, term=term, ID=frame.ID.to_numpy()[pos],
            rank=pos+1, logFC=frame.logFC.to_numpy()[pos],
            adjusted=frame.adjusted.to_numpy()[pos], leading_edge=core)))
        nes = p = np.nan
        if draws:
            rng = np.random.default_rng(42)
            null = np.array([score(w, np.sort(rng.choice(n, k, replace=False))) for _ in range(draws)])
            tail = null >= es if es >= 0 else null <= es
            same = null[null >= 0] if es >= 0 else null[null < 0]
            if same.size and same.mean():
                nes = es / abs(same.mean())
            p = (1 + tail.sum()) / (1 + draws)
        summary.append(dict(stage=stage, term=term, ranked=n, hits=k, leading_edge=core.sum(),
                            ES=es, NES=nes, P=p, permutations=draws))
    pd.DataFrame(curves).to_csv(folder / "curves.csv", index=False)
    pd.concat(hits).to_csv(folder / "hits.csv", index=False)
    pd.DataFrame(summary).to_csv(folder / "summary.csv", index=False)
    (folder / "versions.txt").write_text(f"Python {sys.version.split()[0]} numpy {np.__version__} pandas {pd.__version__}")


if __name__ == "__main__":
    analyze(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]))
