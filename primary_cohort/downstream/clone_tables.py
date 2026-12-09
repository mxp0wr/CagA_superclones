# =====================================================================
#  MARK Exp1 - clone-level tidy tables.
#  Each table is one groupby over the cell table: cells -> clones ->
#  clone x compartment -> compartment.
# =====================================================================
import numpy as np
import pandas as pd

ORGAN_ORDER = ["STO", "INT", "COL", "PP", "MLN"]


# ------------------------------------------------------------------ 0. cells
def tcr_obs(adata, cols=("clone_id", "mouse", "organ", "celltype",
                         "leiden", "compartment")):
    """Cell-level frame: one row per cell that carries a clonotype.

    clone_id is kept as a plain string so it can be merged/joined freely;
    the grouping columns stay categorical so they keep their plot order.
    """
    obs = adata.obs.loc[:, [c for c in cols if c in adata.obs]].copy()
    obs = obs.loc[obs["clone_id"].notna()].copy()
    obs["clone_id"] = obs["clone_id"].astype(str)
    for c in obs.select_dtypes("category"):
        obs[c] = obs[c].cat.remove_unused_categories()
    return obs


def _wide(obs, col, prefix="", key="clone_id"):
    """key x category count matrix."""
    return (obs.groupby([key, col], observed=True)
               .size().unstack(fill_value=0)
               .rename(columns=lambda c: f"{prefix}{c}"))


def _mode(counts):
    """(most frequent column label, its fraction of the row total)."""
    return counts.idxmax(axis=1), counts.max(axis=1) / counts.sum(axis=1)


# --------------------------------------------- 1. hashtag spillover correction
def correct_hashtag_spillover(adata, max_minority_frac=0.25,
                              clone_key="clone_id", mouse_key="mouse",
                              new_key="mouse_corrected"):
    """Move every cell of a clone to the mouse holding the majority of it.

    Hashtag multiplexing pools the 4 mice inside ONE 10x reaction, so a small
    fraction of cells is mis-assigned (ambient HTO, droplet doublets).  A
    clonotype is a single-mouse object, so the majority mouse wins -- but only
    when the minority is small enough to be spillover rather than a genuinely
    shared (public) clone, and only when there is no tie.

    Writes `new_key` into adata.obs (the original `mouse_key` is preserved so
    the correction stays auditable) and returns a per-clone QC frame.
    """
    obs = adata.obs
    ct = (obs.groupby([clone_key, mouse_key], observed=True)
             .size().unstack(fill_value=0))
    tot, win_n = ct.sum(axis=1), ct.max(axis=1)
    winner = ct.idxmax(axis=1)
    minority = 1 - win_n / tot
    tied = ct.eq(win_n, axis=0).sum(axis=1) > 1

    reassign = (~tied) & (minority <= max_minority_frac)
    new = obs[clone_key].astype(str).map(winner.where(reassign))
    adata.obs[new_key] = pd.Categorical(
        new.fillna(obs[mouse_key].astype(str)),
        categories=list(obs[mouse_key].cat.categories))

    moved = (tot - win_n).where(reassign, 0).astype(int)
    print(f"clones {len(ct)} | reassigned {int(reassign.sum())} | "
          f"ties left untouched {int(tied.sum())} | "
          f"cells moved {int(moved.sum())} "
          f"({100 * moved.sum() / adata.n_obs:.2f}% of cells)")
    return pd.DataFrame({"n_cells": tot, "mouse": winner,
                         "minority_frac": minority, "n_moved": moved,
                         "tied": tied, "corrected": reassign}
                        ).sort_values("n_moved", ascending=False)


# ------------------------------------------------------- 2. one row per clone
def clone_summary(obs, celltype_col="celltype", organ_col="organ",
                  mouse_col="mouse", cluster_col="leiden"):
    """ONE ROW PER CLONE.

    n_cells                    cells of the clone in the whole dataset
    n_CD4 / n_CD8 / n_DPT      celltype composition
    lineage / lineage_purity   majority celltype -- use this, not the per-cell
                               label: a clone is one lineage, the per-cell
                               CD4/CD8/DPT call is noisy
    mouse / mouse_purity       majority mouse; purity < 1 == hashtag spillover
    n_STO / n_INT / ...        cells per organ
    n_organs / organs          breadth of dissemination
    top_leiden / leiden_purity majority transcriptional cluster
    """
    ct, org = _wide(obs, celltype_col, "n_"), _wide(obs, organ_col, "n_")
    mou, leid = _wide(obs, mouse_col), _wide(obs, cluster_col)

    out = pd.DataFrame({"n_cells": obs.groupby("clone_id", observed=True).size()})
    out = out.join(ct).join(org)
    out["lineage"], out["lineage_purity"] = _mode(ct)
    out["lineage"] = out["lineage"].str.removeprefix("n_")
    out["mouse"], out["mouse_purity"] = _mode(mou)
    out["top_leiden"], out["leiden_purity"] = _mode(leid)

    present = org.gt(0)
    present.columns = [c.removeprefix("n_") for c in present.columns]
    out["n_organs"] = present.sum(axis=1)
    out["organs"] = present.apply(
        lambda r: "|".join(present.columns[r.to_numpy()]), axis=1)
    return out.sort_values("n_cells", ascending=False)


# ------------------------------------- 3. one row per clone x compartment
def clone_freq(obs, by=("mouse", "organ"), within=None, min_cells=1):
    """LONG/TIDY: one row per clone x compartment that actually holds cells.

    by      compartment definition, e.g. ("mouse", "organ")
    within  population the percentages refer to; defaults to `by`.
            e.g. ("mouse", "organ", "lineage") -> "% of that organ's CD8 pool"

    n_cells / n_compartment / pct / rank (1 = largest) / cum_pct
    """
    by = list(by)
    within = list(within) if within is not None else by
    keys = list(dict.fromkeys(by + within))

    df = (obs.groupby(keys + ["clone_id"], observed=True)
             .size().rename("n_cells").reset_index())
    df = df.loc[df["n_cells"] >= min_cells]

    df["n_compartment"] = df.groupby(within, observed=True)["n_cells"].transform("sum")
    df["pct"] = 100 * df["n_cells"] / df["n_compartment"]
    df["rank"] = (df.groupby(within, observed=True)["n_cells"]
                    .rank(method="first", ascending=False).astype(int))
    df = df.sort_values(within + ["rank"], ignore_index=True)
    df["cum_pct"] = df.groupby(within, observed=True)["pct"].cumsum()
    return df


# ------------------------------------------- 4. one row per compartment
def compartment_stats(freq, within=("mouse", "organ")):
    """ONE ROW PER COMPARTMENT: depth, richness and dominance.

    `freq` must be a clone_freq() built with the same `within`.
    clonality = 1 - normalised Shannon entropy (0 = even, 1 = monoclonal).
    n_clones / shannon / evenness are strongly depth-dependent -- compare them
    only after rarefy() to a common n_cells.
    """
    def _agg(d):
        p = np.sort(d["n_cells"].to_numpy(float))[::-1]
        p = p / p.sum()
        n = p.size
        shannon = -(p * np.log(p)).sum()
        asc, idx = p[::-1], np.arange(1, n + 1)
        return pd.Series({
            "n_cells": int(d["n_cells"].sum()),
            "n_clones": n,
            "top1_pct": 100 * p[0],
            "top3_pct": 100 * p[:3].sum(),
            "top10_pct": 100 * p[:10].sum(),
            "pct_in_expanded": 100 * p[p * d["n_cells"].sum() > 1].sum(),
            "shannon": shannon,
            "evenness": shannon / np.log(n) if n > 1 else np.nan,
            "clonality": 1 - shannon / np.log(n) if n > 1 else np.nan,
            "simpson": (p ** 2).sum(),
            "gini": 2 * (idx * asc).sum() / n - (n + 1) / n,
        })
    return (freq.groupby(list(within), observed=True)
                .apply(_agg, include_groups=False).reset_index())


def rarefy(obs, within=("mouse", "organ"), n=None, n_boot=100, seed=0):
    """Depth-matched compartment_stats: subsample every compartment to the
    same number of cells `n_boot` times and average.  Use this whenever you
    compare richness or diversity ACROSS organs (STO holds 1309-2078 cells,
    PP/MLN only 304-367, so raw n_clones/shannon are not comparable)."""
    rng = np.random.default_rng(seed)
    within = list(within)
    sizes = obs.groupby(within, observed=True).size()
    n = int(sizes.min()) if n is None else int(n)

    reps = []
    for b in range(n_boot):
        sub = (obs.groupby(within, observed=True, group_keys=False)
                  .apply(lambda d: d.sample(n, random_state=rng.integers(1 << 31)),
                         include_groups=False))
        sub = sub.join(obs[within])          # apply dropped the group columns
        reps.append(compartment_stats(clone_freq(sub, by=within), within).assign(boot=b))
    allreps = pd.concat(reps, ignore_index=True)
    num = allreps.select_dtypes("number").columns.drop("boot")
    out = allreps.groupby(within, observed=True)[list(num)].agg(["mean", "std"])
    out.columns = [f"{a}_{b}" for a, b in out.columns]
    return out.reset_index().assign(rarefied_to=n)


# --------------------------- 5. figure table for the main claim
def track_clones(obs, clones, anchor_organ="STO", lineage="CD8", top_n=3,
                 organ_order=ORGAN_ORDER, mouse_col="mouse"):
    """The main-finding table: take the `top_n` largest `lineage` clones of
    `anchor_organ` in each mouse and report where else they are found.

    Returns one row per (mouse x anchor clone x organ), zero-filled where the
    clone is absent -- ready for a heatmap, slope chart or stacked bar."""
    freq = clone_freq(obs, by=(mouse_col, "organ"))
    freq[mouse_col] = freq[mouse_col].astype(str)
    freq["organ"] = freq["organ"].astype(str)

    anchors = (freq.loc[freq["organ"] == anchor_organ]
                   .join(clones["lineage"], on="clone_id")
                   .loc[lambda d: d["lineage"] == lineage]
                   .sort_values("rank")
                   .groupby(mouse_col, observed=True).head(top_n)
                   [[mouse_col, "clone_id", "lineage", "rank"]]
                   .rename(columns={"rank": f"rank_in_{anchor_organ}"}))

    grid = anchors.merge(pd.DataFrame({"organ": list(organ_order)}), how="cross")
    out = (grid.merge(freq.drop(columns="cum_pct"),
                      on=[mouse_col, "organ", "clone_id"], how="left")
               .fillna({"n_cells": 0, "pct": 0.0}))
    out["n_compartment"] = out.groupby([mouse_col, "organ"])["n_compartment"].transform("max")
    out["organ"] = pd.Categorical(out["organ"], organ_order, ordered=True)
    return out.sort_values([mouse_col, f"rank_in_{anchor_organ}", "organ"],
                           ignore_index=True)
