#!/usr/bin/env python
# Code release header: applies the luminal subgroup labeling rule to each luminal cluster and writes one label per cell. Methods: Luminal subgroup annotation.
# Input: the deposited luminal_cells_metadata.csv. Output: a CSV with cell_id, cluster_id, luminal_subgroup and label_rule_step.
# A luminal cluster (cluster_id) holds the luminal cells of one sample with one Cell-type annotation cluster number, after merging.
# Merging repeatedly joined the smallest cluster under 50 cells to its most correlated cluster of the sample (Pearson r of pseudobulk log2(CPM + 1)).
# It stopped when every cluster had at least 50 cells or the sample had one cluster.
# Merging needs the counts, so the script takes cluster_id as given (each cell's own cluster is in cluster_before_merge).
# The per-cluster ERG and ETV1 CPM, AR mRNA, AR and NEURO scores and NEURO means come from steps not included.
# The CNV score comes from cnv_score.R and the co-detection share from ar_ne_codetection.R. Steps follow Table 3 of the article, and the cutoffs are unrounded.
"""Usage: python luminal_labels.py luminal_cells_metadata.csv luminal_labels.csv"""
import os
import sys

import pandas as pd

# ---- Cutoffs, each with its source. High = at or above the cutoff.
ERG_CUT = 51.47405547702239            # ERG CPM: density minimum between the two highest distinct peaks, 550 clusters outside mCRPC samples
ETV1_CUT = 37.18005452107064           # ETV1 CPM: the same, for ETV1 (used below the ERG cutoff)
CNV_CUT = 0.0700420332754925           # CNV score: highest Youden index, 153 primary tumor clusters with an ETS call vs 169 reference clusters
AR_SCORE_OTSU = 0.01887588775341436    # mCRPC: Otsu cutoff over the 265 luminal clusters of mCRPC samples
NEURO1_OTSU = 0.3230434458756568       # mCRPC: Otsu cutoff over the same clusters
NEURO2_OTSU = 0.22973255556518346      # mCRPC: Otsu cutoff over the same clusters
# mCRPC baseline cutoffs, log2(CPM + 1), over the 549 baseline clusters (normal, benign, BPH, primary tumors recorded as having no prior androgen deprivation)
AR_MRNA_BASE = 4.2356285058980125      # 5th percentile of AR mRNA
NEURO1_MEAN_BASE = 1.0566932946484229  # 95th percentile of the NEURO I mean
NEURO2_MEAN_BASE = 0.9804611688347267  # 95th percentile of the NEURO II mean
CODETECTION_CUT = 0.5                  # AR+NE+: co-detection in more than half of the cluster's cells
# clusters without an ETS call outside mCRPC samples: (label below, label at or above the CNV cutoff, sample type in label_rule_step)
NON_MCRPC = {"primary_tumor": ("Tumor, low CNV", "nonETS", "primary tumor"), "benign": ("Benign", "Benign, high CNV", "benign sample"),
             "BPH": ("BPH", "BPH, high CNV", "BPH sample"), "normal": ("Normal", "Normal, high CNV", "normal sample")}
COLS = {"state": "disease_state", "cnv": "cluster_cnv_score", "erg": "cluster_erg_cpm", "etv1": "cluster_etv1_cpm",
        "ar_mrna": "cluster_ar_mrna", "ar_score": "cluster_ar_score", "neuro1": "cluster_neuro1_score", "neuro2": "cluster_neuro2_score",
        "share": "cluster_ar_ne_codetection_share", "neuro1_mean": "cluster_neuro1_mean", "neuro2_mean": "cluster_neuro2_mean"}
MCRPC_KEYS = ("cnv", "ar_mrna", "ar_score", "neuro1", "neuro2", "share", "neuro1_mean", "neuro2_mean")


def cmp(name, v, cut, dec, what):
    """('<name> <v> >= <cut> <what>' or with '<', high). Printed with dec decimals, more where rounding would hide the relation."""
    high = v >= cut
    for d in range(dec, dec + 12):
        sv, sc = f"{v:.{d}f}", f"{cut:.{d}f}"
        if (float(sv) >= float(sc)) == high:
            return f"{name} {sv} {'>=' if high else '<'} {sc} {what}", high
    sys.exit(f"cannot print {name} {v!r} against {cut!r}")


def label(u):
    """(luminal_subgroup, label_rule_step) of one luminal cluster."""
    cnv, cnv_high = cmp("CNV", u["cnv"], CNV_CUT, 4, "cutoff")
    if u["state"] != "mCRPC":  # ETS call first, then sample type and CNV
        erg, erg_high = cmp("ERG CPM", u["erg"], ERG_CUT, 1, "cutoff")
        if erg_high:
            return "ERG", erg
        etv, etv_high = cmp("ETV1 CPM", u["etv1"], ETV1_CUT, 1, "cutoff")
        if etv_high:
            return "ETV", f"{erg}; {etv}"
        low, high, word = NON_MCRPC[u["state"]]
        return (high if cnv_high else low), f"{erg}; {etv}; {word}; {cnv}"
    if not cnv_high:
        return "mCRPC, low CNV", f"mCRPC; {cnv}"
    ar, ar_high = cmp("AR mRNA", u["ar_mrna"], AR_MRNA_BASE, 3, "baseline")
    if ar_high:
        ar_state = "high"
    else:  # AR low needs a low AR score too; a high score makes AR conflicting
        score, score_high = cmp("AR score", u["ar_score"], AR_SCORE_OTSU, 3, "Otsu")
        ar, ar_state = f"{ar}; {score}", ("conflicting" if score_high else "low")
    n1, n1_high = cmp("NEURO I score", u["neuro1"], NEURO1_OTSU, 3, "Otsu")
    n2, n2_high = cmp("NEURO II score", u["neuro2"], NEURO2_OTSU, 3, "Otsu")
    ne_state = {2: "high", 1: "partial", 0: "low"}[n1_high + n2_high]
    parts = [f"mCRPC; {cnv}", f"{ar} (AR {ar_state})", f"{n1}, {n2} (NE {ne_state})"]
    if ar_state == "conflicting":
        return "Unassigned", "; ".join(parts)
    if ar_state == "high":
        if ne_state == "low":
            return "AR", "; ".join(parts)
        share = u["share"]
        more = share > CODETECTION_CUT
        dec = 2 if (float(f"{share:.2f}") > CODETECTION_CUT) == more else 4  # 4 decimals where 2 would hide the relation
        parts.append(f"co-detection {share:.{dec}f} {'>' if more else '<='} 0.5")
        return ("AR+NE+" if more else "Unassigned"), "; ".join(parts)
    if ne_state != "low":
        return ("NEPC" if ne_state == "high" else "Unassigned"), "; ".join(parts)
    m1, m1_high = cmp("NEURO I mean", u["neuro1_mean"], NEURO1_MEAN_BASE, 3, "baseline")
    m2, m2_high = cmp("NEURO II mean", u["neuro2_mean"], NEURO2_MEAN_BASE, 3, "baseline")
    parts.append(f"{m1}, {m2}")
    return ("Unassigned" if (m1_high or m2_high) else "DN"), "; ".join(parts)


def main(luminal_csv, out_csv):
    cells = pd.read_csv(luminal_csv, dtype=str, keep_default_na=False)
    if (cells.cluster_id == "").any():
        sys.exit("a cell without a cluster_id")
    per = cells.groupby("cluster_id", sort=False)[["library_id"] + list(COLS.values())]
    if (per.nunique() > 1).to_numpy().any():
        sys.exit("the cells of one cluster_id differ in library_id, disease_state or a cluster value")
    rows = {}
    for cid, r in per.first().iterrows():
        state = r[COLS["state"]]
        if state != "mCRPC" and state not in NON_MCRPC:
            sys.exit(f"{cid}: disease_state '{state}' is not in the rule")
        keys = MCRPC_KEYS if state == "mCRPC" else ("cnv", "erg", "etv1")
        if any(r[COLS[k]] == "" for k in keys):
            sys.exit(f"{cid}: an empty value among {[COLS[k] for k in keys]}")
        rows[cid] = label(dict({k: float(r[COLS[k]]) for k in keys}, state=state))
    out = cells[["cell_id", "cluster_id"]].copy()
    out["luminal_subgroup"], out["label_rule_step"] = zip(*cells.cluster_id.map(rows))
    tmp = out_csv + ".tmp"
    out.to_csv(tmp, index=False)
    os.replace(tmp, out_csv)
    print(out.luminal_subgroup.value_counts().to_string())
    print(f"{len(out)} cells, {len(rows)} clusters; cells that differ from the deposited luminal_subgroup: "
          f"{int((out.luminal_subgroup != cells.luminal_subgroup).sum())}, label_rule_step: "
          f"{int((out.label_rule_step != cells.label_rule_step).sum())}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
