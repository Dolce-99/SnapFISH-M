#!/usr/bin/env python
"""SnapFISH-M: identify three-way chromatin contacts from multiplexed DNA FISH data.

For every triplet of imaged segments (a, b, c) SnapFISH-M computes two statistics from the same chromosome copies:
  x1  local-enrichment statistic: probability, under a trivariate Gaussian fitted to the three log(distance / local
      background) values across copies, that all three segment pairs are closer than their local background
  x2  event rate: proportion of copies in which all three pairwise distances are below the distance threshold
      (200 nm) AND below their local background
Both are converted to z-scores among triplets with the same 1D distance pair (b - a, c - b), combined into one
z-score, tested, and adjusted for multiple testing.  Triplet candidates are then reduced to summits.

Segments are indexed by their position on the grid of the resolution (--step), so every index difference is a genomic
distance; a bin of the grid without a segment is kept as a segment without data.

Usage:
    python SnapFISH-M.py --coordir COOR.txt --anndir ANN.txt --outdir OUT --dataname NAME

See README.md for the input and output formats.
"""
import argparse
import os
import sys
import time
import warnings
from itertools import combinations
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.special import ndtr, ndtri, owens_t
from scipy.stats import norm

__version__ = "1.0.0"

# ----------------------------------------------------------------------------------------------------------------------
# Fixed parameters of the method (the thresholds a user may want to change are command-line arguments)
MIN_GAP = 3                 # a < b < c with b - a >= MIN_GAP and c - b >= MIN_GAP bins of the resolution grid
MIN_COVERAGE = 0.05         # a triplet is testable if its distances and local backgrounds are available in >= 5% of copies
MIN_GROUP = 10              # groups of triplets with the same 1D distance pair need at least this many triplets
TRIM = 0.05                 # proportion of the highest values removed before the mean and SD of a group are computed
RING_INNER, RING_OUTER = 1, 2   # local neighborhood: pairs within RING_OUTER bins, excluding those within RING_INNER (bin = resolution)
RING_MIN_PAIRS = 8          # the local neighborhood must hold at least 8 of its 16 segment pairs
RING_MAX_MISSING = 2 / 3    # local background is missing in a copy if more than 2/3 of the neighborhood is missing
MEDIAN_FACTOR = 2.0         # criterion 2: median distance of each pair < MEDIAN_FACTOR x adjacent-segment distance
MIN_PROPORTION = 0.02       # criterion 3: all three distances below the threshold in more than 2% of copies
MIN_EVENT_COPIES = 5        # criterion 4: co-proximity event observed in at least 5 copies
NEIGHBOR_RADIUS = 1         # candidates within 1 segment at all three anchors are neighbors (clusters)
SUMMIT_RADIUS = 2           # candidates within 2 bins of a summit at all three anchors are removed
CHUNK_CELLS = 2e6           # triplets x copies processed at a time (keeps the temporary arrays small)

_GLX, _GLW = np.polynomial.legendre.leggauss(64)


def _round6(x):
    """Round to 6 significant digits.  The statistics are rounded before they are normalized, as in the analysis of the
    SnapFISH-M paper; this also makes the calls independent of floating-point noise."""
    x = np.asarray(x, dtype=float)
    out = np.full(x.shape, np.nan)
    ok = np.isfinite(x)
    out[ok] = np.char.mod("%.6g", x[ok]).astype(float)
    return out


# ----------------------------------------------------------------------------------------------------------------------
# Trivariate normal orthant probability
def _bvn(h, k, r):
    """P(X < h, Y < k) for a standard bivariate normal with correlation r (Owen's T function)."""
    h = np.where(h == 0, 1e-12, h)
    k = np.where(k == 0, 1e-12, k)
    r = np.clip(r, -0.999999, 0.999999)
    s = np.sqrt(1 - r * r)
    ah = (k - r * h) / (h * s)
    ak = (h - r * k) / (k * s)
    beta = np.where(h * k < 0, 0.5, 0.0)
    return np.clip(0.5 * ndtr(h) + 0.5 * ndtr(k) - owens_t(h, ah) - owens_t(k, ak) - beta, 0, 1)


def orthant_probability(mu, S):
    """P(X1 < 0, X2 < 0, X3 < 0) for X ~ N(mu, S); mu has shape (T, 3), S has shape (T, 3, 3).

    The integral is reduced to one dimension by conditioning on the variable with the smallest standardised
    bound and evaluated with 64-node Gauss-Legendre quadrature."""
    sd = np.sqrt(np.einsum("tii->ti", S))
    h = -mu / sd
    R = S / (sd[:, :, None] * sd[:, None, :])
    o = np.argsort(h, axis=1)
    h = np.take_along_axis(h, o, 1)
    R = R[np.arange(len(R))[:, None, None], o[:, :, None], o[:, None, :]]
    r12, r13, r23 = [np.clip(R[:, i, j], -0.999999, 0.999999) for i, j in ((0, 1), (0, 2), (1, 2))]
    s2, s3 = np.sqrt(1 - r12 ** 2), np.sqrt(1 - r13 ** 2)
    rho = (r23 - r12 * r13) / (s2 * s3)
    U = ndtr(h[:, 0])
    u = U[:, None] * (_GLX[None, :] + 1) / 2
    x = ndtri(np.clip(u, 1e-300, 1 - 1e-16))
    f = _bvn((h[:, 1:2] - r12[:, None] * x) / s2[:, None], (h[:, 2:3] - r13[:, None] * x) / s3[:, None], rho[:, None])
    return np.clip(U / 2 * (f * _GLW[None, :]).sum(1), 0, 1)


# ----------------------------------------------------------------------------------------------------------------------
# Distances and local background
def grid_annotation(ann, step):
    """Place the segments of one chromosome on the grid of `step` bp that starts at the first segment.

    The index of a segment is its position on this grid, so that index differences are genomic distances.  A bin of the
    grid without a segment in the annotation keeps its index and is a segment without data (missing in every copy);
    the following segments are not shifted.  Returns one row per bin: pos (None for a bin without segment), start, end."""
    ann = ann.sort_values("start").reset_index(drop=True)
    start = ann["start"].values.astype(float)
    u = np.rint((start - start[0]) / step).astype(int)
    if len(np.unique(u)) < len(u):
        raise ValueError(f"two segments are less than one bin of {step:g} bp apart; --step is larger than the distance between adjacent segments")
    L = int(u[-1]) + 1
    if L > max(20 * len(ann), 200):
        raise ValueError(f"{len(ann)} segments span {L} bins of {step:g} bp; check --step (the distance between adjacent segments in bp)")
    grid = pd.DataFrame({"pos": np.full(L, None, dtype=object), "start": np.rint(start[0] + np.arange(L) * step).astype(np.int64),
                         "end": np.rint(start[0] + (np.arange(L) + 1) * step).astype(np.int64)})
    grid.loc[u, "pos"] = ann["pos"].values
    grid.loc[u, "start"] = ann["start"].values
    grid.loc[u, "end"] = ann["end"].values
    return grid


def pairwise_distances(coor, grid):
    """Euclidean distance of every segment pair in every chromosome copy.

    coor: columns cell_id, pos, x, y, z (one row per detected segment per copy); grid: output of grid_annotation.
    Returns the pair indices I < J (grid indices) and the distance matrix D with shape (pairs, copies); a segment that
    is not detected in a copy, and a bin without segment, give NaN."""
    seg_index = {p: i for i, p in enumerate(grid["pos"].values) if p is not None}
    copies = np.unique(coor["cell_id"].values)
    copy_index = {c: k for k, c in enumerate(copies)}
    ok = coor[["x", "y", "z"]].notna().all(axis=1) & coor["pos"].isin(list(seg_index))
    sub = coor[ok]
    X = np.full((len(copies), len(grid), 3), np.nan)
    X[sub["cell_id"].map(copy_index).values, sub["pos"].map(seg_index).values] = sub[["x", "y", "z"]].values
    I, J = np.array(list(combinations(range(len(grid)), 2))).T
    D2 = np.zeros((len(I), len(copies)))
    for axis in range(3):
        D2 += ((X[:, I, axis] - X[:, J, axis]) ** 2).T
    return I, J, np.sqrt(D2), len(copies)


def local_background(D, I, J, L):
    """Local background distance of every segment pair in every copy (same shape as D).

    Segments are indexed on the grid, so index differences are genomic distances in bins.  The local neighborhood of
    the pair (i, j) holds the pairs (i', j') with both segments within RING_OUTER bins of i and j, without the pairs
    with both segments within RING_INNER bins (a 5 x 5 block without its central 3 x 3 block).  The local background is
    the mean distance of the neighborhood pairs measured in that copy; bins without a segment count as missing."""
    pair_id = -np.ones((L, L), dtype=int)
    pair_id[I, J] = np.arange(len(I))
    gbins = np.abs(np.arange(L)[:, None] - np.arange(L)[None, :])
    near = [np.where(gbins[i] <= RING_OUTER)[0] for i in range(L)]
    core = gbins <= RING_INNER
    B = np.full_like(D, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        for p in range(len(I)):
            i, j = I[p], J[p]
            A1, A2 = np.meshgrid(near[i], near[j], indexing="ij")
            keep = (A1 < A2) & ~(core[i][A1] & core[j][A2])
            ring = np.sort(pair_id[A1[keep], A2[keep]])
            if len(ring) < RING_MIN_PAIRS:
                continue
            X = D[ring]
            m = np.nanmean(X, axis=0)
            m[np.isnan(X).sum(axis=0) > len(ring) * RING_MAX_MISSING] = np.nan
            B[p] = m
    return B


# ----------------------------------------------------------------------------------------------------------------------
# Statistics of every testable triplet
def triplet_statistics(D, B, I, J, L, n_copies, dist):
    """Table of testable triplets (segment indices a < b < c into the sorted annotation) with the two statistics."""
    with np.errstate(divide="ignore", invalid="ignore"):
        E = np.log(D) - np.log(B)
    E[~np.isfinite(E)] = np.nan
    pair_id = -np.ones((L, L), dtype=int)
    pair_id[I, J] = np.arange(len(I))
    T = np.array([(a, b, c) for a in range(L) for b in range(a + MIN_GAP, L) for c in range(b + MIN_GAP, L)], dtype=int).reshape(-1, 3)
    if len(T) == 0:
        return pd.DataFrame()
    Ix = np.stack([pair_id[T[:, 0], T[:, 1]], pair_id[T[:, 0], T[:, 2]], pair_id[T[:, 1], T[:, 2]]], axis=1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        med = np.nanmedian(D, axis=1)
    fin = np.isfinite(E)
    E0 = np.where(fin, E, 0.0)
    Dok = np.isfinite(D)
    close = (D < dist) & Dok
    close_fin = close & fin
    n = len(T)
    x1 = np.full(n, np.nan)
    prop = np.full(n, np.nan)
    M = np.zeros(n, dtype=int)
    K = np.zeros(n, dtype=int)
    chunk = max(50, int(CHUNK_CELLS // max(n_copies, 1)))
    for s0 in range(0, n, chunk):
        Jx = Ix[s0:s0 + chunk]
        sl = slice(s0, s0 + chunk)
        m = fin[Jx[:, 0]] & fin[Jx[:, 1]] & fin[Jx[:, 2]]           # copies with all three distances and backgrounds
        Mc = m.sum(axis=1)
        M[sl] = Mc
        # local-enrichment statistic: orthant probability of the fitted trivariate Gaussian
        nn = np.maximum(Mc, 2).astype(float)
        X0 = [np.where(m, E0[Jx[:, e]], 0.0) for e in range(3)]
        mu = np.stack([x.sum(axis=1) / nn for x in X0], axis=1)
        S = np.empty((len(Jx), 3, 3))
        for i in range(3):
            for j in range(i, 3):
                S[:, i, j] = S[:, j, i] = ((X0[i] * X0[j]).sum(axis=1) - nn * mu[:, i] * mu[:, j]) / (nn - 1)
        S += 1e-6 * np.eye(3)[None]
        with np.errstate(divide="ignore", invalid="ignore"):
            x1[sl] = orthant_probability(mu, S)
        # event: all three distances below the threshold and below the local background in the same copy
        local = m & (E0[Jx[:, 0]] < 0) & (E0[Jx[:, 1]] < 0) & (E0[Jx[:, 2]] < 0)
        K[sl] = (local & close_fin[Jx[:, 0]] & close_fin[Jx[:, 1]] & close_fin[Jx[:, 2]]).sum(axis=1)
        # proportion of copies with all three distances below the threshold (no local background needed)
        nv = (Dok[Jx[:, 0]] & Dok[Jx[:, 1]] & Dok[Jx[:, 2]]).sum(axis=1)
        nc = (close[Jx[:, 0]] & close[Jx[:, 1]] & close[Jx[:, 2]]).sum(axis=1)
        prop[sl] = np.where((nv > 0) & (nv >= MIN_COVERAGE * n_copies), nc / np.maximum(nv, 1), np.nan)
    df = pd.DataFrame({"a": T[:, 0], "b": T[:, 1], "c": T[:, 2], "n_copies": M, "local_enrichment": _round6(x1), "n_event_copies": K,
                       "prop_close": _round6(prop), "median_ab": _round6(med[Ix[:, 0]]), "median_ac": _round6(med[Ix[:, 1]]),
                       "median_bc": _round6(med[Ix[:, 2]])})
    df = df[(df["n_copies"] >= MIN_COVERAGE * n_copies) & df["local_enrichment"].notna()].reset_index(drop=True)
    df["event_rate"] = df["n_event_copies"] / df["n_copies"]
    return df


# ----------------------------------------------------------------------------------------------------------------------
# Normalization and testing
def benjamini_hochberg(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = p[order] / (np.arange(1, n + 1) / float(n))
    q = np.minimum.accumulate(q[::-1])[::-1]
    q[q > 1] = 1
    out = np.empty(n)
    out[order] = q
    return out


def group_scores(values, groups):
    """z-score, one-sided P-value and Benjamini-Hochberg FDR of `values` within each group.

    Mean and SD of a group are computed after removing its top TRIM proportion; groups with fewer than MIN_GROUP
    finite values are not scored (NaN)."""
    z = np.full(len(values), np.nan)
    p = np.full(len(values), np.nan)
    q = np.full(len(values), np.nan)
    for idx in pd.Series(np.arange(len(values))).groupby(groups).groups.values():
        idx = np.asarray(idx)
        x = values[idx]
        ok = np.isfinite(x)
        if ok.sum() < MIN_GROUP:
            continue
        xo = x[ok]
        k = round(TRIM * len(xo))
        rest = np.sort(xo)[::-1][k:] if k > 0 else xo
        center, scale = np.mean(rest), np.std(rest)
        if not scale > 0:
            continue
        zz = (xo - center) / scale
        pp = norm.sf(zz)
        z[idx[ok]] = zz
        p[idx[ok]] = pp
        q[idx[ok]] = benjamini_hochberg(pp)
    return z, p, q


def call_candidates(df, adjacent_distance, fdr):
    """Adds z1, z2, z, p_value, FDR and the candidate flag to the table of testable triplets."""
    groups = ((df["b"] - df["a"]).astype(str) + "-" + (df["c"] - df["b"]).astype(str)).values
    z1, _, _ = group_scores(df["local_enrichment"].values.astype(float), groups)
    z2, _, _ = group_scores(df["event_rate"].values.astype(float), groups)
    z, p, q = group_scores((z1 + z2) / np.sqrt(2), groups)
    df = df.copy()
    df["z1"], df["z2"], df["z"], df["p_value"], df["FDR"] = z1, z2, z, p, q
    limit = MEDIAN_FACTOR * adjacent_distance
    df["pass_distance_filter"] = ((df["median_ab"] < limit) & (df["median_ac"] < limit) & (df["median_bc"] < limit)).values
    with np.errstate(invalid="ignore"):
        df["candidate"] = (df["pass_distance_filter"].values & np.nan_to_num(q < fdr, nan=False)
                           & np.nan_to_num(df["prop_close"].values > MIN_PROPORTION, nan=False)
                           & (df["n_event_copies"].values >= MIN_EVENT_COPIES))
    return df


# ----------------------------------------------------------------------------------------------------------------------
# Summits
def call_summits(cand, singleton_fdr):
    """cand: candidates with a, b, c, FDR, z.  Adds cluster_id, cluster_size, is_summit and summit_type.

    Candidates within NEIGHBOR_RADIUS bins at all three anchors are neighbors; connected candidates form a
    cluster.  In a cluster of two or more candidates the candidate with the lowest FDR (ties: higher z) is a summit,
    the candidates within SUMMIT_RADIUS bins of it at all three anchors are removed, and the step is repeated.
    A cluster of one candidate (singleton) is a summit only if its FDR is below singleton_fdr."""
    cand = cand.reset_index(drop=True).copy()
    P = cand[["a", "b", "c"]].values.astype(int)
    n = len(cand)
    comp = -np.ones(n, dtype=int)
    key = {tuple(t): i for i, t in enumerate(P)}
    r = range(-NEIGHBOR_RADIUS, NEIGHBOR_RADIUS + 1)
    offsets = [(i, j, k) for i in r for j in r for k in r if (i, j, k) != (0, 0, 0)]
    n_comp = 0
    for s in range(n):
        if comp[s] >= 0:
            continue
        stack = [s]
        comp[s] = n_comp
        while stack:
            v = stack.pop()
            for o in offsets:
                u = key.get((P[v][0] + o[0], P[v][1] + o[1], P[v][2] + o[2]))
                if u is not None and comp[u] < 0:
                    comp[u] = n_comp
                    stack.append(u)
        n_comp += 1
    size = np.bincount(comp, minlength=n_comp)[comp] if n else np.array([], dtype=int)
    is_summit = np.zeros(n, dtype=bool)
    if n:
        order = np.lexsort((P[:, 2], P[:, 1], P[:, 0], -np.nan_to_num(cand["z"].values, nan=-99), cand["FDR"].values))
        for c in range(n_comp):
            idx = order[comp[order] == c]
            if len(idx) == 1:
                is_summit[idx[0]] = True
                continue
            alive = np.ones(len(idx), dtype=bool)
            while alive.any():
                s = idx[np.where(alive)[0][0]]
                is_summit[s] = True
                alive &= np.abs(P[idx] - P[s]).max(axis=1) > SUMMIT_RADIUS
    singleton = size == 1
    final = is_summit & (~singleton | (cand["FDR"].values < singleton_fdr)) if n else is_summit
    cand["cluster_id"] = comp + 1
    cand["cluster_size"] = size
    cand["is_summit"] = final
    cand["summit_type"] = np.where(~final, "", np.where(singleton, "singleton", "cluster")) if n else []
    return cand


# ----------------------------------------------------------------------------------------------------------------------
# One chromosome (imaged locus)
OUT_COLUMNS = ["chr", "a", "b", "c", "a_start", "a_end", "b_start", "b_end", "c_start", "c_end", "n_copies", "local_enrichment",
               "event_rate", "n_event_copies", "prop_close", "z1", "z2", "z", "p_value", "FDR"]
CAND_COLUMNS = OUT_COLUMNS + ["cluster_id", "cluster_size", "is_summit", "summit_type"]


def run_chromosome(args):
    chrom, coor, ann, dist, fdr, singleton_fdr, step, write_all = args
    t0 = time.time()
    log = []
    empty = pd.DataFrame(columns=CAND_COLUMNS)
    summary = {"chr": chrom, "segments": len(ann), "bins_without_segment": 0, "copies": coor["cell_id"].nunique(), "resolution_bp": np.nan, "adjacent_distance": np.nan,
               "testable_triplets": 0, "triplets_passing_distance_filter": 0, "candidates": 0, "summits": 0, "singleton_summits": 0}
    if ann["pos"].duplicated().any():
        raise ValueError(f"chr {chrom}: duplicated `pos` in the annotation file")
    if len(ann) < 2 * MIN_GAP + 1:
        log.append(f"chr {chrom}: {len(ann)} segments, fewer than the {2 * MIN_GAP + 1} needed for a testable triplet; skipped")
        return summary, empty, None, log
    ndup = int(coor.duplicated(["cell_id", "pos"]).sum())
    if ndup:
        log.append(f"chr {chrom}: {ndup} rows repeat a (cell_id, pos) combination; the last row of each is used")
    spacing = np.diff(np.sort(ann["start"].values.astype(float)))
    if step is not None:
        resolution = float(step)
    else:                                                     # not given: median spacing of consecutive segments, which
        resolution = float(np.median(spacing))                # is not affected by segments missing from the annotation
        if spacing.min() != spacing.max():
            log.append(f"chr {chrom}: consecutive segments are {spacing.min():.0f} to {spacing.max():.0f} bp apart; "
                       f"resolution set to the median, {resolution:.0f} bp (use --step to set it)")
    if not resolution > 0:
        raise ValueError(f"chr {chrom}: the resolution must be positive (check --step and the start positions of the annotation)")
    n_segments = len(ann)
    ann = grid_annotation(ann, resolution)                    # from here on: one row per bin of the grid, index = bin
    if len(ann) > n_segments:
        log.append(f"chr {chrom}: {len(ann) - n_segments} of the {len(ann)} bins of {resolution:.0f} bp between the first and the last segment have no "
                   f"segment in the annotation; they are kept as segments without data")
    I, J, D, n_copies = pairwise_distances(coor, ann)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        adjacent = float(np.nanmean(np.nanmedian(D[J - I == 1], axis=0)))
    summary.update({"resolution_bp": resolution, "adjacent_distance": adjacent, "bins_without_segment": len(ann) - n_segments})
    if not np.isfinite(adjacent):
        log.append(f"chr {chrom}: no adjacent segments detected in the same copy; skipped")
        return summary, empty, None, log
    if adjacent < 5 or adjacent > 5000:
        log.append(f"chr {chrom}: the median distance between adjacent segments is {adjacent:.3g}; coordinates must be in nm")
    B = local_background(D, I, J, len(ann))
    df = triplet_statistics(D, B, I, J, len(ann), n_copies, dist)
    if len(df) == 0:
        log.append(f"chr {chrom}: no testable triplet")
        return summary, empty, None, log
    df = call_candidates(df, adjacent, fdr)
    for x in "abc":                                           # report the user's segment identifiers and coordinates
        idx = df[x].values
        df[f"{x}_start"] = ann["start"].values[idx]
        df[f"{x}_end"] = ann["end"].values[idx]
    cand = call_summits(df[df["candidate"]], singleton_fdr)
    for tab in (df, cand):
        for x in "abc":
            tab[x] = ann["pos"].values[tab[x].values]
        tab.insert(0, "chr", chrom)
    summary.update({"testable_triplets": len(df), "triplets_passing_distance_filter": int(df["pass_distance_filter"].sum()), "candidates": len(cand),
                    "summits": int(cand["is_summit"].sum()), "singleton_summits": int((cand["summit_type"] == "singleton").sum())})
    log.append(f"chr {chrom}: {n_segments} segments, {n_copies} copies, resolution {resolution:.0f} bp, {len(df)} testable triplets, {len(cand)} candidates, "
               f"{summary['summits']} summits ({time.time() - t0:.0f} s)")
    return summary, cand[CAND_COLUMNS], (df[OUT_COLUMNS + ["pass_distance_filter", "candidate"]] if write_all else None), log


# ----------------------------------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="SnapFISH-M: identify three-way chromatin contacts from multiplexed DNA FISH data.")
    ap.add_argument("--coordir", required=True, help="3D coordinate file (tab-separated; columns chr, cell_id, pos, x, y, z; coordinates in nm)")
    ap.add_argument("--anndir", required=True, help="annotation file (tab-separated; columns chr, start, end, pos)")
    ap.add_argument("--outdir", required=True, help="output directory (created if it does not exist)")
    ap.add_argument("--dataname", required=True, help="prefix of the output files")
    ap.add_argument("--dist", type=float, default=200.0, help="Euclidean distance threshold of the co-proximity event, in nm (default: 200)")
    ap.add_argument("--fdr", type=float, default=0.1, help="FDR threshold of triplet candidates (default: 0.1)")
    ap.add_argument("--singleton_fdr", type=float, default=0.05, help="FDR threshold of isolated candidates (singletons) reported as summits (default: 0.05)")
    ap.add_argument("--step", type=float, default=None, help="resolution of the data in bp, i.e. the genomic distance between adjacent targeted segments, e.g. 25000 "
                    "(recommended; default: median distance between consecutive segments of each chromosome)")
    ap.add_argument("--cores", type=int, default=1, help="number of chromosomes processed in parallel (default: 1)")
    ap.add_argument("--write_all", action="store_true", help="also write the statistics of all testable triplets")
    ap.add_argument("--version", action="version", version=f"SnapFISH-M {__version__}")
    a = ap.parse_args()

    coor = pd.read_csv(a.coordir, sep="\t")
    ann = pd.read_csv(a.anndir, sep="\t")
    for name, tab, need in (("coordinate", coor, ["chr", "cell_id", "pos", "x", "y", "z"]), ("annotation", ann, ["chr", "start", "end", "pos"])):
        missing = [c for c in need if c not in tab.columns]
        if missing:
            sys.exit(f"Error: the {name} file lacks the column(s): {', '.join(missing)}")
    os.makedirs(a.outdir, exist_ok=True)
    coor["chr"] = coor["chr"].astype(str)
    ann["chr"] = ann["chr"].astype(str)
    chroms = [c for c in pd.unique(ann["chr"]) if (coor["chr"] == c).any()]
    if not chroms:
        sys.exit("Error: no chromosome is present in both the coordinate file and the annotation file")
    jobs = [(c, coor[coor["chr"] == c], ann[ann["chr"] == c], a.dist, a.fdr, a.singleton_fdr, a.step, a.write_all) for c in chroms]
    print(f"SnapFISH-M {__version__}: {len(jobs)} chromosome(s), distance threshold {a.dist:g} nm, FDR < {a.fdr:g}", flush=True)
    if a.cores > 1 and len(jobs) > 1:
        with Pool(min(a.cores, len(jobs))) as pool:
            results = pool.map(run_chromosome, jobs)
    else:
        results = [run_chromosome(j) for j in jobs]
    for r in results:
        for line in r[3]:
            print(line, flush=True)
    prefix = os.path.join(a.outdir, a.dataname)
    cand = pd.concat([r[1] for r in results], ignore_index=True)
    cand.to_csv(prefix + ".candidates.txt", sep="\t", index=False, float_format="%.6g")
    cand[cand["is_summit"].astype(bool)].drop(columns=["is_summit"]).to_csv(prefix + ".summits.txt", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame([r[0] for r in results]).to_csv(prefix + ".summary.txt", sep="\t", index=False, float_format="%.6g")
    if a.write_all:
        pd.concat([r[2] for r in results if r[2] is not None], ignore_index=True).to_csv(prefix + ".triplets.txt.gz", sep="\t", index=False, float_format="%.6g")
    print(f"Done: {len(cand)} candidates, {int(cand['is_summit'].astype(bool).sum())} summits -> {prefix}.summits.txt", flush=True)


if __name__ == "__main__":
    main()
