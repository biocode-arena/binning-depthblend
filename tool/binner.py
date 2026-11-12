#!/usr/bin/env python3
"""A compact, coverage-first metagenome binner.

Only NumPy and SciPy are required. BAMs are deliberately not read: the given
depth table already contains the per-sample means we need.
"""
from __future__ import annotations

import sys

import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


THREADS = 1


def read_depth(path: str):
    names, lens, rows = [], [], []
    with open(path, "rt", buffering=1 << 20) as f:
        header = f.readline().rstrip("\n\r").split("\t")
        if len(header) < 4:
            raise ValueError("depth table has no sample columns")
        # Standard layout is mean,var,mean,var...; also accept means-only data.
        mean_cols = list(range(3, len(header), 2)) if any(
            "var" in x.lower() for x in header[4::2]) else list(range(3, len(header)))
        for line in f:
            p = line.rstrip("\n\r").split("\t")
            if len(p) < len(header):
                continue
            names.append(p[0])
            lens.append(int(float(p[1])))
            rows.append([float(p[j]) for j in mean_cols])
    if not names:
        raise ValueError("empty depth table")
    return names, np.asarray(lens, dtype=np.int64), np.asarray(rows, dtype=np.float32)


def _canonical_map():
    out = np.empty(256, dtype=np.int16)
    canon = {}
    for x in range(256):
        y, z = x, 0
        for _ in range(4):
            z = z * 4 + (3 - (y & 3))
            y >>= 2
        c = min(x, z)
        if c not in canon:
            canon[c] = len(canon)
        out[x] = canon[c]
    return out, len(canon)


CANON, N_TNF = _canonical_map()
ASCII = np.full(256, 255, dtype=np.uint8)
ASCII[ord("A")] = ASCII[ord("a")] = 0
ASCII[ord("C")] = ASCII[ord("c")] = 1
ASCII[ord("G")] = ASCII[ord("g")] = 2
ASCII[ord("T")] = ASCII[ord("t")] = 3


def _tnf(seq: bytearray):
    a = ASCII[np.frombuffer(seq, dtype=np.uint8)]
    if len(a) < 4:
        return np.zeros(N_TNF, dtype=np.float32)
    valid = (a[:-3] < 4) & (a[1:-2] < 4) & (a[2:-1] < 4) & (a[3:] < 4)
    ids = (((a[:-3].astype(np.uint16) << 2) | a[1:-2]) << 2 | a[2:-1]) << 2 | a[3:]
    bc = np.bincount(CANON[ids[valid]], minlength=N_TNF).astype(np.float32)
    s = bc.sum()
    return bc / s if s else bc


def read_tnf(fasta: str, wanted: dict[str, int], n: int):
    out = np.zeros((n, N_TNF), dtype=np.float32)
    name = None
    seq = bytearray()

    def finish():
        if name in wanted:
            out[wanted[name]] = _tnf(seq)

    with open(fasta, "rb", buffering=4 << 20) as f:
        for raw in f:
            if raw.startswith(b">"):
                finish()
                name = raw[1:].split(None, 1)[0].decode("utf-8", "replace")
                seq.clear()
            else:
                seq.extend(raw.strip())
        finish()
    return out


def weighted_pca(x, weights, dims=16):
    w = weights.astype(np.float32)
    w /= np.sum(w, dtype=np.float64)
    # einsum avoids materializing an n_contigs x n_features float64 product.
    center = np.einsum("ij,i->j", x, w, dtype=np.float64).astype(np.float32)
    z = x.astype(np.float32, copy=False) - center
    cov = (z.T * w) @ z
    val, vec = np.linalg.eigh(cov)
    take = np.argsort(val)[-min(dims, x.shape[1]):]
    val = np.maximum(val[take], 1e-10)
    # Partial whitening retains broad genome-scale composition structure.
    return ((z @ vec[:, take]) / np.power(val, 0.25)).astype(np.float32)


def robust_scale(z):
    med = np.median(z, axis=0)
    mad = np.median(np.abs(z - med), axis=0)
    return ((z - med) / np.maximum(1.4826 * mad, 0.15)).astype(np.float32)


def make_features(tnf, depth, lens):
    # Coverage shape is insensitive to contig copy number.  A lightly weighted
    # absolute-abundance coordinate helps when two organisms have similar shape.
    ld = np.log1p(np.maximum(depth, 0))
    shape = ld - ld.mean(axis=1, keepdims=True)
    w = np.minimum(lens, 50000).astype(np.float64)
    sm = np.average(shape, axis=0, weights=w)
    shape_signal = np.sqrt(np.average(np.mean((shape - sm) ** 2, axis=1),
                                      weights=w))
    if shape_signal < 0.10:
        shape = np.zeros_like(shape)
    else:
        shape = robust_scale(shape)
    mag0 = np.median(ld, axis=1, keepdims=True)
    mm = np.average(mag0[:, 0], weights=w)
    if np.sqrt(np.average((mag0[:, 0] - mm) ** 2, weights=w)) < 0.08:
        mag = np.zeros_like(mag0)
    else:
        mag = robust_scale(mag0) * 0.32

    # Hellinger TNF followed by length-weighted PCA stabilizes short sequences.
    # Reuse the input TNF allocation: raw frequencies are not needed later.
    np.maximum(tnf, 0, out=tnf)
    np.sqrt(tnf, out=tnf)
    comp = weighted_pca(tnf, np.minimum(lens, 100000), 18)
    comp = robust_scale(comp)
    coverage = np.hstack((shape, mag)).astype(np.float32)
    # Keep Euclidean thresholds comparable for the supported 4--6 samples.
    coverage *= np.sqrt(5.0 / coverage.shape[1])
    return comp, coverage


def initial_components(comp, cov, lens):
    n = len(lens)
    anchors = np.flatnonzero(lens >= 4000)
    if len(anchors) < 2:
        anchors = np.flatnonzero(lens >= 2000)
    if len(anchors) == 0:
        anchors = np.asarray([int(np.argmax(lens))], dtype=np.int64)
    # Candidate generation in coverage space, then a conservative joint test.
    tree = cKDTree(cov[anchors])
    k = min(18, len(anchors))
    distances, nn_cov = tree.query(cov[anchors], k=k, workers=THREADS)
    del distances, tree
    # A second, low-dimensional composition index matters when several
    # organisms have nearly identical abundance profiles.  The PCA columns
    # with greatest variance are at the end of ``comp``.
    comp_index = comp[anchors, -min(4, comp.shape[1]):]
    distances, nn_comp = cKDTree(comp_index).query(
        comp_index, k=k, workers=THREADS, eps=0.08)
    del distances, comp_index
    if k == 1:
        nn_cov = nn_cov[:, None]
        nn_comp = nn_comp[:, None]

    # Filter directed neighbor pairs in NumPy-sized chunks.  Deduplicating the
    # directed keys lets us recognize reciprocal neighbors without millions of
    # Python set lookups on large assemblies.
    directed, exceptional = [], []
    na = len(anchors)
    denom = np.sqrt(comp.shape[1])
    for lo in range(0, na, 20000):
        hi = min(lo + 20000, na)
        cand = np.concatenate((nn_cov[lo:hi], nn_comp[lo:hi]), axis=1)
        src = np.repeat(np.arange(lo, hi, dtype=np.int64), cand.shape[1])
        dst = cand.reshape(-1).astype(np.int64, copy=False)
        keep = src != dst
        src, dst = src[keep], dst[keep]
        ci, cj = anchors[src], anchors[dst]
        cvd = np.sqrt(np.sum((cov[ci] - cov[cj]) ** 2, axis=1))
        cpd = np.sqrt(np.sum((comp[ci] - comp[cj]) ** 2, axis=1)) / denom
        lm = np.minimum(lens[ci], lens[cj])
        good = ((cvd < 0.55) & (cpd < 0.68))
        good |= (cvd < 0.32) & (cpd < 0.92) & (lm >= 15000)
        good |= (cvd < 0.16) & (cpd < 1.65) & (lm >= 3500)
        if np.any(good):
            directed.append(src[good] * na + dst[good])
        strong = (cvd < 0.10) & (cpd < 0.48)
        if np.any(strong):
            a, b = np.minimum(src[strong], dst[strong]), np.maximum(src[strong], dst[strong])
            exceptional.append(a * na + b)

    edges = []
    if directed:
        dk = np.unique(np.concatenate(directed))
        a, b = dk // na, dk % na
        uk = np.minimum(a, b) * na + np.maximum(a, b)
        uk, counts = np.unique(uk, return_counts=True)
        edges.append(uk[counts >= 2])
    if exceptional:
        edges.append(np.concatenate(exceptional))
    if edges:
        keys = np.unique(np.concatenate(edges))
        ea, eb = keys // na, keys % na
        graph = coo_matrix((np.ones(len(keys), dtype=np.uint8), (ea, eb)),
                           shape=(na, na)).tocsr()
        _, labels = connected_components(graph, directed=False,
                                         return_labels=True)
    else:
        labels = np.arange(na, dtype=np.int32)
    groups = {}
    for ai, i in enumerate(anchors):
        groups.setdefault(int(labels[ai]), []).append(int(i))
    return anchors, list(groups.values())


def bisect_modes(groups, feature, lens, min_gap, min_ratio, depth=0):
    """Split a graph component only across a conspicuous empty valley.

    Ordinary two-means happily cuts a single Gaussian cloud.  We additionally
    demand well-separated one-dimensional projections along the fitted
    centroid axis, which targets accidental graph bridges without shattering
    a normal genome cloud.
    """
    out = []
    for group in groups:
        if len(group) < 6 or depth >= 12:
            out.append(group)
            continue
        gi = np.asarray(group, dtype=np.int64)
        x = feature[gi].astype(np.float64)
        w = np.sqrt(lens[gi].astype(np.float64))
        mu = np.average(x, axis=0, weights=w)
        z = x - mu
        _, vec = np.linalg.eigh((z.T * w) @ z / w.sum())
        projection = z @ vec[:, -1]
        label = projection > np.median(projection)
        centers = None
        for _ in range(30):
            if label.all() or not label.any():
                break
            centers = np.asarray([np.average(x[label == q], axis=0,
                                             weights=w[label == q])
                                  for q in (False, True)])
            new_label = np.sum((x[:, None, :] - centers[None, :, :]) ** 2,
                               axis=2).argmin(axis=1).astype(bool)
            if np.array_equal(new_label, label):
                break
            label = new_label
        parts = [gi[label == q].tolist() for q in (False, True)]
        if centers is None or min(map(len, parts)) < 3:
            out.append(group)
            continue
        delta = centers[1] - centers[0]
        gap = float(np.linalg.norm(delta))
        axis = delta / max(gap, 1e-12)
        spread2 = 1e-6
        for q in (False, True):
            xp, wp = x[label == q] @ axis, w[label == q]
            mp = np.average(xp, weights=wp)
            spread2 += float(np.average((xp - mp) ** 2, weights=wp))
        normalized_gap = gap / np.sqrt(feature.shape[1])
        ratio = gap / np.sqrt(spread2)
        if normalized_gap > min_gap and ratio > min_ratio:
            out.extend(bisect_modes(parts, feature, lens, min_gap,
                                    min_ratio, depth + 1))
        else:
            out.append(group)
    return out


def bin_contigs(comp, cov, lens):
    n = len(lens)
    anchors, groups = initial_components(comp, cov, lens)
    # First undo bridges between distinct abundance modes.  A composition-mode
    # check is a fallback for organisms whose coverage profiles coincide.
    groups = bisect_modes(groups, cov, lens, 0.045, 3.5)
    groups = bisect_modes(groups, comp, lens, 0.52, 3.5)
    # Discard tiny core components: singleton long contigs are retained because
    # eukaryotic and fragmented genomes can genuinely have sparse cores.
    # A stable core needs either five mutually supporting anchors or ample
    # sequence. Tiny/singleton components are reconsidered during assignment
    # instead of becoming spurious bins of their own.
    cores = []
    for g in groups:
        bp = sum(int(lens[i]) for i in g)
        if bp >= 100000 or (len(g) >= 5 and bp >= 50000):
            cores.append(g)
    if not cores:
        cores = [[int(i)] for i in anchors]

    def centroid(g, arr):
        w = np.sqrt(lens[g].astype(np.float64))
        return np.average(arr[g], axis=0, weights=w)

    cc = np.asarray([centroid(g, comp) for g in cores], dtype=np.float32)
    cv = np.asarray([centroid(g, cov) for g in cores], dtype=np.float32)
    assigned = np.full(n, -1, dtype=np.int32)
    for b, g in enumerate(cores):
        assigned[g] = b

    # Assign non-core contigs only when close to a core in coverage and
    # composition.  Ambiguous/noisy short sequences remain unbinned.
    tree = cKDTree(cv)
    k = min(8, len(cores))
    distances, near = tree.query(cov, k=k, workers=THREADS)
    del distances, tree
    if k == 1:
        near = near[:, None]
    for lo in range(0, n, 30000):
        hi = min(lo + 30000, n)
        ix = np.arange(lo, hi)
        nb = near[lo:hi]
        dc = np.sqrt(np.sum((cov[ix, None, :] - cv[nb]) ** 2, axis=2))
        dp = np.sqrt(np.sum((comp[ix, None, :] - cc[nb]) ** 2,
                            axis=2)) / np.sqrt(comp.shape[1])
        noise = np.sqrt(4000.0 / np.maximum(lens[ix], 1000))[:, None]
        score = (dc / (0.72 + 0.18 * noise)) ** 2
        score += (dp / (0.72 + 0.25 * noise)) ** 2
        valid = (dc < 1.05 + 0.2 * noise) & (dp < 1.1 + 0.3 * noise)
        score[~valid] = np.inf
        choose = np.argmin(score, axis=1)
        best_score = score[np.arange(hi - lo), choose]
        # Very distinctive coverage is sufficient on its own.  This recovers
        # compositionally atypical islands while the large nearest/runner-up
        # margin avoids forcing a contig between close strain cores.
        if k > 1:
            cov_only = ((dc[:, 0] < 0.22 + 0.08 * noise[:, 0]) &
                        (dc[:, 1] - dc[:, 0] > 0.45))
        else:
            cov_only = np.zeros(hi - lo, dtype=bool)
        take = ((assigned[ix] < 0) & (lens[ix] >= 1500) &
                ((best_score < 2.15) | cov_only))
        picked = nb[np.arange(hi - lo), choose]
        picked[cov_only] = nb[cov_only, 0]
        assigned[ix[take]] = picked[take]
    return assigned


def main(argv):
    global THREADS
    if len(argv) != 6:
        raise SystemExit("usage: binner.py contigs.fna depth.tsv bams out.tsv threads")
    fasta, depth_path, _manifest, out_path, threads = argv[1:]
    THREADS = max(1, int(threads))
    names, lens, depth = read_depth(depth_path)
    tnf = read_tnf(fasta, {x: i for i, x in enumerate(names)}, len(names))
    comp, cov = make_features(tnf, depth, lens)
    del tnf
    bins = bin_contigs(comp, cov, lens)
    with open(out_path, "wt") as f:
        for name, b in zip(names, bins):
            if b >= 0:
                f.write(f"{name}\tbin_{b + 1}\n")


if __name__ == "__main__":
    main(sys.argv)
