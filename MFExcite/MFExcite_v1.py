import os
from pathlib import Path

HOME = Path(os.path.realpath(__file__)).parent
os.chdir(HOME)
DATA = HOME / "data"
OUTPUT = HOME / "results_MFExcite_v1"
SEEDS = (42, 43, 44)
SPLIT_SEED = 42
RESUME = True
PLOT_ONLY = False
SAVE_WEIGHTS = True
FONT_PREFERENCES = (
    "Arial",
    "Liberation Sans",
    "Helvetica",
    "Calibri",
    "Segoe UI",
    "DejaVu Sans",
)
TICK_SIZE = 11
LABEL_SIZE = 13
LEGEND_SIZE = 11
TEXT_SIZE = 11
PANEL_SIZE = 14
TABLE_SIZE = 11
DPI = 300
COLORS = ("tab:blue", "tab:orange", "tab:green", "tab:red", "tab:purple")

for variable in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[variable] = "1"

import hashlib
import itertools
import json
import logging
import math
import platform
import random
import re
import sys
import time
from contextlib import contextmanager
from datetime import datetime
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import minimize
from scipy.special import expit
from scipy.spatial import cKDTree
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.ticker import MaxNLocator
from cycler import cycler

ALGORITHM = "Intensity-Dependent Blending"
EXPECTED_N = 15000
EV_CM = 8065.544005
CALIBRATION_FRACTION = 0.12
LOW_BASIS = 1
BASIS = ("3-21G", "6-31G")
CPU_THREADS = min(12, os.cpu_count() or 1)
PAIR_BINS = 32
XGB_DEPTH = 7
XGB_ROUNDS = 500
PATIENCE = 30
NEIGHBORS = 24
GRID = 4
BANDWIDTH = 0.65
KERNEL_EV = 0.20
WORKERS = 4
CAL_RIDGE = 0.01
REGRET_WEIGHT = 1.0
SOFT_WEIGHT = 2.0
EXCHANGE_WEIGHT = 0.5
SIGMAS = (0.05, 0.10, 0.20)
GRAPHS = ("Pooled Graph", "Dual Graph")
NAMES = (
    "acrolein",
    "alanine",
    "dmabn",
    "nitrophenol",
    "ohbdi",
    "sma",
    "thymine",
    "urea",
    "urocanic",
)
KEYS = NAMES
DISPLAY = (
    "Acrolein",
    "Alanine",
    "DMABN",
    "Nitrophenol",
    "o-HBDI",
    "SMA",
    "Thymine",
    "Urea",
    "Urocanic acid",
)
EXPECTED_SPLIT = "d920b3fce6e5876157422a02cf60fb2536a3edeca420bd2303ffd3dbfb5fa630"
EXPECTED_SOURCE = "648cc26fc703855610d9fc6a5ab3bd9b02d57b9917753ba564b5b0caa7252a1a"
UNCORRECTED, FIXED_DIPOLE, MEAN_GAIN, SHRINKAGE, EQUAL_BLEND, HARD, SMOOTH, MFEXCITE = (
    "Uncorrected",
    "Fixed Dipole",
    "Mean Gain",
    "Constant Shrinkage",
    "Equal Blend",
    "MFExcite-Hard",
    "MFExcite-Smooth",
    "MFExcite",
)
PAIR_SUM, PAIR_FRACTION, PAIR_MODEL, DIRECT_PAIR, UNGATED_PAIR, NO_GAP, PAIR_ONLY = (
    "Pair Sum",
    "Pair Fraction",
    "MFExcite-Pair",
    "Direct Pair",
    "Ungated Pair",
    "Pair without Gap",
    "Pair Only",
)
MAIN_MODELS = (UNCORRECTED, FIXED_DIPOLE, MEAN_GAIN, SHRINKAGE, EQUAL_BLEND, MFEXCITE)
ABLATION = (EQUAL_BLEND, HARD, SMOOTH, MFEXCITE)
PAIR_MODELS = (
    MFEXCITE,
    PAIR_ONLY,
    PAIR_SUM,
    PAIR_FRACTION,
    DIRECT_PAIR,
    NO_GAP,
    UNGATED_PAIR,
    PAIR_MODEL,
)
METHODS = (
    UNCORRECTED,
    FIXED_DIPOLE,
    MEAN_GAIN,
    SHRINKAGE,
    EQUAL_BLEND,
    HARD,
    SMOOTH,
    MFEXCITE,
    PAIR_SUM,
    PAIR_FRACTION,
    PAIR_MODEL,
    DIRECT_PAIR,
    UNGATED_PAIR,
    NO_GAP,
    PAIR_ONLY,
)
COMPARE = (
    (MFEXCITE, EQUAL_BLEND),
    (MFEXCITE, HARD),
    (MFEXCITE, SMOOTH),
    (MFEXCITE, SHRINKAGE),
    (MFEXCITE, MEAN_GAIN),
    (MFEXCITE, UNCORRECTED),
    (HARD, EQUAL_BLEND),
    (HARD, SHRINKAGE),
    (SMOOTH, HARD),
    (PAIR_MODEL, MFEXCITE),
    (PAIR_MODEL, PAIR_SUM),
    (PAIR_MODEL, PAIR_FRACTION),
    (PAIR_MODEL, DIRECT_PAIR),
    (PAIR_MODEL, NO_GAP),
    (PAIR_SUM, MFEXCITE),
    (PAIR_FRACTION, MFEXCITE),
    (UNGATED_PAIR, EQUAL_BLEND),
    (UNGATED_PAIR, MFEXCITE),
)
log = logging.getLogger("MFExcite")
TIMES_LOG = []


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def save_json(path, obj):
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(
        json.dumps(obj, ensure_ascii=False, allow_nan=False, indent=2), encoding="utf8"
    )
    tmp.replace(path)


def save_arrays(path, **arrays):
    tmp = path.with_suffix(".tmp.npz")
    np.savez(tmp, **arrays)
    tmp.replace(path)


def duration(t):
    h, r = divmod(round(t), 3600)
    m, s = divmod(r, 60)
    return f"{h:02d}:{m:02d}:{s:02d}"


@contextmanager
def timed(label):
    start = time.perf_counter()
    log.info("START | %s", label)
    status = "FAILED"
    try:
        yield
        status = "DONE"
    finally:
        elapsed = time.perf_counter() - start
        TIMES_LOG.append(dict(Stage=label, Seconds=round(elapsed, 4), Status=status))
        log.info("%s | %s | %s (%.2f s)", status, label, duration(elapsed), elapsed)


N_RBF = 24
CUTOFF = 5.0
DARK_AU = 0.05
DUAL_WIDTH = 64
DUAL_HEADS = 4
DUAL_DEPTH = 3
DUAL_BATCH = 256
DUAL_EPOCHS = 50
DUAL_LR = 0.0015
DUAL_KL = 0.035
DUAL_ENERGY = 0.10
DUAL_LOW = 0.30

DUAL_TEMP = 0.15
DUAL_PROFILE = 2.0
DUAL_CLIP = 3.0

WEAK_CUT = 0.001
BRIGHT_CUT = 0.01
PAIR_WIDTH_EV = 0.20
PAIR_RIDGE = 0.10
PAIR_SCALE = 0.10


def normkey(s):
    return re.sub("[^a-z0-9]", "", s.lower())


def safe_std(x):
    return np.maximum(x.std(axis=0), 1e-6)


def read_data():
    global TRDP
    dipoles = []
    global ELEMENTS, DATAHASH, Z, R, Y, TIMES, MOL, IDX, TR, VA, TE, FILES, N, DESCR
    global CLEAN, ORIGINAL, COUNTS, OFFSETS, SOURCE_ID, EXCLUSIONS, CALMASK
    source = []
    files = list(Path(DATA).glob("*.npz"))
    FILES = []
    zs = []
    rs = []
    ys = []
    ts = []
    sha = hashlib.sha256()
    for key in KEYS:
        found = [
            p
            for p in files
            if normkey(p.stem).removeprefix("qemfi").removeprefix("chemfi")
            in (key, key + "acid")
        ]
        if len(found) != 1:
            raise ValueError(f"Expected one QeMFi file for {key}, found {found}")
        file = found[0]
        FILES.append(file.name)
        with file.open("rb") as fh:
            for chunk in iter(lambda: fh.read(1048576), b""):
                sha.update(chunk)
        with np.load(file, allow_pickle=False) as f:
            fields = {k.lower(): k for k in f.files}
            z, r, e, o, t = [f[fields[k]] for k in ("z", "r", "ev", "fosc", "t")]
            z = z.squeeze()
            if z.ndim == 2:
                if not np.all(z == z[0]):
                    raise ValueError(file)
                z = z[0]
            z = z.astype("int64").reshape(-1)
            r = np.asarray(r, np.float32)
            n = len(r)
            ids = (
                np.asarray(f[fields["id"]]).reshape(-1)
                if "id" in fields
                else np.arange(n)
            )
            if len(ids) != n:
                raise ValueError(f"Invalid ID field in {file}")
            source.append(ids.astype(str))
            if r.shape != (n, len(z), 3) or np.any(z <= 0) or z.max() > 118:
                raise ValueError((file, r.shape, z))
            if EXPECTED_N and n != EXPECTED_N:
                raise ValueError(
                    f"{file} contains {n} geometries, expected {EXPECTED_N}"
                )

            def states(a, n=n, file=file):
                if a.shape == (n, 10, 5):
                    a = a.transpose(0, 2, 1)
                if a.shape != (n, 5, 10):
                    raise ValueError((file, a.shape))
                return a[:, [1, 2, 4], :].astype("float32")

            if "trdp" not in fields:
                raise KeyError(
                    f"{file} has no TrDP. Use the original QeMFi NPZ with transition vectors."
                )
            mu = np.asarray(f[fields["trdp"]], dtype=np.float32)
            if mu.shape == (n, 10, 5, 3):
                mu = mu.transpose(0, 2, 1, 3)
            if mu.shape != (n, 5, 10, 3):
                raise ValueError(f"{file}: expected TrDP (N,5,10,3), got {mu.shape}")
            mu = mu[:, [1, 2, 4]].copy()
            if not np.isfinite(mu).all():
                raise ValueError(f"{file}: nonfinite transition vector")
            dipoles.append(mu)
            y = np.concatenate((states(e) / EV_CM, states(o)), axis=2)
            t = np.asarray(t, float).ravel()
            if (
                len(t) != 5
                or min(t) <= 0
                or not all(np.isfinite(a).all() for a in (r, y, t))
            ):
                raise ValueError(f"Invalid values in {file}")
            if np.median(y[:, :, :10]) < 0.1 or np.median(y[:, :, :10]) > 100:
                raise ValueError(f"Check EV units in {file}, expected cm^-1")
            if (np.diff(y[:, :, :10], axis=2) < -1e-5).any():
                log.warning(
                    "Nonmonotone input states in %s, preserving paired file indices",
                    file,
                )
            zs.append(z)
            rs.append(r)
            ys.append(y)
            ts.append(t[[1, 2, 4]])
            log.info("%s n=%d atoms=%d", file, n, len(z))
    COUNTS = np.array([len(a) for a in ys], dtype=np.int64)
    OFFSETS = np.r_[0, COUNTS.cumsum()]
    N = int(OFFSETS[-1])
    SOURCE_ID = np.concatenate(source)
    m = max(map(len, zs))
    Z = np.stack([np.pad(z, (0, m - len(z))) for z in zs])
    ELEMENTS = tuple(map(int, np.unique(Z[Z > 0])))
    R = np.concatenate([np.pad(r, ((0, 0), (0, m - r.shape[1]), (0, 0))) for r in rs])
    Y = np.concatenate(ys)
    TRDP = np.concatenate(dipoles)
    TIMES = np.stack(ts)
    MOL = np.repeat(np.arange(9), COUNTS)
    IDX = np.arange(N) - OFFSETS[MOL]
    bad_e = Y[:, :, :10] <= 0
    bad_f = Y[:, :, 10:] < 0
    CLEAN = ~(bad_e | bad_f).any((1, 2))
    EXCLUSIONS = [[] for _ in KEYS]
    for i in np.flatnonzero(~CLEAN):
        m = int(MOL[i])
        problems = []
        for b, j in np.argwhere(bad_e[i] | bad_f[i]):
            label = (BASIS + ("def2-TZVP",))[b]
            problems.append(
                f"{label} S{j + 1} E={Y[i, b, j]:.8g} eV f={Y[i, b, 10 + j]:.8g}"
            )
        msg = f"row {IDX[i]} ID {SOURCE_ID[i]} " + ", ".join(problems)
        EXCLUSIONS[m].append(msg)
        log.warning("Excluded %s %s", NAMES[m], msg)
    rng = np.random.default_rng(SPLIT_SEED)
    originals = [[], [], []]
    cleaned = [[], [], []]
    CALMASK = np.zeros(N, dtype=bool)
    for m, n in enumerate(COUNTS):
        ids = rng.permutation(n) + OFFSETS[m]
        for k, block in enumerate(np.split(ids, [int(0.8 * n), int(0.9 * n)])):
            originals[k].append(block)
            valid = block[CLEAN[block]]
            cleaned[k].append(valid)
            if len(valid) < (2 if k == 0 else 1):
                raise ValueError(f"Insufficient valid data for {NAMES[m]} split {k}")
        train = cleaned[0][m]
        rank = np.arange(1, len(train) + 1)
        quota = np.minimum(
            rank - 1, np.maximum(1, np.rint(rank * CALIBRATION_FRACTION).astype(int))
        )
        CALMASK[train] = np.diff(quota, prepend=0).astype(bool)
        omitted = originals[0][m][~CLEAN[originals[0][m]]]
        need = max(
            0, round(len(originals[0][m]) * CALIBRATION_FRACTION) - int(quota[-1])
        )
        CALMASK[omitted[:need]] = True
    ORIGINAL = tuple(np.concatenate(group) for group in originals)
    TR, VA, TE = tuple(np.concatenate(group) for group in cleaned)
    assert np.array_equal(np.sort(np.r_[TR, VA, TE]), np.flatnonzero(CLEAN))
    log.info(
        "Quality control kept %d/%d. Training %d, validation %d, test %d",
        int(CLEAN.sum()),
        N,
        len(TR),
        len(VA),
        len(TE),
    )
    DATAHASH = sha.hexdigest()
    DESCR = None


def descriptor():
    global DESCR
    if DESCR is not None:
        return DESCR
    chem = np.unique(Z[Z > 0])
    pairs = list(itertools.combinations_with_replacement(chem, 2))
    grid = np.linspace(0.6, 13, PAIR_BINS, dtype="float32")
    DESCR = np.zeros((N, len(chem) + len(pairs) * PAIR_BINS), "float32")
    for i, z in enumerate(Z):
        z = z[z > 0]
        a, b = np.triu_indices(len(z), 1)
        start, end = OFFSETS[i : i + 2]
        block = DESCR[start:end]
        block[:, : len(chem)] = (z[:, None] == chem).sum(0)
        for j, (u, v) in enumerate(pairs):
            sel = (np.minimum(z[a], z[b]) == u) & (np.maximum(z[a], z[b]) == v)
            if not sel.any():
                continue
            pos = len(chem) + j * PAIR_BINS
            for l in range(0, end - start, 512):
                x = R[start + l : min(start + l + 512, end)]
                d = np.linalg.norm(x[:, a[sel]] - x[:, b[sel]], axis=2)
                block[l : l + 512, pos : pos + PAIR_BINS] = np.exp(
                    -0.5 * ((d[:, :, None] - grid) / (grid[1] - grid[0])) ** 2
                ).sum(1)
    return DESCR


def split_digest(tr, va, te):
    fit, cal = (tr[~CALMASK[tr]], tr[CALMASK[tr]])
    h = hashlib.sha256()
    for label, ids in (
        ("train", tr),
        ("fit", fit),
        ("calibration", cal),
        ("validation", va),
        ("test", te),
    ):
        a = np.ascontiguousarray(ids, dtype="<i8").ravel()
        h.update(label.encode("ascii"))
        h.update(len(a).to_bytes(8, "little"))
        h.update(a.tobytes())
    return h.hexdigest()


def fit_energy(tr, va, te, seed, folder):
    import xgboost as xgb

    target = Y[:, 2]
    low = Y[:, LOW_BASIS]
    x = np.concatenate((descriptor(), low), 1)
    feature = x[tr].astype(float)
    mu = feature.mean(0)
    sd = feature.std(0)
    keep = sd > 1e-7

    def scale(i):
        return ((x[i][:, keep] - mu[keep]) / sd[keep]).astype("float32")

    train = scale(tr)
    valid = scale(va)
    offset = low
    t = target - offset
    m = t[tr].mean(0)
    s = safe_std(t[tr])
    v = (t - m) / s
    model_ = xgb.XGBRegressor(
        n_estimators=XGB_ROUNDS,
        max_depth=XGB_DEPTH,
        learning_rate=0.06,
        tree_method="hist",
        subsample=0.9,
        colsample_bytree=0.9,
        random_state=seed,
        n_jobs=CPU_THREADS,
        early_stopping_rounds=PATIENCE,
        eval_metric="rmse",
        objective="reg:squarederror",
    )
    model_.fit(train, v[tr], eval_set=[(train, v[tr]), (valid, v[va])], verbose=False)
    e = model_.evals_result()
    ep = model_.best_iteration + 1

    log.info(
        "Energy anchor | best round=%d | validation RMSE=%.7f",
        ep,
        e["validation_1"]["rmse"][ep - 1],
    )
    if SAVE_WEIGHTS:
        tmp = folder / "energy.tmp.ubj"
        model_.get_booster().save_model(str(tmp))
        tmp.replace(folder / "energy.ubj")
        save_arrays(
            folder / "normalization.npz",
            keep=keep,
            mu=mu,
            sd=sd,
            target_mean=m,
            target_sd=s,
            best_iteration=ep - 1,
        )
        log.info(
            "Saved XGBoost booster | %s | best round=%d", folder / "energy.ubj", ep
        )
    return (model_.predict(scale(te)) * s + m + offset[te]).astype("float32")[:, :10]


def make_trainer(props, mol, z, r, mu):
    import torch
    from torch import nn
    from torch.nn import functional as F

    DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    if DEVICE.type == "cuda":
        torch.set_float32_matmul_precision("high")
    torch.set_num_threads(max(1, WORKERS))
    tensor = lambda x: torch.as_tensor(x, device=DEVICE)
    ZT, RT, MT, YP, MU = map(
        tensor, (z, r, mol.astype(np.int64), props.astype(np.float32), mu)
    )

    def seedall(s):
        random.seed(s)
        np.random.seed(s)
        torch.manual_seed(s)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(s)

    def direction_matrix(mu):

        v = mu / (mu.square().sum(-1, keepdim=True) + DARK_AU**2).sqrt()
        eye = torch.eye(10, device=v.device)
        return (v @ v.transpose(-1, -2)).square().clamp(0, 1) * (1 - eye)

    def centered(e):
        return e - e.mean(-1, keepdim=True)

    def dual_features(low, mu):

        e, f = low[:, :10], low[:, 10:].clamp_min(0)
        diff = e[:, :, None] - e[:, None, :]
        r = torch.arange(10, device=e.device, dtype=e.dtype)
        delta = r[:, None] - r[None, :]
        angle = direction_matrix(mu)
        mag = mu.square().sum(2)
        gap = e.diff(dim=1).abs()
        x = torch.stack(
            (
                e / 6,
                centered(e) / 2,
                r.expand_as(e) / 9,
                torch.log1p(25 * f),
                f * 3,
                torch.log1p(mag),
                torch.exp(-F.pad(gap, (1, 0), value=10) / DUAL_TEMP),
                torch.exp(-F.pad(gap, (0, 1), value=10) / DUAL_TEMP),
            ),
            2,
        )
        edges = torch.stack(
            (
                (diff / DUAL_TEMP).clamp(-5, 5) / 5,
                torch.exp(-diff.abs() / DUAL_TEMP),
                angle,
                (delta / 9).expand_as(diff),
                torch.exp(-delta.abs()).expand_as(diff),
            ),
            3,
        )
        return x, edges

    def dipole_environment(x, mu):

        e = x[:, :10]
        gap = e[:, None, :] - e[:, :, None]
        g = direction_matrix(mu)
        offsets = e.new_tensor([-0.6, -0.20, 0.0, 0.20, 0.6])
        scales = e.new_tensor([0.28, 0.15, 0.10, 0.15, 0.28])
        w = torch.exp(-0.5 * ((gap.unsqueeze(-1) - offsets) / scales).square())
        w = w * (1 - torch.eye(10, device=e.device)[None, :, :, None])
        return (w * g.unsqueeze(-1)).sum(2) / (0.25 + w.sum(2))

    @torch.no_grad()
    def dual_teacher(low, mu, truth, high_mu):

        e = centered(truth[:, :10])[:, :, None] - centered(low[:, :10])[:, None, :]
        r = torch.arange(10, device=e.device)
        score = -(e.abs() / DUAL_TEMP).clamp_max(12) - 0.3 * (r[:, None] - r).abs()
        lowenv = dipole_environment(low, mu)
        highenv = dipole_environment(truth, high_mu)
        score = score - DUAL_PROFILE * (
            highenv[:, :, None] - lowenv[:, None]
        ).square().sum(3)
        return score.softmax(2)

    def dense_layer(d, h, out):
        return nn.Sequential(nn.Linear(d, h), nn.SiLU(), nn.Linear(h, out))

    class DualBlock(nn.Module):
        def __init__(self):
            super().__init__()
            w, k = DUAL_WIDTH, DUAL_HEADS
            self.filters = dense_layer(N_RBF, 24, k)
            self.atomic = nn.Linear(w, w)
            self.update = dense_layer(2 * w, w, w)
            self.atomnorm = nn.LayerNorm(w)
            self.edge = dense_layer(5, 16, k)
            self.qkv = nn.Linear(w, 3 * w)
            self.aq = nn.Linear(w, w)
            self.sq = nn.Linear(w, w)
            self.s2a = nn.Linear(w, w)
            self.a2s = nn.Linear(w, w)
            self.shared = nn.LayerNorm(w)
            self.refine = dense_layer(3 * w, 2 * w, w)
            self.statenorm = nn.LayerNorm(w)

        def heads(self, x):
            return x.reshape(*x.shape[:2], DUAL_HEADS, -1).transpose(1, 2)

        def merge(self, x):
            return x.transpose(1, 2).flatten(2)

        def forward(self, a, z, rbf, cut, mask, edges, state_graph, cross):
            filt = self.filters(rbf).permute(0, 3, 1, 2) * cut[:, None]
            msg = self.merge(filt @ self.heads(self.atomic(a)))
            a = (
                self.atomnorm(a + self.update(torch.cat((a, msg), 2)))
                * mask[:, :, None]
            )
            if state_graph:
                q, k, v = [self.heads(s) for s in self.qkv(z).chunk(3, dim=2)]
                score = (q @ k.transpose(2, 3)) / math.sqrt(q.shape[-1]) + self.edge(
                    edges
                ).permute(0, 3, 1, 2)
                neigh = self.merge(score.softmax(3) @ v)
            else:
                neigh = torch.zeros_like(z)
            if cross:
                scores = self.sq(z) @ self.aq(a).transpose(1, 2) / math.sqrt(DUAL_WIDTH)
                back = scores.softmax(1).transpose(1, 2) @ self.s2a(z)
                a = self.shared(a + back) * mask[:, :, None]
                context = scores.masked_fill(~mask[:, None], -torch.inf).softmax(
                    2
                ) @ self.a2s(a)
            else:
                pooled = a.sum(1) / mask.sum(1, keepdim=True)
                context = self.a2s(pooled)[:, None].expand_as(z)
            z = self.statenorm(z + self.refine(torch.cat((z, neigh, context), 2)))
            return a, z

    class AtomStateGraph(nn.Module):
        def __init__(self, mode):
            super().__init__()
            self.mode = mode
            w = DUAL_WIDTH
            self.atoms = nn.Embedding(119, w, padding_idx=0)
            self.states = dense_layer(8, w, w)
            self.rank = nn.Parameter(torch.randn(1, 10, w) * 0.05)
            self.register_buffer("centers", torch.linspace(0, CUTOFF, N_RBF))
            self.layers = nn.ModuleList([DualBlock() for _ in range(DUAL_DEPTH)])
            self.shift = dense_layer(w, w, 1)
            self.target = nn.Linear(w, w)
            self.source = nn.Linear(w, w)
            self.read = dense_layer(2 * w + 2, w, 1)
            for h in (self.shift, self.read):
                nn.init.zeros_(h[-1].bias)
                nn.init.normal_(h[-1].weight, std=0.01)

        def forward(self, numbers, xyz, low, mu):
            valid = numbers > 0
            distances = (xyz[:, :, None] - xyz[:, None]).square().sum(-1).sqrt()
            live = (
                valid[:, :, None]
                & valid[:, None, :]
                & (distances > 1.0e-6)
                & (distances < CUTOFF)
            )
            cut = 0.5 * (1.0 + torch.cos(math.pi * distances / CUTOFF)) * live
            cut = cut / cut.sum(2, keepdim=True).clamp_min(1.0).sqrt()
            rbf = torch.exp(
                -0.5
                * (
                    (distances.unsqueeze(3) - self.centers) * (N_RBF - 1) / CUTOFF
                ).square()
            )
            feat, edges = dual_features(low, mu)
            a, z = self.atoms(numbers), self.states(feat) + self.rank
            for layer in self.layers:
                a, z = layer(a, z, rbf, cut, valid, edges, True, False)

            e, f = low[:, :10], low[:, 10:].clamp_min(0)
            aux = e + self.shift(z).squeeze(2)
            if self.mode == GRAPHS[0]:
                prob = torch.eye(10, device=z.device).expand(len(z), -1, -1)
            else:
                diff = centered(aux)[:, :, None] - centered(e)[:, None, :]
                pos = torch.arange(10, device=e.device)
                logits = (
                    self.target(z)
                    @ self.source(z).transpose(1, 2)
                    / math.sqrt(DUAL_WIDTH)
                )
                logits = (
                    logits
                    - (diff.abs() / DUAL_TEMP).clamp_max(12)
                    - 0.3 * (pos[:, None] - pos).abs()
                )
                prob = logits.softmax(2)
            avg = (prob @ f.unsqueeze(2)).squeeze(2)
            residual = self.read(
                torch.cat(
                    (z, prob @ z, avg[:, :, None] * 4, (avg - f)[:, :, None] * 4), 2
                )
            ).squeeze(2)

            u = (avg + 0.002) * 32
            skip = u + torch.log(-torch.expm1(-u))
            strength = F.softplus(skip + 3 * residual) / 32
            return strength, aux, prob

    def train(ids, test_ids, b, mode, seed, tag, folder):
        seedall(seed)
        net = AtomStateGraph(mode).to(DEVICE)
        opt = torch.optim.AdamW(net.parameters(), lr=DUAL_LR, weight_decay=1.0e-4)
        schedule = torch.optim.lr_scheduler.CosineAnnealingLR(
            opt, DUAL_EPOCHS, eta_min=DUAL_LR * 0.05
        )
        start, hist = 0, []

        partial = folder / "progress.pt"
        if RESUME and partial.exists():
            state = torch.load(partial, map_location="cpu", weights_only=True)
            check(
                state["tag"] == tag and state["seed"] == seed,
                "Invalid graph checkpoint",
            )
            net.load_state_dict(state["network"])
            opt.load_state_dict(state["optimizer"])
            schedule.load_state_dict(state["schedule"])
            start, hist = state["epoch"], state["history"]
            log.info("%s | resuming after epoch %d", tag, start)
        ids_raw = tensor(ids)
        truth = YP[ids_raw, 2]
        low = YP[ids_raw, b]
        mu = MU[ids_raw, b]
        teacher = None
        if mode == GRAPHS[1] and DUAL_KL:
            teacher = []
            for j in torch.arange(len(ids), device=DEVICE).split(2048):
                high = MU[ids_raw[j], 2]
                teacher.append(dual_teacher(low[j], mu[j], truth[j], high))
            teacher = torch.cat(teacher)
        var = truth[:, 10:].var(0, unbiased=False).clamp_min(1.0e-5)
        high_weight = truth.new_tensor([DUAL_LOW] * 7 + [1.0] * 3)
        energy_scale = (truth[:, :10] - low[:, :10]).square().mean(0).clamp_min(0.01)
        net.train()
        for epoch in range(start, DUAL_EPOCHS):
            start_time = time.perf_counter()
            sums = truth.new_zeros(3)
            perm = torch.randperm(
                len(ids), generator=torch.Generator().manual_seed(seed + epoch * 7919)
            ).to(DEVICE)
            for j in perm.split(DUAL_BATCH):
                k = ids_raw[j]
                pred, e, p = net(ZT[MT[k]].long(), RT[k].float(), low[j], mu[j])
                fit = (((pred - truth[j, 10:]).square() / var) * high_weight).sum(
                    1
                ).mean() / high_weight.sum()
                aux = ((e - truth[j, :10]).square() / energy_scale).mean()
                kl = fit.new_zeros(())
                if teacher is not None:
                    q = teacher[j]
                    kl = (
                        (q * (q.clamp_min(1.0e-10).log() - p.clamp_min(1.0e-10).log()))
                        .sum(2)
                        .mean()
                    )
                loss = fit + DUAL_ENERGY * aux + DUAL_KL * kl
                opt.zero_grad(set_to_none=True)
                loss.backward()
                torch.nn.utils.clip_grad_norm_(
                    net.parameters(), DUAL_CLIP, error_if_nonfinite=True
                )
                opt.step()
                sums += torch.stack((fit, aux, kl)).detach() * len(j)
            schedule.step()
            metrics_ = (sums / len(ids)).cpu().tolist()
            if not np.isfinite(metrics_).all():
                raise FloatingPointError(tag)
            hist.append(metrics_ + [time.perf_counter() - start_time])

            if epoch == 0 or (epoch + 1) % 5 == 0 or epoch + 1 == DUAL_EPOCHS:
                log.info(
                    "%s | epoch %d/%d | strength=%.7g energy=%.7g KL=%.7g | %.2f s",
                    tag,
                    epoch + 1,
                    DUAL_EPOCHS,
                    *hist[-1],
                )
                if RESUME:
                    tmp = folder / "progress.tmp"
                    torch.save(
                        dict(
                            tag=tag,
                            seed=seed,
                            network=net.state_dict(),
                            optimizer=opt.state_dict(),
                            schedule=schedule.state_dict(),
                            epoch=epoch + 1,
                            history=hist,
                        ),
                        tmp,
                    )
                    tmp.replace(partial)
        pd.DataFrame(hist, columns=["Strength", "Energy", "KL", "Seconds"]).rename_axis(
            "EpochIndex"
        ).to_csv(folder / "history.csv")
        if SAVE_WEIGHTS:
            torch.save(net.state_dict(), folder / "weights.pt")
        net.eval()
        with torch.no_grad():
            out = []
            for batch in torch.as_tensor(test_ids, device=DEVICE).split(DUAL_BATCH):
                p, _, _ = net(ZT[MT[batch]], RT[batch], YP[batch, b], MU[batch, b])
                out.append(p.cpu().numpy())
        return np.concatenate(out)

    return train


def context(low, p, d, physical=True):

    e, raw = np.split(low.astype(float), 2, axis=1)
    check(raw.shape == p.shape == d.shape and raw.shape[1] == 10, "Unexpected shape")
    check(
        np.isfinite(low).all()
        and np.isfinite(p).all()
        and np.isfinite(d).all()
        and (e > 0).all()
        and (raw >= 0).all()
        and (p >= 0).all()
        and (d >= 0).all(),
        "Invalid graph input",
    )
    scale = 0.010 + np.maximum.reduce([raw, p, d])
    a, b = (p - raw) / scale, (d - raw) / scale
    x = [
        np.broadcast_to(np.arange(10) / 5, raw.shape),
        np.log1p(raw / 0.001) / 3,
        a,
        b,
        np.log1p(np.maximum(p, d) / 0.001) / 4,
    ]
    if physical:
        gap = e[:, None, :] - e[:, :, None]
        idx = np.arange(10)
        gap[:, idx, idx] = np.inf
        weight = np.exp(-0.5 * (gap / KERNEL_EV) ** 2)

        for mask in (gap < 0, gap >= 0):
            pool = e * np.einsum("nij,nj->ni", weight * mask, raw / e)
            x.append(0.5 * np.log1p(pool / 0.002) / 2)
        x.append(0.65 * np.tanh(np.min(np.abs(gap), axis=2) / KERNEL_EV))
    return (
        np.stack(x, axis=-1).reshape(raw.size, -1),
        a.ravel(),
        b.ravel(),
        scale.ravel(),
    )


def actions():
    return np.array(
        [(i / GRID, j / GRID) for i in range(GRID + 1) for j in range(GRID + 1 - i)]
    )


def exchange_features(low, p, d):

    e, raw = np.split(low, 2, axis=1)
    gap = e[:, None, :] - e[:, :, None]
    k = np.exp(-0.5 * (gap / KERNEL_EV) ** 2)
    k[:, np.arange(10), np.arange(10)] = 0.0
    cols = []
    for g in (p, d):
        inc = g - raw

        def pool(x):
            return e * np.einsum("nij,nj->ni", k, np.maximum(x, 0.0) / e)

        opposite = np.where(inc >= 0, pool(-inc), pool(inc))
        cols.append(
            np.sign(inc)
            * 2
            * np.minimum(abs(inc), opposite)
            / (0.01 + abs(inc) + opposite)
        )
    return np.stack(cols, axis=-1).reshape(-1, 2)


def features(low, p, d, exchange):
    x, a, b, s = context(low, p, d)
    if exchange:
        x = np.c_[x, EXCHANGE_WEIGHT * exchange_features(low, p, d)]
    return x, a, b, s


def bank_stats(low, p, d, y, exchange, grid):
    x, a, b, s = features(low, p, d, exchange)
    f = low[:, 10:].ravel()
    y = y.ravel()
    check(
        y.shape == f.shape and np.isfinite(y).all() and (y >= 0).all(),
        "Bad calibration labels",
    )
    r = (y - f) / s
    moments = np.stack([2 * r * a, 2 * r * b, -a * a, -2 * a * b, -b * b], axis=1)

    weak = y < 0.001
    activated = (f < 0.001) & (y >= 0.01)
    err = np.abs(a[:, None] * grid[:, 0] + b[:, None] * grid[:, 1] - r[:, None])

    low_flag = f < 0.001
    persistent = weak & low_flag
    selected = weak | low_flag
    losses = np.c_[
        weak[selected],
        activated[selected],
        low_flag[selected],
        persistent[selected],
        err[selected] * weak[selected, None],
        err[selected] * activated[selected, None],
        err[selected] * persistent[selected, None],
    ]
    lookup = np.where(selected, np.cumsum(selected) - 1, -1)
    return cKDTree(x), moments, lookup, losses


def ratio(a, b):

    return np.divide(a, b, out=np.zeros_like(a, dtype=float), where=b > 1.0e-12)


def logodds(p):
    z = np.clip(p, 1.0e-5, 1 - 1.0e-5)
    return np.log(z) - np.log1p(-z)


def probability_design(x, raw, p, pmin, support):

    return np.column_stack(
        [
            np.ones(len(p)),
            logodds(p) / 4.0,
            x[:, 0] - 0.6,
            np.minimum(raw / 0.001, 1.0),
            x[:, 4],
            abs(x[:, 2] - x[:, 3]),
            x[:, 5] + x[:, 6],
            x[:, 7],
            support,
            p - pmin,
        ]
    )


def fit_probability(blocks, columns):

    blocks = [b for b in blocks if len(b[1])]
    if len(blocks) < 2:
        return np.zeros(columns)
    x = np.concatenate([b[0][:, :columns] for b in blocks])
    y = np.concatenate([b[1] for b in blocks]).astype(float)
    if y.max() == y.min():
        return np.zeros(columns)
    w = np.concatenate(
        [np.full(len(b[1]), 1.0 / (len(blocks) * len(b[1]))) for b in blocks]
    )
    offset = 4 * x[:, 1]

    def objective(coef):
        z = offset + x @ coef
        val = w @ (np.logaddexp(0, z) - y * z) + 0.5 * CAL_RIDGE * (coef @ coef)
        grad = x.T @ (w * (expit(z) - y)) + CAL_RIDGE * coef
        return val, grad

    fit = minimize(
        objective,
        np.zeros(columns),
        method="L-BFGS-B",
        jac=True,
        bounds=[(None, None), (-4.0, None)] + [(None, None)] * (columns - 2),
        options={"ftol": 1.0e-12, "gtol": 1.0e-8, "maxiter": 300},
    )
    check(
        fit.success and np.isfinite(fit.x).all(),
        "Calibration failed: " + str(fit.message),
    )
    return fit.x


def route(banks, test, exchange, reference=None, calibration=None):
    grid = actions()
    i, j = grid.T
    phi = np.stack([i, j, i * i, i * j, j * j])
    trees = [bank_stats(*bank, exchange, grid) for bank in banks]
    x, a, _, _ = features(*test, exchange)
    raw_flat = test[0][:, 10:].ravel()
    if exchange:
        check(reference is not None, "Missing MeanGain actions")
        ref = reference[:, :, :2].reshape(-1, 2)
        index = np.full((GRID + 1, GRID + 1), -1, dtype=int)
        index[np.rint(i * GRID).astype(int), np.rint(j * GRID).astype(int)] = np.arange(
            len(grid)
        )
        ref_k = index[tuple(np.rint(ref * GRID).astype(int).T)]
        np.testing.assert_array_equal(grid[ref_k], ref)
    out = []
    for left in range(0, len(a), 4096):
        sl = slice(left, left + 4096)
        local, sim, group = [], [], []
        for tree, stat, lookup, losses in trees:
            dist, ids = tree.query(x[sl], k=min(NEIGHBORS, tree.n), workers=WORKERS)
            if dist.ndim == 1:
                dist, ids = dist[:, None], ids[:, None]
            local.append(stat[ids].mean(1) @ phi)
            sim.append(np.exp(-0.5 * (dist.mean(1) / BANDWIDTH) ** 2))
            if exchange:
                m = lookup[ids]
                rows, cols = np.nonzero(m >= 0)
                risk = np.zeros((len(m), losses.shape[1]))
                if len(rows):
                    starts = np.r_[0, np.flatnonzero(np.diff(rows)) + 1]
                    risk[rows[starts]] = (
                        np.add.reduceat(losses[m[rows, cols]], starts, axis=0)
                        / ids.shape[1]
                    )
                group.append(risk)
        gains = np.stack(local)
        affinity = np.stack(sim)
        support = affinity.mean(0)
        q = affinity + 0.01
        q /= q.sum(0)
        mu = np.einsum("mb,mba->ba", q, gains)

        score = mu
        extra = []
        if exchange:
            packed = np.stack(group)
            loss = np.einsum("mb,mba->ba", q, packed)
            w, h, _ = np.split(loss[:, 4:], 3, axis=1)
            ma, ml = loss[:, 1], loss[:, 2]
            p = ratio(ma, ml)
            drop_a = ma[None, :] - q * packed[:, :, 1]
            drop_l = ml[None, :] - q * packed[:, :, 2]
            pmin = np.clip(ratio(drop_a, drop_l).min(0), 0.0, p)
            pmin = np.where((packed[:, :, 1] > 0).sum(0) >= 2, pmin, 0.0)
            raw = raw_flat[sl]
            ref_idx = ref_k[sl]
            inc = np.maximum(h - h[np.arange(len(h)), ref_idx, None], 0.0)
            base = mu - REGRET_WEIGHT * (w - w.min(axis=1, keepdims=True))
            if calibration is None:
                penalty = (
                    SOFT_WEIGHT
                    * ((raw < 0.001) * ml * pmin)[:, None]
                    * ratio(inc, ma[:, None])
                )
            else:
                design = probability_design(x[sl], raw, p, pmin, support)
                pc = (
                    expit(logodds(p) + design @ calibration)
                    if np.any(calibration)
                    else p
                )
                weight = pc * ratio(pmin, p)
                cost = (
                    SOFT_WEIGHT
                    * ((raw < 0.001) * ml)[:, None]
                    * ratio(inc, ma[:, None])
                )
                penalty = weight[:, None] * cost
            score = base - penalty
            extra = [ml, p, pmin]
        out.append(np.column_stack([grid[score.argmax(1)], support, *extra]))
    raw = test[0][:, 10:]
    info = np.concatenate(out).reshape(*raw.shape, -1)
    wp, wd = info[:, :, 0], info[:, :, 1]
    pred = (1 - wp - wd) * raw + wp * test[1] + wd * test[2]
    check(np.isfinite(pred).all() and pred.min() >= -1e-12, "Invalid blend")
    return np.maximum(pred, 0.0), info


def source_calibration(banks):
    check(len(banks) == 8, "Expected eight sources")
    blocks, stats = [], []
    for j, bank in enumerate(banks):
        others = banks[:j] + banks[j + 1 :]
        test = bank[:3]
        y = bank[3]
        _, ref = route(others, test, False)
        proposal, details = route(others, test, True, ref)
        raw = test[0][:, 10:]
        rank = np.broadcast_to(np.arange(10) < 7, raw.shape)
        small = (raw < 0.001) & rank & (details[:, :, 3] > 1.0e-12)
        x, _, _, scale = features(*test, True)
        x = x.reshape(*raw.shape, -1)
        pc = probability_design(
            x[small],
            raw[small],
            details[:, :, 4][small],
            details[:, :, 5][small],
            details[:, :, 2][small],
        )
        blocks.append((pc, y[small] >= 0.01))
        scale = scale.reshape(raw.shape)
        u = ((proposal - raw) / scale)[rank]
        residual = ((y - raw) / scale)[rank]
        stats.append([u @ (residual - u) / len(u), np.mean(u * u)])
    cal = fit_probability(blocks, 10)
    offset, energy = np.mean(stats, axis=0)
    shrink = 1.0 + offset / energy if energy > 1.0e-14 else 1.0
    return cal, float(np.clip(shrink, 0, 1))


def intensity_dependent_blending(banks, test):
    cal, shrink = source_calibration(banks)
    mg, ref = route(banks, test, False)
    proposed, _ = route(banks, test, True, ref, cal)
    raw = test[0][:, 10:]
    constant = mg.copy()
    constant[:, :7] = (proposed if shrink == 1 else raw + shrink * (proposed - raw))[
        :, :7
    ]
    fits = all_fits(banks)
    pred, gate, edges = pair_predictions(test, constant, mg, fits)
    pred.update({MEAN_GAIN: mg, SHRINKAGE: constant, UNCORRECTED: raw})
    return pred, dict(
        gate=gate,
        edges=edges,
        calibration=cal,
        shrink=shrink,
        **{k + "_coefficients": v[0] for k, v in fits.items()},
    )


PAIR_FEATURES = (
    "intercept",
    "rank",
    "gap",
    "log_total",
    "share_contrast",
    "graph_disagreement",
    "opposing_change",
    "total_change",
    "share_change",
    "share_spread",
)
PAIR_HEADS = ("total", "share", "direct_left", "direct_right")


def quotient(x, y, default=0.0):
    return np.divide(x, y, out=np.full_like(x, default, dtype=float), where=y > 0)


def incident(edge):

    return np.pad(edge, ((0, 0), (0, 1))) + np.pad(edge, ((0, 0), (1, 0)))


def line_gate(raw, p, d, tilt=True):

    t = np.clip(
        np.log10(np.maximum(raw, WEAK_CUT) / WEAK_CUT)
        / np.log10(BRIGHT_CUT / WEAK_CUT),
        0.0,
        1.0,
    )
    s = t * t * (3.0 - 2.0 * t)
    disagreement = abs(p - d) / (BRIGHT_CUT + p + d)
    eq = s * (1.0 - disagreement * (1.0 - s)) if tilt else s
    eq = np.where(raw >= BRIGHT_CUT, 1.0, np.where(raw <= WEAK_CUT, 0.0, eq))
    gate = np.stack([eq, 1.0 - eq, np.zeros_like(eq)], axis=-1)
    gate[:, 7:] = [0.0, 0.0, 1.0]
    np.testing.assert_allclose(gate.sum(2), 1.0, rtol=0, atol=2.0e-15)
    check((gate >= 0).all(), "Nonconvex intensity partition")
    return gate


def pair_inputs(test, variant="main"):
    low, p, d = test
    raw = low[:, 10:]
    gate = line_gate(raw, p, d)
    eq = (raw + p + d) / 3.0

    candidates = np.stack([eq, raw, p, d], axis=-1)[:, :7]
    left, right = candidates[:, :-1], candidates[:, 1:]
    sums = left + right
    total = sums[:, :, 0]
    shares = quotient(left, sums, 0.5)

    shares = np.where(sums > 0, shares, shares[:, :, :1])
    share = shares[:, :, 0]
    gap = abs(np.diff(low[:, :7], axis=1))
    taper = np.maximum(1.0 - (gap / (2 * PAIR_WIDTH_EV)) ** 2, 0.0) ** 2
    delta = (p[:, :7] + d[:, :7]) * 0.5 - raw[:, :7]
    da, db = delta[:, :-1], delta[:, 1:]
    opposite = np.where(
        da * db < 0.0,
        2.0 * np.minimum(abs(da), abs(db)) / (BRIGHT_CUT + abs(da) + abs(db)),
        0.0,
    )
    rank = np.broadcast_to(np.linspace(-1.0, 1.0, 6), gap.shape)
    den = PAIR_SCALE + total
    x = np.stack(
        [
            np.ones_like(gap),
            rank,
            np.minimum(gap / PAIR_WIDTH_EV, 2.0) - 1.0,
            np.tanh(np.log((BRIGHT_CUT + total) / PAIR_SCALE)),
            2 * share - 1.0,
            (abs(left[:, :, 2] - left[:, :, 3]) + abs(right[:, :, 2] - right[:, :, 3]))
            / (BRIGHT_CUT + 3 * total),
            opposite,
            (total - sums[:, :, 1]) / den,
            share - shares[:, :, 1],
            abs(shares[:, :, 2] - shares[:, :, 3]),
        ],
        axis=-1,
    )

    def basis(a):
        return np.stack(
            [a[:, :, 1] - a[:, :, 0], 0.5 * (a[:, :, 2] - a[:, :, 3])], axis=-1
        )

    axes = (sums, shares, left, right)
    design = np.stack([basis(a) for a in axes], axis=-2)
    check(
        x.shape[-1] == len(PAIR_FEATURES) and np.isfinite(x).all(), "Bad pair features"
    )
    if variant == "nogap":
        taper = np.ones_like(gap)
        x[:, :, PAIR_FEATURES.index("gap")] = 0.0
    elif variant == "ungated":
        gate[:, :7] = [1.0, 0.0, 0.0]
    else:
        check(variant == "main", "Unsupported pair model")
    return dict(eq=eq, gate=gate, gap=gap, taper=taper, x=x, axes=axes, z=design)


def edge_weights(paired, partition=True):

    q = paired["taper"]
    incident_q = incident(q)
    norm = np.maximum(1.0, np.maximum(incident_q[:, :-1], incident_q[:, 1:]))
    g = q / norm
    room = paired["gate"][:, :7, 0] if partition else np.ones_like(incident_q)
    alpha = g * np.minimum(room[:, :-1], room[:, 1:])
    check((incident(alpha) <= room + 1.0e-12).all(), "Pair overlap exceeds gate budget")
    return alpha


def fit_pairs(banks, variant="main"):

    dim = 2 * len(PAIR_FEATURES)
    acc = np.zeros((len(PAIR_HEADS), dim, dim))
    rhs = np.zeros((len(PAIR_HEADS), dim))
    evidence = []
    for low, p, d, y in banks:
        a = pair_inputs((low, p, d), variant)
        alpha = edge_weights(a)
        use = alpha > 0
        evidence.append([int(use.sum()), float(alpha.sum())])
        if not use.any():
            continue
        x = a["x"][use]
        base = np.stack([u[:, :, 0][use] for u in a["axes"]], axis=1)
        yl, yr = y[:, :6][use], y[:, 1:7][use]
        yt = yl + yr
        targets = np.column_stack([yt, yl, yl, yr])
        factor = np.ones_like(base)
        factor[:, 1] = yt
        residual = targets - factor * base

        w = np.sqrt(alpha[use] / alpha.sum()) / np.sqrt(PAIR_SCALE**2 + base[:, 0] ** 2)
        for j in range(len(PAIR_HEADS)):
            z = a["z"][:, :, j, :][use] * factor[:, j, None]
            design = (z[:, :, None] * x[:, None, :]).reshape(-1, dim) * w[:, None]
            acc[j] += design.T @ design
            rhs[j] += design.T @ (residual[:, j] * w)
    coefs = np.zeros_like(rhs)
    for j in range(len(coefs)):
        scale = acc[j, 0, 0] + acc[j, dim // 2, dim // 2]
        if scale > 1.0e-14 and sum(n > 0 for n, _ in evidence) >= 2:
            coefs[j] = np.linalg.solve(
                acc[j] + PAIR_RIDGE * scale * np.eye(dim), rhs[j]
            )
    check(np.isfinite(coefs).all(), "Invalid pair fit")
    return coefs.reshape(len(PAIR_HEADS), 2, -1), evidence


def all_fits(banks):
    check(len(banks) == 8, "Need eight source banks for pair fits")
    return {mode: fit_pairs(banks, mode) for mode in ("main", "nogap", "ungated")}


def bounded_heads(a, coeff, n):
    raw_heads = []
    bounded = []
    for j, candidates in enumerate(a["axes"][:n]):
        w = a["x"] @ coeff[j].T
        diff = (a["z"][:, :, j, :] * w).sum(-1)
        value = candidates[:, :, 0] + diff
        raw_heads.append(value)
        bounded.append(np.clip(value, candidates.min(2), candidates.max(2)))
    return bounded, raw_heads


def pair_predictions(test, constant, mg, fits):
    coeff = fits["main"][0]
    a = pair_inputs(test)
    gate, eq = a["gate"], a["eq"]
    raw = test[0][:, 10:]

    def lock(p):
        return np.c_[p[:, :7], mg[:, 7:]]

    baseline = lock(eq)
    initial = lock(gate[:, :, 0] * eq + gate[:, :, 1] * constant)
    hard = lock(np.where(raw < WEAK_CUT, constant, eq))
    alpha = edge_weights(a)

    heads, unbounded = bounded_heads(a, coeff, 4)
    total, share = heads[:2]
    t0, p0 = (u[:, :, 0] for u in a["axes"][:2])

    def scatter(start, frac, dl, dr):
        result = start.copy()
        result[:, :6] += frac * dl
        result[:, 1:7] += frac * dr
        check(
            np.isfinite(result).all() and result.min() >= -2.0e-12,
            "Invalid pair intensities",
        )
        return np.maximum(result, 0.0)

    dt = total - t0
    move = total * (share - p0)
    dl = p0 * dt + move
    dr = (1.0 - p0) * dt - move
    pred = scatter(initial, alpha, dl, dr)
    pure = t0 * (share - p0)
    shareonly = scatter(initial, alpha, pure, -pure)
    totalonly = scatter(initial, alpha, p0 * dt, (1.0 - p0) * dt)
    paironly = scatter(baseline, edge_weights(a, False), dl, dr)
    out = {
        EQUAL_BLEND: baseline,
        HARD: hard,
        MFEXCITE: initial,
        PAIR_FRACTION: shareonly,
        PAIR_SUM: totalonly,
        PAIR_ONLY: paironly,
        PAIR_MODEL: pred,
    }
    l, r = (np.maximum(v, 0.0) for v in unbounded[2:])
    sm, sh = a["axes"][:2]
    t = np.clip(l + r, sm.min(2), sm.max(2))
    pi = np.clip(quotient(l, l + r, p0), sh.min(2), sh.max(2))
    out[DIRECT_PAIR] = scatter(
        initial, alpha, t * pi - eq[:, :6], t * (1.0 - pi) - eq[:, 1:7]
    )
    plain = line_gate(raw, *test[1:], tilt=False)
    out[SMOOTH] = lock(plain[:, :, 0] * eq + plain[:, :, 1] * constant)
    for variant, label, start in [
        ("nogap", NO_GAP, initial),
        ("ungated", UNGATED_PAIR, baseline),
    ]:
        alt = pair_inputs(test, variant)
        (t, pi), _ = bounded_heads(alt, fits[variant][0], 2)
        inc_l = p0 * (t - t0) + t * (pi - p0)
        inc_r = (1.0 - p0) * (t - t0) - t * (pi - p0)
        out[label] = scatter(start, edge_weights(alt), inc_l, inc_r)
    for name, f in out.items():
        np.testing.assert_array_equal(f[:, 7:], mg[:, 7:])
        check(np.isfinite(f).all() and f.min() >= 0, "Invalid output: " + name)
        if name not in (EQUAL_BLEND, PAIR_ONLY, UNGATED_PAIR):
            weak = (raw < WEAK_CUT) & (np.arange(10) < 7)
            np.testing.assert_array_equal(f[weak], constant[weak])
    np.testing.assert_allclose((shareonly - initial).sum(1), 0.0, atol=2.0e-12)
    np.testing.assert_allclose(
        (pred - initial).sum(1), (alpha * dt).sum(1), atol=2.0e-12
    )
    np.testing.assert_allclose((pred - totalonly).sum(1), 0.0, atol=2.0e-12)
    edges = np.stack(
        [a["gap"], a["taper"], alpha, t0, total, p0, share, alpha * dl, alpha * dr],
        axis=2,
    )
    return out, gate, edges


def same(x, y, label):
    np.testing.assert_allclose(
        x, y, atol=2e-10, rtol=2e-8, equal_nan=False, err_msg=label
    )


def spectrum(y, anchor, strengths, sigma):

    ref_e, ref_f = y[:, :10], y[:, 10:]
    norm = 2 * np.sqrt(np.pi) * sigma

    def kernel(a, b):
        return np.exp(-(((a[:, :, None] - b[:, None, :]) / (2 * sigma)) ** 2)) / norm

    def matvec(k, x):
        return np.einsum("nij,nj->ni", k, x)

    def dot(a, b):
        return np.einsum("ni,ni->n", a, b)

    ka = kernel(anchor, anchor)
    z = matvec(ka, ref_f)
    cross = matvec(kernel(anchor, ref_e), ref_f)
    yy = dot(ref_f, matvec(kernel(ref_e, ref_e), ref_f))
    pos = np.maximum(yy + dot(ref_f, z) - 2 * dot(ref_f, cross), 0.0)
    out = {}
    for m, pred in strengths.items():
        p = np.maximum(pred, 0.0)
        kp = matvec(ka, p)
        ise = np.maximum(yy + dot(p, kp) - 2 * dot(p, cross), 0.0)
        df = p - ref_f
        intensity = dot(df, kp - z)
        interaction = 2 * dot(df, z - cross)
        same(ise, pos + intensity + interaction, m + " ISE decomposition")
        out[m] = (ise, intensity, interaction, p, kp)

    return pos, out


def masked_mae(r, mask):
    return np.abs(r[mask]).mean() if mask.any() else np.nan


def threshold_metrics(raw, y, p):
    lf = (raw < 0.001) & (np.arange(10) < 7)
    sw = lf & (y < 0.001)
    bw = (raw >= 0.001) & (y < 0.001) & (np.arange(10) < 7)
    activated = lf & (y >= 0.01)
    called = lf & (p >= 0.01)
    tp = int((called & activated).sum())
    fp = int((called & sw).sum())
    mid = int((called & ~sw & ~activated).sum())

    def frac(a, b):
        return a / b if b else np.nan

    return dict(
        LowTrueBrightN=tp,
        LowFalseStillN=fp,
        LowFalseMidN=mid,
        LowStillN=int(sw.sum()),
        LowCalledN=int(called.sum()),
        LowFalseBrightRate=frac(fp, sw.sum()),
        LowActRecall=frac(tp, activated.sum()),
        LowActPrecision=frac(tp, called.sum()),
        LowStillMAE=masked_mae(p - y, sw),
        LowBecameMAE=masked_mae(p - y, bw),
    )


def score_fold(seed, name, truth, energy, pred):
    f = truth[:, 10:]
    raw = pred[UNCORRECTED]
    rows, detail, states, spectra, terms = [], [], [], [], []
    n = len(f)
    check(set(pred) == set(METHODS), "Incomplete model set")
    for method in METHODS:
        p = pred[method]
        check(p.shape == f.shape and np.isfinite(p).all() and p.min() >= 0, method)
        r = p - f
        mse = (r * r).mean(0)
        var = f.var(0)
        rmse = np.sqrt(mse)
        weak = raw < 0.001
        refweak = f < 0.001
        active = weak & (f >= 0.01)
        scores = dict(
            Seed=seed,
            Method=method,
            Molecule=name,
            N=n,
            f_RMSE=rmse.mean(),
            f_MAE=abs(r).mean(),
            ActivatedMAE=masked_mae(r, active),
            RefWeakMAE=masked_mae(r, refweak),
            StillWeakMAE=masked_mae(r, weak & refweak),
            BecameWeakMAE=masked_mae(r, ~weak & refweak),
        )
        rows.append(scores)
        r2 = 1 - np.divide(mse, var, out=np.full(10, np.nan), where=var > 1.0e-20)
        detail.append(
            dict(
                **scores,
                Low_RMSE=rmse[:7].mean(),
                LFWeakMAE=masked_mae(r, weak),
                LowActivatedN=int(active[:, :7].sum()),
                f_R2=np.nanmean(r2) if np.isfinite(r2).any() else np.nan,
                VarianceWeightedR2=(
                    1 - mse.sum() / var.sum() if var.sum() > 0 else np.nan
                ),
                **threshold_metrics(raw, f, p),
            )
        )
        for j in range(10):
            states.append(
                dict(
                    Seed=seed,
                    Method=method,
                    Molecule=name,
                    N=n,
                    State=j + 1,
                    E_RMSE=np.sqrt(np.mean((truth[:, j] - energy[:, j]) ** 2)),
                    f_RMSE=rmse[j],
                    f_MAE=abs(r[:, j]).mean(),
                    Bias=r[:, j].mean(),
                    f_R2=r2[j],
                    SSE=mse[j] * n,
                )
            )
    for sig in SIGMAS:
        pos, out = spectrum(truth, energy, pred, sig)
        parts = {}
        for row in rows:
            m = row["Method"]
            ise, strength, inter, p, _ = out[m]
            diag = ((p - f) ** 2).sum(1).mean() / (2 * np.sqrt(np.pi) * sig)
            row[f"ISE_{sig:.2f}"] = ise.mean()
            parts[m] = np.array(
                [diag, strength.mean() - diag, inter.mean(), ise.mean()]
            )
            spectra.append(
                dict(
                    Seed=seed,
                    Molecule=name,
                    Method=m,
                    SigmaEV=sig,
                    PositionISE=pos.mean(),
                    Diagonal=diag,
                    Overlap=strength.mean() - diag,
                    Interaction=inter.mean(),
                    SpectrumISE=ise.mean(),
                )
            )
        for m, b in COMPARE:
            diag, overlap, inter, delta = parts[m] - parts[b]
            same(diag + overlap + inter, delta, "Spectral decomposition")
            terms.append(
                dict(
                    Seed=seed,
                    Method=m,
                    Reference=b,
                    Molecule=name,
                    SigmaEV=sig,
                    Diagonal=diag,
                    Overlap=overlap,
                    Interaction=inter,
                    DeltaISE=delta,
                )
            )
    return rows, detail, states, spectra, terms


def summarize_seed(seed, blocks):
    folds, detail, states, spectra, terms = [
        pd.DataFrame([r for block in blocks for r in block[i]]) for i in range(5)
    ]
    check(
        len(folds) == 9 * len(METHODS)
        and not folds.duplicated(["Molecule", "Method"]).any(),
        "Incomplete folds",
    )
    overview = []
    pooled = []

    def rmse(group):
        return np.sqrt(group.SSE.sum() / group.N.sum())

    for method in METHODS:
        q = folds[folds.Method == method]
        t = states[states.Method == method]
        u = detail[detail.Method == method]
        row = dict(
            Method=method,
            Molecules=len(q),
            Lines=int(t.N.sum()),
            MacroRankRMSE=q.f_RMSE.mean(),
            PooledRMSE=rmse(t),
            PooledLowRMSE=rmse(t[t.State < 8]),
            PooledTailRMSE=rmse(t[t.State >= 8]),
            MacroMAE=q.f_MAE.mean(),
            MacroRefWeakMAE=q.RefWeakMAE.mean(),
            MacroActivatedMAE=q.ActivatedMAE.mean(),
            MacroSpectrumISE=q["ISE_0.10"].mean(),
        )
        for col in (
            "Low_RMSE",
            "LFWeakMAE",
            "StillWeakMAE",
            "BecameWeakMAE",
            "f_R2",
            "VarianceWeightedR2",
        ):
            row[col] = u[col].mean()
        for col in (
            "LowCalledN",
            "LowTrueBrightN",
            "LowActivatedN",
            "LowFalseStillN",
            "LowFalseMidN",
        ):
            row[col] = int(u[col].sum())
        tp = row["LowTrueBrightN"]
        check(
            tp + row["LowFalseStillN"] + row["LowFalseMidN"] == row["LowCalledN"],
            "Detection counts",
        )
        row["Precision"] = tp / row["LowCalledN"] if row["LowCalledN"] else np.nan
        row["Recall"] = tp / row["LowActivatedN"] if row["LowActivatedN"] else np.nan
        row["Seed"] = seed
        overview.append(row)
        for drop in ["None", *NAMES]:
            pooled.append(
                dict(
                    Seed=seed,
                    Method=method,
                    Excluded=drop,
                    PooledRMSE=rmse(t[t.Molecule != drop]),
                )
            )
    log.info(
        "Seed %d | MFExcite | macro RMSE %.8f | ISE %.8f",
        seed,
        overview[7]["MacroRankRMSE"],
        overview[7]["MacroSpectrumISE"],
    )
    return dict(
        Folds=folds,
        SpectralTerms=terms,
        SeedOverview=pd.DataFrame(overview),
        PooledSensitivity=pd.DataFrame(pooled),
        States=states,
        Spectrum=spectra,
        Detection=detail,
    )


def cached_fit(folder, ids, test_ids, tag, fit, positive=True):
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "prediction.npz"
    if RESUME and path.exists():
        with np.load(path, allow_pickle=False) as f:
            np.testing.assert_array_equal(f["training"], ids)
            np.testing.assert_array_equal(f["indices"], test_ids)
            pred = f["prediction"]
        log.info("Reused %s", tag)
    else:
        with timed(tag):
            pred = fit(folder)
            check(
                pred.shape == (len(test_ids), 10)
                and np.isfinite(pred).all()
                and (not positive or pred.min() >= 0),
                tag,
            )
            save_arrays(path, training=ids, indices=test_ids, prediction=pred)
            (folder / "progress.pt").unlink(missing_ok=True)
    check(
        pred.shape == (len(test_ids), 10)
        and np.isfinite(pred).all()
        and (not positive or pred.min() >= 0),
        tag,
    )
    return pred.astype(float)


def run_seed(seed, train, root):
    models = root / "Models"
    dest = root / "Predictions"
    dest.mkdir(parents=True, exist_ok=True)
    outer = {}
    pairs = {}

    def graph(key, mode, ids, ix, stage):
        tag = f"Seed {seed} | {stage} | {key} | {mode}"
        return cached_fit(
            models / key / mode.replace(" ", ""),
            ids,
            ix,
            tag,
            lambda folder: train(ids, ix, LOW_BASIS, mode, seed, tag, folder),
        )

    with timed(f"Seed {seed} | outer training"):
        for j, i in enumerate([2, 0, 1, 3, 4, 5, 6, 7, 8], 1):
            tr = TR[MOL[TR] != i]
            va = VA[MOL[VA] != i]
            ix = np.r_[TR[MOL[TR] == i], VA[MOL[VA] == i]]
            tag = NAMES[i]
            check(
                len(np.unique(MOL[tr])) == 8
                and not np.intersect1d(np.r_[tr, va, TE], ix).size,
                "Outer split",
            )
            energy = cached_fit(
                models / tag / "Energy",
                tr,
                ix,
                f"Seed {seed} | outer {j}/9 | {tag} | XGBoost",
                lambda folder, tr=tr, va=va, ix=ix: fit_energy(
                    tr, va, ix, seed, folder
                ),
                False,
            )
            outer[i] = (
                ix,
                va,
                energy,
                *(graph(tag, mode, tr, ix, f"outer {j}/9") for mode in GRAPHS),
            )
    with timed(f"Seed {seed} | pair-excluded training"):
        for j, (a, b) in enumerate(itertools.combinations(range(9), 2), 1):
            ids = TR[~np.isin(MOL[TR], [a, b])]
            ix = VA[np.isin(MOL[VA], [a, b])]
            check(
                len(np.unique(MOL[ids])) == 7
                and not np.intersect1d(TE, np.r_[ids, ix]).size,
                "Inner split",
            )
            name = NAMES[a] + "_" + NAMES[b]
            pairs[a, b] = (
                ix,
                *(graph(name, mode, ids, ix, f"pair {j}/36") for mode in GRAPHS),
            )
    blocks = []
    for i, name in enumerate(NAMES):
        ix, va, energy, p, d = outer[i]
        low = Y[ix, LOW_BASIS].astype(float)
        with timed(f"Seed {seed} | {name} | {ALGORITHM}"):
            banks = []
            for j in range(9):
                if i == j:
                    continue
                ids, p1, p2 = pairs[tuple(sorted((i, j)))]
                select = MOL[ids] == j
                picked = ids[select]
                np.testing.assert_array_equal(picked, va[MOL[va] == j])
                banks.append(
                    (
                        Y[picked, LOW_BASIS].astype(float),
                        p1[select],
                        p2[select],
                        Y[picked, 2, 10:].astype(float),
                    )
                )
            pred, params = intensity_dependent_blending(banks, (low, p, d))
            pred[FIXED_DIPOLE] = low[:, 10:] * np.maximum(energy, 0.0) / low[:, :10]
            same(
                pred[MFEXCITE][:, :7],
                (
                    params["gate"][:, :, 0] * pred[EQUAL_BLEND]
                    + params["gate"][:, :, 1] * pred[SHRINKAGE]
                )[:, :7],
                "Blending",
            )
            same(pred[MFEXCITE][:, 7:], pred[MEAN_GAIN][:, 7:], "Tail")
            y = Y[ix, 2].astype(float)
            save_arrays(
                dest / (name + ".npz"),
                indices=ix,
                source_id=SOURCE_ID[ix],
                low=low,
                reference=y,
                energy=energy,
                pooled_graph=p,
                dual_graph=d,
                **params,
                **pred,
            )
        with timed(f"Seed {seed} | {name} | metrics and spectra"):
            blocks.append(score_fold(seed, name, y, energy, pred))
    result = summarize_seed(seed, blocks)
    write_frames(root, result)
    return result


def write_frames(folder, tables):
    folder.mkdir(parents=True, exist_ok=True)
    for name, df in tables.items():
        df.to_csv(
            folder / (name + ".csv"),
            index=False,
            encoding="utf-8-sig",
            float_format="%.15g",
        )


def aggregate(obs, terms, overview, pooled):
    check(obs.groupby("Molecule").N.nunique().max() == 1, "Fold sizes changed")
    metrics = list(obs.columns[4:])
    byseed = obs.groupby(["Seed", "Method"])[metrics].mean()
    means = obs.groupby(["Method", "Molecule"])[metrics].mean()
    summary = byseed.groupby(level="Method").agg(["mean", "std"])
    summary.columns = ["_".join(x) for x in summary.columns]
    pairs = []
    for m, b in (
        terms[["Method", "Reference"]]
        .drop_duplicates()
        .itertuples(index=False, name=None)
    ):
        for metric in metrics:
            v = means.loc[m, metric] - means.loc[b, metric]
            loo = (v.sum() - v) / 8
            sd = byseed[metric].unstack()[m] - byseed[metric].unstack()[b]
            base = means.loc[b, metric].mean()
            pairs.append(
                dict(
                    Method=m,
                    Reference=b,
                    Metric=metric,
                    MeanDelta=v.mean(),
                    MedianDelta=v.median(),
                    GainPct=-100 * v.mean() / base if base else np.nan,
                    Wins=int((v < 0).sum()),
                    Ties=int((v == 0).sum()),
                    Losses=int((v > 0).sum()),
                    MinDrop=loo.min(),
                    MaxDrop=loo.max(),
                    WithoutDMABN=loo.dmabn,
                    WithoutUrocanic=loo.urocanic,
                    **{f"Delta_{k}": x for k, x in sd.items()},
                )
            )
    tables = dict(
        PooledSensitivity=pooled,
        Folds=obs,
        SeedOverview=overview,
        SeedMeans=byseed.reset_index(),
        MoleculeMeans=means.reset_index(),
        Summary=summary.reset_index(),
        Paired=pd.DataFrame(pairs),
        SpectralTerms=terms,
        SpectralMeans=terms.groupby(["Method", "Reference", "SigmaEV"])[
            ["Diagonal", "Overlap", "Interaction", "DeltaISE"]
        ]
        .mean()
        .reset_index(),
    )
    return tables


def configure_plots():
    installed = {
        entry.name.casefold(): entry.name for entry in font_manager.fontManager.ttflist
    }
    face = next(
        (
            installed[name.casefold()]
            for name in FONT_PREFERENCES
            if name.casefold() in installed
        ),
        "DejaVu Sans",
    )
    path = font_manager.findfont(font_manager.FontProperties(family=[face]))
    log.info("Font | %s | %s", face, path)
    plt.rcParams.update(
        {
            "font.family": face,
            "font.size": TEXT_SIZE,
            "axes.labelsize": LABEL_SIZE,
            "xtick.labelsize": TICK_SIZE,
            "ytick.labelsize": TICK_SIZE,
            "legend.fontsize": LEGEND_SIZE,
            "axes.titlesize": LABEL_SIZE,
            "axes.prop_cycle": cycler(color=COLORS),
            "axes.linewidth": 0.9,
            "legend.frameon": False,
            "axes.unicode_minus": False,
            "savefig.facecolor": "white",
            "figure.facecolor": "white",
        }
    )
    return face


def sheet(folder, name, df):
    df.to_csv(
        folder / (name + ".dat"),
        sep="\t",
        index=False,
        float_format="%.15g",
        na_rep="NA",
        encoding="utf-8",
    )
    df.to_csv(
        folder / (name + ".csv"),
        index=False,
        float_format="%.15g",
        encoding="utf-8-sig",
    )


def save_figure(fig, folder, name):
    fig.savefig(
        folder / (name + ".jpg"),
        dpi=DPI,
        bbox_inches="tight",
        pad_inches=0.14,
        pil_kwargs={"quality": 97, "subsampling": 0},
    )
    plt.close(fig)
    log.info("Saved %s/%s", folder.name, name)


def panel(ax, key, title):
    ax.set_title(
        f"({key})  {title}", loc="left", pad=13, fontsize=PANEL_SIZE, fontweight="bold"
    )


def figure1(folder):
    fig, (flow, ax) = plt.subplots(
        1, 2, figsize=(12.5, 5.4), gridspec_kw={"width_ratios": [1.27, 1]}
    )
    fig.subplots_adjust(wspace=0.27)
    panel(flow, "a", "MFExcite workflow")
    flow.set(xlim=(0, 1), ylim=(0, 1))
    flow.axis("off")
    boxes = [
        (0.5, 0.91, 0.93, 0.13, "Geometry and 6-31G properties", 0),
        (0.17, 0.675, 0.315, 0.145, "Pooled Graph", 1),
        (0.5, 0.675, 0.29, 0.145, "Dual Graph", 2),
        (0.83, 0.675, 0.315, 0.145, "6-31G strengths", 3),
        (0.5, 0.455, 0.79, 0.126, ALGORITHM, 4),
        (0.71, 0.255, 0.5, 0.125, "Oscillator strengths", 2),
        (0.205, 0.255, 0.36, 0.125, "XGBoost energies", 0),
        (0.5, 0.058, 0.76, 0.11, "def2-TZVP absorption spectrum", 1),
    ]
    connections = [
        (0, 1),
        (0, 2),
        (0, 3),
        (1, 4),
        (2, 4),
        (3, 4),
        (4, 5),
        (0, 6),
        (5, 7),
        (6, 7),
    ]
    for i, j in connections:
        x, y, w, h, *_ = boxes[i]
        u, v, b, k, *_ = boxes[j]
        if (i, j) == (0, 6):
            flow.plot(
                [0.035, -0.014, -0.014],
                [0.91, 0.91, v],
                color=".28",
                lw=1.2,
                clip_on=False,
            )
            start, end = (-0.014, v), (u - b / 2, v)
        else:
            sx = u if i in (0, 4) else x
            start, end = (sx, y - h / 2), (sx, v + k / 2)
        flow.add_patch(
            FancyArrowPatch(
                start,
                end,
                arrowstyle="-|>",
                mutation_scale=13,
                lw=1.15,
                color=".28",
                clip_on=False,
            )
        )
    for x, y, w, h, label, c in boxes:
        flow.add_patch(
            FancyBboxPatch(
                (x - w / 2, y - h / 2),
                w,
                h,
                boxstyle="round,pad=0.003,rounding_size=.018",
                edgecolor=COLORS[c],
                facecolor=matplotlib.colors.to_rgba(COLORS[c], 0.09),
                lw=1.45,
            )
        )
        flow.text(x, y, label, ha="center", va="center", fontsize=TEXT_SIZE)
    sheet(
        folder,
        "Figure1a",
        pd.DataFrame(
            [dict(Source=boxes[i][4], Target=boxes[j][4]) for i, j in connections]
        ),
    )
    panel(ax, "b", "Intensity-dependent weights")
    x = np.geomspace(1.0e-4, 0.1, 601)
    t = np.clip(np.log10(x / WEAK_CUT) / np.log10(BRIGHT_CUT / WEAK_CUT), 0, 1)
    s = t * t * (3 - 2 * t)
    data = {"LowBasisStrength": x}
    for i, d in enumerate([0, 0.25, 0.5, 0.75]):
        weight = s * (1 - d * (1 - s))
        data[f"Weight_D_{d:.2f}"] = weight
        ax.semilogx(x, weight, lw=2.1, label=f"D = {d:.2f}", color=COLORS[i])
    for v in [WEAK_CUT, BRIGHT_CUT]:
        ax.axvline(v, color=".48", ls="--", lw=1, zorder=0)
    ax.set(
        xlim=(x.min(), x.max()),
        ylim=(-0.03, 1.04),
        xlabel="6-31G oscillator strength",
        ylabel="Weight of Equal Blend",
    )
    ax.legend(loc="upper left")
    df = pd.DataFrame(data)
    sheet(folder, "Figure1", df)
    save_figure(fig, folder, "Figure1")


def differences(folds, metric):
    index = ["Molecule", "Seed"]
    x = folds.pivot(index=index, columns="Method", values=metric)
    z = (x[MFEXCITE] - x[EQUAL_BLEND]).unstack().reindex(index=NAMES, columns=SEEDS)
    z["Mean"] = z.mean(axis=1)
    return z


def molecule_axis(ax):
    ax.set_yticks(np.arange(9), DISPLAY)
    ax.set_ylim(8.6, -0.65)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=".89", lw=0.7)
    ax.xaxis.set_major_locator(MaxNLocator(5))


def draw_delta(ax, d, scale=1):
    molecule_axis(ax)
    y = np.arange(9)
    ax.axvline(0, color=".32", ls="--", lw=1)
    for i, key in enumerate([*SEEDS, "Mean"]):
        mean = key == "Mean"
        ax.scatter(
            d[key] * scale,
            y + (i - 1) * 0.15 if not mean else y,
            color=COLORS[i % 5],
            marker="D" if mean else "o",
            s=48 if mean else 32,
            label="Mean" if mean else f"Seed {key}",
            edgecolors="white",
            linewidths=0.55,
            zorder=3 if mean else 2,
        )
    ax.margins(x=0.12)


def figure2(folder, tables):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.4, 5.9), sharey=True)
    fig.subplots_adjust(wspace=0.12, bottom=0.24)
    panel(a, "a", "Oscillator strength errors")
    panel(b, "b", "MFExcite minus Equal Blend")
    molecule_axis(a)
    rows = (
        tables["MoleculeMeans"]
        .pivot(index="Molecule", columns="Method", values="f_RMSE")
        .loc[list(NAMES), [UNCORRECTED, EQUAL_BLEND, MFEXCITE]]
    )
    for i, key in enumerate([EQUAL_BLEND, MFEXCITE, UNCORRECTED]):
        a.scatter(
            rows[key],
            np.arange(9) + (i - 1) * 0.17,
            s=43,
            marker=["o", "s", "D"][i],
            label=key,
            color=COLORS[i],
        )
    a.set_xlabel("RMSE")
    a.set_xlim(left=0)
    delta = differences(tables["Folds"], "f_RMSE")
    draw_delta(b, delta, 1000)
    b.set_xlabel("ΔRMSE (× $10^{-3}$)")
    for axis, k in ((a, 3), (b, 4)):
        axis.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.16),
            ncol=k,
            columnspacing=0.9,
            handletextpad=0.25,
            handlelength=1.1,
        )
    sheet(folder, "Figure2", rows.join(delta.add_prefix("Delta_")).reset_index())
    save_figure(fig, folder, "Figure2")


def figure3(folder, tables):
    fig = plt.figure(figsize=(13.7, 5.1))
    grid = fig.add_gridspec(
        1, 4, width_ratios=[1.11, 0.74, 0.74, 1.32], wspace=0.5, bottom=0.22, top=0.8
    )
    a, b, c, d = [fig.add_subplot(grid[i]) for i in range(4)]
    panel(a, "a", "Weak inputs")
    groups = [
        ("Persistently weak", "f < 0.001"),
        ("Intermediate", "0.001 ≤ f < 0.01"),
        ("Brightened", "f ≥ 0.01"),
    ]
    a.axis("off")
    a.text(
        0.5,
        0.95,
        "6-31G   f < 0.001",
        ha="center",
        va="center",
        transform=a.transAxes,
        fontsize=LABEL_SIZE,
    )
    a.annotate(
        "", xy=(0.5, 0.76), xytext=(0.5, 0.9), arrowprops=dict(arrowstyle="->", lw=1.25)
    )
    a.text(0.5, 0.717, "def2-TZVP", ha="center", va="center", fontsize=LABEL_SIZE)
    for k, (name, cut) in enumerate(groups):
        y = 0.56 - k * 0.22
        a.add_patch(
            FancyBboxPatch(
                (0.04, y - 0.083),
                0.92,
                0.166,
                boxstyle="round,pad=.01,rounding_size=.02",
                fc=matplotlib.colors.to_rgba(COLORS[k], 0.09),
                ec=COLORS[k],
                lw=1.3,
            )
        )
        a.text(0.5, y, name + "\n" + cut, ha="center", va="center", fontsize=TEXT_SIZE)
    sheet(
        folder,
        "Figure3a",
        pd.DataFrame(groups, columns=["Group", "ReferenceCondition"]).assign(
            LowCondition="f < 0.001"
        ),
    )
    panel(b, "b", "Absolute errors")
    panel(d, "c", "Detection")
    o = tables["SeedOverview"]
    cols = ["MacroActivatedMAE", "StillWeakMAE", "Precision", "Recall"]
    v = o[o.Method.isin([EQUAL_BLEND, MFEXCITE])][["Seed", "Method", *cols]]
    sheet(folder, "Figure3", v)
    means = v.groupby("Method")[cols].mean().loc[[EQUAL_BLEND, MFEXCITE]]
    for ax, key, label in [
        (b, cols[0], "Brightened"),
        (c, cols[1], "Persistently weak"),
    ]:
        vals = means[key].values
        bars = ax.bar([0, 1], vals, color=COLORS[:2], width=0.67)
        ax.set_xticks([])
        ax.set_xlabel(label, labelpad=10, fontsize=LABEL_SIZE)
        if ax == b:
            ax.set_ylabel("MAE")
        ax.set_ylim(0, max(0.0001, np.nanmax(vals) * 1.23))
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.bar_label(bars, fmt="%.4f", padding=3, fontsize=TEXT_SIZE)
    x = np.arange(2)
    for i, method in enumerate((EQUAL_BLEND, MFEXCITE)):
        bars = d.bar(
            x + 0.37 * (i - 0.5),
            means.loc[method, ["Precision", "Recall"]] * 100,
            width=0.36,
            label=method,
            color=COLORS[i],
        )
        d.bar_label(bars, fmt="%.2f", padding=3, fontsize=TEXT_SIZE)
    d.set_xticks(x, ["Precision", "Recall"])
    d.set_ylim(0, 100)
    d.set_ylabel("Detection score (%)")
    handles, labels = d.get_legend_handles_labels()
    fig.legend(
        handles, labels, loc="lower center", bbox_to_anchor=(0.63, 0.005), ncol=2
    )
    save_figure(fig, folder, "Figure3")


def figure4(folder, tables):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.2, 5.1))
    fig.subplots_adjust(bottom=0.27, wspace=0.25)
    panel(a, "a", "Residual cancellation (schematic)")
    x = np.linspace(-0.45, 0.45, 901)
    first = np.exp(-0.5 * ((x + 0.045) / 0.1) ** 2)
    second = -0.85 * np.exp(-0.5 * ((x - 0.045) / 0.1) ** 2)
    a.axhline(0, lw=0.9, color=".45")
    for i, (v, label) in enumerate(
        [(first, "Line 1"), (second, "Line 2"), (first + second, "Sum")]
    ):
        a.plot(
            x,
            v,
            lw=2.4 if i == 2 else 1.8,
            ls="-" if i == 2 else "--",
            color=COLORS[i],
            label=label,
        )
    a.fill_between(x, 0, first + second, alpha=0.12, color=COLORS[2])
    a.set(
        xlabel="Relative energy (eV)",
        ylabel="Intensity residual (a.u.)",
        xlim=(-0.45, 0.45),
    )
    sheet(
        folder,
        "Figure4a",
        pd.DataFrame(
            dict(RelativeEnergy_eV=x, Line1=first, Line2=second, Sum=first + second)
        ),
    )
    panel(b, "b", "MFExcite minus Equal Blend")
    t = tables["SpectralMeans"]
    q = t[(t.Method == MFEXCITE) & (t.Reference == EQUAL_BLEND)].sort_values("SigmaEV")
    x = np.arange(len(q))
    b.axhline(0, lw=1, color=".35")
    for i, (key, label) in enumerate(
        zip(
            ["Diagonal", "Overlap", "Interaction"],
            ["Single-line", "Overlap", "Interaction"],
        )
    ):
        b.bar(
            x + (i - 1) * 0.235, q[key] * 1e3, width=0.225, label=label, color=COLORS[i]
        )
    b.scatter(
        x, q.DeltaISE * 1e3, marker="D", s=46, c=COLORS[3], label="Total", zorder=3
    )
    b.set_xticks(x, [f"{v:.2f}" for v in q.SigmaEV])
    b.set(xlabel="Gaussian width σ (eV)", ylabel="ΔISE (× $10^{-3}$ eV$^{-1}$)")
    b.margins(y=0.12)
    for ax, n in [(a, 3), (b, 4)]:
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.21),
            ncol=n,
            handlelength=1.3,
            columnspacing=1,
            handletextpad=0.45,
        )
    sheet(folder, "Figure4", q)
    save_figure(fig, folder, "Figure4")


def supplementary_figures(folder, tables):
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 6.3))
    fig.subplots_adjust(bottom=0.28, wspace=0.28)
    outer = np.eye(9, dtype=int)
    inner = np.zeros((8, 9), dtype=int)
    inner[:, 0] = 1
    inner[:, 1:] = 2 * np.eye(8, dtype=int)
    roles = ["Training", "Held-out target", "Calibration source"]
    data = []
    for i, (ax, z) in enumerate(zip(axes, [outer, inner])):
        panel(ax, "ab"[i], ["Outer folds", "Inner folds for target Acrolein"][i])
        ax.imshow(
            z,
            cmap=matplotlib.colors.ListedColormap(COLORS[:3]),
            vmin=0,
            vmax=2,
            aspect="auto",
        )
        ax.set_xticks(
            range(9), DISPLAY, rotation=45, ha="right", rotation_mode="anchor"
        )
        ax.set_yticks(range(len(z)), range(1, len(z) + 1))
        ax.set_ylabel("Fold")
        ax.set_xticks(np.arange(9) - 0.5, minor=True)
        ax.set_yticks(np.arange(len(z)) - 0.5, minor=True)
        ax.grid(which="minor", color="white", linewidth=2)
        ax.tick_params(which="minor", length=0)
        for (r, c), v in np.ndenumerate(z):
            data.append(
                dict(
                    Level=["Outer", "Inner"][i],
                    Fold=r + 1,
                    Molecule=DISPLAY[c],
                    Role=roles[v],
                )
            )
    fig.legend(
        handles=[
            matplotlib.patches.Patch(color=COLORS[i], label=t)
            for i, t in enumerate(roles)
        ],
        loc="lower center",
        ncol=3,
    )
    sheet(folder, "FigureS1", pd.DataFrame(data))
    save_figure(fig, folder, "FigureS1")
    for number, cols, titles, label in [
        (
            2,
            ["ActivatedMAE", "StillWeakMAE"],
            ["Brightened", "Persistently weak"],
            "ΔMAE (× $10^{-3}$)",
        ),
        (
            3,
            [f"ISE_{sig:.2f}" for sig in SIGMAS],
            [f"σ = {sig:.2f} eV" for sig in SIGMAS],
            "ΔISE (× $10^{-3}$ eV$^{-1}$)",
        ),
    ]:
        fig, axes = plt.subplots(1, len(cols), figsize=(13.1, 5.6), sharey=True)
        fig.subplots_adjust(wspace=0.25, bottom=0.22)
        data = []
        for j, (ax, col, title) in enumerate(zip(axes, cols, titles)):
            panel(ax, "abc"[j], title)
            df = differences(tables["Folds"], col)
            draw_delta(ax, df, 1000)
            ax.set_xlabel(label)
            data.append(df.reset_index().assign(Metric=col))
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, ncol=4, loc="lower center")
        name = f"FigureS{number}"
        sheet(folder, name, pd.concat(data, ignore_index=True))
        save_figure(fig, folder, name)


def model_settings():
    return [
        ("Basis sets", "6-31G to def2-TZVP (CAM-B3LYP)"),
        ("Training seeds", ", ".join(map(str, SEEDS))),
        ("Split seed", str(SPLIT_SEED)),
        ("Molecular splits", "9 outer folds, 36 excluded pairs"),
        ("Energy predictor", "XGBoost, histogram, multi-output residuals"),
        (
            "Energy features",
            f"Element counts, {PAIR_BINS} distance bins per pair, 20 low-basis properties",
        ),
        ("Tree depth / rounds / patience", f"{XGB_DEPTH} / {XGB_ROUNDS} / {PATIENCE}"),
        ("Learning rate / row and column fractions", "0.06 / 0.9 / 0.9"),
        ("Strength predictors", "Pooled Graph and Dual Graph"),
        ("Graph width / layers / heads", f"{DUAL_WIDTH} / {DUAL_DEPTH} / {DUAL_HEADS}"),
        ("Radial basis size / cutoff", f"{N_RBF} / {CUTOFF:g} Å"),
        ("Dipole damping (a.u.)", str(DARK_AU)),
        ("Optimizer / weight decay", "AdamW / 0.0001"),
        (
            "Initial and final learning rates",
            f"{DUAL_LR:g} and {DUAL_LR * 0.05:g}, cosine schedule",
        ),
        (
            "Epochs / batch size / gradient clipping",
            f"{DUAL_EPOCHS} / {DUAL_BATCH} / {DUAL_CLIP:g}",
        ),
        ("Strength weights (S1–S7 / S8–S10)", f"{DUAL_LOW:g} / 1"),
        ("Auxiliary energy / dual KL weights", f"{DUAL_ENERGY:g} / {DUAL_KL:g}"),
        ("Energy scale / profile factor", f"{DUAL_TEMP:g} eV / {DUAL_PROFILE:g}"),
        ("Fusion algorithm", ALGORITHM),
        ("Strength thresholds", f"{WEAK_CUT:g} and {BRIGHT_CUT:g}"),
        (
            "Neighbors / grid step / bandwidth",
            f"{NEIGHBORS} / {1 / GRID:g} / {BANDWIDTH:g}",
        ),
        (
            "Neighborhood width / exchange weight",
            f"{KERNEL_EV:g} eV / {EXCHANGE_WEIGHT:g}",
        ),
        (
            "Calibration ridge / regret / activation",
            f"{CAL_RIDGE:g} / {REGRET_WEIGHT:g} / {SOFT_WEIGHT:g}",
        ),
        (
            "Pair width / ridge / scale",
            f"{PAIR_WIDTH_EV:g} eV / {PAIR_RIDGE:g} / {PAIR_SCALE:g}",
        ),
        ("Gaussian widths (eV)", ", ".join(f"{v:.2f}" for v in SIGMAS)),
    ]


def table_image(folder, name, df):
    sheet(folder, name, df)
    display = df.fillna("—").astype(str)
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.axis("off")
    renderer = fig.canvas.get_renderer()
    prop = font_manager.FontProperties(size=TABLE_SIZE, weight="bold")

    def width(s):
        return renderer.get_text_width_height_descent(str(s), prop, False)[0] / fig.dpi

    widths = np.array([max(map(width, [col, *display[col]])) + 0.33 for col in display])
    fig.set_size_inches(max(5.5, widths.sum()), (len(df) + 1) * TABLE_SIZE * 0.034)
    fig.subplots_adjust(left=0, bottom=0, right=1, top=1)
    obj = ax.table(
        cellText=display.values,
        colLabels=list(display),
        colWidths=widths / widths.sum(),
        cellLoc="center",
        bbox=[0, 0, 1, 1],
    )
    obj.auto_set_font_size(False)
    obj.set_fontsize(TABLE_SIZE)
    for (r, c), cell in obj.get_celld().items():
        cell.set_linewidth(0)
        cell.set_facecolor("white" if r % 2 else (0.956, 0.969, 0.985))
        cell.PAD = 0.06
        if c == 0:
            cell.get_text().set_ha("left")
        if r == 0:
            cell.set_facecolor((0.87, 0.925, 0.97))
            cell.get_text().set_weight("bold")
        elif display.iloc[r - 1, 0] == MFEXCITE:
            cell.get_text().set_weight("bold")
    for y in (0, len(df) / (len(df) + 1), 1):
        ax.plot(
            [0, 1],
            [y, y],
            transform=ax.transAxes,
            lw=1 if y != 1 else 1.4,
            color=".18",
            clip_on=False,
        )
    save_figure(fig, folder, name)


def paper_tables(tables, settings):
    main = OUTPUT / "Main"
    si = OUTPUT / "SI"
    summary = tables["Summary"].set_index("Method")
    ov = tables["SeedOverview"].set_index(["Method", "Seed"])
    result = {}

    def publish(name, cols, rows):
        frame = pd.DataFrame(rows, columns=cols)
        result[name] = frame
        table_image(si if name.startswith("TableS") else main, name, frame)

    def pm(key, metric):
        row = summary.loc[key]
        return f"{row[metric + '_mean']:.6f} ± {row[metric + '_std']:.6f}"

    def pct(v):
        return "—" if pd.isna(v) else f"{100 * v:.2f}"

    publish(
        "Table1",
        ["Model", "RMSE", "MAE", "ISE (0.10 eV)"],
        [[m, pm(m, "f_RMSE"), pm(m, "f_MAE"), pm(m, "ISE_0.10")] for m in MAIN_MODELS],
    )
    publish(
        "Table2",
        ["Model", "Blending", "Disagreement", "RMSE", "Recall (%)", "ISE (0.10 eV)"],
        [
            [
                m,
                gate,
                "Yes" if m == MFEXCITE else "No",
                pm(m, "f_RMSE"),
                pct(ov.xs(m).Recall.mean()),
                pm(m, "ISE_0.10"),
            ]
            for m, gate in zip(ABLATION, ["Equal", "Hard", "Smooth", "Smooth"])
        ],
    )
    counts = tables["Folds"].groupby("Molecule").N.first().reindex(NAMES).astype(int)
    publish(
        "TableS1",
        ["Molecule", "Fold", "Geometries", "Transitions"],
        [
            [n, i + 1, int(v), 10 * int(v)]
            for i, (n, v) in enumerate(zip(DISPLAY, counts))
        ]
        + [["Total", "—", counts.sum(), counts.sum() * 10]],
    )
    publish("TableS2", ["Parameter", "Setting"], settings)
    rows3, rows4 = [], []
    for m in METHODS[:8]:
        for seed in SEEDS:
            t = ov.loc[(m, seed), :]
            rows3.append(
                [
                    m,
                    seed,
                    *[f"{v:.6f}" for v in (t.MacroRankRMSE, t.PooledRMSE, t.MacroMAE)],
                ]
            )
            tp = int(t.LowTrueBrightN)
            n = int(t.LowActivatedN)
            fp = int(t.LowCalledN) - tp
            rows4.append([m, seed, n, tp, fp, n - tp, pct(t.Precision), pct(t.Recall)])
    publish(
        "TableS3", ["Model", "Seed", "Macro RMSE", "Pooled RMSE", "Macro MAE"], rows3
    )
    publish(
        "TableS4",
        [
            "Model",
            "Seed",
            "Brightened",
            "TP",
            "FP",
            "FN",
            "Precision (%)",
            "Recall (%)",
        ],
        rows4,
    )
    publish(
        "TableS5",
        ["Model", "RMSE", "MAE", *[f"ISE ({v:.2f} eV)" for v in SIGMAS]],
        [
            [
                m,
                *[
                    f"{summary.loc[m, k + '_mean']:.6f}"
                    for k in ["f_RMSE", "f_MAE", "ISE_0.05", "ISE_0.10", "ISE_0.20"]
                ],
            ]
            for m in PAIR_MODELS
        ],
    )
    t = tables["SpectralTerms"]
    cols = ["Diagonal", "Overlap", "Interaction", "DeltaISE"]
    g = (
        t[(t.Method == MFEXCITE) & (t.Reference == EQUAL_BLEND)]
        .groupby(["SigmaEV", "Seed"])[cols]
        .mean()
    )
    publish(
        "TableS6",
        ["σ (eV)", "Seed", "Single-line", "Overlap", "Interaction", "ΔISE"],
        [
            [
                f"{sig:.2f}",
                str(seed),
                *[
                    f"{v:+.8f}"
                    for v in (
                        g.loc[sig].mean() if seed == "Mean" else g.loc[(sig, seed)]
                    )
                ],
            ]
            for sig in SIGMAS
            for seed in [*SEEDS, "Mean"]
        ],
    )
    for name, keys in [
        ("Table1", MAIN_MODELS),
        ("Table2", ABLATION),
        ("TableS5", PAIR_MODELS),
    ]:
        raw = summary.loc[list(keys)].reset_index()
        for field in ["Recall", "Precision"]:
            group = ov.groupby(level="Method")[field]
            raw[field + "_mean"] = raw.Method.map(group.mean())
            raw[field + "_std"] = raw.Method.map(group.std())
        sheet(si if "S" in name else main, name + "_numeric", raw)
    return result


def workbook(tables, meta):
    path = OUTPUT / "MFExcite_Review.xlsx"
    tmp = path.with_name("MFExcite_Review.tmp.xlsx")
    with pd.ExcelWriter(
        tmp,
        engine="xlsxwriter",
        engine_kwargs={
            "options": {"strings_to_urls": False, "strings_to_formulas": False}
        },
    ) as writer:
        book = writer.book
        head = book.add_format(
            {
                "font_name": meta["Font"],
                "font_color": "white",
                "bg_color": "1F77B4",
                "bold": True,
                "valign": "vcenter",
            }
        )
        body = book.add_format({"font_name": meta["Font"], "font_size": 10})
        num = book.add_format(
            {"font_name": meta["Font"], "font_size": 10, "num_format": "0.0000000000"}
        )
        frames = {
            "Run": pd.DataFrame(
                [(k, str(v)) for k, v in meta.items()], columns=["Parameter", "Value"]
            ),
            **tables,
            "Timing": pd.DataFrame(TIMES_LOG),
        }
        for key, t in frames.items():
            t.to_excel(writer, sheet_name=key, index=False, header=False, startrow=1)
            sh = writer.sheets[key]
            sh.freeze_panes(1, 1)
            sh.set_row(0, 23)
            for j, col in enumerate(t):
                sh.write(0, j, str(col), head)
                w = max(len(str(col)) + 5, int(t[col].astype(str).str.len().max()) + 3)
                fmt = num if pd.api.types.is_float_dtype(t[col]) else body
                sh.set_column(j, j, min(82, max(15, w)), fmt)
            sh.autofilter(0, 0, len(t), len(t.columns) - 1)
    tmp.replace(path)
    log.info("Workbook | %s", path)


def render(tables, meta):
    for folder in ("Main", "SI"):
        (OUTPUT / folder).mkdir(parents=True, exist_ok=True)
    meta["Font"] = configure_plots()
    with timed("Main figures"):
        figure1(OUTPUT / "Main")
        figure2(OUTPUT / "Main", tables)
        figure3(OUTPUT / "Main", tables)
        figure4(OUTPUT / "Main", tables)
    with timed("Supplementary figures"):
        supplementary_figures(OUTPUT / "SI", tables)
    with timed("Main and supplementary tables"):
        paper = paper_tables(tables, meta["Parameters"])
    with timed("Review workbook"):
        workbook({**paper, **tables}, meta)
    for name in list(paper) + [
        "Figure1",
        "Figure2",
        "Figure3",
        "Figure4",
        "FigureS1",
        "FigureS2",
        "FigureS3",
    ]:
        folder = OUTPUT / ("SI" if "S" in name else "Main")
        for ext in ("jpg", "dat", "csv"):
            check((folder / f"{name}.{ext}").stat().st_size > 0, name)


def train_all():
    import torch
    import xgboost

    with timed("Input and split verification"):
        read_data()
        split = split_digest(TR, VA, TE)
        if DATAHASH != EXPECTED_SOURCE:
            log.warning(
                "Input file digest differs from the reference release. Verify the QeMFi version and geometry order."
            )
        if EXPECTED_N == 15000 and SPLIT_SEED == 42:
            check(
                split == EXPECTED_SPLIT,
                "Different split. Check the original QeMFi v1.1.0 NPZ files.",
            )
        cuda = torch.cuda.is_available()
        device = torch.cuda.get_device_name(0) if cuda else "CPU"
        if not cuda:
            log.warning(
                "CUDA not available. Training on CPU will be substantially slower."
            )
        else:
            sample = torch.ones((8, 8), device="cuda")
            check((sample @ sample).sum().item() == 512, "CUDA device test failed")
        source = Path(__file__).read_text(encoding="utf8")
        training_code = source[
            source.index("ALGORITHM =") : source.index("def configure_plots(")
        ]
        meta = dict(
            Model=MFEXCITE,
            Algorithm=ALGORITHM,
            Seeds=list(SEEDS),
            SplitSeed=SPLIT_SEED,
            SplitDigest=split,
            DataSHA256=DATAHASH,
            Parameters=model_settings(),
            InputFiles=FILES,
            TrainingRows=len(TR),
            ValidationRows=len(VA),
            ReservedRows=len(TE),
            Torch=str(torch.__version__),
            CUDA=torch.version.cuda,
            Device=device,
            Python=platform.python_version(),
            XGBoost=xgboost.__version__,
            NumPy=np.__version__,
            SciPy=scipy.__version__,
            Pandas=pd.__version__,
            Matplotlib=matplotlib.__version__,
            SaveWeights=SAVE_WEIGHTS,
            CodeHash=hashlib.sha256(training_code.encode()).hexdigest(),
        )
        fingerprint = hashlib.sha256(
            json.dumps(meta, sort_keys=True).encode()
        ).hexdigest()
        meta["Fingerprint"] = fingerprint
        meta["ScriptSHA256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
        log.info(
            "Device | %s | PyTorch %s | CUDA %s | XGBoost %s",
            device,
            torch.__version__,
            torch.version.cuda,
            xgboost.__version__,
        )
        log.info("Data SHA256 %s | split %s", DATAHASH, split)
        log.info(
            "MFExcite | %s | %d geometries | %d transitions | seeds %s",
            ALGORITHM,
            len(TR) + len(VA),
            10 * (len(TR) + len(VA)),
            SEEDS,
        )
        key = (
            fingerprint[:20]
            if RESUME
            else fingerprint[:20] + "_" + datetime.now().strftime("%Y%m%d_%H%M%S_%f")
        )
        work = OUTPUT / "Runs" / key
        work.mkdir(parents=True, exist_ok=True)
        log.info("Run folder | %s", work)
        save_json(work / "Settings.json", meta)
        save_arrays(
            work / "Split.npz",
            training=TR,
            validation=VA,
            reserved=TE,
            molecule=MOL,
            geometry=IDX,
            eligible=CLEAN,
            source_id=SOURCE_ID,
        )
    with timed("Molecular descriptors and graph inputs"):
        train = make_trainer(Y, MOL, Z, R, TRDP)
        descriptor()
    parts = []
    for seed in SEEDS:
        with timed(f"Seed {seed} total"):
            parts.append(run_seed(seed, train, work / f"Seed_{seed}"))
    with timed("Three-seed aggregation"):
        tables = {
            name: pd.concat([p[name] for p in parts], ignore_index=True)
            for name in parts[0]
        }
        tables.update(
            aggregate(
                tables["Folds"],
                tables["SpectralTerms"],
                tables["SeedOverview"],
                tables["PooledSensitivity"],
            )
        )
        check(
            len(tables["Folds"]) == len(SEEDS) * len(METHODS) * 9, "Invalid fold count"
        )
        check(
            len(tables["SpectralTerms"]) == len(SEEDS) * len(COMPARE) * 9 * len(SIGMAS),
            "Invalid spectral count",
        )
        check(
            (tables["SeedOverview"].Lines == 10 * (len(TR) + len(VA))).all(),
            "Invalid transition count",
        )
        check(np.isfinite(tables["SeedOverview"].MacroRankRMSE).all(), "Nonfinite RMSE")
        folder = OUTPUT / "Results"
        write_frames(folder, tables)
        meta["Tables"] = list(tables)
        meta["RunDirectory"] = str(work.relative_to(OUTPUT))
        save_json(folder / "Runs.json", meta)
    return tables, meta


def launch():
    import xlsxwriter

    log.info(
        "Start | %s | XlsxWriter %s",
        datetime.now().isoformat(timespec="seconds"),
        xlsxwriter.__version__,
    )
    if PLOT_ONLY:
        folder = OUTPUT / "Results"
        meta = json.loads((folder / "Runs.json").read_text(encoding="utf8"))
        check(
            meta["Seeds"] == list(SEEDS),
            "Use the recorded training seeds when regenerating figures.",
        )
        tables = {
            name: pd.read_csv(
                folder / (name + ".csv"), keep_default_na=False, na_values=[""]
            )
            for name in meta["Tables"]
        }
    else:
        from threadpoolctl import threadpool_limits

        configure_plots()
        with threadpool_limits(limits=CPU_THREADS):
            tables, meta = train_all()
    log.info(
        "Final summary\n%s",
        tables["Summary"]
        .set_index("Method")
        .loc[
            list(METHODS), ["f_RMSE_mean", "f_RMSE_std", "f_MAE_mean", "ISE_0.10_mean"]
        ]
        .to_string(),
    )
    render(tables, meta)
    log.info("Completed | %s", OUTPUT)


def main():
    OUTPUT.mkdir(exist_ok=True, parents=True)
    TIMES_LOG.clear()
    file = OUTPUT / ("Plot.log" if PLOT_ONLY else "MFExcite.log")
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        handlers=[
            logging.FileHandler(file, encoding="utf-8"),
            logging.StreamHandler(sys.stdout),
        ],
        force=True,
    )
    try:
        with timed("TOTAL"):
            launch()
    except BaseException:
        log.exception("Interrupted or failed")
        raise
    finally:
        pd.DataFrame(TIMES_LOG).to_csv(
            OUTPUT / ("PlotTiming.csv" if PLOT_ONLY else "Timing.csv"), index=False
        )
        logging.shutdown()


if __name__ == "__main__":
    main()
