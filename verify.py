#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-012453 archive and 208Pb-constrained ensemble."""
import copy
import gzip
import hashlib
import json
import math
import os
import random
import statistics
import sys
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")
MANIFEST_PATH = os.path.join(DATA_DIR, "manifest.json")
PB208_MANIFEST_PATH = os.path.join(DATA_DIR, "pb208_manifest.json")

EXPECTED_TASKS = {
    0: {"h": 0.12, "box": 20, "nr": 167},
    1: {"h": 0.08, "box": 20, "nr": 250},
    2: {"h": 0.12, "box": 24, "nr": 200},
    3: {"h": 0.08, "box": 24, "nr": 300},
}
EXPECTED_GROUP = 192
EXPECTED_ROWS_PER_TASK = 4096
EXPECTED_FULL_GROUPS_PER_TASK = 21

# Canonical physical constants as implemented in solve.cpp
HBAR2_OVER_2M = 20.735
ISO_ASYM = 0.63
E2_COUL = 1.43996
L_MAX = 12


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verify_manifest(manifest: dict, data_dir: str) -> dict:
    if manifest.get("schema") != "pc-data-manifest-v1":
        raise ValueError("bad manifest schema")
    if manifest.get("problem_id") != "PC-012453":
        raise ValueError("bad problem_id in manifest")
    files = manifest.get("files", [])
    if len(files) != 6:
        raise ValueError(f"expected 6 manifest entries, got {len(files)}")
    raw_map = {}
    for entry in files:
        fname = entry["file"]
        path = os.path.join(data_dir, fname)
        if not os.path.isfile(path):
            raise ValueError(f"missing artifact: {fname}")
        gz_bytes = open(path, "rb").read()
        if len(gz_bytes) != entry["gz_bytes"]:
            raise ValueError(f"gz size mismatch for {fname}")
        if sha256_bytes(gz_bytes) != entry["gz_sha256"]:
            raise ValueError(f"gz sha256 mismatch for {fname}")
        raw = gzip.decompress(gz_bytes)
        if len(raw) != entry["raw_bytes"]:
            raise ValueError(f"raw size mismatch for {fname}")
        if sha256_bytes(raw) != entry["raw_sha256"]:
            raise ValueError(f"raw sha256 mismatch for {fname}")
        raw_map[entry["source_name"]] = raw
    return raw_map


def verify_pb208_manifest(manifest: dict, data_dir: str) -> dict:
    if manifest.get("schema") != "pc-pb208-manifest-v1":
        raise ValueError("bad pb208 manifest schema")
    if manifest.get("problem_id") != "PC-012453":
        raise ValueError("bad problem_id in pb208 manifest")
    plain_files = manifest.get("plain_files", [])
    files = manifest.get("files", [])
    if len(plain_files) != 1 or len(files) != 2:
        raise ValueError("unexpected entry count in pb208 manifest")
    raw_map = {}
    for entry in plain_files:
        fname = entry["file"]
        raw = open(os.path.join(data_dir, fname), "rb").read()
        if len(raw) != entry["bytes"] or sha256_bytes(raw) != entry["sha256"]:
            raise ValueError(f"plain file mismatch for {fname}")
        raw_map[fname] = raw
    for entry in files:
        fname = entry["file"]
        gz_bytes = open(os.path.join(data_dir, fname), "rb").read()
        if len(gz_bytes) != entry["gz_bytes"] or sha256_bytes(gz_bytes) != entry["gz_sha256"]:
            raise ValueError(f"gz mismatch for {fname}")
        raw = gzip.decompress(gz_bytes)
        if len(raw) != entry["raw_bytes"] or sha256_bytes(raw) != entry["raw_sha256"]:
            raise ValueError(f"raw mismatch for {fname}")
        raw_map[entry["source_name"]] = raw
    return raw_map


def solve_one_level(Z: int, N: int, typ: int, l: int, twoj: int, k: int,
                    r0: float, a: float, D: float, so: float, h: float, nr: int) -> float:
    """Solve single partial wave (l, 2j) for radial index k (0-based) via Sturm bisection."""
    R = r0 * ((Z + N) ** (1.0 / 3.0))
    kin = HBAR2_OVER_2M / (h * h)
    kin2 = kin * kin
    s = 1 if twoj == 2 * l + 1 else -1
    LS = 0.5 * l if s > 0 else -0.5 * (l + 1)
    ll1 = HBAR2_OVER_2M * l * (l + 1)
    iso_fac = 1.0 + (1.0 if typ else -1.0) * ISO_ASYM * (N - Z) / (N + Z)
    diag = []
    for i in range(nr):
        r = h * (i + 1)
        w = 1.0 / (1.0 + math.exp((r - R) / a))
        v = -D * iso_fac * w - so * LS * w * (1.0 - w) / (a * r)
        if typ:
            v += E2_COUL * (Z - 1) * (
                (3.0 - (r * r) / (R * R)) / (2.0 * R) if r < R else 1.0 / r
            )
        diag.append(2.0 * kin + v + ll1 / (r * r))

    def sturm(E: float) -> int:
        d = 1.0
        ct = 0
        first = True
        for val in diag:
            d = (val - E) if first else (val - E - kin2 / d)
            first = False
            if abs(d) < 1e-15:
                d = -1e-15
            if d < 0.0:
                ct += 1
        return ct

    lo, hi = -110.0, 18.0
    if sturm(hi) <= k:
        raise ValueError(f"level above 18 MeV for (l={l},2j={twoj},k={k})")
    for _ in range(40):
        m = 0.5 * (lo + hi)
        if sturm(m) > k:
            hi = m
        else:
            lo = m
    return hi


def eval_pb208_rms(levels: list, r0: float, a: float, D: float, so: float,
                   h: float, nr: int, schwierz_core: bool = False) -> tuple:
    if len(levels) != 24:
        raise ValueError(f"expected 24 208Pb levels, got {len(levels)}")
    s2_all = s2_n = s2_p = 0.0
    cnt_n = cnt_p = 0
    for lv in levels:
        typ = 0 if lv["species"] == "n" else 1
        Z, N = 82, 126
        if schwierz_core and lv["kind"] == "particle":
            if typ == 0:
                N = 127
            else:
                Z = 83
        e = solve_one_level(Z, N, typ, lv["l"], lv["twoj"], lv["n_rad"] - 1, r0, a, D, so, h, nr)
        d = e - lv["energy_MeV"]
        s2_all += d * d
        if typ == 0:
            s2_n += d * d
            cnt_n += 1
        else:
            s2_p += d * d
            cnt_p += 1
    if cnt_n != 13 or cnt_p != 11:
        raise ValueError(f"unexpected level split n={cnt_n}, p={cnt_p}")
    return math.sqrt(s2_all / 24.0), math.sqrt(s2_n / 13.0), math.sqrt(s2_p / 11.0)


def solve_spectrum(Z: int, N: int, typ: int, r0: float, a: float, D: float, so: float,
                   h: float, nr: int, eps: float = 0.0, q: float = 0.0):
    """Independent Python radial Woods-Saxon Sturm-bisection eigensolver."""
    R = r0 * ((Z + N) ** (1.0 / 3.0))
    kin = HBAR2_OVER_2M / (h * h)
    kin2 = kin * kin
    count = Z if typ else N
    iso_sign = 1.0 if typ else -1.0
    iso_fac = 1.0 + iso_sign * ISO_ASYM * (N - Z) / (N + Z)
    levels = []
    for l in range(L_MAX + 1):
        for s in (-1, 1):
            if l == 0 and s < 0:
                continue
            LS = 0.5 * l if s > 0 else -0.5 * (l + 1)
            ll1 = HBAR2_OVER_2M * l * (l + 1)
            diag = []
            for i in range(nr):
                r = h * (i + 1)
                w = 1.0 / (1.0 + math.exp((r - R) / a))
                v = -D * iso_fac * w - so * LS * w * (1.0 - w) / (a * r)
                if typ:
                    v += E2_COUL * (Z - 1) * (
                        (3.0 - (r * r) / (R * R)) / (2.0 * R) if r < R else 1.0 / r
                    )
                pert = eps * (math.sin(q * r) / (q * r) if q > 0.0 else r * r)
                diag.append(2.0 * kin + v + ll1 / (r * r) + pert)

            def sturm(E: float) -> int:
                d = 1.0
                ct = 0
                first = True
                for val in diag:
                    d = (val - E) if first else (val - E - kin2 / d)
                    first = False
                    if abs(d) < 1e-15:
                        d = -1e-15
                    if d < 0.0:
                        ct += 1
                return ct

            top = sturm(18.0)
            for k in range(top):
                lo, hi = -110.0, 18.0
                for _ in range(40):
                    m = 0.5 * (lo + hi)
                    if sturm(m) > k:
                        hi = m
                    else:
                        lo = m
                levels.append((hi, 2 * l + s + 1, l, 2 * l + s))

    levels.sort(key=lambda x: x[0])
    tot = 0.0
    for i, (e, mult, l, J) in enumerate(levels):
        tot += min(count, mult) * e
        count -= mult
        if count <= 0:
            gap = (levels[i + 1][0] - e) if (count == 0 and i + 1 < len(levels)) else 0.0
            return gap, e, tot, l, J
    raise ValueError("insufficient bound/box levels")


def audit_rows(tasks: dict) -> dict:
    total_rows = 0
    bound_rows = 0
    p_unbound = 0
    n_unbound = 0
    winner_all = Counter()
    winner_bnd = Counter()
    bnd_no_joint = 0
    ties_all = 0
    no_joint_all = 0
    joint_by_ZN = defaultdict(list)
    n_gap_at_N_Z = defaultdict(list)
    p_gap_at_Z_N = defaultdict(list)
    orbitals = defaultdict(lambda: {"n": Counter(), "p": Counter()})
    ensembles = []

    for t in sorted(EXPECTED_TASKS):
        payload = tasks[t]
        if payload.get("pc") != 12453 or payload.get("task") != t:
            raise ValueError(f"header mismatch in results_{t}.json")
        rows = payload.get("rows", [])
        if len(rows) != EXPECTED_ROWS_PER_TASK:
            raise ValueError(f"row count mismatch in task {t}: {len(rows)}")
        for i, r in enumerate(rows):
            if len(r) != 19:
                raise ValueError(f"column count mismatch task {t} row {i}: {len(r)}")
            for x in r:
                if not isinstance(x, (int, float)) or not math.isfinite(x):
                    raise ValueError(f"non-finite value task {t} row {i}")
            Z, N = r[0], r[1]
            if not (isinstance(Z, int) and isinstance(N, int)):
                raise ValueError(f"non-integer Z/N task {t} row {i}")
            exp_Z = 108 + 2 * (i % 12)
            exp_N = 162 + 2 * ((i // 12) % 16)
            if Z != exp_Z or N != exp_N:
                raise ValueError(f"grid mismatch task {t} row {i}: got ({Z},{N}) expected ({exp_Z},{exp_N})")
            r0, a, D, so, q = r[2], r[3], r[4], r[5], r[6]
            if not (1.2 <= r0 <= 1.3 and 0.57 <= a <= 0.74 and 48.0 <= D <= 54.0 and 16.0 <= so <= 28.0 and q == 0):
                raise ValueError(f"parameter out of range task {t} row {i}")
            nF, nG, nl, n2j, nSum, nRms = r[7:13]
            pF, pG, pl, p2j, pSum, pRms = r[13:19]
            if nG < 0.0 or pG < 0.0:
                raise ValueError(f"negative gap task {t} row {i}")
            if not (0 <= nl <= L_MAX and n2j in (2 * nl - 1, 2 * nl + 1) and n2j >= 1):
                raise ValueError(f"invalid neutron (l,2j) task {t} row {i}")
            if not (0 <= pl <= L_MAX and p2j in (2 * pl - 1, 2 * pl + 1) and p2j >= 1):
                raise ValueError(f"invalid proton (l,2j) task {t} row {i}")
            if nRms <= 0.0 or pRms <= 0.0 or nSum >= 0.0:
                raise ValueError(f"unphysical sumE/rms task {t} row {i}")
            if nF > 0.0:
                n_unbound += 1
            if pF > 0.0:
                p_unbound += 1
            if nF <= 0.0 and pF <= 0.0:
                bound_rows += 1
            joint_by_ZN[(Z, N)].append((nG, pG, min(nG, pG), nF, pF))
            n_gap_at_N_Z[(N, Z)].append(nG)
            p_gap_at_Z_N[(Z, N)].append(pG)
            orbitals[(Z, N)]["n"][(nl, n2j)] += 1
            orbitals[(Z, N)]["p"][(pl, p2j)] += 1
            total_rows += 1

        cfg = EXPECTED_TASKS[t]
        for g in range(EXPECTED_FULL_GROUPS_PER_TASK):
            grp = rows[g * EXPECTED_GROUP : (g + 1) * EXPECTED_GROUP]
            p0 = tuple(grp[0][2:6])
            for r in grp:
                if tuple(r[2:6]) != p0:
                    raise ValueError(f"mismatched ensemble params task {t} group {g}")
            best_val = max(min(r[8], r[14]) for r in grp)
            if best_val <= 0.0:
                no_joint_all += 1
                wa = None
            else:
                winners = [r for r in grp if min(r[8], r[14]) == best_val]
                if len(winners) > 1:
                    ties_all += 1
                wa = (winners[0][0], winners[0][1])
                winner_all[wa] += 1

            bnd_grp = [r for r in grp if r[7] <= 0.0 and r[13] <= 0.0]
            if not bnd_grp:
                bnd_no_joint += 1
                wb = None
            else:
                bb = max(bnd_grp, key=lambda r: min(r[8], r[14]))
                if min(bb[8], bb[14]) <= 0.0:
                    bnd_no_joint += 1
                    wb = None
                else:
                    wb = (bb[0], bb[1])
                    winner_bnd[wb] += 1
            ensembles.append((t, g, p0, cfg["h"], cfg["nr"], wa, wb))

    def mean(xs):
        return sum(xs) / len(xs)

    n184_trend = [mean(n_gap_at_N_Z[(184, Z)]) for Z in (108, 114, 120, 126)]
    if not all(n184_trend[i] > n184_trend[i + 1] for i in range(3)):
        raise ValueError(f"N=184 neutron gap not strictly decreasing in Z: {n184_trend}")
    n172_trend = [mean(n_gap_at_N_Z[(172, Z)]) for Z in (108, 114, 120, 126)]
    if not all(n172_trend[i] < n172_trend[i + 1] for i in range(3)):
        raise ValueError(f"N=172 neutron gap not strictly increasing in Z: {n172_trend}")
    p126_trend = [mean(p_gap_at_Z_N[(126, N)]) for N in (172, 178, 184, 192)]
    if not all(p126_trend[i] > p126_trend[i + 1] for i in range(3)):
        raise ValueError(f"Z=126 proton gap not strictly decreasing in N: {p126_trend}")
    p120_trend = [mean(p_gap_at_Z_N[(120, N)]) for N in (172, 178, 184, 192)]
    if not all(p120_trend[i] < p120_trend[i + 1] for i in range(3)):
        raise ValueError(f"Z=120 proton gap not strictly increasing in N: {p120_trend}")

    summary_pairs = {}
    for pair in [(120, 184), (114, 184), (120, 178), (114, 178), (120, 172), (114, 172), (126, 184)]:
        vals = joint_by_ZN[pair]
        nz = [v for v in vals if v[2] > 0.0]
        bnd = [v for v in vals if v[3] <= 0.0 and v[4] <= 0.0]
        bnd_nz = [v for v in bnd if v[2] > 0.0]
        summary_pairs[f"{pair[0]},{pair[1]}"] = {
            "count": len(vals),
            "joint_pos": len(nz),
            "bound_count": len(bnd),
            "bound_joint_pos": len(bnd_nz),
            "mean_min_all": round(mean([v[2] for v in vals]), 4),
            "max_min": round(max(v[2] for v in vals), 4),
            "mean_n_nz": round(mean([v[0] for v in nz]), 4) if nz else 0.0,
            "mean_p_nz": round(mean([v[1] for v in nz]), 4) if nz else 0.0,
            "mean_nF": round(mean([v[3] for v in vals]), 4),
            "mean_pF": round(mean([v[4] for v in vals]), 4),
        }

    return {
        "total_rows": total_rows,
        "full_ensembles": 4 * EXPECTED_FULL_GROUPS_PER_TASK,
        "bound_rows": bound_rows,
        "n_unbound_rows": n_unbound,
        "p_unbound_rows": p_unbound,
        "ties_all": ties_all,
        "no_joint_all": no_joint_all,
        "winner_all": {f"{k[0]},{k[1]}": v for k, v in winner_all.most_common()},
        "winner_bnd": {f"{k[0]},{k[1]}": v for k, v in winner_bnd.most_common()},
        "bnd_no_joint": bnd_no_joint,
        "n184_trend_Z_108_114_120_126": [round(x, 4) for x in n184_trend],
        "n172_trend_Z_108_114_120_126": [round(x, 4) for x in n172_trend],
        "p126_trend_N_172_178_184_192": [round(x, 4) for x in p126_trend],
        "p120_trend_N_172_178_184_192": [round(x, 4) for x in p120_trend],
        "summary_pairs": summary_pairs,
        "p_120_184_orbital": {f"{k[0]},{k[1]}": v for k, v in orbitals[(120, 184)]["p"].items()},
    }, ensembles


def audit_old_vs_pb208(ensembles: list, pb_levels: list) -> dict:
    """Recompute exact 208Pb 24-level RMS for all 84 archived ensembles."""
    rmses_core = []
    rmses_sw = []
    for (_, _, (r0, a, D, so), h, nr, wa, wb) in ensembles:
        rc, _, _ = eval_pb208_rms(pb_levels, r0, a, D, so, h, nr, schwierz_core=False)
        rs, _, _ = eval_pb208_rms(pb_levels, r0, a, D, so, h, nr, schwierz_core=True)
        rmses_core.append((rc, wa, wb))
        rmses_sw.append((rs, wa, wb))

    def summarize_split(items, thr):
        lo = [x for x in items if x[0] < thr]
        hi = [x for x in items if x[0] >= thr]
        def stat(sub):
            wa_c = Counter(x[1] for x in sub)
            wb_c = Counter(x[2] for x in sub)
            chg = sum(1 for x in sub if x[1] != x[2])
            lost = sum(1 for x in sub if x[2] is None)
            return {
                "count": len(sub),
                "changed_or_lost": chg,
                "lost": lost,
                "winner_all": {("none" if k is None else f"{k[0]},{k[1]}"): v for k, v in wa_c.most_common()},
                "winner_bnd": {("none" if k is None else f"{k[0]},{k[1]}"): v for k, v in wb_c.most_common()},
            }
        return {"rms_lt": stat(lo), "rms_ge": stat(hi)}

    sorted_r = sorted(x[0] for x in rmses_core)
    return {
        "core_rms_min_MeV": round(sorted_r[0], 4),
        "core_rms_median_MeV": round(statistics.median(sorted_r), 4),
        "core_rms_max_MeV": round(sorted_r[-1], 4),
        "core_split_2p0": summarize_split(rmses_core, 2.0),
        "core_split_1p5": summarize_split(rmses_core, 1.5),
        "core_split_1p0": summarize_split(rmses_core, 1.0),
        "schwierz_split_2p0": summarize_split(rmses_sw, 2.0),
    }


def _expected_constrained_grid():
    g = [(Z, N) for N in range(162, 193, 2) for Z in range(108, 131, 2)]
    g.extend([(114, 198), (120, 198), (126, 198)])
    return g


EXPECTED_CONSTR_GRID = _expected_constrained_grid()


def _summarize_constrained_subset(subset: list, seed: int = 20261225, n_boot: int = 2000) -> dict:
    n = len(subset)
    if n == 0:
        raise ValueError("empty constrained subset")
    w_all = Counter()
    w_bnd = Counter()
    w_all_list = []
    w_bnd_list = []
    chg = 0
    lost = 0
    ties_all = 0
    trans = Counter()
    pair_stats = defaultdict(list)
    n184_by_Z = defaultdict(list)
    p126_by_N = defaultdict(list)
    p120_by_N = defaultdict(list)
    p114_by_N = defaultdict(list)

    for rec in subset:
        rows = rec["rows"]
        main_rows = rows[:192]
        best_j = max(min(r[3], r[7]) for r in main_rows)
        if best_j <= 0.0:
            wa = None
        else:
            ws = [r for r in main_rows if min(r[3], r[7]) == best_j]
            if len(ws) > 1:
                ties_all += 1
            wa = (ws[0][0], ws[0][1])
            w_all[wa] += 1
        bnd_rows = [r for r in main_rows if r[2] <= 0.0 and r[6] <= 0.0]
        if not bnd_rows:
            wb = None
        else:
            bb = max(bnd_rows, key=lambda r: min(r[3], r[7]))
            wb = (bb[0], bb[1]) if min(bb[3], bb[7]) > 0.0 else None
            if wb is not None:
                w_bnd[wb] += 1
        if wa != wb:
            chg += 1
            trans[(wa, wb)] += 1
        if wb is None:
            lost += 1
        w_all_list.append(wa)
        w_bnd_list.append(wb)
        for r in rows:
            Z, N, nF, nG, nl, n2j, pF, pG, pl, p2j = r
            pair_stats[(Z, N)].append((nF, nG, pF, pG, min(nG, pG)))
            if N == 184 and Z in (108, 114, 120, 126):
                n184_by_Z[Z].append(nG)
            if Z == 126 and N in (172, 178, 184, 192, 198):
                p126_by_N[N].append(pG)
            if Z == 120 and N in (172, 178, 184, 192, 198):
                p120_by_N[N].append(pG)
            if Z == 114 and N in (172, 178, 184, 192, 198):
                p114_by_N[N].append(pG)

    rng = random.Random(seed)
    boot_ci = {}
    j114 = [x[4] for x in pair_stats[(114, 184)]]
    j120 = [x[4] for x in pair_stats[(120, 184)]]
    diff_vals = [a - b for a, b in zip(j114, j120)]
    if n >= 5:
        wb_all = {p: [] for p in [(114, 184), (120, 184), (114, 164), (126, 184)]}
        wb_bnd = {p: [] for p in [(114, 184), (120, 184), (114, 164), (126, 184)]}
        d_boot = []
        for _ in range(n_boot):
            idxs = [rng.randrange(n) for _ in range(n)]
            for p in wb_all:
                wb_all[p].append(sum(1 for i in idxs if w_all_list[i] == p) / n)
                wb_bnd[p].append(sum(1 for i in idxs if w_bnd_list[i] == p) / n)
            d_boot.append(sum(diff_vals[i] for i in idxs) / n)

        def ci95(xs):
            xs_s = sorted(xs)
            return [round(xs_s[int(0.025 * len(xs_s))], 4), round(xs_s[int(0.975 * len(xs_s))], 4)]

        for p in wb_all:
            boot_ci[f"{p[0]},{p[1]}"] = {"all_95ci": ci95(wb_all[p]), "bnd_95ci": ci95(wb_bnd[p])}
        diff_ci = ci95(d_boot)
    else:
        diff_ci = None

    pairs_out = {}
    for p in [(114, 184), (120, 184), (126, 184), (114, 164), (114, 178), (120, 178), (114, 172), (120, 172), (114, 198), (120, 198), (126, 198)]:
        vs = pair_stats[p]
        js = [x[4] for x in vs]
        pairs_out[f"{p[0]},{p[1]}"] = {
            "mean_joint": round(statistics.mean(js), 4),
            "sd_joint": round(statistics.stdev(js), 4) if n > 1 else 0.0,
            "mean_dN": round(statistics.mean(x[1] for x in vs), 4),
            "mean_dP": round(statistics.mean(x[3] for x in vs), 4),
            "mean_eFn": round(statistics.mean(x[0] for x in vs), 4),
            "mean_eFp": round(statistics.mean(x[2] for x in vs), 4),
            "joint_pos": sum(1 for j in js if j > 0.0),
            "bound_count": sum(1 for x in vs if x[0] <= 0.0 and x[2] <= 0.0),
            "bound_joint_pos": sum(1 for x in vs if x[0] <= 0.0 and x[2] <= 0.0 and x[4] > 0.0),
        }

    rmss = [rec["pb208_rms"][0] for rec in subset]
    sos = [rec["params"][3] for rec in subset]
    return {
        "count": n,
        "pb208_rms_range_MeV": [round(min(rmss), 4), round(statistics.median(rmss), 4), round(max(rmss), 4)],
        "Vso_range": [round(min(sos), 3), round(statistics.mean(sos), 3), round(max(sos), 3)],
        "ties_all": ties_all,
        "winner_all": {f"{k[0]},{k[1]}": v for k, v in w_all.most_common()},
        "winner_bnd": {f"{k[0]},{k[1]}": v for k, v in w_bnd.most_common()},
        "bound_cut_changed_or_lost": chg,
        "bound_cut_lost": lost,
        "bound_cut_transitions": {f"{k[0][0]},{k[0][1]}->{k[1][0]},{k[1][1]}": v for k, v in trans.most_common()} if all(k[1] is not None for k in trans) else {"other": chg},
        "win_frac_boot_95ci": boot_ci,
        "paired_114_184_minus_120_184": {
            "mean_MeV": round(statistics.mean(diff_vals), 4),
            "sd_MeV": round(statistics.stdev(diff_vals), 4) if n > 1 else 0.0,
            "boot_95ci_MeV": diff_ci,
            "count_positive": sum(1 for d in diff_vals if d > 0.0),
        },
        "pairs": pairs_out,
        "n184_trend_Z_108_114_120_126": [round(statistics.mean(n184_by_Z[Z]), 4) for Z in (108, 114, 120, 126)],
        "p126_trend_N_172_178_184_192_198": [round(statistics.mean(p126_by_N[N]), 4) for N in (172, 178, 184, 192, 198)],
        "p120_trend_N_172_178_184_192_198": [round(statistics.mean(p120_by_N[N]), 4) for N in (172, 178, 184, 192, 198)],
        "p114_trend_N_172_178_184_192_198": [round(statistics.mean(p114_by_N[N]), 4) for N in (172, 178, 184, 192, 198)],
    }


def audit_pb208_constrained(records: list) -> dict:
    if len(records) != 690:
        raise ValueError(f"expected 690 constrained records, got {len(records)}")
    by_kind = defaultdict(list)
    for idx, rec in enumerate(records):
        kind = rec.get("kind")
        params = rec.get("params", [])
        rms = rec.get("pb208_rms", [])
        rows = rec.get("rows", [])
        if len(params) != 4 or len(rms) != 4 or len(rows) != 195:
            raise ValueError(f"bad record shape at idx {idx}")
        if not all(isinstance(x, (int, float)) and math.isfinite(x) for x in params + rms):
            raise ValueError(f"non-finite param/rms at idx {idx}")
        for gi, r in enumerate(rows):
            if len(r) != 10:
                raise ValueError(f"bad row len at rec {idx} row {gi}")
            if (r[0], r[1]) != EXPECTED_CONSTR_GRID[gi]:
                raise ValueError(f"grid mismatch at rec {idx} row {gi}")
            if not all(isinstance(x, (int, float)) and math.isfinite(x) for x in r):
                raise ValueError(f"non-finite row at rec {idx} row {gi}")
            if r[3] < 0.0 or r[7] < 0.0:
                raise ValueError(f"negative gap at rec {idx} row {gi}")
        by_kind[kind].append(rec)

    if len(by_kind["post_cov"]) != 200 or len(by_kind["unif"]) != 485:
        raise ValueError("unexpected kind counts in constrained dataset")
    for nm in ("best_fit", "best_fit_n", "best_fit_p", "best_fit_sw", "best_fit_no3p12"):
        if len(by_kind[nm]) != 1:
            raise ValueError(f"missing named optimum {nm}")

    named_out = {}
    for nm in ("best_fit", "best_fit_n", "best_fit_p", "best_fit_sw", "best_fit_no3p12"):
        rec = by_kind[nm][0]
        named_out[nm] = {
            "params": [round(x, 6) for x in rec["params"]],
            "pb208_rms_core_n_p_sw": [round(x, 4) for x in rec["pb208_rms"]],
            "summary": _summarize_constrained_subset([rec]),
        }

    return {
        "total_records": len(records),
        "named_optima": named_out,
        "post_cov_200": _summarize_constrained_subset(by_kind["post_cov"]),
        "unif_rms_lt_1p0": _summarize_constrained_subset([r for r in by_kind["unif"] if r["pb208_rms"][0] < 1.0]),
        "unif_rms_lt_1p5": _summarize_constrained_subset([r for r in by_kind["unif"] if r["pb208_rms"][0] < 1.5]),
        "unif_rms_lt_2p0": _summarize_constrained_subset([r for r in by_kind["unif"] if r["pb208_rms"][0] < 2.0]),
    }


def verify_spot_checks(tasks: dict) -> dict:
    """Recompute exact radial Sturm-bisection spectra + Hellmann-Feynman rms on 8 archived rows."""
    checks = []
    max_e_err = max_g_err = max_s_err = max_r_err = 0.0
    idx_120_184 = ((120 - 108) // 2) + 12 * ((184 - 162) // 2)
    for t in range(4):
        cfg = EXPECTED_TASKS[t]
        for idx in (0, idx_120_184):
            r = tasks[t]["rows"][idx]
            Z, N, r0, a, D, so, q = r[:7]
            for typ, off in ((0, 7), (1, 13)):
                g, e, s, l, J = solve_spectrum(Z, N, typ, r0, a, D, so, cfg["h"], cfg["nr"])
                _, _, sp, _, _ = solve_spectrum(Z, N, typ, r0, a, D, so, cfg["h"], cfg["nr"], 1e-5, 0.0)
                _, _, sm, _, _ = solve_spectrum(Z, N, typ, r0, a, D, so, cfg["h"], cfg["nr"], -1e-5, 0.0)
                rms = (sp - sm) / (2e-5 * (Z if typ else N))
                ee = abs(e - r[off])
                ge = abs(g - r[off + 1])
                se = abs(s - r[off + 4])
                re = abs(rms - r[off + 5])
                if ee > 1e-7 or ge > 1e-7 or se > 1e-5 or re > 1e-4:
                    raise ValueError(
                        f"recompute mismatch t={t} idx={idx} typ={typ}: "
                        f"dE={ee:.2e} dG={ge:.2e} dS={se:.2e} dR={re:.2e}"
                    )
                if (l, J) != (r[off + 2], r[off + 3]):
                    raise ValueError(f"quantum number mismatch t={t} idx={idx} typ={typ}")
                max_e_err = max(max_e_err, ee)
                max_g_err = max(max_g_err, ge)
                max_s_err = max(max_s_err, se)
                max_r_err = max(max_r_err, re)
                checks.append((t, Z, N, typ))
    return {
        "channels_recomputed": len(checks),
        "max_fermi_err_MeV": float(f"{max_e_err:.3e}"),
        "max_gap_err_MeV": float(f"{max_g_err:.3e}"),
        "max_sumE_err_MeV": float(f"{max_s_err:.3e}"),
        "max_rms_err_fm2": float(f"{max_r_err:.3e}"),
    }


def verify_pb208_spot_checks(records: list, pb_levels: list) -> dict:
    """Recompute 208Pb RMS on 9 constrained draws and full Sturm spectra on key superheavy points."""
    h, nr = 0.08, 300
    by_kind = defaultdict(list)
    for rec in records:
        by_kind[rec["kind"]].append(rec)

    rms_checks = [by_kind[k][0] for k in ("best_fit", "best_fit_n", "best_fit_p", "best_fit_sw", "best_fit_no3p12")]
    rms_checks.extend([by_kind["post_cov"][0], by_kind["post_cov"][100], by_kind["unif"][0], by_kind["unif"][100]])
    max_rms_err = 0.0
    for rec in rms_checks:
        r0, a, D, so = rec["params"]
        rc, rn, rp = eval_pb208_rms(pb_levels, r0, a, D, so, h, nr, schwierz_core=False)
        rs, _, _ = eval_pb208_rms(pb_levels, r0, a, D, so, h, nr, schwierz_core=True)
        for got, exp in ((rc, rec["pb208_rms"][0]), (rn, rec["pb208_rms"][1]), (rp, rec["pb208_rms"][2]), (rs, rec["pb208_rms"][3])):
            err = abs(got - exp)
            if err > 1e-5:
                raise ValueError(f"208Pb RMS mismatch on {rec['kind']}/{rec['id']}: {got} vs {exp}")
            max_rms_err = max(max_rms_err, err)

    # Full Sturm spectrum spot checks on best_fit and post_cov[0]
    row_idx = {zn: i for i, zn in enumerate(EXPECTED_CONSTR_GRID)}
    spec_targets = [
        (by_kind["best_fit"][0], [(114, 184), (120, 184), (126, 184), (114, 164), (120, 172)]),
        (by_kind["post_cov"][0], [(114, 184), (120, 184)]),
    ]
    max_e_err = max_g_err = 0.0
    channels = 0
    for rec, zns in spec_targets:
        r0, a, D, so = rec["params"]
        for zn in zns:
            r = rec["rows"][row_idx[zn]]
            for typ, off in ((0, 2), (1, 6)):
                g, e, _, l, J = solve_spectrum(zn[0], zn[1], typ, r0, a, D, so, h, nr)
                ee = abs(e - r[off])
                ge = abs(g - r[off + 1])
                if ee > 1e-5 or ge > 1e-5 or (l, J) != (r[off + 2], r[off + 3]):
                    raise ValueError(f"constrained spectrum mismatch {rec['kind']} {zn} typ={typ}: dE={ee:.2e} dG={ge:.2e}")
                max_e_err = max(max_e_err, ee)
                max_g_err = max(max_g_err, ge)
                channels += 1

    return {
        "pb208_rms_draws_recomputed": len(rms_checks),
        "max_pb208_rms_err_MeV": float(f"{max_rms_err:.3e}"),
        "superheavy_channels_recomputed": channels,
        "max_fermi_err_MeV": float(f"{max_e_err:.3e}"),
        "max_gap_err_MeV": float(f"{max_g_err:.3e}"),
    }


def run_tamper_tests(manifest: dict, pb_manifest: dict, tasks: dict, pb_levels: list, constr_recs: list) -> int:
    def must_fail(name: str, fn):
        try:
            fn()
        except ValueError:
            return 1
        raise RuntimeError(f"TAMPER TEST DID NOT FAIL: {name}")

    passed = 0
    # 1-12: original archive checks
    m1 = copy.deepcopy(manifest); m1["schema"] = "wrong"
    passed += must_fail("bad_manifest_schema", lambda: verify_manifest(m1, DATA_DIR))
    m2 = copy.deepcopy(manifest); m2["problem_id"] = "PC-999999"
    passed += must_fail("bad_problem_id", lambda: verify_manifest(m2, DATA_DIR))
    m3 = copy.deepcopy(manifest); m3["files"][0]["gz_sha256"] = "0" * 64
    passed += must_fail("corrupt_gz_sha256", lambda: verify_manifest(m3, DATA_DIR))
    m4 = copy.deepcopy(manifest); m4["files"][1]["raw_sha256"] = "f" * 64
    passed += must_fail("corrupt_raw_sha256", lambda: verify_manifest(m4, DATA_DIR))
    t5 = copy.deepcopy(tasks); t5[0]["rows"].pop()
    passed += must_fail("missing_row", lambda: audit_rows(t5))
    t6 = copy.deepcopy(tasks); t6[0]["rows"][0][0] = 110
    passed += must_fail("wrong_grid_Z", lambda: audit_rows(t6))
    t7 = copy.deepcopy(tasks); t7[1]["rows"][0][8] = -0.1
    passed += must_fail("negative_gap", lambda: audit_rows(t7))
    t8 = copy.deepcopy(tasks); t8[2]["rows"][0][5] = 40.0
    passed += must_fail("so_out_of_range", lambda: audit_rows(t8))
    t9 = copy.deepcopy(tasks); t9[0]["rows"][0][10] = 99
    passed += must_fail("invalid_2j", lambda: audit_rows(t9))
    t10 = copy.deepcopy(tasks); t10[3]["rows"][1][4] += 0.5
    passed += must_fail("mismatched_ensemble_param", lambda: audit_rows(t10))
    t11 = copy.deepcopy(tasks); t11[0]["rows"][5][7] = float("nan")
    passed += must_fail("nan_value", lambda: audit_rows(t11))
    t12 = copy.deepcopy(tasks); t12[0]["rows"][0][7] += 1e-4
    passed += must_fail("sturm_recompute_mismatch", lambda: verify_spot_checks(t12))

    # 13-16: 208Pb-constrained checks
    pm13 = copy.deepcopy(pb_manifest); pm13["files"][1]["gz_sha256"] = "a" * 64
    passed += must_fail("corrupt_pb208_manifest_sha", lambda: verify_pb208_manifest(pm13, DATA_DIR))
    lv14 = copy.deepcopy(pb_levels); lv14[0]["energy_MeV"] += 0.5
    passed += must_fail("altered_pb208_level", lambda: verify_pb208_spot_checks(constr_recs, lv14))
    cr15 = copy.deepcopy(constr_recs)
    bf_idx = next(i for i, r in enumerate(cr15) if r["kind"] == "best_fit")
    r_idx = EXPECTED_CONSTR_GRID.index((114, 184))
    cr15[bf_idx]["rows"][r_idx][7] += 0.01
    passed += must_fail("altered_constrained_gap", lambda: verify_pb208_spot_checks(cr15, pb_levels))
    cr16 = [r for r in constr_recs if not (r["kind"] == "post_cov" and r["id"] == 0)]
    passed += must_fail("missing_constrained_record", lambda: audit_pb208_constrained(cr16))

    return passed


def main() -> int:
    manifest = json.load(open(MANIFEST_PATH, "r"))
    raw_map = verify_manifest(manifest, DATA_DIR)
    tasks = {t: json.loads(raw_map[f"results_{t}.json"].decode("utf-8")) for t in range(4)}
    audit, ensembles = audit_rows(tasks)
    spot = verify_spot_checks(tasks)

    pb_manifest = json.load(open(PB208_MANIFEST_PATH, "r"))
    pb_raw = verify_pb208_manifest(pb_manifest, DATA_DIR)
    pb_levels = json.loads(pb_raw["pb208_levels_arxiv0709_3525.json"].decode("utf-8"))["levels"]
    constr_recs = [json.loads(line) for line in pb_raw["pb208_constrained_results.jsonl"].decode("utf-8").splitlines() if line.strip()]

    old_vs_pb208 = audit_old_vs_pb208(ensembles, pb_levels)
    pb208_constrained = audit_pb208_constrained(constr_recs)
    pb208_spot = verify_pb208_spot_checks(constr_recs, pb_levels)
    tamper_ok = run_tamper_tests(manifest, pb_manifest, tasks, pb_levels, constr_recs)

    out = {
        "problem_id": "PC-012453",
        "status": "PASS",
        "manifest_files_verified": len(manifest["files"]),
        "pb208_manifest_entries_verified": len(pb_manifest["plain_files"]) + len(pb_manifest["files"]),
        "pb208_constrained": pb208_constrained,
        "old_archive_vs_pb208": old_vs_pb208,
        "unconstrained_prior_archive_audit": audit,
        "spot_check_sturm_archive": spot,
        "spot_check_sturm_pb208": pb208_spot,
        "tamper_tests_rejected": tamper_ok,
        "tamper_tests_total": 16,
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
