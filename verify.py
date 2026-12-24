#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-012453 partial-result archive."""
import copy
import gzip
import hashlib
import json
import math
import os
import sys
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")
MANIFEST_PATH = os.path.join(DATA_DIR, "manifest.json")

EXPECTED_TASKS = {
    0: {"h": 0.12, "box": 20, "nr": 167},
    1: {"h": 0.08, "box": 20, "nr": 250},
    2: {"h": 0.12, "box": 24, "nr": 200},
    3: {"h": 0.08, "box": 24, "nr": 300},
}
EXPECTED_Z = list(range(108, 131, 2))
EXPECTED_N = list(range(162, 193, 2))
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
                for i in range(nr):
                    d = diag[i] - E - (kin2 / d if i else 0.0)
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
    p_gaps_by_Z = defaultdict(list)
    n_gaps_by_N = defaultdict(list)
    joint_by_ZN = defaultdict(list)
    n_gap_at_N_Z = defaultdict(list)
    p_gap_at_Z_N = defaultdict(list)
    winner_params = defaultdict(list)
    orbitals = defaultdict(lambda: {"n": Counter(), "p": Counter()})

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
            p_gaps_by_Z[Z].append(pG)
            n_gaps_by_N[N].append(nG)
            joint_by_ZN[(Z, N)].append((nG, pG, min(nG, pG), nF, pF))
            n_gap_at_N_Z[(N, Z)].append(nG)
            p_gap_at_Z_N[(Z, N)].append(pG)
            orbitals[(Z, N)]["n"][(nl, n2j)] += 1
            orbitals[(Z, N)]["p"][(pl, p2j)] += 1
            total_rows += 1

        # Verify matched parameter ensembles within each task
        for g in range(EXPECTED_FULL_GROUPS_PER_TASK):
            grp = rows[g * EXPECTED_GROUP : (g + 1) * EXPECTED_GROUP]
            p0 = tuple(grp[0][2:6])
            for r in grp:
                if tuple(r[2:6]) != p0:
                    raise ValueError(f"mismatched ensemble params task {t} group {g}")
            best_val = max(min(r[8], r[14]) for r in grp)
            if best_val <= 0.0:
                no_joint_all += 1
            else:
                winners = [r for r in grp if min(r[8], r[14]) == best_val]
                if len(winners) > 1:
                    ties_all += 1
                w = (winners[0][0], winners[0][1])
                winner_all[w] += 1
                winner_params[w].append((winners[0][3], winners[0][5]))

            bnd_grp = [r for r in grp if r[7] <= 0.0 and r[13] <= 0.0]
            if not bnd_grp:
                bnd_no_joint += 1
            else:
                bb = max(bnd_grp, key=lambda r: min(r[8], r[14]))
                if min(bb[8], bb[14]) <= 0.0:
                    bnd_no_joint += 1
                else:
                    winner_bnd[(bb[0], bb[1])] += 1

    # Check exact monotonic cross-species trends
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

    # Check the key closure statistics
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
    }


def verify_spot_checks(tasks: dict) -> dict:
    """Recompute exact radial Sturm-bisection spectra + Hellmann-Feynman rms on 8 rows."""
    # Check row 0 (108, 162) and a key candidate row (120, 184) for each of the 4 tasks.
    checks = []
    max_e_err = 0.0
    max_g_err = 0.0
    max_s_err = 0.0
    max_r_err = 0.0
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


def run_tamper_tests(manifest: dict, tasks: dict) -> int:
    def must_fail(name: str, fn):
        try:
            fn()
        except ValueError:
            return 1
        raise RuntimeError(f"TAMPER TEST DID NOT FAIL: {name}")

    passed = 0
    # 1. Bad manifest schema
    m1 = copy.deepcopy(manifest)
    m1["schema"] = "wrong"
    passed += must_fail("bad_manifest_schema", lambda: verify_manifest(m1, DATA_DIR))

    # 2. Bad problem_id
    m2 = copy.deepcopy(manifest)
    m2["problem_id"] = "PC-999999"
    passed += must_fail("bad_problem_id", lambda: verify_manifest(m2, DATA_DIR))

    # 3. Corrupted gz_sha256
    m3 = copy.deepcopy(manifest)
    m3["files"][0]["gz_sha256"] = "0" * 64
    passed += must_fail("corrupt_gz_sha256", lambda: verify_manifest(m3, DATA_DIR))

    # 4. Corrupted raw_sha256
    m4 = copy.deepcopy(manifest)
    m4["files"][1]["raw_sha256"] = "f" * 64
    passed += must_fail("corrupt_raw_sha256", lambda: verify_manifest(m4, DATA_DIR))

    # 5. Missing row
    t5 = copy.deepcopy(tasks)
    t5[0]["rows"].pop()
    passed += must_fail("missing_row", lambda: audit_rows(t5))

    # 6. Wrong grid (Z, N)
    t6 = copy.deepcopy(tasks)
    t6[0]["rows"][0][0] = 110
    passed += must_fail("wrong_grid_Z", lambda: audit_rows(t6))

    # 7. Negative gap
    t7 = copy.deepcopy(tasks)
    t7[1]["rows"][0][8] = -0.1
    passed += must_fail("negative_gap", lambda: audit_rows(t7))

    # 8. Out-of-range spin-orbit parameter
    t8 = copy.deepcopy(tasks)
    t8[2]["rows"][0][5] = 40.0
    passed += must_fail("so_out_of_range", lambda: audit_rows(t8))

    # 9. Invalid angular momentum (l, 2j)
    t9 = copy.deepcopy(tasks)
    t9[0]["rows"][0][10] = 99
    passed += must_fail("invalid_2j", lambda: audit_rows(t9))

    # 10. Mismatched ensemble parameter within a group of 192
    t10 = copy.deepcopy(tasks)
    t10[3]["rows"][1][4] += 0.5
    passed += must_fail("mismatched_ensemble_param", lambda: audit_rows(t10))

    # 11. NaN entry
    t11 = copy.deepcopy(tasks)
    t11[0]["rows"][5][7] = float("nan")
    passed += must_fail("nan_value", lambda: audit_rows(t11))

    # 12. Altered energy fails Sturm recomputation
    t12 = copy.deepcopy(tasks)
    t12[0]["rows"][0][7] += 1e-4
    passed += must_fail("sturm_recompute_mismatch", lambda: verify_spot_checks(t12))

    return passed


def main() -> int:
    manifest = json.load(open(MANIFEST_PATH, "r"))
    raw_map = verify_manifest(manifest, DATA_DIR)
    tasks = {t: json.loads(raw_map[f"results_{t}.json"].decode("utf-8")) for t in range(4)}
    audit = audit_rows(tasks)
    spot = verify_spot_checks(tasks)
    tamper_ok = run_tamper_tests(manifest, tasks)

    out = {
        "problem_id": "PC-012453",
        "status": "PASS",
        "manifest_files_verified": len(manifest["files"]),
        "audit": audit,
        "spot_check_sturm": spot,
        "tamper_tests_rejected": tamper_ok,
        "tamper_tests_total": 12,
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
