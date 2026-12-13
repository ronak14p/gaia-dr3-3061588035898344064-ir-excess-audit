"""Independent set audit, decimal forward probability test and residual fits."""

import csv, json, math, hashlib, heapq, itertools, statistics
from decimal import Decimal as D, getcontext
from pathlib import Path
from functools import lru_cache

if not __debug__:
    raise SystemExit("Optimization disables the checks")
getcontext().prec = 42


def inventory():
    actual = {}
    for p in Path.cwd().rglob("*"):
        rel = p.relative_to(Path.cwd())
        if rel.parts[0] == ".git":
            continue
        assert not p.is_symlink()
        if p.is_file() and str(rel) != "SHA256SUMS.txt":
            with p.open("rb") as stream:
                actual[str(rel)] = hashlib.file_digest(stream, "sha256").hexdigest()
    expected = sorted(f"{v}  {k}" for k, v in actual.items())
    assert expected == sorted(Path("SHA256SUMS.txt").read_text().splitlines())
    assert Path("Manuscript.pdf").read_bytes().startswith(b"%PDF")


def read(p):
    if p.suffix == ".json":
        return json.loads(p.read_text())
    with p.open() as stream:
        header, *rows = csv.reader(stream)
        return [dict(zip(header, row, strict=True)) for row in rows]


def byid(rows):
    lookup = {x["gaia_dr3"]: x for x in rows}
    assert len(lookup) == len(rows)
    return lookup


@lru_cache(None)
def tail(n, k, q):
    # At the published endpoint Pr(X <= k) should equal .05.
    p = D(q)
    assert 0 < p < 1
    a = D(math.comb(n, k)) * p**k * (1 - p) ** (n - k)
    total = a
    for i in range(k, 0, -1):
        a *= D(i) * (1 - p) / (p * (n - i + 1))
        total += a
    return total


def verify_counts(db):
    draws = db["census"]["draws"]
    assert len(draws) == 4
    have = set(db["census"]["excluded"])
    assert len(have) == 7
    intervals = [range(i["lo"], i["hi"] + 1) for i in draws]
    assert [(z.start, z.stop) for z in intervals] == [
        (0, 2000000),
        (2000000, 53512995),
        (1760201809, 1811709499),
        (53513012, 104999684),
    ]
    for a, b in itertools.combinations(intervals, 2):
        assert max(a.start, b.start) >= min(a.stop, b.stop)
    assert [
        tuple(r[k] for k in ("raw", "parent", "eligible", "strict_eligible"))
        for r in draws
    ] == [
        (4340, 4340, 2412, 2412),
        (250000, 112036, 95861, 63426),
        (250000, 112283, 63864, 63864),
        (250000, 111871, 96027, 63753),
    ]
    pilot = db["pilot"]
    ids = {x["source_id"] for x in pilot}
    assert len(ids) == len(pilot) == 4340 and not ids & have
    have.update(ids)

    def selected(row):
        return (
            row["cc_flags"] + row["ext_flg"] + row["nb"] + row["na"] == "0000010"
            and D(row["sep"]) <= D("1.5")
            and D(row["ruwe"]) < D("1.4")
            and all(D(row[x] or "0") >= 10 for x in ["w1snr", "w2snr"])
        )

    def red(row):
        return (
            D(row["w4snr"] or "0") >= 3
            and D(row["w3snr"] or "0") >= 5
            and D(row["w1mpro"]) >= 1 + D(row["w3mpro"])
        )

    eligible = [x for x in pilot if selected(x)]
    assert len(eligible) == 2412 and [x["source_id"] for x in eligible if red(x)] == [
        "6032351214424816896"
    ]
    ph = db["pilot_hit"]
    assert (
        ph["gaia_dr3"] == "6032351214424816896"
        and round(float(ph["w3_offset_arcsec"]), 2) == 6.56
        and float(ph["w4_offset_arcsec"]) == 8
    )
    assert [draws[0][k] for k in ["stage1", "stage2", "localized", "retained"]] == [
        1,
        None,
        0,
        0,
    ]
    localized = {}
    for i in (1, 2, 3):
        pool = byid(db[f"sample{i}_hits"])
        assert not have & pool.keys()
        have.update(pool)
        idx = {int(x["random_index"]) for x in pool.values()}
        assert len(idx) == len(pool) and all(k in intervals[i] for k in idx)
        assert all(
            selected(x)
            and red(x)
            and D(x["parallax"]) > D("3.3333")
            and D(x["parallax_over_error"]) > 5
            for x in pool.values()
        )
        strict = {
            k
            for k, r in pool.items()
            if r["bp_rp"]
            and 8 <= D(r["phot_g_mean_mag"]) <= 18
            and D(r["parallax_over_error"]) > 10
            and D(r["parallax"]) > D("3.33333334")
        }
        assert len(strict) == draws[i]["strict_hits"] == [90, 113, 91][i - 1]
        rejected = {
            k
            for k, r in pool.items()
            if r["gaps"]
            or any(
                f and f not in ("offset", "known-disk", "Gaia-companion")
                for f in r["flags"].split("|")
            )
        }
        vetted = pool.keys() - rejected
        assert vetted == {k for k, r in pool.items() if r["stage2"] == "1"}
        if i != 1:
            extract = byid(db["draw2_stage2_45" if i == 2 else "draw3_stage2_41"])
            assert extract == {k: pool[k] for k in vetted}
        both = vetted.copy()
        for band in ("w3", "w4"):
            for k in vetted:
                z = pool[k]
                u, v = (D(z[band + "_" + axis]) * 4 for axis in ["dx", "dy"])
                assert int(u) == u and int(v) == v
                sq = int(u) ** 2 + int(v) ** 2
                assert abs(D(z[band + "_offset"]) ** 2 * 16 - sq) < D("1e-9")
                if sq >= 144:
                    both.discard(k)
        kept = {k for k in both if not pool[k]["flags"]}
        assert both == {k for k, x in pool.items() if x["localized"] == "1"}
        assert kept == {k for k, x in pool.items() if x["retained"] == "1"}
        if i > 1:
            localized.update({k: pool[k] for k in both})
        assert (
            [len(pool), len(vetted), len(both), len(kept)]
            == [draws[i][x] for x in ("stage1", "stage2", "localized", "retained")]
            == [[135, 44, 6, 5], [113, 45, 5, 5], [130, 41, 6, 4]][i - 1]
        )
    ledger = byid(db["forensic_candidates"])
    assert set(ledger) == set(localized)
    assert {
        k: {f: x for f, x in v.items() if f in localized[k]} for k, v in ledger.items()
    } == localized
    assert (
        sum(d["raw"] for d in draws) == 754340
        and sum(d["eligible"] for d in draws) == 258164
    )


def limits(db):
    counts = {
        "Pilot": (4340, 2412, 1, None, 0, 0, 0),
        "Sample 1": (250000, 95861, 135, 44, 6, 5, 0),
        "Sample 2": (250000, 63864, 113, 45, 5, 5, 0),
        "Sample 3": (250000, 96027, 130, 41, 6, 4, 0),
        "New": (500000, 159891, 243, 86, 11, 9, 0),
        "All": (754340, 258164, 379, None, 17, 14, 0),
    }
    headers = "raw eligible stage1 stage2 localized retained confirmed".split()
    seen = set()
    for x in db["limits"]:
        name = x["group"]
        endpoint = x["endpoint"]
        base = x["base"]
        assert endpoint in headers[2:] and base in headers[:2]
        row = dict(zip(headers, counts[name]))
        n, k = row[base], row[endpoint]
        assert (n, k) == (int(x["n"]), int(x["k"]))
        assert abs(tail(n, k, x["upper95"]) - D(".05")) < D("2e-13")
        seen.add((name, endpoint, base))
    ms = Path("Manuscript.md").read_text()
    lookup = {
        (r["group"], r["endpoint"], r["base"]): D(r["upper95"]) for r in db["limits"]
    }
    for label, values in counts.items():
        disp = {"New": "New draws", "All": "All draws"}.get(label, label)
        cells = [disp, f"{values[4]} / {values[5]}"]
        for category, denominator in [
            ("localized", "eligible"),
            ("localized", "raw"),
            ("retained", "eligible"),
            ("confirmed", "eligible"),
            ("confirmed", "raw"),
        ]:
            cells.append(f"{lookup[label, category, denominator] * 1000000:.2f}")
        assert " | ".join(cells) in ms
    assert len(seen) == len(db["limits"]) == 56


def images(db):
    allwise = {r["designation"]: r for r in db["frames"]}
    for x in db["imaging"]:
        k = x["gaia_dr3"][:4]
        w = allwise[x["allwise"]]
        failed = 0
        for i, band in enumerate(("w3", "w4")):
            f = int(w[band + "nm"])
            n = int(w[band + "m"])
            s = float(w[band + "snr"])
            assert (s, f, n) == (
                x["snr34"][i],
                x["frames_gt3"][i],
                x["frames_total"][i],
            )
            failed += s < (10, 5)[i]
            failed += f < (math.ceil(n / 2), 3)[i]
            failed += x["sky_contrast"][i] < 5
            failed += (
                x["free_fit_radius_arcsec"][i] >= 3
                or not (9, 14)[i] <= x["free_fwhm_arcsec"][i] <= (13, 21)[i]
            )
            assert (
                abs(
                    sum(t * t for t in x["positions"][i])
                    - x["neighbor_offset_arcsec"][i] ** 2
                )
                < 1e-8
            )
            if k in ("3061", "1338"):
                trials = db[k + "_" + band.upper()]
                good = [
                    math.sqrt(float(t["dx_arcsec"]) ** 2 + float(t["dy_arcsec"]) ** 2)
                    for t in trials
                    if float(t["amp"]) > 0
                    and all(
                        -8.99 < float(t[u]) < 8.99 for u in ["dx_arcsec", "dy_arcsec"]
                    )
                ]
                assert len(trials) == 138
                estimate = heapq.nsmallest(132, good)[-1] if len(good) >= 132 else None
                ref = x["injections"][band.upper()]["radii"][2]
                assert (ref is None and estimate is None) or (
                    ref is not None
                    and estimate is not None
                    and abs(ref - estimate) < 1e-8
                )
        failed += abs(x["correlations"]["90"][1]) >= 0.8
        failed += any(y >= 2 for y in x["neighbor_offset_arcsec"])
        assert (
            x["score"]
            == 10 - failed
            == {"3061": 9, "1338": 7, "6074": 8, "4170": 5, "2065": 1, "5493": 1}[k]
        )
        if k not in ("3061", "1338"):
            continue
        cat = x["catwise"]
        controls = db[k + "_controls"]
        assert len(controls) == cat["n"] == (200 if k == "3061" else 79)
        z = 0
        for b, t in enumerate(("east", "north")):
            values = [float(r[t]) for r in controls]
            med = statistics.median(values)
            z += (
                (cat["cw"][b] - cat["pm"][b] - med)
                / statistics.median([abs(v - med) * 1.4826 for v in values])
            ) ** 2
        assert abs(z - cat["local_norm"] ** 2) < 1e-8
        v = db[k + "_visits"]
        times = [float(t["mjd"]) / 365.25 for t in v]
        pos = [(float(t["dec"]) - float(v[0]["dec"])) * 3600000 for t in v]
        # Pairwise differences within each parity remove both nuisance offsets.
        pairs = [
            ((times[j] - times[i]), pos[j] - pos[i], len(v[i % 2 :: 2]))
            for i, j in itertools.combinations(range(len(v)), 2)
            if (i - j) % 2 == 0
        ]
        denom = sum(t * t / n for t, y, n in pairs)
        slope = sum(t * y / n for t, y, n in pairs) / denom
        se = math.sqrt(
            sum((y - slope * t) ** 2 / n for t, y, n in pairs) / (len(v) - 3) / denom
        )
        assert abs(x["neo_pm"][1] - slope) < 1e-7 and abs(x["neo_pm_se"][1] - se) < 1e-7
    a, b = db["imaging"][::5]
    assert (
        a["snr34"] == [14.1, 9.2]
        and a["frames_gt3"] == [12, 8]
        and a["frames_total"] == [13, 13]
    )
    assert (
        b["snr34"] == [12.9, 3.3]
        and b["frames_gt3"] == [11, 0]
        and b["frames_total"] == [11, 11]
    )
    assert [
        round(x, 2) for x in a["neighbor_offset_arcsec"] + b["neighbor_offset_arcsec"]
    ] == [0.29, 2.30, 1.30, 0.70]
    assert all(min(a["windows"][i]) > v for i, v in enumerate([14, 10]))
    assert [round(t["correlations"]["300"][1], 3) for t in (a, b)] == [0.654, 0.347]
    assert round(a["neo_pm"][1] - a["catwise"]["pm"][1], 2) == 3.96
    assert (
        sum(0 < float(r["w4sigmpro_ep"] or 0) < 1.085736 / 3 for r in db["epochs"]) == 8
    )


def evidence(db):
    ms = Path("Manuscript.md").read_text()
    ledger = db["forensic_candidates"]
    assert len({r["allwise"] for r in ledger}) == 11
    for x in ledger:
        coords = [
            f"{float(x['ra_deg']):.6f}",
            f"{float(x['dec_deg']):+.6f}".replace("-", "−"),
            f"{1000 / float(x['parallax']):.1f}",
        ]
        assert " | ".join([x["gaia_dr3"], x["allwise"]] + coords) in ms
        assert abs(float(x["pc"]) * float(x["parallax"]) - 1000) < 1e-8
    z = {r["gaia_dr3"][:4]: r for r in ledger}
    assert (
        z["3061"]["disposition"] == "Priority, host unresolved"
        and z["1171"]["disposition"] == "Secondary, blend"
    )
    for record in ledger:
        key = record["gaia_dr3"][:4]
        if record["fit"]:
            assert record["correlation_window"] == (
                "90 masked" if record["sample"] == "2" else "300 unmasked"
            )
            assert 0 <= int(record["W4_gt3"]) <= int(record["W4_frames"])
            assert (
                round(float(record["rho"]), 3)
                == dict(
                    zip(
                        "3061 6074 4170 2065 5493 1171 3335 5259 5527".split(),
                        [0.506, 0.454, 0.987, 0.978, 0.957, 0.448, 0.908, 0.879, 0.891],
                    )
                )[key]
            )
            assert (
                round(float(record["fit_W3_arcsec"]), 2)
                == dict(
                    zip(
                        "3061 6074 4170 2065 5493 1171 3335 5259 5527".split(),
                        [0.29, 0.97, 2.72, 4.04, 1.38, 0.75, 2.56, 1.65, 5.01],
                    )
                )[key]
            )
        else:
            assert key in ("5341", "6000")
    s = db["star"]
    q = db["search"]
    c = q["checks"]
    assert (
        s["gaia"] == q["gaia_dr3"] == z["3061"]["gaia_dr3"]
        and q["allwise"] == z["3061"]["allwise"]
    )
    assert (
        s["dr5"],
        int(s["dr11"]),
        s["type"],
        round(s["teff"]),
        round(s["logg"], 2),
    ) == (88601145, 939715012, "K7", 4061, 4.61)
    assert round(s["field"], 4) == 0.9978 and c["exofop_tess"]["tic_id"] == "64572921"
    assert (
        c["ned_15arcsec"]["no_obj"] is None and c["ned_15arcsec"]["status"] == "ERROR"
    )
    assert all(
        c["exofop_tess"][k] == 0 for k in ("tois", "ctois", "stellarcomp", "imaging")
    )
    assert all(c["skydex_llms"][k] is False for k in ("gaia_match", "allwise_match"))
    assert (
        round(float(s["T0_p50"])),
        round(float(s["gamma0_p50"]) * 100, 2),
        round(float(s["chi_star"]) - float(s["chi_beta0"]), 2),
    ) == (153, 2.15, 48.60)
    assert abs(float(z["3061"]["gamma"]) - float(s["gamma0_p50"])) < 1e-12
    # Solve the sideband line analytically. Integrate six spectral samples per feature.
    for name, c0 in [("Ha", 6564.61), ("Li", 6709.65)]:
        arr = [
            (float(t["rest_A"]) - c0, float(t["flux"]))
            for t in db["spectrum"]
            if float(t["ivar"]) > 0
        ]
        slopes = statistics.linear_regression(
            *zip(*[(x, y) for x, y in arr if 9 < abs(x) < 22])
        )
        ew = sum(
            (1 - y / (slopes.slope * x + slopes.intercept))
            * (arr[i + 1][0] - arr[i - 1][0])
            / 2
            for i, (x, y) in enumerate(arr)
            if abs(x) <= 5
        )
        assert abs(ew - s[name][0]) < 1e-8 and abs(ew) < 2 * s[name][1]
    disk = db["disk"]
    assert disk["allwise"] == z["6074"]["allwise"] and (
        disk["type"],
        disk["association"],
        disk["SCYA"],
        round(disk["weight"], 5),
    ) == ("full", "LCC", 103, 0.99995)
    im = {r["gaia_dr3"][:4]: r for r in db["imaging"]}
    assert [
        round(im[k]["correlations"]["90"][1], 3) for k in ["4170", "2065", "5493"]
    ] == [0.987, 0.978, 0.957]
    env = db["environment"]
    f = {r["id"][:4]: r for r in env["fields"]}
    for k, x in f.items():
        assert (z[k]["gaia_dr3"], z[k]["allwise"]) == (x["id"], x["allwise"])
    assert [round(f[k]["rho5"], 3) for k in ["3335", "5259", "5527"]] == [
        0.908,
        0.879,
        0.891,
    ]
    assert [
        round(v, 2)
        for v in [
            f["3335"]["w3radius"],
            f["3335"]["w3p95"],
            f["5259"]["w3p95"],
            f["5527"]["w3radius"],
            f["1171"]["neo_delta"][1],
            f["1171"]["north_se"],
        ]
    ] == [2.56, 1.86, 6.75, 5.01, 7.52, 1.43]
    for k in ["5341", "6000"]:
        r, neighbor = env["neighbors"][z[k]["gaia_dr3"]]
        assert (
            2 < r < 6
            and neighbor["source_id"] + " at " + f"{r:.2f}″" in ms
            and z[k]["flags"] == "Gaia-companion"
        )
    a, b = env["tractor"]
    assert (
        b["id"] == 1795
        and b["type"] == "REX"
        and max(b["offset"]) < 0
        and round(math.dist(b["offset"], a["offset"]), 2) == 6.51
        and round(b["snr"][2], 2) == 7.96
    )
    assert round(100 / (1 + a["flux"][2] / b["flux"][2]), 1) == 31.8
    pair = env["paired"]
    rad = [math.dist([0, 0], v) for v in pair["pair"]["recovered"]]
    assert len(rad) == 138 and sum(x >= pair["model"]["r"] for x in rad) == 27
    assert round(statistics.quantiles(rad, n=100, method="inclusive")[94], 2) == 1.28


def run():
    inventory()
    db = {
        p.stem: read(p)
        for folder in [Path("data"), Path(".")]
        for p in folder.iterdir()
        if p.suffix in (".csv", ".json")
    }
    n = 0
    for test, changes in [
        (
            verify_counts,
            [
                ("sample1_hits", 1, "w1snr", "9"),
                ("sample2_hits", 2, "ruwe", "1.4"),
                ("sample3_hits", 1, "nb", "2"),
                ("sample2_hits", 0, "random_index", "53512994"),
                ("sample2_hits", 0, "w4_dx", "3"),
                ("draw2_stage2_45", 1, "pc", "100"),
                ("draw3_stage2_41", 2, "ra_deg", "0"),
                ("forensic_candidates", 1, "gaia_dr3", "1"),
            ],
        ),
        (
            limits,
            [
                ("limits", i, "upper95", str(float(db["limits"][i]["upper95"]) * 0.99))
                for i in (0, 6, 11, 21, 29, 36, 44, 54)
            ],
        ),
        (
            images,
            [
                ("imaging", 0, "free_fwhm_arcsec", [20, 17]),
                ("imaging", 5, "sky_contrast", [4, 4]),
                ("frames", 0, "w3nm", "8"),
                ("imaging", 0, "positions", [[0, 0], [0, 0]]),
                ("imaging", 5, "neo_pm_se", [1, 1]),
                ("imaging", 0, "snr34", [11, 6]),
                ("epochs", 2, "w4sigmpro_ep", ".05"),
                ("imaging", 0, "score", 8),
            ],
        ),
        (
            evidence,
            [
                ("star", "teff", 3800),
                ("star", "dr5", 88601144),
                ("star", "Li", [0.0, 0.2, 6]),
                ("star", "chi_star", "10"),
                ("disk", "SCYA", 102),
                ("disk", "weight", 0.5),
                ("forensic_candidates", 3, "allwise", "J000"),
                ("forensic_candidates", 5, "disposition", "Priority"),
            ],
        ),
    ]:
        test(db)
        for *path, change in changes:
            parent = db
            for part in path[:-1]:
                parent = parent[part]
            key = path[-1]
            old = parent[key]
            assert old != change
            parent[key] = change
            try:
                test(db)
            except AssertionError:
                n += 1
            else:
                raise ValueError(path)
            finally:
                parent[key] = old
    print(
        "Independent PASS | 754340 sources | 56 limits | rejected", n, "of 32 controls"
    )


if __name__ == "__main__":
    run()
