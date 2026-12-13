"""Direct replay of cuts, order statistics and inverse binomial CDF. Standard library."""

import csv, hashlib, json, math, statistics as st
from pathlib import Path
from functools import lru_cache

if not __debug__:
    raise SystemExit("Run without optimization")


def manifest():
    files = {
        p.as_posix()
        for p in Path(".").rglob("*")
        if p.is_file() and p.parts[0] != ".git"
    } - {"SHA256SUMS.txt"}
    for line in Path("SHA256SUMS.txt").read_text().splitlines():
        h, name = line.split("  ")
        assert name in files and not Path(name).is_symlink()
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == h, name
        files.remove(name)
    assert not files, files


def close(a, b):
    assert math.isclose(float(a), float(b), abs_tol=1e-10, rel_tol=1e-9), (a, b)


def eligible(z):
    return (
        float(z["sep"]) <= 1.5
        and float(z["ruwe"]) < 1.4
        and (z["cc_flags"], z["ext_flg"], z["nb"], z["na"]) == ("0000", "0", "1", "0")
        and min(float(z[k] or -1) for k in ("w1snr", "w2snr")) >= 10
    )


def red(z):
    return (
        float(z["w3snr"] or 0) >= 5
        and float(z["w4snr"] or 0) >= 3
        and float(z["w1mpro"]) - float(z["w3mpro"]) >= 1
    )


@lru_cache(None)
def upper(n, k):
    lo, hi = 0.0, 1.0
    for _ in range(70):
        p = (lo + hi) / 2
        mass = total = math.exp(n * math.log1p(-p))
        for j in range(k):
            mass *= (n - j) / (j + 1) * p / (1 - p)
            total += mass
        if total > 0.05:
            lo = p
        else:
            hi = p
    return (lo + hi) / 2


def population(d):
    c = d["census"]
    g = c["draws"]
    assert len(g) == 4
    assert [
        (r["lo"], r["hi"], r["raw"], r["parent"], r["eligible"], r["strict_eligible"])
        for r in g
    ] == [
        (0, 1999999, 4340, 4340, 2412, 2412),
        (2000000, 53512994, 250000, 112036, 95861, 63426),
        (1760201809, 1811709498, 250000, 112283, 63864, 63864),
        (53513012, 104999683, 250000, 111871, 96027, 63753),
    ]
    order = sorted(g, key=lambda z: z["lo"])
    assert all(x["hi"] < y["lo"] for x, y in zip(order, order[1:]))
    pages = c["third_pages"]
    assert (
        len(pages) == 10
        and pages[0][0] == g[3]["lo"]
        and pages[-1][1] == g[3]["hi"]
        and all(l <= h < m <= n for (l, h), (m, n) in zip(pages, pages[1:]))
    )
    assert c["third_vs_first_overlap"] == 0
    seen = set(c["excluded"])
    assert len(seen) == 7 and "2956570141274256512" in seen
    for z in d["pilot"]:
        assert z["source_id"] not in seen
        seen.add(z["source_id"])
    assert len(seen) == 4347
    clean = list(filter(eligible, d["pilot"]))
    assert len(clean) == 2412
    p = d["pilot_hit"]
    assert (
        [z["source_id"] for z in clean if red(z)]
        == [p["gaia_dr3"]]
        == ["6032351214424816896"]
    )
    assert min(float(p[k + "_offset_arcsec"]) for k in ["w3", "w4"]) >= 3
    assert (g[0]["stage1"], g[0]["stage2"], g[0]["localized"], g[0]["retained"]) == (
        1,
        None,
        0,
        0,
    )
    final = []
    for j, r in enumerate(g[1:], 1):
        hits = d[f"sample{j}_hits"]
        second = []
        local = []
        strict = ret = 0
        indices = set()
        for z in hits:
            assert int(z["sample"]) == j and z["gaia_dr3"] not in seen
            seen.add(z["gaia_dr3"])
            ix = int(z["random_index"])
            assert r["lo"] <= ix <= r["hi"] and ix not in indices
            indices.add(ix)
            pl = float(z["parallax"])
            sn = float(z["parallax_over_error"])
            assert pl > 3.3333 and sn > 5 and eligible(z) and red(z)
            close(1000 / pl, z["pc"])
            strict += int(
                pl > 3.33333334
                and sn > 10
                and 8 <= float(z["phot_g_mean_mag"]) <= 18
                and bool(z["bp_rp"])
            )
            flags = set(z["flags"].split("|")) - {""}
            late = {"known-disk", "Gaia-companion"} if j != 2 else set()
            early = flags - late - ({"offset"} if j != 2 else set())
            good = not early and not z["gaps"]
            if good:
                second.append(z)
            centered = False
            if good or j != 2:
                radii = []
                for band in ["w3", "w4"]:
                    dx, dy = [float(z[band + "_" + k]) for k in ["dx", "dy"]]
                    assert dx * 4 == round(dx * 4) and dy * 4 == round(dy * 4)
                    radii.append(math.hypot(dx, dy))
                    close(radii[-1], z[band + "_offset"])
                centered = max(radii) < 3
            if good and centered:
                local.append(z)
            passed = good and centered and not flags & late
            ret += passed
            assert [int(z[k]) for k in ["stage2", "localized", "retained"]] == [
                good,
                good and centered,
                passed,
            ]
        assert (
            [len(hits), strict, len(second), len(local), ret]
            == [
                r[k]
                for k in ["stage1", "strict_hits", "stage2", "localized", "retained"]
            ]
            == [[135, 90, 44, 6, 5], [113, 113, 45, 5, 5], [130, 91, 41, 6, 4]][j - 1]
        )
        if j > 1:
            assert second == d[f"draw{j}_stage2_{len(second)}"]
            final += local
    assert [
        {k: v for k, v in x.items() if k in final[0]} for x in d["forensic_candidates"]
    ] == final
    expected = {}
    for label, group in [(z["label"], [z]) for z in g] + [("New", g[2:]), ("All", g)]:
        for endpoint in ("stage1", "stage2", "localized", "retained", "confirmed"):
            if endpoint == "stage2" and g[0] in group:
                continue
            for base in ["eligible", "raw"]:
                expected[label, endpoint, base] = (
                    sum(z.get(endpoint, 0) for z in group),
                    sum(z[base] for z in group),
                )
    for row in d["limits"]:
        k, n = expected.pop((row["group"], row["endpoint"], row["base"]))
        assert (k, n) == (int(row["k"]), int(row["n"]))
        assert math.isclose(float(row["upper95"]), upper(n, k), rel_tol=1e-11)
    assert not expected


def comparison(d):
    for x, q, score in zip(d["imaging"], d["frames"], [9, 8, 5, 1, 1, 7], strict=True):
        key = x["gaia_dr3"][:4]
        assert x["allwise"] == q["designation"]
        s = x["snr34"]
        f = x["frames_gt3"]
        n = x["frames_total"]
        a = x["sky_contrast"]
        r = x["free_fit_radius_arcsec"]
        w = x["free_fwhm_arcsec"]
        p = x["neighbor_offset_arcsec"]
        for i, k in enumerate(["w3", "w4"]):
            assert (f[i], n[i], s[i]) == (
                int(q[k + "nm"]),
                int(q[k + "m"]),
                float(q[k + "snr"]),
            )
            close(math.hypot(*x["positions"][i]), p[i])
            close(x["windows"][i][1], a[i])
        tests = [
            s[0] >= 10,
            s[1] >= 5,
            2 * f[0] >= n[0],
            f[1] >= 3,
            a[0] >= 5,
            a[1] >= 5,
            r[0] < 3 and 9 <= w[0] <= 13,
            r[1] < 3 and 14 <= w[1] <= 21,
            abs(x["correlations"]["90"][1]) < 0.8,
            max(p) < 2,
        ]
        assert (
            tests == list(x["score_components"].values())
            and score == sum(tests) == x["score"]
        )
        if key not in ["3061", "1338"]:
            continue
        z = next(
            y
            for y in d["sample2_hits"] + d["sample1_hits"]
            if y["gaia_dr3"] == x["gaia_dr3"]
        )
        assert z["allwise"] == x["allwise"]
        for i, k in enumerate(["W3", "W4"]):
            assert (
                abs(float(z[k.lower() + "_offset"]) - x["screen_offset_arcsec"][i])
                < 0.000001
            )
            t = d[key + "_" + k]
            assert len(t) == 138
            radii = []
            for l in t:
                u, v = float(l["dx_arcsec"]), float(l["dy_arcsec"])
                radius = math.hypot(u, v)
                close(l["r"], radius)
                radii.append(
                    radius
                    if float(l["amp"]) > 0 and max(abs(u), abs(v)) < 8.99
                    else math.inf
                )
            for level, val in zip([0.5, 0.9, 0.95, 0.99], x["injections"][k]["radii"]):
                y = sorted(radii)[math.ceil(level * 138) - 1]
                if y == math.inf:
                    assert val is None
                else:
                    close(y, val)
        c = x["catwise"]
        controls = d[key + "_controls"]
        assert len(controls) == c["n"] == (200 if key == "3061" else 79)
        dev = []
        for i, k in enumerate(["east", "north"]):
            values = [float(t[k]) for t in controls]
            m = st.median(values)
            scale = 1.4826 * st.median(abs(y - m) for y in values)
            close(m, c["median"][i])
            close(scale, c["scatter"][i])
            dev.append((c["cw"][i] - c["pm"][i] - m) / scale)
        close(math.hypot(*dev), c["local_norm"])
        visits = d[key + "_visits"]

        # Remove a separate intercept for each scan parity before measuring the common slope.
        def demean(values):
            return [v - st.mean(values[i % 2 :: 2]) for i, v in enumerate(values)]

        t = demean([(float(y["mjd"]) - 57388) / 365.25 for y in visits])
        v = demean([(float(y["dec"]) - float(z["dec_deg"])) * 3600000 for y in visits])
        ss = sum(u * u for u in t)
        slope = sum(l * m for l, m in zip(t, v)) / ss
        close(slope, x["neo_pm"][1])
        close(
            math.sqrt(
                sum((o - slope * i) ** 2 for o, i in zip(v, t)) / (len(t) - 3) / ss
            ),
            x["neo_pm_se"][1],
        )
    a, b = d["imaging"][::5]
    assert (
        a["frames_gt3"] == [12, 8]
        and a["frames_total"] == [13, 13]
        and b["frames_gt3"] == [11, 0]
    )
    assert min(a["windows"][0]) > 14 and min(a["windows"][1]) > 10
    assert [
        round(q, 2) for q in a["neighbor_offset_arcsec"] + b["neighbor_offset_arcsec"]
    ] == [0.29, 2.30, 1.30, 0.70]
    assert (
        round(a["correlations"]["300"][1], 3) == 0.654
        and round(b["correlations"]["300"][1], 3) == 0.347
    )
    assert round(a["neo_pm"][1] - a["catwise"]["pm"][1], 2) == 3.96
    assert (
        round(a["expanded4"], 2) == 3.18
        and a["positions"][1][0] > 0 > a["positions"][1][1]
    )
    for k, m, n in [("w3", 13, 12), ("w4", 12, 8)]:
        good = [z for z in d["epochs"] if z[k + "sigmpro_ep"]]
        assert (
            len(good) == m
            and sum(1.085736 / float(z[k + "sigmpro_ep"]) > 3 for z in good) == n
        )
        times = [float(z["mjd"]) for z in good]
        assert 1.12 < max(times) - min(times) < 1.13


def science(d):
    rows = {r["gaia_dr3"][:4]: r for r in d["forensic_candidates"]}
    assert {k: v["disposition"] for k, v in rows.items()} == dict(
        zip(
            "3061 6074 4170 2065 5493 1171 3335 5259 5527 5341 6000".split(),
            [
                "Priority, host unresolved",
                "Known full disk in LCC",
                "Diffuse ridge",
                "Diffuse gradient",
                "Weak W3 only",
                "Secondary, blend",
                "Dust ridge",
                "Poor recovery",
                "Crowded, fit at bound",
                "Gaia neighbor",
                "Gaia neighbor",
            ],
        )
    )
    for t in d["forensic_candidates"]:
        sid = t["gaia_dr3"]
        if t["sample"] == "2":
            q = next(v for v in d["imaging"] if v["gaia_dr3"] == sid)
            assert (t["fit"], t["correlation_window"]) == ("nonnegative", "90 masked")
            for key, value in zip(
                (
                    "fit_W3_arcsec",
                    "fit_W4_arcsec",
                    "isolated_W3_p95_arcsec",
                    "rho",
                    "W4_gt3",
                    "W4_frames",
                ),
                [
                    *q["neighbor_offset_arcsec"],
                    q["injections"]["W3"]["radii"][2],
                    q["correlations"]["90"][1],
                    q["frames_gt3"][1],
                    q["frames_total"][1],
                ],
            ):
                assert t[key] == ("" if value is None else str(value))
        elif t["retained"] == "1":
            q = next(v for v in d["environment"]["fields"] if v["id"] == sid)
            assert (t["fit"], t["correlation_window"]) == ("signed", "300 unmasked")
            for key, value in zip(
                (
                    "fit_W3_arcsec",
                    "isolated_W3_p95_arcsec",
                    "rho",
                    "W4_gt3",
                    "W4_frames",
                ),
                [q["w3radius"], q["w3p95"], q["rho5"], *q["frames"][2:]],
            ):
                close(t[key], value)
            assert not t["fit_W4_arcsec"]
        else:
            distance, source = d["environment"]["neighbors"][sid]
            assert (
                t["counterpart"]
                == f"Gaia DR3 {source['source_id']}, {distance:.2f} arcsec"
            )
            assert not any(
                t[z]
                for z in ["fit", "rho", "W4_frames", "fit_W3_arcsec", "fit_W4_arcsec"]
            )
    s = d["star"]
    assert s["gaia"] == rows["3061"]["gaia_dr3"] == d["search"]["gaia_dr3"]
    assert (s["dr5"], s["dr11"], s["type"], s["teff"], s["logg"]) == (
        88601145,
        "939715012",
        "K7",
        4061.11,
        4.607,
    )
    assert round(s["field"] * 100, 2) == 99.78
    for line, ref in [("Ha", [0.17, 0.17]), ("Li", [-0.10, 0.22])]:
        assert [round(x, 2) for x in s[line][:2]] == ref
    close(s["T0_p50"], rows["3061"]["T_K"])
    close(s["gamma0_p50"], rows["3061"]["gamma"])
    assert (
        round(float(s["T0_p50"])) == 153
        and round(100 * float(s["gamma0_p50"]), 2) == 2.15
    )
    u = d["search"]["checks"]
    assert (
        u["exofop_tess"]["tic_id"] == "64572921" and "503" in u["ned_15arcsec"]["error"]
    )
    assert (
        not any(u["openalex"].values())
        and not any(u["zenodo"].values())
        and not u["arxiv"]["entries"]
        and not u["vsx_cfa_15arcsec"]["rows"]
        and not u["simbad_cfa_10arcsec"]["rows"]
    )
    for x in d["imaging"][:-1]:
        t = rows[x["gaia_dr3"][:4]]
        assert (x["gaia_dr3"], x["allwise"]) == (t["gaia_dr3"], t["allwise"])
    assert [round(x["correlations"]["90"][1], 3) for x in d["imaging"][2:5]] == [
        0.987,
        0.978,
        0.957,
    ]
    k = d["disk"]
    assert (k["gaia"], k["allwise"], k["type"], k["SCYA"], k["association"]) == (
        rows["6074"]["gaia_dr3"],
        rows["6074"]["allwise"],
        "full",
        103,
        "LCC",
    )
    for band in ["W3", "W4"]:
        close(k[band], rows["6074"][band.lower() + "mpro"])
    e = d["environment"]
    for f in e["fields"]:
        t = rows[f["id"][:4]]
        assert f["id"] == t["gaia_dr3"] and f["allwise"] == t["allwise"]
        close(f["pc"], t["pc"])
    assert [
        (round(z["rho5"], 3), round(z["w3radius"], 2), round(z["w3p95"], 2))
        for z in e["fields"]
    ] == [
        (0.448, 0.75, 1.06),
        (0.908, 2.56, 1.86),
        (0.879, 1.65, 6.75),
        (0.891, 5.01, 2.36),
    ]
    for t, id, sep in [
        ("5341", "5341398767324724864", 4.51),
        ("6000", "6000797807690012160", 3.49),
    ]:
        r, q = e["neighbors"][rows[t]["gaia_dr3"]]
        assert q["source_id"] == id and round(r, 2) == sep
    h = e["fields"][0]
    assert (round(h["neo_delta"][1], 2), round(h["north_se"], 2)) == (7.52, 1.43)
    a, b = e["tractor"]
    assert (
        b["type"] == "REX"
        and round(b["snr"][2], 2) == 7.96
        and round(b["dist"], 2) == 6.51
    )
    close(math.hypot(*b["offset"]), b["dist"])
    close(b["flux"][2] / (a["flux"][2] + b["flux"][2]), e["pair_share"][2])
    pair = e["paired"]
    r = sorted(math.hypot(*xy) for xy in pair["pair"]["recovered"])
    assert len(r) == 138 and sum(v >= pair["model"]["r"] for v in r) == 27
    close(0.85 * r[130] + 0.15 * r[131], pair["pair"]["radii"][2])


def run():
    manifest()
    d = {
        p.stem: json.loads(p.read_text())
        if p.suffix == ".json"
        else list(csv.DictReader(p.open()))
        for folder in (Path("."), Path("data"))
        for p in folder.iterdir()
        if p.suffix in [".csv", ".json"]
    }
    count = 0
    for check, cases in [
        (
            population,
            [
                ("census.draws.1.hi", 53513012),
                ("census.draws.2.eligible", 96027),
                ("census.draws.0.raw", 4341),
                ("sample1_hits.0.sep", "2"),
                ("sample2_hits.0.w3snr", "4.999"),
                ("sample3_hits.0.w4snr", "2.9"),
                ("draw2_stage2_45.0.allwise", "none"),
                ("draw3_stage2_41.0.pc", "1"),
                ("forensic_candidates.0.dec_deg", "0"),
                ("limits.0.upper95", "0.1"),
                ("limits.55.n", "754339"),
                ("pilot_hit.w3_offset_arcsec", "0"),
            ],
        ),
        (
            comparison,
            [
                ("imaging.0.score", 10),
                ("imaging.5.score", 9),
                ("imaging.0.positions.1.1", 1),
                ("imaging.0.correlations.300.1", 0.4),
                ("imaging.0.injections.W3.radii.2", 1),
                ("imaging.5.injections.W4.radii.2", 5),
                ("imaging.0.catwise.local_norm", 3),
                ("epochs.1.w4sigmpro_ep", "1"),
                ("3061_visits.0.dec", "-2.14"),
                ("frames.0.w4nm", "7"),
                ("imaging.0.windows.0.0", 9),
                ("imaging.0.expanded4", 1.8),
            ],
        ),
        (
            science,
            [
                ("star.dr11", "001"),
                ("star.field", 1),
                ("star.gamma0_p50", "0.04"),
                ("search.checks.exofop_tess.tic_id", "1"),
                ("disk.type", "none"),
                ("imaging.2.correlations.90.1", 0.1),
                ("environment.fields.1.rho5", 0.3),
                ("environment.fields.2.w3p95", 0.2),
                ("environment.fields.3.w3radius", 0.02),
                ("environment.tractor.1.snr.2", 3),
                ("environment.fields.0.north_se", 0.1),
                ("environment.paired.pair.radii.2", 1),
            ],
        ),
    ]:
        check(d)
        for path, value in cases:
            obj = d
            bits = path.split(".")
            for k in bits[:-1]:
                obj = obj[int(k) if isinstance(obj, list) else k]
            key = int(bits[-1]) if isinstance(obj, list) else bits[-1]
            old = obj[key]
            assert old != value
            obj[key] = value
            try:
                check(d)
            except AssertionError:
                count += 1
            else:
                raise RuntimeError("Accepted " + path)
            finally:
                obj[key] = old
    print(
        "Primary PASS | 754340 sources | 56 limits | rejected", count, "of 36 controls"
    )


if __name__ == "__main__":
    run()
