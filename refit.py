"""Optional numerical replay of the priority field from archived pixels and spectroscopy."""

from pathlib import Path
import json
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.signal import fftconvolve
from scipy.optimize import least_squares, nnls

D = Path("data")


def record(key):
    return json.loads((D / (key + ".json")).read_text())


target = record("star")
model = record("imaging")[0]
ra, dec = map(float, (target["ra"], target["dec"]))
co = np.cos(np.deg2rad(dec))
east, north = np.array(model["catwise"]["pm"]) * -0.0055
maps = []
Y, X = (np.indices((201, 201)) - 100) * 1.5
for j, (band, width, rad, nominal) in enumerate(
    [("W3", 11, 18, 6.5), ("W4", 17, 26, 12)]
):
    data, h = fits.getdata(D / (band + ".fits"), header=True)
    data = data.astype(float)
    w = WCS(h, naxis=2)
    v, u = np.indices(data.shape)
    a, b = w.all_pix2world(u, v, 0)
    x = (a - ra) * 3600 * co - east
    y = (b - dec) * 3600 - north
    r = np.hypot(x, y)
    use = r < rad
    A = np.column_stack([x[use], y[use], np.ones(use.sum())])
    Q = np.linalg.qr(A)[0]

    def remove(z):
        return z - Q @ (Q.T @ z)

    sky = remove(data[use] - np.median(data[use]))

    def fit(neighbors):
        def residual(p):
            basis = np.stack(
                [
                    np.exp(
                        -0.5
                        * (2.355 / width) ** 2
                        * ((x[use] - i) ** 2 + (y[use] - k) ** 2)
                    )
                    for i, k in [p] + neighbors
                ],
                axis=1,
            )
            M = remove(basis)
            return M @ nnls(M, sky)[0] - sky

        return least_squares(residual, [0.0, 0.0], bounds=(-5, 5)).x

    p = fit(model["priors"])
    np.testing.assert_allclose(p, model["positions"][j], atol=2e-5)
    if j:
        np.testing.assert_allclose(
            [np.linalg.norm(fit([])), np.linalg.norm(fit(record("priors")))],
            [model["solo4"], model["expanded4"]],
            atol=2e-5,
        )
    u0, v0 = w.all_world2pix(ra, dec, 0)
    d = np.hypot(*np.mgrid[-24:25, -24:25]) * 1.375
    g = np.exp(-0.5 * (d * 2.355 / nominal) ** 2)
    values = []
    for scale in (1.3, 1.8, 2.4):
        m = d < scale * nominal
        k = (g - g[m].mean()) * m
        z = fftconvolve(data, k / (g * k).sum(), mode="same")
        bg = z[(r > 30) & (r < 140)]
        med = np.median(bg)
        values.append(
            (map_coordinates(z, [[v0], [u0]], order=1)[0] - med)
            / (1.4826 * np.median(abs(bg - med)))
        )
    np.testing.assert_allclose(values, model["windows"][j], atol=1e-6)
    tx, ty = w.all_world2pix(ra - X / (3600 * co), dec + Y / 3600, 0)
    maps.append(gaussian_filter(map_coordinates(data, [ty, tx], order=1), 5))
    print(band, "east north", p, "contrast", np.round(values, 4))
for side in (90, 300):
    vals = []
    for mask in (0, 20):
        use = (np.maximum(abs(X), abs(Y)) <= side / 2) & (np.hypot(X, Y) >= mask)
        vals.append(np.corrcoef(np.array(maps)[:, use])[0, 1])
    np.testing.assert_allclose(vals, model["correlations"][str(side)], atol=1e-7)
    print(side, "correlations", vals)
spec = np.genfromtxt(D / "spectrum.csv", delimiter=",", names=True)
rng = np.random.default_rng(573)
for name, center in [("Ha", 6564.61), ("Li", 6709.65)]:
    d = spec["rest_A"] - center
    good = spec["ivar"] > 0
    side = (abs(d) > 9) & (abs(d) < 22) & good
    line = (abs(d) <= 5) & good
    t = side | line
    F = spec["flux"][t] + rng.normal(size=(4001, t.sum())) / np.sqrt(spec["ivar"][t])
    F[0] = spec["flux"][t]
    M = np.column_stack([d, np.ones(len(d))])
    slopes = np.linalg.lstsq(M[side], F[:, side[t]].T, rcond=None)[0]
    widths = (1 - F[:, line[t]] / (M[line] @ slopes).T) @ np.gradient(spec["rest_A"])[
        line
    ]
    result = [widths[0], np.std(widths[1:]), line.sum()]
    np.testing.assert_allclose(result, target[name], atol=1e-7)
    print(name, "EW, scatter and pixels", result)
