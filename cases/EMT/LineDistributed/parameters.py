"""Frequency-dependent lines from OpenLine geometries and GridWorkbench parameters."""

import os
import tomllib
from functools import cache
from pathlib import Path

import numpy as np
from scipy.special import ive, kve

from gridworkbench.emt import parameters as p


DATA = Path(os.environ.get("OPENLINE", Path.home() / "openline")) / "data"
F = np.geomspace(0.1, 4e6, 1201)
S = 2j * np.pi * F
P = 2 * np.pi * np.geomspace(0.005, 2e7, 36)
LOSS = 1 - 5e-6  # Small attenuation margin for sampled two-port passivity.
BASIS = S[:, None] / (S[:, None] + P)


def catalog(path, group, name):
    entries = tomllib.loads((DATA / path).read_text())[group]
    return next(entry for entry in entries if entry["id"] == name)


def overhead(kv, rho):
    tower, conductor, bundle = {
        138: ("138kV_wood_H_frame_SC", "ACSR_Hawk", 1),
        345: ("345kV_lattice_SC_horizontal", "ACSR_Drake", 2),
        765: ("765kV_lattice_SC_horizontal", "ACSR_Drake", 4),
    }[kv]
    points = catalog("structures/towers.toml", "structure", tower)["attachment_points"]
    phase = catalog("conductors/acsr.toml", "conductor", conductor)
    shield = catalog("ground_wires/ground_wires.toml", "ground_wire", "EHS_3/8_7")
    d = 0.457 / 2
    offsets = {1: [(0, 0)], 2: [(-d, 0), (d, 0)], 4: [(x, y) for x in (-d, d) for y in (-d, d)]}
    wires = []
    for at in points:
        ground = at["name"].startswith("shield")
        wire = shield if ground else phase
        r = wire["physical"]["diameter"] / 2
        resistance = wire["electrical"]["resistance"][0]["value"]
        h = at["y"] - at.get("insulator_length", 0) - (3 if ground else 4)
        for dx, dy in offsets[1 if ground else bundle]:
            wires.append((at["x"] + dx, h + dy, r, 1 / (np.pi * r**2 * resistance),
                          "g" if ground else at["name"][-1]))
    x, h, r, sigma, phases = zip(*wires)
    n = len(wires)
    return p.Line(np.array(x), np.array(h), np.array(r), np.zeros(n), np.array(sigma),
                  np.full(n, p.MU0), phases, np.ones(n, int), 1e3, p.Earth(1 / rho, p.EPS0))


def modes(matrix):
    # Transposition averages the diagonal and mutual terms independently.
    own = np.trace(matrix, axis1=1, axis2=2) / 3
    mutual = (matrix.sum((1, 2)) - 3 * own) / 6
    return np.array([own - mutual, own + 2 * mutual])


@cache
def parameters(kv, rho):
    if kv == "cable":
        # Solid copper core and thick concentric return.
        a, b, sigma = 0.012, 0.031, 5.8e7
        m = np.sqrt(S * p.MU0 * sigma)
        L = p.MU0 * np.log(b / a) / (2 * np.pi)
        C = 2 * np.pi * p.EPS0 * 2.3 / np.log(b / a)
        Z = S * L + m / (2 * np.pi * sigma) * (
            ive(0, m * a) / ive(1, m * a) / a + kve(0, m * b) / kve(1, m * b) / b)
        return Z[None, :], (S * C)[None, :], np.array([L])

    line = overhead(kv, rho)
    E = p.incidence(line)
    Y = p.admittance(S.imag, line)
    Z, Yp = p.reduce(p.impedance(S.imag, line), Y, E)
    Zext, _ = p.reduce(p.geometric(S.imag[:1], line), Y[:1], E)
    return modes(Z), modes(Yp), modes(Zext / S[0])[:, 0].real


def solve(A, b):
    return np.linalg.lstsq(np.vstack((A.real, A.imag)), np.r_[b.real, b.imag], rcond=1e-12)[0]


def propagate(target):
    # Fit each delay-free propagation function, keeping H(0) = 1.
    s = S[::2, None]
    b = target[::2] - 1
    poles = -2 * np.pi * np.geomspace(0.1, 2e6, 24)
    for iteration in range(6):
        # Real coefficients for real poles and adjacent conjugate pairs.
        T = np.eye(len(poles), dtype=complex)
        for i in np.flatnonzero(poles.imag > 0):
            T[i:i+2, i:i+2] = [[1, 1j], [1, -1j]]
        A = (s / (s - poles)) @ T
        if iteration == 5:
            return poles, T @ solve(A, b)
        B = (-poles / (s - poles)) @ T
        c = T @ solve(np.column_stack((A, -b[:, None] * B)), b)[len(poles):]
        roots = np.linalg.eigvals(np.diag(poles) + np.outer(poles, c))
        real = roots[abs(roots.imag) <= 1e-8 * abs(roots)].real
        complex_roots = roots[roots.imag > 1e-8 * abs(roots)]
        poles = np.r_[real, np.column_stack((complex_roots, complex_roots.conj())).ravel()]
        poles.real = -abs(poles.real)


def admittance(target):
    # Real coefficients on stable poles. Reserve odd samples for validation.
    return solve(BASIS[::2], target[:, ::2].T).T


class Line:
    def __init__(self, kv, km, rho=100):
        self.kv, self.km, self.rho = kv, km, rho
        self.Z, Y, L = parameters(kv, rho)
        self.length = km * 1e3
        C = (Y[:, 0] / S[0]).real
        self.z = np.sqrt(L / C)
        self.tau = self.length * np.sqrt(L * C)
        self.Yc = np.sqrt(Y / self.Z)
        self.H = np.exp(-self.length * np.sqrt(self.Z * Y) + S * self.tau[:, None])
        self.y = admittance(self.Yc)
        self.h = [propagate(h) for h in self.H]

    def response(self, s):
        y = self.y @ (s / (s + P))
        h = np.array([1 + (s / (s - poles)) @ c for poles, c in self.h])
        return y, LOSS * h * np.exp(-s * self.tau)

    def check(self):
        # Check both eigenvalues of each modal two-port on the validation grid.
        s = S[1::2]
        yc = self.y @ BASIS[1::2].T
        h = np.array([1 + (s[:, None] / (s[:, None] - poles)) @ c for poles, c in self.h])
        H = LOSS * h * np.exp(-s * self.tau[:, None])
        ratio = (1 - H) / (1 + H)
        assert np.all(yc.real > 0) and np.all(abs(H) <= 1)
        assert np.all((yc * ratio).real >= 0) and np.all((yc / ratio).real >= 0)
        return abs(yc / self.Yc[:, 1::2] - 1).max(), abs(LOSS * h - self.H[:, 1::2]).max()

    def model(self, mode=None):
        if mode is None:
            common = np.ones((3, 3)) / 3
            projectors = [np.eye(3) - common, common]
            indices = [0, 1]
        else:
            projectors = [np.ones((1, 1))]
            indices = [mode]
        n = len(projectors[0])
        yc = vector_fit(-P, np.einsum("mp,mij->ijp", self.y[indices], projectors), np.zeros((n, n)))
        terms = []
        for i, M in zip(indices, projectors):
            poles, c = self.h[i]
            H = vector_fit(poles, LOSS * M[:, :, None] * c, LOSS * M)
            terms.append({"tau": self.tau[i], "H": H})
        return distributed(n, yc, terms)


def pairs(x):
    return np.stack((x.real, x.imag), axis=-1).tolist()


def vector_fit(poles, coefficients, dc):
    return {"D": (dc + coefficients.sum(axis=2).real).tolist(),
            "poles": pairs(poles), "residues": pairs(poles * coefficients)}


def distributed(n, yc, terms):
    return {"N": n, "K": n, "conductors": list(range(1, n + 1)),
            "Yc": yc, "H": {"K": n, "modes": terms}}
