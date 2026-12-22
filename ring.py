"""A phase ring decides which of two laws survives.

ring phi(theta), winding W  ->  Toeplitz operator T = T_f, f = exp(i phi)  ->  one-sided inverse S  ->  magma  ->  laws 1117, 2538
W <= 0: u, v = T, S  (uv = 1).    W > 0: u, v = S, T  (uv = 1 again).    x ◇ y = v x - u y.
Prediction from PROOF.md: 1117 always holds; 2538 holds only if W = 0; trace(TS - ST) = -W.

Operators are infinite; we keep an N x N corner and read only a K x K corner, away from the cut.
"""
import argparse, json
import numpy as np

M = 8192


def wrap(x): return (x + np.pi) % (2 * np.pi) - np.pi


def quench(n, tau, seed, relax, eta=0.1, T0=3.0):
    """Rajapinta EXP1's 1-D XY ring (RajapintaFable/experiments/exp1_kz_census.py), returning the phases, not just W^2."""
    r = np.random.default_rng(seed); phi = r.uniform(-np.pi, np.pi, n)
    for t in range(tau + relax):
        T = max(0.0, T0 * (1 - t / tau))
        d = wrap(np.roll(phi, -1) - phi)
        phi = phi - eta * (-np.sin(d) + np.sin(np.roll(d, 1))) + (np.sqrt(2 * eta * T) * r.standard_normal(n) if T else 0)
    return phi


def split(phi):
    """winding W by adding up the steps round the ring, and the single-valued rest b(theta)."""
    d = wrap(np.roll(phi, -1) - phi); W = int(round(d.sum() / (2 * np.pi))); n = len(phi)
    lifted = phi[0] + np.concatenate([[0], np.cumsum(d)[:-1]])
    return W, lifted - 2 * np.pi * W * np.arange(n) / n, float(np.abs(d).max())


def operators(W, b, N):
    """T_f and its one-sided inverse by Wiener-Hopf factorisation, f = e^{minus} z^W e^{plus}."""
    n = len(b); h = np.fft.fft(1j * b) / n; k = np.fft.fftfreq(n, 1 / n).round().astype(int)
    th = 2 * np.pi * np.arange(M) / M
    H = np.zeros(M, complex); keep = np.abs(k) < n / 2; H[k[keep] % M] = h[keep]
    q = np.fft.fftfreq(M, 1 / M)
    part = lambda m: np.fft.ifft(np.where(m, H, 0)) * M
    plus, minus = part(q > 0), part(q <= 0)
    ix = (np.arange(N)[:, None] - np.arange(N)[None, :]) % M
    toep = lambda g: (np.fft.fft(g) / M)[ix]
    T = toep(np.exp(plus + minus + 1j * W * th))
    S = toep(np.exp(-plus)) @ toep(np.exp(-1j * W * th)) @ toep(np.exp(-minus))
    return T, S


def verdict(W, b, N=1400, K=300, seed=0):
    T, S = operators(W, b, N); TS, ST = T @ S, S @ T
    u, v = (T, S) if W <= 0 else (S, T)
    uv, vu = (TS, ST) if W <= 0 else (ST, TS)
    I = np.eye(N); c = np.s_[:K, :K]; r = np.random.default_rng(seed)
    x, y, z = ((r.normal(size=N) * (np.arange(N) < 30)).astype(complex) for _ in range(3))
    op = lambda p, q: v @ p - u @ q
    e1 = op(y, op(op(y, op(x, z)), z)) - x
    e2 = op(op(y, op(op(y, x), z)), z) - x
    return dict(W=W, uv_err=float(np.abs((uv - I)[c]).max()), trace=float(np.trace((TS - ST)[c]).real),
                law1117=float(np.abs(e1[:K]).max()), law2538=float(np.abs(e2[:K]).max()),
                formula=float(np.abs((e2 + (I - vu) @ (x + u @ z))[:K]).max()))


def show(name, r):
    print(f"{name:22s} W={r['W']:+d}  trace(TS-ST)={r['trace']:+.4f}  |uv-1|={r['uv_err']:.0e}  "
          f"1117 error {r['law1117']:.0e}  2538 error {r['law2538']:.1e}  defect formula off by {r['formula']:.0e}" + (f"  ripple {r['ripple']:.1f} rad, largest step {r['largest_step']:.2f}" if "ripple" in r else ""), flush=True)


if __name__ == "__main__":
    a = argparse.ArgumentParser(); a.add_argument("--rings", type=int, default=12); a = a.parse_args(); out = {"smooth": [], "quenched": []}
    print("Smooth random rings, winding chosen by hand")
    rng = np.random.default_rng(1); th = 2 * np.pi * np.arange(256) / 256
    for W in range(-3, 4):
        b = sum(rng.normal() * .5 * np.cos(k * th + rng.uniform(0, 6.28)) for k in range(1, 5))
        r = verdict(W, b); out["smooth"].append(r); show("smooth", r)
    print("\nRings frozen by Rajapinta's quench (64 spins, tau = 100, stopped while still uneven), winding chosen by nobody")
    for s in range(a.rings):
        W, b, step = split(quench(64, 100, s, 40))
        r = verdict(W, b); r.update(seed=s, largest_step=step, ripple=float(np.ptp(b))); out["quenched"].append(r); show(f"quench seed {s}", r)
    json.dump(out, open("results/ring.json", "w"), indent=1)
    R = out["smooth"] + out["quenched"]
    ok = [abs(r["trace"] + r["W"]) < 1e-3 and r["law1117"] < 1e-6 and (r["law2538"] < 1e-6) == (r["W"] == 0) for r in R]
    print(f"\n{sum(ok)} of {len(ok)} rings do what PROOF.md says"); raise SystemExit(not all(ok))
