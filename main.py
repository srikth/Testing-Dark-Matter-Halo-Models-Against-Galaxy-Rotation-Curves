
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import least_squares


def nfw(r, v0, rs):
    x = r / rs
    return v0**2 * (np.log1p(x) - x / (1 + x)) / x


def burkert(r, v0, rc):
    x = r / rc
    return v0**2 * (np.log1p(x) + 0.5 * np.log1p(x**2) - np.arctan(x)) / x


def pseudo_isothermal(r, v0, rc):
    x = r / rc
    return v0**2 * (1 - np.arctan(x) / x)


HALOS = {"NFW (cusp)": nfw, "Burkert (core)": burkert,
         "Pseudo-isothermal (core)": pseudo_isothermal}


def synthetic():
    """Invented galaxy with a cored (Burkert) halo."""
    rng = np.random.default_rng(8)
    r = np.linspace(0.5, 20, 30)
    vdisk = 110 * (r / 4) / (1 + (r / 4)**2)**0.75
    vgas = 45 * r / np.sqrt(r**2 + 36)
    vbul = np.zeros_like(r)
    true = np.sqrt(0.5 * vdisk**2 + vgas**2 + burkert(r, 150, 5))
    err = np.full_like(r, 4.0)
    return r, true + rng.normal(0, err), err, vgas, vdisk, vbul


def model(params, halo, data):
    r, _, _, vgas, vdisk, vbul = data
    v0, scale, ml = params
    v2 = (vgas * np.abs(vgas) + ml * vdisk**2 + 1.4 * ml * vbul**2
          + halo(r, v0, scale))
    return np.sqrt(np.maximum(v2, 0))


def fit(halo, data):
    """Best fit over several starting points. M/L has a prior 0.5 +/- 0.15."""
    def residuals(q):
        return np.r_[(data[1] - model(q, halo, data)) / data[2], (q[2] - 0.5) / 0.15]

    fits = [least_squares(residuals, (150, rs, 0.5),
                          bounds=([10, 0.1, 0.1], [600, 100, 1.0]))
            for rs in (1, 5, 20)]
    return min(fits, key=lambda f: f.cost)


def main():
    if len(sys.argv) > 1:
        data = tuple(np.loadtxt(sys.argv[1], usecols=range(6), unpack=True))
        title = sys.argv[1]
    else:
        data, title = synthetic(), "Synthetic galaxy (true halo: Burkert)"
    r, vobs, err = data[:3]

    results = {}
    for name, halo in HALOS.items():
        f = fit(halo, data)
        chi2 = 2 * f.cost
        results[name] = (f.x, chi2, chi2 + 3 * np.log(r.size))

    best = min(v[2] for v in results.values())
    print(f"{title}\n{'Model':26s}{'v0':>7s}{'scale':>7s}{'M/L':>6s}"
          f"{'chi2/dof':>10s}{'dBIC':>7s}")
    for name, (q, chi2, bic) in results.items():
        print(f"{name:26s}{q[0]:7.1f}{q[1]:7.2f}{q[2]:6.2f}"
              f"{chi2 / (r.size - 3):10.2f}{bic - best:7.1f}")

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.errorbar(r, vobs, yerr=err, fmt="ko", label="observed")
    for name, (q, *_) in results.items():
        ax.plot(r, model(q, HALOS[name], data), label=name)
    ax.set(xlabel="Radius (kpc)", ylabel="Rotation speed (km/s)", title=title)
    ax.legend()
    fig.tight_layout()
    fig.savefig("rotation_curve_fit.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
