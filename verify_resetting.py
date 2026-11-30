"""Reproduce numerical checks for 'Sharp bounds for Brownian search with renewal resetting'.

Run: python verify_resetting.py
To also regenerate the manuscript figure: python verify_resetting.py --figure
Requires mpmath and NumPy. The optional figure also requires Matplotlib.
"""

import argparse
from pathlib import Path

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss


def assert_close(label, actual, expected, tolerance):
    if not (mp.isfinite(actual) and mp.isfinite(expected)):
        raise AssertionError(f"{label}: nonfinite comparison ({actual}, {expected})")
    error = abs(actual - expected)
    if error > tolerance * max(1, abs(expected)):
        raise AssertionError(f"{label}: {actual} vs {expected} (error {error})")
    print(f"  {label}: {float(actual):.10g}  (abs. error {float(error):.2g})")


def robust_ratio(z):
    # Cancel the removable difference between (1+z)^2 and (1+z)^(3/2).
    root = (1 + z) ** 0.5
    return 4 * root**3 / (z * (1 + root))


def gap_check():
    """Compare renewal evaluation with the positive square over x>y."""
    print("1. Exponential target distance, D=1, optimal time=1")
    slow, fast, weight = 0.45, 1.6, 0.5

    def success(x):
        return weight * np.exp(-slow * x) + (1 - weight) * np.exp(-fast * x)

    # The direct full-line quadrature and the independent triangle quadrature
    # use different integration procedures. The omitted square-integral tail
    # decays at least as fast as a polynomial times exp(-slow * cutoff).
    def mean_integrand(x):
        f = weight * mp.exp(-slow * x) + (1 - weight) * mp.exp(-fast * x)
        cost = (-weight * mp.expm1(-slow * x) / slow**2
                - (1 - weight) * mp.expm1(-fast * x) / fast**2)
        return 2 * mp.exp(-2 * x) * cost / f

    direct = mp.quad(mean_integrand, [0, 1, 6, mp.inf])
    nodes, weights = leggauss(128)
    unit = (nodes + 1) / 2
    unit_weights = weights / 2
    cutoff = 100.0
    x = cutoff * unit[:, None]
    y = x * unit[None, :]
    f_x, f_y = success(x), success(y)
    difference = np.sqrt(2) * (np.exp(-x) / f_x - np.exp(-y) / f_y)
    square_gap = np.sum(unit_weights[:, None] * unit_weights[None, :]
                        * cutoff * x * y * f_x * f_y * difference**2)
    print(f"  mean time for the two-rate competitor: {float(direct):.10f}")
    assert_close("integrated square = excess mean time", square_gap, float(direct - 1), 5e-10)

    # Also test an atomic clock using the Brownian survival function directly.
    x, duration = mp.mpf("1.7"), mp.mpf("0.65")
    time_cost = mp.quad(lambda t: mp.erf(x / mp.sqrt(4*t)), [0, duration])
    kernel_cost = mp.quad(lambda y: min(x, y) * mp.erfc(y / mp.sqrt(4 * duration)),
                          [0, x, mp.inf])
    assert_close("fixed-time clock, temporal vs spatial cost", time_cost, kernel_cost, 1e-12)


def line_check():
    """Integrate exponential-clock success and cycle duration over the rate law."""
    print("2. Line: integrate over the independently redrawn rate, ell=D=1")
    shape = mp.mpf("1.5")
    for z in (mp.mpf("0.5"), mp.phi, mp.mpf(2), mp.mpf(10), mp.mpf(100)):
        # lambda=v^2 removes the integrable square-root singularity in the cost.
        def density(v):
            return 2 * v ** (2 * shape - 1) * mp.exp(-v**2) / mp.gamma(shape)

        f = mp.quad(lambda v: density(v) * mp.exp(-v**2 * z), [0, 1, mp.inf])
        cost = mp.quad(lambda v: density(v) * -mp.expm1(-v**2 * z) / v**4,
                       [0, 1, mp.inf])
        assert_close(f"x/ell={float(z):.5g}, D M / x^2", cost / (f * z**2),
                     robust_ratio(z), 1e-12)


def finite_window_check():
    print("3. Logarithmic distance window")
    lower, upper = mp.mpf(2), mp.mpf(160)
    # Evaluate integral of the squared tail of x^(-3/2), including x<lower.
    tail = lambda x: 2 * (1 / mp.sqrt(max(x, lower)) - 1 / mp.sqrt(upper))
    value = mp.quad(lambda x: tail(x)**2, [0, lower, upper]) / mp.log(upper / lower)
    prediction = 4 - 8 * (1 - mp.sqrt(lower / upper)) / mp.log(upper / lower)
    assert_close("lower bound for logarithmic average, U/L=80", value, prediction, 1e-12)


def radial_check():
    """Integrate the fixed-rate Bessel response, before using the spatial kernel."""
    print("4. Absorbing disk and sphere: numerical Poisson-rate averaging")
    radius, distance, diffusivity = map(mp.mpf, ("1.3", "2.6", "0.8"))
    rho = distance / radius
    for dim, power in ((2, mp.mpf("3.5")), (3, mp.mpf("4.5"))):
        order = mp.mpf(dim) / 2 - 1
        exponent = power - order
        # Work with z=a*lambda. The sampler density on z has no units.
        norm = (2 ** (exponent - 2) * mp.gamma(power / 2)
                * mp.gamma((power - dim + 2) / 2))

        def weighted_success(z):
            return z ** (exponent - 1) * rho ** (-order) * mp.besselk(order, rho*z) / norm

        def weighted_cost(z):
            diff = mp.besselk(order, z) - rho ** (-order) * mp.besselk(order, rho*z)
            return radius**2 / diffusivity * z ** (exponent - 3) * diff / norm

        mesh = [0, 1, 6, mp.inf]
        success = mp.quad(weighted_success, mesh)
        cost = mp.quad(weighted_cost, mesh)
        assert_close(f"d={dim}, pure power success", success, rho ** (-power), 1e-12)
        expected_cost = (radius**2 * (1 - rho ** (2-power))
                         / (diffusivity * (power-dim) * (power-2)))
        assert_close(f"d={dim}, pure power cycle duration", cost, expected_cost, 1e-12)

    # v^2=b*(k-2) is unit-rate gamma. Keep the physical radius and D above.
    for u, b in ((mp.mpf(2), 1), (mp.mpf(8), 1), (mp.mpf("3.4"), mp.mpf("1.7"))):
        density = lambda v: 2 * v**2 * mp.exp(-v**2) / mp.gamma(mp.mpf("1.5"))
        success = mp.quad(lambda v: density(v) * mp.exp(-(2 + v**2/b) * u),
                          [0, 1, mp.inf])
        cost = (radius**2 / diffusivity) * b**2 * mp.quad(
            lambda v: density(v) * -mp.expm1(-u * v**2/b) / v**4, [0, 1, mp.inf])
        scaled_time = diffusivity * cost / (success * (radius * mp.exp(u) * u)**2)
        assert_close(f"disk, log(r/a)={u}, b={b}, D M / (r log(r/a))^2",
                     scaled_time, robust_ratio(u/b), 1e-12)

    # d=3, beta=2, a=D=1. The mean reset time gives the far-distance coefficient.
    mean_clock = mp.quad(lambda v: mp.exp(-v) / (1 + v), [0, 1, mp.inf])
    assert_close("sphere, logarithmic envelope coefficient", mean_clock,
                 mp.e * mp.e1(1), 1e-12)


def heavy_tail_check():
    """A Pareto interval with infinite mean, independent of a point-target hitting time."""
    print("5. Infinite mean reset interval: Pareto survival exponent 3/4")
    x, diffusivity, t0 = map(mp.mpf, ("1.7", "0.8", "1.2"))
    alpha = mp.mpf("0.75")
    length = mp.sqrt(4 * diffusivity * t0)

    def success(y):
        c = (y / length)**2
        if c == 0:
            return mp.mpf(1)
        return mp.erfc(mp.sqrt(c)) + mp.gammainc(alpha + mp.mpf("0.5"), 0, c) / (
            mp.sqrt(mp.pi) * c**alpha)

    # Integrate the survival of min(H,tau) directly, using t=t0/v^4 in its tail.
    cost = mp.quad(lambda t: mp.erf(x / mp.sqrt(4 * diffusivity * t)), [0, t0])
    cost += 4*t0 * mp.quad(lambda v: mp.erf((x/length)*v**2) / v**2, [0, 1])
    # Integrate the spatial kernel against the success profile. Use y=x/v^2
    # in the far field to resolve its y^(-3/2) decay.
    kernel_cost = mp.quad(lambda y: y * success(y), [0, x])
    kernel_cost += 2*x**2 * mp.quad(lambda v: success(x/v**2) / v**3, [0, 1])
    assert_close("Pareto cycle duration, time vs spatial integral", cost,
                 kernel_cost / diffusivity, 1e-12)


def transient_boundary_check():
    """Check the boundary at infinity against the explicit 3D fixed-time hitting law."""
    print("6. Fixed-time 3D boundary check, a=D=t=1, r=2")
    r = mp.mpf(2)
    time_cost = mp.quad(lambda t: 1 - mp.erfc((r-1) / (2*mp.sqrt(t))) / r, [0, 1])

    def radial_integrand(y):
        # y^2 * F_1(y) = y * erfc((y-1)/2).
        return (1 - 1/min(r, y)) * y * mp.erfc((y-1)/2)

    mesh = [1, r, mp.inf]
    cost = mp.quad(radial_integrand, mesh)
    killed_cost = mp.quad(lambda y: radial_integrand(y) / max(r, y), mesh)
    assert_close("radial cost vs time-domain hitting law", cost, time_cost, 1e-12)
    assert_close("cost missed by the minimal killed Green kernel", time_cost - killed_cost,
                 mp.mpf("0.5"), 1e-12)


def gaussian_prior_check():
    """Check the general lower bound and Pinsky's periodic-clock benchmark."""
    print("7. Half-normal target, D=sigma=1")
    root_density_at_zero = (2/mp.pi)**mp.mpf("0.25")
    lower = mp.quad(lambda z: (root_density_at_zero * mp.sqrt(mp.pi) * mp.erfc(z/2))**2,
                    [0, 1, mp.inf])
    assert_close("lower bound before the strict gap", lower, 4*(mp.sqrt(2)-1), 1e-12)
    duration = mp.mpf("1.41")

    def weighted_time(x):
        z = x / (2*mp.sqrt(duration))
        f = mp.erfc(z)
        # Closed antiderivative of the Brownian survival on [0,duration].
        cost = duration - (duration + x**2/2)*f + x*mp.sqrt(duration/mp.pi)*mp.exp(-z**2)
        return mp.sqrt(2/mp.pi) * mp.exp(-x**2/2) * cost / f

    mean = mp.quad(weighted_time, [0, 1, 4, 12, mp.inf])
    print(f"  mean time at the specified period: {float(mean):.12f}")
    # The published coefficient and period are rounded. Pinsky's generator
    # is (D_P/2)*Delta, so D_P=2D; his period 2.82 maps to 1.41 here.
    assert_close("periodic benchmark in Pinsky's units (published to 2 decimals)",
                 2*mean, mp.mpf("3.35"), mp.mpf("0.005") / mp.mpf("3.35"))


def make_figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "axes.spines.top": False,
                         "axes.spines.right": False, "pdf.fonttype": 42})
    fig, (near, far) = plt.subplots(1, 2, figsize=(7.0, 2.75), layout="constrained")
    z = np.geomspace(0.35, 1e4, 600)
    phi = (1 + np.sqrt(5)) / 2
    near.semilogx(z, robust_ratio(z), color="#005f73", lw=2.1, label="Mixed clock")
    z_exp = np.geomspace(0.35, 6, 180)
    near.semilogx(z_exp, np.expm1(z_exp) / z_exp**2, color="#b34e27", lw=1.6,
                  ls="--", label="Single rate")
    near.axhline(4, color="#4d4d4d", lw=1, ls=":")
    near.plot(phi, 4, marker="o", color="#005f73", ms=4)
    near.annotate(r"$\varphi$", xy=(phi, 4), xytext=(2.4, 4.7),
                  arrowprops={"arrowstyle": "-", "color": "#555555", "lw": 0.6})
    near.set(xlim=(0.35, 1e4), ylim=(0.8, 8), xlabel=r"Target distance $x/\ell$",
             ylabel=r"Scaled time $D M(x)/x^2$", title="(a) One clock across distances")
    near.legend(frameon=False, loc="upper right", fontsize=8)

    k = np.linspace(1.06, 1.94, 450)
    far.plot(k, 1 / ((k - 1) * (2 - k)), lw=2.1, color="#005f73")
    far.axhline(4, color="#4d4d4d", lw=1, ls=":")
    far.plot(1.5, 4, marker="o", color="#005f73", ms=4)
    far.set(xlim=(1, 2), ylim=(3, 12), xlabel=r"Shape $k$ of the gamma mixture",
            ylabel="Far-distance coefficient", title="(b) Changing the tail of the clock")
    far.set_xticks([1, 1.25, 1.5, 1.75, 2])
    for axis in (near, far):
        axis.grid(axis="y", color="#d8d8d8", lw=0.5)
    folder = Path(__file__).resolve().parent / "paper"
    folder.mkdir(exist_ok=True)
    fig.savefig(folder / "distance_scaling.pdf", bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    print("  Wrote paper/distance_scaling.pdf")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", action="store_true", help="also regenerate the vector figure")
    args = parser.parse_args()
    mp.mp.dps = 30
    gap_check()
    line_check()
    finite_window_check()
    radial_check()
    heavy_tail_check()
    transient_boundary_check()
    gaussian_prior_check()
    if args.figure:
        make_figure()
    print("All numerical checks passed.")
