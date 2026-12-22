"""Illustrative values by direct differentiation. These are not interval bounds."""

from mpmath import mp

mp.dps = 35
lz = mp.mpf(".207")
delta = (mp.pi * lz / 3) ** 2
b = mp.mpf(".905") / (mp.pi * mp.e)
w0 = mp.findroot(lambda w: 4 * mp.log(w) - delta * w * w, 1)


def example(a):
    A = mp.sqrt(2 * mp.pi) * lz / (a * mp.mpf(".00005291772109"))

    def state(w):
        y = delta * w**2
        g = (1 / w**2 + (1 - mp.exp(-y)) / delta) / 4
        R = (w * mp.exp(-y) - w ** (-3)) / (A - 2 / w)
        L = mp.lambertw(b * mp.exp(A * w) / (w * w * R))
        mu = R * L
        return mp.log(mu * L), g + mu, mu

    def u(w):
        return state(w)[0]

    def M(w):
        return state(w)[1]

    def logc(w):
        return mp.log(mp.diff(M, w) / mp.diff(u, w)) / 2

    def slope(w):
        return mp.diff(logc, w) / mp.diff(u, w)

    def curvature(w):
        return mp.diff(slope, w) / mp.diff(u, w)

    w = mp.findroot(curvature, (w0 + mp.mpf(".0004"), w0 + mp.mpf(".0018")))
    print(
        "a/a0, A, w, mu, density per square micron, slope of curvature in log density"
    )
    print(
        a,
        *[
            mp.nstr(t, 10)
            for t in (
                A,
                w,
                state(w)[2],
                mp.exp(u(w)) / (4 * mp.pi * lz**2),
                mp.diff(curvature, w) / mp.diff(u, w),
            )
        ],
    )

    target = 4 * mp.pi * lz**2 * mp.mpf("12.5")
    bg = mp.findroot(lambda W: u(W) - mp.log(target), (mp.mpf("1.03"), mp.mpf("1.11")))
    ratio = mp.exp(logc(bg)) * mp.sqrt(A / target)
    print("At n = 12.5 per square micron: w, u, c/c_mf, slope, curvature")
    print(
        *[mp.nstr(t, 10) for t in (bg, state(bg)[2], ratio, slope(bg), curvature(bg))]
    )


    # Numerics for the comparisons in Sections 8 and 9.
    x1 = mp.exp(u(w))
    g = (3 / w0**4 + (1 - 2*delta*w0**2) * mp.exp(-delta*w0**2)) / 2
    leading = 4*w0*g / (3*A)
    shift = -8*mp.mpf("1.0005") / (mp.pi * (A*w0)**2)
    print("n1/nb (%)", mp.nstr(100*x1/target, 8))
    print("x1, leading x1, relative error (%), leading Mora-Castin shift (%)")
    print(*[mp.nstr(t, 9) for t in (x1, leading, 100*(leading/x1-1), 100*shift)])

    # Equilibrium temperature scales only. Lengths in meters, densities in m^-2.
    h = mp.mpf("6.62607015e-34")
    kb = mp.mpf("1.380649e-23")
    mass = mp.mpf("132.905451961") * mp.mpf("1.66053906660e-27")
    coupling = 4*mp.pi/A
    n1 = x1 / (4*mp.pi*(lz*mp.mpf("1e-6"))**2)
    per_density = h**2 * mp.mpf("1e9") / (2*mp.pi*mass*kb * mp.log(380/coupling))
    quantum = h*1800*mp.mpf("1e9") / kb
    print("g_tilde, BKT estimates at n1 and background (nK), mu1/kB (nK)")
    print(*[mp.nstr(t, 8) for t in (
        coupling, per_density*n1, per_density*mp.mpf("12.5e12"), quantum*state(w)[2]
    )])
    print("Jump bound using x=0.120 and 1.8 kHz (nK)", mp.nstr(quantum*mp.mpf(".120")/8, 8))


if __name__ == "__main__":
    print("delta, b, w0", delta, b, w0)
    for a in (328, 348, 368):
        example(a)
