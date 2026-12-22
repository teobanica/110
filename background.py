"""Bound the speed relative to the constant-coupling law at one reference density."""

from body import R, box


def bounds(w, A, delta, b):
    y = delta * w**2
    v = y.exp() / w**4
    d = 1 - v
    s = 1 / (A * w)
    if not (y < 1 and d > R(".02")):
        raise ArithmeticError("Outside the monotone part", y, d)
    p = box(".5", "1.5")
    for _ in range(5):
        p = 1 / (1 + s * (b * v * (1 - 2 * s) * p / d).log())
    x = A * w**3 * d * (-y).exp() / ((1 - 2 * s) * p**2)
    r = s * p
    q = p - 2 * r
    j = 4 - 2 * y - 3 * d - 2 * s * d / (1 - 2 * s)
    J = j * (1 - r) + 2 * d * q
    M = d * q * (1 - r) / 2 - r * j
    ratio = (p / w * (1 - M / J)).sqrt()
    energy = (1 / w**2 + w**2) / 4 + x * r / 2
    return x, ratio, energy


def check_background():
    target = 50 * R.pi() * R(".207") ** 2
    delta = box(".046", ".048")
    b = box(".10", ".12")
    total = 0
    cover = None
    for i in range(26, 31):
        A = box(i, i + 1)
        if not (
            bounds(R("1.05"), A, delta, b)[0] < target
            and bounds(R("1.10"), A, delta, b)[0] > target
        ):
            raise ArithmeticError("Check endpoint signs")
        for j in range(128):
            w = (105 * 128 + 5 * box(j, j + 1)) / 12800
            x, ratio, energy = bounds(w, A, delta, b)
            if x < target or x > target:
                continue
            if not (energy < 1):
                raise ArithmeticError("Check energy", energy)
            cover = ratio if cover is None else cover.union(ratio)
            total += 1
    print("Background boxes retained", total, "ratio", cover.lower(), cover.upper())
    if not (cover > R(".978") and cover < R(".987")):
        raise ArithmeticError("Check ratio", cover)


if __name__ == "__main__":
    check_background()
