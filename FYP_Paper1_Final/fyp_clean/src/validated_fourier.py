"""Ball-arithmetic Fourier pricing and derivatives. See VALIDATED_THEORY.md.
R1,R2: Heston/Lewis. R21: Johansson (2018), python-flint/FLINT.
The returned Arb ball includes finite-integration AND analytic-tail error.
"""

from flint import arb, acb, ctx
from math import factorial
import time


def A(x):
    return x if isinstance(x, arb) else arb(x)


def tail_bound(a, K, T, r, model, U, orders=(0, 0)):
    if (
        len(a) != 2
        or len(orders) != 2
        or any(not isinstance(i, int) or i < 0 for i in orders)
    ):
        raise ValueError(
            "two parameters and nonnegative integer derivative orders required"
        )
    v, theta = map(A, a)
    K, T, r, U = map(A, (K, T, r, U))
    k, xi, rho = [A(model[n]) for n in ("k", "xi", "rho")]
    beta = k - rho * xi / 2
    gamma = xi * (1 - rho * rho).sqrt()
    if not (
        K > 0
        and r.is_finite()
        and v > 0
        and theta > 0
        and k > 0
        and xi > 0
        and abs(rho) < 1
        and beta > 0
        and T > 0
        and U > 0
    ):
        raise ValueError("tail assumptions not verified")
    aa = 2 * beta + xi / 2
    bb = (2 * abs(rho) + 1) * xi
    eps = (-gamma * U * T).exp()
    eta = 2 * eps / (1 - eps)
    alpha = ((k * theta * T + v) * gamma - v * eta * bb) / (xi * xi)
    if not alpha > 0:
        return arb("inf")
    exponent = (
        r * T / 2
        + (k * theta * T + v) * beta / (xi * xi)
        + 2 * k * theta / (xi * xi) * (2 / (1 - eps)).log()
        + v * eta * aa / (xi * xi)
    )
    # Bounds for powers of D and C/theta used in parameter derivatives.
    d0 = aa * (1 + eps) / (1 - eps) / (xi * xi)
    d1 = bb * (1 + eps) / (1 - eps) / (xi * xi)
    lower = 2 * gamma / (aa / U + bb)
    logbound = abs(lower.log()) + arb(2).log() - (1 - eps).log() + arb.pi()
    c0 = k / (xi * xi) * (aa * T + 2 * logbound)
    c1 = k / (xi * xi) * bb * T
    poly = [arb(1)]
    for p, q, count in [(d0, d1, orders[0]), (c0, c1, orders[1])]:
        for _ in range(count):
            nxt = [arb(0)] * (len(poly) + 1)
            for i, z in enumerate(poly):
                nxt[i] += z * p
                nxt[i + 1] += z * q
            poly = nxt
    total = arb(0)
    for m, coef in enumerate(poly):
        moment = sum(
            (arb(factorial(m)) / factorial(j)) * U**j / alpha ** (m - j + 1)
            for j in range(m + 1)
        )
        total += coef * moment
    pref = (100 * K).sqrt() * (-r * T).exp() / arb.pi()
    return (pref * (exponent - alpha * U).exp() * total / (U * U)).upper()


def price_ball(
    a,
    K,
    T,
    r,
    model,
    orders=(0, 0),
    tol="1e-11",
    U=None,
    eval_limit=20000,
    integration_tol=None,
):
    v, theta = map(A, a)
    K, T, r = map(A, (K, T, r))
    k, xi, rho = [A(model[n]) for n in ("k", "xi", "rho")]
    target = A(tol)
    if not target.is_finite() or not target > 0:
        raise ValueError("positive finite tolerance required")
    if integration_tol is not None and not A(integration_tol) > 0:
        raise ValueError("positive integration tolerance required")
    cutoff = 128 if U is None else U
    while True:
        tail = tail_bound((v, theta), K, T, r, model, cutoff, orders)
        if tail.is_finite() and tail < target / 10:
            break
        if U is not None:
            raise ValueError("supplied cutoff too small for requested tail")
        cutoff *= 2
        if cutoff > 32768:
            raise RuntimeError("tail budget exhausted")
    logsk = (arb(100) / K).log()
    imag = acb(0, 1)

    def integrand(u, analytic):
        z = u - imag / 2
        b = k - rho * xi * imag * z
        d = (b * b + xi * xi * (z * z + imag * z)).sqrt(analytic=analytic)
        g = (b - d) / (b + d)
        ed = (-d * T).exp()
        cc = (
            k
            / (xi * xi)
            * (
                (b - d) * T
                - 2
                * ((1 - g * ed).log(analytic=analytic) - (1 - g).log(analytic=analytic))
            )
        )
        dd = (b - d) / (xi * xi) * (1 - ed) / (1 - g * ed)
        phi = (imag * z * r * T + cc * theta + dd * v).exp()
        return (
            (imag * u * logsk).exp()
            * phi
            * dd ** orders[0]
            * cc ** orders[1]
            / (u * u + arb(1) / 4)
        )

    # Explicit subintervals reduce the initial analyticity rectangle.
    points = [x for x in [0, 1, 4, 16, 64] if x < cutoff]
    if cutoff <= 64:
        points.append(cutoff)
    while points[-1] < cutoff:
        points.append(min(cutoff, points[-1] * 2))
    integral = acb(0)
    for left, right in zip(points[:-1], points[1:]):
        itol = target / 1000 if integration_tol is None else A(integration_tol)
        integral += acb.integral(
            integrand,
            left,
            right,
            abs_tol=itol,
            rel_tol=itol,
            eval_limit=eval_limit,
            depth_limit=30,
        )
    if not integral.is_finite():
        raise RuntimeError("finite integration did not produce a finite enclosure")
    value = -(100 * K).sqrt() * (-r * T).exp() / arb.pi() * integral.real
    if orders == (0, 0):
        value += K * (-r * T).exp()
    value += arb(0, tail)
    return value, {
        "cutoff": cutoff,
        "tail_upper": str(tail),
        "radius": str(value.rad()),
    }


if __name__ == "__main__":
    ctx.dps = 35
    t = time.perf_counter()
    for T in [0.01, 0.5, 1.5]:
        b, meta = price_ball([0.04, 0.04], 100, T, 0.02, dict(k=2.0, xi=0.3, rho=-0.7))
        print(T, b, meta, flush=True)
    print("seconds", time.perf_counter() - t)
