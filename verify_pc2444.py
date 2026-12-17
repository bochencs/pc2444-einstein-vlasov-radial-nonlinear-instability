"""Exact reductions, numerical diagnostics and Lean verification for PC-2444."""

import os
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ROOT = Path(__file__).resolve().parent

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import sympy as s

d, exp, pi = s.diff, s.exp, s.pi
t, r, th, ph = s.symbols("t r theta phi", positive=True)
mu, la = [s.Function(k)(t, r) for k in ("mu", "lambda")]
A = exp(mu - la)
w, L = s.symbols("w L", real=True)
e = s.sqrt(1 + w**2 + L / r**2)
rho, p, pt, j = s.symbols("rho p pt j")
a, m1, lr_sym, lt, mt, g0 = s.symbols("a mu_r lambda_r lambda_t mu_t mu0_r")
ar = a * (m1 - lr_sym)
beta = w / e
rdot = a * beta
wdot = a * L / (r**3 * e) - lt * w - a * m1 * e
exact_names = set()


def check(name, lhs, rhs=0):
    if name in exact_names:
        raise ValueError(f"Duplicate check {name}")
    gap = s.cancel(lhs - rhs)
    if gap != 0:
        gap = s.simplify(gap)
    if gap != 0:
        raise AssertionError((name, gap))
    exact_names.add(name)
    print("EXACT", name)


def einstein_and_geodesics():
    # Derive (1) in an orthonormal frame, starting with the coordinate metric.
    x = (t, r, th, ph)
    g = s.diag(-exp(2 * mu), exp(2 * la), r**2, r**2 * s.sin(th) ** 2)
    I = range(4)
    C = {
        (i, k, l): (d(g[i, l], x[k]) + d(g[i, k], x[l]) - d(g[k, l], x[i])) / (2 * g[i, i])
        for i in I
        for k in I
        for l in I
    }

    def ric(i, k):
        return s.simplify(
            sum(
                d(C[l, i, k], x[l])
                - d(C[l, i, l], x[k])
                + sum(C[l, l, h] * C[h, i, k] - C[l, k, h] * C[h, i, l] for h in I)
                for l in I
            )
        )

    rr = [ric(i, i) for i in I]
    scalar = sum(rr[i] / g[i, i] for i in I)
    G00, G11 = [-rr[0] / g[0, 0] + scalar / 2, rr[1] / g[1, 1] - scalar / 2]
    G01 = ric(0, 1) * exp(-mu - la)
    M = r * (1 - exp(-2 * la)) / 2
    check("(1) G_hat00 = 2 m_r/r^2", G00, 2 * d(M, r) / r**2)
    check(
        "(1) G_hat11 = 8 pi p",
        G11.subs(d(mu, r), exp(2 * la) * (M / r**2 + 4 * pi * r * p)),
        8 * pi * p,
    )
    check(
        "(1) G_hat01 = -8 pi j", G01.subs(d(la, t), -4 * pi * r * A * exp(2 * la) * j), -8 * pi * j
    )
    check(
        "mass evolution",
        d(M, t).subs(d(la, t), -4 * pi * r * A * exp(2 * la) * j),
        -4 * pi * r**2 * A * j,
    )
    # By rotation choose an equatorial orbit. w = exp(lambda) p^r.
    P = [e * exp(-mu), w * exp(-la), 0, s.sqrt(L) / r**2]
    check("unit mass shell", sum(g[i, i] * P[i] ** 2 for i in I).subs(th, pi / 2), -1)

    def dp(i):
        return -sum(C[i, k, l] * P[k] * P[l] for k in I for l in I).subs(th, pi / 2) / P[0]

    dr = P[1] / P[0]
    check("geodesic dr/dt", dr, A * beta)
    check("geodesic angular momentum", 2 * r * dr * P[3] + r**2 * dp(3))
    check(
        "geodesic dw/dt",
        w * (d(la, t) + d(la, r) * dr) + exp(la) * dp(1),
        wdot.subs({a: A, lt: d(la, t), m1: d(mu, r)}),
    )


def cartesian():
    # The Cartesian phase vector has three position and three velocity components.
    x = s.Matrix(s.symbols("x1:4", real=True))
    v = s.Matrix(s.symbols("v1:4", real=True))
    R = s.sqrt(x.dot(x))
    n = x / R
    W = n.dot(v)
    E = s.sqrt(1 + v.dot(v))
    angular = x.cross(v)
    H = angular.dot(angular)

    def grad(f, X):
        return s.Matrix([d(f, i) for i in X])

    def div(F, X):
        return sum(d(f, i) for f, i in zip(F, X))

    U = a * v / E
    F = -(lt * W + a * m1 * E) * n

    def flow(h):
        return grad(h, x).dot(U) + grad(h, v).dot(F)

    # No axis restriction. For radial coefficients the chain rule adds a' n.
    check("6D Cartesian radial velocity", flow(R), a * W / E)
    check("6D Cartesian angular momentum squared", flow(H))
    check(
        "6D Cartesian radial force incl. rotation of n",
        flow(W),
        -lt * W - a * m1 * E + a * H / (E * R**3),
    )
    check("6D Cartesian de/dt", flow(E), -lt * W**2 / E - a * m1 * W)
    check(
        "6D Cartesian instantaneous log energy",
        mt + m1 * flow(R) + flow(E) / E,
        mt - lt * (W / E) ** 2,
    )
    check(
        "6D Cartesian (3) frozen log energy",
        -g0 * flow(R) - flow(E) / E,
        a * W / E * (m1 - g0) + lt * (W / E) ** 2,
    )
    divx = div(U, x) + ar * n.dot(v) / E
    divv = div(F, v)
    check("6D Cartesian div_x B", divx, ar * W / E)
    check("6D Cartesian div_v B", divv, -lt - a * m1 * W / E)
    check("6D Cartesian div_(x,v) B", divx + divv, -lt - a * lr_sym * W / E)
    check("6D Cartesian transported volume", lt + a * lr_sym * W / E + divx + divv)
    check(
        "6D Cartesian transverse pressure kernel",
        v.dot(grad(W, x)) / E,
        (v.dot(v) - W**2) / (R * E),
    )
    pr, ptr = s.symbols("p_r pT_r")
    stress = pt * s.eye(3) + (p - pt) * n * n.T
    ds = ptr * s.eye(3) + (pr - ptr) * n * n.T
    divS = s.Matrix([div(stress.row(i), x) for i in range(3)]) + ds * n
    check("6D Cartesian stress projection", n.dot(divS), pr + 2 * (p - pt) / R)
    check("6D Cartesian pressure flux divergence", div(p * n, x) + pr * n.dot(n), pr + 2 * p / R)
    check(
        "6D Cartesian force moment after velocity IBP",
        -div(W * F, v),
        2 * lt * W + a * m1 * (E + W**2 / E),
    )
    # Bound absolute inner flux for arbitrary compact test by its supremum.
    eps, v_max, test_max, a_max = s.symbols("eps V C A", positive=True)
    flux = 4 * pi * eps**2 * (4 * pi * v_max**3 / 3) * test_max * a_max
    check("zero inner surface term at x=0", s.limit(flux, eps, 0, dir="+"))
    # Static test in (17), exponentials represented by their logarithmic derivatives.
    zeta, zr = s.symbols("zeta zeta_r")
    check(
        "6D Cartesian free weak energy test",
        (flow(E) * zeta + E * flow(R) * (zr - lr_sym * zeta)).subs(lt, 0),
        a * W * (zr - (lr_sym + m1) * zeta),
    )


def radial():
    def transport(h):
        return rdot * d(h, r) + wdot * d(h, w)

    check("3D spherical de/dt", transport(e), -e * (lt * beta**2 + a * m1 * beta))
    check(
        "3D spherical instantaneous log energy",
        mt + m1 * rdot + transport(e) / e,
        mt - lt * beta**2,
    )
    check("3D spherical (3)", -g0 * rdot - transport(e) / e, rdot * (m1 - g0) + lt * beta**2)
    check("3D spherical phase divergence", d(rdot, r) + ar * beta + d(wdot, w), -lt - a * lr_sym * beta)
    # dv = 2 pi v_perp dv_perp dw = pi/r^2 dL dw.
    vp = s.symbols("v_perp", positive=True)
    check("phase Jacobian", 4 * pi * r**2 * 2 * pi * vp / d(r**2 * vp**2, vp), 4 * pi**2)
    # j_t + a p_r after w-IBP, including differentiation of pi/r^2 at fixed (w,L).
    P, PT = w**2 / e, L / (2 * r**2 * e)
    kernel = d(w * wdot, w) + a * r**2 * d(P / r**2, r)
    check(
        "3D spherical (12) moment integrand",
        kernel,
        -2 * lt * w - a * m1 * (e + P) - 2 * a * (P - PT) / r,
    )
    check(
        "3D spherical free energy moment",
        (d(e * wdot, w) - 2 * a * w / r).subs(lt, 0),
        -a * (2 / r + 2 * m1) * w,
    )
    c = s.Symbol("c")
    check("isotropic pressure", s.integrate((3 * c**2 - 1) / 2, (c, -1, 1)))
    speed = s.symbols("speed", positive=True)
    check(
        "velocity change to log energy",
        4 * pi * speed**2 / d(s.log(1 + speed**2) / 2, speed),
        4 * pi * speed * (1 + speed**2),
    )
    check("cutoff integration by parts", d(w * e, w), e + P)
    check(
        "beta derivative",
        transport(beta),
        a * (L / r**2) / (r * e**2) - (lt * beta + a * m1) * (1 - beta**2),
    )
    chi = s.Function("cutoff")(r)
    lag = s.Function("lag")(t, r)

    def path(z):
        return d(z, t) + transport(z)

    coeff = 4 * pi * chi * r * exp(2 * lag)
    check(
        "path prefactor derivative",
        path(coeff * beta),
        coeff * (transport(beta) + 2 * beta * path(lag))
        + 4 * pi * exp(2 * lag) * beta * rdot * (chi + r * d(chi, r)),
    )


def fields_and_flux():
    m, m0, p0, pt0, rho0, a0, pr, b = s.symbols("m m0 p0 pt0 rho0 a0 pr b")
    k = 4 * pi * r
    red, red0 = r / (r - 2 * m), r / (r - 2 * m0)
    gr, gs = red * (m / r**2 + k * p), red0 * (m0 / r**2 + k * p0)
    lr = red * (k * rho - m / r**2)
    check(
        "constraint lambda_r",
        s.diff(s.log(red) / 2, r) + s.diff(s.log(red) / 2, m) * k * r * rho,
        lr,
    )
    check("field gradient sum", gr + lr, k * red * (rho + p))
    dm = (1 + 2 * r * gs) * (m - m0) / r**2
    check("(5) exact lapse", gr - gs, red * (dm + k * (p - p0)))
    actual = a * b * (gr - gs) - k * a * red * j * b**2
    check("(5) exact b", actual, a * red * b * (dm + k * (p - p0 - b * j)))
    # Differentiate the exact nonlinear expression also allowing variation of a.
    h, da, M, P, J = s.symbols("h da M P J")
    pert = actual.subs({a: a0 + h * da, m: m0 + h * M, p: p0 + h * P, j: h * J})
    check(
        "linear source",
        d(pert, h).subs(h, 0),
        a0 * red0 * b * ((1 + 2 * r * gs) * M / r**2 + k * (P - b * J)),
    )

    def rhs(A, U, D, Q, Q_T, F, J):
        return -2 * F * J - A * U * (D + Q) - 2 * A * (Q - Q_T) / r

    p0r = rhs(a0, g0, rho0, p0, pt0, 0, 0) / a0
    jt = rhs(a, m1, rho, p, pt, lt, j) - a * pr
    ph, rh, th = p - p0, rho - rho0, pt - pt0
    source = (
        ar * ph
        - 2 * lt * j
        - a * m1 * (rh + ph)
        - a * (m1 - g0) * (rho0 + p0)
        - 2 * a * (ph - th) / r
    )
    check("(12) subtraction without imposing isotropy", jt + a * (pr - p0r) + ar * ph, source)
    check("(12) isotropic background", p0r.subs(pt0, p0), -g0 * (rho0 + p0))
    # Leibniz rule with a finite outer limit beyond the common support.
    R = s.Function("r_traj")(t)
    y, upper = s.symbols("y upper", positive=True)
    current = s.Function("j")(t, y)
    flux = s.Function("ap_h")(t, y)
    gf = s.Function("source")(t, y)
    moving = d(s.Integral(current, (y, R, upper)), t)
    check(
        "Leibniz lower-end sign",
        moving,
        s.Integral(d(current, t), (y, R, upper)) - d(R, t) * current.subs(y, R),
    )
    change = s.integrate(-d(flux, y), (y, R, upper)) + s.Integral(gf, (y, R, upper)) - a * b * j
    G = s.Symbol("G")
    dJ = change.subs(
        {flux.subs(y, upper): 0, flux.subs(y, R): a * ph, s.Integral(gf, (y, R, upper)): G}
    )
    check("(13) moving boundary", dJ, a * (ph - b * j) + G)
    check("relative moment kernel", w**2 / e - b * w, w * (w / e - b))
    check("path pressure cancellation", actual, a * red * b * dm + k * red * b * (dJ - G))
    # Leading part of g_f in (14), including all coefficient variations.
    da1, dl, D, PT, ar0 = s.symbols("da1 dl D PT ar0")
    dmu = red0 * ((1 + 2 * r * g0) * M / r**2 + k * P)
    trial = source.subs({ar: ar0 + h * da1}, simultaneous=True).subs(
        {
            p: p0 + h * P,
            pt: pt0 + h * PT,
            rho: rho0 + h * D,
            j: h * J,
            a: a0 + h * da,
            m1: g0 + h * dmu,
            lt: h * dl,
        }
    )
    # Each independent increment multiplies the corresponding entry of the table.
    c0 = red0 * (rho0 + p0)
    linear = (
        -a0 * g0 * D
        + (ar0 - a0 * g0 - 2 * a0 / r - k * a0 * c0) * P
        + 2 * a0 * PT / r
        - a0 * c0 * (1 + 2 * r * g0) * M / r**2
    )
    check("(14) linear integrated source coefficients", d(trial, h).subs(h, 0), linear)


def weak_and_spectrum():
    # For the IBP check use six arbitrary components and their independent jets.
    x = s.symbols("x:6")
    u, psi = [s.Function(v)(*x) for v in ("u", "psi")]
    db = [s.Function(f"b{i}")(*x) for i in range(6)]
    check(
        "(9) transport IBP sign",
        sum(-b * psi * d(u, y) + d(u * b * psi, y) for y, b in zip(x, db)),
        u * sum(b * d(psi, y) + psi * d(b, y) for y, b in zip(x, db)),
    )
    H, Q, Z, Y, N, test = s.symbols("H q exp_mu exp_lambda N test", positive=True)
    E = Z * e
    # Fixed-star flow. dE/ds vanishes and d(exp(lambda_*))/ds cancels the
    # ordinary phase volume divergence in the change of variables.
    slow = (g0 * rdot + (rdot * d(e, r) + wdot * d(e, w)) / e).subs({m1: g0, lt: 0})
    check("static pullback weight", slow + lr_sym * rdot - a * lr_sym * beta)
    af = s.Symbol("a_static")
    free_diff = (rdot - af * beta) * (g0 + d(e, r) / e) + (
        wdot - wdot.subs({a: af, lt: 0, m1: g0})
    ) * d(e, w) / e
    check(
        "exact action of transport difference on f_*",
        -E * Q * free_diff,
        E * Q * (rdot * (m1 - g0) + lt * beta**2),
    )
    check("weak residual weight in (8)", (-E * Q * N) * test * Y / Q, -E * Y * N * test)
    check("moment dual weight (11)", H * Q / Y * test * Y / Q, H * test)
    check("observation quadratic density", Y * (-E * Q * H) ** 2 / Q, Y * E * H * (E * Q * H))
    M, P, J, P2, J2 = s.symbols("M P J P2 J2")
    k = 4 * pi * r
    cp = -k * Q * Z**2 * Y * (w * P - w**2 / e * J)
    dm = -Q * Z**2 * Y * w * (1 + 2 * r * m1) * M / r**2
    check(
        "K = C_p + D_m",
        -E * Q * Z / Y * Y**2 * beta * ((1 + 2 * r * m1) * M / r**2 + k * (P - beta * J)),
        cp + dm,
    )
    # Compare with the left-hand source in the weak equation of Section 1.
    ell = Y**2 * M / r
    left_source = (-Q) * (
        4 * pi * r * Z**2 * Y * (w**2 / e * J - w * P) - Z**2 / Y * (2 * m1 + 1 / r) * ell * w
    )
    check("weak source + K", left_source + cp + dm)

    def pair(p1, j1, p2, j2):
        return -k * Z**2 * Y**2 * (p1 * j2 - j1 * p2)

    check("C_p skew pairing", pair(P, J, P2, J2) + pair(P2, J2, P, J))
    check(
        "C_p energy integrand even part", e * (cp + cp.subs(w, -w)) / 2, k * Q * Z**2 * Y * w**2 * J
    )
    jr = s.symbols("j_r")
    free = -Z / Y * (jr + (2 / r + 2 * m1) * J)
    added = k * Z**2 * Y * J * (rho + p) / Z
    target = -4 * pi * r**2 * Z / Y * (jr + (2 / r + m1 - lr_sym) * J)
    check(
        "(17) radial flux derivative",
        (4 * pi * r**2 * (free + added) - target).subs(lr_sym, k * Y**2 * (rho + p) - m1),
    )
    sym = dm.subs(M, -4 * pi * r**2 * Z / Y * J)
    check("D_m B formula", sym, 4 * pi * Q * Z**3 * w * (1 + 2 * r * m1) * J)
    val = s.cancel(sym * Y / (Q * w)) * J2
    check("D_m B Hermitian kernel (J2 conjugated)", val, val.xreplace({J: J2, J2: J}))
    # B^2 contributes -(Bg,Bh) for a skew B. Check the weighted identity
    # algebraically with noncommuting adjoints written as B^* W = -W B.
    B, W, Bs = [s.MatrixSymbol(v, 4, 4) for v in ("B", "W", "Bs")]
    if (Bs * Bs * W - W * B * B).expand() != (
        Bs * (Bs * W + W * B) - (Bs * W + W * B) * B
    ).expand():
        raise ArithmeticError("skew square")
    print("MATRIX B^2 symmetry from the noncommutative skew relation")
    omega, go, yo = s.symbols("omega go yo")
    check(
        "Jordan obstruction", omega * (omega * yo + go) + omega * go - omega**2 * yo, 2 * omega * go
    )
    # Lapse correction in the modal equation, with omega denoting the growth rate.
    du, dl, ur = s.symbols("delta_mu delta_lambda delta_mu_r")
    check(
        "mode correction",
        -E * Q * (rdot * ur + omega * dl * beta**2) + E * Q * (omega * du + rdot * ur),
        omega * E * Q * (du - dl * beta**2),
    )


def scalar_checks():
    P, J, u = [s.Function(n)(t) for n in ("P", "J", "u")]
    H, G = s.symbols("H G")
    check("path IBP", d(u - P * J, t).subs(d(u, t), H + P * (d(J, t) - G)), H - P * G - d(P, t) * J)
    alpha, gap = s.symbols("alpha gap", positive=True)
    check(
        "Gronwall constant",
        1 + alpha * s.integrate(exp(-gap * t), (t, 0, s.oo)),
        (alpha + gap) / gap,
    )
    q, L, A, C, D, S = s.symbols("q width amp C D S", positive=True)
    check("growth at largest cone error", q * A - q / (8 * L) * L * A, 7 * q * A / 8)
    check("cone upper constant", L * q * A / 4 + (q / 8 + q / 8) * L * A, L * q * A / 2)
    check(
        "observation absorption",
        S**2 - L**2 * C * S * (D + S / (2 * C * L**2)),
        S * (S - 2 * C * L**2 * D) / 2,
    )


def numerical():
    # Direct velocity quadrature of the Cartesian PDE at a time slice.
    # f=(1-|v|^2)^3_+ exp(-|x|^2)(1+0.2 x.v+0.4(x.v)^2).
    # Velocity support and x-axis rotation reduce the 3D integral exactly to two variables.
    nodes, wt = np.polynomial.legendre.leggauss(54)
    z = ((nodes + 1) / 2)[:, None]
    c = nodes[None, :]
    W = z * c
    E = np.sqrt(1 + z * z)
    vol = np.pi * z**2 * wt[:, None] * wt[None, :]

    def integ(h):
        return np.sum(vol * h)

    errs = []
    radii = (0.002, 0.13, 0.78, 2.2)
    for R in radii:
        ax, mr, ltime = 0.83, 0.19, -0.061
        y = R * W
        poly = 1 + 0.2 * y + 0.4 * y * y
        pd = 0.2 + 0.8 * y
        h = np.exp(-(R**2)) * (1 - z * z) ** 3
        f = h * poly
        vx = h * (-2 * y * poly + pd * z * z)
        nv = h * (R * pd - 6 * W * poly / (1 - z * z))
        ft = -ax * vx / E + (ltime * W + ax * mr * E) * nv
        pr = integ(W**2 / E * h * (-2 * R * poly + pd * W))
        P, PT = integ(W**2 / E * f), integ((z * z - W**2) / (2 * E) * f)
        errs.append(
            abs(
                integ(W * ft)
                + ax * pr
                + 2 * ltime * integ(W * f)
                + ax * mr * (integ(E * f) + P)
                + 2 * ax * (P - PT) / R
            )
        )

    # Nontrivial pressure and current at a moving lower endpoint.
    def exterior(fun, lo):
        s = lo + (1 + nodes) * (2 - lo) / 2
        return (2 - lo) / 2 * np.dot(wt, fun(s))

    f0 = lambda s: s * (2 - s) ** 3
    src = lambda s: s**2 * (2 - s) ** 2
    flux = lambda s: (1 + s) * s * (2 - s) ** 3
    jt = lambda s: src(s) - (1 + 2 * s) * (2 - s) ** 3 + 3 * (1 + s) * s * (2 - s) ** 2
    speeds = (-0.81, 0, 0.52)
    for speed in speeds:

        def moving(z, speed=speed):
            return exterior(lambda s: f0(s) + z * jt(s), 0.63 + speed * z)

        h = 2.0e-4
        deriv = (moving(-2 * h) - 8 * moving(-h) + 8 * moving(h) - moving(2 * h)) / (12 * h)
        errs.append(abs(deriv - (flux(0.63) - speed * f0(0.63) + exterior(src, 0.63))))
    # Complex-valued, nonuniform, parity-symmetric velocity quadrature.
    # Independent odd-to-even block for the skew transport tests the parity and adjoint identities.
    rng = np.random.default_rng(2444)
    v = np.r_[nodes[:8], -nodes[:8]]
    E = np.sqrt(1 + v**2)
    q = (1.2 - v**2) ** 1.3
    dv = np.r_[wt[:8], wt[:8]]
    Z, Y, R, mr = 0.73, 1.26, 0.93, 0.21
    W = np.diag(Y * dv / q)
    J = v * dv
    P = v * v / E * dv
    C = -4 * np.pi * R * Z**2 * Y * (np.outer(q * v, P) - np.outer(q * v**2 / E, J))
    K = 4 * np.pi * Z**3 * (1 + 2 * R * mr) * np.outer(q * v, J)

    def matnorm(X):
        return np.max(np.abs(X))

    flip = np.roll(np.eye(16), 8, axis=0)
    random = rng.standard_normal((16, 16)) + 1j * rng.standard_normal((16, 16))
    skew = random - random.conj().T
    T = np.linalg.solve(W, (skew - flip @ skew @ flip) / 2)
    B = T + C
    odd = (np.eye(16) - flip) / 2
    S = odd @ (B @ B + K) @ odd
    errs.extend(
        [
            matnorm(W @ C + C.T @ W),
            matnorm(W @ K - K.T @ W),
            matnorm(B @ flip + flip @ B),
            matnorm(W @ S - S.conj().T @ W) / max(1, matnorm(W @ S)),
        ]
    )
    labels = [f"momentum at r={radius:g}" for radius in radii]
    labels += [f"moving endpoint at speed {speed:g}" for speed in speeds]
    labels += [
        "weighted skew pairing",
        "weighted Hermitian pairing",
        "velocity parity",
        "weighted odd square (relative)",
    ]
    if len(errs) != 11 or not np.isfinite(errs).all() or max(errs) > 1e-9:
        raise ArithmeticError(errs)
    for label, value in zip(labels, errs, strict=True):
        print(f"NUMERIC {label}  {value:.4e}")
    print(f"PASS {len(errs)} numerical diagnostics, maximum residual {max(errs):.3g} (limit 1e-9)")


THEOREMS = {
    "integrated_remainder",
    "path_integral",
    "uniform_tests",
    "cone_observation",
    "exit_for_seeds",
    "cutoff_index",
    "energy_derivative",
    "lapse_difference",
    "flux_cancellation",
    "choose_block",
    "observable_exit",
}
AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def verify_lean():
    """Require the named theorems once each and validate every axiom list."""
    run = subprocess.run(
        ["sh", "check_lean.sh"], cwd=ROOT, text=True, stdout=subprocess.PIPE, check=False
    )
    print(run.stdout, end="")
    run.check_returncode()
    lines = run.stdout.splitlines()
    if not lines or not lines[0].startswith("Lean (version 4.35.0,"):
        raise RuntimeError("Expected Lean 4.35.0")
    found = set()
    for line in lines[1:]:
        match = re.fullmatch(r"'PC2444\.(\w+)' depends on axioms: \[([^\]]+)\]", line)
        if match is None:
            raise RuntimeError(f"Unexpected Lean output {line!r}")
        name, axioms = match.groups()
        if name in found or name not in THEOREMS:
            raise RuntimeError(f"Unexpected theorem {name}")
        if sorted(axioms.split(", ")) != sorted(AXIOMS):
            raise RuntimeError(f"Unexpected axioms for {name} [{axioms}]")
        found.add(name)
    if found != THEOREMS:
        raise RuntimeError(f"Missing Lean declarations {sorted(THEOREMS - found)}")
    print(f"PASS {len(found)} Lean reductions with standard axioms only")


def main():
    print(
        f"PC-2444 | Python {sys.version.split()[0]} | SymPy {s.__version__} | NumPy {np.__version__}"
    )
    einstein_and_geodesics()
    cartesian()
    radial()
    fields_and_flux()
    weak_and_spectrum()
    scalar_checks()
    if len(exact_names) != 68:
        raise RuntimeError(f"Expected 68 distinct scalar checks, got {len(exact_names)}")
    print("PASS 68 exact SymPy scalar checks and 1 noncommutative matrix identity")
    numerical()
    if "SKIP_LEAN" in os.environ:
        print("SKIP_LEAN set. Python checks complete.")
    else:
        verify_lean()


if __name__ == "__main__":
    main()
