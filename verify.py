#!/usr/bin/env python3
"""Exact symbolic checks for successive tunnelling in three-body scattering.

Run with Python 3 and SymPy. The identities and exponents are taken from
Sections 2 through 12 of the manuscript. The analytic estimates, operator
domains and scattering conclusions require the written proof.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"

from collections import Counter
from sympy import (Function, I, Poly, Rational, S, Symbol, cancel, diff, expand,
                   expand_power_base, fraction, simplify, sqrt,
                   symbols, together)

counts = Counter()


def check(category, condition, name):
    if not condition:
        raise ArithmeticError((category, name))
    counts[category] += 1


def zero(category, name, expr):
    value = cancel(together(expr))
    check(category, value == 0 or simplify(value) == 0, (name, value))


# Certify signs over the entire open interval by mapping the positive
# half-line to it and proving coefficient signs separately in Q(sqrt(3)).
u, x = symbols("u x")
root = sqrt(3)
upper = root - 1
lower = Rational(1, 2)
chart = (lower + upper*x)/(1 + x)


def sign3(value):
    # A rationalized element of Q(sqrt(3)).
    c = expand(value)
    q = c.coeff(root)
    p = expand(c - q*root)
    if not (p.is_Rational and q.is_Rational):
        raise ArithmeticError(("nonquadratic coefficient", value))
    if p == 0:
        return 0 if q == 0 else (1 if q > 0 else -1)
    if q == 0 or p*q > 0:
        return 1 if p > 0 else -1
    gap = p*p - 3*q*q
    if gap == 0:
        raise ArithmeticError("nonzero rational square root of three")
    return 1 if p*gap > 0 else -1


def positive(name, expr):
    num, den = fraction(together(cancel(expr).subs(u, chart)))
    rows = []
    for part in (num, den):
        row = [sign3(c) for c in Poly(expand(part), x).all_coeffs()]
        rows.append(set(row) - {0})
    check("interval signs", rows[0] == rows[1] and len(rows[0]) == 1, (name, rows))


sig = 1 + u/2
h = (1-u*sig)/(1+3*u)
k = h/12
tau = sig + 36*k
a = sig + 24*k
b = 25*k
ell = sig + 32*k
K = 12
for name, lhs, rhs in [
    ("force scale", tau*(1+u), a+1),
    ("time margin", 1-u*tau, h),
    ("stage length", tau, (sig+3)/(1+3*u)),
    ("hopping", sig+b, a+k),
    ("barrier curvature", 2-2*sig, -u),
    ("well wavelength", sig-1, u/2),
    ("cutoff derivative", -S.Half-u/4, -sig/2),
    ("tilt phase", tau-a, 12*k),
    ("oscillator phase", tau-ell, 4*k),
    ("critical exponent", upper*(1+upper/2), 1),
    ("critical loss", h.subs(u, upper), 0),
    ("critical scales coincide", (tau-sig).subs(u, upper), 0),
    ("lower endpoint of parametrization", chart.subs(x, 0), lower),
    ("chart orientation", diff(chart, x)*(1+x)**2, upper-lower),
]:
    zero("scale identities", name, lhs-rhs)
for name, expr in {
    "positive margin": k, "slow decay": 1-u, "external phase": 2*u-1,
    "sigma > 1": sig-1, "barrier shift": sig-u, "large barrier interval": 1-sig/2,
    "well semiclassical parameter": 1-u/2, "angular cutoff": 2*ell-2-u,
    "a > sigma": a-sig, "ell > a": ell-a, "tau > ell": tau-ell,
    "tau < 2": 2-tau, "larger than mu": 1-u*tau, "slow cluster": tau-1,
    "commutator second derivative": S(3)/2-u/4-sig/2,
    "small barrier input": b+sig-a, "phase Hessian dominated": 24*k-13*k,
}.items():
    positive(name, expr)

# All entries below are exponents of R in norm errors. For equation errors
# the stage length is included. This derives them from the individual costs.
L, D = tau-a, tau-ell
g1 = k-D
chi = -L+k+D
errors = {
    "Gram": -b, "diagonal perturbation of section": sig-a,
    "barrier matching": tau-a-b,
    "replacing the two leading maps": tau+sig-2*a,
    "derivative of the lifting": sig-a, "transverse commutator": D+sig-a,
    "min-max loss relative to central gap": -2*k+k,
    "G1": g1, "chi": chi, "G1 derivative": g1+k, "chi derivative": chi+k,
    "oscillator on chi": D+chi, "lost links": L-k-K*k,
    "linearization": 2-tau*(1+u), "external phase squared": tau*(1-2*u),
    "internal phase squared": 2*L-tau, "phase Hessian": L+k-tau,
    "oscillator Hessian": D+2*k-tau, "section Hessian": 2*k-tau,
    "time shift at fixed velocity": L-tau, "velocity shift of section": k-tau,
    "section jump": -k,
}
for name, expr in errors.items():
    positive("decay of " + name, -expr)
for name, expected in {
    "G1": -3, "chi": -7, "G1 derivative": -2, "chi derivative": -6,
    "oscillator on chi": -3, "lost links": -1,
    "barrier matching": -13, "replacing the two leading maps": -12,
    "transverse commutator": -20,
}.items():
    zero("error exponents", name, errors[name]-expected*k)

# A scale-free endpoint obstruction. For T=R^sigma q and mu*sigma=1,
# log(T*D_tilt)=-mu log q, log(R^sigma*D_tilt)=-(1+mu)log q.
s, t = symbols("s t")   # logarithms of R and T
log_tilt = s-(1+u)*t
zero("scale identities", "endpoint power elimination",
     ((1+u)*(t+log_tilt) - u*(sig*s+log_tilt) - (1-u*sig)*s))
zero("scale identities", "endpoint obstruction",
     ((1+u)*(t+log_tilt) - u*(sig*s+log_tilt)).subs(u, upper))

# Liouville transformation with independent jets of k and the transformed
# wave Z, where d/dxi Z = k Z_q, Z_qq=(G-1)Z.
p = Symbol("p", positive=True)
p1, p2, z, z1 = symbols("p1 p2 z z1")
G = p2/(2*p**3)-3*p1**2/(4*p**4)


def jet(f):
    return diff(f, p)*p1 + diff(f, p1)*p2 + diff(f, z)*p*z1 + diff(f, z1)*p*(G-1)*z


zero("ODE algebra", "Liouville normal form", jet(jet(z/sqrt(p))) + p**2*z/sqrt(p))
w, wp, k2, dk2 = symbols("w wp k2 dk2")
energy = wp**2 + k2*w**2
zero("ODE algebra", "energy transport",
     diff(energy, w)*wp-diff(energy, wp)*k2*w+diff(energy, k2)*dk2-dk2*w**2)

# Edges of an even barrier in the oriented bisector basis.
am, ap, theta = symbols("A_minus A_plus theta")
even, odd = (ap+am)/2, (ap-am)/2
for side, orient, here, there in [("L", -1, am, ap), ("R", 1, ap, am)]:
    zero("matching", side+" input", even+orient*odd-here)
    zero("matching", side+" opposite output", theta*(even-orient*odd)-theta*there)
E, O = symbols("E O")
zero("matching", "product cancellation", (E+O)*(E-O)/4-(E**2-O**2)/4)
fl, fr, pl, pr, vl, vr, dl, dr = symbols("fl fr pl pr vl vr dl dr")
# Coordinates stored with derivative into a well (from left, from right).
green = (-fr*dr+pr*vr) - (-fl*dl+pl*vl)
well_form = (fl*dl-pl*vl) + (fr*(-dr)-(-pr)*vr)
zero("matching", "Green sign in well", green-well_form)
barrier_form = (fl*(-dl)-(-pl)*vl) + (fr*dr-pr*vr)
zero("matching", "Green sign on barrier", green+barrier_form)
nl, nc, nr, d0, d1, tm, tp, cl, cr = symbols("Nl Nc Nr dl dc tm tp cl cr")
transfer = (tm*d0*cl/nl)/nc + (d1/nc)*tp*cr/nr
hop = tm*d0/(nl*nc)*cl + tp*d1/(nc*nr)*cr
zero("matching", "two adjacent hopping signs", transfer-hop)
F, Fj, mj, mn, En = symbols("F Fj mj mn En")
Ej = En + Fj*(mn-mj)
zero("matching", "energy crossing", (En+F*mn)-(Ej+F*mj)-(F-Fj)*(mn-mj))

# Polynomial times Gaussian in arbitrary dimension. r=|zeta|^2. Factoring
# out G, the operator -Delta + omega^2*r - m*omega reduces as below.
r, m, om, oms, geom = symbols("r m omega omega_s geom")
dG = oms*(m/(4*om)-r/2)


def oscillator(P):
    first = diff(P, r) - om*P/2
    second = diff(first, r) - om*first/2
    return -4*r*second - 2*m*first + (om**2*r-m*om)*P


zero("transport", "ground oscillator", oscillator(S.One))
zero("transport", "oscillator derivative", oscillator(dG)-4*om*dG)
zero("transport", "transverse correction",
     I*dG-geom*oscillator(I*dG/(4*geom*om)))
vs, v, H, g1s, chi_s, A_perp, Cchi = symbols("vs v H g1s chi_s A_perp Cchi")
LBchi = I*vs*H-geom*A_perp*H
raw = I*(vs*H+v*(dG+g1s)+chi_s)-LBchi-geom*(v*I*dG/geom+A_perp*H+Cchi)
zero("transport", "residual (26)", raw-(I*v*g1s+I*chi_s-geom*Cchi))

# Free dilation and quadratic phase. Sum over d external coordinates,
# factoring out t^(-d/2) exp(i |X|^2/(4t)).
tt, dim, V2, a0, at, vgrad, lap = symbols("t d V2 amplitude a_t v_grad lap")
it = I*(at - vgrad/tt - dim*a0/(2*tt) - I*V2*a0/4)
dx2 = lap/tt**2 + I*vgrad/tt + (I*dim/(2*tt)-V2/4)*a0
zero("transport", "free dilation", it + dx2 - (I*at+lap/tt**2))
m1, m2, m3 = S.One, S.One, Rational(2, 3)
zero("transport", "internal mass", 1/(2*m1)+1/(2*m2)-1)
zero("transport", "external mass", 1/(2*(m1+m2))+1/(2*m3)-1)
zero("transport", "kinetic mixed derivative", -1/m1+1/m2)
X = Symbol("X", positive=True)
zero("transport", "tilt coefficient", expand_power_base(diff(-2*X**(-u)/u, X)/2-X**(-u-1)))

# Two orders. The chart covers 0<alpha<2, 1/2<nu<1/(1+alpha/2).
# Rational functions with nonnegative coefficients in both positive
# variables and a nonzero numerator are strictly positive on this chart.
y = Symbol("y")
alpha = 2*x/(1+x)
sigma2 = cancel(1+alpha/2)
nu = cancel(together((S.Half + y/sigma2)/(1+y)))
k2 = cancel(together((1-nu*sigma2)/(12*(1+3*nu))))
tau2, ell2, a2 = sigma2+36*k2, sigma2+32*k2, sigma2+24*k2
zero("two orders", "force relation", tau2*(1+nu)-a2-1)
zero("two orders", "time margin", 1-nu*tau2-12*k2)
zero("two orders", "internal curvature", 2-2*sigma2+alpha)
for name, expr in {
    "decay range": 2-alpha, "external phase": 2*nu-1,
    "open range": 1-nu*sigma2, "positive margin": k2,
    "symbol": sigma2-alpha, "tube width": 2-ell2,
    "oscillator term": 2*ell2-2-alpha, "upper time bound": 2-tau2,
    "Taylor remainder": a2-1, "external Hessian": tau2-24*k2,
    "low order example": 1-Rational(2, 3)*(1+S.One/4),
}.items():
    num, den = fraction(cancel(together(expr)))
    for part, label in [(num, "numerator"), (den, "denominator")]:
        cs = Poly(expand(part), x, y, domain="QQ").coeffs()
        check("two orders", bool(cs) and all(c>0 for c in cs), (name, label))

# Endpoint estimates (G)-(I). The variable p_log ranges from 1/2 to
# sqrt(3)-1, so the exact interval routine can be reused.
sigma0 = 1 + upper/2
gamma = sigma0/2 + Rational(1, 4)
p_log = u
half = S.Half
quarter = Rational(1, 4)
for name, expr in {
    "gamma below one": 1-gamma,
    "gamma above slow kinetic scale": gamma-sigma0+half,
    "weight derivative": 2*gamma-sigma0,
    "eta controls A (space)": gamma-half-sigma0/4,
    "eta controls A (time)": quarter-(1-upper)/2,
    "time integration of B": 1-upper/2,
    "dyadic sum of B term": 4*gamma-1-3*sigma0/4,
    "relative saving of B term": 3*upper-2,
    "decay with number of transitions": (1-p_log*sigma0)/4,
    "summable comparison after second pass": 2*p_log-1,
    "small old moment in second pass": 2*upper+p_log/2-2*p_log,
}.items():
    positive("critical " + name, expr)
space = 1-4*gamma+3*sigma0/4
time = 4-2*upper-Rational(3, 4)
zero("endpoint", "weighted spatial exponent", space+5*sigma0/4)
zero("endpoint", "weighted time exponent", time + upper*space-(2-2*upper))
a_y, b_y = symbols("a_y b_y")
# Exact Young inequality after writing a_y=(eta*x)^(1/4),
# b_y=B/eta^(3/4). Thus a_y^3 b_y = B*x^(3/4).
zero("endpoint", "Young identity", 3*a_y**4+b_y**4-4*a_y**3*b_y
     - (a_y-b_y)**2*(3*a_y**2+2*a_y*b_y+b_y**2))

# Comparison operators. Check the local commutator sign, including mixed
# derivatives, in two dimensions with independent scalar and vector fields.
coords = symbols("q1 q2")
phi = Function("phi")(*coords)
pot = Function("V")(*coords)
field = [Function(f"A{j}")(*coords) for j in range(2)]
div = sum(diff(Ai, qi) for Ai, qi in zip(field, coords))


def laplace(P):
    return sum(diff(P, qi, 2) for qi in coords)


def ham(P):
    return -laplace(P)+pot*P


def transport(P):
    return sum(Ai*diff(P, qi) for Ai, qi in zip(field, coords))+div*P/2


symmetric_divergence = sum(diff((diff(field[j], coords[i])+diff(field[i], coords[j]))
                                *diff(phi, coords[j]), coords[i])
                            for i in range(2) for j in range(2))
Vdot = sum(Ai*diff(pot, qi) for Ai, qi in zip(field, coords))
zero("comparison", "virial identity",
     ham(transport(phi))-transport(ham(phi)) + symmetric_divergence
     + (laplace(div)/2 + Vdot)*phi)
r2, cutoff2 = symbols("r2 M2", positive=True)
weight = (1+r2)/(1+r2/cutoff2)
zero("comparison", "monotone weight",
     diff(weight,r2)/weight - (cutoff2-1)/((1+r2)*(cutoff2+r2)))
N = Symbol("N", integer=True, positive=True)
nu0 = 1/(N+S.Half)
zero("comparison", "phase last integral", 1-N*nu0-nu0/2)
zero("comparison", "phase first integrable defect", (N+1)*nu0-1-nu0/2)

for category in sorted(counts):
    print(f"{category}  {counts[category]} exact checks")
print(f"PASS  {sum(counts.values())} checks, including the full open parameter interval.")
print("Analytic estimates and scattering conclusions require the written proof.")

