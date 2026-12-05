"""Reference alphar derivatives of the generalized-exponential residual terms, in 50-digit mpmath.

Prints the C++ table used by src/Tests/CoolProp-Tests-GenExpKernel.cpp ("low-delta anchors").
The terms are read from dev/fluids/<fluid>.json and summed as CoolProp's FluidLibrary builds them
(Power, Exponential, Gaussian, Lemmon2005, DoubleExponential); other alphar contributions
(NonAnalytic, ...) are not part of ResidualHelmholtzGeneralizedExponential and are skipped.

These are the accuracy reference.  The multicomplex check in the same test file catches structural
errors but inherits the cancellation of the expression it differentiates, so it runs with a
piece-size tolerance.

    python dev/scripts/gen_genexp_reference.py
"""
import json
import pathlib

from mpmath import mp, mpf, exp, diff

mp.dps = 50
ROOT = pathlib.Path(__file__).resolve().parents[2]

FIELDS = [  # (name, ntau, ndelta), same order as the test's field table
    ("alphar", 0, 0), ("dalphar_ddelta", 0, 1), ("dalphar_dtau", 1, 0),
    ("d2alphar_ddelta2", 0, 2), ("d2alphar_ddelta_dtau", 1, 1), ("d2alphar_dtau2", 2, 0),
    ("d3alphar_ddelta3", 0, 3), ("d3alphar_ddelta2_dtau", 1, 2), ("d3alphar_ddelta_dtau2", 2, 1), ("d3alphar_dtau3", 3, 0),
    ("d4alphar_ddelta4", 0, 4), ("d4alphar_ddelta3_dtau", 1, 3), ("d4alphar_ddelta2_dtau2", 2, 2),
    ("d4alphar_ddelta_dtau3", 3, 1), ("d4alphar_dtau4", 4, 0),
]


def alphar_genexp(fluid):
    """Return alphar(tau, delta) for the fluid's generalized-exponential terms."""
    terms = []  # (n, d, t, u(tau, delta))
    for c in json.load(open(ROOT / "dev" / "fluids" / f"{fluid}.json"))["EOS"][0]["alphar"]:
        ty = c["type"]
        M = lambda k: [mpf(x) for x in c[k]]
        if ty == "ResidualHelmholtzPower":
            for n, d, t, l in zip(M("n"), M("d"), M("t"), M("l")):
                terms.append((n, d, t, (lambda l: (lambda tau, delta: -delta**l if l > 0 else 0))(l)))
        elif ty == "ResidualHelmholtzExponential":
            for n, d, t, g, l in zip(M("n"), M("d"), M("t"), M("g"), M("l")):
                terms.append((n, d, t, (lambda g, l: (lambda tau, delta: -g * delta**l if l > 0 else 0))(g, l)))
        elif ty == "ResidualHelmholtzGaussian":
            for n, d, t, eta, eps, beta, gam in zip(M("n"), M("d"), M("t"), M("eta"), M("epsilon"), M("beta"), M("gamma")):
                terms.append((n, d, t, (lambda eta, eps, beta, gam: (lambda tau, delta: -eta * (delta - eps)**2 - beta * (tau - gam)**2))(eta, eps, beta, gam)))
        elif ty == "ResidualHelmholtzLemmon2005":
            for n, d, t, l, m in zip(M("n"), M("d"), M("t"), M("l"), M("m")):
                terms.append((n, d, t, (lambda l, m: (lambda tau, delta: (-delta**l if l > 0 else 0) + (-tau**m if m != 0 else 0)))(l, m)))
        elif ty == "ResidualHelmholtzDoubleExponential":
            for n, d, t, gd, ld, gt, lt in zip(M("n"), M("d"), M("t"), M("gd"), M("ld"), M("gt"), M("lt")):
                terms.append((n, d, t, (lambda gd, ld, gt, lt: (lambda tau, delta: (-gd * delta**ld if ld > 0 else 0) + (-gt * tau**lt if lt != 0 else 0)))(gd, ld, gt, lt)))
    return lambda tau, delta: sum(n * delta**d * tau**t * exp(u(tau, delta)) for n, d, t, u in terms)


POINTS = [(1.3, 1e-3), (0.8, 0.05)]  # exact binary64 values; mpf(float) keeps them exact
FLUIDS = ["R134a", "Water", "R125", "Methanol", "Fluorine"]

for fluid in FLUIDS:
    ar = alphar_genexp(fluid)
    for tau, delta in POINTS:
        vals = [diff(ar, (mpf(tau), mpf(delta)), (nt, nd)) for _, nt, nd in FIELDS]
        print(f'  {{"{fluid}", {tau!r}, {delta!r}, {{' + ", ".join(mp.nstr(v, 17, min_fixed=0, max_fixed=0) for v in vals) + "}},")
