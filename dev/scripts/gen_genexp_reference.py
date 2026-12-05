"""Reference alphar derivatives of the generalized-exponential residual terms, in 50-digit mpmath.

Prints the C++ table used by src/Tests/CoolProp-Tests-GenExpKernel.cpp ("low-delta anchors").
The terms are read from dev/fluids/<fluid>.json and summed as CoolProp's FluidLibrary builds them
(Power, Exponential, Gaussian, Lemmon2005, DoubleExponential); other alphar contributions
(NonAnalytic, ...) are not part of ResidualHelmholtzGeneralizedExponential and are skipped.
Departure functions are read from dev/mixtures/mixture_departure_functions.json and built as
ExcessHEFunction.h builds them (Exponential, GERG-2008, Gaussian+Exponential).

These are the accuracy reference.  The multicomplex check in the same test file catches structural
errors but inherits the cancellation of the expression it differentiates, so it runs with a
piece-size tolerance.

    python dev/scripts/gen_genexp_reference.py               # fluid and departure-function anchors
    python dev/scripts/gen_genexp_reference.py --synthetic   # synthetic models (C++ builders + anchors)
    python dev/scripts/gen_genexp_reference.py --virial      # exact virial Taylor coefficients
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


def block_terms(kind, p):
    """(n, d, t, u(tau, delta)) for one block of terms, as the matching add_* builds them."""
    M = lambda k: [mpf(v) for v in p[k]]
    pd = lambda g, delta, l: (-g * delta**l if l > 0 else 0)  # l = 0 (m = 0): the part is absent
    pt = lambda g, tau, m: (-g * tau**m if m != 0 else 0)
    if kind == "Power":
        return [(n, d, t, (lambda l: lambda tau, delta: pd(1, delta, l))(l)) for n, d, t, l in zip(M("n"), M("d"), M("t"), M("l"))]
    if kind == "Exponential":
        return [(n, d, t, (lambda g, l: lambda tau, delta: pd(g, delta, l))(g, l)) for n, d, t, g, l in zip(M("n"), M("d"), M("t"), M("g"), M("l"))]
    if kind == "Lemmon2005":
        return [(n, d, t, (lambda l, m: lambda tau, delta: pd(1, delta, l) + pt(1, tau, m))(l, m)) for n, d, t, l, m in zip(M("n"), M("d"), M("t"), M("l"), M("m"))]
    if kind == "DoubleExponential":
        return [(n, d, t, (lambda gd, ld, gt, lt: lambda tau, delta: pd(gd, delta, ld) + pt(gt, tau, lt))(gd, ld, gt, lt))
                for n, d, t, gd, ld, gt, lt in zip(M("n"), M("d"), M("t"), M("gd"), M("ld"), M("gt"), M("lt"))]
    gauss = lambda: zip(M("n"), M("d"), M("t"), M("eta"), M("epsilon"), M("beta"), M("gamma"))
    if kind == "Gaussian":
        return [(n, d, t, (lambda e, eps, b, g: lambda tau, delta: -e * (delta - eps)**2 - b * (tau - g)**2)(e, eps, b, g)) for n, d, t, e, eps, b, g in gauss()]
    if kind == "GERG2008Gaussian":
        return [(n, d, t, (lambda e, eps, b, g: lambda tau, delta: -e * (delta - eps)**2 - b * (delta - g))(e, eps, b, g)) for n, d, t, e, eps, b, g in gauss()]
    return None


def alphar_of(terms):
    return lambda tau, delta: sum(n * delta**d * tau**t * exp(u(tau, delta)) for n, d, t, u in terms)


def alphar_genexp(fluid):
    """Return alphar(tau, delta) for the fluid's generalized-exponential terms (other kinds are skipped)."""
    with open(ROOT / "dev" / "fluids" / f"{fluid}.json") as f:
        contributions = json.load(f)["EOS"][0]["alphar"]
    blocks = [block_terms(c["type"].removeprefix("ResidualHelmholtz"), c) for c in contributions]
    return alphar_of([term for b in blocks if b is not None for term in b])


def alphar_departure(name):
    """Return alphar(tau, delta) for a departure function, as ExcessHEFunction.h builds it."""
    with open(ROOT / "dev" / "mixtures" / "mixture_departure_functions.json") as fp:
        x = next(f for f in json.load(fp) if f["Name"] == name)
    M = lambda k: [mpf(v) for v in x[k]]
    n, d, t = M("n"), M("d"), M("t")
    power = lambda l: (lambda tau, delta: -delta**l if l > 0 else 0)
    terms = []
    if x["type"] == "Exponential":
        terms = [(n[i], d[i], t[i], power(mpf(x["l"][i]))) for i in range(len(n))]
    elif x["type"] == "GERG-2008":  # power terms (l = 0), then exp(-eta (delta-eps)^2 - beta (delta-gamma))
        P, eta, eps, beta, gam = x["Npower"], M("eta"), M("epsilon"), M("beta"), M("gamma")
        for i in range(len(n)):
            u = power(0) if i < P else (lambda a, b, c, g: (lambda tau, delta: -a * (delta - b)**2 - c * (delta - g)))(eta[i], eps[i], beta[i], gam[i])
            terms.append((n[i], d[i], t[i], u))
    elif x["type"] == "Gaussian+Exponential":  # power terms with l, then exp(-eta (delta-eps)^2 - beta (tau-gamma)^2)
        P, eta, eps, beta, gam, l = x["Npower"], M("eta"), M("epsilon"), M("beta"), M("gamma"), M("l")
        for i in range(len(n)):
            u = power(l[i]) if i < P else (lambda a, b, c, g: (lambda tau, delta: -a * (delta - b)**2 - c * (tau - g)**2))(eta[i], eps[i], beta[i], gam[i])
            terms.append((n[i], d[i], t[i], u))
    else:
        raise ValueError(x["type"])
    return lambda tau, delta: sum(n * delta**d * tau**t * exp(u(tau, delta)) for n, d, t, u in terms)


# Exact binary64 values; mpf(float) keeps them exact.  delta = 1e-6 and 1e-4 are where the old
# per-term chain lost all digits of the 4th delta-derivative (Gaussian terms included).
POINTS = [(1.3, 1e-3), (0.8, 0.05), (1.0, 1e-6), (1.0, 1e-4)]
FLUIDS = ["R134a", "Water", "R125", "Methanol", "Fluorine", "Hydrogen", "DimethylEther"]
DEPARTURES = ["Argon-CarbonDioxide", "Methane-Ethane", "CarbonDioxide-Hydrogen-Beckmueller2021"]

def print_anchors():
  for name, departure, ar in [(f, False, alphar_genexp(f)) for f in FLUIDS] + [(dname, True, alphar_departure(dname)) for dname in DEPARTURES]:
    for tau, delta in POINTS:
        vals = [diff(ar, (mpf(tau), mpf(delta)), (nt, nd)) for _, nt, nd in FIELDS]
        print(f'  {{"{name}", {str(departure).lower()}, {tau!r}, {delta!r}, {{' + ", ".join(mp.nstr(v, 17, min_fixed=0, max_fixed=0) for v in vals) + "}},")


# ---------------------------------------------------------------------------------------------------
# Synthetic models: the kernel/fallback boundary and the term shapes no shipped fluid has (exponent
# slots full and overflowing, non-integer l and m, zero coefficients).  Defined once here; with
# --synthetic this prints both the C++ builders and their anchors for the test file.
def synthetic_models():
    models = []
    def power_terms(K):
        n = [(-1) ** k * 0.1 / k for k in range(1, K + 1)] + [0.3, -0.2]
        d = [1 + k % 4 for k in range(1, K + 1)] + [1, 2]
        t = [0.3 + 0.17 * k for k in range(1, K + 1)] + [0.5, 1.25]
        l = [float(k) for k in range(1, K + 1)] + [0.0, 0.0]
        return [("Power", dict(n=n, d=d, t=t, l=l))]
    # 15 distinct nonzero l: every slot used, nothing generic.  16: one term past the limit.
    models.append(("l-slots-full-15", 0, power_terms(15)))
    models.append(("l-slots-overflow-16", 1, power_terms(16)))
    # Non-integer l (exp(l ln delta) path) and non-integer m, mixed with one Gaussian (generic).
    models.append(("non-integer-exponents", 1, [
        ("Exponential", dict(n=[0.4, -0.25], d=[2, 1], t=[1.1, 0.6], g=[0.7, 1.3], l=[1.5, 2.25])),
        ("Lemmon2005", dict(n=[0.15, -0.35], d=[3, 1], t=[0.4, 2.2], l=[1.0, 2.0], m=[1.3, 0.75])),
        ("Gaussian", dict(n=[0.05], d=[2], t=[1.5], eta=[1.2], epsilon=[0.8], beta=[1.1], gamma=[1.05])),
    ]))
    # 16 distinct non-integer m: the tau table overflows while the delta table does not.
    models.append(("m-slots-overflow-16", 1, [
        ("Lemmon2005", dict(n=[(-1) ** k * 0.05 * (1 + k % 3) for k in range(16)], d=[1 + k % 3 for k in range(16)],
                            t=[0.25 + 0.1 * k for k in range(16)], l=[1.0 + k % 2 for k in range(16)], m=[0.5 + 0.25 * k for k in range(16)])),
    ]))
    # Zero coefficients: n = 0, and Gaussian / GERG-2008 parts with eta = beta = 0, which reduce to power
    # terms and so belong in the kernel.
    models.append(("zero-coefficients", 0, [
        ("Power", dict(n=[0.0, 0.2], d=[1, 2], t=[0.5, 1.5], l=[0.0, 1.0])),
        ("Gaussian", dict(n=[0.1], d=[2], t=[0.75], eta=[0.0], epsilon=[0.7], beta=[0.0], gamma=[1.1])),
        ("GERG2008Gaussian", dict(n=[-0.3], d=[1], t=[1.2], eta=[0.0], epsilon=[0.4], beta=[0.0], gamma=[0.9])),
    ]))
    return models


def synthetic_alphar(blocks):
    return alphar_of([term for kind, p in blocks for term in block_terms(kind, p)])


def cpp_list(v):
    return "{" + ", ".join(repr(float(x)) for x in v) + "}"


SYNTHETIC_POINTS = [(1.0, 1e-6), (1.3, 1e-3), (0.8, 0.5), (1.1, 1.2)]
ADDERS = {"Power": ("add_Power", ["n", "d", "t", "l"]), "Exponential": ("add_Exponential", ["n", "d", "t", "g", "l"]),
          "Lemmon2005": ("add_Lemmon2005", ["n", "d", "t", "l", "m"]),
          "Gaussian": ("add_Gaussian", ["n", "d", "t", "eta", "epsilon", "beta", "gamma"]),
          "GERG2008Gaussian": ("add_GERG2008Gaussian", ["n", "d", "t", "eta", "epsilon", "beta", "gamma"])}


def print_synthetic():
    print("// Generated by dev/scripts/gen_genexp_reference.py --synthetic")
    print("const std::vector<SyntheticModel> synthetic_models = {")
    for name, expected_generic, blocks in synthetic_models():
        calls = " ".join(f"p.{ADDERS[k][0]}(" + ", ".join(cpp_list(par[a]) for a in ADDERS[k][1]) + ");" for k, par in blocks)
        ar = synthetic_alphar(blocks)
        anchors = []
        for tau, delta in SYNTHETIC_POINTS:
            vals = [diff(ar, (mpf(tau), mpf(delta)), (nt, nd)) for _, nt, nd in FIELDS]
            anchors.append(f"{{{tau!r}, {delta!r}, {{" + ", ".join(mp.nstr(v, 17, min_fixed=0, max_fixed=0) for v in vals) + "}}")
        print(f'  {{"{name}", {expected_generic}, [](ResidualHelmholtzGeneralizedExponential& p) {{ {calls} }},')
        print("   {" + ",\n    ".join(anchors) + "}},")
    print("};")



# ---------------------------------------------------------------------------------------------------
# Exact virial anchors (COO-8): c1 = dar/ddelta|_0, c2 = (1/2) d2ar/ddelta2|_0 and their tau
# derivatives, for the whole residual: generalized-exponential terms plus, for Water and CO2, the
# non-analytic terms (analytic at delta = 0, since (delta - 1)^2 is smooth there).  Differentiated
# at exactly delta = 0: every delta power is an integer, so the expression is analytic there.
# With --virial this prints the C++ table.
VIRIAL_FLUIDS = ["R134a", "Methane", "n-Propane", "Hydrogen", "Nitrogen", "n-Decane", "R125", "Methanol", "Water", "CarbonDioxide",
                 "R123", "R13"]  # R123, R13: BWR-style d = 0 terms


def alphar_residual(fluid):
    """Generalized-exponential plus non-analytic terms (the IAPWS-95 form) of a fluid's residual."""
    with open(ROOT / "dev" / "fluids" / f"{fluid}.json") as f:
        contributions = json.load(f)["EOS"][0]["alphar"]
    kinds = {c["type"] for c in contributions}
    unsupported = kinds - {"ResidualHelmholtzPower", "ResidualHelmholtzExponential", "ResidualHelmholtzGaussian",
                           "ResidualHelmholtzLemmon2005", "ResidualHelmholtzDoubleExponential", "ResidualHelmholtzNonAnalytic"}
    if unsupported:
        raise ValueError(f"{fluid}: no mpmath model for {sorted(unsupported)}")
    gen = alphar_genexp(fluid)
    na = [c for c in contributions if c["type"] == "ResidualHelmholtzNonAnalytic"]
    terms = []
    for c in na:
        M = lambda k: [mpf(v) for v in c[k]]
        terms += list(zip(M("n"), M("a"), M("b"), M("beta"), M("A"), M("B"), M("C"), M("D")))

    def ar(tau, delta):
        s = gen(tau, delta)
        for n, a, b, beta, A, B, C, D in terms:
            q = (delta - 1)**2
            theta = (1 - tau) + A * q**(1 / (2 * beta))
            Delta = theta**2 + B * q**a
            s += n * Delta**b * delta * exp(-C * q - D * (tau - 1)**2)
        return s
    return ar
VIRIAL_TAUS = [0.6, 1.0, 1.7]


def print_virial():
    print("// Generated by dev/scripts/gen_genexp_reference.py --virial")
    print("const std::vector<VirialAnchor> virial_anchors = {")
    for fluid in VIRIAL_FLUIDS:
        ar = alphar_residual(fluid)
        for tau in VIRIAL_TAUS:
            T0, D0 = mpf(tau), mpf(0)
            c1 = diff(ar, (T0, D0), (0, 1))
            c2 = diff(ar, (T0, D0), (0, 2)) / 2
            dc1 = diff(ar, (T0, D0), (1, 1))
            dc2 = diff(ar, (T0, D0), (1, 2)) / 2
            d2c1 = diff(ar, (T0, D0), (2, 1))
            d2c2 = diff(ar, (T0, D0), (2, 2)) / 2
            vals = ", ".join(mp.nstr(v, 17, min_fixed=0, max_fixed=0) for v in (c1, c2, dc1, dc2, d2c1, d2c2))
            print(f'  {{"{fluid}", {tau!r}, {{{vals}}}}},')
    print("};")


if __name__ == "__main__":
    import sys
    if "--synthetic" in sys.argv:
        print_synthetic()
    elif "--virial" in sys.argv:
        print_virial()
    else:
        print_anchors()
