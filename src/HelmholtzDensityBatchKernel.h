// Kernel of HelmholtzDensityBatch.  No include guard: HelmholtzDensityBatch.cpp includes it once per
// instruction set, inside a namespace of its own and with BATCH_W (doubles per vector) and BATCH_U
// (vectors per block) defined.  Needs GCC/Clang vector extensions.

using V __attribute__((vector_size(8 * BATCH_W))) = double;
using VU __attribute__((vector_size(8 * BATCH_W))) = unsigned long long;

// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-type-reinterpret-cast)
// Hot loops over tables whose sizes the HelmholtzDensityBatch constructor sets; the casts reinterpret vector bits.

constexpr std::size_t W = BATCH_W, U = BATCH_U, LANES = W * U;

inline V load(const double* p) {
    V v;
    std::memcpy(&v, p, sizeof(V));
    return v;
}
inline void store(double* p, V v) {
    std::memcpy(p, &v, sizeof(V));
}
inline V broadcast(double x) {
    return V{} + x;
}

/// exp(x): x = k ln2 + r, Taylor series to r^13 (remainder < 1e-17 for |r| <= ln2/2).
/// Results below ~1e-308 are flushed to zero; NaN propagates.
inline V vexp(V x) {
    const V lo = broadcast(-708.0), hi = broadcast(709.0);
    V xc = x < lo ? lo : x;
    xc = xc > hi ? hi : xc;
    const V shifter = broadcast(0x1.8p52);
    V kd = xc * 0x1.71547652b82fep+0 + shifter;
    const auto ki = reinterpret_cast<VU>(kd);
    kd = kd - shifter;
    const V r = (xc - kd * 0x1.62e42fee00000p-1) - kd * 0x1.a39ef35793c76p-33;
    // Estrin's scheme
    const V r2 = r * r, r4 = r2 * r2, r8 = r4 * r4;
    const V p01 = 1.0 + r;
    const V p23 = 1.0 / 2 + r * (1.0 / 6);
    const V p45 = 1.0 / 24 + r * (1.0 / 120);
    const V p67 = 1.0 / 720 + r * (1.0 / 5040);
    const V p89 = 1.0 / 40320 + r * (1.0 / 362880);
    const V p1011 = 1.0 / 3628800 + r * (1.0 / 39916800);
    const V p1213 = 1.0 / 479001600 + r * (1.0 / 6227020800.0);
    const V p = p01 + r2 * p23 + r4 * (p45 + r2 * p67) + r8 * (p89 + r2 * p1011 + r4 * p1213);
    V y = p * reinterpret_cast<V>((ki << 52ULL) + 0x3FF0000000000000ULL);
    y = x < lo ? V{} : y;
    return x > hi ? broadcast(std::numeric_limits<double>::infinity()) : y;
}

/// ln(x) for positive normal x (as fdlibm: ln(1+f) = f - (f^2/2 - s*(f^2/2 + R)), s = f/(2+f))
inline V vlog(V x) {
    const auto ix = reinterpret_cast<VU>(x);
    // k + 1024, with x = 2^k m and m in [sqrt(1/2), sqrt(2)); biased so that only logical shifts are needed
    const VU kb = (ix - 0x3FE6A09E00000000ULL + (1024ULL << 52U)) >> 52ULL;
    const auto m = reinterpret_cast<V>(ix - (kb << 52ULL) + (1024ULL << 52U));
    const V k = reinterpret_cast<V>(kb | 0x4330000000000000ULL) - (0x1p52 + 1024.0);
    const V f = m - 1.0, s = f / (2.0 + f), z = s * s, hfsq = 0.5 * f * f;
    V R = broadcast(2.0 / 23);
    R = R * z + 2.0 / 21;
    R = R * z + 2.0 / 19;
    R = R * z + 2.0 / 17;
    R = R * z + 2.0 / 15;
    R = R * z + 2.0 / 13;
    R = R * z + 2.0 / 11;
    R = R * z + 2.0 / 9;
    R = R * z + 2.0 / 7;
    R = R * z + 2.0 / 5;
    R = R * z + 2.0 / 3;
    R = R * z;
    return k * 0x1.62e42fee00000p-1 - ((hfsq - (s * (hfsq + R) + k * 0x1.a39ef35793c76p-33)) - f);
}

/// Elementwise exp of an array whose length is a multiple of W
void exp_array(double* x, std::size_t n) {
    for (std::size_t i = 0; i < n; i += W) {
        store(x + i, vexp(load(x + i)));
    }
}

/// Elementwise ln of an array of any length
void log_array(const double* x, std::size_t n, double* out) {
    std::size_t i = 0;
    for (; i + W <= n; i += W) {
        store(out + i, vlog(load(x + i)));
    }
    if (i < n) {
        double tmp[W];
        for (std::size_t j = 0; j < W; ++j) {
            tmp[j] = x[std::min(i + j, n - 1)];
        }
        store(tmp, vlog(load(tmp)));
        std::memcpy(out + i, tmp, (n - i) * sizeof(double));
    }
}

/// Non-analytic (critical-region) terms: n*delta*Delta^b*exp(-C x^2 - D (tau-1)^2), x = delta-1,
/// Delta = theta^2 + B|x|^(2a), theta = (1-tau) + A|x|^(1/beta).  Adds UNSCALED derivatives to F
/// (F[q][u], same q order as the coefficients).  Terms sharing (A,B,a,beta) share Delta, and
/// Delta^b*PSI is one exp().
/// dtau[u] is tau-1: one double, or (D = V) one value per lane.
template <int K, bool Tau, class D>
inline void nonanalytic(const HelmholtzDensityBatch& P, const V* delta_in, const D* dtau_in, V F[][U]) {
    const double eps10 = 10 * std::numeric_limits<double>::epsilon();
    for (const auto& g : P.na_groups) {
        const double p = 1 / g.beta, q = 2 * g.a;
        for (std::size_t u = 0; u < U; ++u) {
            const D dtau = dtau_in[u];
            const V xi = delta_in[u] - 1.0;
            const V ax = xi < 0.0 ? -xi : xi;
            const V delta = ax < eps10 ? broadcast(1.0 + eps10) : delta_in[u];
            const V x = delta - 1.0, x2 = x * x, rx = 1.0 / x, L = vlog(x2);
            const V P0 = g.A * vexp((0.5 * p) * L), R0 = g.B * vexp(g.a * L);
            const V th = P0 - dtau;
            const V D0 = th * th + R0, rD = 1.0 / D0, lnD = vlog(D0);
            // (d/dx)^k of |x|^p is p(p-1)...(p-k+1) |x|^p / x^k
            const V P1 = p * P0 * rx, P2 = (p - 1) * P1 * rx, P3 = (p - 2) * P2 * rx, P4 = (p - 3) * P3 * rx;
            const V R1 = q * R0 * rx, R2 = (q - 1) * R1 * rx, R3 = (q - 2) * R2 * rx, R4 = (q - 3) * R3 * rx;
            const V g1 = (2.0 * th * P1 + R1) * rD;
            const V g2 = (2.0 * (P1 * P1 + th * P2) + R2) * rD;
            const V g3 = (2.0 * (3.0 * P1 * P2 + th * P3) + R3) * rD;
            const V g4 = (2.0 * (th * P4 + 4.0 * P1 * P3 + 3.0 * P2 * P2) + R4) * rD;
            for (std::size_t i = g.begin; i < g.end; ++i) {
                const auto& el = P.na_terms[i];
                const double b = el.b, bb1 = b * (b - 1), bb2 = bb1 * (b - 2), bb3 = bb2 * (b - 3), C = el.C;
                const V E = el.n * vexp(b * lnD - C * x2 - el.D * dtau * dtau);
                const V nd = delta * E;
                // Derivatives of Delta^b and of PSI, each relative to its own value
                const V G1 = b * g1, S1 = (-2 * C) * x;
                const V H1 = G1 + S1;
                F[0][u] += nd;
                F[1][u] += nd * H1 + E;
                if constexpr (K >= 2) {
                    const V G2 = b * g2 + bb1 * g1 * g1, S2 = (4 * C * C) * x2 - 2 * C;
                    const V H2 = G2 + 2.0 * G1 * S1 + S2;
                    F[2][u] += nd * H2 + 2.0 * E * H1;
                    if constexpr (K >= 3) {
                        const V G3 = b * g3 + (3 * bb1) * g1 * g2 + bb2 * g1 * g1 * g1;
                        const V S3 = x * (12 * C * C - (8 * C * C * C) * x2);
                        const V H3 = G3 + 3.0 * (G2 * S1 + G1 * S2) + S3;
                        F[3][u] += nd * H3 + 3.0 * E * H2;
                        if constexpr (K >= 4) {
                            const V g11 = g1 * g1;
                            const V G4 = b * g4 + bb1 * (4.0 * g1 * g3 + 3.0 * g2 * g2) + (6 * bb2) * g11 * g2 + bb3 * g11 * g11;
                            const V S4 = (16 * C * C * C * C) * x2 * x2 - (48 * C * C * C) * x2 + 12 * C * C;
                            const V H4 = G4 + 4.0 * (G3 * S1 + G1 * S3) + 6.0 * G2 * S2 + S4;
                            F[4][u] += nd * H4 + 4.0 * E * H3;
                        }
                    }
                }
                if constexpr (Tau) {
                    // Delta_tau = -2 theta, Delta_tautau = 2, Delta_deltatau = -2 P1
                    const V t1 = -2.0 * th * rD, t2 = 2.0 * rD, t11 = -2.0 * P1 * rD;
                    const D Q1 = -2 * el.D * dtau, Q2 = Q1 * Q1 - 2 * el.D;
                    const V Gt = b * t1, Ht = Gt + Q1;
                    const V Htt = b * t2 + bb1 * t1 * t1 + 2.0 * Q1 * Gt + Q2;
                    const V Gdt = b * t11 + bb1 * g1 * t1;
                    const V Hdt = Gdt + Gt * S1 + G1 * Q1 + S1 * Q1;
                    F[5][u] += nd * Ht;
                    F[6][u] += nd * Hdt + E * Ht;
                    F[7][u] += nd * Htt;
                }
            }
        }
    }
}

/// Coefficients of every slot for LANES different tau: what set_tau() does for one.  coef holds
/// (c0) or, if Tau, (c0, c5, c7) for each slot, U vectors each.
template <bool Tau>
inline void mixed_coefficients(const HelmholtzDensityBatch& P, const V* tau, double* coef) {
    constexpr std::size_t NC = Tau ? 3 : 1;
    std::fill(coef, coef + P.slot_column.size() * NC * LANES, 0.0);
    V lntau[U], rtau[U];
    for (std::size_t u = 0; u < U; ++u) {
        lntau[u] = vlog(tau[u]);
        rtau[u] = 1.0 / tau[u];
    }
    for (const auto& f : P.tau_factors) {
        V e[U], x1[U] = {}, x2[U] = {};  // the factor; tau^j (d/dtau)^j of its exponent without t*ln(tau)
        for (std::size_t u = 0; u < U; ++u) {
            V x = f.t * lntau[u];
            if (f.gaob) {
                const V dt = tau[u] - f.gamma2, rq = 1.0 / (f.gaob_b + f.beta2 * dt * dt);
                x += rq;
                if constexpr (Tau) {
                    const V dq = 2 * f.beta2 * dt * tau[u] * rq;
                    x1[u] = -dq * rq;
                    x2[u] = (2.0 * dq * dq - 2 * f.beta2 * tau[u] * tau[u] * rq) * rq;
                }
            } else if (!f.pure_power) {
                const V z = (f.m != 0) ? f.omega * vexp(f.m * lntau[u]) : V{};
                const V d2 = tau[u] - f.gamma2;
                x -= z + f.beta1 * (tau[u] - f.gamma1) + f.beta2 * d2 * d2;
                if constexpr (Tau) {
                    x1[u] = -f.m * z - (f.beta1 + 2 * f.beta2 * d2) * tau[u];
                    x2[u] = -f.m * (f.m - 1) * z - 2 * f.beta2 * tau[u] * tau[u];
                }
            }
            e[u] = vexp(x);
        }
        V e5[U], e7[U];
        if constexpr (Tau) {
            for (std::size_t u = 0; u < U; ++u) {
                e5[u] = e[u] * (f.t + x1[u]) * rtau[u];
                e7[u] = e[u] * (f.t * (f.t - 1) + 2 * f.t * x1[u] + x1[u] * x1[u] + x2[u]) * rtau[u] * rtau[u];
            }
        }
        for (std::size_t i = f.begin; i < f.end; ++i) {
            const auto& use = P.tau_uses[i];
            double* c = coef + use.slot * NC * LANES;
            for (std::size_t u = 0; u < U; ++u) {
                store(c + u * W, load(c + u * W) + use.wn * e[u]);
                if constexpr (Tau) {
                    store(c + LANES + u * W, load(c + LANES + u * W) + use.wn * e5[u]);
                    store(c + 2 * LANES + u * W, load(c + 2 * LANES + u * W) + use.wn * e7[u]);
                }
            }
        }
    }
}

/// One block of LANES densities.  K: highest pure delta derivative.  Tau: also (0,1), (1,1), (0,2).
/// out[q] for q in 0..K, then 5, 6, 7 if Tau.
/// Mixed: every lane has its own tau, from tau_ptr; coef is scratch for its coefficients.
template <int K, bool Tau, bool Mixed>
inline void block(const HelmholtzDensityBatch& P, const double* delta_ptr, const double* tau_ptr, double* coef, V* pw, V out[][U]) {
    V tau[U];
    if constexpr (Mixed) {
        for (std::size_t u = 0; u < U; ++u) {
            tau[u] = load(tau_ptr + u * W);
        }
        mixed_coefficients<Tau>(P, tau, coef);
    }
    constexpr std::size_t NQ = HelmholtzDensityBatch::coefs_per_slot;
    V delta[U];
    for (std::size_t u = 0; u < U; ++u) {
        delta[u] = load(delta_ptr + u * W);
    }
    // Table of powers of delta: integer ones by halving (error grows with log2 of the power)
    const auto nint = static_cast<std::size_t>(P.max_int_power);
    for (std::size_t u = 0; u < U; ++u) {
        pw[u] = broadcast(1.0);
        pw[U + u] = delta[u];
    }
    for (std::size_t k = 2; k <= nint; ++k) {
        const V *a = pw + (k / 2) * U, *b = pw + (k - k / 2) * U;
        for (std::size_t u = 0; u < U; ++u) {
            pw[k * U + u] = a[u] * b[u];
        }
    }
    if (!P.real_powers.empty()) {
        for (std::size_t u = 0; u < U; ++u) {
            const V L = vlog(delta[u]);
            for (std::size_t i = 0; i < P.real_powers.size(); ++i) {
                pw[(nint + 1 + i) * U + u] = vexp(P.real_powers[i] * L);
            }
        }
    }

    V S[NQ][U] = {};  // delta^k * (d/ddelta)^k, summed over groups
    for (const auto& g : P.groups) {
        // Q_k = sum_i coef_i d_i(d_i-1)...(d_i-k+1) delta^d_i; the tau-derivative sums likewise
        V Q[NQ][U] = {};
        for (std::size_t s = g.begin; s < g.end; ++s) {
            const V* x = pw + P.slot_column[s] * U;
            if constexpr (Mixed) {
                constexpr std::size_t NC = Tau ? 3 : 1;
                const double* c = coef + s * NC * LANES;
                const double d = P.slot_d[s];
                for (std::size_t u = 0; u < U; ++u) {
                    const V c0 = load(c + u * W) * x[u];
                    Q[0][u] += c0;
                    Q[1][u] += d * c0;
                    if constexpr (K >= 2) Q[2][u] += (d * (d - 1)) * c0;
                    if constexpr (K >= 3) Q[3][u] += (d * (d - 1) * (d - 2)) * c0;
                    if constexpr (K >= 4) Q[4][u] += (d * (d - 1) * (d - 2) * (d - 3)) * c0;
                    if constexpr (Tau) {
                        const V c5 = load(c + LANES + u * W) * x[u];
                        Q[5][u] += c5;
                        Q[6][u] += d * c5;
                        Q[7][u] += load(c + 2 * LANES + u * W) * x[u];
                    }
                }
                continue;
            }
            const double* c = P.coef.data() + s * NQ;
            for (int k = 0; k <= K; ++k) {
                for (std::size_t u = 0; u < U; ++u) {
                    Q[k][u] += c[k] * x[u];
                }
            }
            if constexpr (Tau) {
                for (std::size_t q = 5; q < 8; ++q) {
                    for (std::size_t u = 0; u < U; ++u) {
                        Q[q][u] += c[q] * x[u];
                    }
                }
            }
        }
        if (!g.has_exp) {
            for (std::size_t q = 0; q < NQ; ++q) {
                if (q > static_cast<std::size_t>(K) && !(Tau && q >= 5)) continue;
                for (std::size_t u = 0; u < U; ++u) {
                    S[q][u] += Q[q][u];
                }
            }
            continue;
        }
        const V* dl = pw + g.l_column * U;
        for (std::size_t u = 0; u < U; ++u) {
            const V y = g.c * dl[u], dx1 = delta[u] - g.eps1, dx2 = delta[u] - g.eps2;
            const V e = vexp(-y - g.eta1 * dx1 - g.eta2 * dx2 * dx2);
            // Product rule with E_m = delta^m (e^u)^(m)/e^u, as scaled_factors() in Helmholtz.cpp
            const V x1 = -g.l * y - (g.eta1 + 2 * g.eta2 * dx2) * delta[u];
            S[0][u] += e * Q[0][u];
            S[1][u] += e * (Q[1][u] + Q[0][u] * x1);
            if constexpr (K >= 2) {
                const V x2 = (-g.l * (g.l - 1)) * y - (2 * g.eta2) * delta[u] * delta[u];
                const V E2 = x1 * x1 + x2;
                S[2][u] += e * (Q[2][u] + 2.0 * Q[1][u] * x1 + Q[0][u] * E2);
                if constexpr (K >= 3) {
                    const V x3 = (-g.l * (g.l - 1) * (g.l - 2)) * y;
                    const V E3 = x1 * (x1 * x1 + 3.0 * x2) + x3;
                    S[3][u] += e * (Q[3][u] + 3.0 * (Q[2][u] * x1 + Q[1][u] * E2) + Q[0][u] * E3);
                    if constexpr (K >= 4) {
                        const V x4 = (-g.l * (g.l - 1) * (g.l - 2) * (g.l - 3)) * y;
                        const V x11 = x1 * x1;
                        const V E4 = x11 * (x11 + 6.0 * x2) + 4.0 * x1 * x3 + 3.0 * x2 * x2 + x4;
                        S[4][u] += e * (Q[4][u] + 4.0 * (Q[3][u] * x1 + Q[1][u] * E3) + 6.0 * Q[2][u] * E2 + Q[0][u] * E4);
                    }
                }
            }
            if constexpr (Tau) {
                S[5][u] += e * Q[5][u];
                S[6][u] += e * (Q[6][u] + Q[5][u] * x1);
                S[7][u] += e * Q[7][u];
            }
        }
    }
    for (std::size_t u = 0; u < U; ++u) {
        const V r = 1.0 / delta[u];
        V rk = r;
        out[0][u] = S[0][u];
        for (int k = 1; k <= K; ++k) {
            out[k][u] = S[k][u] * rk;
            rk = rk * r;
        }
        if constexpr (Tau) {
            out[5][u] = S[5][u];
            out[6][u] = S[6][u] * r;
            out[7][u] = S[7][u];
        }
    }
    if (!P.na_groups.empty()) {
        // Same offset from the critical point as ResidualHelmholtzNonAnalytic::all()
        const double eps10 = 10 * std::numeric_limits<double>::epsilon();
        if constexpr (Mixed) {
            V dtau[U];
            for (std::size_t u = 0; u < U; ++u) {
                const V d = tau[u] - 1.0, ad = d < 0.0 ? -d : d;
                dtau[u] = ad < eps10 ? broadcast((1.0 + eps10) - 1.0) : d;
            }
            nonanalytic<K, Tau>(P, delta, dtau, out);
        } else {
            double dtau[U];
            std::fill(dtau, dtau + U, ((std::abs(P.tau - 1) < eps10) ? 1.0 + eps10 : P.tau) - 1.0);
            nonanalytic<K, Tau>(P, delta, dtau, out);
        }
    }
}

template <int K, bool Tau, bool Mixed>
void run(const HelmholtzDensityBatch& P, const double* delta, const double* tau, double* coef, std::size_t N, double* const* out) {
    constexpr std::size_t NQ = HelmholtzDensityBatch::coefs_per_slot;
    V pw[HelmholtzDensityBatch_max_columns * U];  // evaluate() checks that the columns fit
    V F[NQ][U];
    std::size_t i = 0;
    for (; i + LANES <= N; i += LANES) {
        block<K, Tau, Mixed>(P, delta + i, Mixed ? tau + i : nullptr, coef, pw, F);
        for (std::size_t q = 0; q < NQ; ++q) {
            if (q > static_cast<std::size_t>(K) && !(Tau && q >= 5)) continue;
            for (std::size_t u = 0; u < U; ++u) {
                store(out[q] + i + u * W, F[q][u]);
            }
        }
    }
    if (i < N) {  // last, partial block: pad with its last density
        double din[LANES], tin[LANES] = {}, tmp[LANES];
        for (std::size_t j = 0; j < LANES; ++j) {
            din[j] = delta[std::min(i + j, N - 1)];
            if constexpr (Mixed) tin[j] = tau[std::min(i + j, N - 1)];
        }
        block<K, Tau, Mixed>(P, din, tin, coef, pw, F);
        for (std::size_t q = 0; q < NQ; ++q) {
            if (q > static_cast<std::size_t>(K) && !(Tau && q >= 5)) continue;
            std::memcpy(tmp, F[q], sizeof(tmp));
            std::memcpy(out[q] + i, tmp, (N - i) * sizeof(double));
        }
    }
}

template <bool Mixed>
void dispatch_mixed(const HelmholtzDensityBatch& P, const double* delta, const double* tau, double* coef, std::size_t N, int K, bool dtau,
                    double* const* out) {
    if (dtau) return run<2, true, Mixed>(P, delta, tau, coef, N, out);
    switch (K) {
        case 1:
            return run<1, false, Mixed>(P, delta, tau, coef, N, out);
        case 2:
            return run<2, false, Mixed>(P, delta, tau, coef, N, out);
        case 3:
            return run<3, false, Mixed>(P, delta, tau, coef, N, out);
        default:
            return run<4, false, Mixed>(P, delta, tau, coef, N, out);
    }
}
/// tau: one value per density, with coef as scratch; or null for the tau given to set_tau()
void dispatch(const HelmholtzDensityBatch& P, const double* delta, const double* tau, double* coef, std::size_t N, int K, bool dtau,
              double* const* out) {
    if (tau != nullptr) return dispatch_mixed<true>(P, delta, tau, coef, N, K, dtau, out);
    dispatch_mixed<false>(P, delta, nullptr, nullptr, N, K, dtau, out);
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-type-reinterpret-cast)
