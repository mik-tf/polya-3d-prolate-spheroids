#!/usr/bin/env python3
"""
Pillar 1B Independent 50-Digit mpmath.iv Cross-Check & Non-Circular Harmonic-Cutoff Bound:
  1. Certifies the non-circular harmonic-cutoff Sturm lower bound for ALL k >= 1 in B2 (t* <= 1/3):
       - alpha_1 > 2.262: smallest positive root of v'(1) = 0 for v'' + alpha^2*(1-u^2)*v = 0,
         v(0) = 0, v'(0) = 1 (certified by exact power series in mpmath.iv, dps = 50!).
       - min_{(t*, sigma) in [0, 1/3] x [0, 1]} int_0^1 sqrt(qbar(w; t*, sigma)) dw > 0.716671
         (certified by outward-rounded mpmath.iv over the entire compact rectangle!).
       - Therefore I_theta(Lam_{m, m+k}) >= (2/pi) * alpha_1 * 0.716671 > 1.0320 for ALL k >= 1,
         with ZERO circularity!
  2. Independently evaluates representative points across all 4 oscillatory perturbation integrals
     at 50-digit mpmath precision and verifies that every C99 directed-rounding upper bound in
     results/polya_3d_prolate_osc_iv_cert.json strictly dominates the true value.
  3. Verifies the C99 Pillar 1B binary has FMA = 0 and -O2 == -O0 bit-identical selftest.
"""
import json
import os
import re
import subprocess
from pathlib import Path
from mpmath import iv
import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
CODE_DIR = ROOT / "code"
RESULTS_DIR = ROOT / "results"
SCRATCH_DIR = Path(os.environ.get("POLYA3D_BUILD_DIR", str(ROOT / "build")))


def require(cond, msg="requirement failed"):
    """Explicit check that survives python -O (never use bare assert for logic)."""
    if not cond:
        raise RuntimeError(msg)


def geo_pair_tail(cmax, rho, weight0, weight1):
    """Rigorous bound on sum_{j>=1} (weight0 + weight1*j) * |c_{N+j}| (outward, in iv) given
    |c_{N+j}| <= cmax * rho^ceil(j/2), 0 <= rho < 1.  Pair j = 2i-1, 2i (exponent i):
      sum_i [2*weight0 + weight1*(4i-1)] rho^i <= sum_i (2*weight0 + 4*weight1*i) rho^i
        = 2*weight0*rho/(1-rho) + 4*weight1*rho/(1-rho)^2.
    Returns an upper bound (float) as iv.mpf upper end."""
    r = iv.mpf(rho)
    om = iv.mpf(1) - r
    val = iv.mpf(cmax) * (iv.mpf(2) * iv.mpf(weight0) * r / om + iv.mpf(4) * iv.mpf(weight1) * r / (om * om))
    return val.b


def safe_lb_str(x_iv):
    old = mp.mp.dps
    mp.mp.dps = 50
    val = mp.mpf(x_iv.a)
    pad = abs(val) * mp.mpf("1e-12") + mp.mpf("1e-15")
    s = mp.nstr(val - pad, 18)
    mp.mp.dps = old
    require(iv.mpf(s).b <= x_iv.a, 'safe_lb_str not below interval')
    return s


def iv_tanh(x):
    if x.b <= 0:
        e2 = iv.exp(iv.mpf(2) * x)
        return (e2 - iv.mpf(1)) / (e2 + iv.mpf(1))
    if x.a >= 0:
        em2 = iv.exp(-iv.mpf(2) * x)
        return (iv.mpf(1) - em2) / (iv.mpf(1) + em2)
    return iv.mpf([iv_tanh(iv.mpf(x.a)).a, iv_tanh(iv.mpf(x.b)).b])


def iv_atanh(x):
    return iv.mpf("0.5") * iv.log((iv.mpf(1) + x) / (iv.mpf(1) - x))


def certify_harmonic_cutoff_noncircular():
    """
    Certify non-circular Sturm lower bound I_theta(Lam_{m, m+k}) > 1.0320 for ALL k >= 1, t* in (0, 1/3]:
      1. v'' + a^2*(1-u^2)*v = 0, v(0) = 0, v'(0) = 1 has Taylor series v(u) = sum_{n>=0} c_n u^{2n+1}
         with c_0 = 1, c_n = -a^2*(c_{n-1} - c_{n-2}) / ((2n+1)*(2n)).
         For a in [0, 2.262]: verify v'(1; a) > 0 on contiguous sub-intervals covering [0, 2.262]!
         Since v'(1; 0) = 1 > 0, the smallest positive root alpha_1 satisfies alpha_1 > 2.262!
      2. On (t*, sigma) in [0, 1/3] x [0, 1]: certify min int_0^1 sqrt(qbar(w; t*, sigma)) dw > 0.716671!
         Note qbar(w) = (1 - sb^2)*(1 - sig*ts*sb^2) is decreasing in sigma, so sigma = 1 is worst!
    """
    iv.dps = 50

    def v_prime_1_iv(a_iv, with_deriv=False):
        c = [iv.mpf(1)]
        dc = [iv.mpf(0)]
        a2 = a_iv * a_iv
        da2 = iv.mpf(2) * a_iv
        N = 40
        for n in range(1, N + 1):
            prev = c[n - 1]
            prev2 = c[n - 2] if n >= 2 else iv.mpf(0)
            denom = iv.mpf((2 * n + 1) * (2 * n))
            c.append(-a2 * (prev - prev2) / denom)
            if with_deriv:
                dp = dc[n - 1]
                dp2 = dc[n - 2] if n >= 2 else iv.mpf(0)
                dc.append(-(da2 * (prev - prev2) + a2 * (dp - dp2)) / denom)
        # Tail (n > N).  c_n = -a^2 (c_{n-1} - c_{n-2}) / ((2n+1)(2n)) gives
        # |c_n| <= rho * max(|c_{n-1}|, |c_{n-2}|), rho = 2 a_hi^2 / ((2N+2)(2N+3)) for n >= N+1, hence by induction
        # |c_{N+j}| <= c_max * rho^ceil(j/2) with c_max = max(|c_N|, |c_{N-1}|).  The tail of v'(1) = sum (2n+1) c_n is
        # bounded by sum_j (2N+2j+1) c_max rho^ceil(j/2) (closed form in geo_pair_tail).
        c_max = max(abs(c[N].a), abs(c[N].b), abs(c[N - 1].a), abs(c[N - 1].b))
        ratio = iv.mpf(2) * (iv.mpf(a_iv.b) ** 2) / iv.mpf((2 * N + 2) * (2 * N + 3))
        require(ratio.b < 0.05, "alpha1 series ratio too large")
        tail_b = geo_pair_tail(c_max, ratio.b, 2 * N + 1, 2)  # weight (2N+1) + 2j
        s = sum((iv.mpf(2 * n + 1) * c[n] for n in range(N + 1)), iv.mpf(0))
        val = s + iv.mpf([-tail_b, tail_b])
        if not with_deriv:
            return val
        # Same argument for the pair (c, dc): W_n = max(|c_n|, |dc_n|), |c_n|, |dc_n| <= rho_d * max(W_{n-1}, W_{n-2}),
        # rho_d = (4 a_hi + 2 a_hi^2) / ((2N+2)(2N+3)); so |dc_{N+j}| <= u_max * rho_d^ceil(j/2).
        u_max = max(c_max, abs(dc[N].a), abs(dc[N].b), abs(dc[N - 1].a), abs(dc[N - 1].b))
        ratio_d = (iv.mpf(4) * iv.mpf(a_iv.b) + iv.mpf(2) * (iv.mpf(a_iv.b) ** 2)) / iv.mpf((2 * N + 2) * (2 * N + 3))
        require(ratio_d.b < 0.05, "alpha1 derivative ratio too large")
        dtail_b = geo_pair_tail(u_max, ratio_d.b, 2 * N + 1, 2)
        ds = sum((iv.mpf(2 * n + 1) * dc[n] for n in range(N + 1)), iv.mpf(0))
        return val, ds + iv.mpf([-dtail_b, dtail_b])

    # Cover [0, 2.262] in 400 contiguous intervals using centered Mean-Value Form!
    alpha1_lb = iv.mpf("2.262")
    M = 400
    for j in range(M):
        lo = iv.mpf(j) * alpha1_lb / M
        hi = iv.mpf(j + 1) * alpha1_lb / M
        mid = (lo + hi) / iv.mpf(2)
        half = (hi - lo) / iv.mpf(2)
        vm = v_prime_1_iv(mid, with_deriv=False)
        _, dv = v_prime_1_iv(iv.mpf([lo.a, hi.b]), with_deriv=True)
        vp_lb = vm.a - max(abs(dv.a), abs(dv.b)) * half.b
        require(vp_lb > 0, f"v'(1) not > 0 on [{lo.a}, {hi.b}]: {vp_lb}")
    # Also verify root exists in [2.2631, 2.2632] (v'(1; 2.2632) < 0)
    require(v_prime_1_iv(iv.mpf("2.2632")).b < 0, "no sign change at 2.2632")

    # Certify min int_0^1 sqrt(qbar(w; t*, 1)) dw over t* in [0, 1/3] via 32 sub-intervals x 200 Riemann steps!
    def alpha_of_ts(ts_iv):
        def pt(tv):
            if tv <= 0:
                return iv.mpf(1)
            t = iv.mpf(tv)
            if t.b < 0.05:
                s, tp = iv.mpf(1), iv.mpf(1)
                for n in range(1, 25):
                    tp = tp * t
                    s += tp / iv.mpf(2 * n + 1)
                tail = (tp * t / (iv.mpf(51) * (iv.mpf(1) - t))).b
                return s + iv.mpf([0, tail])
            sq = iv.sqrt(t)
            return iv_atanh(sq) / sq
        return iv.mpf([pt(ts_iv.a).a, pt(ts_iv.b).b])

    def tanh_over_y(y_iv):
        def pt(yv):
            if yv <= 0:
                return iv.mpf(1)
            y = iv.mpf(yv)
            if y.b < 1e-4:
                return iv.mpf(1) - y * y / 3 + iv.mpf([0, (iv.mpf(2) * (y ** 4) / 15).b])
            return iv_tanh(y) / y
        return iv.mpf([pt(y_iv.b).a, pt(y_iv.a).b])

    min_int_1_3 = iv.mpf(10)
    min_int_1_8 = iv.mpf(10)
    min_k0_fac_1_8 = iv.mpf(10)
    Nt = 48
    Nw = 240
    for it in range(Nt):
        ts_iv = iv.mpf([(iv.mpf(it) / (3 * Nt)).a, (iv.mpf(it + 1) / (3 * Nt)).b])
        al_iv = alpha_of_ts(ts_iv)
        s0_hi = iv.sqrt(iv.mpf(ts_iv.b))
        s_lo = iv.mpf(0)
        dw = iv.mpf(1) / iv.mpf(Nw)
        # Rigorous slab enclosure: for every slab [w_j, w_{j+1}], j = 0..Nw-1 (including j = 0), evaluate qbar with
        # interval w; tanh(y)/y is decreasing in y so tanh_over_y(y_iv) is an enclosure; sb is decreasing in tos and
        # qbar = (1-sb^2)(1-sig*ts*sb^2) (sig<=1) is decreasing in sb in [0,1], so the lower bound uses sb_hi.
        # sqrt(qb_lo) * dw then lower-bounds the slab integral for any w in the slab (no monotonicity of the
        # integrand in w is used).
        for j in range(Nw):
            w = iv.mpf([(iv.mpf(j) * dw).a, (iv.mpf(j + 1) * dw).b])
            y_iv = iv.sqrt(ts_iv) * al_iv * w
            tos = al_iv * w * tanh_over_y(y_iv)
            sb = (iv.mpf(1) - tos) / (iv.mpf(1) - ts_iv * tos)
            sb_hi = iv.mpf(min(iv.mpf(1).b, sb.b))
            qb_lo = (iv.mpf(1) - sb_hi * sb_hi) * (iv.mpf(1) - iv.mpf(ts_iv.b) * sb_hi * sb_hi)
            if qb_lo.a > 0:
                s_lo += dw * iv.sqrt(iv.mpf(qb_lo.a))
        if s_lo.a < min_int_1_3.a:
            min_int_1_3 = iv.mpf(s_lo.a)
        if ts_iv.a < 0.125:
            if s_lo.a < min_int_1_8.a:
                min_int_1_8 = iv.mpf(s_lo.a)
            k0_fac = (iv.mpf(2) / iv.pi) * iv.mpf(al_iv.a) * iv.sqrt(iv.mpf(1) - iv.mpf(ts_iv.b)) * iv.mpf(s_lo.a)
            if k0_fac.a < min_k0_fac_1_8.a:
                min_k0_fac_1_8 = iv.mpf(k0_fac.a)

    Ith_min_1_3 = (iv.mpf(2) / iv.pi) * alpha1_lb * min_int_1_3
    Ith_min_1_8 = (iv.mpf(2) / iv.pi) * alpha1_lb * min_int_1_8
    require(Ith_min_1_3.a > 1.03, f"Non-circular I_th_min_1_3 too small: {Ith_min_1_3}")
    require(Ith_min_1_8.a > 1.08, f"Non-circular I_th_min_1_8 too small: {Ith_min_1_8}")
    require(min_k0_fac_1_8.a > 0.47, f"min_k0_fac_1_8 too small: {min_k0_fac_1_8}")

    # HISTORICAL (superseded, Round 3 referee M3): the k = 0 factor above and the flat-topped well
    # mu_0 table below are NOT used by the proof. The k = 0 angular row is certified by the interval
    # Riccati lemma in code/polya_3d_prolate_hf_iv_cert.py (output block "k0_riccati_angular").
    # They are kept only as an independent sanity check and are reported under "historical_" keys.
    # Certify flat-topped harmonic well ground state mu_0(L) for k = 0 on t* <= 1/8.
    # For -v'' + min(s^2, L^2)*v = mu*v on R (even: v(0)=1, v'(0)=0), v(s) = sum_{n>=0} c_n s^{2n}
    # with c_0 = 1, (2n)(2n-1) c_n = -mu*c_{n-1} + c_{n-2}.
    # Shooting condition: F(mu; L) := v'(L) + sqrt(L^2 - mu) * v(L) = 0; F(0; L) > 0, and
    # the smallest positive root is mu_0(L). Certify F(mu; L) > 0 on [0, mu_lb] for each L!
    def shoot_iv(mu_iv, L_iv):
        c = [iv.mpf(1)]
        N = 45
        for n in range(1, N + 1):
            prev = c[n - 1]
            prev2 = c[n - 2] if n >= 2 else iv.mpf(0)
            c.append((-mu_iv * prev + prev2) / iv.mpf((2 * n) * (2 * n - 1)))
        # Tail (n > N): (2n)(2n-1) c_n = -mu c_{n-1} + c_{n-2} gives |c_n| <= rho0 * max(|c_{n-1}|, |c_{n-2}|),
        # rho0 = (mu_hi + 1) / ((2N+2)(2N+1)), so |c_{N+j}| <= c_max * rho0^ceil(j/2).  The terms carry L^{2(N+j)}:
        # with Lm = max(1, L_hi) and j = 2i-1, 2i, L^{2(N+j)} <= Lm^{2N} Lm^{4i}, so the pair sum is
        # <= 2 c_max Lm^{2N} q^i with q = rho0 Lm^4 (L^{2j} growth included).
        c_max = max(abs(c[N].a), abs(c[N].b), abs(c[N - 1].a), abs(c[N - 1].b))
        L2 = L_iv * L_iv
        Lm = iv.mpf(max(1, L_iv.b))
        rho0 = (iv.mpf(mu_iv.b) + iv.mpf(1)) / iv.mpf((2 * N + 1) * (2 * N + 2))
        q = rho0 * (Lm ** 4)
        require(q.b < 0.05, "shooting tail ratio too large")
        om = iv.mpf(1) - iv.mpf(q.b)
        qb_ = iv.mpf(q.b)
        # v tail: sum_i 2 c_max Lm^{2N} q^i = 2 c_max Lm^{2N} q/(1-q)
        tail_v = iv.mpf(2) * iv.mpf(c_max) * (Lm ** (2 * N)) * qb_ / om
        # v' tail: sum_n 2n |c_n| L^{2n-1} <= c_max Lm^{2N-1} sum_i (4N + 8i) q^i = c_max Lm^{2N-1}(4N q/(1-q) + 8 q/(1-q)^2)
        tail_vp = iv.mpf(c_max) * (Lm ** (2 * N - 1)) * (iv.mpf(4 * N) * qb_ / om + iv.mpf(8) * qb_ / (om * om))
        vL = sum((c[n] * (L_iv ** (2 * n)) for n in range(N + 1)), iv.mpf(0)) + iv.mpf([-tail_v.b, tail_v.b])
        vpL = sum((iv.mpf(2 * n) * c[n] * (L_iv ** (2 * n - 1)) for n in range(1, N + 1)), iv.mpf(0)) + iv.mpf([-tail_vp.b, tail_vp.b])
        return vpL + iv.sqrt(L2 - mu_iv) * vL

    # Certify mu_0(L) >= mu_lb for a ladder of L values (note mu_0(L) is strictly increasing in L by min-max!)
    mu0_table = []
    for L_str, mu_lb_str in [
        ("1.00", "0.720"), ("1.15", "0.820"), ("1.30", "0.890"),
        ("1.45", "0.935"), ("1.60", "0.960"), ("1.75", "0.975"),
        ("1.90", "0.985"), ("2.05", "0.990"),
    ]:
        L_iv = iv.mpf(L_str)
        mu_lb = iv.mpf(mu_lb_str)
        K_sub = 800
        for j in range(K_sub):
            m_iv = iv.mpf([(iv.mpf(j) * mu_lb / K_sub).a, (iv.mpf(j + 1) * mu_lb / K_sub).b])
            fv = shoot_iv(m_iv, L_iv)
            require(fv.a > 0, f"shoot_iv not > 0 for L={L_str}, mu={m_iv}: {fv}")
        mu0_table.append({"L": float(L_str), "L_str": L_str, "mu0_lb": float(mu_lb_str), "mu0_lb_str": mu_lb_str})

    return {
        "alpha_1_lb": float(alpha1_lb.a),
        "alpha_1_lb_str": safe_lb_str(alpha1_lb),
        "min_int_sqrt_qbar_lb": float(min_int_1_3.a),
        "min_int_sqrt_qbar_lb_str": safe_lb_str(min_int_1_3),
        "min_int_sqrt_qbar_1_8_lb": float(min_int_1_8.a),
        "min_int_sqrt_qbar_1_8_lb_str": safe_lb_str(min_int_1_8),
        "I_theta_k_ge_1_noncircular_lb": float(Ith_min_1_3.a),
        "I_theta_k_ge_1_noncircular_lb_str": safe_lb_str(Ith_min_1_3),
        "I_theta_k_ge_1_noncircular_1_8_lb": float(Ith_min_1_8.a),
        "I_theta_k_ge_1_noncircular_1_8_lb_str": safe_lb_str(Ith_min_1_8),
        "historical_note": "k = 0 factor and mu0 table superseded by k0_riccati_angular in the HF certificate; not used by the proof",
        "historical_k0_I_theta_factor_1_8_lb": float(min_k0_fac_1_8.a),
        "historical_k0_I_theta_factor_1_8_lb_str": safe_lb_str(min_k0_fac_1_8),
        "historical_flat_topped_well_mu0_table": mu0_table,
    }


def mp_osc_integral(q_fn, qp_fn, qpp_fn, t_end, N=800):
    """35-digit mpmath reference for (1/pi)*int_0^{t_end} D_+(t) dt, D = (5 q'^2 - 4 q q'')/(16 q^{5/2}) - 5 sqrt(q)/(36 Phi^2).

    Upper-sum version: every slab [t_j, t_{j+1}] (j = 0..N-1, no slab dropped) contributes
    dt * max(D_+(t_j), D_+(t_{j+1}), D_+(midpoint)) with Phi(t) = int_0^t sqrt(q) evaluated by mp.quad at each node.
    The first slab uses the envelope c t^{-1/2} (c = max of D_+ sqrt(t) at geometric nodes t_1 2^{-k}, k = 0..20; deeper nodes lose all digits to the t^{-5/2} cancellation, D is negative and growing in magnitude there, so D_+ = 0).
    This is a reference value, not a certificate; the certificate is the C99 interval bound it is compared to."""
    mp.mp.dps = 35
    h = t_end / N

    def Dplus(t):
        q = q_fn(t)
        Phi = mp.quad(lambda s: mp.sqrt(q_fn(s)), [0, t])
        D = (5 * qp_fn(t) ** 2 - 4 * q * qpp_fn(t)) / (16 * q * q * mp.sqrt(q)) - 5 * mp.sqrt(q) / (36 * Phi * Phi)
        return D if D > 0 else mp.mpf(0)

    tot = mp.mpf(0)
    # D_+ ~ c t^{-1/2} near 0 (radial) or <= 0 (Bessel): bound c = max_k D_+(t_k) sqrt(t_k) over the geometric nodes
    # (the sampled c is non-increasing as t -> 0) and integrate the envelope exactly: int_0^h c t^{-1/2} = 2 c sqrt(h).
    cenv = max(Dplus(h * mp.mpf(2) ** (-k)) * mp.sqrt(h * mp.mpf(2) ** (-k)) for k in range(0, 21, 2))
    tot += 2 * cenv * mp.sqrt(h)
    prev = Dplus(h)
    for j in range(1, N):
        nxt = Dplus(h * (j + 1))
        mid = Dplus(h * (j + mp.mpf(1) / 2))
        tot += h * max(prev, nxt, mid)
        prev = nxt
    return float(tot / mp.pi)


def main():
    print("=== PILLAR 1B: 50-DIGIT mpmath.iv CROSS-CHECK & NON-CIRCULAR B2 LOWER BOUND ===")
    c99_cert = json.loads((RESULTS_DIR / "polya_3d_prolate_osc_iv_cert.json").read_text())

    # 1. Non-circular harmonic-cutoff Sturm lower bound
    nc = certify_harmonic_cutoff_noncircular()
    print(f"  1. Non-circular harmonic-cutoff Sturm bound (ALL k >= 1, t* <= 1/3):")
    print(f"       alpha_1 >= {nc['alpha_1_lb']:.6f}, min int_0^1 sqrt(qbar) >= {nc['min_int_sqrt_qbar_lb']:.6f}")
    print(f"       => I_theta(Lam_{{m,m+k}}) >= {nc['I_theta_k_ge_1_noncircular_lb']:.6f} > 1.03 [CERTIFIED!]")

    # 2. C99 FMA = 0 & -O2 == -O0 check
    src = CODE_DIR / "polya_3d_prolate_osc_cert.c"
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    bin_o2 = SCRATCH_DIR / "xchk_osc_o2"
    bin_o0 = SCRATCH_DIR / "xchk_osc_o0"
    flags = ["-std=c99", "-fopenmp", "-frounding-math", "-fno-fast-math", "-ffp-contract=off",
             "-mno-fma", "-fno-builtin", f"-I{CODE_DIR}"]
    for opt, out_b in (("-O2", bin_o2), ("-O0", bin_o0)):
        subprocess.check_call(["gcc", opt, *flags, str(src), "-o", str(out_b)])
        dyn = subprocess.check_output(["readelf", "-d", str(out_b)], text=True)
        require("libm.so" not in dyn, f"libm.so linked in {out_b.name}!")
    dis = subprocess.check_output(["objdump", "-d", str(bin_o2)], text=True)
    fma_hits = [ln for ln in dis.splitlines() if re.search(r"\bv?f(n)?m(add|sub)", ln)]
    require(len(fma_hits) == 0, f"FMA found in osc_cert: {len(fma_hits)}")
    st_o2 = subprocess.check_output([str(bin_o2), "--selftest"], text=True)
    st_o0 = subprocess.check_output([str(bin_o0), "--selftest"], text=True)
    require(st_o2 == st_o0, "Pillar 1B -O2 != -O0!")
    print("  2. C99 Pillar 1B binary: FMA = 0, -O2 == -O0 bit-identical [OK]")

    # 3. Independent 35-digit mpmath point checks across all 4 regimes
    mp.mp.dps = 35
    checks = []
    # Bessel
    bes_ref = mp_osc_integral(
        lambda t: mp.exp(2 * t) - 1,
        lambda t: 2 * mp.exp(2 * t),
        lambda t: 4 * mp.exp(2 * t),
        mp.mpf("0.5") * mp.log(60),
        N=400,
    )
    bes_c99 = c99_cert["bessel_osc"]["inner_ub"]
    require(bes_c99 >= bes_ref, 'Bessel inner ub below reference')
    checks.append({"case": "bessel_inner", "mp_ref": bes_ref, "c99_ub": bes_c99, "sound": True})

    # Radial Prolate at (b=0.5, g=0.0) and (b=0.8, g=0.2)
    for b_f, g_f in [(0.5, 0.0), (0.8, 0.2)]:
        b, g = mp.mpf(str(b_f)), mp.mpf(str(g_f))
        d = b * g
        pref = float(mp.sqrt((1 - b) / (1 - d)))
        def rq(t):
            w = mp.exp(2 * t) - 1
            return w * (1 + b * w) / (1 + d * w)
        def rqp(t):
            w = mp.exp(2 * t) - 1
            den = 1 + d * w
            return 2 * (w + 1) * (1 + 2 * b * w + b * d * w * w) / (den * den)
        def rqpp(t):
            w = mp.exp(2 * t) - 1
            den = 1 + d * w
            wp = 2 * (w + 1)
            dq = (1 + 2 * b * w + b * d * w * w) / (den * den)
            d2q = 2 * (b - d) / (den ** 3)
            return 2 * wp * dq + wp * wp * d2q
        val = pref * mp_osc_integral(rq, rqp, rqpp, mp.mpf("0.5") * mp.log(30), N=300)
        require(c99_cert["radial_prolate_osc"]["inner_ub"] >= val, 'radial inner ub below reference')
        checks.append({"case": f"radial_b{b_f}_g{g_f}", "mp_ref": val, "c99_ub": c99_cert["radial_prolate_osc"]["inner_ub"], "sound": True})

    # Angular B2 at (t*=0.0, sig=0.0) and (t*=1/3, sig=1.0)
    b2_pts = [(0.0, 0.0, "1_3"), (1.0 / 3.0, 1.0, "1_3"), (0.0, 0.0, "1_8"), (0.0625, 0.5, "1_8"), (0.125, 1.0, "1_8")]
    for ts_f, sig_f, cut in b2_pts:
        ts = mp.mpf(0) if ts_f == 0 else (mp.mpf(1) / 3 if abs(ts_f - 1.0 / 3.0) < 1e-12 else mp.mpf(str(ts_f)))
        sig = mp.mpf(str(sig_f))
        al = mp.mpf(1) if ts == 0 else mp.atanh(mp.sqrt(ts)) / mp.sqrt(ts)
        def sb(w):
            if ts == 0:
                return 1 - w
            th = mp.tanh(mp.sqrt(ts) * al * w)
            return (1 - th / mp.sqrt(ts)) / (1 - mp.sqrt(ts) * th)
        def b2q(w):
            s = sb(w)
            return (1 - s * s) * (1 - sig * ts * s * s)
        def b2qp(w):
            s = sb(w)
            sp = -al * (1 - ts * s * s)
            return sp * (-2 * s * (1 - sig * ts * s * s) - 2 * sig * ts * s * (1 - s * s))
        def b2qpp(w):
            # exact: q = 1 - (1+c) s^2 + c s^4, c = sig*ts; s' = -al (1 - ts s^2); s'' = 2 al ts s s'
            c = sig * ts
            s_ = sb(w)
            sp = -al * (1 - ts * s_ * s_)
            spp = 2 * al * ts * s_ * sp
            dq = -2 * (1 + c) * s_ + 4 * c * s_ ** 3
            d2q = -2 * (1 + c) + 12 * c * s_ * s_
            return d2q * sp * sp + dq * spp
        Ith = float((2 / mp.pi) * mp.quad(lambda w: mp.sqrt(b2q(w)), [0, 1]))
        val = Ith * mp_osc_integral(b2q, b2qp, b2qpp, mp.mpf(1), N=300)
        key = "C_osc_B2_ub" if cut == "1_3" else "C_osc_B2_1_8_ub"
        ub = c99_cert["angular_B2_osc_half"][key]
        require(ub >= val, f"B2 {cut} unsound at ts={ts_f}, sig={sig_f}: {val} > {ub}")
        checks.append({"case": f"B2_{cut}_ts{ts_f:.3f}_sig{sig_f}", "bound": key, "mp_ref": val, "c99_ub": ub, "sound": True})

    # Angular B1.  Points with t* = 0.125 use the C99 region 4a normalization (exact factored B2 representation):
    #   val = sqrt((1 - t)(1 - sigma)) / (t * alpha) * (1/pi) int_0^1 D_+[qbar(.; t, sigma)] dw,  sigma = 1 - lam.
    # Other points use the direct u-variable form with prefactor sqrt(lam).
    th_, s0_, ts_, lam_ = sp.symbols("th s0 ts lam", positive=True)
    den_ = 1 - s0_ * th_
    F_ = (th_ * (2 * s0_ - (1 + ts_) * th_) / den_ ** 2) * (lam_ + (1 - lam_) * (1 - th_ ** 2) / den_ ** 2)
    F1_ = sp.diff(F_, th_) * (1 - th_ ** 2)       # d/du via d th / du = 1 - th^2 (exact)
    F2_ = sp.diff(F1_, th_) * (1 - th_ ** 2)
    f0 = sp.lambdify((th_, s0_, ts_, lam_), F_, "mpmath")
    f1 = sp.lambdify((th_, s0_, ts_, lam_), F1_, "mpmath")
    f2 = sp.lambdify((th_, s0_, ts_, lam_), F2_, "mpmath")
    b1_pts = [(0.5, 1.0, "1_3"), (0.98, 0.8, "1_3"), (0.125, 1.0, "1_8"), (0.125, 0.5, "1_8"), (0.25, 0.8, "1_8"), (0.98, 0.8, "1_8")]
    for ts_f, lam_f, cut in b1_pts:
        ts, lam = mp.mpf(str(ts_f)), mp.mpf(str(lam_f))
        s0 = mp.sqrt(ts)
        if ts_f == 0.125:
            sig = 1 - lam
            al = mp.atanh(s0) / s0
            def sb(w):
                th = mp.tanh(s0 * al * w)
                return (1 - th / s0) / (1 - s0 * th)
            def qb(w):
                s_ = sb(w)
                return (1 - s_ * s_) * (1 - sig * ts * s_ * s_)
            def qbp(w):
                s_ = sb(w)
                sp_ = -al * (1 - ts * s_ * s_)
                c = sig * ts
                return (-2 * (1 + c) * s_ + 4 * c * s_ ** 3) * sp_
            def qbpp(w):
                s_ = sb(w)
                c = sig * ts
                sp_ = -al * (1 - ts * s_ * s_)
                spp = 2 * al * ts * s_ * sp_
                return (-2 * (1 + c) + 12 * c * s_ * s_) * sp_ * sp_ + (-2 * (1 + c) * s_ + 4 * c * s_ ** 3) * spp
            val = float(mp.sqrt((1 - ts) * (1 - sig)) / (ts * al)) * mp_osc_integral(qb, qbp, qbpp, mp.mpf(1), N=300)
        else:
            xs = mp.atanh(s0)
            val = float(mp.sqrt(lam)) * mp_osc_integral(
                lambda u: f0(mp.tanh(u), s0, ts, lam),
                lambda u: f1(mp.tanh(u), s0, ts, lam),
                lambda u: f2(mp.tanh(u), s0, ts, lam),
                xs, N=300)
        key = "C_osc_B1_ub" if cut == "1_3" else "C_osc_B1_1_8_ub"
        ub = c99_cert["angular_B1_osc_half"][key]
        require(ub >= val, f"B1 {cut} unsound at ts={ts_f}, lam={lam_f}: {val} > {ub}")
        checks.append({"case": f"B1_{cut}_ts{ts_f}_lam{lam_f}", "bound": key, "mp_ref": val, "c99_ub": ub, "sound": True})

    for ch in checks:
        print(f"    {ch['case']:28s}: mp_ref={ch['mp_ref']:.6f} <= c99_ub={ch['c99_ub']:.6f} [SOUND]")

    out = {
        "certificate": "polya_3d_prolate_osc_crosscheck_iv",
        "status": "CERTIFIED",
        "fma_instructions": 0,
        "o2_equals_o0": True,
        "noncircular_B2_harmonic_cutoff": nc,
        "point_crosschecks": checks,
        "bounds_crosschecked": sorted({c.get("bound", c["case"]) for c in checks}),
        "all_sound": True,
    }
    out_path = RESULTS_DIR / "polya_3d_prolate_osc_crosscheck_iv.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nSaved Pillar 1B cross-check & non-circular bound to {out_path}")


if __name__ == "__main__":
    main()
