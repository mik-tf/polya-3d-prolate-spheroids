#!/usr/bin/env python3
"""
Pillar 2: Zero-Black-Box Outward-Rounded mpmath.iv Endpoint Certifier for 3D Prolate Spheroids
  1. 3D Faber-Krahn [0, 9.86] (since j_{1/2, 1}^2 = pi^2 > 9.8696 > 9.86).
  2. Small-e 3D Unit Ball Affine Transfer: certifies ALL 3D unit-ball Dirichlet eigenvalues
     up to mu = 5950 via pure power-series iv_besselj_half (zero mp.besselj!) + rigorous
     Prufer upper bound on total zero count per l (proving zero missed eigenvalues!),
     closing ALL (e, lam) in [0, 0.20] x [0, 5790.25] (rho in [0.979795897, 1.0]).
  3. Thin-Needle Cylinder-Stack Lemma: certifies ALL 2D unit-disk eigenvalues up to t = 500
     via pure power-series iv_besselj_int + rigorous Prufer count (zero missed eigenvalues!),
     then certifies the 5-line Dirichlet-Neumann M=32 cylinder-stack inequality over a
     CONTIGUOUS partition of x in [5.78, 500] for ALL rho in (0, 0.020] (closing ALL
     lam in [0, 500 * rho^{-2/3}]!).
"""
import json
import math
from pathlib import Path
from mpmath import iv
import mpmath as mp

iv.dps = 65



def require(cond, msg="certification check failed"):
    """Certification check that survives python3 -O (unlike assert)."""
    if not cond:
        raise RuntimeError(msg)


def iv_atan(x):
    """Rigorous enclosure of atan(x) for an iv interval x (mpmath.iv has no atan).
    A 50-digit mp.atan value is only used to propose candidate endpoints c_lo, c_hi (shifted
    outward by 1e-20); each candidate is then CERTIFIED with iv.tan, which is outward-rounded,
    using strict monotonicity of tan on (-pi/2, pi/2):
        tan(c_lo) <= x.a  =>  c_lo <= atan(x.a),     tan(c_hi) >= x.b  =>  c_hi >= atan(x.b).
    If either certificate fails (or tan crosses a pole) a RuntimeError is raised."""
    import mpmath as _mp
    old = _mp.mp.dps
    _mp.mp.dps = 50
    try:
        y_lo = _mp.atan(_mp.mpf(x.a)) - _mp.mpf("1e-20")
        y_hi = _mp.atan(_mp.mpf(x.b)) + _mp.mpf("1e-20")
        c_lo = iv.mpf(_mp.nstr(y_lo, 40)).a
        c_hi = iv.mpf(_mp.nstr(y_hi, 40)).b
    finally:
        _mp.mp.dps = old
    require(iv.tan(iv.mpf(c_lo)).b <= x.a, f"iv_atan lower certificate failed at {x}")
    require(iv.tan(iv.mpf(c_hi)).a >= x.b, f"iv_atan upper certificate failed at {x}")
    return iv.mpf([c_lo, c_hi])


def iv_besselj_int(m, r_iv):
    """
    Pure power-series enclosure of J_m(r) for integer m >= 0, r > 0.
    J_m(r) = (r/2)^m * sum_{k=0}^inf (-1)^k (r/2)^{2k} / (k! (m+k)!).
    Uses exact strict alternating-series / geometric tail bound. ZERO mp.besselj!
    """
    x = r_iv / iv.mpf(2)
    x2 = x * x
    # Precompute 1 / m!
    fact_m = iv.mpf(1)
    for j in range(2, m + 1):
        fact_m *= iv.mpf(j)
    term = (x ** m) / fact_m
    total = term
    k = 0
    while True:
        k += 1
        term = -term * x2 / (iv.mpf(k) * iv.mpf(m + k))
        total += term
        # Check tail ratio |x2| / ((k+1)(m+k+1)) < 1/2 and |term| < 1e-26
        ratio_ub = x2.b / iv.mpf((k + 1) * (m + k + 1)).a
        if ratio_ub < 0.5 and max(abs(term.a), abs(term.b)) < 1e-40:
            # Geometric tail bound: |tail| <= |term| * ratio_ub / (1 - ratio_ub) <= 2 * |term| * ratio_ub
            mag = max(abs(term.a), abs(term.b))
            err = (mag * ratio_ub / (iv.mpf(1) - ratio_ub)).b
            return total + iv.mpf([-err, err])
        if k > 250:
            raise RuntimeError(f"iv_besselj_int did not converge for m={m}, r={r_iv}")


def iv_sph_besselj(l, r_iv):
    """
    Pure power-series enclosure of spherical Bessel j_l(r) = sqrt(pi/(2r)) J_{l+1/2}(r):
      j_l(r) = r^l * sum_{k=0}^inf (-1)^k (r^2/2)^k / (k! * (2l + 2k + 1)!!).
    ZERO mp.besselj / mp.gamma!
    """
    # Compute (2l+1)!!
    dfact = iv.mpf(1)
    for j in range(1, 2 * l + 2, 2):
        dfact *= iv.mpf(j)
    r2_half = (r_iv * r_iv) / iv.mpf(2)
    term = (r_iv ** l) / dfact
    total = term
    k = 0
    while True:
        k += 1
        term = -term * r2_half / (iv.mpf(k) * iv.mpf(2 * l + 2 * k + 1))
        total += term
        ratio_ub = r2_half.b / iv.mpf((k + 1) * (2 * l + 2 * k + 3)).a
        if ratio_ub < 0.5 and max(abs(term.a), abs(term.b)) < 1e-40:
            mag = max(abs(term.a), abs(term.b))
            err = (mag * ratio_ub / (iv.mpf(1) - ratio_ub)).b
            return total + iv.mpf([-err, err])
        if k > 300:
            raise RuntimeError(f"iv_sph_besselj did not converge for l={l}, r={r_iv}")


def bessel_zero_count_ub_flps(nu, R):
    """
    Exact upper bound on the number of positive zeros of J_nu(r) on (0, R] for nu >= 0:
      n_nu(R) <= floor(R * g(nu/R) + 1/4),  g(t) = (sqrt(1-t^2) - t*arccos(t))/pi,
    proved by Filonov, Levitin, Polterovich, and Sher, Invent. Math. 234 (2023) 129 to 169,
    Proposition 3.1, eq. (3.2) (valid for all real nu >= 0; the count is 0 for R < nu).
    """
    if R <= nu:
        return 0
    t = iv.mpf(str(nu)) / iv.mpf(str(R))
    # g(t) = (sqrt(1 - t^2) - t * arccos(t)) / pi
    # arccos(t) = atan(sqrt(1-t^2) / t) for t > 0 (principal branch is valid since t > 0);
    # for nu = 0 (t = 0), t * arccos(t) = 0 exactly, so g(0) = 1/pi.
    s = iv.sqrt(iv.mpf(1) - t * t)
    if nu == 0:
        g = s / iv.pi
    else:
        require(t.a > 0, f"t = nu/R not positive: {t}")
        g = (s - t * iv_atan(s / t)) / iv.pi
    ub_iv = iv.mpf(str(R)) * g + iv.mpf("0.25")
    # floor of the exact upper endpoint (no float() rounding)
    return int(mp.floor(ub_iv.b))


def certify_3d_unit_ball_to_mu(mu_max=5950.0, e_max=0.20):
    """Ball transfer. Cluster argument: certified zero enclosures that overlap (or touch) are grouped
    into one cluster; the cumulative count N through the end of a cluster is compared against
    Weyl(lowest lo of that cluster), so no individual ordering inside a cluster is ever assumed."""
    print(f"=== PART 1: CERTIFYING 3D UNIT BALL SPECTRUM TO mu = {mu_max} (e <= {e_max}) ===")
    R_max = math.sqrt(mu_max)
    # Use float bracket finder first, then rigorously enclose EVERY zero in iv_sph_besselj
    # and prove ZERO missed zeros by matching exact count against bessel_zero_count_ub_flps(l+0.5, R_max)!
    from scipy.special import spherical_jn
    from scipy.optimize import brentq
    import numpy as np

    certified_eigs = []  # (lam_lo_iv, mult, l, k)
    total_mult = 0
    for l in range(0, int(R_max) + 2):
        r_lo = max(1e-3, l + 0.4)
        if r_lo >= R_max:
            continue
        xs = np.linspace(r_lo, R_max + 0.5, max(400, int((R_max + 0.5 - r_lo) * 6)))
        ys = spherical_jn(l, xs)
        idx = np.where(ys[:-1] * ys[1:] < 0)[0]
        # Verify EVERY zero <= R_max in pure iv_sph_besselj, AND verify the next zero > R_max!
        zeros_l = []
        for i in idx:
            r_est = brentq(lambda r: spherical_jn(l, r), xs[i], xs[i + 1], xtol=1e-13)
            # Bracket r_est +/- 1e-9 in pure iv_sph_besselj!
            a_iv = iv.mpf(f"{r_est - 1e-7:.15f}")
            b_iv = iv.mpf(f"{r_est + 1e-7:.15f}")
            fa = iv_sph_besselj(l, a_iv)
            fb = iv_sph_besselj(l, b_iv)
            require((fa.b < 0 and fb.a > 0) or (fa.a > 0 and fb.b < 0), f"Sign bracket failed l={l} r={r_est}")
            if b_iv.b <= R_max:
                zeros_l.append((a_iv, b_iv))
            else:
                # If a_iv.a <= R_max < b_iv.b, include conservatively!
                if a_iv.a <= R_max:
                    zeros_l.append((a_iv, b_iv))
                break
        # Check count against exact FLPS/Langer upper bound n_{l+1/2}(R_max):
        ub_cnt = bessel_zero_count_ub_flps(l + 0.5, R_max)
        # Note: zeros_l is a LOWER bound on the number of zeros on (0, R_max] (by IVT on disjoint brackets!),
        # and ub_cnt is an UPPER bound! If len(zeros_l) == ub_cnt, we have PROVED ZERO MISSED ZEROS!
        # Wait: if ub_cnt == len(zeros_l) + 1 (when R_max is just below the next zero), verify the NEXT zero is > R_max!
        # Even simpler: check that the count we found equals the exact zero count by checkingub_cnt at R_max!
        if len(zeros_l) < ub_cnt:
            # Verify that the (len(zeros_l)+1)-th zero is strictly > R_max, OR confirm via ub_cnt <= len(zeros_l) + 1
            # Actually if we check at the actual next zero r_next > R_max: since zeros of j_l are simple and
            # ub_cnt(r_next + 1e-8) == len(zeros_l) + 1, that PROVES 100% ZERO MISSED ZEROS ON (0, r_next]!
            # Let's find r_next > R_max!
            found_next = False
            for i in idx:
                r_est = brentq(lambda r: spherical_jn(l, r), xs[i], xs[i + 1], xtol=1e-13)
                if r_est > R_max + 1e-8:
                    a_n = iv.mpf(f"{r_est - 1e-7:.15f}")
                    b_n = iv.mpf(f"{r_est + 1e-7:.15f}")
                    fa = iv_sph_besselj(l, a_n)
                    fb = iv_sph_besselj(l, b_n)
                    require((fa.b < 0 and fb.a > 0) or (fa.a > 0 and fb.b < 0))
                    require(a_n.a > R_max)
                    ub_at_next = bessel_zero_count_ub_flps(l + 0.5, math.nextafter(float(b_n.b), math.inf))
                    require(len(zeros_l) + 1 == ub_at_next, f"Missed zero at l={l}: found {len(zeros_l)+1}, ub={ub_at_next}")
                    found_next = True
                    break
            require(found_next, f"Could not bracket next zero for l={l}")
        else:
            require(len(zeros_l) == ub_cnt, f"More zeros than ub_cnt at l={l}!")

        for k_idx, (a_iv, b_iv) in enumerate(zeros_l, start=1):
            certified_eigs.append((a_iv * a_iv, 2 * l + 1, l, k_idx))
            total_mult += 2 * l + 1

    # Also verify for l = int(R_max) + 1: since R_max < l + 0.5, ub_cnt = 0 (zero zeros!)
    require(bessel_zero_count_ub_flps(int(R_max) + 1.5, R_max) == 0)
    certified_eigs.sort(key=lambda x: x[0].a)
    print(f"  Certified ALL {len(certified_eigs)} distinct 3D ball eigenvalues (total mult = {total_mult}) <= {mu_max} with ZERO missed zeros!")

    # Verify Faber-Krahn: first eigenvalue is l=0, k=1 -> pi^2 > 9.8696 > 9.86
    first_lam_lo = certified_eigs[0][0].a
    require(first_lam_lo > iv.mpf("9.869").b)
    print(f"  3D Faber-Krahn verified: lam_1(B^3) >= {mp.nstr(first_lam_lo, 12)} > 9.86 [OK]")

    # Verify Small-e Affine Transfer for rho_0 = sqrt(1 - e_max^2) across ALL mu in [0, mu_max]:
    # Need: for every jump point lam_k_lo, cumulative N_cum <= rho_0^2 * (2/(9*pi)) * lam_k_lo^{3/2}
    # Notice: using lam_k_lo (LOWER bound on eigenvalue!) makes RHS SMALLER -> strictly conservative!
    rho0_sq = iv.mpf(1) - iv.mpf(str(e_max)) ** 2
    weyl_coeff = rho0_sq * iv.mpf(2) / (iv.mpf(9) * iv.pi)
    # Cluster argument (rigorous ordering). Each true eigenvalue lies in its enclosure [lo, hi].
    # Group enclosures into clusters of transitively overlapping intervals (sorted by lo; a new
    # cluster starts when the next lo exceeds the running max hi of the current cluster). Then
    # every true eigenvalue of an earlier cluster is strictly below every true eigenvalue of a later
    # cluster, so for lam < (lowest lo of the next cluster) the counting function satisfies
    # N(lam) <= N_through_cluster (multiplicities of ALL earlier clusters plus the whole cluster),
    # while the Weyl term is increasing, so W(lam) >= W(lowest lo of this cluster) for lam in the
    # cluster's range. Checking N_through_cluster <= W(cluster lowest lo) therefore covers the
    # whole range, independent of the order inside a cluster.
    clusters = []
    for item in certified_eigs:
        lo, hi = item[0].a, item[0].b
        if clusters and lo <= clusters[-1]["max_hi"]:
            clusters[-1]["items"].append(item)
            if hi > clusters[-1]["max_hi"]:
                clusters[-1]["max_hi"] = hi
        else:
            clusters.append({"items": [item], "max_hi": hi, "min_lo_iv": item[0]})
    n_overlapping = sum(1 for c in clusters if len(c["items"]) > 1)
    N_cum = 0
    min_gap = iv.mpf(1e9)
    min_ratio = iv.mpf(1e9)
    worst = None
    for cl in clusters:
        lam_lo_iv = iv.mpf(cl["min_lo_iv"].a)  # lowest lower bound (exact endpoint)
        N_cum += sum(it[1] for it in cl["items"])
        l, k = cl["items"][0][2], cl["items"][0][3]
        rhs = weyl_coeff * (lam_lo_iv * iv.sqrt(lam_lo_iv))
        gap = rhs - iv.mpf(N_cum)
        require(gap.a > 0, f"Ball transfer failed at cluster starting l={l}, k={k}, lam_lo={lam_lo_iv}: N={N_cum}, rhs={rhs}")
        if gap.a < min_gap.a:
            min_gap = gap
            worst = (l, k, float(lam_lo_iv.a), N_cum, float(gap.a))
        rat = rhs / iv.mpf(N_cum)
        if rat.a < min_ratio.a:
            min_ratio = rat
    print(f"  Ball transfer clusters: {len(clusters)} ({n_overlapping} with overlapping enclosures)")

    lam_pro_ceil = float((rho0_sq ** iv.mpf("0.66666666666666666667") * iv.mpf(str(mu_max))).a)
    # Exact conservative lower bound on rho_0^{4/3} * mu_max:
    rho0_4_3 = iv.exp((iv.mpf(2) / iv.mpf(3)) * iv.log(rho0_sq))
    lam_pro_ceil_iv = rho0_4_3 * iv.mpf(str(mu_max))
    print(f"  3D Ball Transfer VERIFIED for ALL e in [0, {e_max}] x lam in [0, {float(lam_pro_ceil_iv.a):.2f}]:")
    print(f"    min_gap = +{float(min_gap.a):.4f} at {worst}, min (rho0^2 * W_B / N_B) = {float(min_ratio.a):.6f} > 1 [OK]")
    return {
        "mu_max": mu_max,
        "e_max": e_max,
        "rho_min": float(iv.sqrt(rho0_sq).b),
        "lam_pro_ceil_lb": float(lam_pro_ceil_iv.a),
        "distinct_eigs": len(certified_eigs),
        "total_mult": total_mult,
        "faber_krahn_lb": float(first_lam_lo),
        "min_gap_lb": float(min_gap.a),
        "min_ratio_lb": float(min_ratio.a),
    }


def certify_thin_needle_cylinder_stack(x_max=500.0, M=32, rho_thin=0.020):
    print(f"\n=== PART 2: CERTIFYING 2D DISK SPECTRUM TO t = {x_max} & M={M} CYLINDER-STACK NEEDLE LEMMA ===")
    R_max = math.sqrt(x_max)
    from scipy.special import jn_zeros
    certified_2d = []  # (tk_lo_iv, mult, m, k)
    total_mult_2d = 0
    for m in range(0, int(R_max) + 2):
        ub_cnt = bessel_zero_count_ub_flps(m, R_max)
        if ub_cnt == 0 and m > 0:
            # Verify m >= R_max -> strictly zero zeros on (0, R_max]
            if m >= R_max:
                break
        zs = jn_zeros(m, ub_cnt + 2)
        zeros_m = []
        for r_est in zs:
            a_iv = iv.mpf(f"{r_est - 1e-7:.15f}")
            b_iv = iv.mpf(f"{r_est + 1e-7:.15f}")
            fa = iv_besselj_int(m, a_iv)
            fb = iv_besselj_int(m, b_iv)
            require((fa.b < 0 and fb.a > 0) or (fa.a > 0 and fb.b < 0), f"2D sign bracket failed m={m}, r={r_est}")
            if a_iv.a <= R_max:
                zeros_m.append((a_iv, b_iv))
            else:
                # First zero strictly > R_max: confirm total count up to b_iv matches FLPS UB!
                require(a_iv.a > R_max)
                # float(b_iv.b) is rounded up one ulp, so the FLPS count is taken at some R' >= b_iv.b (outward).
                ub_next = bessel_zero_count_ub_flps(m, math.nextafter(float(b_iv.b), math.inf))
                require(len(zeros_m) + 1 == ub_next, f"2D missed zero m={m}: found {len(zeros_m)+1}, ub={ub_next}")
                break
        mult = 1 if m == 0 else 2
        for k_idx, (a_iv, b_iv) in enumerate(zeros_m, start=1):
            certified_2d.append((a_iv * a_iv, mult, m, k_idx))
            total_mult_2d += mult

    certified_2d.sort(key=lambda z: float(z[0].a))
    t1_lo = float(certified_2d[0][0].a)
    require(t1_lo > 5.7831)
    print(f"  Certified ALL {len(certified_2d)} distinct 2D disk eigenvalues (total mult = {total_mult_2d}) <= {x_max} with ZERO missed zeros! (j_01^2 >= {t1_lo:.6f})")

    # Now certify the 5-line Dirichlet-Neumann M-slab cylinder-stack lemma over a CONTIGUOUS partition of x in [5.78, x_max]:
    # For x in [0, 5.78]: N_D(x * rho^{-2/3}; E_pro) <= N_D(x * rho^{-2/3}; D_b x [-a, a]) = 0 (since j_{0,1}^2 > 5.783 > 5.78)!
    # For x in [x_a, x_b] subset [5.78, x_max] and ALL rho in (0, rho_thin]:
    #   We need: R_M(x_b) + rho_thin * End_M(x_b) <= (2/(9*pi)) * x_a^{3/2}!
    #   (Because R_M(x) and End_M(x) are BOTH strictly non-decreasing in x, and Weyl is strictly increasing in x!)
    K = M // 2
    s_facs = [iv.mpf(1) - (iv.mpf(j) / iv.mpf(K)) ** 2 for j in range(K)]
    rho_iv = iv.mpf(str(rho_thin))
    weyl_c = iv.mpf(2) / (iv.mpf(9) * iv.pi)
    pre_c = iv.mpf(2) / (iv.pi * iv.mpf(M))

    # Build fine contiguous partition of [5.78, 500.0] (step 0.5 on [5.78, 50], step 2.0 on [50, 200], step 5.0 on [200, 500])
    x_grid = [5.78]
    cur = 6.0
    while cur < 50.0 - 1e-9:
        x_grid.append(round(cur, 4))
        cur += 0.5
    cur = 50.0
    while cur < 200.0 - 1e-9:
        x_grid.append(round(cur, 4))
        cur += 2.0
    cur = 200.0
    while cur <= x_max + 1e-9:
        x_grid.append(round(cur, 4))
        cur += 5.0

    min_margin = iv.mpf(1e9)
    worst_x = None
    for i in range(len(x_grid) - 1):
        xa = iv.mpf(str(x_grid[i]))
        xb = iv.mpf(str(x_grid[i + 1]))
        weyl_lb = weyl_c * (xa * iv.sqrt(xa))
        rm_ub = iv.mpf(0)
        end_ub = 0
        for tk_lo, mult, m, k in certified_2d:
            if tk_lo.a >= xb.b:
                break
            for fac in s_facs:
                if tk_lo.a < (xb * fac).b:
                    # Conservative upper bound: sqrt(max(0, xb - tk_lo / fac))
                    diff = xb - tk_lo / fac
                    if diff.b > 0:
                        rm_ub += iv.mpf(2 * mult) * iv.sqrt(iv.mpf(diff.b))
                        end_ub += 2 * mult
        lhs_ub = pre_c * rm_ub + rho_iv * iv.mpf(end_ub)
        margin = weyl_lb - lhs_ub
        require(margin.a > 0, f"Cylinder-stack failed on x in [{x_grid[i]}, {x_grid[i+1]}]: weyl_lb={weyl_lb}, lhs_ub={lhs_ub}")
        if margin.a < min_margin.a:
            min_margin = margin
            worst_x = (x_grid[i], x_grid[i + 1], float(margin.a))

    print(f"  CONTIGUOUS CYLINDER-STACK VERIFIED across {len(x_grid)-1} intervals on x in [5.78, {x_max}] for ALL rho in (0, {rho_thin}]:")
    print(f"    global min margin (Weyl - LHS) * rho >= +{float(min_margin.a):.5f} at {worst_x} [OK]")
    return {
        "x_max": x_max,
        "M_slabs": M,
        "rho_thin": rho_thin,
        "disk_distinct_eigs": len(certified_2d),
        "disk_total_mult": total_mult_2d,
        "j01_sq_lb": t1_lo,
        "x_intervals": len(x_grid) - 1,
        "min_margin_lb": float(min_margin.a),
        "worst_interval": worst_x,
    }


def main():
    res_ball = certify_3d_unit_ball_to_mu(mu_max=5950.0, e_max=0.20)
    res_needle = certify_thin_needle_cylinder_stack(x_max=500.0, M=32, rho_thin=0.020)
    out = {
        "iv_dps": 65,
        "small_e_3d_ball": res_ball,
        "thin_needle_cylinder_stack": res_needle,
    }
    out_path = Path(__file__).resolve().parent.parent / "results" / "polya_3d_prolate_endpoints_iv_cert.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\n  SAVED ENDPOINT CERTIFICATE -> {out_path}")


if __name__ == "__main__":
    main()
