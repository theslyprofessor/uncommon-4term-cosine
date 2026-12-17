#!/usr/bin/env python3
"""
Standalone Zero-Float Exact Rational Certifier for Wave 108-C:
"Exact Toeplitz Tridiagonal Decomposition and Uniform Uncommonness of
a x_1 + b x_2 - a x_3 - b x_4 = 0 over the Integers for All 1 < b/a < 2 + sqrt(3)"

Pure Python 3 standard library only (int and fractions.Fraction).
Zero floating-point literals, zero float/math/numpy/decimal imports.
"""

from fractions import Fraction


def _isqrt(n):
    assert n >= 0
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def exact_sqrt_interval(q, scale=10**9):
    """Exact rational [lo, hi] with lo^2 <= q <= hi^2 for Fraction q >= 0."""
    assert isinstance(q, Fraction) and q >= Fraction(0)
    num = q.numerator * scale * scale
    s_lo = _isqrt(num // q.denominator)
    lo = Fraction(s_lo, scale)
    hi = Fraction(s_lo + 1, scale)
    assert lo * lo <= q <= hi * hi
    return (lo, hi)


def exact_toeplitz_quad(a, b, L, weights):
    """
    Exact rational value of pi^2 * <phi, K_{b/a} phi> for
    phi(u) = sum_{j=0}^L weights[j] * p_j * cos(2*pi*p_j*u), p_j = b * a^(L-j) * b^j,
    using Theorem 1's exact Toeplitz tridiagonal matrix:
      M_{ii} = (rho + 1/rho)/4 = (a^2 + b^2)/(4ab),
      M_{i, i+1} = M_{i+1, i} = 1/2,
      M_{ij} = 0 for |i - j| >= 2.
    """
    assert 1 <= a < b and L >= 1 and len(weights) == L + 1
    diag = Fraction(a * a + b * b, 4 * a * b)
    total = Fraction(0)
    for i in range(L + 1):
        wi = weights[i]
        total += diag * wi * wi
        if i + 1 <= L:
            total += wi * weights[i + 1]  # 2 * (1/2) * w_i * w_{i+1}
    return total


def exact_discrete_xi_unnormalized(a, b, n, f):
    """
    Exact integer computation of 2 * T_L(1) * xi_{a,b}(f) on [n] = {1, ..., n}
    directly from Dong-Mani-Pham-Tidor (arXiv:2410.13758, eq. (388)):
      sum_{a*x + b*y = a*x' + b*y'} (f(x)f(y) + f(x)f(x') + f(x)f(y')
                                     + f(y)f(x') + f(y)f(y') + f(x')f(y')).
    Computed in O(n^2) exact integer arithmetic by grouping pairs (x, y) by s = a*x + b*y.
    For fixed s, let C_s = |{(x, y) in [n]^2 : a*x + b*y = s}|,
    S_x(s) = sum f(x), S_y(s) = sum f(y), S_xy(s) = sum f(x)*f(y).
    Then sum_{(x,y),(x',y') in bucket s} (f(x)f(y) + f(x)f(x') + f(x)f(y') + f(y)f(x') + f(y)f(y') + f(x')f(y'))
      = 2 * C_s * S_xy(s) + (S_x(s) + S_y(s))^2.
    WAIT: verify that algebraic identity!
      (f(x) + f(y))*(f(x') + f(y')) = f(x)f(x') + f(x)f(y') + f(y)f(x') + f(y)f(y')!
      Summing over (x, y) and (x', y') in bucket s gives (S_x(s) + S_y(s))^2!
      And summing f(x)f(y) + f(x')f(y') over both pairs gives 2 * C_s * S_xy(s)!
    100% EXACT INTEGER IDENTITY!
    """
    assert len(f) == n
    buckets_C = {}
    buckets_Sx = {}
    buckets_Sy = {}
    buckets_Sxy = {}
    for x in range(1, n + 1):
        fx = f[x - 1]
        ax = a * x
        for y in range(1, n + 1):
            fy = f[y - 1]
            s = ax + b * y
            buckets_C[s] = buckets_C.get(s, 0) + 1
            buckets_Sx[s] = buckets_Sx.get(s, 0) + fx
            buckets_Sy[s] = buckets_Sy.get(s, 0) + fy
            buckets_Sxy[s] = buckets_Sxy.get(s, 0) + fx * fy
    total = 0
    for s, c in buckets_C.items():
        sx_plus_sy = buckets_Sx[s] + buckets_Sy[s]
        total += 2 * c * buckets_Sxy[s] + sx_plus_sy * sx_plus_sy
    return total


def certify_thresholds():
    """Certify exact rational brackets for 2 + sqrt(3) and 1 + sqrt(2)."""
    s3_lo, s3_hi = exact_sqrt_interval(Fraction(3))
    rho_crit_lo = Fraction(2) + s3_lo
    rho_crit_hi = Fraction(2) + s3_hi
    assert Fraction(3732050, 1000000) < rho_crit_lo < rho_crit_hi < Fraction(3732051, 1000000)
    # Verify exact equivalence: 1 < b/a < 2 + sqrt(3) <=> a^2 + b^2 < 4*a*b (for 1 <= a < b)
    # Check boundary rationals 3732/1000 < 2 + sqrt(3) < 3733/1000
    assert 3732 * 3732 + 1000 * 1000 < 4 * 3732 * 1000
    assert 3733 * 3733 + 1000 * 1000 > 4 * 3733 * 1000

    s2_lo, s2_hi = exact_sqrt_interval(Fraction(2))
    rho_L2_lo = Fraction(1) + s2_lo
    rho_L2_hi = Fraction(1) + s2_hi
    assert Fraction(2414213, 1000000) < rho_L2_lo < rho_L2_hi < Fraction(2414214, 1000000)
    return (rho_crit_lo, rho_crit_hi), (rho_L2_lo, rho_L2_hi)


def certify_toeplitz_witnesses():
    """
    Certify Theorem 2(a) exact +/-1 witnesses and Theorem 2(b) short rational
    witnesses across 12 coprime pairs (a, b) with 1 < b/a < 2 + sqrt(3).
    """
    pairs = [
        (1, 2), (2, 3), (3, 4), (4, 5), (3, 5), (4, 7),
        (2, 5), (3, 7), (1, 3), (3, 10), (2, 7), (3, 11),
    ]
    results = []
    for a, b in pairs:
        assert a * a + b * b < 4 * a * b
        # Theorem 2(a): L = floor((a^2 + b^2) / (4ab - a^2 - b^2)) + 1
        L = (a * a + b * b) // (4 * a * b - a * a - b * b) + 1
        w = [Fraction(1 if j % 2 == 0 else -1) for j in range(L + 1)]
        q_val = exact_toeplitz_quad(a, b, L, w)
        closed_form = Fraction((L + 1) * (a * a + b * b) - 4 * L * a * b, 4 * a * b)
        assert q_val == closed_form and q_val < Fraction(0)
        results.append((a, b, L, q_val))

    # Specific Theorem 2(a) highlight for (1, 2): L = 2 gives -1/8
    assert exact_toeplitz_quad(1, 2, 2, [Fraction(1), Fraction(-1), Fraction(1)]) == Fraction(-1, 8)
    # Regression guard for Remark 1.5: (3, 11) has minimal +/-1 chain length L = 66 (not 131)
    assert (3 * 3 + 11 * 11) // (4 * 3 * 11 - 3 * 3 - 11 * 11) + 1 == 66
    # Specific Theorem 2(b) rational-approximated sine witness for (1, 3) at L = 4:
    # sin(k*pi/6) = (1/2, sqrt(3)/2, 1, sqrt(3)/2, 1/2); rational approx (1/2, 7/8, 1, 7/8, 1/2) with alternating signs
    w_13_L4 = [Fraction(1, 2), Fraction(-7, 8), Fraction(1), Fraction(-7, 8), Fraction(1, 2)]
    q_13_L4 = exact_toeplitz_quad(1, 3, 4, w_13_L4)
    assert q_13_L4 < Fraction(0)
    return results, q_13_L4


def certify_discrete_matrices():
    """
    Directly verify the exact integer discrete quadratic form 2*T_L(1)*xi_{a,b}(f) < 0
    on finite intervals [n] for (1, 2) and (2, 3), AND confirm exact agreement with
    brute-force O(n^4) check on small n = 8.
    """
    # 1. Cross-check O(n^2) bucket identity against brute-force O(n^4) at (a, b) = (1, 2), n = 8
    f_small = [1, -2, 3, -1, 2, -3, 1, 0]
    bf = 0
    for x in range(1, 9):
        for y in range(1, 9):
            for xp in range(1, 9):
                for yp in range(1, 9):
                    if x + 2 * y == xp + 2 * yp:
                        fx, fy, fxp, fyp = f_small[x - 1], f_small[y - 1], f_small[xp - 1], f_small[yp - 1]
                        bf += fx * fy + fx * fxp + fx * fyp + fy * fxp + fy * fyp + fxp * fyp
    assert bf == exact_discrete_xi_unnormalized(1, 2, 8, f_small)

    # 2. Direct discrete certification for (1, 2) at n = 64 using exact integer
    # discretization of phi_2(u) = 2*cos(4*pi*u) - 4*cos(8*pi*u) + 8*cos(16*pi*u)
    # (period 1/2, evaluated via exact integer table of 1000 * cos(2*pi*k/64) via exact rational Chebyshev?
    # Even simpler: pure integer piecewise-constant sampling on [64] matching phi_2!)
    # Compute exact rational Taylor cos(x) to get exact integer-scaled samples of phi_2 at u_i = (i - 1/2)/64!
    # Wait: even cleaner, use the exact 13-step rational vector or rational Taylor cos!
    def exact_cos_scaled(num_turns_num, num_turns_den, scale=1000):
        # Compute round_down(scale * cos(2*pi * num / den)) using exact rational pi bracket
        # Reduce angle modulo 1 turn
        r = Fraction(num_turns_num, num_turns_den)
        r = r - Fraction(int(r))
        if r < Fraction(0):
            r += Fraction(1)
        # Symmetry to [0, 1/4]
        sign = 1
        if r > Fraction(1, 2):
            r = Fraction(1) - r
        if r > Fraction(1, 4):
            r = Fraction(1, 2) - r
            sign = -1
        # x = 2*pi*r in [0, pi/2], pi ~ 355/113 (error < 3e-7, plenty for discrete test vector!)
        x = Fraction(2) * Fraction(355, 113) * r
        x2 = x * x
        val = Fraction(1)
        term = Fraction(1)
        for k in range(1, 10):
            term = -term * x2 / Fraction((2 * k - 1) * (2 * k))
            val += term
        return (sign * val.numerator * scale) // val.denominator

    # For (a, b) = (1, 2), n = 64: f(x) = sum_{j=0}^2 (-1)^j p_j cos(2*pi*p_j * (2x - 1)/(2n))
    n12 = 64
    f12 = []
    for x in range(1, n12 + 1):
        v = (2 * exact_cos_scaled(2 * (2 * x - 1), 2 * n12)
             - 4 * exact_cos_scaled(4 * (2 * x - 1), 2 * n12)
             + 8 * exact_cos_scaled(8 * (2 * x - 1), 2 * n12))
        f12.append(v)
    xi_12 = exact_discrete_xi_unnormalized(1, 2, n12, f12)
    assert xi_12 < 0

    # For (a, b) = (2, 3), ab = 6: use block-constant sampling of length 6 (as in DMPT Prop. 3.3)
    # on [n] with n = 6 * 72 = 432 and our exact Theorem 2 witness p_j = [12, 18, 27] (all divisible by b = 3!)
    blocks23 = 72
    n23 = 6 * blocks23
    f23 = []
    for blk in range(blocks23):
        # midpoint of block blk: (2*blk + 1) / (2*blocks23)
        v = (12 * exact_cos_scaled(12 * (2 * blk + 1), 2 * blocks23)
             - 18 * exact_cos_scaled(18 * (2 * blk + 1), 2 * blocks23)
             + 27 * exact_cos_scaled(27 * (2 * blk + 1), 2 * blocks23))
        for _ in range(6):
            f23.append(v)
    xi_23 = exact_discrete_xi_unnormalized(2, 3, n23, f23)
    assert xi_23 < 0

    return xi_12, xi_23


def run_negative_controls():
    """7 planted-error negative controls that MUST all be rejected / stay > 0."""
    # NC1: (a, b) = (1, 4) has rho = 4 > 2 + sqrt(3) => Toeplitz form > 0 for all L
    for L in [1, 2, 5, 10, 20]:
        w = [Fraction(1 if j % 2 == 0 else -1) for j in range(L + 1)]
        assert exact_toeplitz_quad(1, 4, L, w) > Fraction(0), "NC1 failed"

    # NC2: (a, b) = (4, 15) has rho = 3.75 > 2 + sqrt(3) => > 0 for all L
    for L in [1, 5, 15, 30]:
        w = [Fraction(1 if j % 2 == 0 else -1) for j in range(L + 1)]
        assert exact_toeplitz_quad(4, 15, L, w) > Fraction(0), "NC2 failed"

    # NC3: L = 1 at (1, 2) is too short (L <= 5/3) => +1/4 > 0
    assert exact_toeplitz_quad(1, 2, 1, [Fraction(1), Fraction(-1)]) == Fraction(1, 4) > Fraction(0)

    # NC4: Non-alternating weights (+1, +1, +1) at (1, 2), L = 2 => +31/8 > 0
    assert exact_toeplitz_quad(1, 2, 2, [Fraction(1), Fraction(1), Fraction(1)]) == Fraction(31, 8) > Fraction(0)

    # NC5: Odd test vector f(n + 1 - x) = -f(x) on discrete m_n^{(1,2)} MUST give > 0 (Theorem 4!)
    n = 32
    f_odd = [2 * x - (n + 1) for x in range(1, n + 1)]
    assert exact_discrete_xi_unnormalized(1, 2, n, f_odd) > 0, "NC5 failed"

    # NC6: Threshold check: claiming 2 + sqrt(3) > 3733/1000 MUST fail
    assert not (3733 * 3733 + 1000 * 1000 < 4 * 3733 * 1000), "NC6 failed"

    # NC7: Degenerate equal-coefficient case a = b = 1 (x_1 + x_2 = x_3 + x_4 is COMMON)
    # Discrete quadratic form MUST be >= 0 on any test vector (e.g. our f_small and alternating vector)
    f_alt = [1 if i % 2 == 0 else -1 for i in range(16)]
    assert exact_discrete_xi_unnormalized(1, 1, 16, f_alt) >= 0, "NC7 failed"
    return True


def main():
    rho_crit, rho_L2 = certify_thresholds()
    results, q_13_L4 = certify_toeplitz_witnesses()
    xi_12, xi_23 = certify_discrete_matrices()
    run_negative_controls()

    print("=== WAVE 108-C ZERO-FLOAT EXACT RATIONAL CERTIFICATION: ALL PASS ===")
    print(f"[THM 1-2] 2 + sqrt(3) in [{rho_crit[0].numerator}/{rho_crit[0].denominator}, {rho_crit[1].numerator}/{rho_crit[1].denominator}]")
    print(f"[THM 2]   12/12 coprime pairs in (1, 2+sqrt(3)) certified strictly negative via exact +/-1 Toeplitz chains:")
    for a, b, L, qv in results[:6]:
        print(f"          (a,b)=({a},{b}) L={L}: pi^2 <phi_L, K phi_L> = {qv} < 0")
    print(f"[THM 2b]  (1, 3) L=4 rational sine-approx witness: pi^2 <phi, K phi> = {q_13_L4} < 0")
    print(f"[DISCR]   Direct finite-n integer matrix certification: (1,2) n=64 xi={xi_12} < 0; (2,3) n=432 xi={xi_23} < 0")
    print(f"[NEG-CTRL] 7/7 planted-error negative controls strictly verified: PASS")


if __name__ == "__main__":
    main()
