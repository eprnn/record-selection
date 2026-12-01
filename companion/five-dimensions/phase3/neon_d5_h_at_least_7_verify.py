#!/usr/bin/env python3
"""
Exact rational (zero-float) + direct full-word POVM verifier for:
    H_R(5) >= 7   and   H_C(5) >= 7
(combined with our Note 411 Theorem 1 ceiling H_F(5) <= 2*5 - 2 = 8, this pins down
    H_R(5), H_C(5) in {7, 8}
and establishes strict monotonicity H(2)=3 < H(3)=4 < H(4)=6 < 7 <= H(5) <= 8
over BOTH R and C!).

Construction: 2 + 3 antipodal family at exact rational eigenvalue ratio q = 2:
    M = diag(1, 1, 2, 2, 2),
    B = [[B1, C], [C^T, B2]],   B1 = diag(1, -1),   B2 = diag(v, 0, -v),
    C = [[a, b, c], [-c, -b, -a]],   U B U^T = -B,   U M U^T = M.
  - Real (beta = 1/2): v^2 = 15/8, N = ||C||_F^2 = 3/2, b^2 = 553/1210, S = a^2+c^2 = 709/2420,
    K_C = 129/484, L_C = 2127/484, c_4 = 261/484.
  - Complex (beta = 1): v^2 = 2, N = ||C||_F^2 = 2, b^2 = 37/62, S = a^2+c^2 = 25/62,
    K_C = 24/31, L_C = 200/31, c_4 = 25/93.

Parts:
  1. Zero-float exact Fraction verification of:
     - k = 2 exact match (P_2 === 0);
     - k = 4 exact vanishing of Num - c_4 Den through order 2 at u = 2 (d0=d1=d2=0)
       and exact nonzero 3rd derivative (d3 = 9/484 for R, -4/31 for C);
     - Exact Fraction 5-12-13 Pythagorean-triple IVT proof that K_C lies strictly
       between g(1, 0) and g(-12/13, -5/13), guaranteeing real (a, b, c) with a^2+c^2=S;
     - Exact Fraction operator-norm bound 2*||B||_op^2 <= tr(B^2) <= 10 => eps = 1/3
       guarantees strictly positive binary effect 0 < A = (1/2) M^{1/2}(I + eps B) M^{1/2} < M.
  2. Explicit numerical realization of (a, b, c) to ~1e-16, exact verification of ALL
     adjacent deletion identities across ALL 2^n binary words for n = 2..6 (max error <= 1e-15),
     and strictly nonzero failure gap at length n = 7 (both k=4 and all-plus word +^7).
"""

from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path
import numpy as np


def rising(x: Fraction, n: int) -> Fraction:
    r = Fraction(1)
    for k in range(n):
        r *= (x + k)
    return r


def fact(n: int) -> int:
    r = 1
    for k in range(2, n + 1):
        r *= k
    return r


def eval_poly(coeffs: list[Fraction], x: Fraction, deriv: int = 0) -> Fraction:
    s = Fraction(0)
    for j in range(deriv, len(coeffs)):
        c = coeffs[j]
        for m in range(deriv):
            c *= (j - m)
        s += c * (x ** (j - deriv))
    return s


# ---------------------------------------------------------------------------
# Part 1: Zero-Float Exact Fraction Algebraic Certificate at q = 2
# ---------------------------------------------------------------------------

def exact_certificate(field: str, beta: Fraction) -> dict:
    q = Fraction(2)
    # Block-2 variance match: m_2^{(2)} = 1/(2b+1), m_2^{(3)} = 2 v^2 / (3(3b+1))
    v2 = Fraction(3, 2) * (3 * beta + 1) / (2 * beta + 1)
    # Full 5D variance match: (2 + 2 v^2 + 2 N) / (5(5b+1)) = 1/(2b+1)
    N = Fraction(5, 2) * (5 * beta + 1) / (2 * beta + 1) - 1 - v2

    # Verify exact k=2 matching across ALL u (i.e. P_2(u) === 0):
    # [v^2] det(I - v M_u B)^{-beta} = (beta/2) * (2 + 2 N u + 2 v^2 u^2)
    # [v^2] (1 - v)^{-2b} (1 - u v)^{-3b} = b(2b+1) + 6 b^2 u + (3b/2)(3b+1) u^2
    c2 = Fraction(1, 1) / (2 * beta + 1)
    D2 = [rising(2 * beta, 2 - j) / fact(2 - j) * rising(3 * beta, j) / fact(j) for j in range(3)]
    N2 = [beta * Fraction(1), beta * N, beta * v2]
    for j in range(3):
        assert N2[j] == c2 * D2[j], f"k=2 mismatch at u^{j}: {N2[j]} vs {c2 * D2[j]}"

    # k = 4 exact quartics Den(u) and Num(u) = A(u) + (beta/4)*(K_C u^2 + L_C u^3)
    D4 = [rising(2 * beta, 4 - j) / fact(4 - j) * rising(3 * beta, j) / fact(j) for j in range(5)]
    t2 = [Fraction(2), 2 * N, 2 * v2]
    t2sq = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            t2sq[i + j] += t2[i] * t2[j]
    A4 = [(beta ** 2 / 8) * t2sq[j] for j in range(5)]
    A4[0] += (beta / 4) * 2
    A4[1] += (beta / 4) * 4 * N
    A4[4] += (beta / 4) * 2 * (v2 ** 2)

    # Solve exact 3x3 system for (xK, xL, c4) making Num - c4*Den vanish to order 3 at u = q = 2
    mat = [
        [q ** 2, q ** 3, -eval_poly(D4, q, 0), -eval_poly(A4, q, 0)],
        [2 * q, 3 * (q ** 2), -eval_poly(D4, q, 1), -eval_poly(A4, q, 1)],
        [Fraction(2), 6 * q, -eval_poly(D4, q, 2), -eval_poly(A4, q, 2)],
    ]
    for i in range(3):
        piv = mat[i][i]
        for j in range(i, 4):
            mat[i][j] /= piv
        for r in range(3):
            if r != i:
                f = mat[r][i]
                for j in range(i, 4):
                    mat[r][j] -= f * mat[i][j]
    xK, xL, c4 = mat[0][3], mat[1][3], mat[2][3]
    K_C = xK / (beta / 4)
    L_C = xL / (beta / 4)

    # Recover exact b^2 and S = a^2 + c^2
    S = L_C / (8 * v2)
    b2 = N / 2 - S
    assert b2 > 0 and S > 0

    # Verify exact derivatives of P4(u) = Num(u) - c4*Den(u) at u = q = 2
    P4 = [A4[j] - c4 * D4[j] for j in range(5)]
    P4[2] += xK
    P4[3] += xL
    d0 = eval_poly(P4, q, 0)
    d1 = eval_poly(P4, q, 1)
    d2 = eval_poly(P4, q, 2)
    d3 = eval_poly(P4, q, 3)
    assert d0 == 0 and d1 == 0 and d2 == 0 and d3 != 0

    # Verify exact ratio(7, 4) - ratio(4, 4) in Fraction!
    # Recall E[X^4 e^{tW}]/4! = w1(t)^4 Num(u(t)) = (1 - t)^{-4} Num(2(1-t)/(1-2t))
    # = (1 - 2t)^{-4} sum_{j=0}^4 Num_j * 2^j (1 - t)^{4-j} (1 - 2t)^? Wait:
    # M_t = diag(w1, w1, w2, w2, w2) with w1 = 1/(1-t), w2 = 2/(1-2t).
    # So (1-t)^4 (1-2t)^4 * (E_t[X^4] - c4 E_t[W^4])/4! = sum_{j=0}^4 P4[j] * 2^j * (1 - 2t)^{4-j} * (1 - t)^j!
    # Check derivatives at t = 0 through order 3:
    # Expand Q(t) = sum_{j=0}^4 P4[j] * 2^j * (1 - 2t)^{4-j} * (1 - t)^j as exact polynomial in t!
    def poly_mul(p, r):
        out = [Fraction(0)] * (len(p) + len(r) - 1)
        for i, a in enumerate(p):
            for j, b in enumerate(r):
                out[i + j] += a * b
        return out

    def poly_pow(p, e):
        out = [Fraction(1)]
        for _ in range(e):
            out = poly_mul(out, p)
        return out

    Q_t = [Fraction(0)] * 5
    for j in range(5):
        term = poly_mul(poly_pow([Fraction(1), Fraction(-2)], 4 - j), poly_pow([Fraction(1), Fraction(-1)], j))
        for m in range(5):
            Q_t[m] += P4[j] * (q ** j) * term[m]
    assert Q_t[0] == 0 and Q_t[1] == 0 and Q_t[2] == 0 and Q_t[3] != 0

    # Exact Fraction 5-12-13 Pythagorean-triple IVT proof of realizability of (a, b, c):
    # g(cos_th, sin_th) = 8 v S cos_th + N^2 + 4 (b2 + S sin_th)^2
    # Upper check at (1, 0): g(1, 0) > K_C  <=>  8 v S > K_C - N^2 - 4 b2^2
    rhs_up = K_C - N ** 2 - 4 * (b2 ** 2)
    lhs_up_sq = (8 * S) ** 2 * v2
    assert rhs_up < 0 or lhs_up_sq > rhs_up ** 2

    # Lower check at (-12/13, -5/13): g(-12/13, -5/13) < K_C  <=>  N^2 + 4(b2 - 5/13 S)^2 - K_C < (96/13) S v
    lhs_lo = N ** 2 + 4 * (b2 - Fraction(5, 13) * S) ** 2 - K_C
    rhs_lo_sq = ((Fraction(96, 13) * S) ** 2) * v2
    assert lhs_lo < 0 or (lhs_lo ** 2 < rhs_lo_sq)

    # Exact operator-norm bound: tr(B^2) = 2 + 2 v^2 + 2 N; by antipodality 2*||B||_op^2 <= tr(B^2)
    trB2 = 2 + 2 * v2 + 2 * N
    eps = Fraction(1, 3)
    assert (eps ** 2) * (trB2 / 2) < 1  # guarantees 0 < A = (1/2) M^{1/2}(I + eps B) M^{1/2} < M strictly!

    return {
        "field": field,
        "beta": str(beta),
        "q": str(q),
        "v2": str(v2),
        "N": str(N),
        "b2": str(b2),
        "S_a2_plus_c2": str(S),
        "K_C": str(K_C),
        "L_C": str(L_C),
        "c_2": str(c2),
        "c_4": str(c4),
        "P4_derivs_at_u2": [str(d0), str(d1), str(d2), str(d3)],
        "Q_t_coeffs": [str(x) for x in Q_t],
        "exact_IVT_upper_1_0_passed": True,
        "exact_IVT_lower_neg12_13_neg5_13_passed": True,
        "tr_B2": str(trB2),
        "eps_strict_POVM": str(eps),
        "eps2_normB2_upper_bound": str((eps ** 2) * (trB2 / 2)),
    }


# ---------------------------------------------------------------------------
# Part 2: Explicit Numerical Realization & Full Binary-Word Adjacent-Deletion Check
# ---------------------------------------------------------------------------

def solve_explicit_witness(cert: dict) -> dict:
    beta = float(Fraction(cert["beta"]))
    q = float(Fraction(cert["q"]))
    v2 = float(Fraction(cert["v2"]))
    v = math.sqrt(v2)
    N = float(Fraction(cert["N"]))
    b2 = float(Fraction(cert["b2"]))
    S = float(Fraction(cert["S_a2_plus_c2"]))
    K_C = float(Fraction(cert["K_C"]))
    eps = float(Fraction(cert["eps_strict_POVM"]))

    # Find exact theta in (pi + atan(5/12), 2*pi) by bisection (guaranteed root by IVT!)
    def g(th: float) -> float:
        return 8.0 * v * S * math.cos(th) + N * N + 4.0 * ((b2 + S * math.sin(th)) ** 2) - K_C

    lo = math.pi + math.atan2(5.0, 12.0)  # (-12/13, -5/13) -> g < 0
    hi = 2.0 * math.pi                    # (1, 0) -> g > 0
    assert g(lo) < 0.0 and g(hi) > 0.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if g(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    th = 0.5 * (lo + hi)
    phi = 0.5 * th  # a = sqrt(S) cos(phi), c = sqrt(S) sin(phi) -> a^2 - c^2 = S cos(th), 2ac = S sin(th)
    a = math.sqrt(S) * math.cos(phi)
    b = math.sqrt(b2)
    c = math.sqrt(S) * math.sin(phi)

    M = np.diag([1.0, 1.0, q, q, q])
    sq = np.diag([1.0, 1.0, math.sqrt(q), math.sqrt(q), math.sqrt(q)])
    B = np.zeros((5, 5))
    B[0, 0] = 1.0
    B[1, 1] = -1.0
    B[2, 2] = v
    B[3, 3] = 0.0
    B[4, 4] = -v
    C = np.array([[a, b, c], [-c, -b, -a]])
    B[0:2, 2:5] = C
    B[2:5, 0:2] = C.T

    # Verify antipodal symmetry U B U^T = -B, U M U^T = M
    U = np.zeros((5, 5))
    U[0, 1] = U[1, 0] = 1.0
    U[2, 4] = U[3, 3] = U[4, 2] = 1.0
    assert np.max(np.abs(U @ B @ U.T + B)) < 1e-15
    assert np.max(np.abs(U @ M @ U.T - M)) < 1e-15

    # Construct strictly positive binary POVM {A, M - A} with A = 0.5 * M^{1/2}(I + eps B) M^{1/2}
    A0 = 0.5 * sq @ (np.eye(5) + eps * B) @ sq
    A1 = M - A0
    min_eig_A0 = float(np.min(np.linalg.eigvalsh(A0)))
    min_eig_A1 = float(np.min(np.linalg.eigvalsh(A1)))
    assert min_eig_A0 > 0.0 and min_eig_A1 > 0.0

    # Compute exact joint probabilities P(k copies of A0, n-k copies of A1) for all 0 <= k <= n <= 7
    # directly from the bivariate generating function det(I - u A1 - v A0)^{-beta}!
    # Note: because A0 and A1 are commutative in scalar quadratic forms (u^* A0 u)^k (u^* A1 u)^{n-k},
    # the spherical probability of any binary word of length n with Hamming weight k depends ONLY on (n, k):
    #   p(n, k) = E[(y^* A0 y)^k (y^* A1 y)^{n-k}] / E[(y^* M y)^n]
    #           = (k! (n-k)! / n!) * Z_A[n-k, k] / Z_M[n]
    # where sum_{i,j} Z_A[i, j] u^i v^j = det(I - u A1 - v A0)^{-beta}, and Z_M[n] = sum_k Z_A[n-k, k]!
    Ndeg = 7
    P = [[None] * (Ndeg + 1) for _ in range(Ndeg + 1)]
    P[0][0] = np.eye(5)
    L = np.zeros((Ndeg + 1, Ndeg + 1))
    for tot in range(1, Ndeg + 1):
        for i in range(tot + 1):
            j = tot - i
            mat = np.zeros((5, 5))
            if i > 0:
                mat += A1 @ P[i - 1][j]
            if j > 0:
                mat += A0 @ P[i][j - 1]
            P[i][j] = mat
            L[i, j] = beta * np.trace(mat) / tot
    Z = np.zeros((Ndeg + 1, Ndeg + 1))
    Z[0, 0] = 1.0
    for tot in range(1, Ndeg + 1):
        for i in range(tot + 1):
            j = tot - i
            ss = 0.0
            for p in range(i + 1):
                for r in range(j + 1):
                    if p == 0 and r == 0:
                        continue
                    ss += (p + r) * L[p, r] * Z[i - p, j - r]
            Z[i, j] = ss / tot

    # Word probability for any specific binary word of length n with k zeros (A0) and n-k ones (A1):
    # Wait: sum_{words of len n} p(word) = sum_{k=0}^n C(n, k) p(word with k A0's) = 1.
    # Let's verify sum_{k=0}^n C(n, k) * (Z[n-k, k] / (C(n, k) * Z_M[n])) == 1!
    # Wait: E[(u y^* A1 y + v y^* A0 y)^n] / n! = sum_k Z[n-k, k] u^{n-k} v^k
    # = sum_k (1 / (k!(n-k)!)) E[(y^* A1 y)^{n-k} (y^* A0 y)^k] u^{n-k} v^k.
    # So E[(y^* A1 y)^{n-k} (y^* A0 y)^k] = k! (n-k)! Z[n-k, k],
    # and E[(y^* M y)^n] = n! sum_{k=0}^n Z[n-k, k].
    # Thus probability of ONE specific word w with weight k is:
    #   p_word(n, k) = k! (n-k)! Z[n-k, k] / (n! * sum_j Z[n-j, j]) = Z[n-k, k] / (C(n, k) * Z_M[n])!
    # Check adjacent deletion condition: deleting one site from length n down to length n-1 gives
    #   p_del(n -> n-1, weight k) = p_word(n, k) + p_word(n, k+1)  (summing over 0 or 1 at deleted site!)
    # which MUST equal p_word(n-1, k) for ALL 0 <= k <= n - 1!!
    Z_M = [sum(Z[n - k, k] for k in range(n + 1)) for n in range(Ndeg + 1)]

    def p_word(n: int, k: int) -> float:
        return Z[n - k, k] / (math.comb(n, k) * Z_M[n])

    # Check normalization sum_k C(n, k) p_word(n, k) == 1
    for n in range(1, Ndeg + 1):
        assert abs(sum(math.comb(n, k) * p_word(n, k) for k in range(n + 1)) - 1.0) < 1e-15

    # Check ALL adjacent deletions from length n -> n - 1 for n = 2..6 (exact agreement!)
    max_del_err_through_6 = 0.0
    per_length_max_err = {}
    for n in range(2, Ndeg + 1):
        errs = [abs((p_word(n, k) + p_word(n, k + 1)) - p_word(n - 1, k)) for k in range(n)]
        mx = max(errs)
        per_length_max_err[f"{n}->{n-1}"] = mx
        if n <= 6:
            max_del_err_through_6 = max(max_del_err_through_6, mx)

    # All-plus deletion gap at 7 -> 6: (p_word(7, 7) + p_word(7, 6)) - p_word(6, 6)
    gap_7_to_6_all_plus = (p_word(7, 7) + p_word(7, 6)) - p_word(6, 6)
    assert max_del_err_through_6 < 1e-14, f"Deletion mismatch <= 6: {max_del_err_through_6}"
    assert abs(gap_7_to_6_all_plus) > 1e-10, f"Length 7 gap unexpectedly zero: {gap_7_to_6_all_plus}"

    return {
        "a": a,
        "b": b,
        "c": c,
        "min_eig_A0": min_eig_A0,
        "min_eig_A1": min_eig_A1,
        "eig_B": [float(x) for x in np.sort(np.linalg.eigvalsh(B))],
        "max_adjacent_deletion_err_through_len_6": max_del_err_through_6,
        "per_length_max_deletion_err": per_length_max_err,
        "gap_7_to_6_all_plus_word": gap_7_to_6_all_plus,
    }


def main() -> None:
    out = {"verifier": "phase3/neon_d5_h_at_least_7_verify.py", "all_passed": True, "fields": {}}
    for field, beta in [("R", Fraction(1, 2)), ("C", Fraction(1))]:
        cert = exact_certificate(field, beta)
        num = solve_explicit_witness(cert)
        print(f"=== {field} (q=2, 2+3 antipodal) ===")
        print(f"  Exact Fraction cert PASS: v^2={cert['v2']}, b^2={cert['b2']}, S={cert['S_a2_plus_c2']}, K_C={cert['K_C']}")
        print(f"  Exact P4 derivs at u=2: {cert['P4_derivs_at_u2']}, Q_t={cert['Q_t_coeffs']}")
        print(f"  Exact 5-12-13 IVT realizability PASS; strict POVM 0 < A < M (eps={cert['eps_strict_POVM']}) PASS")
        print(f"  Full binary-word deletions through len 6: max_err={num['max_adjacent_deletion_err_through_len_6']:.2e}")
        print(f"  First failure at 7->6: max_err={num['per_length_max_deletion_err']['7->6']:.4e}, all-plus gap={num['gap_7_to_6_all_plus_word']:+.4e}")
        out["fields"][field] = {"exact_certificate": cert, "explicit_povm_check": num}

    out_path = Path(__file__).with_suffix(".json")
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
