"""
Full Lagrange Spectrum Computation: Perron's Formula, Periodic CF Enumeration,
Gauss–Cantor Sumsets K(N) + K(N), and Diophantine Convergent Quality.

Covers the full landscape of the Lagrange spectrum L:
  1. Discrete Markov staircase below 3: L_m = sqrt(9 - 4/m^2)
  2. Critical accumulation point at 3
  3. Fractal transition region [3, F] up to Freiman's constant
     F = (2221564096 + 283748 * sqrt(462)) / 491993569 ≈ 4.52782956616
  4. Hall's Ray [F, infinity) via the Gauss–Cantor sumset K(4) + K(4)
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Dict, Iterable, List, Sequence, Tuple

import numpy as np

from .markov_tree import Matrix2x2, cf_word_to_matrix, mat_tr, minimal_period

# Exact Freiman's constant (1975): sharpest threshold for Hall's Ray [F, inf)
FREIMAN_CONSTANT: float = (2221564096 + 283748 * math.sqrt(462)) / 491993569


def eval_purely_periodic_cf(period: Sequence[int]) -> Tuple[float, float]:
    """
    Evaluate a purely periodic continued fraction alpha = [overline{a_1, ..., a_k}]
    and its reversed-period conjugate beta = [0; overline{a_k, ..., a_1}] = -bar{alpha}.

    Uses the exact matrix M = prod [[a_i, 1], [1, 0]] = [[p, q], [r, s]]:
      r x^2 + (s - p) x - q = 0
    Returns (alpha, beta) where alpha + beta = sqrt(tr(M)^2 - 4*(-1)^k) / r.
    """
    w = tuple(int(a) for a in period)
    if not w or any(a < 1 for a in w):
        raise ValueError("Period must be a non-empty sequence of positive integers.")
    M = cf_word_to_matrix(w)
    p, _q = M[0]
    r, s = M[1]
    tr = p + s
    det = -1 if (len(w) % 2 == 1) else 1
    disc = tr * tr - 4 * det
    sqrt_disc = math.sqrt(disc)
    alpha = ((p - s) + sqrt_disc) / (2.0 * r)
    # Galois conjugate bar{alpha} = ((p - s) - sqrt_disc) / (2r) < 0,
    # and beta = -bar{alpha} = [0; overline{a_k, ..., a_1}].
    beta = ((s - p) + sqrt_disc) / (2.0 * r)
    return alpha, beta


def perron_shifts(period: Sequence[int]) -> List[Dict[str, object]]:
    """
    Compute the Perron sum alpha_{n+1} + [0; a_n, ..., a_1] for every cyclic shift
    of a purely periodic continued fraction [overline{a_1, ..., a_k}].
    """
    w = minimal_period(tuple(int(a) for a in period))
    k = len(w)
    results: List[Dict[str, object]] = []
    for j in range(k):
        shifted = w[j:] + w[:j]
        alpha, beta = eval_purely_periodic_cf(shifted)
        results.append(
            {
                "shift": j,
                "word": shifted,
                "forward_tail": alpha,
                "reversed_prefix": beta,
                "perron_sum": alpha + beta,
            }
        )
    return results


def lagrange_number_periodic(period: Sequence[int]) -> float:
    """
    Compute the exact Lagrange number L([overline{a_1, ..., a_k}]) using
    Perron's formula and the SL_2/GL_2 matrix trace invariant:
        L([overline{w}]) = sqrt(tr(M)^2 - 4*(-1)^k) / min_j r_j.
    """
    w = tuple(int(a) for a in period)
    k = len(w)
    if k == 0:
        raise ValueError("Empty period")

    # Compute M_0 and trace once, then step through cyclic shifts in O(k) time
    # using conjugation: if M = E(a) * R, then R * E(a) = E(a)^{-1} M E(a).
    # For E(a) = [[a, 1], [1, 0]], E(a)^{-1} = [[0, 1], [1, -a]].
    M = cf_word_to_matrix(w)
    tr = mat_tr(M)
    det = -1 if (k % 2 == 1) else 1
    sqrt_disc = math.sqrt(tr * tr - 4 * det)

    min_r = M[1][0]
    p, q = M[0]
    r, s = M[1]
    for j in range(k - 1):
        a = w[j]
        # Conjugate M -> E(a)^{-1} * M * E(a):
        # E(a)^{-1} * M = [[r, s], [p - a*r, q - a*s]]
        # Multiply on right by [[a, 1], [1, 0]]:
        np_ = r * a + s
        nq_ = r
        nr_ = (p - a * r) * a + (q - a * s)
        ns_ = p - a * r
        p, q, r, s = np_, nq_, nr_, ns_
        if r < min_r:
            min_r = r
    return sqrt_disc / min_r


def canonical_bracelet(word: Tuple[int, ...]) -> Tuple[int, ...]:
    """
    Return the lexicographically minimal representative of `word` under
    cyclic shifts and reversal (dihedral group D_k).
    Both cyclic shift and reversal preserve L([overline{w}]).
    """
    k = len(word)
    rev = word[::-1]
    best = word
    for i in range(k):
        rot = word[i:] + word[:i]
        if rot < best:
            best = rot
        rrot = rev[i:] + rev[:i]
        if rrot < best:
            best = rrot
    return best


def generate_primitive_bracelets(alphabet: Sequence[int], max_period: int) -> List[Tuple[int, ...]]:
    """
    Generate all primitive (aperiodic) bracelets of length 1..max_period
    over `alphabet` using fast FKM-style necklace generation filtered for
    primitivity and reversal symmetry.
    """
    alph = sorted(set(int(x) for x in alphabet))
    k_alph = len(alph)
    seen = set()
    result: List[Tuple[int, ...]] = []

    for n in range(1, max_period + 1):
        # Generate all primitive necklaces of length n (FKM algorithm)
        a = [0] * (n + 1)

        def _gen(t: int, p: int) -> None:
            if t > n:
                if n == p:  # primitive (Lyndon word)
                    word = tuple(alph[a[i]] for i in range(1, n + 1))
                    # Filter out reversal duplicates
                    rev = word[::-1]
                    # Check if any rotation of rev is lexicographically smaller than word
                    is_canon = True
                    for i in range(n):
                        if rev[i:] + rev[:i] < word:
                            is_canon = False
                            break
                    if is_canon and word not in seen:
                        seen.add(word)
                        result.append(word)
            else:
                a[t] = a[t - p]
                _gen(t + 1, p)
                for j in range(a[t - p] + 1, k_alph):
                    a[t] = j
                    _gen(t + 1, t)

        _gen(1, 1)

    return result


@dataclass(frozen=True)
class SpectrumPoint:
    """A computed point in the Lagrange spectrum attained by [overline{period}]."""

    value: float
    period: Tuple[int, ...]
    max_digit: int


def compute_periodic_spectrum(
    specs: Sequence[Tuple[Sequence[int], int]] = (
        ((1, 2), 14),
        ((1, 2, 3), 9),
        ((1, 2, 3, 4), 7),
    ),
    max_value: float = 5.5,
) -> List[SpectrumPoint]:
    """
    Enumerate purely periodic continued fractions across multiple alphabets and
    compute their exact Lagrange numbers via Perron's formula.

    Returns a sorted list of SpectrumPoint objects with value <= max_value.
    """
    seen_words = set()
    points: List[SpectrumPoint] = []
    for alphabet, max_p in specs:
        for w in generate_primitive_bracelets(alphabet, max_p):
            if w in seen_words:
                continue
            seen_words.add(w)
            val = lagrange_number_periodic(w)
            if val <= max_value:
                points.append(SpectrumPoint(value=val, period=w, max_digit=max(w)))
    points.sort(key=lambda sp: sp.value)
    return points


def find_spectrum_gaps(
    values: Sequence[float],
    low: float = 3.0,
    high: float = FREIMAN_CONSTANT,
    min_gap: float = 0.008,
) -> List[Tuple[float, float, float]]:
    """
    Identify the largest open gaps (a, b, b - a) in a sorted sequence of spectrum
    values within [low, high].
    """
    filtered = [v for v in values if low <= v <= high]
    gaps: List[Tuple[float, float, float]] = []
    for a, b in zip(filtered, filtered[1:]):
        width = b - a
        if width >= min_gap:
            gaps.append((a, b, width))
    gaps.sort(key=lambda g: g[2], reverse=True)
    return gaps


# ====================================================================
# Gauss–Cantor Sets K(N) and Minkowski Sums K(N) + K(N) (Hall's Ray)
# ====================================================================

def gauss_cantor_bounds(N: int) -> Tuple[float, float]:
    """
    Exact minimum and maximum of the Gauss–Cantor set
        K(N) = { [0; a_1, a_2, ...] : a_i in {1, ..., N} }.
    min K(N) = [0; overline{N, 1}] = (-N + sqrt(N^2 + 4N)) / (2N)
    max K(N) = [0; overline{1, N}] = (-N + sqrt(N^2 + 4N)) / 2
    """
    rad = math.sqrt(N * N + 4 * N)
    m_n = (rad - N) / (2.0 * N)
    M_n = (rad - N) / 2.0
    return m_n, M_n


def _apply_cf_prefix(prefix: Sequence[int], x: float) -> float:
    """Evaluate [0; a_1, ..., a_d + x]."""
    val = x
    for a in reversed(prefix):
        val = 1.0 / (a + val)
    return val


def gauss_cantor_intervals(N: int, depth: int) -> List[Tuple[float, float]]:
    """
    Generate the exact N^depth closed cylinder intervals of K(N) at level `depth`.
    Every interval is [lo, hi] sorted by lo.
    """
    m_n, M_n = gauss_cantor_bounds(N)
    intervals: List[Tuple[float, float]] = [(m_n, M_n)]
    for _ in range(depth):
        next_intervals: List[Tuple[float, float]] = []
        for lo, hi in intervals:
            for a in range(1, N + 1):
                # x -> 1 / (a + x) is strictly decreasing on (0, 1)
                new_lo = 1.0 / (a + hi)
                new_hi = 1.0 / (a + lo)
                next_intervals.append((new_lo, new_hi))
        intervals = next_intervals
    intervals.sort(key=lambda iv: iv[0])
    return intervals


def merge_intervals(intervals: Iterable[Tuple[float, float]], tol: float = 1e-12) -> List[Tuple[float, float]]:
    """Merge overlapping or touching closed intervals [lo, hi]."""
    sorted_ivs = sorted(intervals, key=lambda iv: iv[0])
    if not sorted_ivs:
        return []
    merged: List[Tuple[float, float]] = [sorted_ivs[0]]
    for lo, hi in sorted_ivs[1:]:
        prev_lo, prev_hi = merged[-1]
        if lo <= prev_hi + tol:
            if hi > prev_hi:
                merged[-1] = (prev_lo, hi)
        else:
            merged.append((lo, hi))
    return merged


def cantor_sumset_intervals(N: int, depth: int) -> Dict[str, object]:
    """
    Compute the exact depth-`depth` outer approximation of the Minkowski sum
        K(N) + K(N) = { x + y : x, y in K(N) }
    by forming all pairwise interval sums and merging overlaps.

    For N = 2, K(2) + K(2) has persistent gaps (Cantor dust).
    For N = 4, Hall's 1947 theorem proves K(4) + K(4) = [2*m_4, 2*M_4] with ZERO gaps.
    """
    ivs = gauss_cantor_intervals(N, depth)
    m_n, M_n = gauss_cantor_bounds(N)
    raw_sums: List[Tuple[float, float]] = []
    n_ivs = len(ivs)
    for i in range(n_ivs):
        lo1, hi1 = ivs[i]
        for j in range(i, n_ivs):
            lo2, hi2 = ivs[j]
            raw_sums.append((lo1 + lo2, hi1 + hi2))
    merged = merge_intervals(raw_sums)
    gaps = [(merged[i][1], merged[i + 1][0]) for i in range(len(merged) - 1)]
    total_span = 2.0 * (M_n - m_n)
    covered = sum(hi - lo for lo, hi in merged)
    return {
        "N": N,
        "depth": depth,
        "cantor_intervals": ivs,
        "sumset_intervals": merged,
        "gaps": gaps,
        "num_gaps": len(gaps),
        "coverage_fraction": covered / total_span if total_span > 0 else 1.0,
        "bounds": (2.0 * m_n, 2.0 * M_n),
    }


# ====================================================================
# Convergent Quality & Continued Fractions of Famous Constants
# ====================================================================

def continued_fraction_terms(x: float, n_terms: int = 30) -> List[int]:
    """Simple continued fraction expansion of a float (for short expansions)."""
    terms: List[int] = []
    rem = x
    for _ in range(n_terms):
        a = int(math.floor(rem))
        terms.append(a)
        frac = rem - a
        if frac < 1e-12:
            break
        rem = 1.0 / frac
    return terms


def pi_cf_terms(n_terms: int = 45) -> List[int]:
    """Exact first 45 continued-fraction partial quotients of pi."""
    exact = [
        3, 7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1, 14, 2, 1, 1, 2, 2, 2, 2,
        1, 84, 2, 1, 1, 15, 3, 13, 1, 4, 2, 6, 6, 99, 1, 2, 2, 6, 3, 5,
        1, 1, 6, 8, 1,
    ]
    return exact[:n_terms]


def e_cf_terms(n_terms: int = 45) -> List[int]:
    """Exact continued-fraction partial quotients of e = [2; 1, 2, 1, 1, 4, 1, 1, 6, ...]."""
    terms = [2]
    k = 1
    while len(terms) < n_terms:
        terms.extend([1, 2 * k, 1])
        k += 1
    return terms[:n_terms]


def convergent_qualities(cf_terms: Sequence[int]) -> List[Dict[str, float]]:
    """
    Given partial quotients [a_0, a_1, ..., a_M], compute for each convergent p_n/q_n
    (n = 0 .. M-3) its exact denominator q_n and Perron approximation quality:
        lambda_n = alpha_{n+1} + q_{n-1}/q_n = 1 / (q_n * |q_n * alpha - p_n|).
    """
    m = len(cf_terms)
    # Build convergents p_n / q_n
    p_prev, p_curr = 1, cf_terms[0]
    q_prev, q_curr = 0, 1
    ps = [p_curr]
    qs = [q_curr]
    for a in cf_terms[1:]:
        p_prev, p_curr = p_curr, a * p_curr + p_prev
        q_prev, q_curr = q_curr, a * q_curr + q_prev
        ps.append(p_curr)
        qs.append(q_curr)

    # Evaluate forward tails alpha_{n+1} from the end backwards
    tails = [0.0] * m
    tails[-1] = float(cf_terms[-1])
    for i in range(m - 2, -1, -1):
        tails[i] = cf_terms[i] + 1.0 / tails[i + 1]

    out: List[Dict[str, float]] = []
    for n in range(1, m - 2):
        alpha_next = tails[n + 1]
        rev_ratio = qs[n - 1] / qs[n]
        lam = alpha_next + rev_ratio
        out.append(
            {
                "n": float(n),
                "a_next": float(cf_terms[n + 1]),
                "log10_q": math.log10(qs[n]) if qs[n] > 0 else 0.0,
                "forward_tail": alpha_next,
                "reversed_prefix": rev_ratio,
                "lambda": lam,
            }
        )
    return out


def empirical_box_dimension_curve(
    values: Sequence[float],
    t_grid: Sequence[float],
    epsilons: Sequence[float] = (0.04, 0.02, 0.01, 0.005, 0.0025),
) -> np.ndarray:
    """
    Estimate the local upper box-counting dimension of (values intersect [3, t])
    across `t_grid` via log-log slope of N(eps) vs 1/eps.
    Note: finite periodic enumeration underestimates true Hausdorff dimension near
    the top of [3, F], so this serves as an empirical companion to Moreira's 2018 curve.
    """
    arr = np.asarray(sorted(values), dtype=float)
    arr = arr[arr >= 3.0]
    log_inv_eps = np.log(1.0 / np.asarray(epsilons, dtype=float))
    dims = np.zeros(len(t_grid), dtype=float)

    for idx, t in enumerate(t_grid):
        sub = arr[arr <= t]
        if len(sub) < 8:
            dims[idx] = 0.0
            continue
        counts = []
        for eps in epsilons:
            bins = np.floor((sub - 3.0) / eps).astype(np.int64)
            counts.append(len(np.unique(bins)))
        log_counts = np.log(np.maximum(counts, 1))
        slope, _ = np.polyfit(log_inv_eps, log_counts, 1)
        dims[idx] = float(np.clip(slope, 0.0, 1.0))
    return dims


if __name__ == "__main__":
    print(f"Freiman's constant F = {FREIMAN_CONSTANT:.10f}")
    for name, w in [
        ("Golden ratio [1]", (1,)),
        ("Silver ratio [2]", (2,)),
        ("Markov m=5 [2,2,1,1]", (2, 2, 1, 1)),
        ("Markov m=13 [2,2,1,1,1,1]", (2, 2, 1, 1, 1, 1)),
        ("[2,1] -> sqrt(12)", (2, 1)),
        ("Bronze [3] -> sqrt(13)", (3,)),
    ]:
        print(f"  {name:<28}: L = {lagrange_number_periodic(w):.8f}")

    print("\nGauss–Cantor sumset K(N) + K(N) coverage:")
    for N, depth in [(2, 6), (3, 4), (4, 3)]:
        info = cantor_sumset_intervals(N, depth)
        print(
            f"  N={N} (depth {depth}, {len(info['cantor_intervals'])} intervals): "
            f"gaps={info['num_gaps']}, coverage={info['coverage_fraction']*100:.2f}%"
        )
