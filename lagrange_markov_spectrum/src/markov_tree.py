"""
Markov Numbers, Markov Spanning Tree, SL_2(Z) Trace Bridge, and Canonical Representatives.

Implements the exact algebraic and geometric constructions from
`docs/markov_lagrange_irrationality.tex`:
  - Vieta jumping on x^2 + y^2 + z^2 = 3xyz
  - Farey fraction indexing p/q in [0, 1]
  - Exact SL_2(Z) unimodular continued-fraction matrices with tr(M) = 3m
    and commutator trace tr(A B A^{-1} B^{-1}) = -2 (Fricke's trace identity)
  - Markov quadratic forms f_m(u, v) = m u^2 + (3m - 2k)uv + (l - 3k)v^2
  - Canonical quadratic irrational representatives alpha_m and their
    purely periodic continued fractions [overline{w_m}] built from 11 and 22 blocks
  - Arithmetic diagnostics and Zagier's asymptotic M(X) ~ C (log X)^2
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import math
from typing import Dict, List, Optional, Tuple


Matrix2x2 = Tuple[Tuple[int, int], Tuple[int, int]]

# Fundamental unimodular continued-fraction block matrices:
# E(a) = [[a, 1], [1, 0]] (det = -1)
# A = E(1)^2 = [[2, 1], [1, 1]] -> word (1, 1), tr = 3 = 3*1
# B = E(2)^2 = [[5, 2], [2, 1]] -> word (2, 2), tr = 6 = 3*2
MAT_A: Matrix2x2 = ((2, 1), (1, 1))
MAT_B: Matrix2x2 = ((5, 2), (2, 1))

# Alternative generators from Section 4.2 of the manuscript:
# M_1 = [[1, 1], [1, 2]], M_2 = [[2, 1], [1, 1]]
MAT_M1: Matrix2x2 = ((1, 1), (1, 2))
MAT_M2: Matrix2x2 = ((2, 1), (1, 1))


def mat_mul(X: Matrix2x2, Y: Matrix2x2) -> Matrix2x2:
    """Exact 2x2 integer matrix multiplication."""
    return (
        (X[0][0] * Y[0][0] + X[0][1] * Y[1][0], X[0][0] * Y[0][1] + X[0][1] * Y[1][1]),
        (X[1][0] * Y[0][0] + X[1][1] * Y[1][0], X[1][0] * Y[0][1] + X[1][1] * Y[1][1]),
    )


def mat_det(X: Matrix2x2) -> int:
    """Exact determinant of a 2x2 integer matrix."""
    return X[0][0] * X[1][1] - X[0][1] * X[1][0]


def mat_tr(X: Matrix2x2) -> int:
    """Exact trace of a 2x2 integer matrix."""
    return X[0][0] + X[1][1]


def mat_inv_sl2(X: Matrix2x2) -> Matrix2x2:
    """Exact inverse for a matrix in SL_2(Z) (det == 1)."""
    if mat_det(X) != 1:
        raise ValueError(f"Matrix is not in SL_2(Z): det={mat_det(X)}")
    return ((X[1][1], -X[0][1]), (-X[1][0], X[0][0]))


def mat_commutator(X: Matrix2x2, Y: Matrix2x2) -> Matrix2x2:
    """Compute X Y X^{-1} Y^{-1} for X, Y in SL_2(Z)."""
    return mat_mul(mat_mul(X, Y), mat_mul(mat_inv_sl2(X), mat_inv_sl2(Y)))


def cf_word_to_matrix(word: Tuple[int, ...]) -> Matrix2x2:
    """Product of elementary continued-fraction matrices [[a_i, 1], [1, 0]]."""
    M: Matrix2x2 = ((1, 0), (0, 1))
    for a in word:
        M = mat_mul(M, ((a, 1), (1, 0)))
    return M


def minimal_period(word: Tuple[int, ...]) -> Tuple[int, ...]:
    """Return the shortest repeating period of a non-empty tuple."""
    n = len(word)
    for d in range(1, n + 1):
        if n % d == 0 and word[:d] * (n // d) == word:
            return word[:d]
    return word


def is_markov_triple(x: int, y: int, z: int) -> bool:
    """Verify Markov's Diophantine equation x^2 + y^2 + z^2 = 3xyz."""
    return x > 0 and y > 0 and z > 0 and (x * x + y * y + z * z == 3 * x * y * z)


def markov_quadratic_form(a: int, b: int, m: int) -> Tuple[int, int, int, int, int]:
    """
    Construct the canonical Markov quadratic form from Section 5.1 of the manuscript:
        f_m(u, v) = m u^2 + (3m - 2k) u v + (l - 3k) v^2
    where k in {0, ..., m-1} satisfies a*k == +-b (mod m) and m | (k^2 + 1),
    and l = (k^2 + 1) // m.

    Returns (k, l, A_coef, B_coef, C_coef) where f_m(u, v) = A u^2 + B uv + C v^2.
    """
    if m == 1:
        # Singular triple (1, 1, 1): k = 0, l = 1 -> u^2 + 3uv + v^2?
        # Standard canonical form for m=1 is u^2 + uv - v^2 (discriminant 5).
        # Setting k = 1 gives 3m - 2k = 1, l = 2, l - 3k = -1 -> u^2 + uv - v^2.
        k = 1
        ell = (k * k + 1) // m
        return (k, ell, m, 3 * m - 2 * k, ell - 3 * k)
    if m == 2:
        # Singular triple (1, 1, 2): k = 1, l = 1 -> 2u^2 + 4uv - 2v^2 (or reduced u^2 + 2uv - v^2)
        k = 1
        ell = (k * k + 1) // m
        return (k, ell, m, 3 * m - 2 * k, ell - 3 * k)

    # Non-singular triple a < b < m: find k in [0, m-1] with a*k == b (mod m)
    # Note: since a^2 + b^2 == 0 (mod m), both +b/a and -b/a satisfy k^2 == -1 (mod m).
    # We choose the smaller representative k <= m // 2 so 3m - 2k > 0 and matches the manuscript.
    k_pos = (b * pow(a, -1, m)) % m
    k_neg = (-k_pos) % m
    k = min(k_pos, k_neg)
    assert (k * k + 1) % m == 0, f"m={m} does not divide k^2+1 for k={k}"
    ell = (k * k + 1) // m
    return (k, ell, m, 3 * m - 2 * k, ell - 3 * k)


def format_cf_compact(word: Tuple[int, ...]) -> str:
    """Format a periodic continued fraction concisely, e.g. [overline{2,2,1^4}]."""
    w = minimal_period(word)
    runs: List[str] = []
    i = 0
    while i < len(w):
        j = i
        while j < len(w) and w[j] == w[i]:
            j += 1
        count = j - i
        if count >= 3:
            runs.append(f"{w[i]}^{count}")
        else:
            runs.extend([str(w[i])] * count)
        i = j
    return "[" + ", ".join(runs) + "] (periodic)"


@dataclass(frozen=True)
class MarkovNode:
    """A node in the Markov spanning tree with its full algebraic metadata."""

    node_id: int
    parent_id: Optional[int]
    depth: int
    path: str  # "", "R", "RL", "RLL", etc. from root
    triple: Tuple[int, int, int]  # ordered (a, b, m) with a <= b <= m
    farey: Fraction  # associated Farey fraction p/q in [0, 1]
    matrix: Matrix2x2  # SL_2(Z) matrix with tr(M) = 3m and bottom-left entry m
    cf_word: Tuple[int, ...]  # minimal periodic CF word
    spine: str  # "root", "fibonacci", "pell", or "interior"

    @property
    def m(self) -> int:
        return self.triple[2]

    @property
    def lagrange_number(self) -> float:
        """Exact L_m = sqrt(9 - 4/m^2)."""
        m = self.m
        return math.sqrt(9 * m * m - 4) / m

    @property
    def lagrange_sq(self) -> Fraction:
        """Exact rational L_m^2 = 9 - 4/m^2."""
        m = self.m
        return Fraction(9 * m * m - 4, m * m)

    @property
    def discriminant(self) -> int:
        """Exact discriminant Delta = 9m^2 - 4."""
        m = self.m
        return 9 * m * m - 4

    @property
    def canonical_alpha(self) -> float:
        """
        Fixed point alpha_m = [overline{w_m}] of the SL_2(Z) matrix M = [[p, q], [c, s]]:
            c x^2 + (s - p) x - q = 0  =>  x = ((p - s) + sqrt(9m^2 - 4)) / (2c).
        """
        p, _q = self.matrix[0]
        c, s = self.matrix[1]
        return ((p - s) + math.sqrt(self.discriminant)) / (2 * c)

    @property
    def quadratic_form(self) -> Tuple[int, int, int, int, int]:
        """(k, l, m, 3m - 2k, l - 3k) for f_m(u, v)."""
        return markov_quadratic_form(*self.triple)

    @property
    def alpha_formula_str(self) -> str:
        """Human-readable exact radical expression for alpha_m = (B + sqrt(D)) / (2c)."""
        p, _q = self.matrix[0]
        c, s = self.matrix[1]
        num_const = p - s
        disc = self.discriminant
        denom = 2 * c
        # Factor out small square factors quickly (bounded trial division)
        sq = 1
        rem = disc
        for d in range(2, min(int(math.isqrt(rem)) + 1, 10000)):
            d2 = d * d
            if d2 > rem:
                break
            while rem % d2 == 0:
                sq *= d
                rem //= d2
        g = math.gcd(math.gcd(abs(num_const), sq), denom)
        nc = num_const // g
        sq_r = sq // g
        den = denom // g
        rad = f"√{rem}" if sq_r == 1 else f"{sq_r}√{rem}"
        if den == 1:
            return f"{nc} + {rad}" if nc != 0 else rad
        return f"({nc} + {rad})/{den}"


def generate_markov_tree(max_depth: int = 7) -> List[MarkovNode]:
    """
    Generate the Markov spanning tree up to `max_depth` (depth 0 = (1,1,1),
    depth 1 = (1,1,2), depth 2 = (1,2,5), depth 3 = (1,5,13) & (2,5,29), ...).

    Simultaneously tracks:
      - Farey fractions: (0/1) -> (1/1) -> (1/2) -> mediants
      - SL_2(Z) matrices M with tr(M) = 3m and bottom-left entry = m (for depth >= 2)
      - Purely periodic continued fraction words built from (1,1) and (2,2) blocks
    """
    nodes: List[MarkovNode] = []

    # Depth 0: (1, 1, 1) -> Farey 0/1, A = E(1)^2 = [[2,1],[1,1]], word (1,)
    n0 = MarkovNode(
        node_id=0,
        parent_id=None,
        depth=0,
        path="",
        triple=(1, 1, 1),
        farey=Fraction(0, 1),
        matrix=MAT_A,
        cf_word=(1,),
        spine="root",
    )
    nodes.append(n0)
    if max_depth == 0:
        return nodes

    # Depth 1: (1, 1, 2) -> Farey 1/1, B = E(2)^2 = [[5,2],[2,1]], word (2,)
    n1 = MarkovNode(
        node_id=1,
        parent_id=0,
        depth=1,
        path="R",
        triple=(1, 1, 2),
        farey=Fraction(1, 1),
        matrix=MAT_B,
        cf_word=(2,),
        spine="root",
    )
    nodes.append(n1)
    if max_depth == 1:
        return nodes

    # Depth 2: (1, 2, 5) -> Farey 1/2, BA = [[12,7],[5,3]], word (2,2,1,1)
    mat_5 = mat_mul(MAT_B, MAT_A)
    w_5 = (2, 2, 1, 1)
    n2 = MarkovNode(
        node_id=2,
        parent_id=1,
        depth=2,
        path="RR",
        triple=(1, 2, 5),
        farey=Fraction(1, 2),
        matrix=mat_5,
        cf_word=w_5,
        spine="fibonacci",  # junction of both Fibonacci (x=1) and Pell (x=2) spines
    )
    nodes.append(n2)
    if max_depth == 2:
        return nodes

    # BFS queue carrying each active branch:
    # (node, left_val, left_farey, left_mat, left_word, right_val, right_farey, right_mat, right_word)
    # Invariant at every triple (a, b, m) with a < b < m:
    #   m corresponds to matrix M_m = M_right @ M_left and word w_right + w_left,
    #   Farey fraction = mediant(left_farey, right_farey).
    #   Left child replaces b (larger of a,b) -> keeps left=(a, M_a, w_a) and new right=(m, M_m, w_m)
    #     with new matrix M_m @ M_a, word w_m + w_a, m_new = 3*a*m - b.
    #   Right child replaces a (smaller of a,b) -> keeps right=(b, M_b, w_b) and new left=(m, M_m, w_m)
    #     with new matrix M_b @ M_m, word w_b + w_m, m_new = 3*b*m - a.
    queue = [
        (
            n2,
            1,
            Fraction(0, 1),
            MAT_A,
            (1, 1),
            2,
            Fraction(1, 1),
            MAT_B,
            (2, 2),
        )
    ]

    next_id = 3
    while queue:
        node, la, lf, lm, lw, rb, rf, rm, rw = queue.pop(0)
        if node.depth >= max_depth:
            continue

        m_cur = node.m
        mat_cur = node.matrix
        word_cur = node.cf_word
        farey_cur = node.farey

        # Left child: keeps la, mutates rb -> m_left = 3 * la * m_cur - rb
        m_left = 3 * la * m_cur - rb
        mat_left = mat_mul(mat_cur, lm)
        word_left = word_cur + lw
        farey_left = Fraction(lf.numerator + farey_cur.numerator, lf.denominator + farey_cur.denominator)
        triple_left = tuple(sorted((la, m_cur, m_left)))
        if la == 1:
            spine_left = "fibonacci"
        elif la == 2:
            spine_left = "pell"
        else:
            spine_left = "interior"

        left_node = MarkovNode(
            node_id=next_id,
            parent_id=node.node_id,
            depth=node.depth + 1,
            path=node.path + "L",
            triple=triple_left,  # type: ignore[arg-type]
            farey=farey_left,
            matrix=mat_left,
            cf_word=minimal_period(word_left),
            spine=spine_left,
        )
        next_id += 1
        nodes.append(left_node)
        queue.append((left_node, la, lf, lm, lw, m_cur, farey_cur, mat_cur, word_cur))

        # Right child: keeps rb, mutates la -> m_right = 3 * rb * m_cur - la
        m_right = 3 * rb * m_cur - la
        mat_right = mat_mul(rm, mat_cur)
        word_right = rw + word_cur
        farey_right = Fraction(farey_cur.numerator + rf.numerator, farey_cur.denominator + rf.denominator)
        triple_right = tuple(sorted((rb, m_cur, m_right)))
        if rb == 1:
            spine_right = "fibonacci"
        elif rb == 2:
            spine_right = "pell"
        else:
            spine_right = "interior"

        right_node = MarkovNode(
            node_id=next_id,
            parent_id=node.node_id,
            depth=node.depth + 1,
            path=node.path + "R",
            triple=triple_right,  # type: ignore[arg-type]
            farey=farey_right,
            matrix=mat_right,
            cf_word=minimal_period(word_right),
            spine=spine_right,
        )
        next_id += 1
        nodes.append(right_node)
        queue.append((right_node, m_cur, farey_cur, mat_cur, word_cur, rb, rf, rm, rw))

    return nodes


def markov_numbers_up_to(bound: int) -> List[int]:
    """
    Generate all Markov numbers <= bound via BFS on the Markov tree.
    Guaranteed complete because every non-singular child strictly increases max(x,y,z).
    """
    found = set()
    if bound >= 1:
        found.add(1)
    if bound >= 2:
        found.add(2)
    if bound < 5:
        return sorted(found)

    stack = [(1, 2, 5)]
    while stack:
        a, b, m = stack.pop()
        if m > bound:
            continue
        found.add(m)
        c1 = 3 * a * m - b
        if c1 <= bound:
            stack.append((a, m, c1))
        c2 = 3 * b * m - a
        if c2 <= bound:
            stack.append((b, m, c2))
    return sorted(found)


def zagier_asymptotic(x: float) -> float:
    """
    Zagier's (1982) asymptotic for the counting function M(X) = #{Markov numbers <= X}:
        M(X) = C * (log(3X))^2 + O(log(X) * (log log X)^2)
    with C ≈ 0.18071704711507...
    """
    C_ZAGIER = 0.18071704711507
    if x <= 1:
        return 0.0
    return C_ZAGIER * (math.log(3.0 * x) ** 2)


def verify_uniqueness_up_to(bound: int) -> Dict[str, object]:
    """
    Check the Markov Uniqueness Conjecture (Frobenius 1913) for all Markov triples
    with max entry <= bound, and verify modular arithmetic laws.
    """
    triples_by_m: Dict[int, List[Tuple[int, int, int]]] = {}
    if bound >= 1:
        triples_by_m[1] = [(1, 1, 1)]
    if bound >= 2:
        triples_by_m[2] = [(1, 1, 2)]

    stack = [(1, 2, 5)]
    while stack:
        a, b, m = stack.pop()
        if m > bound:
            continue
        t = tuple(sorted((a, b, m)))
        triples_by_m.setdefault(m, []).append(t)  # type: ignore[arg-type]
        c1 = 3 * a * m - b
        if c1 <= bound:
            stack.append((a, m, c1))
        c2 = 3 * b * m - a
        if c2 <= bound:
            stack.append((b, m, c2))

    duplicates = {m: ts for m, ts in triples_by_m.items() if len(ts) > 1}
    ms = sorted(triples_by_m.keys())
    odd_mod4 = set(m % 4 for m in ms if m % 2 == 1)
    even_mod32 = set(m % 32 for m in ms if m % 2 == 0)
    return {
        "bound": bound,
        "count": len(ms),
        "unique": len(duplicates) == 0,
        "duplicates": duplicates,
        "odd_mod4": odd_mod4,
        "even_mod32": even_mod32,
    }


if __name__ == "__main__":
    tree = generate_markov_tree(max_depth=5)
    print(f"Generated {len(tree)} Markov tree nodes (depth <= 5):\n")
    header = f"{'m':>6} | {'Triple':<15} | {'Farey':>6} | {'L_m':>10} | {'alpha_m':<18} | {'Period'}"
    print(header)
    print("-" * len(header))
    for node in sorted(tree, key=lambda n: n.m)[:14]:
        print(
            f"{node.m:>6} | {str(node.triple):<15} | {str(node.farey):>6} | "
            f"{node.lagrange_number:>10.6f} | {node.alpha_formula_str:<18} | "
            f"{format_cf_compact(node.cf_word)}"
        )
    print("\nUniqueness check up to 10^6:", verify_uniqueness_up_to(10**6))
