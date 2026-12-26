"""
Automated mathematical verification tests for the Lagrange–Markov spectrum modules.
Cross-checks every theorem and numerical table entry in
`docs/markov_lagrange_irrationality.tex`.
"""

import math
from fractions import Fraction

import pytest

from lagrange_markov_spectrum.src.markov_tree import (
    MAT_A,
    MAT_B,
    MAT_M1,
    MAT_M2,
    generate_markov_tree,
    is_markov_triple,
    markov_numbers_up_to,
    mat_commutator,
    mat_det,
    mat_tr,
    verify_uniqueness_up_to,
    zagier_asymptotic,
)
from lagrange_markov_spectrum.src.lagrange_spectrum import (
    FREIMAN_CONSTANT,
    cantor_sumset_intervals,
    compute_periodic_spectrum,
    convergent_qualities,
    e_cf_terms,
    eval_purely_periodic_cf,
    find_spectrum_gaps,
    lagrange_number_periodic,
    perron_shifts,
    pi_cf_terms,
)


def test_fricke_commutator_trace_identity():
    """Verify tr(A B A^{-1} B^{-1}) = -2 for both (A, B) and (M_1, M_2)."""
    for X, Y in [(MAT_A, MAT_B), (MAT_M1, MAT_M2)]:
        assert mat_det(X) == 1
        assert mat_det(Y) == 1
        comm = mat_commutator(X, Y)
        assert mat_det(comm) == 1
        assert mat_tr(comm) == -2


def test_markov_tree_invariants():
    """Every node satisfies Markov's equation, det(M)=1, tr(M)=3m, and L([w_m])=L_m."""
    tree = generate_markov_tree(max_depth=6)
    assert len(tree) == 1 + 1 + 1 + 2 + 4 + 8 + 16  # 33 nodes

    for node in tree:
        x, y, z = node.triple
        assert is_markov_triple(x, y, z), f"Invalid triple {node.triple}"
        assert mat_det(node.matrix) == 1
        assert mat_tr(node.matrix) == 3 * node.m
        # For non-singular triples (depth >= 2), bottom-left entry equals m
        if node.depth >= 2:
            assert node.matrix[1][0] == node.m

        # Verify Perron formula on the generated CF word matches sqrt(9 - 4/m^2)
        L_perron = lagrange_number_periodic(node.cf_word)
        assert math.isclose(L_perron, node.lagrange_number, rel_tol=1e-12, abs_tol=1e-12)

        # Verify canonical quadratic form discriminant is 9m^2 - 4
        k, ell, A_c, B_c, C_c = node.quadratic_form
        disc = B_c * B_c - 4 * A_c * C_c
        assert disc == 9 * node.m * node.m - 4


def test_manuscript_table_1():
    """Cross-check all 7 rows of Table 1 in markov_lagrange_irrationality.tex."""
    tree = generate_markov_tree(max_depth=6)
    by_m = {node.m: node for node in tree}

    expected_rows = [
        (1, (1, 1, 1), math.sqrt(5), (1 + math.sqrt(5)) / 2, (1,)),
        (2, (1, 1, 2), 2 * math.sqrt(2), 1 + math.sqrt(2), (2,)),
        (5, (1, 2, 5), math.sqrt(221) / 5, (9 + math.sqrt(221)) / 10, (2, 2, 1, 1)),
        (13, (1, 5, 13), math.sqrt(1517) / 13, (23 + math.sqrt(1517)) / 26, (2, 2, 1, 1, 1, 1)),
        (29, (2, 5, 29), math.sqrt(7565) / 29, (53 + math.sqrt(7565)) / 58, (2, 2, 2, 2, 1, 1)),
        (34, (1, 13, 34), 10 * math.sqrt(26) / 17, (15 + 5 * math.sqrt(26)) / 17, (2, 2, 1, 1, 1, 1, 1, 1)),
        (89, (1, 34, 89), math.sqrt(71285) / 89, (157 + math.sqrt(71285)) / 178, (2, 2, 1, 1, 1, 1, 1, 1, 1, 1)),
    ]

    for m, triple, L_exp, alpha_exp, cf_exp in expected_rows:
        node = by_m[m]
        assert node.triple == triple
        assert math.isclose(node.lagrange_number, L_exp, rel_tol=1e-12)
        assert math.isclose(node.canonical_alpha, alpha_exp, rel_tol=1e-12)
        assert node.cf_word == cf_exp


def test_uniqueness_and_modular_laws():
    """Verify Markov Uniqueness up to 10^5 and parity/mod laws."""
    res = verify_uniqueness_up_to(10**5)
    assert res["unique"] is True
    assert res["odd_mod4"] == {1}
    assert res["even_mod32"] == {2}
    # First 10 Markov numbers
    ms = markov_numbers_up_to(250)
    assert ms == [1, 2, 5, 13, 29, 34, 89, 169, 194, 233]
    # Zagier asymptotic is within ~25% at 10^6
    count_1e6 = len(markov_numbers_up_to(10**6))
    est_1e6 = zagier_asymptotic(10**6)
    assert 0.75 * est_1e6 < count_1e6 < 1.25 * est_1e6


def test_perron_exact_landmarks():
    """Verify exact Perron formula values for key periodic continued fractions."""
    assert math.isclose(lagrange_number_periodic((1,)), math.sqrt(5), rel_tol=1e-12)
    assert math.isclose(lagrange_number_periodic((2,)), math.sqrt(8), rel_tol=1e-12)
    assert math.isclose(lagrange_number_periodic((2, 1)), math.sqrt(12), rel_tol=1e-12)
    assert math.isclose(lagrange_number_periodic((3,)), math.sqrt(13), rel_tol=1e-12)
    assert math.isclose(FREIMAN_CONSTANT, 4.52782956616, rel_tol=1e-9)

    # Check perron_shifts agrees with lagrange_number_periodic
    for w in [(2, 2, 1, 1), (2, 1), (3, 1, 2), (2, 1, 1, 3)]:
        shifts = perron_shifts(w)
        max_shift = max(s["perron_sum"] for s in shifts)
        assert math.isclose(max_shift, lagrange_number_periodic(w), rel_tol=1e-12)


def test_pi_355_113_convergent_quality():
    """Verify that pi's convergent 355/113 achieves lambda ≈ 293.6 as stated in Section 1."""
    quals = convergent_qualities(pi_cf_terms(20))
    # n=3 corresponds to p_3/q_3 = 355/113 (followed by a_4 = 292)
    q_355 = [q for q in quals if q["n"] == 3][0]
    assert 293.0 < q_355["lambda"] < 294.5


def test_cantor_sumset_halls_ray_mechanism():
    """
    Verify Hall's 1947 mechanism:
      - K(2) + K(2) has persistent gaps (coverage < 100%)
      - K(4) + K(4) closes all gaps into a solid interval (coverage == 100%, 0 gaps)
    """
    k2 = cantor_sumset_intervals(2, depth=6)
    k4 = cantor_sumset_intervals(4, depth=3)

    assert k2["num_gaps"] > 0
    assert k2["coverage_fraction"] < 0.99
    assert k4["num_gaps"] == 0
    assert math.isclose(k4["coverage_fraction"], 1.0, abs_tol=1e-12)


def test_full_spectrum_enumeration_and_gaps():
    """Verify periodic spectrum enumeration produces real points in [3, F] and finds gaps."""
    pts = compute_periodic_spectrum(specs=(((1, 2), 10), ((1, 2, 3), 6)), max_value=5.0)
    vals = [p.value for p in pts]
    assert len(vals) > 200
    assert vals[0] == pytest.approx(math.sqrt(5), rel=1e-12)
    # Must contain points in (3, F)
    in_trans = [v for v in vals if 3.0 < v < FREIMAN_CONSTANT]
    assert len(in_trans) > 100
    # Must find genuine open gaps in [3, 3.5]
    gaps = find_spectrum_gaps(vals, low=3.0, high=3.5, min_gap=0.01)
    assert len(gaps) >= 2
