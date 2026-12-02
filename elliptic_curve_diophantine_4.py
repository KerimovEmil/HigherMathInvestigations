"""
Positive Integer Solutions to:

    x / (y + z) + y / (z + x) + z / (x + y) = 4

Based on Alon Amit's Quora post (following Bremner & MacLeod, 2014):
https://www.quora.com/How-do-you-find-the-positive-integer-solutions-to-frac-x-y+z-+-frac-y-z+x-+-frac-z-x+y-4/answer/Alon-Amit

===============================================================================
1. ORIGINAL PROBLEM IN (x, y, z)
===============================================================================
Find positive integers x, y, z > 0 such that:

    x / (y + z) + y / (z + x) + z / (x + y) = 4

The equation is homogeneous: multiplying (x, y, z) by any nonzero constant
gives the same value. Thus any rational solution (x, y, z) can be scaled to
coprime integers, and if all three are negative we can negate all three to get
a positive integer solution.

===============================================================================
2. SIMPLE DERIVATION INTO ELLIPTIC CURVE FORM (Y^2 = X^3 + 109*X^2 + 224*X)
===============================================================================
Step 1: Exploit symmetry in x and y.
    Because the equation is homogeneous, scale (x, y, z) so that x + y = 2.
    Write:
        x = 1 + d,    y = 1 - d,    z = 2*w
    (equivalently, d = (x - y) / (x + y) and w = z / (x + y)).

    Substitute into the original equation:
        (1 + d) / (1 + 2*w - d) + (1 - d) / (1 + 2*w + d) + w = 4

Step 2: Combine the first two fractions.
        [ (1 + d)(1 + 2*w + d) + (1 - d)(1 + 2*w - d) ]
        ----------------------------------------------- = 4 - w
                        (1 + 2*w)^2 - d^2

    The odd powers of d cancel in the numerator, leaving 2*(1 + 2*w + d^2):
        2*(1 + 2*w) + 2*d^2 = (4 - w) * ((1 + 2*w)^2 - d^2)

    Collect d^2 on the left:
        (6 - w) * d^2 = (4 - w)*(1 + 2*w)^2 - 2*(1 + 2*w)
                      = (2*w + 1) * ((4 - w)*(2*w + 1) - 2)
                      = (2*w + 1) * (-2*w^2 + 7*w + 2)

    Therefore:
        d^2 = [(2*w + 1) / (6 - w)] * (-2*w^2 + 7*w + 2)

Step 3: Fractional-linear substitution to isolate the cubic.
    Let u = (6 - w) / (2*w + 1), which inverts to w = (6 - u) / (2*u + 1).
    Substituting w into (-2*w^2 + 7*w + 2) gives:
        -2*w^2 + 7*w + 2 = (-8*u^2 + 109*u - 28) / (2*u + 1)^2

    So:
        d^2 = (-8*u^2 + 109*u - 28) / [ u * (2*u + 1)^2 ]

Step 4: Scale to standard Weierstrass form.
    Set X = -28 / u   (so u = -28 / X and 2*u + 1 = (X - 56) / X)
    and Y = (56 - X) * d.

    Then:
        Y^2 = (56 - X)^2 * d^2
            = X^2 * (2*u + 1)^2 * d^2
            = X^2 * (-8*(-28/X)^2 + 109*(-28/X) - 28) / (-28/X)
            = X^3 + 109*X^2 + 224*X

    This is our elliptic curve:
        Y^2 = X^3 + 109*X^2 + 224*X

Step 5: Mapping a point (X, Y) on the curve back to (x, y, z).
    We have:
        d = Y / (56 - X)
        w = (6 - u) / (2*u + 1) = (6 + 28/X) / (1 - 56/X) = (-6*X - 28) / (56 - X)

    Multiplying (x, y, z) = (1 + d, 1 - d, 2*w) by (56 - X) gives the simple
    linear map back to the original variables:
        x = 56 - X + Y
        y = 56 - X - Y
        z = -12*X - 56
"""

from fractions import Fraction
import math
from typing import Optional, Tuple

# Elliptic curve parameters for Y^2 = X^3 + A*X^2 + B*X
A = 109
B = 224

Point = Optional[Tuple[Fraction, Fraction]]  # None represents the point at infinity O


def curve_to_xyz(point: Point) -> Optional[Tuple[int, int, int]]:
    """Convert a rational point (X, Y) on Y^2 = X^3 + 109*X^2 + 224*X
    into a reduced integer triple (x, y, z) for the original equation.

    Returns None if the point maps to a degenerate triple (any denominator
    y + z, z + x, or x + y equals 0).
    """
    if point is None:
        return None

    X, Y = point
    x = 56 - X + Y
    y = 56 - X - Y
    z = -12 * X - 56

    # Reject degenerate points where any fraction denominator in the original problem is 0
    if y + z == 0 or z + x == 0 or x + y == 0:
        return None

    # Clear denominators to obtain integers
    denom = math.lcm(x.denominator, y.denominator, z.denominator)
    xi, yi, zi = int(x * denom), int(y * denom), int(z * denom)

    # Divide out the greatest common divisor
    g = math.gcd(abs(xi), abs(yi), abs(zi))
    xi, yi, zi = xi // g, yi // g, zi // g

    # Homogeneity lets us flip all signs if all three are negative
    if xi < 0 and yi < 0 and zi < 0:
        xi, yi, zi = -xi, -yi, -zi

    return (xi, yi, zi)


def find_initial_point(max_abs_x: int = 1000) -> Tuple[Fraction, Fraction]:
    """Find ONE valid (non-degenerate) integer point (X, Y) on the elliptic curve
        Y^2 = X^3 + 109*X^2 + 224*X
    by brute-force search over small integers X = 1, -1, 2, -2, ...

    Degenerate points (such as torsion points (0, 0) and (4, 52) where one of
    x+y, y+z, z+x vanishes) are skipped.
    """
    for mag in range(1, max_abs_x + 1):
        for X in (mag, -mag):
            rhs = X**3 + A * X**2 + B * X
            if rhs < 0:
                continue
            Y = math.isqrt(rhs)
            if Y * Y == rhs:
                candidate = (Fraction(X), Fraction(Y))
                if curve_to_xyz(candidate) is not None:
                    return candidate
    raise ValueError(f"No valid integer point found with |X| <= {max_abs_x}")


def add_points(P: Point, Q: Point = None) -> Point:
    """Add two points P and Q on the elliptic curve Y^2 = X^3 + A*X^2 + B*X
    using the chord-and-tangent group law. If Q is omitted (or Q == P),
    computes 2*P via the tangent method.

    Derivation (intersection of a line with the elliptic curve):
    ------------------------------------------------------------
    Let P = (X1, Y1) and Q = (X2, Y2) lie on the curve:
        Y^2 = X^3 + A*X^2 + B*X

    1. Draw the line through P and Q:
           Y = m*(X - X1) + Y1

       - Secant case (P != Q, with X1 != X2):
         The slope is simply:
             m = (Y2 - Y1) / (X2 - X1)

       - Tangent case (P == Q, with Y1 != 0):
         Implicitly differentiate Y^2 = X^3 + A*X^2 + B*X with respect to X:
             2*Y * (dY/dX) = 3*X^2 + 2*A*X + B
         Solving for the tangent slope at (X1, Y1):
             m = (3*X1^2 + 2*A*X1 + B) / (2*Y1)

       - Vertical line case (X1 == X2 and (Y1 != Y2 or Y1 == 0)):
         The line is vertical and meets the curve again only at the point at
         infinity O (represented by None), so P + Q = O.

    2. Intersect the line with the curve:
       Substitute Y = m*(X - X1) + Y1 into Y^2 = X^3 + A*X^2 + B*X:
           [m*(X - X1) + Y1]^2 = X^3 + A*X^2 + B*X

       Rearranging into a monic cubic polynomial in X:
           X^3 + (A - m^2)*X^2 + (...) * X + (...) = 0

       We already know two roots of this cubic: X1 and X2 (with X1 = X2 as a
       double root in the tangent case). By Vieta's formulas, the sum of all
       three roots equals the negative coefficient of X^2:
           X1 + X2 + X3 = -(A - m^2) = m^2 - A

       Therefore the third intersection point has X-coordinate:
           X3 = m^2 - A - X1 - X2

    3. Reflect across the X-axis to obtain the group sum P + Q:
       The third intersection point lies on the line at:
           Y_line = m*(X3 - X1) + Y1

       In the elliptic curve group law, P + Q is the reflection of this third
       intersection point across the X-axis (negating Y):
           Y3 = -Y_line = m*(X1 - X3) - Y1

    Because m, X1, Y1, X2, Y2, A, B are all rational, (X3, Y3) is guaranteed
    to be another rational point on the elliptic curve.
    """
    if Q is None:
        Q = P
    if P is None:
        return Q
    if Q is None:
        return P

    x1, y1 = P
    x2, y2 = Q

    if x1 == x2:
        # Either P == -Q (vertical secant) or Y1 == 0 (vertical tangent)
        if y1 != y2 or y1 == 0:
            return None
        # Tangent slope at P == Q
        m = (3 * x1 * x1 + 2 * A * x1 + B) / (2 * y1)
    else:
        # Secant slope through distinct points P and Q
        m = (y2 - y1) / (x2 - x1)

    x3 = m * m - A - x1 - x2
    y3 = m * (x1 - x3) - y1
    return (x3, y3)


def main() -> None:
    # Step 1: Brute-force one initial point P on Y^2 = X^3 + 109*X^2 + 224*X
    P = find_initial_point()
    print(f"Found initial point P = ({P[0]}, {P[1]}) -> (x, y, z) = {curve_to_xyz(P)}")

    # Step 2: Repeatedly add P (P, 2P, 3P, ...) until x, y, z are all positive
    current = P
    k = 1
    while True:
        xyz = curve_to_xyz(current)
        if xyz is not None and all(v > 0 for v in xyz):
            x, y, z = xyz
            print(f"\nFound positive integer solution at {k}*P:")
            print(f"  x ({len(str(x))} digits) = {x}")
            print(f"  y ({len(str(y))} digits) = {y}")
            print(f"  z ({len(str(z))} digits) = {z}")

            # Verify exact equality in rational arithmetic
            lhs = Fraction(x, y + z) + Fraction(y, z + x) + Fraction(z, x + y)
            assert lhs == 4, f"Verification failed: LHS = {lhs}"
            print(f"\nVerified: x/(y+z) + y/(z+x) + z/(x+y) = {lhs}")
            break

        current = add_points(current, P)
        k += 1


if __name__ == "__main__":
    main()
