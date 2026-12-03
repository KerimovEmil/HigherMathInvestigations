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


def plot_elliptic_curve(
    points: list[Tuple[int, Tuple[Fraction, Fraction]]],
    save_path: str = "plots/elliptic_curve_diophantine_4.png",
    show: bool = False,
) -> None:
    """Plot Y^2 = X^3 + 109*X^2 + 224*X, shade the regions where (x, y, z)
    are all positive (or all negative), and plot P, 2P, ..., kP.

    Positive-solution region analysis:
    ----------------------------------
    From x = 56 - X + Y, y = 56 - X - Y, z = -12*X - 56:
      - All positive (x, y, z > 0) iff X < -14/3 and |Y| < 56 - X.
        On the curve Y^2 = X^3 + 109*X^2 + 224*X, this holds on two small
        arcs of the oval:
          1) Left tip:   X in [r1, -56 - 28*sqrt(3))  ~ [-106.905, -104.497)
          2) Right band: X in (-56 + 28*sqrt(3), -14/3) ~ (-7.503, -4.667)
      - All negative (x, y, z < 0) iff X > 56 and |Y| < X - 56.
        Since X^3 + 109*X^2 + 224*X > (X - 56)^2 for all X > 56, no real
        point on the curve lies in the all-negative region.
    """
    import os
    import numpy as np
    import matplotlib.pyplot as plt

    # Roots of X^3 + 109*X^2 + 224*X = 0
    disc = math.sqrt(A * A - 4 * B)
    r1 = (-A - disc) / 2.0  # ~ -106.9047
    r2 = (-A + disc) / 2.0  # ~ -2.0953

    # Exact X-boundaries where |Y| = 56 - X and z = 0
    x_pos_left_end = -56.0 - 28.0 * math.sqrt(3.0)   # ~ -104.4974
    x_pos_right_start = -56.0 + 28.0 * math.sqrt(3.0)  # ~ -7.5026
    x_z_zero = -56.0 / 12.0                          # ~ -4.6667

    def curve_y(x_arr: np.ndarray) -> np.ndarray:
        return np.sqrt(np.maximum(0.0, x_arr**3 + A * x_arr**2 + B * x_arr))

    # Dense grids for the oval and unbounded branch (with endpoint clustering)
    t = np.linspace(0.0, np.pi, 4000)
    x_oval = 0.5 * (r1 + r2) - 0.5 * (r2 - r1) * np.cos(t)
    y_oval = curve_y(x_oval)

    x_branch = np.linspace(0.0, 35.0, 2000)
    y_branch = curve_y(x_branch)

    # Positive-solution arcs on the oval
    x_arc_left = np.linspace(r1, x_pos_left_end, 600)
    y_arc_left = curve_y(x_arc_left)
    x_arc_right = np.linspace(x_pos_right_start, x_z_zero, 600)
    y_arc_right = curve_y(x_arc_right)

    fig, (ax_main, ax_zoom) = plt.subplots(1, 2, figsize=(15, 6.5))
    fig.suptitle(
        r"Elliptic Curve $Y^2 = X^3 + 109X^2 + 224X$ and Multiples $kP$ for "
        r"$\frac{x}{y+z} + \frac{y}{z+x} + \frac{z}{x+y} = 4$",
        fontsize=13,
        fontweight="bold",
    )

    def draw_panel(ax, xlim: Tuple[float, float], ylim: Tuple[float, float], is_zoom: bool) -> None:
        # Shade the all-positive plane region: X < -14/3 and |Y| < 56 - X
        x_shade = np.linspace(xlim[0], min(x_z_zero, xlim[1]), 500)
        if len(x_shade) > 1 and x_shade[0] < x_shade[-1]:
            ax.fill_between(
                x_shade,
                -(56.0 - x_shade),
                56.0 - x_shade,
                color="#2ecc71",
                alpha=0.15,
                label=r"All-positive region ($x, y, z > 0$: $X < -\frac{14}{3},\; |Y| < 56 - X$)",
            )
            ax.plot(x_shade, 56.0 - x_shade, "--", color="#27ae60", lw=1.0, alpha=0.6)
            ax.plot(x_shade, -(56.0 - x_shade), "--", color="#27ae60", lw=1.0, alpha=0.6)
        ax.axvline(x_z_zero, color="#27ae60", ls=":", lw=1.1, alpha=0.7)

        # Plot elliptic curve components
        ax.plot(x_oval, y_oval, color="#2c3e50", lw=1.8, label=r"$Y^2 = X^3 + 109X^2 + 224X$")
        ax.plot(x_oval, -y_oval, color="#2c3e50", lw=1.8)
        ax.plot(x_branch, y_branch, color="#2c3e50", lw=1.8)
        ax.plot(x_branch, -y_branch, color="#2c3e50", lw=1.8)

        # Highlight exact arcs of the curve yielding positive (x, y, z)
        ax.plot(x_arc_left, y_arc_left, color="#16a085", lw=3.5, label="Curve arcs with $x, y, z > 0$")
        ax.plot(x_arc_left, -y_arc_left, color="#16a085", lw=3.5)
        ax.plot(x_arc_right, y_arc_right, color="#16a085", lw=3.5)
        ax.plot(x_arc_right, -y_arc_right, color="#16a085", lw=3.5)

        # Coordinate axes
        ax.axhline(0, color="gray", lw=0.7, alpha=0.5)
        ax.axvline(0, color="gray", lw=0.7, alpha=0.5)

        # Plot points kP
        offsets_main = {
            1: (6, 8),
            2: (7, 4),
            3: (0, 10),
            4: (7, -14),
            5: (0, -16),
            6: (7, -6),
            7: (6, -14),
            9: (-24, 10),
        }
        offsets_zoom = {
            1: (8, 4),
            4: (8, -12),
            7: (8, -6),
            9: (-26, -14),
        }
        offsets = offsets_zoom if is_zoom else offsets_main

        for k, pt in points:
            px, py = float(pt[0]), float(pt[1])
            if not (xlim[0] <= px <= xlim[1] and ylim[0] <= py <= ylim[1]):
                continue
            xyz = curve_to_xyz(pt)
            is_pos = xyz is not None and all(v > 0 for v in xyz)
            if is_pos:
                ax.scatter(
                    [px], [py], color="#f1c40f", edgecolor="#1e8449",
                    s=180, marker="*", zorder=6, label=f"{k}P (positive solution!)"
                )
            else:
                ax.scatter([px], [py], color="#e74c3c", edgecolor="white", s=55, zorder=5)

            dx, dy = offsets.get(k, (6, 6))
            ax.annotate(
                f"{k}P",
                (px, py),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=9.5,
                fontweight="bold" if is_pos else "normal",
                color="#145a32" if is_pos else "#922b21",
                zorder=7,
            )

        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.set_xlabel("X")
        ax.set_ylabel("Y")
        ax.grid(True, alpha=0.25)

    # Left panel: full oval + part of unbounded branch
    draw_panel(ax_main, xlim=(-115, 35), ylim=(-480, 480), is_zoom=False)
    ax_main.set_title("Full Curve (Oval + Unbounded Branch)")
    ax_main.annotate(
        "8P ≈ (5200.6, 378953.2)\n(off-scale on upper branch)",
        xy=(34.5, 455),
        xytext=(-18, 390),
        arrowprops=dict(arrowstyle="->", color="#e74c3c", lw=1.3),
        fontsize=8.5,
        color="#922b21",
    )

    # Right panel: zoom around right positive band where 9P lands
    draw_panel(ax_zoom, xlim=(-10.0, 2.5), ylim=(-75, 75), is_zoom=True)
    ax_zoom.set_title("Zoom Around Right Positive Band (9P Lands Inside)")

    # Single shared legend below both panels so no curve points are obscured
    handles, labels = ax_main.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=8.5, framealpha=0.95)
    plt.tight_layout(rect=(0, 0.06, 1, 0.94))
    if save_path:
        os.makedirs(os.path.dirname(save_path) or ".", exist_ok=True)
        fig.savefig(save_path, dpi=180)
        print(f"\nSaved elliptic curve plot to: {save_path}")
    if show:
        plt.show()
    plt.close(fig)


def main() -> None:
    # Step 1: Brute-force one initial point P on Y^2 = X^3 + 109*X^2 + 224*X
    P = find_initial_point()
    print(f"Found initial point P = ({P[0]}, {P[1]}) -> (x, y, z) = {curve_to_xyz(P)}")

    # Step 2: Repeatedly add P (P, 2P, 3P, ...) until x, y, z are all positive
    current = P
    k = 1
    points: list[Tuple[int, Tuple[Fraction, Fraction]]] = []
    while True:
        points.append((k, current))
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

    # Step 3: Plot the elliptic curve, positive regions, and P, 2P, ..., kP
    plot_elliptic_curve(points)


if __name__ == "__main__":
    main()
