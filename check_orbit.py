"""Checks the billiard orbit of the cone construction with 180-digit decimal arithmetic (standard library only)."""

from decimal import Decimal, getcontext
from fractions import Fraction

PRECISION = 180
TAIL_INDEX = 256
LAST_COLLISION = 20
TOLERANCE = Decimal("1e-155")


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def add(u, v):
    return tuple(a + b for a, b in zip(u, v))


def sub(u, v):
    return tuple(a - b for a, b in zip(u, v))


def mul(a, v):
    return tuple(a * b for b in v)


def norm(v):
    return dot(v, v).sqrt()


def unit(v):
    return mul(1 / norm(v), v)


def cross(u, v):
    a, b, c = u
    d, e, f = v
    return b * f - c * e, c * d - a * f, a * e - b * d


def arctan(x):
    assert 0 <= x < Decimal("0.6")
    result = x
    power = x
    step = 1
    while True:
        power *= -(x * x)
        step += 2
        updated = result + power / step
        if updated == result:
            return result
        result = updated


def sine(x):
    result = x
    term = x
    order = 1
    while True:
        term *= -(x * x) / ((order + 1) * (order + 2))
        order += 2
        updated = result + term
        if updated == result:
            return result
        result = updated


def angle(u, v):
    assert dot(u, v) > 0
    return arctan(norm(cross(u, v)) / dot(u, v))


def projected_x_slope(p, m):
    horizontal = Decimal(1), m, Decimal(0)
    return sub(horizontal, mul(dot(p, horizontal) / dot(p, p), p))


def bisector_slopes(nodes, m):
    slopes = [None]
    for i in range(1, LAST_COLLISION + 2):
        left = unit(projected_x_slope(nodes[i], m[i]))
        right = unit(projected_x_slope(nodes[i], m[i - 1]))
        summed = add(left, right)
        # Undo the projection modulo the radial direction.
        unprojected = sub(summed, mul(summed[2], nodes[i]))
        slopes.append(unprojected[1] / unprojected[0])
    return slopes


def verify_moments(x, y, m, b):
    for i in range(1, LAST_COLLISION + 1):
        width = x[i] - x[i + 1]
        delta = b[i] - b[i + 1]
        center = (b[i] - m[i]) / delta
        epsilon = min(center, 1 - center)
        gamma = (center - epsilon / 2) / (1 - epsilon)
        halfwidth = epsilon / 4
        assert m[i + 1] < b[i + 1] < m[i] < b[i]
        assert epsilon >= 2 * x[i] ** 2 / 10
        assert 0 < gamma - halfwidth < gamma + halfwidth < 1
        mass = delta * (epsilon + (1 - epsilon))
        first_moment = delta * width * (epsilon / 2 + (1 - epsilon) * gamma)
        predicted_height = y[i + 1] + b[i + 1] * width + mass * width - first_moment
        assert abs(predicted_height - y[i]) <= TOLERANCE * m[i] * width


def collision_times(points):
    times = [Decimal(0), Decimal(0)]
    for i in range(1, LAST_COLLISION + 1):
        times.append(times[-1] + norm(sub(points[i + 1], points[i])))
    origin = times[2] / 2
    return [instant - origin for instant in times]


def verify_collision(points, nodes, b, i):
    incoming = unit(sub(points[i], points[i - 1]))
    outgoing = unit(sub(points[i + 1], points[i]))
    x, y, _ = nodes[i]
    normal = unit((-b[i], Decimal(1), b[i] * x - y))
    incident = dot(incoming, normal)
    emergent = dot(outgoing, normal)
    assert incident < 0 < emergent
    reflected = sub(incoming, mul(2 * incident, normal))
    residual = norm(sub(outgoing, reflected))
    assert residual < TOLERANCE
    assert abs(incident + emergent) < TOLERANCE
    line_distance_error = abs(norm(cross(points[i], outgoing)) - 1)
    assert line_distance_error < TOLERANCE
    return -incident, residual, line_distance_error


def exact_small_polynomial():
    # Normalized Beta(3,3) density, integral 1 and mean 1/2.
    coeffs = {2: 30, 3: -60, 4: 30}
    mass = sum(Fraction(value, power + 1) for power, value in coeffs.items())
    moment = sum(Fraction(value, power + 2) for power, value in coeffs.items())
    assert mass == 1 and moment == Fraction(1, 2)
    # Interpolate on [0,1] with slopes 0 and 2, and chord slope 1.
    midpoint = 2 * sum(
        Fraction(value, (power + 1) * (power + 2)) / 2 ** (power + 2)
        for power, value in coeffs.items()
    )
    assert midpoint == Fraction(5, 32)
    assert midpoint < Fraction(1, 2)
    print(f"exact interpolation: mass={mass}, mean={moment}, midpoint={midpoint}")


def main():
    getcontext().prec = PRECISION
    x = [Decimal(2) ** (-i) for i in range(TAIL_INDEX + 2)]
    m = [Decimal(2) ** (-(i * i)) for i in range(TAIL_INDEX + 1)]
    y = [Decimal(0)] * (TAIL_INDEX + 2)
    for i in range(TAIL_INDEX, 0, -1):
        y[i] = y[i + 1] + m[i] * (x[i] - x[i + 1])
    nodes = [(x[i], y[i], Decimal(1)) for i in range(TAIL_INDEX + 1)]
    # The tail is between the final great-circle distance to the pole and
    # the length bound from the affine chart. For a conservative error
    # bound, atan(x) >= x - x**3/3 and sqrt(1 + m*m) <= 1 + m*m/2.
    pole = (Decimal(0), Decimal(0), Decimal(1))
    last_x = x[TAIL_INDEX]
    tail_bound = last_x ** 3 / 3 + last_x * m[TAIL_INDEX] ** 2 / 2
    tail = angle(nodes[-1], pole)
    remaining = [Decimal(0)] * (TAIL_INDEX + 1)
    remaining[-1] = tail
    for i in range(TAIL_INDEX - 1, 0, -1):
        remaining[i] = remaining[i + 1] + angle(nodes[i], nodes[i + 1])
    b = bisector_slopes(nodes, m)
    verify_moments(x, y, m, b)
    points = [None] + [
        mul(1 / sine(remaining[i]), unit(nodes[i]))
        for i in range(1, LAST_COLLISION + 2)
    ]
    times = collision_times(points)
    exact_small_polynomial()
    print(f"decimal digits={PRECISION}, tail index={TAIL_INDEX}, seed=none")
    print(f"analytic upper bound on tail angle error (apart from rounding): {tail_bound:.6E}")
    print(f"moment and support checks: intervals 1..{LAST_COLLISION}")
    print("i  collision_time        |incoming normal|   reflection residual")
    min_incidence = Decimal(1)
    max_residual = max_distance_error = Decimal(0)
    for i in range(2, LAST_COLLISION + 1):
        incidence, residual, distance_error = verify_collision(points, nodes, b, i)
        assert times[i] > max(times[i - 1], 0)
        min_incidence = min(min_incidence, incidence)
        max_residual = max(max_residual, residual)
        max_distance_error = max(max_distance_error, distance_error)
        if i in (2, 3, 4, 8, 16, 20):
            print(f"{i:2} {times[i]:>20.12E} {incidence:>19.10E} {residual:>21.10E}")
    print(f"min incidence={min_incidence:.6E}, max reflection residual={max_residual:.6E}")
    print(f"max error in flight-line distance from vertex={max_distance_error:.6E}")


if __name__ == "__main__":
    main()
