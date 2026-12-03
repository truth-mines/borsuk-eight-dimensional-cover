"""Exact angular and distance certificates for an 86-part Borsuk cover."""

from fractions import Fraction as Q
from itertools import combinations, product


def require(condition, message):
    if not condition:
        raise ValueError(message)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def clipped_simplex(vertices, values):
    """Vertices of the simplex cut by the halfspace of nonnegative values."""
    inside = [v for v, value in zip(vertices, values, strict=True) if value >= 0]
    for (x, a), (y, b) in combinations(zip(vertices, values, strict=True), 2):
        if a * b < 0:
            weight = Q(a, a - b)
            inside.append(tuple((1 - weight) * u + weight * v for u, v in zip(x, y, strict=True)))
    return inside


def angular_bounds(a, mu):
    stairs = [tuple([1] * k + [0] * (6 - k)) for k in range(7)]
    axis = clipped_simplex(stairs, [a - 1 - sum(b) + 2 * b[-1] for b in stairs])
    max_norm_sq = 1 + max(dot(b, b) for b in axis)
    require(Q(2, max_norm_sq) - 1 >= -mu, "coordinate region is too wide")

    steps = [(1,) * 7, (-1,) + (1,) * 6]
    steps.extend(tuple([0] * k + [1] * (7 - k)) for k in range(2, 7))
    half = clipped_simplex(steps, [sum(x) - a for x in steps])
    # Opposite order minimizes the inner product among relative permutations.
    def modified_product(x, y):
        return (1 - mu) * dot(x, y[::-1]) + 2 * mu * sum(x) * sum(y) / 7

    minimum = min(modified_product(x, y) for x, y in product(half, repeat=2))
    require(minimum >= 0, "half-cube region failed the bilinear test")
    return len(axis), max_norm_sq, len(half), minimum


def distance_bounds(t, mu):
    r = Q(2, 3)
    b = (1 - 2 * r * r) / (2 * r)
    require(0 < t < r and 0 < mu < 1, "invalid cut or tolerance")
    h, k = Q(3, 5), Q(4, 5)
    require(h*h + k*k == 1, "invalid supporting line")
    slope = 2*b - 2*mu*r*h/k
    require(slope >= 0, "mixed-height maximum is not at the right endpoint")
    same = 2*r*r*(1 + mu)
    mixed = 2*r*r + 2*mu*r*r/k + slope*t

    # For S=(2/9)(I+7 ss^T), the seven generators have diagonal Gram.
    degree = 7
    scale = Q(2, 9)
    off_diagonal = -Q(1, degree)
    require(off_diagonal + degree * off_diagonal**2 == 0, "simplex cone is not acute in S")
    eta = max(abs(scale - 1), abs(scale*(1 + degree) - 1))
    cap = 2*(1 + eta)*(r*r - t*t)
    require(max(same, mixed, cap) < 1, "diameter is not certified strictly below one")
    return same, mixed, cap


def must_reject(check, *args):
    try:
        check(*args)
    except ValueError:
        return
    raise RuntimeError(f"accepted negative control {check.__name__}{args}")


def main():
    a, mu, cut = Q(59, 25), Q(61, 1000), Q(81, 200)
    axis_count, norm, half_count, minimum = angular_bounds(a, mu)
    require((axis_count, norm) == (12, Q(1331, 625)), "coordinate section differs")
    require((half_count, minimum) == (15, Q(22613, 17500000)), "half-cube section differs")
    bounds = distance_bounds(cut, mu)
    require(bounds == (Q(1061, 1125), Q(599677, 600000), Q(100951, 101250)),
            "squared diameter bounds differ")
    normals = set(product((-1, 1), repeat=7))
    even = [v for v in normals if v.count(-1) % 2 == 0]
    count = 2*7 + len(even) + 8
    require(count == 86 and max(bounds) == Q(599677, 600000), "the stated theorem differs")
    must_reject(angular_bounds, a, Q(3, 50))
    must_reject(angular_bounds, Q(5, 2), mu)
    must_reject(angular_bounds, Q(9, 4), mu)
    must_reject(distance_bounds, cut, Q(1, 5))
    must_reject(distance_bounds, Q(2, 5), mu)
    must_reject(distance_bounds, Q(11, 25), mu)
    print(f"Axis section: {axis_count} vertices, squared norm at most {norm}")
    print(f"Half-cube section: {half_count} vertices, minimum modified product {minimum}")
    print("Squared diameter bounds:", ", ".join(map(str, bounds)))
    print(f"{count} parts. Six negative controls rejected.")


if __name__ == "__main__":
    main()
