# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.8.0"]
# ///
"""Check the five-level pair witness and its four-mark control with certified balls."""
from math import prod

from flint import arb, arb_poly, arb_series, ctx, fmpq


def node_derivatives(nodes):
    return [prod(x - y for j, y in enumerate(nodes) if i != j)
            for i, x in enumerate(nodes)]


def translated_nodes(t):
    y = [0, 10, 16, 17 + t, 19]
    slopes = node_derivatives(y)
    a0, a1, a2, a3 = [sum(x**j * slope for x, slope in zip(y, slopes))
                      for j in range(4)]
    denominator = 2 * (a0*a2 - a1**2)
    assert denominator < 0
    h = (a1*a2 - a0*a3) / denominator
    return h, [(h + x) / 24 for x in y], a0*h**2 + 2*a1*h + a2


def exceptional_spectrum():
    lo = fmpq(6895796339630, 10**13)
    hi = fmpq(6895796339633, 10**13)
    assert translated_nodes(lo)[2] * translated_nodes(hi)[2] < 0
    box = arb((lo + hi)/2) + arb(0, arb((hi - lo)/2))
    h, nodes, _ = translated_nodes(box)
    assert h > 0 and nodes[-1] < 1
    assert all(b > a for a, b in zip(nodes, nodes[1:]))
    slopes = node_derivatives(nodes)
    next_sum = sum(x**4 * slope for x, slope in zip(nodes, slopes))
    assert not next_sum.contains(0)
    print("Existence bracket; next pole sum", next_sum.str(8))
    return nodes


def chain_edges(nodes, beta):
    # Evaluate the moment functional on the cardinal polynomials to solve for z_i.
    powers = [sum(x**k for x in nodes) for k in range(len(nodes) + 1)]
    moments = [0] + [m*powers[m+1] + beta*sum(powers[k]*powers[m+1-k]
                                               for k in range(1, m+1))
                     for m in range(1, len(nodes))]
    slopes = node_derivatives(nodes)
    residues = []
    for i, slope in enumerate(slopes):
        numerator = prod(arb_poly([-x, 1]) for j, x in enumerate(nodes) if j != i)
        residues.append(sum(numerator[k]*v for k, v in enumerate(moments)) / slope)
    cuts = [-sum(residues[:j]) for j in range(1, len(nodes))]
    assert all(flow > 0 for flow in cuts)
    edges = [flow*(y - x)/(2*x*y) for x, y, flow in zip(nodes, nodes[1:], cuts)]
    assert 2*sum(edges) < 100  # contrast 1/10 gives strict positivity by Frobenius
    return edges, cuts


def observable_controls(nodes, edges, beta):
    # Direct first-order tilted quartic. w'(0) = w(0)^2.
    w = [arb_series([x, x*x], prec=2) for x in nodes]
    u = [e*x*y for e, x, y in zip(edges, w, w[1:])]
    trace2 = 2*sum(u)
    trace4 = 2*sum(v*v for v in u) + 4*sum(v*z for v, z in zip(u, u[1:]))
    numerator = beta**2 * trace2**2 / 8 + beta * trace4 / 4
    # D_k = E[W^k]/k! at zero tilt, by Newton's coefficient recurrence.
    coefficients = [arb(1)]
    for k in range(1, 9):
        coefficients.append(beta/k * sum(sum(x**j for x in nodes)*coefficients[k-j]
                                         for j in range(1, k+1)))
    d4, d5 = coefficients[4:6]
    den_prime = 5*d5 - beta*sum(nodes)*d4
    derivative = (numerator[1]*d4 - numerator[0]*den_prime) / d4**2
    assert not derivative.contains(0)
    # Four-plus drift at length five and two-plus drift at length eight.
    four_plus = derivative*d4 / (5*d5*16*10**4)
    slopes = node_derivatives(nodes)
    pole_sum = sum(x**4*slope for x, slope in zip(nodes, slopes))
    two_plus = -beta*(1 + beta)*pole_sum / (56*coefficients[8]*4*10**2)
    assert four_plus < 0 and two_plus < 0
    return four_plus, two_plus


if __name__ == "__main__":
    ctx.prec = 200
    spectrum = exceptional_spectrum()
    for field, beta in (("real", arb(1)/2), ("complex", arb(1))):
        edges, cuts = chain_edges(spectrum, beta)
        four_plus, two_plus = observable_controls(spectrum, edges, beta)
        print(field, "positive cut weights", [v.str(6) for v in cuts])
        print(field, "four-plus drift at five", four_plus.str(6),
              "two-plus drift at eight", two_plus.str(6))
