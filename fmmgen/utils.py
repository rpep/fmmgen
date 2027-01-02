#########################################
#
# Utility functions for the FMM
#
# (C) Ryan Pepper, 2018
# University of Southampton, UK
#
#
#########################################
import sympy as sp
from sympy.matrices.expressions.matexpr import MatrixElement
from sympy.polys.orderings import monomial_key
from sympy.polys.monomials import itermonomials as sp_itermonomials
import functools
import math

q, x, y, z = sp.symbols("q x y z")


def TriangleNumbers(n):
    """
    Returns the nth triangle number
    """
    return int((n * (n + 1)) / 2)


@functools.lru_cache(maxsize=None)
def Nterms(p):
    """
    Determines the number of terms in a multipole expansion of order
    n
    """
    if p < 0:
        return 0
    else:
        return int(sum([TriangleNumbers(i) for i in range(p + 2)]))


def new_itermonomials(symbols, lower_order, upper_order):
    monom_key = monomial_key("grevlex", symbols)
    monoms = itermonomials(symbols, upper_order)
    monoms = sorted(monoms, key=monom_key)
    new_monoms = []
    for monom in monoms:
        monom_dict = monom.as_powers_dict()
        order = 0
        for symbol in symbols:
            order += monom_dict[symbol]
        if order >= lower_order:
            new_monoms.append(monom)
    return set(new_monoms)


def itermonomials(symbols, max_degree, min_degree=0):
    monoms = list(sp_itermonomials(symbols, max_degree))
    new_monoms = []
    for monom in monoms:
        monom_dict = monom.as_powers_dict()
        order = 0
        for symbol in symbols:
            order += monom_dict[symbol]
            if order >= min_degree:
                new_monoms.append(monom)
    return set(new_monoms)


def generate_mappings(order, symbols, key="grevlex", source_order=0):
    """
    generate_mappings(order, symbols, key='grevlex'):

    Generates a set of mappings between three-tuples of
    indices denoting monomials and and array indices.
    Returns both the forward and backward maps.

    Inputs:
    order: int
        Maximum monomial order

    symbols: list
        List of sympy.Symbol type objects

    source_order: int
        Integer describing order of o

    Returns:
    dict:
        Forward mapping from n-tuple to array index.

    dict:
        Reversed version; mapping from array index to
        tuple mapping.

    Example:
    >>> x, y, z = sp.symbols('x y z')
    >>> map, rmap = generate_mappings(1, [x, y, z])
    >>> print(map):
    {(0, 0, 0): 0, (1, 0, 0): 1, (0, 1, 0): 2, (0, 0, 1): 3}
    >>> print(rmap):
    {0: (0, 0, 0), 1: (1, 0, 0), 2: (0, 1, 0), 3: (0, 0, 1)}
    """
    # Cached on (order, symbols, key, source_order): every generator.py
    # operator (M_shift, L, L_shift, ...) calls this once per multi-index n
    # it emits, with the SAME order/symbols/source_order each time, so
    # without caching the itermonomials + grevlex sort was being rebuilt from
    # scratch O(Nterms(order)) times per operator. Safe because no caller
    # mutates the returned dicts (verified: every dict subscript-assignment
    # elsewhere in the package targets a locally-built dict, never the
    # index_dict/M_dict/L_dict returned from here).
    return _generate_mappings_cached(order, tuple(symbols), key, source_order)


@functools.lru_cache(maxsize=None)
def _generate_mappings_cached(order, symbols, key, source_order):
    if order < source_order:
        raise ValueError("source_order must be <= order for meaningful calculations to occur")

    x, y, z = symbols
    rsymbols = [z, y, x]

    monoms = itermonomials(symbols, order, source_order)
    if key:
        monom_key = monomial_key(key, rsymbols)
        monoms = sorted(monoms, key=monom_key)

    index_dict = {}
    rindex_dict = {}
    for i, monom in enumerate(monoms):
        d = monom.as_powers_dict()
        n = d[x], d[y], d[z]
        index_dict[n] = i
        rindex_dict[i] = n
    return index_dict, rindex_dict


def check_planar(planar):
    """Whether the moments of the sources are in the plane, after checking the value of `planar`."""
    if planar not in (False, True, "in-plane"):
        raise ValueError("planar must be False, True or 'in-plane'")
    return planar == "in-plane"


def output_derivatives(dim, potential=True, field=True, gradient=False):
    """Which derivative of the potential each of these numbers is: 0, 1 or 2."""
    return [0] * bool(potential) + [1] * (dim * bool(field)) + [2] * (dim * (dim + 1) // 2 * bool(gradient))


def output_size(dim, potential=True, field=True, gradient=False):
    """Numbers per target and channel. The gradient of the field is symmetric, and only one of each pair is there."""
    return len(output_derivatives(dim, potential, field, gradient))


# At the top of every generated C and C++ header. The runtime looks for the warning in the compiler's output.
GCC_15 = """\
#if defined(__x86_64__) && defined(__FMA__) && !defined(__clang__) && __GNUC__ == 15 && __GNUC_MINOR__ < 3
/* It can multiply by the wrong number where it uses vfmaddsub. Without FMA it does not use that. */
#pragma GCC diagnostic push
#pragma GCC diagnostic warning "-Wcpp"   /* not an error, even with -Werror */
#warning "GCC 15.1 and 15.2 miscompile FMA code (gcc.gnu.org/PR124802): turned FMA off, which is slower."
#pragma GCC diagnostic pop
#pragma GCC optimize ("fp-contract=off")
#endif
"""


def coefficients(exprs, S):
    """What each of the numbers S is multiplied by in each of exprs, which are sums over them: [expression][number]."""
    rows = [[e.xreplace({v: sp.Integer(int(v == wanted)) for v in S}) for wanted in S] for e in exprs]
    left = {str(a) for row in rows for e in row for a in e.atoms(sp.Symbol, sp.MatrixSymbol)}
    assert not any(name == "S" or name.startswith("S[") for name in left), "S is declared in another way in exprs"
    return rows


def source_orders(source_order):
    """The orders in `source_order`, which is one of them or several: (0, 1) is a charge and a dipole."""
    orders = tuple(source_order) if isinstance(source_order, (tuple, list)) else (source_order,)
    if not orders or any(not isinstance(s, int) or s < 0 for s in orders) or sorted(set(orders)) != list(orders):
        raise ValueError(f"source_order must be an order, or increasing orders such as (0, 1), not {source_order!r}")
    return orders


def source_size(source_order, planar=False, dim=3):
    """Numbers per source and channel: 1 for a charge, 3 for a dipole, or 2 for one in the plane, 4 for charge and
    dipole."""
    dim = 2 if planar == "in-plane" else dim
    return sum(math.comb(s + dim - 1, dim - 1) for s in source_orders(source_order))


def source_degrees_macro(prefix, source_order, planar=False, dim=3):
    """For the header: the order that each number of a source belongs to, if there are several."""
    orders = source_orders(source_order)
    if len(orders) == 1:
        return ""
    degrees = ", ".join(str(s) for s in orders for _ in range(source_size(s, planar, dim)))
    return f"/* of several orders, SOURCEORDER is the lowest */\n#define {prefix}SOURCEDEGREES {{{degrees}}}\n"


def one_order_each(ops, source_order, planar=False, dim=3):
    """{order: ops, which are linear in the numbers S of a source, when only those of that order are not 0}"""
    out, first, total = {}, 0, source_size(source_order, planar, dim)
    ops = [sp.sympify(e) for e in ops]
    entries = {a for e in ops for a in e.atoms(MatrixElement) if a.args[0].name == "S"}
    for s in source_orders(source_order):
        own = range(first, first + source_size(s, planar, dim))
        rep = {a: sp.Integer(0) for a in entries if int(a.args[1]) % total not in own}
        out[s] = [e.xreplace(rep) for e in ops]
        first = own.stop
    return out


def batch_kinds(source_order):
    """The suffixes of P2P_batch for sources with the numbers of only one of several orders."""
    orders = source_orders(source_order)
    return {s: f"_s{s}" for s in orders} if len(orders) > 1 else {}


def batch_kinds_macro(prefix, function_prefix, source_order, planar):
    """For the header: P2P_batch for sources with the numbers of only one order, for each in turn."""
    kinds, out = batch_kinds(source_order).values(), ""
    for v in ([""] + ["xy"] * bool(planar)) * bool(kinds):
        names = ", ".join(f"{function_prefix}P2P_batch{v}{k}" for k in kinds)
        out += f"#define {prefix}P2P{v.upper()}_KINDS {names}\n"
    return out
