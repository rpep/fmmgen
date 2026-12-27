#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat Feb  9 08:41:10 2019

@author: ryan
"""
import sympy as sp
from fmmgen.bessel import needed
from fmmgen.printers import FunctionPrinter
from fmmgen.utils import (
    GCC_15,
    Nterms,
    batch_kinds,
    batch_kinds_macro,
    check_planar,
    one_order_each,
    output_size,
    source_degrees_macro,
    source_orders,
    source_size,
)
from fmmgen import vulkan
import textwrap
from fmmgen.harmonic import Nkeep
from fmmgen.generator import (
    _keep_sets,
    _keep_sets_planar,
    in_plane_sources,
    Nterms_planar,
    Nterms_planar_M,
    generate_mappings,
    generate_S2M_operators,
    generate_M_shift_operators,
    generate_L_operators,
    generate_L_shift_operators,
    generate_L2P_operators,
    generate_M2P_operators,
    generate_P2P_operators,
    generate_derivs,
    generate_S2M_operators_compressed,
    generate_M_shift_operators_compressed,
    generate_L_shift_operators_compressed,
    generate_L2P_operators_compressed,
    generate_M2P_operators_compressed,
    generate_M2L_compressed,
    generate_S2M_operators_planar,
    generate_M_shift_operators_planar,
    generate_L_shift_operators_planar,
    generate_L2P_operators_planar,
    generate_M2P_operators_planar,
    generate_M2L_planar,
    generate_P2P_operators_planar,
)

import logging
import re

logger = logging.getLogger(name="fmmgen")


q, x, y, z, R = sp.symbols("q x y z R")
symbols = (x, y, z)

# Pointer qualifiers the printer may attach to array parameters (see
# FunctionPrinter._generate_header). They are legal in a C/C++ declaration
# but must not appear in a call expression, and Cython does not parse them
# at all, so both the order-dispatch wrappers and the Cython files below work
# from qualifier-free text. Qualifiers on parameters do not affect function
# type compatibility (C11 6.7.6.3p15), so the Cython extern declarations may
# omit them.
_POINTER_QUALIFIERS = ("FMMGEN_RESTRICT", "__restrict__", "__restrict", "restrict")

# Definition of the qualifier macro the printer attaches to array parameters.
# Emitted once at the top of the generated header, so the same generated C
# builds whether it is compiled as C99, as C++ (pyximport with CC=g++, or a
# C++ project including the header), or by a pre-C99 compiler.
_RESTRICT_MACRO = textwrap.dedent(
    """\
    #if defined(__cplusplus)
    #  define FMMGEN_RESTRICT __restrict
    #elif defined(__STDC_VERSION__) && __STDC_VERSION__ >= 199901L
    #  define FMMGEN_RESTRICT restrict
    #else
    #  define FMMGEN_RESTRICT
    #endif
    """
)


def _strip_pointer_qualifiers(decl):
    """Return a C declaration with any restrict qualifier removed."""
    for qual in _POINTER_QUALIFIERS:
        decl = decl.replace(f"* {qual} ", "* ")
    return decl


def _parameter_names(decl):
    """Parameter names of a C function declaration, in order.

    >>> _parameter_names("void M2M_1(double x, double * restrict M, size_t n)")
    ['x', 'M', 'n']
    """
    argstr = decl.split("(", 1)[1].rsplit(")", 1)[0]
    return [arg.split()[-1].lstrip("*") for arg in argstr.split(",") if arg.strip()]


def _wrapper_declaration(decl, first):
    """The order-dispatch declaration for `void NAME_<first>(args)`: drop the order suffix from the
    function name only (a prefix or an argument name may contain it too) and add `int order`."""
    decl = re.sub(rf"(\w+)_{first}\(", r"\1(", decl, count=1)
    head, _, tail = decl.rpartition(")")
    return head + ", int order)" + tail


def _planar_tables(order, source_order, field, planar, gradient=False):
    """Sizes of the planar multipole and local arrays, for each order up to this one."""
    in_plane = planar == "in-plane"
    if gradient:
        counted = [(2, 1), (1, -1), (0, 1)] if in_plane else [(2, 1)]   # n_z of 0 and 2, or 0 to 2
    else:
        counted = [(1 if field and not in_plane else 0, 1)]
    return ([Nterms_planar_M(o, source_order, 0 if in_plane else None) for o in range(order + 1)],
            [sum(Nterms_planar(o - source_orders(source_order)[0], n) * sign for n, sign in counted)
             for o in range(order + 1)])


def _write_fortran(p, body, name, order, start, orders, source_order, potential, field, gradient, compress, planar,
                   out_dir):
    """Write {name}.f90: one module holding every operator and its wrappers.

    Free-form Fortran 90, `implicit none` throughout. The FMMGEN_* constants
    are module parameters rather than preprocessor defines, so no cpp pass is
    needed. Wrappers mirror the C ones: M2M(..., order) selects M2M_<order>.
    """
    osize = output_size(3, potential, field, gradient) * p.vectors
    lowest = source_orders(source_order)[0]

    out = [f"module {name}", "  implicit none", "  private", "  integer, parameter, public :: wp = kind(1.0d0)"]
    out += [
        f"  integer, parameter, public :: FMMGEN_MINORDER = {start}",
        f"  integer, parameter, public :: FMMGEN_MAXORDER = {order}",
        f"  integer, parameter, public :: FMMGEN_SOURCEORDER = {lowest}",
        f"  integer, parameter, public :: FMMGEN_SOURCESIZE = {source_size(source_order, planar) * p.vectors}",
        f"  integer, parameter, public :: FMMGEN_OUTPUTSIZE = {osize}",
        *[f"  integer, parameter, public :: FMMGEN_VECTORS = {p.vectors}"] * (p.vectors > 1),
    ]

    # Size tables, indexed by order 0..order as in the C header. The flags are
    # always present so a driver can test them; a driver that calls the c/xy
    # operators needs them generated.
    def table(name_, values):
        return (f"  integer, parameter, public :: {name_}(0:{order}) = (/ "
                + ", ".join(str(v) for v in values) + " /)")

    out.append(f"  logical, parameter, public :: FMMGEN_COMPRESSED = {'.true.' if compress else '.false.'}")
    out.append(f"  logical, parameter, public :: FMMGEN_PLANAR = {'.true.' if planar else '.false.'}")
    if compress:
        out.append(table("FMMGEN_MULTIPOLESIZE", [Nkeep(o, lowest) for o in range(order + 1)]))
        out.append(table("FMMGEN_LOCALSIZE", [Nkeep(o - lowest) for o in range(order + 1)]))
    if planar:
        for label, values in zip(("MULTIPOLE", "LOCAL"), _planar_tables(order, source_order, field, planar,
                                                                       gradient)):
            out.append(table(f"FMMGEN_PLANAR_{label}SIZE", values))

    suffix = f"_{start}"
    stems = [n[: -len(suffix)] for n in p.signatures if n.endswith(suffix)]
    public = list(stems) + [n for n in p.signatures if not n.endswith(suffix) and not n[-1].isdigit()]
    public = list(dict.fromkeys(public))
    for k in range(0, len(public), 8):
        out.append("  public :: " + ", ".join(public[k:k + 8]))
    out += ["contains", "", needed(body, "fortran")]
    out.append("")
    out.append(body)

    for stem in stems:
        args = p.signatures[stem + suffix] + [("order", "int")]
        names = ", ".join(n for n, _ in args)
        call_args = ", ".join(n for n, _ in args[:-1])
        out.append(f"subroutine {stem}({names})")
        out += ["  " + d for d in p._fortran_declarations(args)]
        out.append("  select case (order)")
        for i in orders:
            out.append(f"  case ({i})")
            out.append(f"    call {stem}_{i}({call_args})")
        out.append("  case default")
        out.append(f"    stop 'fmmgen: {stem} called with an order that was not generated'")
        out.append("  end select")
        out.append(f"end subroutine {stem}")
        out.append("")

    out.append(f"end module {name}")
    path = f"{out_dir.rstrip('/')}/{name}.f90" if out_dir else f"{name}.f90"
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def _order_specs(i, cfg):
    """Build the list of print jobs for expansion order ``i``.

    Each job is ``(kind, name, LHS, RHS, inputs, kwargs)`` with ``kind`` either
    ``"gen"`` (FunctionPrinter.generate) or ``"batch"``
    (FunctionPrinter.generate_batch), in exactly the order the operators appear
    in the generated files. This is the SymPy expression-building half of the
    work; _run_spec is the CSE/printing half. They are split so both can be
    farmed out to worker processes (generate_code's ``jobs`` option).
    """
    symbols = cfg["symbols"]
    source_order = cfg["source_order"]
    all_orders = cfg["source_orders"]   # several share the arrays of the lowest: only S2M and P2P differ
    start = cfg["start"]
    potential = cfg["potential"]
    field = cfg["field"]
    gradient = cfg["gradient"]
    atomic = cfg["atomic"]
    harmonic_derivs = cfg["harmonic_derivs"]
    compress = cfg["compress"]
    planar = cfg["planar"]
    specs = []

    prefix = cfg.get("prefix", "")

    def emit(name, LHS, RHS, inputs, **kw):
        specs.append(("gen", prefix + name, LHS, RHS, list(inputs), kw))

    def emit_batch(name, LHS, RHS, inputs, *args):
        specs.append(("batch", prefix + name, LHS, RHS, list(inputs), {"args": args}))

    M_dict, _ = generate_mappings(i, symbols, "grevlex", source_order=source_order)
    L_dict, _ = generate_mappings(i - source_order, symbols, "grevlex", source_order=0)

    nsource = source_size(all_orders, planar)
    S2M = sp.Matrix(generate_S2M_operators(i, symbols, M_dict, source_order=all_orders))
    if planar == "in-plane":
        S2M = sp.Matrix(in_plane_sources(S2M, all_orders))

    emit(
        f"S2M_{i}",
        "M",
        S2M,
        list(symbols) + [sp.MatrixSymbol("S", nsource, 1)],
        operator="+=",
        atomic=atomic,
    )
    Ms = sp.Matrix(generate_M_shift_operators(i, symbols, M_dict, source_order=source_order))

    emit(
        f"M2M_{i}",
        "Ms",
        Ms,
        list(symbols) + [sp.MatrixSymbol("M", Nterms(i), 1)],
        operator="+=",
        atomic=atomic,
    )
    # Two stages here; generate derivs and then the L matrix. Both
    # must be passed to the function printer.
    derivs = sp.Matrix(generate_derivs(i, symbols, M_dict, source_order, harmonic_derivs=harmonic_derivs))
    L = sp.Matrix(generate_L_operators(i, symbols, M_dict, L_dict, source_order=source_order))

    emit(
        f"M2L_{i}",
        "L",
        L,
        list(symbols) + [sp.MatrixSymbol("M", Nterms(i), 1)],
        operator="+=",
        atomic=atomic,
        internal=[("D", derivs)],
        # See generate_code's `horner` docstring: the M[i]*D[j]
        # contraction has no coordinate polynomial left to factor, so
        # Horner-forming it wastes time for no gain. D (built above,
        # passed via `internal`) still gets Horner-formed as normal.
        horner=False,
    )

    Ls = sp.Matrix(generate_L_shift_operators(i, symbols, L_dict, source_order=source_order))
    emit(
        f"L2L_{i}",
        "Ls",
        Ls,
        list(symbols) + [sp.MatrixSymbol("L", Nterms(i), 1)],
        operator="+=",
        atomic=atomic,
    )

    L2P = generate_L2P_operators(i, symbols, L_dict, potential=potential, field=field, gradient=gradient)

    Fs = sp.Matrix(L2P)
    emit(
        f"L2P_{i}",
        "F",
        Fs,
        list(symbols) + [sp.MatrixSymbol("L", Nterms(i), 1)],
        operator="+=",
        atomic=atomic,
    )

    M2P = generate_M2P_operators(
        i,
        symbols,
        M_dict,
        potential=potential,
        field=field,
        source_order=source_order,
        harmonic_derivs=harmonic_derivs,
        gradient=gradient,
    )
    Fs = sp.Matrix(M2P)
    emit(
        f"M2P_{i}",
        "F",
        Fs,
        list(symbols) + [sp.MatrixSymbol("M", Nterms(i), 1)],
        operator="+=",
        atomic=atomic,
    )

    # Compressed variant, emitted ALONGSIDE the above rather than instead
    # of it. One header, one set of FMMGEN_* defines, nothing to include
    # twice and no redefinition to manage -- and every line above is left
    # untouched, so compress=False is byte-identical by construction rather
    # than by inspection.
    #
    # P2P is deliberately not duplicated: it never touches an expansion, so
    # the two variants would emit identical arithmetic.
    #
    # The uncompressed operator lists built above are handed straight in
    # rather than rebuilt: compression is a linear map applied to them, so
    # regenerating from sympy a second time is pure waste. Substitution
    # uses xreplace, not subs -- these are exact atom-for-atom maps and
    # need none of subs' pattern matching.
    if compress:
        # Separate retained sets: the multipole spans s <= |n| <= i while
        # the local spans |m| <= i - s, so these are different index sets
        # of different sizes whenever source_order > 0.
        keep_M, keep_L, dec_M, dec_L = _keep_sets(i, symbols, M_dict, L_dict, source_order)
        Mc = sp.MatrixSymbol("M", len(keep_M), 1)
        Lc = sp.MatrixSymbol("L", len(keep_L), 1)

        for nm, lhs, ops, inputs in (
            ("S2Mc", "M",
             generate_S2M_operators_compressed(i, symbols, M_dict, keep_M,
                                               source_order=source_order, dec_M=dec_M,
                                               ops=list(S2M)),
             list(symbols) + [sp.MatrixSymbol("S", nsource, 1)]),
            ("M2Mc", "Ms",
             generate_M_shift_operators_compressed(i, symbols, M_dict, keep_M,
                                                   source_order=source_order, dec_M=dec_M,
                                                   ops=list(Ms)),
             list(symbols) + [Mc]),
            ("L2Lc", "Ls",
             generate_L_shift_operators_compressed(i, symbols, L_dict, keep_L,
                                                   source_order=source_order, dec_L=dec_L,
                                                   ops=list(Ls)),
             list(symbols) + [Lc]),
            ("L2Pc", "F",
             generate_L2P_operators_compressed(i, symbols, L_dict, keep_L,
                                               potential=potential, field=field, dec_L=dec_L,
                                               ops=list(L2P)),
             list(symbols) + [Lc]),
            ("M2Pc", "F",
             generate_M2P_operators_compressed(i, symbols, M_dict, keep_M,
                                               potential=potential, field=field,
                                               source_order=source_order,
                                               harmonic_derivs=harmonic_derivs,
                                               ops=list(M2P)),
             list(symbols) + [Mc]),
        ):
            emit(
                f"{nm}_{i}", lhs, sp.Matrix(ops), inputs,
                operator="+=", atomic=atomic,
            )

        # M2L returns its derivative array too: the compressed contraction
        # only reaches derivatives with third index <= 2, so D is reindexed
        # onto just those rather than emitted in full.
        dv, L_ops = generate_M2L_compressed(
            i, symbols, M_dict, L_dict, keep_M, keep_L,
            source_order=source_order, harmonic_derivs=harmonic_derivs,
            ops=list(L),
        )
        emit(
            f"M2Lc_{i}", "L", sp.Matrix(L_ops), list(symbols) + [Mc],
            operator="+=", atomic=atomic, internal=[("D", sp.Matrix(dv))],
            horner=False,
        )

    # Planar variant, emitted ALONGSIDE the above -- independent of, and
    # freely combinable with, compress (see the planar docstring). Same
    # "hand in the already-built uncompressed lists" pattern.
    if planar:
        keep_M, keep_L = _keep_sets_planar(i, symbols, all_orders, field=field, in_plane=planar == "in-plane",
                                           gradient=gradient)
        Mxy = sp.MatrixSymbol("M", len(keep_M), 1)
        Lxy = sp.MatrixSymbol("L", len(keep_L), 1)

        for nm, lhs, ops, inputs in (
            ("S2Mxy", "M",
             generate_S2M_operators_planar(i, symbols, M_dict, keep_M,
                                           source_order=source_order,
                                           ops=list(S2M)),
             list(symbols) + [sp.MatrixSymbol("S", nsource, 1)]),
            ("M2Mxy", "Ms",
             generate_M_shift_operators_planar(i, symbols, M_dict, keep_M,
                                               source_order=source_order,
                                               ops=list(Ms)),
             list(symbols) + [Mxy]),
            ("L2Lxy", "Ls",
             generate_L_shift_operators_planar(i, symbols, L_dict, keep_L,
                                               source_order=source_order,
                                               ops=list(Ls)),
             list(symbols) + [Lxy]),
            ("L2Pxy", "F",
             generate_L2P_operators_planar(i, symbols, L_dict, keep_L,
                                           potential=potential, field=field,
                                           ops=list(L2P)),
             list(symbols) + [Lxy]),
            ("M2Pxy", "F",
             generate_M2P_operators_planar(i, symbols, M_dict, keep_M,
                                           potential=potential, field=field,
                                           source_order=source_order,
                                           harmonic_derivs=harmonic_derivs,
                                           ops=list(M2P)),
             list(symbols) + [Mxy]),
        ):
            emit(
                f"{nm}_{i}", lhs, sp.Matrix(ops), inputs,
                operator="+=", atomic=atomic,
            )

        dv, L_ops = generate_M2L_planar(
            i, symbols, M_dict, L_dict, keep_M, keep_L,
            source_order=source_order, harmonic_derivs=harmonic_derivs,
            ops=list(L),
        )
        emit(
            f"M2Lxy_{i}", "L", sp.Matrix(L_ops), list(symbols) + [Mxy],
            operator="+=", atomic=atomic, internal=[("D", sp.Matrix(dv))],
            horner=False,
        )

    if i == start:
        P2P = sp.Matrix(
            cfg["near"] or generate_P2P_operators(
                symbols,
                M_dict,
                potential=potential,
                field=field,
                source_order=all_orders,
                gradient=gradient,
            )
        )
        if planar == "in-plane":
            P2P = sp.Matrix(in_plane_sources(P2P, all_orders))
        S = sp.MatrixSymbol("S", nsource if planar == "in-plane" else Nterms(i), 1)

        emit(
            "P2P",
            "F",
            P2P,
            list(symbols) + [S],
            operator="+=",
            atomic=atomic,
        )

        # Batched form of the same operator: one target against a
        # contiguous run of sources, inside an omp simd reduction loop.
        # The per-pair P2P above cannot vectorise -- it is one call per
        # interaction, across translation units -- and P2P is the dominant
        # cost of the whole method at realistic particle counts.
        emit_batch(
            "P2P_batch",
            "F",
            P2P,
            [str(sym) for sym in symbols],
            nsource,
        )

        # The same for sources that only have the numbers of one order.
        kinds = batch_kinds(all_orders) if cfg["language"] != "fortran" else {}
        for s, suffix in kinds.items():
            emit_batch("P2P_batch" + suffix, "F", sp.Matrix(one_order_each(P2P, all_orders, planar)[s]),
                       [str(sym) for sym in symbols], nsource)

        # Planar P2P: both particles confined to z=0. Unlike the other
        # planar operators there is no array to lift/restrict (P2P reads
        # the caller's raw source array directly, sized by source_order
        # alone), so this is z=0 substituted into the already-built P2P
        # expressions -- same output size (Fz is not dropped: it is only
        # provably zero at source_order=0, see generate_P2P_operators_planar)
        # -- and, for the batched form, genuinely 2 position arguments
        # rather than 3 with a zero padded in, since the batch kernel's
        # source-coordinate arrays are declared directly from the symbol
        # list handed to generate_batch.
        if planar:
            P2Pxy = sp.Matrix(
                generate_P2P_operators_planar(
                    symbols, M_dict, potential=potential, field=field,
                    source_order=source_order, ops=list(P2P),
                )
            )
            emit(
                "P2Pxy", "F", P2Pxy,
                list(symbols)[:2] + [S],
                operator="+=", atomic=atomic,
            )

            emit_batch(
                "P2P_batchxy", "F", P2Pxy,
                [str(sym) for sym in symbols[:2]],
                nsource,
            )
            for s, suffix in kinds.items():
                emit_batch("P2P_batchxy" + suffix, "F", sp.Matrix(one_order_each(P2Pxy, all_orders, planar)[s]),
                           [str(sym) for sym in symbols[:2]], nsource)

    if "vulkan" in cfg["targets"]:
        specs += vulkan.shader_specs(specs, cfg)

    return specs



def _run_spec(p, spec):
    """CSE and print one operator job built by _order_specs."""
    kind, name, LHS, RHS, inputs, kw = spec
    if kind == "vulkan":
        text, constants, n = vulkan.print_shader(spec, p.debug, p.vectors)
        return kind, name, constants, text, n
    if kind == "batch":
        head, code, n = p.generate_batch(name, LHS, RHS, inputs, *kw["args"])
    else:
        head, code, n = p.generate(name, LHS, RHS, inputs, **kw)
    return kind, name, head, code, n


# Per-process printer for the worker pool, built once by _init_worker.
_WORKER_PRINTER = None


def _init_worker(printer_kwargs):
    global _WORKER_PRINTER
    _WORKER_PRINTER = FunctionPrinter(**printer_kwargs)


def _build_order(i, cfg):
    """Pool task: expression building for one order, plus a crude cost estimate
    per job (rows x free symbols) used only to submit the big jobs first."""
    specs = _order_specs(i, cfg)
    cost = [len(s[3]) * (1 + len(s[3].free_symbols)) for s in specs]
    return specs, cost


def _print_spec(spec):
    return _run_spec(_WORKER_PRINTER, spec)


def _cache_key(i, cfg, printer_kwargs):
    """Hash of everything that can change the text generated for order i."""
    import hashlib
    import os

    h = hashlib.sha256()
    pkg = os.path.dirname(os.path.abspath(__file__))
    for fn in sorted(os.listdir(pkg)):
        if fn.endswith(".py"):
            with open(os.path.join(pkg, fn), "rb") as fh:
                h.update(fh.read())
    h.update(sp.__version__.encode())
    c = {k: v for k, v in cfg.items() if k != "symbols"}
    # For any number of sets of sources, functions are the same text: how many is a macro.
    printer_kwargs = {**printer_kwargs, "vectors": min(printer_kwargs["vectors"], 2)}
    h.update(repr((i, sorted(c.items()), sorted(printer_kwargs.items()))).encode())
    return h.hexdigest()[:32]


def _resolve_cache_dir(cache_dir):
    """None/False -> no cache; "auto" -> a private per-user directory in the temp dir; else as given."""
    import os
    import tempfile

    if not cache_dir:
        return None
    if cache_dir != "auto":
        return cache_dir
    uid = os.getuid() if hasattr(os, "getuid") else "user"
    path = os.path.join(tempfile.gettempdir(), f"fmmgen-{uid}")
    try:
        os.makedirs(path, mode=0o700, exist_ok=True)
        if hasattr(os, "getuid"):
            st = os.stat(path)
            if st.st_uid != os.getuid() or st.st_mode & 0o022:
                raise PermissionError("not private to this user")
    except OSError as e:
        logger.warning(f"Not using the generation cache in {path}: {e}")
        return None
    return path


def _generate_all(p, printer_kwargs, orders, cfg, jobs, cache_dir):
    """Return {order: [(kind, name, header, code, opscount), ...]}.

    jobs == 1 runs everything in this process, one order at a time (the
    original behaviour). jobs > 1 (or 0 for all CPUs) builds the expressions
    of every order in a pool and prints (CSE + C text) every operator as a
    separate pool task, so a handful of big operators no longer serialise the
    run. Output is identical either way: nothing in the text depends on the
    process that produced it.

    cache_dir, if given, stores the result for each order under a key built
    from the fmmgen sources, the SymPy version and every option affecting the
    text, so raising ``order`` only generates the new orders.
    """
    import json
    import os

    cache_dir = _resolve_cache_dir(cache_dir)
    if jobs == 0:
        jobs = os.cpu_count() or 1
    results = {}
    todo = []
    keys = {}
    for i in orders:
        if cache_dir:
            os.makedirs(cache_dir, exist_ok=True)
            keys[i] = os.path.join(cache_dir, f"order{i}_{_cache_key(i, cfg, printer_kwargs)}.json")
            try:
                with open(keys[i]) as fh:
                    results[i] = [tuple(r) for r in json.load(fh)]
                logger.info(f"Order {i}: loaded from cache")
                continue
            except (OSError, ValueError):
                pass  # missing or unreadable: regenerate
        todo.append(i)

    if jobs <= 1 or len(todo) == 0:
        for i in todo:
            results[i] = [_run_spec(p, s) for s in _order_specs(i, cfg)]
    else:
        import multiprocessing as mp
        import threading

        ctx = mp.get_context("fork") if "fork" in mp.get_all_start_methods() else mp.get_context()
        lock = threading.Lock()
        printed = {}

        with ctx.Pool(jobs, initializer=_init_worker, initargs=(printer_kwargs,)) as pool:

            def submit(i, built):
                specs, cost = built
                ranked = sorted(range(len(specs)), key=lambda k: -cost[k])
                futs = {k: pool.apply_async(_print_spec, (specs[k],)) for k in ranked}
                with lock:
                    printed[i] = [futs[k] for k in range(len(specs))]

            # Largest orders first: they have the longest build and print tails.
            builds = [
                pool.apply_async(_build_order, (i, cfg), callback=lambda built, i=i: submit(i, built))
                for i in sorted(todo, reverse=True)
            ]
            for b in builds:
                b.get()
            for i in todo:
                results[i] = [f.get() for f in printed[i]]

    if cache_dir:
        for i in todo:
            tmp = f"{keys[i]}.{os.getpid()}.tmp"
            with open(tmp, "w") as fh:
                json.dump(results[i], fh)
            os.replace(tmp, keys[i])  # atomic: a concurrent run never reads a half-written file
    return results


_OPERATOR_FILE = r"(?:S2M|M2M|M2L|L2L|L2P|M2P|P2P)\w*"


def _remove_split_files(stem, fext, prefix=""):
    """Delete the per-operator files of an earlier split run (or the old _partN files) next to {stem}.{fext}:
    a *.cpp glob would compile them and define every operator twice."""
    import glob
    import os
    import re

    stale = re.compile(re.escape(f"{os.path.basename(stem)}_") + rf"(?:{re.escape(prefix)}{_OPERATOR_FILE}|part\d+)"
                       + re.escape(f".{fext}"))
    for old in glob.glob(f"{glob.escape(stem)}_*.{fext}"):
        if stale.fullmatch(os.path.basename(old)):
            os.remove(old)


def _write_sources(path_for, name, hext, fext, language, chunks, wrappers, split, prefix="", prelude=None):
    """Write the C/C++ implementation file(s).

    chunks is a list of (operator name, code). split false: everything in
    {name}.{fext}, as before. split true: {name}.{fext} keeps only the
    order-dispatch wrappers and each operator gets its own file,
    {name}_{operator}.{fext} (for example {name}_M2L_8.{fext}), so a build can
    compile them in parallel and each compiler process only sees one function.
    Operator names carry the function prefix, if any.
    """
    if prelude is None:
        prelude = f'#include "{name}.{hext}"\n'
        prelude += '#include "math.h"\n' if language == "c" else "#include<cmath>\n"
    prelude += needed("".join(code for _, code in chunks), language)
    _remove_split_files(path_for(name)[: -len(f".{fext}")], fext, prefix)
    if not split:
        with open(path_for(name), "w") as f:
            f.write(prelude + "".join(code for _, code in chunks) + wrappers)
        return
    names = [op for op, _ in chunks]
    if len(set(names)) != len(names):
        raise ValueError("operator names are not unique, cannot write one file per operator")
    with open(path_for(name), "w") as f:
        f.write(prelude + wrappers)
    for op, code in chunks:
        with open(path_for(f"{name}_{op}"), "w") as f:
            f.write(prelude + code)


def check_targets(targets, language):
    """Raise if the combination is not supported. Returns whether to write CUDA functions."""
    unknown = set(targets) - {"cpu", "vulkan", "cuda"}
    if unknown or not targets:
        raise ValueError(f"unknown targets {sorted(unknown)}: choose from 'cpu', 'vulkan' and 'cuda'")
    if "cuda" in targets and len(targets) > 1:
        raise ValueError("the 'cuda' target cannot be combined with others: it writes the same files")
    if "vulkan" in targets and "cpu" not in targets:
        raise ValueError("targets must include 'cpu' with 'vulkan': the shaders cover M2L and P2P only")
    if language == "fortran" and set(targets) != {"cpu"}:
        raise NotImplementedError("the 'vulkan' and 'cuda' targets need C or C++ output")
    return "cuda" in targets


def generate_code(
    order,
    name,
    precision="double",
    cython=False,
    CSE=False,
    harmonic_derivs=False,
    compress=False,
    planar=False,
    include_dir=None,
    src_dir=None,
    potential=True,
    field=True,
    gradient=False,
    source_order=0,
    atomic=False,
    minpow=0,
    horner=False,
    language="c",
    save_opscounts=None,
    jobs=1,
    split=False,
    cache_dir="auto",
    kernel=None,
    orders=None,
    prefix="",
    targets=("cpu",),
    near_kernel=None,
    vectors=1,
):
    """
    Inputs:

    order, int:
        Expansion order of the FMM operators.

    name, str:
        Name of generated files.

        Note: Cython compiles *.pyx files to the *.c files with the same name,
        which means that we have to use a different name for the cython file.
        We therefore append "wrap" to the end of the name for the cython file,
        and this is therefore the name of the Python module which must be
        imported if using pyximport.

    language, str:
        'c' (default), 'c++' or 'fortran'. Fortran output is one free-form
        Fortran 90 module, <name>.f90, with every routine using `implicit none`
        and the FMMGEN_* constants as module parameters instead of macros.
        Arrays are 1-based assumed-size, P2P_batch takes inclusive 1-based
        source bounds, and the order-dispatch wrappers `stop` on an order
        that was not generated. cython, atomic and precision='float' are
        not supported with it; compress and planar are.

    cython_wrapper, bool:
        Enable generation of a Cython wrapper for the C files.

    CSE, bool:
        Enable common subexpression elimination, to reduce the op count in
        the generated code.

    harmonic_derivs, bool:
        The harmonicity of the Laplace means that at order p, there are only
        2p - 1 independent derivatives. Enabling this option therefore computes
        some derivatives as combinations of others.

    compress, bool:
        Store multipole and local expansions in the trace-free basis, which has
        (p+1)^2 coefficients rather than Nterms(p) = C(p+3,3). See
        fmmgen.harmonic. This shrinks M2L from C(p+6,6) multiplies to
        sum_{a+b<=p} (2a+1)(2b+1) -- measured 1.85x at p=5 and 2.61x at p=8 in
        wall clock on the kernel.

        Orthogonal to harmonic_derivs, which cheapens the derivative array
        instead; all four combinations are valid.

        The compressed operators are emitted ALONGSIDE the uncompressed ones in
        the same files, under a 'c' suffix -- M2Lc_5 beside M2L_5, and wrappers
        M2Lc(...) beside M2L(...). One header, one set of FMMGEN_* defines, so
        a caller can hold both and choose at runtime. P2P is not duplicated, as
        it never touches an expansion. The header additionally gains
        FMMGEN_COMPRESSED and FMMGEN_MULTIPOLESIZE/FMMGEN_LOCALSIZE, since the
        compressed arrays are (p+1)^2 rather than Nterms(order).

        With compress=False nothing above is altered, so the output is
        byte-identical to that of a build without this option.

        Supports source_order 0 and 1. The multipole and local arrays then have
        different retained sets -- s <= |n| <= p against |m| <= p - s -- which
        is handled, but at source_order >= 2 the source shell itself compresses
        (a quadrupole's 6 monomials to 5 retained, since the trace of a
        quadrupole moment contributes nothing to a Laplace field) and S2M would
        have to project the caller's moment array. Rejected rather than guessed.

    planar, bool:
        Sources (and, for the local array's retained set, evaluation points)
        confined to the z=0 plane, with moment vectors that remain full 3D --
        e.g. an atomistic dipole in a monolayer still has a (mux, muy, muz)
        moment. This is a positional degeneracy in the ordinary 1/R kernel,
        not the 2D Laplace log(r) kernel a translationally-invariant-along-z
        source would need.

        Every translation vector is a difference of z=0 coordinates and
        hence identically zero, which the multipole array's construction
        propagates into a hard bound: only n_z <= source_order can ever be
        nonzero (the source's own moment shell is the only place z-content
        enters; every displacement power in M_shift's recursion is dz**k
        with dz=0, killing k >= 1). The local array's bound is independent
        of source_order and instead follows from what L2P asks for: n_z <= 1
        if the field is wanted (Fz needs one extra z-derivative before
        evaluating at dz=0), else n_z <= 0. See fmmgen.generator's "Planar
        operator variants" section for the full derivation.

        Unlike compress, excluded entries are provably zero rather than a
        linear combination of retained ones, so there is no source_order cap
        here -- a quadrupole's own moment shell (n_z up to 2) is exactly what
        the retained set is built to include.

        Emitted ALONGSIDE the uncompressed (and, if also requested,
        compressed) operators under an 'xy' suffix -- M2Lxy_5 beside M2L_5
        (and M2Lc_5) -- guarded by FMMGEN_PLANAR and its own
        FMMGEN_PLANAR_MULTIPOLESIZE/FMMGEN_PLANAR_LOCALSIZE tables. Freely
        combinable with compress: the two are independent linear reductions
        of the same uncompressed operators, not alternatives, and requesting
        both does not produce some fourth hybrid array.

        planar="in-plane" is for sources whose moments lie in the plane as
        well, such as the spins of an XY model. The field then has no z part
        either, so both arrays keep only n_z = 0. Every function then takes
        sources without their z components: two numbers for a dipole.

        With planar=False nothing above is altered, so the output is
        byte-identical to that of a build without this option.

    potential, field, gradient, bool:
        What L2P, M2P and P2P compute: the potential, the field, which is minus its gradient (3
        numbers), and the gradient of the field, which is symmetric (6 numbers: xx, xy, xz, yy, yz,
        zz). The output array holds those that are wanted in this order.

    source_order, int:
        If source_order > 0 then we set certain multipole terms to zero
        in the local expansion, and hence they are not used. This is useful if,
        for example, we only have pure dipoles or quadrupoles in the system.
        Several, such as (0, 1), let every source be a charge and a dipole: S has
        the numbers of one order after those of the other, and only S2M and P2P
        differ from the operators of the lowest order.

    minpow, int:
        If minpow is set, pow(x, n) expressions are expanded such that
        if n < minpow, the expression in code is printed as multiplications.

        e.g. if a sympy expression is pow(x, 2) + pow(y, 6) and minpow is 5,
        the printed version will be x*x + pow(y, 6)

    horner, bool:
        Put every array-coefficient polynomial in the displacement (S2M, M2M,
        L2L, L2P, M2P, and the M2L derivative array D) into Horner form before
        CSE sees it. CSE's own preprocessing (fmmgen/opts.py) misses factoring
        these can-only-be-found-by-nesting terms: measured 20-45% fewer
        post-CSE ops at order 7-8 on the affected arrays, for a small
        (~1-2s/array at order 7-8) one-time generation cost.

        Deliberately NOT applied to M2L's own output (the M[i]*D[j]
        contraction): there is no coordinate polynomial left to factor once
        the derivatives are behind the opaque D array, so sympy's horner()
        just pays for a useless full multivariate poly conversion over every
        M/D symbol in play -- measured 26s for a ZERO op-count change at
        order 7. generate()'s M2L/M2Lc/M2Lxy calls pass horner=False
        explicitly for this reason; the internal D array they compute
        alongside their output still gets Horner-formed as usual.

        With horner=False (the default) nothing above is altered, so the
        output is byte-identical to that of a build without this option.

    save_opcounts, string:
        Filename to save opcounts in

    jobs, int:
        Worker processes used for SymPy expression building and CSE/printing.
        1 (default) is the original serial path; 0 means one per CPU. Each
        operator is printed as its own task, so the output text is identical
        to jobs=1. Ignored (with a warning) for language='fortran'. Gains are
        limited by physical cores and by SymPy's per-process caches being
        cold in each worker, so expect well under linear scaling.

    split, bool:
        False (default) writes everything to {name}.{cpp,c} as before. True
        writes each operator to its own file, {name}_{operator}.{cpp,c} (for
        example {name}_M2L_8.cpp), and leaves only the order-dispatch wrappers
        in {name}.{cpp,c}, so a parallel make can compile the straight-line
        operators concurrently. Per-operator files from an earlier run are
        removed first. Not available with cython or fortran.

    cache_dir, str:
        Ignored for language='fortran'. "auto" (default) uses a private per-user directory under the system
        temporary directory (fmmgen-<uid>, mode 0700; it is ignored with a
        warning if it is owned by someone else or writable by others). None or
        False turns the cache off. The generated text for each order is stored there, keyed on
        the fmmgen sources, the SymPy version and every option that affects
        the output; a later run (for example one that raises ``order``) only
        generates the orders it has not seen. Delete the directory to
        invalidate.

    orders, list of int:
        Emit exactly these expansion degrees (they need not be contiguous, and must be at least the first
        degree that would be emitted by default) instead of every degree below ``order``. ``order`` must
        then exceed the largest, and FMMGEN_MAXORDER stays exclusive. The order-dispatch wrappers cover only
        these degrees.

    prefix, str:
        Prepended to every emitted function and to the header macros (FMMGEN_<PREFIX>MAXORDER ...), so that
        this operator set can be linked into one program with another (another backend's, say). Plain C and
        C++ only.

    targets, sequence of str:
        Where the operators should run. "cpu" writes the C, C++ or Fortran
        sources. "cuda", on its own, writes the same operators as CUDA
        __device__ functions, to call from kernels of your own; there is no
        driver for them yet. Adding "vulkan" to "cpu" also writes single precision compute
        shaders for M2L and P2P, {name}_*.comp, and {name}_vulkan.h, from the
        same expressions and with the same expansion layouts, so CPU and GPU can
        be mixed within one solve or chosen between at runtime. The CPU output
        is unchanged by it. C and C++ only. See fmmgen.vulkan, and
        examples/vulkan for a driver.

    near_kernel, fmmgen.kernel.Kernel:
        Use this kernel in P2P and P2P_batch, while the other operators keep 1/r (or ``kernel``). The two have to be
        close to each other at the distances where a tree code uses expansions.

    vectors, int:
        Write operators that do this many sets of sources at the same points at once, 2, 4, 8, ..., which costs
        less than one set at a time: the geometry is shared, and the rest uses SIMD instructions. Every array then
        holds the numbers of the sets next to each other: M[vectors*i + v] is what M[i] would be for set v, and
        likewise for S, L and F. FMMGEN_SOURCESIZE and FMMGEN_OUTPUTSIZE are those of all sets together, and the tables
        of array sizes those of one. In C and C++ it takes a compiler with vector types, as GCC and Clang have.
        In Fortran the arrays are M(vectors, *). Not for CUDA, and at most 8 for "vulkan".

    kernel, fmmgen.kernel.Kernel:
        Generate operators for a general translation-invariant kernel instead
        of Laplace 1/r (monopole sources, any p, 1-3 dimensions; minpow 0 means automatic). Delegates to
        fmmgen.kernel.generate_kernel_code with orders 1..order-1 (as without ``kernel``); the Laplace-only
        options (compress, planar, source_order, harmonic_derivs, cython,
        atomic) do not apply. With kernel=None nothing changes.
    """
    targets = (targets,) if isinstance(targets, str) else tuple(targets)
    cuda = check_targets(targets, language)
    if vectors > 1 and (cython or atomic):
        raise NotImplementedError("vectors does not go with cython and atomic")
    if "vulkan" in targets:
        vulkan.check_vectors(vectors)
    if cuda and cython:
        raise NotImplementedError("there is no Cython wrapper for CUDA functions")

    if kernel is not None:
        from fmmgen.kernel import generate_kernel_code

        generate_kernel_code(kernel, order - 1, name, language=language, CSE=CSE, potential=potential, field=field,
                             gradient=gradient,
                             minpow=minpow or None, include_dir=include_dir, src_dir=src_dir, targets=targets,
                             near_kernel=near_kernel, vectors=vectors)
        return
    if save_opscounts:
        f = open(save_opscounts, "w")

    assert language in ["c", "c++", "fortran"], "Language must be 'c', 'c++' or 'fortran'"
    if language == "fortran":
        unsupported = {"cython": cython, "atomic": atomic}
        bad = [k for k, v in unsupported.items() if v]
        if bad:
            raise NotImplementedError(f"language='fortran' does not support: {', '.join(bad)}")
        fext = "f90"
        hext = None
    if language == "c":
        fext = "c"
        hext = "h"
    if language == "c++":
        fext = "cpp"
        hext = "h"

    if prefix:
        if language == "fortran" or cython:
            raise ValueError("prefix is only supported for plain C and C++ output")
        if not prefix.replace("_", "a").isalnum() or prefix[0].isdigit():
            raise ValueError("prefix must be a valid C identifier fragment")
    logger.info(f"Generating FMM operators to order {order}")
    assert precision in ["double", "float"], "Precision must be float or double"
    logger.info(f"Precision = {precision}")

    if compress and source_orders(source_order)[0] > 1:
        raise NotImplementedError(
            "compress=True supports source_order 0 or 1; got "
            f"{source_order}. At degree >= 2 the source shell itself compresses "
            "(6 monomials -> 5 retained), so S2M would have to project the "
            "caller's moment array. See fmmgen.generator."
        )
    if compress:
        logger.info("Harmonic compression enabled")
    if CSE:
        logger.info("CSE Enabled")
        p = FunctionPrinter(language=language, precision=precision, debug=False, cuda=cuda, minpow=minpow,
                            horner=horner, vectors=vectors)
    else:
        logger.info("CSE Disabled")
        p = FunctionPrinter(language=language, precision=precision, debug=True, cuda=cuda, minpow=minpow,
                            horner=horner, vectors=vectors)

    header = ""
    body = ""

    x, y, z, q = sp.symbols("x y z q")
    symbols = (x, y, z)

    lowest, highest = source_orders(source_order)[0], source_orders(source_order)[-1]
    start = highest
    if field:
        # No point starting at source_order
        # because no field calculation can be done
        # at this multipole order - the L2P derivative
        # is 0. This is true whether or not we
        # calculate potential, so we always increment
        # by 1 here the start order, such that the
        # field is always calculated.
        #
        # It may be preferable to instead compute
        # the field using a finite-difference approximation,
        # or to enable this as a general option.
        # However, this would be fairly sensitive, would
        # require another user parameter (lengths over which
        # to take the f.d. approximation), a decision on
        # whether to use forward/backward/central differencing,
        # and the order of the approximation. For now, we
        # leave it as a simple symbolic derivative.
        start += 1
    if gradient:   # likewise, for second derivatives
        start = highest + 2

    check_planar(planar)
    near = None
    if near_kernel is not None:
        from fmmgen.kernel import _ops_P2P

        if near_kernel.dim != 3 or near_kernel.expr.has(sp.I):
            raise ValueError("near_kernel must be real and three-dimensional")
        near = _ops_P2P(near_kernel, potential, field, source_order, variables=symbols, gradient=gradient)

    cfg = dict(
        near=near,
        symbols=symbols,
        source_order=lowest,
        source_orders=source_orders(source_order),
        start=start,
        potential=potential,
        field=field,
        gradient=gradient,
        atomic=atomic,
        harmonic_derivs=harmonic_derivs,
        compress=compress,
        planar=planar,
        prefix=prefix,
        targets=targets,
        language=language,
    )
    if orders is None:
        orders = list(range(start, order))
    else:
        orders = sorted(set(orders))
        if not orders or orders[0] < start:
            raise ValueError(f"orders must be a non-empty list of degrees >= {start}")
        if order <= orders[-1]:
            raise ValueError("order must exceed the largest of orders (FMMGEN_MAXORDER is exclusive)")
        start = cfg["start"] = orders[0]
    printer_kwargs = dict(language=language, precision=precision, debug=not CSE, cuda=cuda, minpow=minpow,
                          horner=horner, vectors=vectors)
    if language == "fortran" and jobs != 1:
        # The Fortran printer records each routine's argument list on the
        # printer object itself (see FunctionPrinter.signatures), which
        # worker processes cannot hand back. Stay serial rather than guess.
        logger.warning("jobs is ignored for language='fortran'")
        jobs = 1
    if language == "fortran" and cache_dir:
        # The Fortran writer needs every routine's signature from the printer, and a cache hit
        # skips the printer. Fortran always generates.
        if cache_dir != "auto":
            logger.warning("cache_dir is ignored for language='fortran'")
        cache_dir = None
    if split and (cython or language == "fortran"):
        raise NotImplementedError("split is only supported for plain C/C++ output (no cython, no fortran)")
    results = _generate_all(p, printer_kwargs, orders, cfg, jobs, cache_dir)

    chunks = []
    shaders = []
    for i in orders:
        print(f"Generating Order {i} operators")
        counts = {}
        for kind, opname, head, code, n in results[i]:
            if kind == "vulkan":
                shaders.append((opname, code, head, n))
                continue
            header += head
            chunks.append((opname, code + "\n"))
            if kind == "gen":
                print(f"{opname} opscount = {n}")
            counts[opname] = n
        if save_opscounts:
            if i == start:
                f.write(f"P2P,{counts[prefix + 'P2P']}\n")
            for stem in ("S2M", "M2M", "M2L", "L2P", "L2L", "M2P"):
                f.write(f"{stem}_{i},{counts[f'{prefix}{stem}_{i}']}\n")
    body = "".join(code for _, code in chunks)
    if language == "fortran":
        _write_fortran(p, body, name, order, start, orders, source_order, potential, field, gradient,
                       compress, planar, src_dir or include_dir)
        return

    # We now generate wrapper functions that cover all orders generated.
    unique_funcs = []
    func_definitions = header.split(";\n")
    # print(f"func_defs = {func_definitions}")
    for func in func_definitions:
        # Must do it this way in order to avoid breaking
        # for expansions > 10.
        function_name = func.split("(")[0]
        # print(f"Function_name = {function_name}")
        end_string = f"_{start}"
        if end_string == function_name[-len(end_string):]:
            # print("Unique!")
            unique_funcs.append(func)
        else:
            pass
            # print(f"{func} not unique")
            # print(f"  {end_string}  {function_name[-len(end_string)-1:]}")

    wrapper_funcs = [_wrapper_declaration(f, start) for f in unique_funcs]

    #  print(wrapper_funcs)

    func_definitions += wrapper_funcs
    # print('\n'.join(func_definitions))

    wrappers = ""
    for wfunc, func in zip(wrapper_funcs, unique_funcs):
        # Add to header file
        header += wfunc + ";\n"
        # Create a switch statement that covers all functions. The call in
        # each case is rebuilt from the declaration's parameter NAMES rather
        # than by deleting type keywords from the declaration text: the latter
        # left any pointer qualifier behind, producing e.g.
        # `M2M_1(x, y, z, restrict M, restrict Ms)`, which is not C.
        base_name = func.split("(")[0].split()[-1]
        end_string = f"_{start}"
        assert base_name.endswith(end_string), base_name
        stem = base_name[: -len(end_string)]
        args = ", ".join(_parameter_names(func))
        code = wfunc + " {\n"
        code += "switch (order) {\n"
        for i in orders:
            code += "  case {}:\n".format(i)
            code += f"    {stem}_{i}({args});\n    break;\n"
        code += "  }\n}\n"
        wrappers += code

    if not include_dir:
        f = open(f"{name}.{hext}", "w")
    else:
        f = open(f"{include_dir.rstrip('/')}/{name}.{hext}", "w")
    f.write("#pragma once\n")
    # P2P_batch takes size_t range bounds.
    f.write("#include <cstddef>\n" if language == "c++" else "#include <stddef.h>\n")
    f.write(GCC_15 + _RESTRICT_MACRO)
    m = "FMMGEN_" + (prefix.upper().rstrip("_") + "_" if prefix else "")  # macro prefix
    f.write(f"#define {m}MINORDER {start}\n")
    f.write(f"#define {m}MAXORDER {order}\n")
    f.write(f"#define {m}SOURCEORDER {lowest}\n")
    f.write(source_degrees_macro(m, source_order, planar))
    f.write(batch_kinds_macro(m, prefix, source_order, planar))
    f.write(f"#define {m}SOURCESIZE {source_size(source_order, planar) * vectors}\n")
    f.write(f"#define {m}OUTPUTSIZE {output_size(3, potential, field, gradient) * vectors}\n")
    if vectors > 1:
        f.write(p.vector_declaration())
    if compress:
        # Only emitted when compressed. Uncompressed, the sizes are Nterms(order)
        # and callers already derive them that way -- adding these defines
        # unconditionally would change the header for existing builds, and
        # compress=False is required to be byte-identical.
        #
        # Indexed by order, so entry [order] is the size at that order; entries
        # below FMMGEN_MINORDER are present only to keep the indexing direct.
        msizes = ", ".join(str(Nkeep(o, lowest)) for o in range(order + 1))
        lsizes = ", ".join(str(Nkeep(o - lowest)) for o in range(order + 1))
        f.write(f"#define {m}COMPRESSED 1\n")
        f.write(
            "/* Array sizes for the *c-suffixed* operators only. The trace-free\n"
            "   basis drops the C(p+3,3) - (p+1)^2 redundant coefficients, so these\n"
            "   are (p+1)^2; the unsuffixed operators still take Nterms(order).\n"
            "   Index by order. */\n"
        )
        f.write(f"static const size_t {m}MULTIPOLESIZE[] = {{{msizes}}};\n")
        f.write(f"static const size_t {m}LOCALSIZE[] = {{{lsizes}}};\n")
    if planar:
        # Independent of FMMGEN_COMPRESSED -- both can be defined in the same
        # header, since the two variants never touch each other's arrays.
        # The multipole cutoff is source_order (not a fixed 1: see the planar
        # docstring), so unlike FMMGEN_MULTIPOLESIZE this table is NOT the
        # same at every source_order and must be computed per source_order,
        # not assumed to equal FMMGEN_MULTIPOLESIZE even when compress is
        # also set.
        pmsizes, plsizes = (", ".join(map(str, v))
                            for v in _planar_tables(order, source_order, field, planar, gradient))
        f.write(f"#define {m}PLANAR 1\n")
        f.write(
            "/* Array sizes for the *xy-suffixed* operators only. Retained set is\n"
            "   n_z <= source_order for the multipole array, "
            + ("n_z <= 2 (gradient), <= 1 (field) or\n" if gradient else "n_z <= 1 (field) or\n") +
            "   <= 0 (potential only) for the local array. Index by order. */\n"
        )
        f.write(f"static const size_t {m}PLANAR_MULTIPOLESIZE[] = {{{pmsizes}}};\n")
        f.write(f"static const size_t {m}PLANAR_LOCALSIZE[] = {{{plsizes}}};\n")
    f.write(header)
    f.close()

    def _src_path(stem):
        if not src_dir:
            return f"{stem}.{fext}"
        return f"{src_dir.rstrip('/')}/{stem}.{fext}"

    _write_sources(_src_path, name, hext, fext, language, chunks, wrappers, split, prefix)
    if shaders:
        vulkan.write_shaders(name, src_dir or ".", shaders, cfg, vectors)

    if cython:
        logger.info(f"Generating Cython wrapper: {name}_wrap.pyx")
        library = f"{name}"

        f = open(f"{name}_decl.pxd", "w")
        pxdcode = textwrap.dedent(
            """\
        cdef extern from "{}.h":
            cdef int FMMGEN_MINORDER
            cdef int FMMGEN_MAXORDER
            cdef int FMMGEN_SOURCEORDER
            cdef int FMMGEN_SOURCESIZE
            cdef int FMMGEN_OUTPUTSIZE
            {}
        """
        )
        cython_definitions = [_strip_pointer_qualifiers(d) for d in func_definitions]
        f.write(pxdcode.format(name, "\n    ".join(cython_definitions)))

        f.close()

        f = open(f"{name}_wrap.pyx", "w")
        # expose the C functions from the header file.
        pyxcode = textwrap.dedent(
            """\
        # cython: language_level=3
        cimport numpy as np
        cimport {}

        FMMGEN_MINORDER = {}.FMMGEN_MINORDER
        FMMGEN_MAXORDER = {}.FMMGEN_MAXORDER
        FMMGEN_SOURCEORDER = {}.FMMGEN_SOURCEORDER
        FMMGEN_SOURCESIZE = {}.FMMGEN_SOURCESIZE
        FMMGEN_OUTPUTSIZE = {}.FMMGEN_OUTPUTSIZE
        """
        ).format(*[name + "_decl"] * 6)

        # Underscores are stripped from the FUNCTION NAME only (so M2M_1 is
        # exposed as M2M1, as it always has been). Applying that substitution
        # to the whole signature, as this once did, also rewrites parameter
        # types -- "size_t" became "sizet" and the generated .pyx would not
        # compile as soon as any operator took one.
        for funcname in cython_definitions:
            if not funcname:
                continue
            head, argstr = funcname.split("(", 1)
            argstr = argstr.rsplit(")", 1)[0]
            cname = head.split()[-1]
            pyxcode += "cpdef " + cname.replace("_", "") + "(" + argstr.replace(" *", "[:]") + "):\n"

            function_name = cname
            args = funcname.split("(")[1][:-1].split(",")
            processed_args = []

            for arg in args:
                if "*" in arg:
                    arg = arg.replace("* ", "&") + "[0]"
                processed_args.append(arg.split(" ")[-1])

            pyxcode += "    " + name + "_decl." + function_name + "(" + ", ".join(processed_args) + ")\n\n"

        f.write(pyxcode)
        f.close()

        f = open(f"{name}_wrap.pyxbld", "w")

        # print(library)

        logger.info(f"Generating Cython buildfile: {name}_wrap.pyxbld")
        bldcode = textwrap.dedent(
            """\
        import numpy as np

        def make_ext(modname, pyxfilename):
            from distutils.extension import Extension
            return Extension(name = modname,
                             sources=[pyxfilename, '{}'],
                             include_dirs=[np.get_include(), '.'],
                             library_dirs=['.'],
                             extra_link_args=[],
                             extra_compile_args=['-O3', '-fopenmp'])
        """
        ).format(library + ".c", library)

        f.write(bldcode)
        f.close()
