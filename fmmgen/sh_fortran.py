"""Fortran for the spherical backend: the straight-line operators of `fmmgen.sh`, as one module.

`fmmgen.sh` writes them as simple C statements, `double a[4];`, `const double b = ...;` and `a[2] += ...;`. `_Body`
turns those into Fortran, so that both languages do the same arithmetic. The rotation tables of M2L are a loop in C,
and `_ROTATION` is that loop in Fortran.
"""
import os
import re

import numpy as np

from . import sh_math as sm
from .printers import FortranStatementWriter
from .utils import output_size, source_size

_ARRAY = re.compile(r"(\w+)\[(\d+)\]")
_SOURCE = re.compile(r"(\w+)\[(\d+)\*u \+ (\d+)\]")
_NUMBER = re.compile(r"(?<![\w.])(\d+\.\d*|\d+(?=e))(?:e([+-]?\d+))?")


def _expression(text):
    text = _NUMBER.sub(lambda m: f"{m[1]}d{int(m[2] or 0)}", text)
    text = _SOURCE.sub(lambda m: f"{m[1]}({m[2]}*(u-1)+{int(m[3]) + 1})", text)
    text = _ARRAY.sub(lambda m: f"{m[1]}({int(m[2]) + 1})", text).replace("[u]", "(u)")
    return text.replace("+ -", "- ").replace("- -", "+ ")


def _split(text):
    """The parts of a list between commas that are not inside brackets."""
    parts, depth = [""], 0
    for ch in text:
        depth += (ch in "([") - (ch in ")]")
        if ch == "," and depth == 0:
            parts.append("")
        else:
            parts[-1] += ch
    return [part.strip() for part in parts]


class _Body:
    def __init__(self, lines):
        self.declared, self.statements = [], []
        wrap = FortranStatementWriter(None)._wrap
        for line in lines:
            line = line.strip().rstrip(";").removeprefix("const ")
            if line.startswith("double "):
                for part in _split(line.removeprefix("double ")):
                    if " = " in part:
                        name, value = part.split(" = ", 1)
                        self.declared.append(name)
                        self.statements.append(wrap(f"{name} = {_expression(value)}"))
                    else:
                        self.declared.append(re.sub(r"\[(\d+)\]", r"(\1)", part))
            else:
                target, operator, value = re.fullmatch(r"(\S+) ([+*]?)= (.*)", line).groups()
                target, value = _expression(target), _expression(value)
                if operator:
                    value = f"{target} {operator} ({value})" if operator == "*" else (
                        f"{target} {value.replace('-', '- ', 1)}" if value.startswith("-") else f"{target} + {value}")
                self.statements.append(wrap(f"{target} = {value}"))


def _declare(kind, names, per=8):
    return [f"  {kind} :: {', '.join(names[i:i + per])}" for i in range(0, len(names), per)]


def _subroutine(name, a, b, lines, scalars="xyz"):
    body = _Body(lines)
    return "\n".join([f"subroutine {name}({', '.join([*scalars, a, b])})", "  implicit none",
                      *(_declare("real(wp), intent(in)", list(scalars)) if scalars else []),
                      f"  real(wp), intent(in) :: {a}(*)", f"  real(wp), intent(inout) :: {b}(*)",
                      *_declare("real(wp)", body.declared), "", *body.statements, f"end subroutine {name}", ""])


def _table(name, values, kind="real(wp)", per=4):
    text = [f"{v!r}".replace("e", "d") + ("" if "e" in repr(v) else "d0") if isinstance(v, float) else str(v)
            for v in values]
    rows = [", ".join(text[i:i + per]) for i in range(0, len(text), per)]
    return f"  {kind}, parameter :: {name}(0:{len(text) - 1}) = (/ &\n    " + ", &\n    ".join(rows) + " /)"


_ROTATION = """
pure function sh_ir(R1, i, l, a, b, before) result(value)
  implicit none
  real(wp), intent(in) :: R1(-1:1, -1:1), before(0:*)
  integer, intent(in) :: i, l, a, b
  real(wp) :: value
  integer :: row
  row = (a + l - 1)*(2*l - 1)
  if (b == -l) then
    value = R1(1, i)*before(row) + R1(-1, i)*before(row + 2*l - 2)
  else if (b == l) then
    value = R1(1, i)*before(row + 2*l - 2) - R1(-1, i)*before(row)
  else
    value = R1(0, i)*before(row + b + l - 1)
  end if
end function sh_ir

subroutine sh_rotations(p, x, y, z, Dt)
  ! As sh_rot_setup in the C output: 1/rho, then the matrix of each degree, row by row. R1 is transposed.
  implicit none
  integer, intent(in) :: p
  real(wp), intent(in) :: x, y, z
  real(wp), intent(inout) :: Dt(0:*)
  real(wp), parameter :: root2 = 1.4142135623730951d0
  real(wp) :: rho, rxy, ca, sa, cb, sb, Q(3, 3), R1(-1:1, -1:1), u, v, w, value, part
  integer :: l, m, n, i, j, t, old, new
  integer, parameter :: turn(3) = (/ 2, 3, 1 /)

  rho = sqrt(x*x + y*y + z*z)
  rxy = sqrt(x*x + y*y)
  ca = 1.0d0
  sa = 0.0d0
  if (rxy >= 1.0d-14*rho) then
    ca = x/rxy
    sa = y/rxy
  end if
  cb = z/rho
  sb = rxy/rho
  Q(:, 1) = (/ cb*ca, cb*sa, -sb /)
  Q(:, 2) = (/ -sa, ca, 0.0d0 /)
  Q(:, 3) = (/ sb*ca, sb*sa, cb /)
  Dt(0) = 1.0d0/rho
  Dt(1) = 1.0d0
  do i = 1, 3
    do j = 1, 3
      R1(j - 2, i - 2) = Q(turn(j), turn(i))
      if (p >= 1) Dt(1 + (i - 1)*3 + j) = R1(j - 2, i - 2)
    end do
  end do
  do l = 2, p
    old = 1 + SH_ROTOFF(l - 1)
    new = 1 + SH_ROTOFF(l)
    do m = -l, l
      do n = -l, l
        t = SH_IROFF(l) + abs(m)*(l + 1) + abs(n)
        u = SH_IRU(t)
        v = SH_IRV(t)
        w = SH_IRW(t)
        value = 0.0d0
        if (abs(u) > 0.0d0) value = value + u*sh_ir(R1, 0, l, m, n, Dt(old))
        if (abs(v) > 0.0d0) then
          if (m == 0) then
            part = sh_ir(R1, 1, l, 1, n, Dt(old)) + sh_ir(R1, -1, l, -1, n, Dt(old))
          else if (m == 1) then
            part = sh_ir(R1, 1, l, 0, n, Dt(old))*root2
          else if (m > 0) then
            part = sh_ir(R1, 1, l, m - 1, n, Dt(old)) - sh_ir(R1, -1, l, -m + 1, n, Dt(old))
          else if (m == -1) then
            part = sh_ir(R1, -1, l, 0, n, Dt(old))*root2
          else
            part = sh_ir(R1, 1, l, m + 1, n, Dt(old)) + sh_ir(R1, -1, l, -m - 1, n, Dt(old))
          end if
          value = value + v*part
        end if
        if (abs(w) > 0.0d0) then
          if (m > 0) then
            part = sh_ir(R1, 1, l, m + 1, n, Dt(old)) + sh_ir(R1, -1, l, -m - 1, n, Dt(old))
          else
            part = sh_ir(R1, 1, l, m - 1, n, Dt(old)) - sh_ir(R1, -1, l, -m + 1, n, Dt(old))
          end if
          value = value + w*part
        end if
        Dt(new + (m + l)*(2*l + 1) + n + l) = value
      end do
    end do
  end do
end subroutine sh_rotations
"""


def _rotation_tables(p):
    offsets, tables, coefficients = [], ([], [], []), sm.ir_coefficients(p)
    for n in range(p + 1):
        offsets.append(len(tables[0]))
        if n >= 2:
            for table, values in zip(tables, coefficients[n]):
                table += [float(value) for value in values[n:, n:].reshape(-1)]
    sizes = [(2*n + 1)**2 for n in range(p + 1)]
    return "\n".join([_table("SH_IROFF", offsets, "integer"),
                      _table("SH_ROTOFF", [sum(sizes[:n]) for n in range(p + 1)], "integer"),
                      *(_table(f"SH_IR{name}", values or [0.0]) for name, values in zip("UVW", tables))])


def _planar_solid(name, p, irregular):
    """As sh._emit_solid with z = 0, where only the entries with n + m even are not 0."""
    lines = [f"double {name}[{(p + 1)**2}];", "const double r2 = x*x + y*y;"]
    lines += ["const double ri2 = 1.0/r2;"] if irregular else []
    lines.append(f"{name}[0] = {'sqrt(ri2)' if irregular else '1.0'};")
    for m in range(p + 1):
        if m:
            f = f"{-(2*m - 1):.1f}*ri2" if irregular else repr(-1.0/(2*m))
            re_, im = f"{name}[{sm.ire(m - 1, m - 1)}]", f"{name}[{sm.iim(m - 1, m - 1)}]"
            lines += [f"{name}[{sm.ire(m, m)}] = {f}*(x*{re_}{f' - y*{im}' if m > 1 else ''});",
                      f"{name}[{sm.iim(m, m)}] = {f}*({f'x*{im} + ' if m > 1 else ''}y*{re_});"]
        for n in range(m + 2, p + 1, 2):
            f = f"{-float((n - 1)**2 - m*m)!r}*ri2" if irregular else f"{-1.0/(n*n - m*m)!r}*r2"
            for slot in [sm.ire] + [sm.iim]*(m > 0):
                lines.append(f"{name}[{slot(n, m)}] = {f}*{name}[{slot(n - 2, m)}];")
    return lines


def _planar_terms(terms, p, outputs, inputs):
    """The terms that are not 0 for z = 0. outputs, inputs: whether o and b are entries of an expansion."""
    at = {i: k for k, i in enumerate(sm.planar_keep(p))}
    even = {i for i in sm.planar_keep(2*p + 1)}
    return tuple(np.array(v) for v in zip(*(
        (at[o] if outputs else o, c, a, at[b] if inputs else b) for o, c, a, b in zip(*(v.tolist() for v in terms))
        if a in even and (not outputs or o in at) and (not inputs or b in at))))


def _derivative(p, local, axis):
    """{(i, j): c}, where entry i of the derivative along x (axis 0) or z (axis 2) is the sum of c times entry j. As
    sh_derivative in the C output."""
    out = {}
    for n in range(p if local else p + 2):
        source = n + 1 if local else n - 1
        for m in range(n + 1):
            for slot in [sm.ire] + [sm.iim]*(m > 0):
                if axis == 2:
                    if m <= source:
                        out[slot(n, m), slot(source, m)] = 1.0 if local else -1.0
                elif m == 0:
                    if source >= 1:
                        out[slot(n, 0), slot(source, 1)] = -1.0
                else:
                    if m - 1 <= source and (m > 1 or slot is sm.ire):
                        out[slot(n, m), slot(source, m - 1)] = 0.5
                    if m + 1 <= source:
                        out[slot(n, m), slot(source, m + 1)] = -0.5
    return out


# The gradient of the field from the fields of the derivatives along x and z: component, derivative, component of
# its field, sign. The trace is 0.
_GRADIENT = ((4, 0, 1, 1), (5, 0, 2, 1), (6, 0, 3, 1), (7, 0, 1, -1), (7, 2, 3, -1), (8, 2, 2, 1), (9, 2, 3, 1))


def _evaluation_terms(p, kind, field, gradient):
    """The terms of L2P or M2P: output, factor, harmonic, entry of the expansion."""
    terms = [t for t in zip(*(v.tolist() for v in sm.terms_eval(p, kind))) if field or t[0] == 0]
    if gradient:
        local = kind == "L2P"
        degree, total = p - 1 if local else p + 1, {}
        fields = list(zip(*(v.tolist() for v in sm.terms_eval(degree, kind))))
        for axis in (0, 2):
            rows = {}
            for (i, j), c in _derivative(p, local, axis).items():
                rows.setdefault(i, []).append((j, c))
            for out, along, component, sign in _GRADIENT:
                if along != axis:
                    continue
                for o, c, a, b in fields:
                    if o == component:
                        for j, d in rows.get(b, ()):
                            total[out, a, j] = total.get((out, a, j), 0.0) + sign*c*d
        terms += [(o, c, a, b) for (o, a, b), c in total.items() if abs(c) > 1e-14]
    return tuple(np.array(v) for v in zip(*terms))


def _without_z(terms):
    """The terms of S2M without those of the z component of a dipole."""
    return tuple(v[terms[3] != 2] for v in terms)


def _planar_bodies(p, trunc, source_order, gradient):
    from .sh import _emit_terms

    degree = sm.degree_I_M2L(p, trunc)
    S2M = sm.terms_S2M(p, source_order)
    return {"S2Mxy": _planar_solid("R", p, False) + _emit_terms(
                _planar_terms(_without_z(S2M) if source_order else S2M, p, True, False), "M", "R", "S"),
            "M2Mxy": _planar_solid("R", p, False) + _emit_terms(
                _planar_terms(sm.terms_M2M(p), p, True, True), "Ms", "R", "M"),
            "M2Lxy": _planar_solid("I", degree, True) + _emit_terms(
                _planar_terms(sm.terms_M2L(p, trunc), p, True, True), "L", "I", "M"),
            "L2Lxy": _planar_solid("R", p, False) + _emit_terms(
                _planar_terms(sm.terms_L2L(p), p, True, True), "Ls", "R", "L"),
            "L2Pxy": _planar_solid("R", p, False) + _emit_terms(
                _planar_terms(_evaluation_terms(p, "L2P", True, gradient), p, False, True), "F", "R", "L"),
            "M2Pxy": _planar_solid("I", p + 1 + gradient, True) + _emit_terms(
                _planar_terms(_evaluation_terms(p, "M2P", True, gradient), p, False, True), "F", "I", "M")}


def _batch(source_order, field, in_plane, gradient):
    from .sh import _p2p_lines

    size = source_size(source_order, in_plane and "in-plane")
    lines, out = _p2p_lines(source_order, field, (lambda i: "S[u]") if size == 1 else (lambda i: f"S[{size}*u + {i}]"),
                            in_plane, gradient)
    body, sums = _Body(lines), [f"facc{i}" for i in range(len(out))]
    wrap = FortranStatementWriter(None)._wrap
    return "\n".join([
        "subroutine P2P_batch(tx, ty, tz, sx, sy, sz, S, ibeg, iend, F)", "  implicit none",
        "  real(wp), intent(in) :: tx, ty, tz", "  real(wp), intent(in) :: sx(*), sy(*), sz(*), S(*)",
        "  real(wp), intent(inout) :: F(*)", "  integer, intent(in) :: ibeg, iend", "  integer :: u",
        *_declare("real(wp)", ["x", "y", "z", *sums, *body.declared]), "",
        *(f"  {v} = 0.0d0" for v in sums), f"  !$omp simd reduction(+:{','.join(sums)})", "  do u = ibeg, iend",
        "    x = tx - sx(u)", "    y = ty - sy(u)", "    z = tz - sz(u)",
        *body.statements, *(wrap(f"{v} = {v} + {_expression(e)}".replace("+ -", "- ")) for v, e in zip(sums, out)),
        "  end do", *(f"  F({i + 1}) = F({i + 1}) + {v}" for i, v in enumerate(sums)), "end subroutine P2P_batch", ""])


def _dispatch(name, a, b, orders, scalars="xyz"):
    arguments = ", ".join([*scalars, a, b])
    return "\n".join([
        f"subroutine {name}({arguments}, order)", "  implicit none",
        *(_declare("real(wp), intent(in)", list(scalars)) if scalars else []),
        f"  real(wp), intent(in) :: {a}(*)", f"  real(wp), intent(inout) :: {b}(*)", "  integer, intent(in) :: order",
        "  select case (order)", *(f"  case ({p})\n    call {name}_{p}({arguments})" for p in orders),
        "  case default", f"    stop 'fmmgen: {name} called with an order that was not generated'", "  end select",
        f"end subroutine {name}", ""])


def write_sh_fortran(name, orders, out_dir, m2l, trunc, source_order, field, gradient, planar, half, near_kernel):
    """Write {name}.f90. half: whether the planar expansions leave out the entries that are 0. The other arguments are
    those of `sh.generate_sh_code`. Returns (path, names of the subroutines that are public)."""
    from .kernel import power_law
    from .sh import (_ARGS, _any_p2p, _emit_rot_apply, _emit_solid, _emit_terms, _p2p_lines, rot_size,
                     unrolled_function_bodies)

    in_plane = planar == "in-plane" and source_order > 0

    top, code, stems = max(orders), [], ["S2M", "M2M", "M2L", "L2L", "L2P", "M2P", "M2Lplain", "M2Lrot"]
    args = {**_ARGS, "M2L": ("M", "L"), "M2Lrot": ("M", "L")}
    for p in orders:
        bodies = unrolled_function_bodies(p, trunc, source_order, field)
        if in_plane:
            bodies[f"S2M_{p}"] = _emit_solid("R", p, False) + _emit_terms(
                _without_z(sm.terms_S2M(p, source_order)), "M", "R", "S")
        if gradient:
            bodies[f"L2P_{p}"] = _emit_solid("R", p, False) + _emit_terms(
                _evaluation_terms(p, "L2P", True, True), "F", "R", "L")
            bodies[f"M2P_{p}"] = _emit_solid("I", p + 2, True) + _emit_terms(
                _evaluation_terms(p, "M2P", True, True), "F", "I", "M")
        for function, lines in bodies.items():
            code.append(_subroutine(function, *args[function.rsplit("_", 1)[0]], lines))
        head = "real(wp), intent(in) :: x, y, z\n  "
        code.append(f"subroutine M2Lrot_setup_{p}(x, y, z, Dt)\n  implicit none\n  {head}"
                    f"real(wp), intent(inout) :: Dt(*)\n  call sh_rotations({p}, x, y, z, Dt)\n"
                    f"end subroutine M2Lrot_setup_{p}\n")
        # In C, D is a pointer to Dt[1].
        apply = [re.sub(r"\bD\[(\d+)\]", lambda m: f"Dt[{int(m[1]) + 1}]", line)
                 for line in _emit_rot_apply(p, trunc) if "*D = Dt" not in line]
        code.append(_subroutine(f"M2Lrot_apply_{p}", "Dt", "L", apply, "").replace("(Dt, L)", "(Dt, M, L)", 1).replace(
            "intent(in) :: Dt(*)", "intent(in) :: Dt(*), M(*)", 1))
        code.append(f"subroutine M2Lrot_{p}(x, y, z, M, L)\n  implicit none\n  {head}real(wp), intent(in) :: M(*)\n"
                    f"  real(wp), intent(inout) :: L(*)\n  real(wp) :: Dt({rot_size(p)})\n"
                    f"  call M2Lrot_setup_{p}(x, y, z, Dt)\n  call M2Lrot_apply_{p}(Dt, M, L)\n"
                    f"end subroutine M2Lrot_{p}\n")
        code.append(f"subroutine M2L_{p}(x, y, z, M, L)\n  implicit none\n  {head}real(wp), intent(in) :: M(*)\n"
                    f"  real(wp), intent(inout) :: L(*)\n"
                    f"  call {'M2Lrot' if m2l == 'rotation' else 'M2Lplain'}_{p}(x, y, z, M, L)\n"
                    f"end subroutine M2L_{p}\n")
        if planar:
            bodies = _planar_bodies(p, trunc, source_order, gradient) if half else {}
            for stem in stems[:6]:
                a, b = args[stem]
                if half:
                    code.append(_subroutine(f"{stem}xy_{p}", a, b, bodies[f"{stem}xy"]))
                else:
                    code.append(f"subroutine {stem}xy_{p}(x, y, z, {a}, {b})\n  implicit none\n  {head}"
                                f"real(wp), intent(in) :: {a}(*)\n  real(wp), intent(inout) :: {b}(*)\n"
                                f"  call {stem}_{p}(x, y, 0.0d0, {a}, {b})\nend subroutine {stem}xy_{p}\n")
    if near_kernel is None:
        lines, out = _p2p_lines(source_order, field, lambda i: f"S[{i}]", in_plane, gradient)
        code.append(_subroutine("P2P", "S", "F", lines + [f"F[{i}] += {e};" for i, e in enumerate(out)]))
        code.append(_batch(source_order, field, in_plane, gradient))
    suffixes = [""]*(near_kernel is not None) + ["xy"]*bool(planar)
    code += _any_p2p(near_kernel or power_law(1), "fortran", source_order, field, gradient, suffixes, in_plane, "")
    for stem in stems:
        code.append(_dispatch(stem, *args[stem], orders))
    code.append(_dispatch("M2Lrot_setup", "", "Dt", orders).replace(", , ", ", ").replace(
        "  real(wp), intent(in) :: (*)\n", ""))
    code.append(_dispatch("M2Lrot_apply", "Dt, M", "L", orders, "").replace(":: Dt, M(*)", ":: Dt(*), M(*)"))
    if planar:
        for stem in stems[:6]:
            code.append(_dispatch(f"{stem}xy", *args[stem], orders))

    def sizes(label, values):
        return f"  integer, parameter, public :: FMMGEN_{label}(0:{top}) = (/ {', '.join(map(str, values))} /)"

    def flag(label, on):
        return f"  logical, parameter, public :: FMMGEN_{label} = {'.true.' if on else '.false.'}"

    full = [(p + 1)**2 for p in range(top + 1)]
    small = [sm.planar_size(p) for p in range(top + 1)] if half else full
    public = stems + ["M2Lrot_setup", "M2Lrot_apply", "P2P", "P2P_batch"] + (
        [f"{s}xy" for s in stems[:6]] + ["P2Pxy", "P2P_batchxy"] if planar else [])
    head = [f"module {name}", "  implicit none", "  private", "  integer, parameter, public :: wp = kind(1.0d0)",
            *(f"  integer, parameter, public :: FMMGEN_{label} = {value}" for label, value in (
                ("MINORDER", min(orders)), ("MAXORDER", top + 1), ("SOURCEORDER", source_order),
                ("SOURCESIZE", source_size(source_order, planar)),
                ("OUTPUTSIZE", output_size(3, True, field, gradient)))),
            flag("SPHERICAL", True), flag("COMPRESSED", False), flag("PLANAR", bool(planar)),
            sizes("MULTIPOLESIZE", full), sizes("LOCALSIZE", full),
            sizes("ROTSIZE", [rot_size(p) for p in range(top + 1)])]
    if planar:
        head += [sizes("PLANAR_MULTIPOLESIZE", small), sizes("PLANAR_LOCALSIZE", small)]
    head += [_rotation_tables(top), *(f"  public :: {', '.join(public[i:i + 8])}" for i in range(0, len(public), 8)),
             "contains", _ROTATION]
    path = os.path.join(out_dir, f"{name}.f90")
    with open(path, "w") as fh:
        fh.write("\n".join(head) + "\n" + "\n".join(code) + f"\nend module {name}\n")
    return path, public
