"""Write ../formulas/formulas.tex from the CSV files in ../data.

    python make_formulas.py
    latexmk -pdf -cd ../formulas/formulas.tex      (or -xelatex)

Every expression is read from the data. This script holds only the title, the
headings, and the notation of the paper.
"""

import ast
import csv
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WORDS = {2: "two", 3: "three"}

HEAD = r"""\documentclass[10pt]{article}
\usepackage[T1]{fontenc}
\usepackage{lmodern,amsmath,amssymb,bm,multicol}
\usepackage[a4paper,margin=17mm]{geometry}
\usepackage[colorlinks=true,allcolors=blue]{hyperref}
\hypersetup{pdftitle={Analytic expressions through fourth order}}
\ifdefined\pdftrailerid\pdfinfoomitdate=1\pdftrailerid{}\pdfsuppressptexinfo=-1\fi % the same PDF after every run
\newcommand{\entry}[2]{{\raggedright\hangindent=1.2em\hangafter=1$#1=#2$\par}}
\newcommand{\tr}{\operatorname{tr}}
\newcommand{\erfc}{\operatorname{erfc}}
\newcommand{\T}{^{\mathsf T}}
\setlength{\parindent}{0pt}\setlength{\parskip}{2.5pt}\setlength{\columnsep}{6mm}
\setlength{\emergencystretch}{3em}\binoppenalty=0\relpenalty=500\raggedbottom\allowdisplaybreaks
\setcounter{tocdepth}{2}\premulticols=90pt\multicolsep=4pt plus 2pt
\begin{document}
\begin{center}
{\Large\bfseries Analytic expressions through fourth order}\\[5pt]
Data for ``Higher-order one-point geometric statistics of non-Gaussian cosmological fields:\\
Critical points, Minkowski functionals, stiff ridge and valley''\\[5pt]
Yingqiu He and Takahiko Matsubara
\end{center}
The script \texttt{derivation/make\_formulas.py} writes this document from the files in the folder \texttt{data}.
The notation is that of the paper. The mean of an observable $\mathcal O$ is
\begin{equation*}
 \bar{\mathcal O}(\nu)=\sum_{r=0}^{4}\sigma_0^r\sum_{\bm\mu}c^{[r]}_{\bm\mu}\,G^{\mathcal O}_{\bm\mu}(\nu)+O(\sigma_0^5),\qquad
 G^{\mathcal O}_{\bm\mu}(\nu)=\mathcal U^{\mathcal O}_{k,\ell}\int\mathrm dx\,\mathcal N(\nu,x)\,H_{ij}(\nu,x)\,f^{\mathcal O}_{lmgh}(x),
\end{equation*}
with $\bm\mu=(i,j,k,l,m,g,h)$ and $\ell=2(g+h)$. In two dimensions $m=h=0$. For $V_0$ the height is integrated over $\alpha\ge\nu$.
\tableofcontents
"""

CUMULANTS = r"""\section{Generalized cumulants}
With $H=\nabla\nabla f$, $\tau_k=\tr H^k$, and $\omega_k=(\nabla f)\T H^k\,\nabla f$, the cumulants $S^{(s)}_a$, $K^{(s)}_a$,
$L^{(s)}_a$, $M^{(s)}_a$ for $p=3,4,5,6$ are the connected averages of the following monomials, divided by
$\sigma_0^{2p-2-2s}\sigma_1^{2s}$. The index $a$ is omitted for $s=0$."""

REDUCTIONS = r"""Statistical homogeneity, and in two dimensions the Cayley--Hamilton identity, make some of them dependent.
The coefficients in Sec.~\ref{sec:unified} contain only the independent ones."""

RADIAL = r"""\section{Gradient radial factors}
The factors $\mathcal U_{k,\ell}$ are listed for the indices that occur through fourth order."""

ANGULAR = r"""\section{Angular polynomials and norms}
We list $\mathcal A_{mgh}(u,J_2,J_3,q_1,Q_2)$ and $N_{mgh}=\langle\mathcal A_{mgh}^2\rangle_{\rm G}$."""

KERNELS = r"""\section{Shape kernels}
The kernels $f_{lmgh}(x)$ are given separately for $x\ge0$ and $x<0$ where the two forms differ.
Kernels and branches not listed vanish. In three dimensions we use"""

UNIFIED = r"""\section{Unified formula}\label{sec:unified}
Each line gives $c^{[r]}_{\bm\mu}$, the coefficient of $\sigma_0^rG_{\bm\mu}$. The coefficients are common to all observables.
Coefficients not listed vanish."""


def rows(name):
    with open(ROOT / "data" / f"{name}.csv", newline="") as file:
        return list(csv.DictReader(file))


# LaTeX of numbers and sums

def power(symbol, n):
    if n == 0:
        return ""
    if n == 1:
        return symbol
    if symbol[0] in "SKLM":
        symbol = f"({symbol})"
    return f"{symbol}^{n}" if n < 10 else f"{symbol}^{{{n}}}"


def signed_sum(terms):
    """[(rational number, symbol), ...] as a sum."""
    text = ""
    for number, symbol in terms:
        sign = "-" if number < 0 else "+" if text else ""
        number = abs(number)
        if number.denominator > 1:
            value = rf"\frac{{{number.numerator}}}{{{number.denominator}}}"
        else:
            value = "" if number == 1 and symbol else str(number)
        text += sign + value + symbol
    return text


def factored(terms, before="", after=""):
    """The same sum times the two factors, with the common rational number in front."""
    if len(terms) == 1:
        return signed_sum([(terms[0][0], before + terms[0][1] + after)])
    common = Fraction(math.gcd(*(c.numerator for c, _ in terms)), math.lcm(*(c.denominator for c, _ in terms)))
    if terms[0][0] < 0:
        common = -common
    inner = signed_sum([(c / common, symbol) for c, symbol in terms])
    if abs(common) == 1 and not before:
        front = "" if common == 1 else "-"
    else:
        front = signed_sum([(common, before)])
    return inner if not front + after else rf"{front}\big({inner}\big){after}"


# LaTeX of the names in the CSV files

def cumulant(name):
    family, s, a = name.split("_")
    index = "" if s == "0" else f"_{{{a}}}" if len(a) > 1 else f"_{a}"
    return f"{family}^{{({s})}}{index}"


def observable(name):
    return {"V": "V", "r": r"\rho", "L": r"\mathcal L"}[name[0]] + f"_{name[-1]}"


def function(text):
    """A function of shape_kernels.csv, for example exp(-5*x^2/2)/sqrt(10*pi)."""

    def convert(node, inline):
        if isinstance(node, ast.Constant):
            return str(node.value)
        if isinstance(node, ast.Name):
            return {"pi": r"\pi", "x": "x", "absolute": "|x|"}[node.id]
        if isinstance(node, ast.UnaryOp):
            return "-" + convert(node.operand, inline)
        if isinstance(node, ast.Call):
            argument = convert(node.args[0], True)
            return {"sqrt": rf"\sqrt{{{argument}}}", "exp": f"e^{{{argument}}}", "erfc": rf"\erfc({argument})"}[node.func.id]
        left, right = convert(node.left, inline), convert(node.right, inline)
        if isinstance(node.op, ast.Pow):
            return f"{left}^{right}"
        if isinstance(node.op, ast.Div):
            return f"{left}/{right}" if inline else rf"\frac{{{left}}}{{{right}}}"
        return left + (r"\," if left[-1] == "}" else "") + right

    return convert(ast.parse(text.replace("^", "**").replace("|x|", "absolute"), mode="eval").body, False)


def entry(name, value):
    return rf"\entry{{{name}}}{{{value}}}"


def columns(heading, lines, number=2):
    return [rf"\begin{{multicols}}{{{number}}}[{heading}]\small", *lines, r"\end{multicols}"]


# Sections

def cumulant_section():
    symbols = {"f": "f", "tau1": r"{\tau_1}", "tau2": r"{\tau_2}", "tau3": r"{\tau_3}",
               "omega0": r"{\omega_0}", "omega1": r"{\omega_1}", "omega2": r"{\omega_2}"}
    lines = [entry(cumulant(row["name"]), r"\langle " + "".join(power(symbol, int(row[name])) for name, symbol in symbols.items())
                   + r"\rangle_{\rm c}") for row in rows("cumulants")]
    text = [CUMULANTS, *columns("", lines, 4), REDUCTIONS]
    table = defaultdict(list)
    for row in rows("cumulant_reductions"):
        table[int(row["d"]), row["dependent"]].append((Fraction(row["coefficient"]), cumulant(row["independent"])))
    for d in (2, 3):
        text += columns(rf"\subsection{{Reductions in {WORDS[d]} dimensions}}",
                        [entry(cumulant(name), signed_sum(terms)) for (dim, name), terms in table.items() if dim == d])
    return text


def radial_section():
    def number(row):
        """coefficient * sqrt(sqrt) * pi^pi_power as one fraction"""
        c, root, n = Fraction(row["coefficient"]), int(row["sqrt"]), Fraction(row["pi_power"])
        pi = r"\sqrt{\pi}" if abs(n) == Fraction(1, 2) else r"\pi" if abs(n) == 1 else rf"\pi^{{{abs(n)}}}"
        top = (rf"\sqrt{{{root}}}" if root > 1 else "") + (pi if n > 0 else "")
        top = (str(abs(c.numerator)) if abs(c.numerator) > 1 or not top else "") + top
        bottom = (str(c.denominator) if c.denominator > 1 else "") + (pi if n < 0 else "")
        return ("-" if c < 0 else "") + (rf"\frac{{{top}}}{{{bottom}}}" if bottom else top)

    tables, moments = defaultdict(list), {}
    for row in rows("radial_factors"):
        key = row["observable"], int(row["d"])
        tables[key].append(entry(rf"\mathcal U_{{{row['k']},{row['ell']}}}", number(row)))
        moments.setdefault(key, set()).add(tuple(int(row[f"sigma{n}_power"]) for n in range(3)))
    groups = defaultdict(list)  # observables with equal factors
    for key, lines in tables.items():
        (powers,) = moments[key]
        groups[powers, tuple(lines)].append(key)
    text = [RADIAL]
    for (powers, lines), keys in groups.items():
        above = "".join(power(rf"\sigma_{n}", p) for n, p in enumerate(powers) if p > 0)
        below = "".join(power(rf"\sigma_{n}", -p) for n, p in enumerate(powers) if p < 0)
        unit = rf" in units of ${above}/{below}$" if above and below.count("sigma") == 1 else rf" in units of ${above}/({below})$" if above else ""
        names = "=".join(rf"\mathcal U^{{({observable(name)},{d})}}_{{k,\ell}}" for name, d in keys)
        text += columns(rf"\smallskip${names}${unit}:", lines, 5)
    return text


def angular_section():
    symbols = {"u": "u", "J2": "{J_2}", "J3": "{J_3}", "q1": "{q_1}", "Q2": "{Q_2}"}
    table = defaultdict(list)
    for row in rows("angular_polynomials"):
        table[int(row["d"]), row["m"] + row["g"] + row["h"], Fraction(row["norm"])].append(
            (Fraction(row["coefficient"]), "".join(power(symbol, int(row[name])) for name, symbol in symbols.items())))
    text = [ANGULAR]
    for d in (2, 3):
        text.append(rf"\subsection{{{WORDS[d].capitalize()} dimensions}}")
        text += [entry(rf"\mathcal A_{{{mode}}}", signed_sum(terms) + rf",\quad N_{{{mode}}}={signed_sum([(norm, '')])}")
                 for (dim, mode, norm), terms in table.items() if dim == d]
    return text


def kernel_section():
    table = defaultdict(lambda: {"+": defaultdict(list), "-": defaultdict(list)})
    for row in rows("shape_kernels"):
        table[row["observable"], int(row["d"]), "".join(row[index] for index in "lmgh")][row["x_sign"]][row["function"]].append(
            (Fraction(row["coefficient"]), power("x", int(row["x_power"]))))
    # In three dimensions the functions are numbered in the order of their appearance.
    names = {d: list(dict.fromkeys(name for (_, dim, _), kernel in table.items() if dim == d
                                   for side in "+-" for name in kernel[side] if name != "1")) for d in (2, 3)}
    symbols = {(2, name): function(name) for name in names[2]} | {(3, name): f"w_{n}" for n, name in enumerate(names[3], 1)}
    text = [KERNELS, r"\begin{gather*}", r",\\".join(
        r",\quad ".join(f"{symbols[3, name]}={function(name)}" for name in names[3][n: n + 3]) for n in range(0, len(names[3]), 3)),
        r".\end{gather*}"]

    def lines(name, d, prefix="f"):
        result = []
        for (o, dim, sector), kernel in table.items():
            if (o, dim) != (name, d):
                continue
            for side, mark in ((("+", ""),) if kernel["+"] == kernel["-"] else (("+", r"\big|_{x\ge0}"), ("-", r"\big|_{x<0}"))):
                parts = [signed_sum(terms) if key == "1" else factored(terms, after=symbols[d, key]) for key, terms in kernel[side].items()]
                if parts:
                    result.append(entry(f"{prefix}_{{{sector}}}{mark}", "".join(p if n == 0 or p[0] == "-" else "+" + p for n, p in enumerate(parts))))
        return result

    observables = list(dict.fromkeys(key[:2] for key in table))
    minkowski = [line for name, d in observables if name[0] == "V" for line in lines(name, d, rf"f^{{({observable(name)},{d})}}")]
    text += columns(r"\subsection{Minkowski functionals}", minkowski)
    for name, d in observables:
        if name[0] != "V":
            text += columns(rf"\subsection{{$f^{{({observable(name)},{d})}}_{{lmgh}}$}}", lines(name, d))
    return text


def unified_section():
    text = [UNIFIED]
    for d in (2, 3):
        table = defaultdict(lambda: defaultdict(list))
        families = defaultdict(set)
        for row in rows(f"coefficients_{d}d"):
            key = int(row["order"]), int(row["n"])
            mu = tuple(int(row[index]) for index in "ijklmgh")
            factors = [] if row["cumulants"] == "1" else [factor.partition("^") for factor in row["cumulants"].split("*")]
            symbol = "".join(power(cumulant(name), int(n or 1)) for name, _, n in factors)
            families[key].add("".join(name[0] * int(n or 1) for name, _, n in factors))
            table[key][mu, int(row["gamma_power"])].append((Fraction(row["coefficient"]), symbol))
        previous = None
        for (order, n), coefficients in table.items():
            heading = rf"\subsection{{{WORDS[d].capitalize()} dimensions, order {order}}}" if order != previous else ""
            products = r"$ and $".join(sorted(families[order, n], key=lambda name: ["SKLM".index(letter) for letter in name]))
            heading += rf"\subsubsection*{{$n={n}$" + (rf", terms in ${products}$" if products else "") + "}"
            previous = order
            text += columns(heading, [entry(
                rf"c^{{[{order}]}}_{{{(',' if max(mu) > 9 else '').join(map(str, mu))}}}", factored(terms, before=power(r"{\gamma}", gamma)))
                for (mu, gamma), terms in coefficients.items()])
    return text


def main():
    text = [HEAD, *cumulant_section(), *radial_section(), *angular_section(), *kernel_section(), *unified_section(), r"\end{document}"]
    output = ROOT / "formulas" / "formulas.tex"
    output.parent.mkdir(exist_ok=True)
    output.write_text("\n".join(text) + "\n")
    print(f"{output.name}: {output.stat().st_size} bytes")


if __name__ == "__main__":
    main()
