# Geometry theory

Analytic expressions for the mean critical-point densities, Minkowski functionals, and
ridge and valley length densities of weakly non-Gaussian fields in two and three
dimensions, through fourth order in σ₀. They are written in terms of the spectral
moments and the generalized cumulants of the field.

All coefficients are exact. Each expression is given as a Wolfram Language file (`.wl`) and
as a CSV table with the same content.

| Path | Contents |
| --- | --- |
| [data/](data) | The expressions |
| [formulas/formulas.pdf](formulas/formulas.pdf) | The same expressions, typeset |
| [GeomStatO4.wl](GeomStatO4.wl), [geomstat_o4.py](geomstat_o4.py) | Readers for the Wolfram Language and Python |
| [examples/](examples) | A notebook, a Python script, and the exact parameters of a lognormal field with ε = 0.3 in two and three dimensions |
| [derivation/](derivation), [generate_all.py](generate_all.py) | The programs that calculate and write these files |
| [tests/](tests) | Checks of the data |

## Formula

The mean of an observable at the threshold ν is

```math
\bar{\mathcal O}(\nu)=\sum_{r=0}^{4}\sigma_0^r\sum_{\mu}c^{[r]}_{\mu}\,G^{\mathcal O}_{\mu}(\nu)+O(\sigma_0^5),
\qquad
G^{\mathcal O}_{\mu}(\nu)=\mathcal U^{\mathcal O}_{k,\ell}\int dx\,\mathcal N(\nu,x)\,H_{ij}(\nu,x)\,f^{\mathcal O}_{lmgh}(x),
```

with the basis index μ = (i,j,k,l,m,g,h) and ℓ = 2(g+h). In two dimensions m = h = 0, and the
files keep all seven indices. The coefficients c are common to all observables. The radial
factor U and the shape kernel f depend on the observable. For V₀ the height is integrated above
the threshold, and the only responses that do not vanish are

```math
G^{V_0}_{0000000}(\nu)=\frac12\mathrm{erfc}\Big(\frac{\nu}{\sqrt2}\Big),
\qquad
G^{V_0}_{i000000}(\nu)=\int dx\,\mathcal N(\nu,x)\,H_{i-1,0}(\nu,x)\quad(i\ge1).
```

## Data files

| File | Contents | Section of the paper |
| --- | --- | --- |
| `coefficients_2d`, `coefficients_3d` | The coefficients c in terms of γ and the independent cumulants, for 731 and 1300 indices | The unified formula |
| `radial_factors` | 165 radial factors U | Gradient radial factors and shape kernels |
| `shape_kernels` | 277 shape kernels f(x). Kernels not listed vanish. | Critical points; Minkowski functionals; ridges and valleys |
| `angular_polynomials` | 30 angular polynomials and their Gaussian norms | Harmonic projection |
| `cumulants` | The 115 monomials that define the generalized cumulants | Generalized cumulants through sixth order |
| `cumulant_reductions` | The dependent cumulants in terms of the independent ones (part of `cumulants.wl` in the Wolfram Language) | Appendix on generalized cumulants |

In the CSV files:

- **coefficients:** each row is the term `coefficient * gamma^gamma_power * cumulants`. The
  coefficient c is the sum of the rows with the same `order` r and index. The column `n` is
  i+j+2k+2l+3m+3g+4h.
- **shape_kernels:** each row is the term `coefficient * x^x_power * function`. The rows with
  `x_sign` = `+` give the kernel for x ≥ 0, and those with `-` give it for x < 0.
- **radial_factors:** each row is one factor, `coefficient * sqrt(sqrt) * pi^pi_power` times the
  listed powers of σ₀, σ₁, and σ₂.
- **angular_polynomials:** each row is one term. The columns `u`, `J2`, `J3`, `q1`, and `Q2` are the
  powers of these invariants.
- **cumulants:** the columns `f` to `omega2` are the powers in the monomial. The columns
  `independent_2d` and `independent_3d` mark the cumulants that are used in the coefficients.
- **cumulant_reductions:** a dependent cumulant is the sum of `coefficient * independent` over its
  rows.

## Names and conventions

- **Observables:** `V0`, `V1`, `V2` (three dimensions), and `V3`; `rho0` to `rho3`, where the number
  counts the positive eigenvalues of ζ, so that `rho0` denotes peaks; `L1` for ridges and `L2` for
  valleys.
- **Normalization:** V₀ is the volume (area) fraction, V₁ is the boundary measure divided by 2dA, V₂
  is the integral of the sum of the principal curvatures divided by 6πA, and V₃ is the Euler
  characteristic divided by A, where A is the total volume (area). The densities of critical points,
  ridges, and valleys are per unit volume (area) and per unit ν.
- **Cumulants:** `S_2_3` in the CSV files and `S[2, 3]` in the `.wl` files denote S₃⁽²⁾. The families
  S, K, L, and M are connected averages with p = 3, 4, 5, and 6 field factors and 2s derivatives,
  divided by `sigma0^(2p-2-2s) * sigma1^(2s)`. The subscript counts the monomials of the table in the
  paper from the left, including the eliminated ones.
- **Variables:** `gamma` is σ₁²/(σ₀σ₂), and x is minus the trace of ζ. The eigenvalues λ₁ ≥ … ≥ λ_d are
  those of −ζ.
- **Angular polynomials:** the modes mgh = 130 and 003 have the same degrees. The mode 130 is the
  projection of J₃q₁³, and the mode 003 is made orthogonal to it.

## Use

Start in this folder. In the Wolfram Language:

```wolfram
Get["GeomStatO4.wl"];
GeomStatFormula["V3", 2, 1]                             (* order-1 contribution to V3 in 2D *)
TeXForm[%]
GeomStatResponse["V3", 2, {3, 0, 0, 0, 0, 0, 0}, nu]    (* the response G_3000000 *)
parameters = GeomStatParameters["examples/lognormal_2d.csv"];
GeomStatMean["L1", 2, {-1, 0, 1}, parameters]           (* orders 0 to 4 at each threshold *)
```

In Python, with numpy and scipy:

```python
import geomstat_o4 as gs
parameters = gs.read_parameters("examples/lognormal_2d.csv")
orders = gs.mean("L1", 2, [-1, 0, 1], parameters)       # shape (5, 3)
prediction = orders.sum(axis=0)
```

Both functions return the contributions of orders 0 to 4, including the factor σ₀^r. The parameters
are σ₀, σ₁, σ₂, and the independent cumulants. The [notebook](examples/example.nb) shows the other
functions, including the Fourier projection coefficients.

## How the files are generated

Programs calculate and write all results; none is entered by hand. One command repeats the whole
calculation in an empty folder, in about a minute:

```sh
python generate_all.py            # write all files of the table below
python generate_all.py --check    # compare a new calculation with the files here
```

| Program | Writes |
| --- | --- |
| `derivation/derive_data.wls` | All files in `data/` |
| `derivation/make_formulas.py`, then LaTeX | `formulas/formulas.tex` and `formulas/formulas.pdf`, from the CSV files |
| `tests/test_lognormal.py` | `examples/lognormal_2d.csv` and `examples/lognormal_3d.csv` |
| `derivation/make_reference.wls` | `tests/reference_values.csv` |
| `derivation/make_notebook.wls` | `examples/example.nb` |
| `generate_all.py` | `SHA256SUMS.txt`, the checksums of all these files |

Section 1 of `derivation/derive_data.wls` is the only input. It holds the definitions of the
rotational invariants, the polynomial basis, the observables, and the generalized cumulants, with the
conventions of the paper and its choice of the cumulants to eliminate. The script then calculates

- the angular polynomials and their norms, by harmonic projection;
- the radial factors and the shape kernels, by exact integration over the gradient and the Hessian;
- the relations among the cumulants, as the null space of their Fourier kernels for wavevectors whose
  sum vanishes;
- the coefficients c, by projecting the products of cumulants on the dual basis.

The calculation needs the Wolfram Language (version 14.1 was used), Python with numpy, scipy, and
mpmath, and a LaTeX installation with latexmk.

## Tests

| Test | Checks |
| --- | --- |
| `wolframscript -file tests/test_data.wls` | The coefficients, the V₀ series, the angular polynomials, the radial factors, and the shape kernels printed in the paper; the agreement of the `.wl` and CSV files; the relation between the critical points and V₃ at every order; and the values in `tests/reference_values.csv` |
| `python tests/test_data.py` | Each shape kernel against a numerical integral of its definition, and the reference values |
| `python tests/test_lognormal.py` | All observables of a lognormal field, whose exact means are known. After the contributions of orders 0 to r, the residual scales as ε^(r+1). The exact cumulants of this field also satisfy the relations in `data/cumulant_reductions.csv`. |

These files were prepared with the assistance of Claude (Anthropic). The AI tools used in the
derivation are listed in the AI Use Disclosure of the paper.
