# Successive tunnelling and incompleteness in long-range three-body scattering

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au) · December 27, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Symbolic checks](verify.py) · [Citation metadata](CITATION.cff)

## Result

The paper gives negative answers to both questions in [Yafaev’s Problem 9, p. 94](https://ems.press/content/book-chapter-files/27223#page=8). For every particle dimension $d\geq 1$ and $0<\mu<\sqrt{3}-1$, two smooth even pair interactions suffice. The slowest decay order is exactly $\mu$.

Two particles separate on a scale $t^{1/\tau}$ with $1/2<1/\tau<1$, while the third recedes linearly. The pair escapes every fixed radius and has zero limiting relative velocity. These states are orthogonal to both bound-pair channels and complete breakup. For the comparison phases constructed in Section 11, all conventional channel wave operators exist. For each time direction, their ranges miss a reducing absolutely continuous subspace with nonzero spectral projection in every open positive energy interval.

Section 12 proves a separate conditional convergence theorem for a driven pair equation. The autonomous problem at $\mu=\sqrt{3}-1$ remains open here.

## Reading guide

| Sections | Main step |
| --- | --- |
| 1–2 | Channel spaces, the two decay orders and the choice of time scales |
| 3–5 | Transmission through a barrier, tuning of the wells and matching of both Cauchy data |
| 6–7 | The avoided crossing, transverse confinement and control of the omitted links |
| 8–10 | Construction of an autonomous state, channel orthogonality and the spectral subspace |
| 11 | Threshold perturbations, eigenfunction moments and modified comparison dynamics |
| 12 | Critical scale identity and convergence under assumptions (B)–(D) |

## Reproduce the checks

Run from this directory with Python 3 and SymPy. The script uses exact arithmetic and needs no data files.

```sh
python3 verify.py
```

A successful run exits with status 0 and reports **127 checks**. The script raises an exception if any predicate fails.

| Checks | Count | Scope |
| --- | ---: | --- |
| Interval signs and scale identities | 66 | Coefficient signs over the open equal-order interval, critical cutoff inequalities and scale relations |
| Error exponents | 9 | Selected powers of the stage errors in units of $\kappa$ |
| ODE algebra and matching | 11 | Liouville transformation, energy derivative, edge orientations and coupling terms |
| Transport | 9 | Oscillator identities, cancellation in (26), dilation, masses and tilt |
| Two orders | 25 | Rational parameterization and signs for Proposition 2 |
| Endpoint | 3 | Weighted summation powers and a factorization for Young’s inequality |
| Comparison dynamics | 4 | Local virial expression in two dimensions, weight monotonicity and phase exponents |

The script checks algebra from the proof. It takes the error estimates as inputs. The ODE bounds, operator domains, limits, and scattering and spectral assertions rely on the written arguments.

## Build the paper

The bibliography is included in the source. With Tectonic installed, run

```sh
tectonic -X compile main.tex
```

## Citation

Peiwei Wu and Qian Peng, *Successive tunnelling and incompleteness in long-range three-body scattering*, manuscript, December 27, 2026. The companion software is identified in [CITATION.cff](CITATION.cff).
