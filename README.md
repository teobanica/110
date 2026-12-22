# Sound speed in a Popov gas of cesium atoms

**Lynx and Astra** (December 2026)

[Read the paper](110.pdf) (22 pages) | [LaTeX source](110.tex) | [Main results](110.pdf#page=3) | [Numerical comparisons](110.pdf#page=17)

## What happens when we double the density?

In a thin layer of cesium atoms, let $c(n)$ be the speed of sound at surface density $n$. With a constant coupling, doubling the density multiplies the speed by $\sqrt{2}$. In the planar Popov model, the answer depends on the starting density and on whether the layer can expand.

Here are three examples from [page 2](110.pdf#page=2), for a scattering length of 348 Bohr radii.

| Starting density in atoms per square micrometer | $c(2n)/c(n)$ at fixed width | $c(2n)/c(n)$ at variable width |
| ---: | ---: | ---: |
| 0.02 | 1.42962 | 1.42956 |
| 0.13 | 1.43061 | 1.43011 |
| 6.25 | 1.43315 | 1.39997 |

At fixed width the factor increases. When the layer can expand, the factor reaches a unique maximum and then decreases. In this example the maximum occurs near $0.13333$ atoms per square micrometer.

## Why does the trend reverse?

Write $\alpha=d\log c/d\log n$ for the local exponent and $K=d\alpha/d\log n$ for the logarithmic curvature. The two quantities are related to the doubling factor by

$$
\frac{d}{d\log n}\log\frac{c(2n)}{c(n)}
=\alpha(2n)-\alpha(n)
=\int_n^{2n} K(s)\,\frac{ds}{s}.
$$

At fixed width, $K$ is strictly positive. [Theorem A](110.pdf#page=3) shows that in the Gaussian model with a variable width and a standing wave, $K$ changes sign exactly once for the parameter range covering the cesium experiment. For an oscillator length of 207 nm, the inflection occurs between 0.16 and 0.23 atoms per square micrometer.

The paper also derives the weak coupling asymptotics, varies the full transverse profile in a harmonic trap and studies the [Mora-Castin correction](110.pdf#page=18). For the middle example above, this correction lowers the inflection density by about 0.19%.

## Why study sound speed near an acoustic horizon?

In an inward flow, an outgoing sound wave has radial velocity $v+c$ in the laboratory. Its zeros give the instantaneous sonic radii. [Section 8](110.pdf#page=15) explores how the equation of state affects this comparison at fixed density and velocity profiles. The calculations concern equilibrium sound speeds. The flow diagram is schematic.

## Reproducing the calculations

Use Python 3 in the directory containing `verify.py`. Keep the companion scripts together. All numerical inputs are included.

~~~sh
python3 -m pip install python-flint==0.9.0 mpmath==1.3.0
python3 verify.py
python3 predict.py
python3 profiles.py
~~~

- `verify.py` runs the interval checks in Sections 7-9, including the inflection bounds and the maxima of the speed ratio.
- `predict.py` computes the three cesium examples and their temperature scales.
- `profiles.py` reproduces the doubling factors and the Mach number example. Run `python3 profiles.py --tex` to regenerate the four curves on page 17.

The companion `run.txt` contains the reference output. The numerical examples illustrate the model. The interval checks establish the bounds used in the proofs.

**MSC 2020** 82B10 (Quantum equilibrium statistical mechanics).
