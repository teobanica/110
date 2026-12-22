# Sound speed in a Popov gas of cesium atoms

These scripts accompany the introduction and Sections 7-9 of the paper. They test a zero-temperature variational equation of state. The Gaussian transverse profile and the replacement of the oscillator length by the variable width in the logarithm are model assumptions. All bounds concern the model. The experiments supply input scales. These scripts do not analyze experimental data or calculate spontaneous radiation.

## Reproducing the calculation

Extract the archive and open the directory containing verify.py. Keep all the Python files together. Run these commands in that directory using Python 3.

    python3 -m pip install python-flint==0.9.0 mpmath==1.3.0
    python3 verify.py
    python3 predict.py
    python3 profiles.py

The verification program uses Arb at 80-bit precision for Sections 7 and 8 and at 96-bit precision for Section 9. Unresolved cells raise an exception. The prediction program independently differentiates parametrized physical quantities at high precision to illustrate three cases. Its numbers are approximate. See run.txt for sample output.

## Popov model and normalization

Let $w$ be the Gaussian width in units of the oscillator length $l_z$ and $x=4\pi l_z^2 n$, where $n$ is the areal density. Write $u$ for the planar chemical potential in units of $\hbar\omega_z$. Use the following model, with $L>1$.

$$
G(w)=\frac{w^{-2}+(1-e^{-\delta w^2})/\delta}{4},\qquad
L=Aw+\log\frac{b}{w^2u},\qquad x=uL.
$$

$$
E(x,w)=xG(w)+xu-\frac{u^2}{2}(L+1/2).
$$

Here $A=\sqrt{2\pi}\,l_z/a_s$ and $\delta=(\pi l_z/D)^2$ for a lattice of period $D$. The energy per area is measured in units of $\hbar\omega_z/(4\pi l_z^2)$. We allow all parameters in

$$
26\le A\le31,\quad 0.046\le\delta\le0.048,\quad .10\le b\le.12.
$$

Along the branch of local minima emerging from the first minimum of $G$, up to loss of positive compressibility, put $c^2=x\,d(G+u)/dx$. Then $K=d^2\log c/d(\log x)^2$ changes sign exactly once, from positive to negative. The zero satisfies $0.087<x<0.120$ and $0.0024<u<0.0042$. With $l_z=0.207$ micrometres this is between 0.16 and 0.23 atoms per square micrometre.

## Reduction to one parameter

At fixed width $E_x=G+u$. Stationarity is $E_w/x=G'-(A-2/w)u/(2L)=0$. Thus for $w$ above the first minimum with $G'>0$ put

$$
R=\frac{2G'}{A-2/w},\qquad L+\log L=Aw+\log\frac{b}{w^2R},\qquad u=RL,\quad x=RL^2.
$$

There is a unique positive $L$. Introduce
$y=\delta w^2$, $v=e^y/w^4$, $d=1-v$, $s=1/(Aw)$, $p=Aw/L$, $r=sp$, $q=p-2r$. Then
$$
d=bv(1-2s)p\exp((1-1/p)/s).
$$
Since $w\ge1$ and $v=\delta^2 e^y/y^2>0.0038$, this rules out $p\ge1.5$ by direct substitution. In particular $L>1$. With $\Delta=d w\partial_w$ along the curve set
$$
j=\Delta\log R=4-2y-3d-2sd/(1-2s),\quad
J=j(1-r)+2dq,\quad N=j+dq(3+r)/2.
$$

Differentiating $L+\log L$ gives $\Delta\log L=(dq-rj)/(1+r)$, hence $W=\Delta\log x=J/(1+r)$ and $c^2=uN/J$. Since $E_w/x$ is strictly decreasing in $x$ at fixed $w$, a positive width Hessian is equivalent to $J>0$. Stability therefore requires $J,N>0$. For $y\ge2$ we have $j\le-3d$ and $N<0$. For $y<2$ the variable $d$ increases from zero to a value above 0.02. On this interval $1<w<7$.

## Verifying the signs

**body.py** uses H and Z for the paper's $\Psi$ and $\Theta$. It treats $d\ge0.02$, $y<2$. The exponential identity rules out $p\le1/2$. Starting with $[1/2,3/2]$, five substitutions in
$p=1/(1+s\log(bv(1-2s)p/d))$ enclose every solution. No convergence assumption is needed. Each accepted width interval either misses the region, has $N<0$, or satisfies $J>0$, $\Delta N<0$ and $2W^2(NJ)^2 K<0$. The last expression is evaluated after clearing denominators using $2\log c=\log x-\log L+\log N-\log J$. Its numerator extends to $N=0$. Every zero of $N$ is therefore a downward crossing, and the first stable branch ends at its unique zero. In particular the curvature is negative at $d=0.02$.

**low.py** treats $0<d\le0.02$, $y<2$. Since $y^2e^{-y}=\delta^2/v$ is increasing up to 2, this gives $0.046\le y\le0.055$ and $0.030\le s\le0.039$ by $w^4=e^y/v$. The exponential identity implies $p<1$. Set $z=d/p^2$. If $p\le3/4$, then
$$
z\le (0.12/p)\exp(26(1-1/p))\le0.16\exp(-26/3)<1/16384.
$$
Otherwise $z\le0.02/(3/4)^2<1/16$.

A dot denotes $d/d\log x$. Set $h=d(1+r)/J$ and $m=(dq-rj)/J$. The differential equations are
$$
\dot d=(4-2y)(1-d)h,\quad \dot y=2yh,\quad
\dot s=-sh,\quad \dot p=p(h-m),\qquad \dot{\log L}=m.
$$
Jet stores the unscaled value and the first three derivatives, each derivative divided by $p^2$ at the evaluation point. The first rates are divided algebraically before evaluation using $d=p^2z$. Repeated differentiation of the unscaled equations supplies the other derivatives. This avoids singular interval divisions at $p=0$. Every retained box has $J,N>0$ and either a strict sign for $2K/p^2$ or a strictly negative $2\dot K/p^2$. Thus every zero is a downward crossing.

**bracket.py** checks $K>0$ at $x=.07$ and $K<0$ at $x=.15$. Both densities lie in the low region. Indeed $x$ increases from zero and
$$
x=\frac{z}{s(1-2s)\sqrt{e^y v}}
$$
exceeds 0.15 at $d=.02$, where $z\ge.02$. Conversely, at either test density this formula gives $z>1/16384$, so $p>.75$. Substitution in the exponential identity gives the interval iteration in the code. These opposite signs and the crossing test prove existence and uniqueness.

The location test then encloses the root in the tighter intervals above. It covers $1/1024\le z\le1/128$ and $1/32\le s\le5/128$, enclosing $p$ by six substitutions in the logarithmic identity. It drops cells excluded by $A$ or by a strict sign of $K$. Every other cell has to satisfy both tighter enclosures. The decimal inputs are read as balls from strings. Subdivision uses dyadic endpoints or exact integer ratios evaluated with Arb.

**background.py** takes $x_b=50\pi(0.207)^2$, corresponding to 12.5 atoms per square micrometre. It brackets the width and checks $0.978<c/\sqrt{x_b/A}<0.987$ and $E/x_b<1$ on every retained box. The paper gives the analytic argument for global minimization.

**peak.py** checks the two rightmost columns of the second table in Section 8. For each of the three nominal scattering lengths it takes the printed width center with radius $10^{-9}$. It verifies opposite signs of $\Delta\log((c/c_{\rm mf})^2)$ at the endpoints and bounds $J,N$ away from zero throughout the interval. Proposition 8.1 gives uniqueness. The intervals for the maximizing density and speed ratio lie strictly inside the rounding intervals of the printed numbers.

**profiles.py** evaluates the two curves in each panel of Section 8. It also reproduces the doubling factors in the introduction, their variable-width maximum and the Mach number example. These are numerical illustrations. The fixed curve uses $w=w_0$ and $L=-W_{-1}(-xw_0^2 e^{-Aw_0}/b)$. The adjustable curve uses $c^2=uN/J$. For the doubling factors we multiply the ratio of the two values of $c/c_{\rm mf}$ by $\sqrt{2}$. To regenerate the four coordinate lists embedded in the TeX file, run

    python3 profiles.py --tex

The lists give variable and fixed width for $(n,10^3 K)$ followed by variable and fixed width for $(\log_{10}n,c/c_{\rm mf})$. Densities are in atoms per square micrometer. The introductory drawing is a schematic of inward flow.

**predict.py** gives the illustrative table for $a_s/a_0=328,348,368$ using the real principal Lambert function for $L$. In its output, mu means the dimensionless planar potential $u$, and slope means the logarithmic derivative of the sound speed. The script also reports the derivative of the curvature at its zero. The middle scattering length is an illustrative midpoint. The comparison uses the same reference density for all three examples.

The script also prints the leading approximations of Theorems 3.1 and 9.1, the ratio of the first inflection density to the reference density via $x_1/x_b$, and temperature scales for Section 8. The estimates use the nominal oscillator length 207 nm for densities, the nominal frequency 1.8 kHz for energies, and the mass of cesium-133. These rounded trap parameters are used independently. The [Nelson-Kosterlitz jump](https://doi.org/10.1103/PhysRevLett.39.1201) gives the equilibrium bound $k_B T_{\rm BKT}/(\hbar\omega_z)\le x/8$. The [weak-coupling formula](https://arxiv.org/abs/cond-mat/0106075) uses the nominal coupling $4\pi/A$. Neither expression determines the temperature or phase of the experimental flow.

## The Mora-Castin correction

**corrections.py** verifies Theorem 9.2 and the numerical comparison of Section 9. It can also be run separately with `python3 corrections.py`. In the code D denotes the paper's $\partial=d/d\log u$, q denotes the paper's $r=1/L$, and k denotes $\kappa$. Add $R(r)=\kappa r+r^2\mathcal B(r)$ to $L+1/2$ in the pressure. Both the density and width equations are then differentiated anew. The coefficient of the linear term comes from [Mora and Castin, equations 3-5](https://arxiv.org/abs/0901.2943).

For $0\le\kappa\le2.56$ we allow $|\mathcal B^{(j)}|\le10j!$ for $0\le j\le5$ on $[0,0.036]$. These bounds are hypotheses on a family of models. Whether a microscopic pressure satisfies them remains open. On the local branch $1.011\le w\le1.016$, $0<u\le0.006$, the proof uses the sign of $\mathcal C=2V^2K/r^2$ with $V=d\log x/d\log u$. The calculation subdivides the ranges of $A$ and $\kappa$ into 40 and 2 parts, respectively. It tests six intervals of $u$ on each box and brackets the inflection at the two test densities. The global count in Section 7 applies to the Popov model.

The comparison table uses the nominal lengths, $\mathcal B(r)=0$ and either $\kappa=0$ or $\kappa=8(1.0005)/\pi$. For each of the six densities the script verifies opposite signs of the curvature within 0.00000002 of the listed center, in atoms per square micrometer. The uncertainty of the physical inputs is separate.

## Inputs and interpretation

The experimental scales come from the Purdue group's [acoustic horizon study, supplement S1 and S3](https://arxiv.org/abs/2304.10667) and [earlier trap description](https://arxiv.org/abs/2211.08575). The logarithmic law and pressure are adapted from [Mora and Castin, equations 1 and 2](https://arxiv.org/abs/0901.2943). For the illustrative choice $b=0.905/(\pi e)$ we use the [quasi-2D scattering convention](https://arxiv.org/abs/0704.3011) in which the low-energy scale is $\hbar^2/(m a_2^2)$, with the extra factor $1/e$ in the density law. The numerical interval for $b$ is a modeling choice. The dilute Popov formula may lose accuracy before the end of the stable branch.
