---
title: "Pólya's Conjecture for the Dirichlet Laplacian on Three-Dimensional Prolate Spheroids"
description: "A proof that every three-dimensional prolate spheroid satisfies Pólya's inequality for Dirichlet eigenvalues, by separation of variables, Langer-Airy phase bounds, a seven-regime certified cover and a Lean 4 assembly."
author: "Michaël Perreault"
date: "2026-12-11"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Pólya's conjecture on prolate spheroids"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Pólya conjectured in 1954 that the Dirichlet eigenvalue counting function of every bounded Euclidean domain lies below the leading Weyl term. We prove this for every three-dimensional prolate spheroid, that is for every eccentricity $e\in[0,1)$. After scaling to unit-ball volume, the claim reads $N_D(\lambda)\le \frac{2}{9\pi}\lambda^{3/2}$ for all $\lambda\ge 0$. The case $e=0$ is the ball, settled by Filonov, Levitin, Polterovich and Sher. For $e>0$ we separate variables in prolate spheroidal coordinates. In the logarithmic radial variable $y=\ln\tanh(\mu/2)$ the radial equation takes the exact form $R''+Q_yR=0$ with no Langer shift, and for azimuthal number $m\ge 1$ the classical flow has no separatrix. A Langer-Airy comparison with certified constants bounds every radial row by its action plus $\frac14$ plus an explicit small error (Theorem A). A matching lower bound places every angular eigenvalue above its semiclassical value (Theorem B). Summed over the torus actions, these give a net inequality whose leading term is a positive multiple of $R^2$, which closes three high-frequency regimes. Faber-Krahn, a transfer from the ball, a needle stack of thin slabs and a compact grid of interval Sturm counts close the remaining finite region. The seven regimes are glued by a Lean 4 development that checks the case split and the monotonicity arguments, with the transcendental bounds entering as rational hypotheses certified by directed-rounding interval arithmetic.

**Keywords.** Pólya's conjecture; Dirichlet Laplacian; eigenvalue counting function; prolate spheroid; prolate spheroidal wave functions; Langer-Airy approximation; interval arithmetic; Lean 4.

*Version 1.1, 2026-12-11. Concept DOI: https://doi.org/10.5281/zenodo.25026359. This work is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

Let $\Omega\subset\mathbb{R}^d$ be a bounded domain and let $0<\lambda_1\le\lambda_2\le\cdots$ be the eigenvalues of the Dirichlet Laplacian $-\Delta$ on $\Omega$. The counting function is $N_D(\lambda)=\#\{k:\lambda_k\le\lambda\}$. Weyl's law says that $N_D(\lambda)\sim W(\lambda)$ as $\lambda\to\infty$, where
$$W(\lambda)=\frac{\omega_d\,|\Omega|}{(2\pi)^d}\,\lambda^{d/2},$$
and $\omega_d$ is the volume of the unit ball in $\mathbb{R}^d$. Pólya [Pol54] conjectured that the leading term is a strict upper bound at every energy:
$$N_D(\lambda)\le W(\lambda)\qquad\text{for all }\lambda\ge0. \tag{P}$$
Pólya proved (P) for domains that tile the plane [Pol61]. For general domains it remains open, even in the plane.

In dimension three, take $|\Omega|=\frac{4\pi}{3}$, the volume of the unit ball. Then $W(\lambda)=\frac{2}{9\pi}\lambda^{3/2}$. For $\rho\in(0,1]$ let
$$E_\rho=\Big\{(x_1,x_2,x_3):\ \frac{x_1^2+x_2^2}{b^2}+\frac{x_3^2}{a^2}<1\Big\},\qquad a=\rho^{-2/3},\quad b=\rho^{1/3}.$$
This is the prolate spheroid with axis ratio $b/a=\rho$, eccentricity $e=\sqrt{1-\rho^2}$ and volume $\frac{4\pi}{3}ab^2=\frac{4\pi}{3}$. Every prolate spheroid is similar to exactly one $E_\rho$, and (P) is invariant under similarity.

```{=latex}
\renewcommand{\thetheorem}{M}
\begin{theorem}[main theorem]\label{thm:main}
```

*For every $\rho\in(0,1]$ and every $\lambda\ge0$,*
$$N_D(\lambda;E_\rho)\le\frac{2}{9\pi}\,\lambda^{3/2}.$$
*Equivalently, every prolate spheroid in $\mathbb{R}^3$, of every eccentricity $e\in[0,1)$, satisfies Pólya's Dirichlet inequality (P).*

```{=latex}
\end{theorem}
\renewcommand{\thetheorem}{\arabic{theorem}}
```

<!-- statement
id: thm-main
label: PROVED
-->

```{=latex}
\begin{proof}
```

The $(\rho,\lambda)$ quarter plane is covered by the regimes of Sections 4 to 7, each closed by a certificate: the Faber-Krahn floor, the transfer from the ball and the needle stack (Section 4), the high-frequency regimes HF1, HF2 and HF3 through Theorems A and B and the net inequality (Section 5), the compact grid (Section 6), and the Lean cover check (Section 7). For $\rho=1$ the statement is [FLPS23].

```{=latex}
\end{proof}
```


For $\rho=1$ the theorem is the case $d=3$ of the theorem of Filonov, Levitin, Polterovich and Sher on Euclidean balls [FLPS23]. Our contribution is the range $0<\rho<1$. A search of arXiv and zbMATH as of 9 December 2026 found no earlier proof of Pólya's Dirichlet conjecture for any non-spherical family of smooth bounded domains in dimension three. The family is noncompact in shape: as $\rho\to0$ the spheroid degenerates to a needle, and as $\rho\to1$ it becomes the ball. The proof therefore has to be uniform at both ends.

Throughout we write $R=\sqrt\lambda$, so that the claim is $N_D\le\frac{2}{9\pi}R^3$, and $x=b^2R^2=\rho^{2/3}\lambda$ for the natural thin-direction energy.

**Strategy.** The Laplacian separates in prolate spheroidal coordinates $(\mu,\eta,\varphi)$, and $E_\rho$ is a coordinate domain $\{\mu<\mu_0\}$. Each eigenfunction is a product $R(\mu)S(\eta)e^{im\varphi}$, so $N_D$ is a sum over $m$ and over the angular index $l$ of radial node counts. The proof has five parts.

1. *Langer-Airy bounds* (Section 3). Theorem A bounds every radial row by its classical action divided by $\pi$, plus $\frac14$, plus a small explicit error. Theorem B bounds every angular eigenvalue from below by its semiclassical value up to an explicit allowance. Both rest on Airy comparison with constants certified in interval arithmetic.
2. *Endpoints* (Section 4). Faber-Krahn handles low energies, a transfer from the ball handles $\rho\ge0.98$ up to an explicit ceiling, and a stack of thin slabs handles needles $\rho\le\frac1{50}$ at moderate energy.
3. *High-frequency regimes* (Section 5). Summing Theorems A and B over the torus actions gives a net inequality with leading term $\kappa R^2$, $\kappa>0$. This closes three regimes, called HF1, HF2 and HF3 below.
4. *A compact grid* (Section 6). On $\rho\in[\frac1{50},\frac{49}{50}]$, below the HF1 threshold, inclusion monotonicity and certified Sturm counts close $273269$ boxes in the $(\rho,\lambda)$ plane.
5. *Lean assembly* (Section 7). A Lean 4 development checks that the seven regimes cover the quarter plane and that the monotonicity steps are valid.

**Contents.** Section 2 sets up separation of variables and the monotonicity lemma, and Sections 3 to 7 carry out the five parts above. Section 8 is the reproducibility record, Section 9 the prior work and Section 10 the code and data.

# Separation of variables {#sec.sep}

## Prolate spheroidal coordinates {#sec.coords}

Let $f=ea$ be the focal half-distance of $E_\rho$. Prolate spheroidal coordinates are
$$x_1+ix_2=f\sinh\mu\,\sqrt{1-\eta^2}\,e^{i\varphi},\qquad x_3=f\cosh\mu\,\eta,$$
with $\mu\ge0$, $\eta\in[-1,1]$ and $\varphi\in[0,2\pi)$. The boundary of $E_\rho$ is $\mu=\mu_0$, where $f\cosh\mu_0=a$ and $f\sinh\mu_0=b$. Hence
$$\cosh\mu_0=\frac1e,\qquad\tanh\mu_0=\rho,\qquad \mu_0=\mathrm{artanh}\,\rho.$$
Put $c=fR=eaR$. The Helmholtz equation $\Delta u+R^2u=0$ with $u=R(\mu)S(\eta)e^{im\varphi}$, $m\in\mathbb{Z}_{\ge0}$, splits into the angular problem
$$L_m(c^2)S:=-\big((1-\eta^2)S'\big)'+\Big(c^2\eta^2+\frac{m^2}{1-\eta^2}\Big)S=\Lambda S\quad\text{on }(-1,1), \tag{2.1}$$
with $S$ bounded at $\eta=\pm1$, and the radial problem
$$\frac{1}{\sinh\mu}\big(\sinh\mu\,R'\big)'+\Big(c^2\cosh^2\mu-\Lambda-\frac{m^2}{\sinh^2\mu}\Big)R=0,\qquad R\text{ regular at }0,\quad R(\mu_0)=0. \tag{2.2}$$
For each $m$ the operator $L_m(c^2)$ has simple eigenvalues $\Lambda_{m,0}(c^2)<\Lambda_{m,1}(c^2)<\cdots$, the prolate spheroidal angular eigenvalues. Each pair $(m,l)$ with $m\ge1$ contributes with multiplicity $2$ (the factors $e^{\pm im\varphi}$), and $m=0$ with multiplicity $1$.

## The logarithmic radial variable {#sec.lograd}

Set $y=\ln\tanh(\mu/2)$, so that $dy=d\mu/\sinh\mu$ and $y\in(-\infty,y_{\max})$ with $y_{\max}=\ln\tanh(\mu_0/2)$. With $s=\sinh^2\mu$, equation (2.2) becomes exactly
$$\frac{d^2R}{dy^2}+Q_y R=0,\qquad Q_y=c^2\big(s(s+1)-us-\nu^2\big),\qquad u=\frac{\Lambda}{c^2},\quad \nu=\frac mc. \tag{2.3}$$

Clarification: in (2.3) $\nu=m/c$, but the oscillation error $\varepsilon_{\rm osc}=C_{\rm osc}/\nu$ of Lemma 3.4 is applied in the scaled variable of the Bessel model, where $\nu$ is the order $m$; the certified programs and Table 2 use $C_{\rm osc}/m$.
As $y\to-\infty$ we have $s\to0$ and $Q_y\to-m^2$, so the regular solution behaves like $e^{my}=\tanh^m(\mu/2)$. The equation is already in Liouville normal form on a half line with a constant potential at the far end, so no Langer modification of the centrifugal term is needed. Moreover
$$\int\sqrt{Q_y}\,dy=\int\sqrt{c^2\cosh^2\mu-\Lambda-\frac{m^2}{\sinh^2\mu}}\;d\mu,$$
which is the classical radial action. For $m\ge1$ the function $Q_y$, viewed as a function of $q=\cosh^2\mu$, takes the value $Q(1)=-m^2<0$ at the axis. So the classically allowed region in $\mu$ is a single interval $(\mu_*,\infty)$ with one simple turning point, and the radial flow has no separatrix.

## Monotonicity in the energy {#sec.mono}

**Lemma 2.1 (Hellmann-Feynman).** *For every $m$ and $l$, $\Lambda_{m,l}(c^2)$ is real analytic in $c^2$ and*
$$\frac{d\Lambda_{m,l}}{dc^2}=\langle\eta^2\rangle:=\frac{\int_{-1}^1\eta^2S^2\,d\eta}{\int_{-1}^1S^2\,d\eta}\in(0,1).$$

*Proof.* The operator family $L_m(c^2)$ is analytic of type (A) in $c^2$ with $\partial_{c^2}L_m=\eta^2$, and its eigenvalues are simple. The Hellmann-Feynman formula gives the derivative. Since $S\not\equiv0$ and $0<\eta^2<1$ almost everywhere, the ratio lies strictly between $0$ and $1$. $\square$

Along a fixed angular branch $(m,l)$, write $Q_y(c)$ for (2.3) with $\Lambda=\Lambda_{m,l}(c^2)$. By Lemma 2.1,
$$\frac{\partial Q_y}{\partial c^2}=s^2+s\big(1-\langle\eta^2\rangle\big)>0\quad\text{for }s>0.$$
By Sturm comparison, the number $n_{\rm rad}(m,l;c)$ of zeros in $(-\infty,y_{\max}]$ of the regular solution of (2.3) is nondecreasing in $c$, and it jumps exactly when $c$ crosses a value with $R(\mu_0)=0$. Hence
$$N_D(\lambda;E_\rho)=\sum_{m\ge0}(2-\delta_{m0})\sum_{l\ge0}n_{\rm rad}(m,l;eaR). \tag{2.4}$$
Every bound below is a bound on the right-hand side of (2.4).

# Pillar 1: Langer-Airy bounds {#sec.p1}

## Tools {#sec.tools}

Write $\mathrm{Ai}$, $\mathrm{Bi}$ for the Airy functions and $M(z)^2=\mathrm{Ai}(z)^2+\mathrm{Bi}(z)^2$ for the modulus.

**Lemma 3.1 (Liouville-Langer).** *Let $y_*$ be the simple turning point of $Q_y$ and define $z(y)$ by $\frac23 z^{3/2}=\int_{y_*}^y\sqrt{Q_y}\,dy'$ on the allowed side, and by the analogous integral of $\sqrt{-Q_y}$ on the forbidden side. Then $W(z)=\dot y^{-1/2}R$, $\dot y=dy/dz$, satisfies $W''+zW=\Delta(z)W$ with an explicit perturbation $\Delta$.* See [Olv74], Chapter 11.

**Lemma 3.2 (the $\Delta$ formula).** *The perturbation is $\Delta=-\dot y^{1/2}\frac{d^2}{dz^2}\dot y^{-1/2}$, a Schwarzian-type expression in $Q_y$. For the radial potential (2.3) and for the angular potential of (2.1) it has a fixed sign on the allowed side: negative in the radial case and positive in the angular case.* The sign is proved by writing the numerator as a sum of squares in the variables $(s,u,\nu)$. These two polynomial identities are among the Lean theorems of Section 7 (radial and angular Schwarzian sums of squares).

**Lemma 3.3 (Nicholson).** *The function $\pi\sqrt z\,M(-z)^2$ increases on $(0,\infty)$ to the limit $1$.* This follows from Nicholson's integral for $J_\nu^2+Y_\nu^2$ at $\nu=\frac13$ [Wat44, §13.74].

**Proposition 3.4 (oscillatory phase bound).** *Write the solution of $W''+zW=\Delta W$ matching the regular solution in Prüfer form with Airy modulus $M(-z)$ and phase $\Theta(z)$, and let $\omega(z)$ be the Airy phase, $\mathrm{Ai}(-z)=M(-z)\sin\omega(z)$ up to normalization. Then*
$$\Theta(z_{\max})\le\Theta(0)+\omega(z_{\max})-\omega(0)+\pi\,\varepsilon_{\rm osc},$$
*where $\varepsilon_{\rm osc}=C_{\rm osc}/\nu$ in the radial case.*

*Proof.* Write $W=M(-z)\,\rho\,\sin\Theta$ against the Airy pair, so that the Prüfer equation reads
$$(\Theta-\omega)'=-\pi\,\Delta(z)\,M(-z)^2\sin^2\Theta .$$
Hence $\Theta(z_{\max})-\Theta(0)-(\omega(z_{\max})-\omega(0))\le\pi\int_0^{z_{\max}}[-\Delta]_+M^2\,dz$. By Lemma 3.3, $\pi\sqrt z\,M(-z)^2\le1$, so the excess is at most $\frac1\pi\int[-\Delta]_+z^{-1/2}\,dz$. Changing variables to $y$ and using the identity
$$-\Delta\,z^{-1/2}\,\frac{dz}{dy}=t_1-t_2,\qquad t_1=\frac{5Q_y'^2-4Q_yQ_y''}{16\,Q_y^{5/2}},\quad t_2=\frac{5\sqrt{Q_y}}{36\,\Phi^2},\quad\Phi=\tfrac23z^{3/2},$$
which is verified symbolically with residual $0$ by the Proposition 3.4 identity script listed in Section 10, the excess is at most $\frac1\pi\int[t_1-t_2]_+\,dy$. On a compact range $[0,K]$ in the scaled variable this integral is bounded in outward rounded interval quadrature by `code/polya_3d_prolate_osc_cert.c` over four boxes. Beyond $K$ we drop $t_2\ge0$ and bound $t_1$ directly. For the Bessel model $t_1=(5+w)(w+1)/(4w^{5/2})$ in $w=z/\nu^{2/3}$ scaled, and integration gives the first tail below. For the radial potential the difference between the $\tau$ form and the $y$ form of $t_1$ is
$$t_1^{(\tau)}-t_1^{(y)}=\frac{d(w+1)(4-3d+dw)}{4\sqrt w\,(1+bw)^{1/2}(1+dw)^{3/2}}\ \ge0,$$
checked in `code/polya_3d_prolate_tau_y_identity_proof.py`, so it suffices to bound the $\tau$ form. Its numerator coefficients satisfy the Bernstein bounds $A\le\frac43(1+u)^{5/2}(1+v)^{3/2}$ and $B\le\frac{21}4(1+u)^{5/2}(1+v)^{3/2}$ with $u=s/(1-s)$, proved in `code/polya_3d_prolate_osc_tail_proof.py`. Integrating gives
$$\text{Bessel model: }\frac{3K+2}{12\pi(K-1)^{3/2}},\qquad\text{radial: }\frac{16(K-1)+21}{48\pi(K-1)^{3/2}}.$$
The compact boxes contain no $m$, so the constants hold for all real $m>0$. For the radial case the inner part is $0.0536551$ and the tail part $0.0205946$. $\square$

The certified oscillatory constants are listed in Table 1.

| Problem | Constant | Inner part | Tail part |
|:--|--:|--:|--:|
| Bessel model | $0.0189044975$ | $0.00825$ | $0.01065$ |
| Radial, $C_{\rm osc}$ | $0.0742497384$ | $0.05366$ | $0.02059$ |
| Angular B2, $t_*\le\frac13$ | $0.1222454263/I_\theta$ | | |
| Angular B2, $t_*\le\frac18$ | $0.0573968832/I_\theta$ | | |
| Angular B1, $t_*\ge\frac13$ | $0.4765144303/m$ | | |
| Angular B1, $t_*\ge\frac18$ | $0.6164042313/m$ | | |

: Certified oscillatory constants. Here $t_*$ is the angular turning point in $t=\eta^2$ and $I_\theta$ the angular action.

For even angular parity the matching at $\eta=0$ uses the Robin parameter $\beta=-1/(4\zeta_0)$, where $\zeta_0$ is the Langer variable at the origin.

## Forbidden-side windows {#sec.windows}

On the forbidden side the Riccati variable $\alpha=-W'/W$ of the regular solution at $z=0$ must be bounded below. We do this in three versions.

**Lemma 3.5a (Bessel window).** For the Bessel model the forbidden-side Riccati variable at the turning point is at least the value obtained by integrating the comparison Riccati equation across a window of fixed width.

**Lemma 3.5b (radial window).** For (2.3) the window is chosen adaptively: its width is governed by the rate $\varepsilon=2\kappa_*/\dot z_*\le(4/m^2)^{1/3}$, where $\kappa_*$ is the curvature of $Q_y$ at the turning point. A window of fixed width in $s$ does not work: at $s_*=10^{12}$ it gives a ratio of only $0.00143$.

**Lemma 3.5c (angular window).** For (2.1), in the variable $t=\eta^2$, the forbidden factor is
$$F=(t_*-\eta^2)\Big[\frac{m^2}{1-t_*}+c^2(1-\eta^2)\Big],$$
and its lower bound is one of the Lean theorems (forbidden factor bound).

*Proof of Lemma 3.5.* The margins in this lemma can be as small as about $10^{-16}$; every such inequality is certified with outward (directed) rounding, so a rounding error cannot reverse it. All statements hold for every real order $m\ge1$, in particular for every integer order of the 3D problem, and the order $m=1$ is checked explicitly. The program `code/polya_3d_prolate_lemma35_windows_cert.c` certifies, in upward rounded C99, the finitely many numerical inequalities used below (Sections A to F of its output, pinned in `results/polya_3d_prolate_lemma35_windows_cert.json`).

*Rate.* Normalise the radial potential as $Q=c^2(s-S)(s+p)$ with $p-S=1-u$, $Sp=n_2$, $n_2=m^2/c^2$ and $u=\Lambda/c^2$. By min-max, $\Lambda\ge m(m+1)$, so $u\ge n_2$. Then
$$\frac{\varepsilon^3m^2}4=\frac{n_2(1+S)}{S^2+n_2},\qquad 1-\frac{n_2(1+S)}{S^2+n_2}=\frac{S(S-n_2)}{S^2+n_2},$$
and $S\ge n_2$ because $S$ is the positive root of $q(s)=Q/c^2=s^2+(1-u)s-n_2$ and $q(n_2)=n_2(n_2-u)\le0$. Hence $\varepsilon\le(4/m^2)^{1/3}$. The certificate evaluates the ratio on $30$ grid points without cancellation; its maximum is $0.999999999999998<1$.

*Radial window (3.5a, 3.5b).* For the Bessel model the comparison profile is $P=(e^{-x}-e^{-2x})/\varepsilon$. For the prolate radial potential the factor $D$ of the forbidden side satisfies $1+u\le D\le e^u$, so $P\ge g(D^{-2})/\varepsilon$ with $g(r)=r-r^2$. Since $g$ is concave, $P\ge\inf\big(g(e^{-x}),g((1+x/2)^{-2})\big)/\varepsilon$. The remaining factor $F_2=(y+1)/(2y^4)$ is decreasing, and the curvature of the window boundary gives the Robin term $q_2/(10q_1\dot z)\ge\varepsilon/10$. The window width scales with $\varepsilon$; a window of fixed width fails, with ratio $0.00143$ at $s_*=10^{12}$. The certificate checks the slack identity for $D$ on $75$ points (gap $1.0\times10^{-10}$) and the sign of the numerator of $F_1$ (maximum $-1.50\times10^{-6}<0$). The proofs are in `code/polya_3d_prolate_radial_window_proof.py`.

*Angular window (3.5c).* In $w=\mathrm{artanh}\eta$ the forbidden factor is $F$ above. For B1, $P\ge P_{\rm univ}(\sigma;2/\dot z)$ with $U_2=(e^{-2x}-e^{-4x})/2$; for B2, $P\ge f_1f_2f_3$. The curvature correction is at least $-1/(10a)$ for B2, at least $0$ for B1 with $t\ge\frac13$, and at least $-(\sqrt2/16)\varepsilon$ for B1 with $t\ge\frac18$. Moreover $\dot z^3\ge2s_0m^2$, so $\dot z^3\ge(2/\sqrt3)m^2$ for $t\ge\frac13$. The proofs are in `code/polya_3d_prolate_angular_window_proof.py`.

*Bootstrap.* With $R_0(t)=[(\pi/\sqrt2)(1-t)/E(t)]^{2/3}$ one has $a\ge R_0(t)\,I_\theta^{2/3}$. The certificate bounds $E$ by an upper Riemann sum with $N=4096$, giving $E(\frac18)\le0.798407$ and $E(\frac13)\le0.823233$, hence $R_0(\frac18)\ge1.809724$ and $R_0(\frac13)\ge1.479156$; $R_0$ decreases in $t$. With the floors of Lemma 3.7 this gives $a\ge1.928354$ for $t\le\frac18$ and $a\ge1.517570$ for $t\le\frac13$.

*The order $m=1$.* Section F of the certificate repeats the rate check at $m=1$ on $36$ points, with $\varepsilon\le4^{1/3}=1.587401$, $\dot z\ge1.049115$ and $2/\dot z\le1.906369$. $\square$

**Lemma 3.6 (discrete Riccati).** *Integrating the Riccati inequality step by step across the window with directed rounding gives a certified lower bound $\rho_{\rm lb}(\varepsilon)$ for $\alpha$, and the curvature of the window boundary adds a Robin term at least $\varepsilon/10$.* Hence for an $\varepsilon$ bin $[\varepsilon_{\rm lo},\varepsilon_{\rm hi}]$,
$$\alpha\ \ge\ \alpha_{\rm lb}:=\rho_{\rm lb}(\varepsilon_{\rm hi})+\varepsilon_{\rm lo}/10 .$$

*Proof.* The Riccati variable satisfies $\rho'=P-\rho^2$ across the window. Let $r$ be piecewise linear with nodes $r_i$ and step $h$, and require on each slab
$$\frac{r_{i+1}-r_i}h\le\inf_{\rm slab}P(\cdot;\varepsilon_{\rm hi})-\max(r_i,r_{i+1})^2 .$$
Then $w=\rho-r$ satisfies $w'\ge-(\rho+r)w$ with $w\ge0$ at the start, so $\rho\ge r$ throughout by Gronwall. Since $P$ decreases in $\varepsilon$, the bound at $\varepsilon_{\rm hi}$ is valid on the whole bin, and the Robin term of Lemma 3.5 adds $\varepsilon_{\rm lo}/10$. Finally $\mathrm{lead}=\arctan(b/a)/\pi$ with $d(b/a)/d\alpha=-W/a^2$ and Wronskian $W=1/\pi>0$, so $\mathrm{lead}$ decreases in $\alpha$ and its value at $\alpha_{\rm lb}$ is an upper bound.

All of this is evaluated in `code/polya_3d_prolate_lemma36_riccati_cert.c` with upward rounding, using only $+,-,\times,/,\sqrt{\ }$: $\exp$ by argument scaling and a $30$ term Taylor series, $\arctan$ by a $220$ term series, and $\Gamma(\frac13)\in[2.678938534707163,2.678938534707971]$ by Stirling's series, which gives $\alpha_{\rm Airy}\in[0.729011132947104,0.729011132947546]$. The Bessel profile uses $31$ bins (minimum $\alpha_{\rm lb}$ $0.29365$, maximum lead $0.0767155$), the prolate profile $210$ bins (minimum $0.3116685$, maximum lead $0.0724235$), and every tail bin has lead at most $-0.0085303$. No bin is uncovered and no step size had to be reduced.

For the small orders the certificate evaluates every quantity at $m=1,\dots,9$ explicitly, with $\varepsilon_{\rm hi}(m)=(4/m^2)^{1/3}$ in the radial case and $\varepsilon_{\rm hi}=2/\dot z$, $t_{\rm cut}=\frac13$ in the angular case B1. Table 2 lists the values; here $\varepsilon_a^\#=\varepsilon_a+\frac1{4m}$. $\square$

| $m$ | $\varepsilon_r(m)$ | $\varepsilon_a(m)$ | $\varepsilon_a^\#(m)$ |
|--:|--:|--:|--:|
| $1$ | $0.142660$ | $1.205017$ | $1.455017$ |
| $2$ | $0.081137$ | $0.669107$ | $0.794107$ |
| $3$ | $0.055144$ | $0.500000$ | $0.583333$ |
| $4$ | $0.041352$ | | |
| $5$ | $0.033880$ | | |
| $6$ | $0.028882$ | | |
| $7$ | $0.025183$ | | |
| $8$ | $0.022406$ | | |
| $9$ | $0.020331$ | | |

: Small order allowances certified by the Lemma 3.6 certificate. For $m=1$ the angular allowance comes from B1 ($b_1=1.205017$, with $2/\dot z\le1.906369$); the B2 value $b_2=0.273357$ uses $I_\theta\ge1.226643$ and $a\ge1.527482$. The Bessel model value at $m=1$ is $0.090739$.

## Theorem A: radial rows {#sec.thmA}

Define, for $\alpha\ge0$,
$$\mathrm{lead}(\alpha)=\frac1\pi\arctan\frac{-\mathrm{Ai}'(0)-\mathrm{Ai}(0)\,\alpha}{\mathrm{Bi}'(0)+\mathrm{Bi}(0)\,\alpha},$$
with the principal branch. The denominator is positive for $\alpha\ge0$. The function $\mathrm{lead}$ decreases in $\alpha$ and vanishes at $\alpha_{\rm Airy}=-\mathrm{Ai}'(0)/\mathrm{Ai}(0)=0.729011\ldots$

```{=latex}
\renewcommand{\thetheorem}{A}
\begin{theorem}[radial rows]\label{thm:A}
```

*Fix $m\ge1$ and $c>0$, and let $\Lambda$ be such that the turning point satisfies $y_*<y_{\max}$. Let $z_{\max}=z(y_{\max})$. Then the regular solution of (2.3) has*
$$n_{\rm rad}\le\Big\lfloor\frac1\pi\cdot\frac23z_{\max}^{3/2}+\frac14+\mathrm{lead}+\varepsilon_{\rm osc}\Big\rfloor$$
*zeros in $(-\infty,y_{\max}]$, where $\frac23z_{\max}^{3/2}=\int_{y_*}^{y_{\max}}\sqrt{Q_y}\,dy$, $\mathrm{lead}=\max(0,\mathrm{lead}(\alpha_{\rm lb}))$ over the $\varepsilon$ bin of the turning point, and $\varepsilon_{\rm osc}=C_{\rm osc}/\nu$. If $y_*\ge y_{\max}$ then $n_{\rm rad}=0$.*


```{=latex}
\end{theorem}
\renewcommand{\thetheorem}{\arabic{theorem}}
```

<!-- statement
id: thm-A
label: PROVED
-->

```{=latex}
\begin{proof}
```

At the turning point the regular solution has Riccati variable at least $\alpha_{\rm lb}$ by Lemma 3.6. A pure $\mathrm{Ai}$ solution has initial phase $\Theta(0)=\arctan(1/\sqrt3)=\pi/6$. Mixing in $\mathrm{Bi}$ with the ratio fixed by $\alpha$ moves the phase by at most $\pi\cdot\mathrm{lead}$, so $\Theta(0)\le\pi/6+\pi\,\mathrm{lead}$. Proposition 3.4 propagates this to $z_{\max}$. The Airy phase satisfies $\omega(z)-\omega(0)\le\frac23z^{3/2}+\frac\pi4-\frac\pi6$ by Lemma 3.3. Since $\Theta'=1/(\pi M^2)>0$, each multiple of $\pi$ is crossed exactly once, and each crossing is a zero of $R$.

```{=latex}
\end{proof}
```

**Certification of the lead term.** On $\varepsilon\in[0,8]$ we use $210$ bins evaluated in interval arithmetic. The minimum of $\alpha_{\rm lb}$ over the bins is $0.3116685$. The maximum of $\mathrm{lead}$ is $0.0724235<0.08$, and every bin has $\mathrm{lead}<\frac1{10}$. For $\varepsilon\ge8$ we have $\alpha\ge0.80>0.729011$ and $\mathrm{lead}\le-0.0085303$, which is clamped to $0$. In the regime bounds we use the maximum of $\mathrm{lead}$ over all bins whose lower end lies below the admissible bound on $\varepsilon$, clamped at $0$, plus $C_{\rm osc}/\nu$. We write $\varepsilon_r(m)$ for this total radial error.

## Theorem B: angular eigenvalues {#sec.thmB}

For $\Lambda>m^2$ let $I_{\rm cl}(\Lambda;m^2)$ be the classical angular action,
$$I_{\rm cl}(\Lambda;m^2)=\frac1\pi\int\frac{\sqrt{(\Lambda-c^2\eta^2)(1-\eta^2)-m^2}}{1-\eta^2}\,d\eta,$$
taken over the allowed interval.

```{=latex}
\renewcommand{\thetheorem}{B}
\begin{theorem}[angular eigenvalues]\label{thm:B}
```

*For every $m\ge1$, $l\ge0$ and $c>0$,*
$$I_{\rm cl}\big(\Lambda_{m,l}(c^2);m^2\big)\ \ge\ l+\frac12-\varepsilon_a(m),$$
*with the explicit allowance $\varepsilon_a(m)$ described below.*


```{=latex}
\end{theorem}
\renewcommand{\thetheorem}{\arabic{theorem}}
```

<!-- statement
id: thm-B
label: PROVED
-->

```{=latex}
\begin{proof}
```

The proof is the angular analogue of Theorem A, with the reversed sign of $\Delta$ (Lemma 3.2), the window of Lemma 3.5c and the parity matching at $\eta=0$. It splits by the location of the turning point $t_*$:

* *B1* ($t_*$ near $1$, polar caps): the constants of Table 1 scale like $1/m$. The certificate uses $20$ intervals for $t_*\ge\frac13$, with $\alpha=\rho_{\rm lb}$, and $17$ intervals for $t_*\ge\frac18$, $m\ge4$, $\varepsilon\le1.40$, with $\alpha=\rho_{\rm lb}-(\sqrt2/16)\varepsilon_{\rm hi}$.
* *B2* ($t_*$ small, equatorial band): the constants scale like $1/I_\theta$, certified on $11$ and $9$ intervals respectively. Here $I_\theta\ge\frac2\pi\cdot2.262\cdot J(t_{\max},1)$ (Lemma 3.7 below), which gives $I_\theta\ge1.039208$ for $t_*\le\frac13$ and $I_\theta\ge1.099921$ for $t_*\le\frac18$. The B2 certificate uses the smaller floors $1.032031$ and $1.095194$.

The transition uses the thresholds $R_0(t)=\big[\pi(1-t)/(\sqrt2E(t))\big]^{2/3}$, with $R_0(\frac18)\ge1.8097$ and $R_0(\frac13)\ge1.4791$, where $E$ is the complete elliptic integral of the second kind. The constant $\Gamma(\frac13)$, needed for $\mathrm{Ai}(0)$ and $\mathrm{Ai}'(0)$, is enclosed by Stirling's series with $N=30$ shifts and $K=10$ terms.

**The bottom angular state.** For $l=0$ a direct trial function is sharper. In $\eta=\sin\phi$, the Riccati function
$$w=\alpha\tan\phi+\beta\sin\phi\cos\phi,\qquad\alpha=m+\tfrac12,\quad\beta=\sqrt{(m+\tfrac32)^2+c^2}-(m+\tfrac32),$$
satisfies $V+w'-w^2=\alpha^2+\beta+\beta^2\sin^4\phi$ for the transformed potential $V$. Hence $\Lambda_{m,0}\ge m(m+1)+\beta$. The resulting lower bound on $I_{\rm cl}$ has minimum $0.45373$, attained at $m=4$, and the elliptic factor satisfies $K\le1.0939682$. So the allowance for $l=0$ is at most $0.0463$ for $m\ge4$, and we use $0.50$ for $m\le3$. The Riccati identity is verified symbolically by `code/polya_3d_prolate_bottom_state_identity_proof.py`.

```{=latex}
\end{proof}
```

**Lemma 3.7 (angular action floor).** *Let $m>0$, $c\ge0$, and let the angular state have at least one interior node on the allowed side ($k\ge1$). Then $I_\theta\ge\frac2\pi(2.262)\,J(t_{\max},1)$, where*
$$J(t,1)=\frac{\sqrt t}{\mathrm{artanh}\sqrt t}\int_0^1\sqrt{\frac{1-s^2}{1-ts^2}}\,ds .$$
*In particular $I_\theta\ge1.039208$ for $t_*\le\frac13$ and $I_\theta\ge1.099921$ for $t_*\le\frac18$.*

*Proof.* In $x=\mathrm{artanh}\eta$ the angular equation becomes $S''+F\,S=0$ with $F=F(0)(1-s^2)(1-\sigma t_*s^2)$, $s=\eta/\eta_*$. Put $a=x_*\sqrt{F(0)}$, where $x_*$ is the turning point. (i) Since $k\ge1$, the state restricted to a nodal interval gives a trial function $\phi$ with $\phi(0)=0$ and $\int_0^1\phi'^2-a^2(1-u^2)\phi^2\,du\le0$. (ii) Let $v$ solve $v''+A^2(1-u^2)v=0$, $v(0)=0$, $v'(0)=1$. For $A=2.262$ we have $\pi/A\ge1.388856>1$, so Sturm comparison with $\sin(Au)$ gives $v>0$ on $(0,1]$, and the certificate gives $v'(1;A)=0.000733>0$. Picone's identity with this $v$ shows that the quadratic form in (i) is positive for $a\le A$, hence $a>A$. (iii) Then $I_\theta=\frac2\pi\,a\,J(t_*,\sigma)\ge\frac2\pi A\,J(t,1)$, since $J$ is monotone in $\sigma$ and $t$. The certificate `code/polya_3d_prolate_lemma37_angular_floor_cert.c` evaluates $v'(1;A)$ by a power series with $N=40$ terms and tail at most $10^{-12}$ (the probe $A=2.2632$ gives a negative value, so $2.262$ is nearly sharp), and bounds $J$ from below on $1024\times65536$ slabs, giving $J\ge0.721655$ for $t\le\frac13$ and $J\ge0.763816$ for $t\le\frac18$. All steps hold for real $m>0$, so $m=1$ is included. $\square$

## Rounding and trust {#sec.trust}

The oscillatory certifier runs with the rounding mode set upward and uses only $+$, $-$, $\times$, $/$ and $\sqrt{\ }$, which IEEE 754 rounds correctly. It calls no library elementary function, is compiled without fused multiply-add, and gives bit-identical results at optimization levels 0 and 2. Lower bounds are obtained by negation. The regime certifier uses the C library's $\sin$, $\cos$, $\sinh$, $\cosh$ and $\mathrm{atan2}$, with every result widened by $64$ machine epsilons. This is a stated assumption: that these functions are accurate to within $64$ units in the last place on the arguments used. The power and inverse hyperbolic sine are verified by the certifier itself. Every constant above was cross-checked independently with interval arithmetic in mpmath. The same rules hold for the lemma certificates of Lemmas 3.5, 3.6 and 3.7 and of Remark 5.2: each is built by `code/build_certs.sh` with `-frounding-math` `-ffp-contract=off` `-mno-fma`, the script checks that the binaries contain $0$ fused multiply-add instructions, that the outputs at optimization levels 0 and 2 are byte identical, and that they match the pinned JSON files in `results/`. The order $m=1$ is evaluated explicitly in each of them.

# Pillar 2: endpoints {#sec.p2}

## Faber-Krahn floor {#sec.fk}

Among domains of volume $\frac{4\pi}3$ the ball minimizes $\lambda_1$, and $\lambda_1(B)=\pi^2>9.8696038>9.86$. So $N_D(\lambda;E_\rho)=0$ for $\lambda<9.86$, uniformly in $\rho$.

## Transfer from the ball, $\rho\ge0.98$ {#sec.ball}

Since $b\le1\le a$, we have $E_\rho\subset B(0,a)$, and domain monotonicity gives
$$N_D(\lambda;E_\rho)\le N_B(a^2\lambda),$$
where $N_B$ counts Dirichlet eigenvalues of the unit ball. Put $W_B(\mu)=\frac2{9\pi}\mu^{3/2}$. Then (P) for $E_\rho$ at energy $\lambda$ follows if $\rho^2\,W_B(\mu_j)/N_B(\mu_j)>1$ at every ball eigenvalue $\mu_j\le a^2\lambda$, because $W(\lambda)=\rho^2W_B(a^2\lambda)$ and $N_B$ is a step function. The condition is monotone in $\rho$, so it suffices to check it at $\rho_{\ast}=0.97979590$.

We enclose all ball eigenvalues up to $\mu_{\max}=5950$: there are $727$ distinct values, with total multiplicity $31087$. They are computed by power series for the spherical Bessel functions, with a Prüfer zero count for each $l$ to certify that none is missed. The minimum gap between consecutive enclosed values is $1.10551540$ and the minimum ratio $\rho_{\ast}^2W_B/N_B$ is $1.00015418$. The ceiling reached on $[0.98,1]$ is $\rho_{\ast}^{4/3}\mu_{\max}\ge5790.2563$, which exceeds the HF1 start $5476$ on that strip.

Above the enclosure, the counting of each ball row uses inequality (3.2) of [FLPS23, Prop. 3.1]: the number of eigenvalues below $\lambda$ in the row of order $\nu$ is at most $\lfloor G_\lambda(\nu)+\frac14\rfloor$, where
$$G_\lambda(\nu)=\frac1\pi\Big(\sqrt{\lambda^2-\nu^2}-\nu\arccos\frac\nu\lambda\Big)$$
for $\nu\le\lambda$ and $G_\lambda(\nu)=0$ otherwise.

**The $m=0$ row of the ball.** We also need a direct count for the axisymmetric row. Up to $X_{\rm split}=45$ we enclose the $242$ relevant eigenvalues directly, with minimum gap $0.23370$. For $l=1$ the roots of $\tan r=r$ satisfy $r_{1,k}>k\pi+\frac\pi3$. For $l\ge2$ the row count is convex in the energy. Beyond $X_{\rm split}$, inequality (3.2) of [FLPS23] applies directly with $\varepsilon_r=0$ and $\delta_B=\frac14$, and the height $h_B\ge41.85>\frac32$. The resulting excess is at most $-3.01150$, with derivative at most $-0.087346$, and it is concave, so it stays negative.

## The needle stack, $\rho\le\frac1{50}$, $x\le500$ {#sec.needle}

For very thin spheroids we slice $E_\rho$ by $32$ planes perpendicular to the axis. Dirichlet-Neumann bracketing bounds $N_D(\lambda;E_\rho)$ by the sum of Neumann counts on the slabs, and each slab lies in a cylinder over a disk of radius at most $b$ times the local profile. The disk eigenvalues enter in the scaled variable $x=b^2\lambda$, starting from $j_{0,1}^2=5.78318548$. On $x\in[5.78,500]$ we use $61$ distinct disk eigenvalue values (multiplicity $115$) and $224$ subintervals in $x$. The minimum margin $W-N$ over all of them is $0.63517687$.

# Pillar 3: the high-frequency regimes {#sec.p3}

## The action-area lemma {#sec.action}

For $m\ge1$ the classical flow on each $(m)$ sector has no separatrix (Section 2.2), so by the Liouville-Arnold theorem it is a torus fibration with actions $(I_\theta,I_\mu)$. Let $h_m(I_\theta)$ be the radial action at energy $R^2$ as a function of the angular action. Then
$$\sum_m\int h_m\,dI_\theta=\frac{|E_\rho|R^3}{6\pi^2}=\frac2{9\pi}R^3,$$
the Weyl term. The sum over $m$ is compared to an integral through
$$A(m)=\frac1{4\pi}\int_{m/R}^bw(r)\Big(R^2-\frac{m^2}{r^2}\Big)dr,\qquad w(r)=2a\sqrt{1-r^2/b^2},$$
the phase volume at azimuthal number $m$. Here $A'(0^+)=-aR/\pi$ and $A$ is convex, so the seam at $m=0$ costs at most $aR/(4\pi)$. The maximal angular action at $m=0$ is $I_{\max}(0)=\frac2\pi E(e)\,aR\le aR$. The equatorial band, where the angular turning point is near $\eta=0$, costs at most $\frac14\rho^{2/3}R^2$.

## The master net inequality {#sec.net}

Insert Theorems A and B into (2.4), split the sum at $m_s$, and sum by parts in $l$ (Abel summation). With
$$\delta=\frac14-\varepsilon_r(m_s),\qquad\varepsilon_a^\#(m)=\varepsilon_a(m)+\frac1{4m},\qquad\frac{\mathrm{Area}(\partial E_\rho)}{4\pi}=\frac12\rho^{2/3}\Big(1+\frac{\arcsin e}{e\rho}\Big),$$
and
$$\kappa=\delta\,\frac{\mathrm{Area}}{4\pi}-\Big(\frac12+\varepsilon_a^\#(m_s)\Big)\frac14\rho^{2/3},$$
we obtain
$$\frac2{9\pi}R^3-N_D\ \ge\ \kappa R^2-\Big[\mathrm{err}_{m0}+\Big(\frac1{4\pi}+2\delta\Big)aR+\mathrm{err}_{\rm sm}+\mathrm{err}_{\rm top}+\mathrm{err}_{\rm tv}+\mathrm{err}_{\rm bot}\Big]. \tag{5.1}$$
The term $\kappa R^2$ is the Dirichlet boundary correction $\frac{\mathrm{Area}}{16\pi}R^2$ of the two-term Weyl law, reduced by the certified errors $\varepsilon_r$, $\varepsilon_a$ and by the equatorial allowance. The error terms are:

* $\mathrm{err}_{m0}$, the axisymmetric row. It is the minimum of a ball bound $(1/\rho-1)\rho^{-1/3}R^2/8$ and a cylinder bound
$$\frac{\rho^{-1/3}R^2}{4\pi M_0}+M_0\Big(\frac{bR}2+\frac12\Big)+\frac{bR}\pi+\frac{aR}{2\pi}.$$
The cylinder bound uses $j_{0,n}>(n-\frac14)\pi$ (Lemma 5.1).
* $\mathrm{err}_{\rm sm}$, the rows $1\le m<m_s$, bounded row by row. Each such row is bounded with its own certified allowances $\varepsilon_r(m)$ and $\varepsilon_a^\#(m)$ from Table 2 in place of the values at $m_s$; for $m=1$ these are $\varepsilon_r(1)\le0.142660$ and $\varepsilon_a^\#(1)\le1.455017$. The row bound is the same Abel summation as for $m\ge m_s$, so $\mathrm{err}_{\rm sm}$ is a finite sum of explicit terms of order $R$ and enters (5.1) without any further hypothesis.
* $\mathrm{err}_{\rm top}=2\big(\frac12+\varepsilon_a^\#\big)\big(\frac14+\varepsilon_r\big)bR$, the top of each angular column, with no exception for $l=0$.
* $\mathrm{err}_{\rm tv}=b\,I_{\rm ub}R/(4\rho_{\rm lo})$, the total variation of the radial action along each column, from Abel summation.
* $\mathrm{err}_{\rm bot}$, the bottom rows, including a $j_0$ part and an Abel part.

**Lemma 5.1.** *$j_{0,n}>(n-\frac14)\pi$ for all $n\ge1$.*

*Proof of Lemma 5.1.* Write $J_0(x)=M(x)\cos\theta(x)$ and $Y_0(x)=M(x)\sin\theta(x)$ with $M>0$. The Wronskian gives $\theta'=2/(\pi xM^2)$. By Nicholson's formula, $xM^2$ increases strictly to its limit $2/\pi$ [Wat44, §13.74], so $\theta'>1$ for every $x>0$ and $\theta(x)-x$ increases strictly. Its limit is $-\pi/4$ by the asymptotic forms of $J_0$ and $Y_0$ [Wat44, §7.21], so $\theta(x)<x-\frac\pi4$. The zeros of $J_0$ are the points where $\theta=(n-\frac12)\pi$, hence $(n-\frac12)\pi<j_{0,n}-\frac\pi4$, which is the claim. $\square$

**Remark 5.2.** The allowance $\frac1{4m}$ in $\varepsilon_a^\#$ dominates the discrete defect $D$ of the column sums: $D\le B(m)<\frac1{4m}$, with $\max D/B=0.994$.

*Proof of Remark 5.2.* Put
$$B(m)=\big(m-\sqrt{m^2-\tfrac14}\big)+\frac1{8\sqrt{m^2+m/2}}.$$
(0) By min-max in $c$ from the $c=0$ Legendre spectrum $(m+k)(m+k+1)$, the angular eigenvalue satisfies $\Lambda\ge m(m+1)$. (1) The first part $Q$ of the defect, from the Langer shift, satisfies $Q\le1/(2\kappa)\le1/(2M)$ and is bounded by the first bracket of $B$. (2) The second part satisfies $P\le1/(2\sqrt h)$, using $J(a)=\pi/\sqrt{1+a^2}$. (3) By (0), $h\ge m^2+m/2$. Together, $D\le B(m)$ for every real $m\ge1$.

It remains to prove $B(m)<\frac1{4m}$, which the certificate `code/polya_3d_prolate_defect_cert.c` does in outward rounding. With $x=1/m\in(0,1]$:

* A1, the analytic tail: $mB\le\frac1{8-x^2}+\frac18-\frac{x}{32}+\frac{3x^2}{256}$, and $32\big(\frac1{56}+\frac3{256}\big)<1$, which settles $x\le2^{-40}$.
* A2: $27740$ cells cover $[2^{-40},1]$, with worst margin $2.83\times10^{-14}$.
* B: an independent check on the integer lattice $m=1,\dots,10^6$.

At $m=1$ the certificate encloses $B(1)\in[0.23603666883152705,\,0.23603666883152716]$, so $B(1)<\frac14$ with margin at least $0.01396$. It also gives $2B(2)\le0.238820$ and $3B(3)\le0.241608$. The earlier mpmath check listed in Section 10 gives $\max D/B=0.994$. $\square$

**The total variation bound.** The derivative of the angular action in $\Lambda$ is $dI_{\rm cl}/d\Lambda=K(k)/(\pi c\sqrt{x_2})$, with $K$ the complete elliptic integral of the first kind and $x_2$ the larger root of the angular quartic. The bound $I_{\rm ub}$ on the total variation is certified on $27676$ boxes ($34$ strips $\times\,814$ boxes, distinct from the $27922$ compact-grid delta-band boxes in Section 6), down to $t_0=10^{-7}$, with an $8$-piece tangent upper bound for $J$; on the top sub-strip $[9999/10000,1]$, the conservative upper bound $V_0=51.98$ yields $I_{\rm ub}=0.02527$, well below the $[0.99,1]$ strip maximum $0.12703$. In the slab closest to the logarithmic singularity we use $K\le\frac\pi2+\ln(1/k')$ [AVV97]. Abel summation needs the hypothesis $k\alpha-1\le S(k)\le k\alpha$ on the partial sums, which is one of the Lean theorems (discrete Abel bound).

## HF1, HF2 and HF3 {#sec.hf}

**HF1 (moderate energies).** On $\rho\in[\frac1{50},1]$, inequality (5.1) is checked on $30$ strips and $488$ rectangles in $(\rho,\lambda)$, from a strip-dependent start $\lambda_{\rm start}(\rho)$ to $\lambda_{\rm tail}=102400$. The largest start is $11025$ on $[0.02,0.98]$ and $5476$ on $[0.98,1]$.

**HF2 (the tail).** For $\lambda\ge102400$, that is $R\ge R_{\rm tail}=320$, the right-hand side of (5.1) divided by $R^2$ is at least $0.0550828718$ and is monotone in $R$, uniformly in $\rho\in[\frac1{50},1]$.

**HF3 (needles at high energy).** For $\rho\le\frac1{50}$ and $x\ge500$ we use $M_0=13$ in the cylinder bound. Then $\kappa\ge0.1804445050\,\rho^{2/3}$ and the scaled errors are as in Table 3. The minimum of $\rho\cdot\mathrm{net}/x$ is $0.047429$ and it is monotone in $x$. The total variation constant here is $I_{\rm ub}=1.9561$, certified on $814$ boxes.

| Term | $m0$ | $m$-sum | small $m$ | top | tv | bottom |
|:--|--:|--:|--:|--:|--:|--:|
| Scaled size | $0.019597$ | $0.024747$ | $0.033872$ | $0.000308$ | $0.021870$ | $0.032621$ |

: Scaled error terms in HF3, against $\kappa=0.1804445050$. The bottom term contains a $j_0$ part $0.005922$ and an Abel part $0.001779$.

\begin{figure}[H]
\centering
\includegraphics[width=0.90\linewidth]{figures/fig2_margins.pdf}
\caption{Top: the compact grid ceiling, including the delta bands, lies at or above the HF1 start in every strip, so the two regimes overlap. Middle: the HF2 net margin divided by $R^2$, with minimum $0.05508$. Bottom: the certified total variation bound $I_{\rm ub}$ by strip.}
\end{figure}

The three panels of Figure 1 confirm that the asymptotic bounds mesh cleanly with the finite-energy regimes: in the top panel the green compact-grid ceiling (the archived grid maximum extended by the delta bands of Section 6) sits at or above the red HF1 start on every strip (while the ball-transfer ceiling $5790.2563$ clears the $[0.98,1]$ start $5476$), the middle panel stays safely above $0.05508$ across all $30$ strips, and the bottom panel tracks the monotone decrease of $I_{\rm ub}$ toward the sphere.

# Pillar 4: the compact grid {#sec.p4}

The region $\rho\in[\frac1{50},\frac{49}{50}]$, $9.86\le\lambda\le\lambda_{\rm start}(\rho)$ is closed box by box.

**Inclusion scaling.** For $\rho\in[\rho_2,\rho_1]$ let $\gamma=(\rho_1/\rho)^{2/3}\ge1$. Then $E_\rho\subset\gamma E_{\rho_1}$, so
$$N_D(\lambda;E_\rho)\le N_D\big((\rho_1/\rho_2)^{4/3}\lambda_b;E_{\rho_1}\big)\qquad\text{for }\lambda\le\lambda_b.$$
A box $[\rho_2,\rho_1]\times[\lambda_a,\lambda_b]$ is closed when the right-hand count is at most $\frac2{9\pi}\lambda_a^{3/2}$. This inclusion is one of the Lean theorems (box monotonicity).

**Certified counts.** The count on the right is computed exactly by separation of variables at the fixed shape $\rho_1$: for each $m$, Sturm sequences for a finite difference discretization of (2.1), with Schur complements and the Haynsworth inertia formula, give certified counts of angular eigenvalues below a threshold, and a Prüfer angle for $w=-pR'/R$, $p=\sinh\mu$, counts radial zeros. At the axis the $m=0$ radial equation is singular. We start it with the Riccati equation $w'=q+w^2/p$ and compare with $w_c=zJ_1(z)/J_0(z)$. By the Mittag-Leffler expansion, the Rayleigh sums satisfy $\sigma_1=\frac14$ and $\sigma_n\le4^{-n}$, so $w\le\frac{z^2/2}{1-z^2/4}$ for $z^2\le\frac12$. The starting point $\mu_1$ is halved until this holds.

**Certificate.** The grid has $27$ strips, $895$ sub-strips and $273269$ boxes covering $\rho\in[\frac1{50},\frac{49}{50}]$ from $\lambda=9.86$ up to a ceiling above $\lambda_{\rm start}$, with $0$ failures. Separate delta bands extend the covered range in $\lambda$: in each strip a band starts at the archived grid maximum $\lambda_{\max}$ of that strip and runs up to a higher value $\lambda_{\rm hi}$, so that coverage becomes $[9.86,\lambda_{\rm hi}]$. They cover $25$ strips (none for strips $1$ and $5$), $845$ sub-strips and $27922$ boxes, again with $0$ failures, and a combiner checks that each band starts exactly at the archived maximum. On four strips ($\rho$ from $0.85$ to $0.98$) the archived maximum alone lies below the HF1 start, so the bands are needed for the overlap. An independent C99 implementation recomputed $8$ sample points; the largest overshoot of the count above the Weyl term at a sample point beyond the grid ceiling was $53$, which shows that the ceiling is not an artifact.

\begin{figure}[H]
\centering
\includegraphics[width=0.90\linewidth]{figures/fig1_regimes.pdf}
\caption{The seven regimes covering the $(\rho,\lambda)$ quarter plane, with $\lambda$ on a logarithmic scale. Red: HF1 start; green: compact grid ceiling, including the delta bands. The green curve lies at or above the red one in every strip.}
\end{figure}

Figure 2 shows the complete partition of the $(\rho,\lambda)$ quarter plane: low energies below $9.86$ fall under Faber-Krahn, thin needles $\rho\le\frac1{50}$ split between the needle stack and HF3 along $x=500$, nearly spherical shapes $\rho\ge0.98$ pass to ball transfer below HF1, and the intermediate strips $\rho\in[\frac1{50},\frac{49}{50}]$ close continuously up to HF1 and HF2.

# Pillar 5: Lean assembly and cover check {#sec.p5}

The logical glue is checked in Lean 4 [dMU21], version 4.36.0, without Mathlib. The only axioms used are `propext`, `Quot.sound` and `Classical.choice`. The development has a root file of $24$ lines and four modules: an ordered field library ($535$ lines), the Schwarzian sums of squares ($277$ lines), Legendre and Abel bounds ($285$ lines) and the regime assembly ($154$ lines). It proves $15$ theorems:

```
radial_schwarzian_sos_neg        angular_schwarzian_sos_pos
radial_turning_point_q1_lb       angular_u2_ge_u
radial_turning_point_ge_nu2      abel_summation_discrete_bound
radial_turning_point_q1_from_eq  abel_summation_hf3_tail_bound
radial_forbidden_factor_ge       top_row_k0_allowance
all_k_row_sum_overhead           prolate_3d_box_monotonicity
prolate_3d_ball_transfer         polya_3d_prolate_master_assembly
concrete_rat_consistency_witness
```

The main statement, in ASCII notation, is

```
theorem polya_3d_prolate_master_assembly
    (C : Polya3DProlateCertificates R)
    (h_ball : forall lam, 0 <= lam -> C.N_D 1 lam <= C.W lam)
    (rho lam) (hr0 : 0 < rho) (hr1 : rho <= 1) (hlam : 0 <= lam) :
    C.N_D rho lam <= C.W lam
```

The structure `Polya3DProlateCertificates` packages the counting function, the Weyl term, the regime thresholds and the regime bounds as hypotheses over an ordered field. The proof is the case split: $\rho=1$ is the ball; $\rho\le\rho_{\rm thin}$ goes to the needle stack ($x\le x_{\rm cut}$) or HF3; otherwise $\lambda\ge\lambda_{\rm tail}$ goes to HF2 and $\lambda\ge\lambda_{\rm start}(\rho)$ to HF1; below that, $\rho\le\rho_{\rm ball}$ goes to Faber-Krahn ($\lambda\le\lambda_{\rm fk}$) or the compact grid, and the rest goes to the ball transfer. The consistency witness shows that the hypotheses are jointly satisfiable over $\mathbb{Q}$; it is not a numerical certificate.

So Lean checks the glue and the cover, while the transcendental bounds of Sections 3 to 6 enter as rational hypotheses. These hypotheses are discharged by the certificates. A separate cover check, written with exact rational arithmetic, reads the certificate files and verifies that the thresholds used in each regime match those of its neighbours. It pins $39$ SHA-256 hashes ($12$ proof scripts and $13$ result files among them), fails closed on any mismatch, and keeps its assertions active when Python is run with optimization.

# Reproducibility {#sec.repro}

All interval computations use either the upward-rounding C certifier of Section 3.5 or interval arithmetic in mpmath, and every constant reported here was obtained by both. The cover check recomputes every regime boundary from those files with exact fractions and compares hashes before it accepts them. The Lean development builds with Lean 4 version 4.36.0 and no external libraries. The script `code/build_certs.sh` rebuilds every C99 certificate at `-O0` and `-O2` with the flags `-std=c99` `-frounding-math` `-fno-fast-math` `-ffp-contract=off` `-mno-fma`, requires zero fused multiply add instructions in every binary and bit-identical output at both levels, and compares the output of the four lemma certificates with the pinned files in `results/`; its `--quick` mode runs in minutes and includes the explicit $m=1$ checks. The four figures of this article and its companion introduction are generated by `code/make_figures.py`, the data figures directly from the certificate files.

# Prior work {#sec.prior}

Pólya stated the conjecture in [Pol54] and proved it for planar tiling domains in [Pol61]. Filonov, Levitin, Polterovich and Sher [FLPS23] proved the Dirichlet conjecture for balls in every dimension $d\ge2$, by a careful lattice count under the Bessel phase curves. Our ball transfer and our $m=0$ row use their inequality (3.2) directly.

In 2026, Tang and Wang [TW26] proved a strict Dirichlet Pólya inequality for bounded simply connected planar domains, by transporting the boundary data through a conformal map to the disk and a unitary equivalence. In dimension three, Liouville's theorem leaves only Möbius maps, so a spheroid cannot be transported to a ball in this way. Li [Li26a] proved the Dirichlet conjecture for spherical shells in higher dimensions, and treated the Neumann shell in [Li26b]. The Neumann conjecture for balls in dimension $d\ge3$ was treated by Li [Li26c] and by Filonov, Levitin, Polterovich and Sher [FLPS26]. Other 2026 work treats hyperbolic balls [DZ26], Neumann annuli and sectors [DS26a, DS26b], thin planar networks [LZ26] and related questions [Bau26a, Bau26b].

Our proof differs from these in that the domain is not a ball, shell or sector, the separation is spheroidal rather than spherical, and the angular eigenvalues are not explicit. Theorem B supplies the missing angular information through a certified semiclassical lower bound.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/polya-3d-prolate-spheroids (DOI: 10.5281/zenodo.25026359). The repository contains the certifiers and proof scripts (`code/`), the certificate JSON files (`results/`), the Lean 4 development (`lean/`) and the cover check `code/verify_all_seams_3d.py`, which pins and verifies the SHA-256 hashes of all certified artifacts. The files added in version 1.1 are listed below; the sixth is the Proposition 3.4 identity script. The last item, the earlier mpmath check of the Langer shift cited in Remark 5.2, already shipped with version 1.0.

* `code/build_certs.sh`, the build and comparison script;
* `code/polya_3d_prolate_lemma35_windows_cert.c`;
* `code/polya_3d_prolate_lemma36_riccati_cert.c`;
* `code/polya_3d_prolate_lemma37_angular_floor_cert.c`;
* `code/polya_3d_prolate_defect_cert.c`;
* `code/polya_3d_prolate_prop34_delta_identity_proof.py`;
* `code/polya_3d_prolate_bottom_state_identity_proof.py`;
* the four outputs `results/polya_3d_prolate_*_cert.json`;
* `code/polya_3d_prolate_langer_shift_proof.py`.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Nikolai Filonov, Michael Levitin, Iosif Polterovich and David Sher, whose proof for Euclidean balls [FLPS23] is the starting point of this work.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

[AVV97] G. D. Anderson, M. K. Vamanamurthy, M. Vuorinen, "Conformal Invariants, Inequalities, and Quasiconformal Maps", Wiley, New York, 1997.

[Bau26a] M. Baur, "Exact eigenvalue counts for the disk", arXiv:2611.38739 (2026).

[Bau26b] M. Baur, "Exact Weyl formula for rectifiable Jordan domains", arXiv:2612.01944 (2026).

[DS26a] G. Dai, Y. Sun, "Pólya's conjecture for Neumann eigenvalues of annuli", arXiv:2610.05146 (2026).

[DS26b] G. Dai, Y. Sun, "Quantitative Pólya inequalities for annular sectors", arXiv:2610.19461 (2026).

[DZ26] G. Dai, L. Zhao, "Pólya's conjecture for hyperbolic balls and Berezin-Li-Yau type inequalities", arXiv:2611.13910 (2026).

[dMU21] L. de Moura, S. Ullrich, "The Lean 4 theorem prover and programming language", in: Automated Deduction, CADE 28, Lecture Notes in Computer Science 12699, Springer, 2021, 625-635. https://doi.org/10.1007/978-3-030-79876-5_37

[FLPS23] N. Filonov, M. Levitin, I. Polterovich, D. A. Sher, "Pólya's conjecture for Euclidean balls", Invent. Math. 234 (2023), 129-169; arXiv:2203.07696. https://doi.org/10.1007/s00222-023-01198-1

[FLPS26] N. Filonov, M. Levitin, I. Polterovich, D. A. Sher, "Pólya's conjecture for higher-dimensional Neumann balls", arXiv:2607.29305 (2026).

[Li26a] Y. Li, "Pólya's conjecture for Dirichlet eigenvalues of spherical shells and Aharonov-Bohm annuli", arXiv:2610.27707 (2026).

[Li26b] Y. Li, "Pólya's conjecture for Neumann eigenvalues of spherical shells", arXiv:2610.31464 (2026).

[Li26c] Y. Li, "Pólya's Conjecture for the Neumann Eigenvalues on Euclidean Balls", arXiv:2607.25958 (2026).

[LZ26] K. Liu, L. Zhang, "Pólya inequalities on thin planar networks", arXiv:2611.19186 (2026).

[Olv74] F. W. J. Olver, "Asymptotics and Special Functions", Academic Press, New York, 1974.

[Pol54] G. Pólya, "Mathematics and Plausible Reasoning", Princeton University Press, Princeton, 1954.

[Pol61] G. Pólya, "On the eigenvalues of vibrating membranes", Proc. London Math. Soc. (3) 11 (1961), 419-433. https://doi.org/10.1112/plms/s3-11.1.419

[TW26] Q. Tang, Z. Wang, "Strict Dirichlet Pólya Inequality for Simply Connected Planar Domains", arXiv:2610.13139 (2026).

[Wat44] G. N. Watson, "A Treatise on the Theory of Bessel Functions", 2nd ed., Cambridge University Press, Cambridge, 1944.

# Version history {#sec.history .unnumbered}

**Version 1.1 (11 December 2026).** The paper is now self-contained: full proofs of Proposition 3.4 and Lemmas 3.5 to 3.7, of Lemma 5.1 and of Remark 5.2 are written out in the text. Four new outward-rounded C99 certificates (windows, Riccati allowances, angular floor and Langer defect) and two exact identity scripts back them, and each covers the order $m=1$ explicitly. A new Table 2 lists the small-order allowances for $m=1,\dots,9$, and the row bound for $1\le m<m_s$ in Section 5 uses them. The new script `code/build_certs.sh` checks zero fused multiply add instructions and bit-identical `-O0` and `-O2` output, and the cover check now pins $39$ hashes. No theorem, constant or threshold of version 1.0.1 changed.

**Version 1.0.1 (9 December 2026).** Concept DOI stamped.

**Version 1.0 (9 December 2026).** First public version.
