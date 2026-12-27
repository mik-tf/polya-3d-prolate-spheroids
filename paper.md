---
title: "Pólya's Conjecture for the Dirichlet Laplacian on Three-Dimensional Prolate Spheroids"
description: "A proof that every three-dimensional prolate spheroid satisfies Pólya's inequality for Dirichlet eigenvalues, by separation of variables, Langer-Airy phase bounds, a seven-regime certified cover and a Lean 4 assembly."
author: "Michaël Perreault"
date: "2026-12-20"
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

**Abstract.** Pólya conjectured in 1954 that the Dirichlet eigenvalue counting function of every bounded Euclidean domain lies below the leading Weyl term. We prove this for every three-dimensional prolate spheroid, that is for every eccentricity $e\in[0,1)$. After scaling to unit-ball volume, the claim reads $N_D(\lambda)\le \frac{2}{9\pi}\lambda^{3/2}$ for all $\lambda\ge 0$. The case $e=0$ is the ball, settled by Filonov, Levitin, Polterovich and Sher. For $e>0$ we separate variables in prolate spheroidal coordinates. In the logarithmic radial variable $y=\ln\tanh(\mu/2)$ the radial equation takes the exact form $R''+Q_yR=0$ with no Langer shift, and for azimuthal number $m\ge 1$ the classical flow has no separatrix. A Langer-Airy comparison with certified constants bounds every radial row by its action plus $\frac14$ plus an explicit small error (Theorem A). A matching lower bound places every angular eigenvalue above its semiclassical value (Theorem B). Summed over the torus actions, these give a net inequality whose leading term is a positive multiple of $R^2$, which closes three high-frequency regimes. Faber-Krahn, a transfer from the ball, a needle stack of thin slabs and a compact grid of interval Sturm counts close the remaining finite region. All seven C99 certifiers run in standalone zero-`libm` IEEE-754 directed-rounding interval arithmetic (`0` fused multiply-add instructions, zero `libm.so.6` linkage, byte-identical `-O0` and `-O2` transcripts), and a standalone Lean 4 development checked by `leanchecker` verifies the algebraic Schwarzian cores, discrete Abel bounds and seven-regime cover assembly. Version 2.0 corrects three statements of version 1.1 and upgrades all C99 certificates to standalone zero-libm arithmetic with expanded self-contained proofs; see the Version history.

**Keywords.** Pólya's conjecture; Dirichlet Laplacian; eigenvalue counting function; prolate spheroid; prolate spheroidal wave functions; Langer-Airy approximation; interval arithmetic; Lean 4.

*Version 2.0, 2026-12-20. Concept DOI: https://doi.org/10.5281/zenodo.25026359. This work is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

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
5. *Lean assembly* (Section 7). A Lean 4 development verified by `lake build` and `leanchecker` checks the algebraic Schwarzian cores, discrete Abel summation bounds, inclusion monotonicity, and the exhaustive seven-regime cover over the quarter plane.

Each stage feeds explicit numerical margins into the next, and an independent exact-rational cover check verifies that every boundary between neighbouring regimes overlaps with positive slack.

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
$$\frac{d^2R}{dy^2}+Q_y R=0,\qquad Q_y=c^2\big(s(s+1)-us-\hat\nu^2\big),\qquad u=\frac{\Lambda}{c^2},\quad \hat\nu=\frac mc. \tag{2.3}$$

Throughout this paper, $m\in\mathbb{Z}_{\ge0}$ denotes the integer azimuthal order and $\hat\nu=m/c$ denotes the dimensionless scaled azimuthal ratio appearing in (2.3). When we refer to the spherical Bessel comparison model of order $\nu>0$, we write $\nu$ explicitly; in every prolate spheroidal bound below, the oscillatory phase excess scales inversely with the integer order $m$, namely $\varepsilon_{\rm osc}=C_{\rm osc}/m$.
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

**Lemma 3.2 (the $\Delta$ formula and Schwarzian bounds).** *For $W(z)=\dot y^{-1/2}R(y)$ solving $W''+zW=\Delta(z)W$ with $\frac23 z^{3/2}=\Phi(y)=\int_{y_*}^y\sqrt{Q}\,dy'$, the Olver perturbation is*
$$\Delta(z)=\dot y^{1/2}\frac{d^2}{dz^2}\big(\dot y^{-1/2}\big),$$
*and satisfies the exact identity*
$$-\Delta(z)\,z^{-1/2}\,\frac{dz}{dy}=t_1-t_2,\qquad t_1=\frac{5Q'^2-4QQ''}{16\,Q^{5/2}},\qquad t_2=\frac{5\sqrt Q}{36\,\Phi^2}. \tag{3.1}$$
*Moreover:*
*(i) For the angular equation $S_{ww}+FS=0$ in $w=\mathrm{artanh}\,\eta$, $4FF_{ww}-5F_w^2<0$ (hence $t_1^{\rm ang}>0$) everywhere on the allowed region $t=\eta^2\in[0,t_*)$.*
*(ii) For the radial equation (2.3), changing from $y$ to $\tau=\frac12\ln(s/s_*)$ (with $w=e^{2\tau}-1$, $b=s_*/(s_*+p)\in[0,1]$, $d=s_*/(1+s_*)=gb\in[0,b]$) yields $Q_\tau=w(1+bw)/(1+dw)$ with $4Q_\tau Q_\tau''-5(Q_\tau')^2<0$ (hence $t_1^{(\tau)}>0$) everywhere on $w>0$, and*
$$t_1^{(\tau)}-t_1^{(y)}=\frac{d(w+1)(4-3d+dw)}{4\sqrt w\,(1+bw)^{1/2}(1+dw)^{3/2}}\ge0,\qquad t_2\,dy=t_2\,d\tau,$$
*so $[-\Delta_y]_+ z^{-1/2}\,dz=[t_1^{(y)}-t_2]_+\,dy\le[t_1^{(\tau)}-t_2]_+\,d\tau$ everywhere on the allowed region $y>y_*$.*

*Proof.* Differentiating $z=(\frac32\Phi)^{2/3}$ with $\Phi'=\sqrt Q$ gives $z'=\sqrt{Q/z}$ and $\dot y=\sqrt{z/Q}$; expanding $\dot y^{1/2}\frac{d^2}{dz^2}(\dot y^{-1/2})$ by the chain rule $\frac{d}{dz}=\dot y\frac{d}{dy}$ yields (3.1) identically (verified symbolically with zero residual by `code/polya_3d_prolate_prop34_delta_identity_proof.py`).

For (i), write $F=(1-t)X-m^2$ with $X=\Lambda-c^2t=ac^2>0$ and $t=\eta^2\in[0,t_*)$. Because $-m^2$ is constant in $w$, both $F_w=-2\eta(1-t)(X+c^2(1-t))$ and $F_{ww}$ are independent of $m$. If $F_{ww}\le0$, then $4FF_{ww}-5F_w^2<0$ immediately (the only point with $F_w=0$ is $\eta=0$, where $F_{ww}(0)=-2(\Lambda+c^2)<0$). If $F_{ww}>0$, then $F\le(1-t)X$ gives
$$4FF_{ww}-5F_w^2\le 4(1-t)XF_{ww}-5F_w^2=-4c^4(1-t)^2\Big[a^2(2-t)+2a(1-t)(1-2t)+5t(1-t)^2\Big].$$
For $t\in[0,\frac12]$ every term in the bracket is nonnegative and $a^2(2-t)>0$. For $t\in[\frac12,1)$, multiplying by $2-t>0$ completes the square identically:
$$(2-t)\Big[a^2(2-t)+2a(1-t)(1-2t)+5t(1-t)^2\Big]=\big(a(2-t)+(1-t)(1-2t)\big)^2+(1-t)^2\big(9t(1-t)+(5t-1)\big)>0.$$
This sum-of-squares positivity is verified formally in Lean by `angular_schwarzian_sos_pos`; its radial companion $-((p^2-A)^2+4sA^2)<0$ for $p=s+1>1$, $A<p^2$ is `radial_schwarzian_sos_neg`.

For (ii), setting $u=bw\ge0$ and $v=dw=gu\in[0,u]$ in $Q_\tau=w(1+bw)/(1+dw)$ and differentiating with $d/d\tau=2(1+w)d/dw$ gives
$$t_1^{(\tau)}=\frac{(w+1)(Aw+B)}{4w^{5/2}(1+u)^{5/2}(1+v)^{3/2}},$$
where $A=1+4v+4u^2+2uv+4u^2v+4uv(u-v)+u^2v^2>0$ (using $u\ge v\ge0$) and $B=5+12u+8v+12u^2+18uv+20u^2v+5u^2v^2>0$. Since $dy/d\tau=1/\kappa$ with $\kappa^2=1+s=(1+s_*)(1+dw)$, the action element $\sqrt{Q_\tau}\,d\tau=\sqrt{Q_y}\,dy$ is invariant, so $\Phi$ and $t_2\,d\text{var}$ are unchanged, while the difference $t_1^{(\tau)}-t_1^{(y)}$ simplifies identically to the displayed formula (verified by `code/polya_3d_prolate_tau_y_identity_proof.py`), whose numerator factor $4-3d+dw=(1+dw)+3(1-d)>0$ for $d\in[0,1]$. $\square$

**Lemma 3.3 (Nicholson).** *The function $\pi\sqrt z\,M(-z)^2$ increases on $(0,\infty)$ to the limit $1$.* This follows from Nicholson's integral for $J_\nu^2+Y_\nu^2$ at $\nu=\frac13$ [Wat44, §13.74].

**Proposition 3.4 (oscillatory phase bound).** *Write the solution of $W''+zW=\Delta W$ matching the regular solution in Prüfer form with Airy modulus $M(-z)$ and phase $\Theta(z)$, and let $\omega(z)$ be the Airy phase, $\mathrm{Ai}(-z)=M(-z)\sin\omega(z)$ up to normalization. Then*
$$\Theta(z_{\max})\le\Theta(0)+\omega(z_{\max})-\omega(0)+\pi\,\varepsilon_{\rm osc},$$
*where $\varepsilon_{\rm osc}=C_{\rm osc}/m$ in the prolate radial case (and $\varepsilon_{\rm osc}=C_{\rm osc}^{\rm Bes}/\nu$ for the Bessel model of order $\nu>0$).*

*Proof.* Write $W=M(-z)\,\rho\,\sin\Theta$ against the Airy pair, so that the Prüfer equation reads
$$(\Theta-\omega)'=-\pi\,\Delta(z)\,M(-z)^2\sin^2\Theta .$$
Hence $\Theta(z_{\max})-\Theta(0)-(\omega(z_{\max})-\omega(0))\le\pi\int_0^{z_{\max}}[-\Delta]_+M(-z)^2\,dz$. By Lemma 3.3, $\pi\sqrt z\,M(-z)^2\le1$, so the excess is at most $\frac1\pi\int[-\Delta]_+z^{-1/2}\,dz$. Applying Lemma 3.2(ii), the prolate radial excess is bounded above by $\frac1\pi\int_0^{\infty}[t_1^{(\tau)}-t_2]_+\,d\tau$ multiplied by the scale prefactor $\sqrt{(1-b)/(1-gb)}/m\le 1/m$, where $b,g\in[0,1]$ contain no $m$. On the compact range $w\in[0,K-1]$ (equivalently $\tau\in[0,\frac12\ln K]$) this integral is bounded in standalone zero-`libm` outward-rounded interval quadrature by `code/polya_3d_prolate_osc_cert.c` over the four parameter spaces (Bessel, radial prolate, angular B2 and angular B1), using the closed-form near-turning-point cancellation identity verified by `code/verify_near_zero_identity.py` near $w=0$. Beyond $K$ we drop $t_2\ge0$ and bound $t_1$ directly. For the Bessel model ($b=d=0$), $t_1=(5+w)(w+1)/(4w^{5/2})$ and $d\tau=dw/(2(w+1))$, integrating in closed form to $(3K+2)/(12\pi(K-1)^{3/2})$. For the prolate radial potential, the numerator polynomials $A$ and $B$ of Lemma 3.2(ii) satisfy the exact Bernstein-certified bounds $A\le\frac43(1+u)^{5/2}(1+v)^{3/2}$ and $B\le\frac{21}4(1+u)^{5/2}(1+v)^{3/2}$ for all $u\ge0$ and $g\in[0,1]$ (proved via $u=\sigma/(1-\sigma)$ on $\sigma\in[0,1]$ in `code/polya_3d_prolate_osc_tail_proof.py`). Integrating gives
$$\text{Bessel model: }\frac{3K+2}{12\pi(K-1)^{3/2}},\qquad\text{radial: }\frac{16(K-1)+21}{48\pi(K-1)^{3/2}}.$$
Because neither the compact boxes nor the tail constants depend on $m$, the bounds hold for every real $m>0$. For the radial case the inner part is $0.0536551$ and the tail part $0.0205946$, giving $C_{\rm osc}\le0.0742497384$. $\square$

The certified oscillatory constants are listed in Table 1.

| Problem | Constant | Inner part | Tail part |
|:--|--:|--:|--:|
| Bessel model | $0.0189044975/\nu$ | $0.00825$ | $0.01065$ |
| Radial, $C_{\rm osc}/m$ | $0.0742497384/m$ | $0.05366$ | $0.02059$ |
| Angular B2, $t_*\le\frac13$ | $0.1222454263/I_\theta$ | | |
| Angular B2, $t_*\le\frac18$ | $0.0573968832/I_\theta$ | | |
| Angular B1, $t_*\ge\frac13$ | $0.4765144303/m$ | | |
| Angular B1, $t_*\ge\frac18$ | $0.6164042313/m$ | | |

: Certified oscillatory constants. Here $t_*$ is the angular turning point in $t=\eta^2$, $m$ is the azimuthal order, $\nu$ is the Bessel model order, and $I_\theta$ is the angular action.

For even angular parity the matching at $\eta=0$ uses the Robin parameter $\beta=-1/(4\zeta_0)$, where $\zeta_0$ is the Langer variable at the origin, as detailed in the proof of Theorem B below.

## Forbidden-side windows {#sec.windows}

On the forbidden side the Riccati variable $\alpha=-W'/W$ of the regular solution at the turning point $z=0$ must be bounded from below. Let $\sigma=\dot z_*\tau\ge0$ be the rescaled forbidden-side distance from the turning point, where $q_1=\dot z_*^3$ is the potential slope at the turning point; then $\rho(\sigma)=-(R'/R)/\dot z_*$ satisfies the Riccati equation $\rho'=P(\sigma)-\rho^2$ with $P(\sigma)=|Q|/\dot z_*^2$ and $\rho(\infty)\ge0$. We establish lower comparison profiles $P(\sigma)\ge P_{\rm lb}(\sigma)$ in three versions.

**Lemma 3.5a (Bessel window).** *For the Bessel model of order $\nu>0$, $P(\sigma)=P_{\rm univ}(\sigma;\varepsilon):=(e^{-\varepsilon\sigma}-e^{-2\varepsilon\sigma})/\varepsilon$ with $\varepsilon=2/\dot z_*\le(4/\nu^2)^{1/3}$, which decreases in $\varepsilon$.*

**Lemma 3.5b (radial window).** *For the prolate radial equation (2.3) at any real order $m\ge1$, let $\kappa_*=\cosh\mu_*=\sqrt{1+s_*}$ and $\varepsilon=2\kappa_*/\dot z_*$. Then $\varepsilon\le(4/m^2)^{1/3}$,*
$$P(\sigma)\ge P_{\rm pro}(\sigma;\varepsilon):=\frac1\varepsilon\min\!\Big(g(e^{-\varepsilon\sigma}),\,g\big((1+\tfrac12\varepsilon\sigma)^{-2}\big)\Big),\qquad g(r)=r-r^2,$$
*and $P_{\rm pro}$ decreases in $\varepsilon$. Moreover the turning-point curvature adds a Robin correction $q_2/(10q_1\dot z_*)\ge\varepsilon/10$. A window of fixed width in $s$ fails at large $s_*$: at $s_*=10^{12}$ it gives a ratio of only $0.00143$.*

**Lemma 3.5c (angular window).** *For the angular equation (2.1) in $w=\mathrm{artanh}\,\eta$ with turning point $s_0=\sqrt{t_*}\in(0,1)$, the potential is $F=(t_*-\eta^2)\big[\frac{m^2}{1-t_*}+c^2(1-\eta^2)\big]$, with slope $q_1=\dot z_*^3=2s_0\big[m^2+c^2(1-t_*)^2\big]\ge 2s_0m^2$. On the forbidden side $x=w-w_0\ge0$ ($\theta=\tanh x$, $\sigma=\dot z_*x$),*
*(i) in regime B1, $P(\sigma)\ge P_{\rm univ}(\sigma;2/\dot z_*)$, with Robin curvature correction at least $0$ for $t_*\ge\frac13$ and at least $-(\sqrt2/16)(2/\dot z_*)$ for $t_*\ge\frac18$;*
*(ii) in regime B2, setting $a=s_0\dot z_*$, $P(\sigma)\ge f_1f_2f_3$ where $f_1=a\theta/s_0$, $f_2=1+\frac{1+t_*}{2s_0}\theta\ge1+\theta/(2s_0)$ and $f_3=(1-\theta^2)/(1+s_0\theta)^4$, with curvature correction at least $-1/(10a)$ and bootstrap lower bound $a\ge R_0(t_*)I_\theta^{2/3}$, $R_0(t)=\big[(\pi/\sqrt2)(1-t)/E(t)\big]^{2/3}$.*

*Proof of Lemma 3.5.* All statements hold for every real order $m\ge1$, in particular every integer order of the 3D problem, with $m=1$ verified explicitly. The scalar inequalities below are certified in standalone zero-`libm` upward-rounded C99 by the Lemma 3.5 certificate (Sections A to F; source and JSON listed in Section 11), and all algebraic identities are verified symbolically by the radial and angular window proof scripts in `code/`.

*Rate bound (3.5b).* Factor the radial potential (2.3) as $Q_y=c^2(s-s_*)(s+p)$ with $p-s_*=1-u$, $s_*p=\hat\nu^2$, $\hat\nu=m/c$ and $u=\Lambda/c^2$. By min-max from the $c=0$ Legendre spectrum, $\Lambda\ge m(m+1)\ge m^2$, so $u\ge\hat\nu^2$. The turning-point equation $s_*(s_*+1)=us_*+\hat\nu^2$ rearranges to $(s_*-\hat\nu^2)(s_*+1)=(u-\hat\nu^2)s_*\ge0$, whence $s_*\ge\hat\nu^2$ (formalized in Lean as `radial_turning_point_ge_nu2`). Since $q_1=2c^2s_*(s_*+p)\kappa_*=2c^2(s_*^2+\hat\nu^2)\kappa_*$,
$$\frac{\varepsilon^3m^2}4=\frac{\hat\nu^2(1+s_*)}{s_*^2+\hat\nu^2},\qquad 1-\frac{\varepsilon^3m^2}4=\frac{s_*(s_*-\hat\nu^2)}{s_*^2+\hat\nu^2}\ge0$$
(Lean `radial_turning_point_q1_lb` and `radial_turning_point_q1_from_eq`). Hence $\varepsilon\le(4/m^2)^{1/3}$ uniformly in $c>0$ and $e\in(0,1)$. Section A of the certificate evaluates the ratio on $30$ grid points without cancellation (maximum $0.999999999999998<1$).

*Radial window (3.5a, 3.5b).* On the forbidden side $y=y_*-\tau$ ($\tau\ge0$), since $y=\ln\tanh(\mu/2)$ gives $\sinh(-y)=1/\sinh\mu=s^{-1/2}$ and $\coth\mu_*=\kappa_*/\sqrt{s_*}$, putting $D=\cosh\tau+\kappa_*\sinh\tau$ yields $s/s_*=D^{-2}$ directly. With $x=s/s_*=D^{-2}\in[0,1]$, $(s_*x+p)-(s_*+p)x=p(1-x)\ge0$ gives $(s_*x+p)/(s_*+p)\ge x$ (and Lean's `radial_forbidden_factor_ge` verifies the sharper inequality $(s_*x+p)(s_*+1)\ge x(s_*+p)(s_*x+1)$ with nonnegative slack $(1-x)(s_*^2x+ps_*(1+x)+p)$), whence $P(\sigma)=\frac{(1-x)(s_*x+p)}{\varepsilon(s_*+p)}\ge g(D^{-2})/\varepsilon$ where $g(r)=r-r^2$. Expanding $D=\sum_{n\ge0}c_n\tau^n/n!$ with $c_n=1$ ($n$ even) and $c_n=\kappa_*$ ($n$ odd) and comparing termwise against $e^{\kappa_*\tau}=\sum_{n\ge0}\kappa_*^n\tau^n/n!$ for $\kappa_*\ge1$ yields $1+\kappa_*\tau\le D\le e^{\kappa_*\tau}$. With $x=\varepsilon\sigma=2\kappa_*\tau$, $D^{-2}\in[e^{-x},(1+x/2)^{-2}]$. Since $g''(r)=-2<0$, $g$ attains its minimum on this interval at an endpoint, giving $P(\sigma)\ge P_{\rm pro}(\sigma;\varepsilon)$. Writing $P_{\rm pro}(\sigma;\varepsilon)=\sigma\min(F_1(x),F_2(x))$ with $F_1(x)=(e^{-x}-e^{-2x})/x$ and $F_2(x)=g((1+x/2)^{-2})/x=(y+1)/(2y^4)$ ($y=1+x/2$), $F_2$ is manifestly decreasing and $x^2F_1'(x)=e^{-2x}[(2x+1)-(x+1)e^x]<0$ (since $(x+1)e^x\ge(x+1)(1+x)=1+2x+x^2>1+2x$). Thus $P_{\rm pro}$ decreases in $\varepsilon$. Finally, at the turning point the curvature ratio $q_2/q_1=\big[s_*(s_*+p)+2(p+3s_*)(s_*+1)\big]/\big[\kappa_*(s_*+p)\big]$ satisfies
$$\frac{q_2}{q_1}-2\kappa_*=\frac{5s_*^2+s_*p+4s_*}{\kappa_*(s_*+p)}\ge0,$$
so the Langer curvature shift $-z''/(2z'^2)=q_2/(10q_1\dot z_*)$ is at least $2\kappa_*/(10\dot z_*)=\varepsilon/10$. Section B of the certificate verifies the slack identity on $75$ points (gap $1.0\times10^{-10}$) and the sign of the $F_1'$ numerator (maximum $-1.50\times10^{-6}<0$).

*Angular window (3.5c).* In $w=\mathrm{artanh}\,\eta$, $(1-\eta^2)\frac{d}{d\eta}=\frac{d}{dw}$, so (2.1) becomes $S_{ww}+FS=0$ with $F=(t_*-\eta^2)\big[\frac{m^2}{1-t_*}+c^2(1-\eta^2)\big]$. At $w_0=\mathrm{artanh}\,s_0$ ($s_0=\sqrt{t_*}$), direct differentiation gives $F_w(w_0)=-q_1$ with $q_1=\dot z_*^3=2s_0[m^2+c^2(1-t_*)^2]$ and
$$F_{ww}(w_0)=2m^2(3t_*-1)+2c^2(1-t_*)^2(7t_*-1).$$
For $x=w-w_0\ge0$, $\theta=\tanh x$, $\eta=(s_0+\theta)/D$ with $D=1+s_0\theta$, setting $\mu=m^2/[m^2+c^2(1-t_*)^2]\in[0,1]$ and $R=(1-\theta^2)/D^2\in(0,1]$ gives the exact identity
$$\frac{|F(w_0+x)|}{q_1}=\frac{\theta}{D^2}\Big(1+\frac{1+t_*}{2s_0}\theta\Big)\big[\mu+(1-\mu)R\big]\ge G_0(\theta;s_0):=\frac{\theta(1-\theta^2)}{D^4}\Big(1+\frac{1+t_*}{2s_0}\theta\Big),$$
since $1-R=(D^2-1+\theta^2)/D^2\ge0$ makes $\mu=0$ worst.
For B1, rewriting $1+\frac{1+t_*}{2s_0}\theta=1+\frac{\theta}{2s_0}+\frac{s_0\theta}{2}$ shows its $s_0$-derivative is $\theta(s_0^2-1)/(2s_0^2)\le0$ on $(0,1]$, while $D=1+s_0\theta$ increases in $s_0$; hence $G_0(\theta;s_0)\ge G_0(\theta;1)=\theta(1-\theta)/(1+\theta)^2=(e^{-2x}-e^{-4x})/2$. Multiplying by $\dot z_*$ yields $P(\sigma)\ge P_{\rm univ}(\sigma;2/\dot z_*)$.
For B2, putting $a=s_0\dot z_*$ yields $\dot z_*G_0=f_1f_2f_3$ identically, with $f_1=a\theta/s_0=\sigma\tanh(y)/y$ ($y=s_0\sigma/a$, decreasing in $s_0$ and increasing in $a$), $f_2\ge1+\tanh(s_0\sigma/a)/(2s_0)$ (decreasing in $s_0$ and $a$), and $f_3=(1-\theta^2)/(1+s_0\theta)^4$ (decreasing in $\theta$ and $s_0$).
For the curvature correction, $\mathrm{corr}=F_{ww}(w_0)/(10q_1\dot z_*)=[\mu(3t_*-1)+(1-\mu)(7t_*-1)]/(10a)$. Since $3t_*-1\ge-1$ and $7t_*-1\ge-1$, $\mathrm{corr}\ge-1/(10a)$ for all $t_*\in(0,1)$ (B2). For $t_*\ge\frac13$ both coefficients are nonnegative, so $\mathrm{corr}\ge0$. For $t_*\ge\frac18$, $3t_*-1\ge-\frac58$ and $7t_*-1\ge-\frac18$, while $s_0\ge\frac1{2\sqrt2}$, giving $\mathrm{corr}\ge-\frac58/(10\frac1{2\sqrt2}\dot z_*)=-\frac{\sqrt2}{16}(2/\dot z_*)$. Finally, $q_1\ge2s_0m^2$ gives $\dot z_*^3\ge(2/\sqrt3)m^2$ for $t_*\ge\frac13$ and $\dot z_*^3\ge(2/7)m^2$ for $t_*\ge\frac18$.

*Bootstrap.* Comparing the angular action $I_\theta=\frac2\pi\int_0^{w_0}\sqrt{F(w)}\,dw$ against the turning-point slope gives $I_\theta\le\frac{\sqrt2}{\pi(1-t_*)}a^{3/2}E(t_*)$, where $E(t)=\int_0^1\sqrt{(1-u^2)/(1-tu^2)}\,du$, and therefore $a\ge R_0(t_*)\,I_\theta^{2/3}$ with $R_0(t)=[(\pi/\sqrt2)(1-t)/E(t)]^{2/3}$ decreasing in $t$. Section D of the certificate bounds $E$ by an upper left Riemann sum ($N=4096$, integrand decreasing in $u$), giving $E(\frac18)\le0.798407$ and $E(\frac13)\le0.823233$, hence $R_0(\frac18)\ge1.809724$ and $R_0(\frac13)\ge1.479156$. Combined with the non-circular floors of Lemma 3.7, this yields $a\ge1.928354$ for $t_*\le\frac18$ and $a\ge1.517570$ for $t_*\le\frac13$.

*The order $m=1$.* Section F of the certificate checks the radial rate bound at $m=1$ on $36$ points with $u\ge2\hat\nu^2$, confirming $\varepsilon\le4^{1/3}=1.587401$, $\dot z_*\ge1.049115$ and $2/\dot z_*\le1.906369<2$. $\square$

**Lemma 3.6 (discrete Riccati).** *Integrating the Riccati inequality step by step across the window with directed rounding gives a certified lower bound $\rho_{\rm lb}(\varepsilon)$ for $\alpha$, and the curvature of the window boundary adds a Robin term at least $\varepsilon/10$.* Hence for an $\varepsilon$ bin $[\varepsilon_{\rm lo},\varepsilon_{\rm hi}]$,
$$\alpha\ \ge\ \alpha_{\rm lb}:=\rho_{\rm lb}(\varepsilon_{\rm hi})+\varepsilon_{\rm lo}/10 .$$

*Proof.* The Riccati variable satisfies $\rho'=P-\rho^2$ across the window. Let $r$ be piecewise linear with nodes $r_i$ and step $h$, and require on each slab
$$\frac{r_{i+1}-r_i}h\le\inf_{\rm slab}P(\cdot;\varepsilon_{\rm hi})-\max(r_i,r_{i+1})^2 .$$
Then $w=\rho-r$ satisfies $w'\ge-(\rho+r)w$ with $w\ge0$ at the start, so $\rho\ge r$ throughout by Gronwall. Since $P$ decreases in $\varepsilon$, the bound at $\varepsilon_{\rm hi}$ is valid on the whole bin, and the Robin term of Lemma 3.5 adds $\varepsilon_{\rm lo}/10$. Finally $\mathrm{lead}=\arctan(b/a)/\pi$ with $d(b/a)/d\alpha=-W/a^2$ and Wronskian $W=1/\pi>0$, so $\mathrm{lead}$ decreases in $\alpha$ and its value at $\alpha_{\rm lb}$ is an upper bound.

All of this is evaluated in `code/polya_3d_prolate_lemma36_riccati_cert.c` in standalone zero-`libm` upward rounding via `code/iv_zerolibm.h`, using only hardware $+,-,\times,/,\sqrt{\ }$: $\exp$ by argument scaling and a $30$-term Taylor series, $\arctan$ by a $220$-term series, and $\Gamma(\frac13)\in[2.678938534707163,2.678938534707970]$ by Stirling's series, which gives $\alpha_{\rm Airy}\in[0.729011132947105,0.729011132947546]$. The Bessel profile uses $31$ bins (minimum $\alpha_{\rm lb}$ $0.29365$, maximum lead $0.0767155$), the prolate profile $210$ bins (minimum $0.3116685$, maximum lead $0.0724235$), and every tail bin has lead at most $-0.0085303$. No bin is uncovered and no step size had to be reduced.

For the small orders the certificate evaluates every quantity at $m=1,\dots,9$ explicitly, with $\varepsilon_{\rm hi}(m)=(4/m^2)^{1/3}$ in the radial case and $\varepsilon_{\rm hi}=2/\dot z_*$, $t_{\rm cut}=\frac13$ in the angular case B1. Table 2 lists the values; here $\varepsilon_a^\#=\varepsilon_a+\frac1{4m}$. $\square$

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

: Small order allowances certified by the Lemma 3.6 certificate. For $m=1$ the angular allowance comes from B1 ($b_1=1.205017$, with $2/\dot z_*\le1.906369$); the B2 value $b_2=0.273357$ uses $I_\theta\ge1.226643$ and $a\ge1.527482$. The Bessel model value at $m=1$ is $0.090739$.

These small-order allowances feed directly into the small-$m$ error sum $\mathrm{err}_{\rm sm}$ of Section 5.2, while for $m\ge10$ the uniform bounds $\varepsilon_r(10)$ and $\varepsilon_a^\#(10)$ govern the high-frequency regimes.

## Theorem A: radial rows {#sec.thmA}

Define, for $\alpha\ge0$,
$$\mathrm{lead}(\alpha)=\frac1\pi\arctan\frac{-\mathrm{Ai}'(0)-\mathrm{Ai}(0)\,\alpha}{\mathrm{Bi}'(0)+\mathrm{Bi}(0)\,\alpha},$$
with the principal branch. The denominator is positive for $\alpha\ge0$. The function $\mathrm{lead}$ decreases in $\alpha$ and vanishes at $\alpha_{\rm Airy}=-\mathrm{Ai}'(0)/\mathrm{Ai}(0)=0.729011\ldots$

```{=latex}
\renewcommand{\thetheorem}{A}
\begin{theorem}[radial rows]\label{thm:A}
```

*Fix $m\ge1$, $c>0$, and $\Lambda\ge m^2$ such that the turning point satisfies $y_*<y_{\max}$. Let $z_{\max}=z(y_{\max})$. Then the regular solution of (2.3) has*
$$n_{\rm rad}\le\Big\lfloor\frac1\pi\cdot\frac23z_{\max}^{3/2}+\frac14+\mathrm{lead}+\varepsilon_{\rm osc}\Big\rfloor$$
*zeros in $(-\infty,y_{\max}]$, where $\frac23z_{\max}^{3/2}=\int_{y_*}^{y_{\max}}\sqrt{Q_y}\,dy$, $\mathrm{lead}=\max(0,\mathrm{lead}(\alpha_{\rm lb}))$ over the $\varepsilon$ bin of the turning point, and $\varepsilon_{\rm osc}=C_{\rm osc}/m$. If $y_*\ge y_{\max}$ then $n_{\rm rad}=0$.*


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

At the turning point the regular solution has Riccati variable at least $\alpha_{\rm lb}$ by Lemma 3.6. A pure $\mathrm{Ai}$ solution has initial phase $\Theta(0)=\arctan(1/\sqrt3)=\pi/6$. Mixing in $\mathrm{Bi}$ with the ratio fixed by $\alpha$ moves the phase by at most $\pi\cdot\mathrm{lead}$, so $\Theta(0)\le\pi/6+\pi\,\mathrm{lead}$. Proposition 3.4 propagates this to $z_{\max}$ with error at most $\pi C_{\rm osc}/m$. The Airy phase satisfies $\omega(z)-\omega(0)\le\frac23z^{3/2}+\frac\pi4-\frac\pi6$ by Lemma 3.3. Since $\Theta'=1/(\pi M^2)>0$, each multiple of $\pi$ is crossed exactly once, and each crossing is a zero of $R$.

```{=latex}
\end{proof}
```

**Certification of the lead term.** On $\varepsilon\in[0,8]$ we use $210$ bins evaluated in standalone zero-`libm` interval arithmetic. The minimum of $\alpha_{\rm lb}$ over the bins is $0.3116685$. The maximum of $\mathrm{lead}$ is $0.0724235<0.08$, and every bin has $\mathrm{lead}<\frac1{10}$. For $\varepsilon\ge8$ we have $\alpha\ge0.80>0.729011$ and $\mathrm{lead}\le-0.0085303$, which is clamped to $0$. In the regime bounds we use the maximum of $\mathrm{lead}$ over all bins whose lower end lies below $(4/m^2)^{1/3}$, clamped at $0$, plus $C_{\rm osc}/m$. We write $\varepsilon_r(m)$ for this total radial error.

## Theorem B: angular eigenvalues {#sec.thmB}

For $\Lambda>m^2$ let $I_{\rm cl}(\Lambda;m^2)$ be the classical angular action,
$$I_{\rm cl}(\Lambda;m^2)=\frac1\pi\int\frac{\sqrt{(\Lambda-c^2\eta^2)(1-\eta^2)-m^2}}{1-\eta^2}\,d\eta,$$
taken over the allowed interval $(-\eta_*,\eta_*)$, where $\eta_*=\sqrt{t_*}\in(0,1)$ is the positive turning point of $F(\eta)=(1-\eta^2)(\Lambda-c^2\eta^2)-m^2$. In $w=\mathrm{artanh}\,\eta$, $I_{\rm cl}=\frac2\pi\int_0^{w_0}\sqrt{F(w)}\,dw=:I_\theta$.

```{=latex}
\renewcommand{\thetheorem}{B}
\begin{theorem}[angular eigenvalues]\label{thm:B}
```

*For every $m\ge1$, $l\ge0$ and $c>0$,*
$$I_{\rm cl}\big(\Lambda_{m,l}(c^2);m^2\big)\ \ge\ l+\frac12-\varepsilon_a(m),$$
*with the explicit allowance $\varepsilon_a(m)$ certified below (Table 2 for $m=1,2,3$, and $\varepsilon_a(m)\le\max(b_1(m),b_2(m),0.0463)$ for $m\ge4$).*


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

By symmetry of $F(w)$ under $w\mapsto-w$, the $l$-th eigenfunction $S_{m,l}$ is even if $l=2k$ ($k\ge0$) and odd if $l=2k+1$ ($k\ge0$), with exactly $k$ interior zeros in $(0,w_0)$ in both cases. We treat $l=0$ ($k=0$ even) separately by an explicit Riccati trial function and all excited states $l\ge1$ by Langer-Airy comparison on the half-line $[0,w_0]$.

*Step 1: parity matching and phase inversion for $l\ge1$.* Apply Lemma 3.1 to $S_{ww}+FS=0$ on $[0,w_0]$ with Langer variable $\zeta(w)$ defined by $\frac23\zeta^{3/2}=\int_w^{w_0}\sqrt{F}\,dw'$ ($\zeta(w_0)=0$, $\zeta_0:=\zeta(0)=(\frac{3\pi}{4}I_\theta)^{2/3}$), and $W(\zeta)=\dot w^{-1/2}S$, $\dot w=-dw/d\zeta>0$. At the turning point $\zeta=0$, Lemma 3.6 bounds the forbidden-side Riccati ratio $\alpha=-W'(0)/W(0)\ge\alpha_{\rm lb}$, giving $\Theta(0)\le\frac\pi6+\pi\,\mathrm{lead}(\alpha_{\rm lb})$. By Proposition 3.4 and Lemma 3.2(i), the Prüfer phase at the origin obeys
$$\Theta(\zeta_0)\le\frac\pi2\,I_\theta+\frac\pi4+\pi\big(\mathrm{lead}(\alpha_{\rm lb})+\varepsilon_{\rm osc}^{\rm half}\big),$$
where $\varepsilon_{\rm osc}^{\rm half}$ bounds $\frac1\pi\int_0^{w_0}[t_1^{\rm ang}-t_2^{\rm ang}]_+\,dw$ from Table 1.
For an **odd** state ($l=2k+1$), $S(0)=0$ forces $W(\zeta_0)=0$, so $\Theta(\zeta_0)=(k+1)\pi$, which rearranges immediately to
$$I_\theta\ge 2k+\frac32-2\big(\mathrm{lead}(\alpha_{\rm lb})+\varepsilon_{\rm osc}^{\rm half}\big)=l+\frac12-2\big(\mathrm{lead}(\alpha_{\rm lb})+\varepsilon_{\rm osc}^{\rm half}\big).$$
For an **even** state ($l=2k$, $k\ge0$), $S'(0)=0$ transforms via $W=\dot w^{-1/2}S$ and $F_w(0)=0$ into the exact Robin condition
$$\frac{W'(\zeta_0)}{W(\zeta_0)}=-\frac12\frac{\ddot w(\zeta_0)}{\dot w(\zeta_0)}=-\frac1{4\zeta_0}=:\beta<0.$$
By Lemma 3.3, $\pi\sqrt{\zeta}M(-\zeta)^2$ is strictly increasing on $(0,\infty)$, so logarithmic differentiation gives $M'(\zeta_0)/M(\zeta_0)>-1/(4\zeta_0)=W'(\zeta_0)/W(\zeta_0)$. Since $W'/W=M'/M+\cot\Theta/(\pi M^2)$, this forces $\cot\Theta(\zeta_0)<0$ and hence $\Theta(\zeta_0)>(k+\frac12)\pi$ for every $k\ge0$ (including $l=0$), rearranging to
$$I_\theta\ge 2k+\frac12-2\big(\mathrm{lead}(\alpha_{\rm lb})+\varepsilon_{\rm osc}^{\rm half}\big)=l+\frac12-2\big(\mathrm{lead}(\alpha_{\rm lb})+\varepsilon_{\rm osc}^{\rm half}\big).$$
Thus in both parities, for every $l\ge1$ (and also $l=0$ in Regime B1), $\varepsilon_a(m)\le 2(\mathrm{lead}(\alpha_{\rm lb})+\varepsilon_{\rm osc}^{\rm half})$.

*Step 2: B1 and B2 regime split ($l\ge1$).* We split by the turning point $t_*=\eta_*^2\in(0,1)$ at $t_{\rm cut}=\frac13$ (for $m\ge1$) and also at $t_{\rm cut}=\frac18$ (for $m\ge4$, where sharper bounds tighten HF1 to HF3):

* *Regime B1 ($t_*\ge t_{\rm cut}$, polar caps):* Lemma 3.5c(i) gives $P(\sigma)\ge P_{\rm univ}(\sigma;2/\dot z_*)$ with $\dot z_*^3\ge(2/\sqrt3)m^2$ for $t_*\ge\frac13$ (hence $2/\dot z_*\le1.906369/m^{2/3}<2$ for all $m\ge1$) and $\dot z_*^3\ge(2/7)m^2$ for $t_*\ge\frac18$ (hence $2/\dot z_*\le1.40$ for all $m\ge4$). Lemma 3.6 certifies $\alpha_{\rm lb}$ across $20$ intervals on $[0,2]$ for $t_*\ge\frac13$ (curvature term $0$) and $17$ intervals on $[0,1.40]$ for $t_*\ge\frac18$ (curvature term $-(\sqrt2/16)\varepsilon_{\rm hi}$). Table 1 gives $\varepsilon_{\rm osc}^{\rm half}\le0.4765144303/m$ ($t_*\ge\frac13$) and $0.6164042313/m$ ($t_*\ge\frac18$).
* *Regime B2 ($t_*\le t_{\rm cut}$, equatorial band):* Lemma 3.7 (proved independently below, using no Langer-Airy input) supplies the non-circular action floors $I_\theta\ge1.039208$ ($t_*\le\frac13$, certificate floor $1.032031$) and $I_\theta\ge1.099921$ ($t_*\le\frac18$, certificate floor $1.095194$). By Lemma 3.5c(ii), the bootstrap threshold $R_0(t)=\big[\pi(1-t)/(\sqrt2E(t))\big]^{2/3}$ ($R_0(\frac13)\ge1.479156$, $R_0(\frac18)\ge1.809724$) enforces $a=s_0\dot z_*\ge R_0(t_{\rm cut})I_\theta^{2/3}\ge1.517570$ ($t_*\le\frac13$) and $a\ge1.928354$ ($t_*\le\frac18$). Lemma 3.6 certifies $\alpha_{\rm lb}=\rho_{\rm lb}-1/(10a_{\rm lo})$ across $11$ intervals on $[1.35,15]$ ($t_*\le\frac13$), $9$ intervals on $[1.80,15]$ ($t_*\le\frac18$), and the tail $a\ge15$, while Table 1 gives $\varepsilon_{\rm osc}^{\rm half}\le0.1222454263/I_\theta$ ($t_*\le\frac13$) and $0.0573968832/I_\theta$ ($t_*\le\frac18$).

*Step 3: the bottom angular state ($l=0$).* For $l=0$ the state has no interior zero, so we bypass Langer-Airy comparison with a direct Riccati lower bound. Under $\eta=\sin\phi$ ($\phi\in(-\frac\pi2,\frac\pi2)$) and the Liouville transform $S(\eta)=u(\phi)\cos^{-1/2}\phi$, equation (2.1) becomes exactly
$$-u''+Vu=\Big(\Lambda+\frac14\Big)u,\qquad V(\phi)=c^2\sin^2\phi+\frac{m^2-\frac14}{\cos^2\phi}.$$
Define the Riccati trial function
$$w(\phi)=\alpha\tan\phi+\beta\sin\phi\cos\phi,\qquad \alpha=m+\frac12,\quad \beta=\sqrt{\Big(m+\frac32\Big)^2+c^2}-\Big(m+\frac32\Big)\ge0.$$
Because $\beta$ solves $\beta^2+(2m+3)\beta=c^2$, direct expansion gives the exact factorization identity
$$V(\phi)+w'(\phi)-w(\phi)^2=\alpha^2+\beta+\beta^2\sin^4\phi\ge\Big(m+\frac12\Big)^2+\beta.$$
The script `code/polya_3d_prolate_bottom_state_identity_proof.py` verifies this identity symbolically with zero residual.
Integrating $(u'+wu)^2\ge0$ by parts on $(-\frac\pi2,\frac\pi2)$ (boundary terms vanish because $u=O(\cos^{m+1/2}\phi)$ and $w=O(\cos^{-1}\phi)$) gives $\Lambda_{m,0}+\frac14\ge\alpha^2+\beta$, hence
$$\Lambda_{m,0}\ge m(m+1)+\beta\implies E:=\Lambda_{m,0}-m^2\ge\sqrt{\Big(m+\frac32\Big)^2+c^2}-\frac32.$$
Rewriting the angular action in $\phi$ as $I_{\rm cl}=\frac1\pi\int_{-\phi_*}^{\phi_*}\sqrt{E-c^2\sin^2\phi-m^2\tan^2\phi}\,d\phi$, whenever $\sin^2\phi_*\le\frac18$ (equivalently $\phi_*\le\phi_{\rm ref}=\arcsin(1/\sqrt8)$, where $\tan^2\phi/\phi^2\le K:=\tan^2\phi_{\rm ref}/\phi_{\rm ref}^2\le1.0939682$ since $\tan\phi/\phi$ increases on $(0,\frac\pi2)$), we have $c^2\sin^2\phi+m^2\tan^2\phi\le(c^2+Km^2)\phi^2$, and evaluating the semicircle integral yields
$$I_{\rm cl}(\Lambda_{m,0};m^2)\ge\frac{E}{2\sqrt{c^2+Km^2}}\ge\frac{\sqrt{(m+\frac32)^2+c^2}-\frac32}{2\sqrt{c^2+Km^2}}=:I_{\rm lb}(m,c).$$
This covers $t_*=\sin^2\phi_*\le\frac18$ (Regime B2). For $t_*>\frac18$ (Regime B1), Step 1's even-parity bound $\Theta(\zeta_0)>\frac\pi2$ for $k=0$ and Step 2's B1 estimate apply directly, giving allowance at most $b_1(m)$. Minimizing $I_{\rm lb}(m,c)$ over $c\ge0$ in outward-rounded interval arithmetic (`code/polya_3d_prolate_hf_iv_cert.py`, `k0_riccati_Ilb_min`) gives $\min_{c\ge0}I_{\rm lb}(m,c)\ge0.45373$ for all $m\ge4$ (attained at $m=4$), so the $l=0$ allowance is at most $\frac12-0.45373<0.0463$ for every $m\ge4$. For $m\le3$ the trivial bound $I_{\rm cl}\ge0$ gives allowance at most $\frac12$, which is already below the B1 allowances in Table 2.

```{=latex}
\end{proof}
```

**Lemma 3.7 (angular action floor).** *Let $m>0$, $c\ge0$, and let the angular state have at least one interior node on the allowed side ($k\ge1$, or $l\ge1$ with $S(0)=0$ when odd). Then $I_\theta\ge\frac2\pi(2.262)\,J(t_{\max},1)$, where*
$$J(t,1)=\frac{\sqrt t}{\mathrm{artanh}\sqrt t}\int_0^1\sqrt{\frac{1-s^2}{1-ts^2}}\,ds .$$
*In particular $I_\theta\ge1.039208$ for $t_*\le\frac13$ and $I_\theta\ge1.099921$ for $t_*\le\frac18$.*

*Proof.* In $x=\mathrm{artanh}\,\eta$ the angular equation becomes $S''+F\,S=0$ with $F=F(0)(1-s^2)(1-\sigma t_*s^2)$, $s=\eta/\eta_*$, $\sigma\in[0,1)$. Put $a=x_*\sqrt{F(0)}$, where $x_*=\mathrm{artanh}\,\eta_*$ is the turning point. (i) Since $l\ge1$, either $S(0)=0$ (odd) or $S$ has a zero in $(0,x_*)$ (even, $k\ge1$), so restricting $S$ to a nodal interval and rescaling to $[0,1]$ yields a nonzero trial function $\phi\in H^1(0,1)$ with $\phi(0)=0$ and $\int_0^1(\phi'^2-a^2(1-u^2)\phi^2)\,du\le0$. (ii) Let $v$ solve $v''+A^2(1-u^2)v=0$, $v(0)=0$, $v'(0)=1$. For $A=2.262$ we have $\pi/A\ge1.388856>1$, so Sturm comparison with $\sin(Au)$ gives $v>0$ on $(0,1]$, and the certificate gives $v'(1;A)=0.000733>0$. Picone's identity $\int_0^1(\phi'^2-A^2(1-u^2)\phi^2)\,du=\int_0^1(\phi'-\frac{v'}{v}\phi)^2\,du+\frac{v'(1)}{v(1)}\phi(1)^2>0$ shows that the quadratic form in (i) is strictly positive for $a\le A$, hence $a>A$. (iii) Then $I_\theta=\frac2\pi\,a\,J(t_*,\sigma)\ge\frac2\pi A\,J(t_{\max},1)$, since $J$ decreases in $\sigma$ and $t$. The standalone zero-`libm` certificate `code/polya_3d_prolate_lemma37_angular_floor_cert.c` evaluates $v'(1;A)$ by a power series with $N=40$ terms and tail at most $10^{-12}$ (the probe $A=2.2632$ gives a negative value, showing $2.262$ is nearly sharp), and bounds $J$ from below on $1024\times65536$ slabs, giving $J\ge0.721655$ for $t\le\frac13$ and $J\ge0.763816$ for $t\le\frac18$. All steps hold for real $m>0$, so $m=1$ is included. $\square$

## Rounding and trust {#sec.trust}

All seven C99 certifiers in `code/` run in **standalone zero-`libm` IEEE-754 directed-rounding interval arithmetic** via the shared header `code/iv_zerolibm.h`. Rounding modes (`FE_UPWARD`, `FE_DOWNWARD`, `FE_TONEAREST`) are controlled directly via `x86_64` SSE MXCSR and x87 control-word instructions (`stmxcsr`/`ldmxcsr`, `fnstcw`/`fldcw`), square roots use hardware `sqrtsd` with 1-ulp bit verification, and every elementary function used across the suite ($\exp$, $\log$, $\sinh$, $\cosh$, $\mathrm{asinh}$, $\sin$, $\cos$, $\arctan$, $\mathrm{atan2}$, cube roots and $n$-th roots) is implemented from range-reduced Taylor polynomials with explicit outward-rounded remainder intervals or verified monotonicity inversion, with zero calls to `libm`. In particular, version 2.0 removes the 64-ulp glibc `sin`/`cos`/`sinh`/`cosh`/`atan2` assumption of version 1.1 from the compact-grid regime certifier `code/polya_3d_prolate_certify.c` as well as every residual `libm` link from the other six C99 programs.

Every binary is compiled by `code/build_certs.sh` with `-std=c99 -frounding-math -fno-fast-math -ffp-contract=off -mno-fma -fno-builtin` and **no `-lm` flag** at both `-O0` and `-O2`. For all seven sources at both optimization levels, the build script and the cover check verify:

* `readelf -d` reports zero `libm.so.6` dependency (`libm=0`; only `libc.so.6`, plus `libgomp.so.1` for the three OpenMP binaries);
* `objdump -d` reports zero fused multiply-add instructions (`FMA=0`);
* `-O0` and `-O2` executions produce byte-identical stdout and JSON transcripts (`cmp -s` and matching SHA-256 digests).

Six of the seven full C99 certificates (`lemma35`, `lemma36`, `lemma37`, `defect`, the $34$-strip $27676$-box total-variation sweep `tv_cert`, and the six-constant oscillatory sweep `osc_cert`) were re-executed completely in standalone zero-`libm` arithmetic, reproducing the pinned JSON outputs (tightening `Gamma(1/3)` and `alpha_airy` in `lemma36` by $1$ ulp and matching the other five byte-for-byte). For the seventh binary (`code/polya_3d_prolate_certify.c`), the standalone zero-`libm` build passes the $8$-point `--selftest` (`-O0 == -O2` byte-identical, reproducing all $8$ integer $N_{\rm ub}$ counts and cross-checked against `mpmath.iv`), full strip $26$ ($1835$ boxes on $[9.86,5329.0]$) and delta band $4$ ($128$ boxes on $[7056.0,7225.0]$), matching the archived version 1.1 compact-grid JSONs (whose $64$-ulp glibc enclosures are strictly wider than the few-ulp zero-`libm` enclosures). The remaining Python interval certificates (`polya_3d_prolate_lemmas12_cert.py`, `polya_3d_prolate_endpoints_cert.py`, `polya_3d_prolate_hf_iv_cert.py`) use outward-rounded $30$-to-$50$-digit `mpmath.iv` arithmetic, and every Pillar 1 constant and $8$-point compact-grid sample is cross-checked across both independent interval implementations. The order $m=1$ is evaluated explicitly in every lemma certificate.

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

**The $m=0$ row of the ball.** We also need a direct count for the axisymmetric row. Up to $X_{\rm split}=45$ we enclose the $242$ relevant eigenvalues directly, with minimum gap $0.23370$. For $l=1$ the roots of $\tan r=r$ satisfy $r_{1,k}>k\pi+\frac\pi3$. For $l\ge2$, let $g_X(\nu)=G_{X^2}(\nu)$ be the continuous Bessel phase function (strictly decreasing and convex in $\nu$, with $g_X'(\nu)=-\frac1\pi\arccos(\nu/X)\ge-\frac12$) and $h_B(y)=g_X^{-1}(y)$ its convex decreasing inverse; applying the midpoint inequality on $[k-\frac34,k+\frac14]$ ($k\ge1$) yields
$$\begin{aligned}
\sum_{l\ge2}\Big\lfloor g_X\Big(l+\frac12\Big)+\frac14\Big\rfloor
&= \sum_{k\ge1}\Big\lfloor h_B\Big(k-\frac14\Big)-\frac32\Big\rfloor_+ \\
&\le \int_{1/4}^\infty\Big(h_B(y)-\frac32\Big)_+dy \\
&= \frac{X^2}{8}-\int_0^{3/2}g_X(\nu)\,d\nu-\int_0^{1/4}\Big(h_B(y)-\frac32\Big)_+dy.
\end{aligned}$$
Beyond $X_{\rm split}$, inequality (3.2) of [FLPS23] applies directly with $\varepsilon_r=0$ and $\delta_B=\frac14$, and the height $h_B(\frac14)\ge41.85>\frac32$. The resulting upper envelope for the excess is at most $-3.01150$ at $X=45$, with derivative at most $-0.087346$, and is concave in $X$, so it stays negative for all $X\ge45$.

## The needle stack, $\rho\le\frac1{50}$, $x\le500$ {#sec.needle}

For very thin spheroids we slice $E_\rho$ by $32$ planes perpendicular to the axis. Dirichlet-Neumann bracketing bounds $N_D(\lambda;E_\rho)$ by the sum of Neumann counts on the slabs, and each slab lies in a cylinder over a disk of radius at most $b$ times the local profile. The disk eigenvalues enter in the scaled variable $x=b^2\lambda$, starting from $j_{0,1}^2=5.78318548$. On $x\in[5.78,500]$ we use $61$ distinct disk eigenvalue values (multiplicity $115$) and $224$ subintervals in $x$. The minimum margin $W-N$ over all of them is $0.63517687$.

# Pillar 3: the high-frequency regimes {#sec.p3}

## The action-area lemma {#sec.action}

For $m>0$ let $h_m(I_\theta)$ be the radial action $\frac1\pi\int_{\mu_*}^{\mu_0}\sqrt{Q_{\rm rad}}\,d\mu$ at energy $R^2$ as a function of the angular action $I_\theta=I_{\rm cl}(\Lambda;m^2)$ on $[0,I_{\max}(m)]$, extended by $0$ above $I_{\max}(m)$, where $I_{\max}(m)$ is the angular action at $\Lambda_{\max}(m)=a^2R^2-(e^2/\rho^2)m^2$. By Fubini's theorem in cylindrical coordinates $(r,x_3)$, the phase-space area in the $(I_\theta,h_m)$ plane at fixed $m\in[-bR,bR]$ equals
$$A(m)=\int_0^{I_{\max}(m)}h_m(I_\theta)\,dI_\theta=\frac1{4\pi}\int_{|m|/R}^bw(r)\Big(R^2-\frac{m^2}{r^2}\Big)dr,\qquad w(r)=2a\sqrt{1-r^2/b^2},$$
extended by $0$ for $|m|>bR$. Integrating over $m\in(-bR,bR)$ yields the continuous Weyl integral
$$\int_{-bR}^{bR}A(m)\,dm=\frac{R^3}{3\pi}\int_0^b2ar\sqrt{1-r^2/b^2}\,dr=\frac2{9\pi}R^3.$$
On $(0,bR)$, differentiating $A(m)$ gives $A'(m)=-\frac{m}{2\pi}\int_{m/R}^bw(r)\,r^{-2}\,dr<0$ and, after integrating by parts with $w(b)=0$, $A''(m)=\frac{a}{\pi b}\arccos(\frac{m}{bR})>0$, with $A'(0^+)=-aR/\pi$ and $A'(bR^-)=0$. Thus $A$ is even, $C^1$ on $(0,\infty)$, and convex on $[0,\infty)$. By Jensen's midpoint inequality on $[m-\frac12,m+\frac12]$ ($m\ge1$), $A(m)\le\int_{m-1/2}^{m+1/2}A(t)\,dt$, whence
$$A(0)+2\sum_{m\ge1}A(m)\le\int_{-bR}^{bR}A(t)\,dt+\Big(A(0)-\int_{-1/2}^{1/2}A(t)\,dt\Big)\le\frac2{9\pi}R^3+\frac{aR}{4\pi},$$
since $|A'(t)|\le aR/\pi$ implies $A(0)-A(t)\le(aR/\pi)|t|$. On the boundary, $I_{\max}(m)$ decreases on $[0,bR]$ with $I_{\max}(0)=\frac2\pi E(e)\,aR\le aR$ and $2\int_0^{bR}I_{\max}(m)\,dm=\frac{\mathrm{Area}(\partial E_\rho)}{4\pi}R^2$, so $2\sum_{m\ge1}I_{\max}(m)\ge\frac{\mathrm{Area}(\partial E_\rho)}{4\pi}R^2-2aR$. Similarly, $h_m(0)\le bR/\pi$ decreases on $[0,bR]$ with $2\int_0^{bR}h_m(0)\,dm=\frac14\rho^{2/3}R^2$, so $2\sum_{m\ge1}h_m(0)\le\frac14\rho^{2/3}R^2$.

## The master net inequality {#sec.net}

Set $\delta(m)=\frac14-\varepsilon_r(m)>0$ and $\delta=\delta(m_s)=\frac14-\varepsilon_r(m_s)$, $\varepsilon_a^\#(m)=\varepsilon_a(m)+\frac1{4m}$, and $\tau(m)=(\frac12+\varepsilon_a^\#(m))(\frac14+\varepsilon_r(m))$. For each $m\ge1$, Theorems A and B give $n_{\rm rad}(m,l;eaR)\le\lfloor h_m(I_{\rm cl}(\Lambda_{m,l}))+\frac14+\varepsilon_r(m)\rfloor$, so summing over $l\ge0$ and exchanging sums at levels $y_k=k-\frac12+\delta(m)$ ($k\ge1$, empty for $y_k>h_m(0)$) yields
$$N_m:=\sum_{l\ge0}n_{\rm rad}(m,l;eaR)\le\sum_{\substack{k\ge1\\ y_k\le h_m(0)}}\Big(\tilde h_m(y_k)+\frac12+\varepsilon_a^\#(m)\Big),$$
where $\tilde h_m(y)$ is the inverse of $h_m$ on $[0,h_m(0)]$ (extended by $0$ above $h_m(0)$). Since the cells $[k-1+\delta(m),k+\delta(m)]$ tile $[\delta(m),\infty)$ with midpoints $y_k$, the second-order midpoint remainder identity gives
$$\begin{aligned}
\tilde h_m(y_k)-\int_{k-1+\delta(m)}^{k+\delta(m)}\tilde h_m(y)\,dy &= \int_{k-1+\delta(m)}^{k+\delta(m)}\frac12\Big(\frac12-|y-y_k|\Big)^2\big(-\tilde h_m''(y)\big)\,dy \\
&\le \frac18\int_{k-1+\delta(m)}^{k+\delta(m)}\big[-\tilde h_m''(y)\big]_+\,dy
\end{aligned}$$
(at the top corner $y=h_m(0)$, $\tilde h_m'$ jumps upward from negative to $0$, contributing a negative mass to $-\tilde h_m''$ and zero to $[-\tilde h_m'']_+$). Summing over $k\ge1$ gives
$$\sum_{k\ge1}\tilde h_m(y_k)\le\int_{\delta(m)}^{h_m(0)}\tilde h_m(y)\,dy+\frac18\int_0^{h_m(0)}\big[-\tilde h_m''(y)\big]_+\,dy.$$
For $m\ge m_s$ we have $\delta(m)\ge\delta$, while for $1\le m<m_s$ shifting the lower limit from $\delta(m)$ to $\delta$ costs at most $[\delta-\delta(m)]_+I_{\max}(m)\le[\varepsilon_r(m)-\varepsilon_r(m_s)]_+aR$. Writing $\int_\delta^{h_m(0)}\tilde h_m(y)\,dy=A(m)-\delta I_{\max}(m)+\int_0^\delta(I_{\max}(m)-\tilde h_m(y))\,dy$ and bounding the $m=0$ row by $N_{m=0}\le A(0)+\mathrm{err}_{m0}$, summing over $m\ge0$ with
$$\frac{\mathrm{Area}(\partial E_\rho)}{4\pi}=\frac12\rho^{2/3}\Big(1+\frac{\arcsin e}{e\rho}\Big),\qquad \kappa=\delta\,\frac{\mathrm{Area}}{4\pi}-\Big(\frac12+\varepsilon_a^\#(m_s)\Big)\frac14\rho^{2/3},$$
produces the master net inequality
$$\frac2{9\pi}R^3-N_D\ \ge\ \kappa R^2-\Big[\mathrm{err}_{m0}+\Big(\frac1{4\pi}+2\delta\Big)aR+\mathrm{err}_{\rm sm}+\mathrm{err}_{\rm top}+\mathrm{err}_{\rm tv}+\mathrm{err}_{\rm bot}\Big]. \tag{5.1}$$
The term $\kappa R^2$ is the Dirichlet boundary correction $\frac{\mathrm{Area}}{16\pi}R^2$ of the two-term Weyl law, reduced by the certified errors $\varepsilon_r$, $\varepsilon_a$ and by the equatorial allowance. The error terms are:

* $\mathrm{err}_{m0}$, the axisymmetric row excess $N_{m=0}-A(0)$. It is the minimum of a ball bound $(1/\rho-1)\rho^{-1/3}R^2/8$ and a cylinder bound
$$\frac{\rho^{-1/3}R^2}{4\pi M_0}+M_0\Big(\frac{bR}2+\frac12\Big)+\frac{bR}\pi+\frac{aR}{2\pi}.$$
The cylinder bound uses $j_{0,n}>(n-\frac14)\pi$ (Lemma 5.1).
* $\mathrm{err}_{\rm sm}$, the rows $1\le m<m_s$, bounded row by row. Using each row's certified allowances $\varepsilon_r(m)$ and $\varepsilon_a^\#(m)$ from Table 2 in place of the split values at $m_s=10$ (with $\varepsilon_r(1)\le0.142660$ and $\varepsilon_a^\#(1)\le1.455017$), the excess over the uniform bulk bound is
$$\mathrm{err}_{\rm sm}=\sum_{m=1}^{m_s-1}\Big(2\big[\varepsilon_r(m)-\varepsilon_r(m_s)\big]_+aR+\frac{2}{\pi}\big[\varepsilon_a^\#(m)-\varepsilon_a^\#(m_s)\big]_+bR+2\big[\tau(m)-\tau(m_s)\big]_+\Big),$$
since $I_{\max}(m)\le aR$ and $h_m(0)\le bR/\pi$. Thus $\mathrm{err}_{\rm sm}$ is an explicit finite sum of order $R$ entering (5.1) without any further hypothesis.
* $\mathrm{err}_{\rm top}=2\big(\frac12+\varepsilon_a^\#(m_s)\big)\big(\frac14+\varepsilon_r(m_s)\big)bR$, bounding $2\sum_{1\le m\le bR}\tau(m_s)$ from the top of each angular column, with no exception for $l=0$.
* $\mathrm{err}_{\rm tv}=b\,I_{\rm ub}R/(4\rho_{\rm lo})$, bounding $\frac14\sum_{m\ge1}\int_0^{h_m(0)}[-\tilde h_m''(y)]_+\,dy$, as proved below.
* $\mathrm{err}_{\rm bot}=2\sum_{m\ge1}\int_0^\delta(I_{\max}(m)-\tilde h_m(y))\,dy$, the bottom strip of radial actions $y\in[0,\delta]$. Partition $t=m/(bR)\in[0,1]$ into $N$ uniform slabs $[j\Delta t,(j+1)\Delta t]$ ($N=60$ in HF1 and HF2, $N=80$ in HF3). On slab $j$, the eigenvalue drop $\Delta_m(y)=\Lambda_{\max}(m)-\Lambda(y)$ is bounded by the smaller of a window bootstrap bound $(3\pi y)^{2/3}(G_w/2)^{2/3}$ (valid whenever $(3\pi\delta)^{2/3}(G_w/2)^{2/3}<\Delta^*(w)$ for a trial width $w\in(0,\mu_0)$, with $G_w/2=\rho^{-1/3}R^2+m^2\cosh(\mu_0-w)/\sinh^3(\mu_0-w)$ and $\Delta^*(w)=\sinh w\,(2\rho\cosh w-(1+\rho^2)\sinh w)(a^2R^2+m^2/(\rho^2\sinh^2(\mu_0-w)))$) and the unconditional companion $\Delta^*(w)+(\pi y/w)^2$. Integrating over $y\in[0,\delta]$ yields an explicit slab bound $\mathrm{integ}_j$, and multiplying by the exact-root bound $T_j\ge\sup dI_{\rm cl}/d\Lambda=K(k^2)/(\pi\sqrt X)$ (where $X=(\Lambda+c^2+\sqrt{(\Lambda-c^2)^2+4m^2c^2})/2$ and $1-k^2\ge2mc/(\max(\Lambda,c^2)+mc)$, using $K(k)\le\frac\pi2+\ln(1/k')$ on slab $j=0$ in HF2) gives $B_j=\mathrm{integ}_j\,T_j$. Summing by parts in $m$ yields
$$\mathrm{err}_{\rm bot}\ \le\ 2\Big(bR\,\Delta t\sum_j B_j+\sum_{k\ge1}\big[B_k-B_{k-1}\big]_+\Big).$$
In HF3 the scaled form $\rho\,\mathrm{err}_{\rm bot}/x$ splits into the $j=0$ slab bound $2\Delta t\,\delta$ (the $j_0$ part), the integral sum $2\Delta t\sum_{j\ge1}\hat c_j$, and the Abel variation $2\big(\hat c_1+\sum_{k\ge2}[\hat c_k-\hat c_{k-1}]_+\big)$ divided by $\sqrt{x_0}$ (Table 3).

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

**The total variation bound.** Write $t=m/(bR)\in(0,1)$, $s=m^2/c^2=\frac{\rho^2}{1-\rho^2}t^2$, and $q=1-\eta_*^2\in(t^2,1)$ for the squared complement of the angular turning point, so $(z_2-1)(1-z_1)=s$ for the roots $0<z_1=\eta_*^2<1<z_2=\cosh^2\mu_*$, $k^2=z_1/z_2=q(1-q)/(q+s)$, and $k'^2=(q^2+s)/(q+s)$. The action derivatives give $-\tilde h_m'(y)=\frac{dI_{\rm cl}/d\Lambda}{-dh_m/d\Lambda}=\frac{2K(k)}{S(q)}$, where $K(k)=\int_0^1 g(x;q)\,dx$ and $S(q)=\int_0^{c_0(q)} g(x;q)\,dx$ share the positive kernel $g(x;q)=(1-x^2)^{-1/2}(1-k^2(1-x^2))^{-1/2}$ up to $c_0(q)=\rho\sqrt{1-t^2/q}\in(0,1)$. As $y$ increases from $0$ to $h_m(0)$, $q$ increases from $t^2$ to $1$, so $\int_0^{h_m(0)}[-\tilde h_m''(y)]_+\,dy=\int_{t^2}^1[\frac{d}{dq}(\frac{2K}{S})]_+\,dq$. Let $w(q,s)=\frac{q}{q^2+s}-\frac{1}{2(q+s)}=-\frac{1}{2k'^2}\frac{dk^2}{dq}$. When $w\le0$ ($\frac{dk^2}{dq}\ge0$), $x\mapsto\frac{\partial_q g}{g}=\frac{1-x^2}{2(1-k^2(1-x^2))}\frac{dk^2}{dq}$ is nonnegative and decreasing on $[0,1]$, so its $g$-average on $[0,c_0]$ exceeds that on $[0,1]$, and $c_0'(q)>0$ gives $\frac{S'}{S}>\frac{K'}{K}$, hence $\frac{d}{dq}(\frac{2K}{S})<0$. When $w>0$, $0\le\frac{k'^2(1-x^2)}{k'^2+k^2 x^2}\le1$ yields $S'>-w S$, while $\frac{dK}{dq}=-(K-J(k))w$ with $J(k)=(K-E)/k^2$, so $\frac{d}{dq}(\frac{2K}{S})=\frac{2J(k)w}{S}-\frac{2K}{S}(w+\frac{S'}{S})<\frac{2J(k)w}{S}$. Thus
$$\int_0^{h_m(0)}[-\tilde h_m''(y)]_+\,dy\le T_\rho(t):=\int_{t^2}^1\frac{2J(k)w_+(q,s)}{S}\,dq.$$
The standalone zero-`libm` certificate `code/polya_3d_prolate_tv_cert.c` computes a nonincreasing running-maximum majorant $V(t)\ge\sup_{\rho\in[\rho_{\rm lo},\rho_{\rm hi}]}\rho\,T_\rho(t)$ across $27676$ boxes ($34$ strips $\times\,814$ boxes) down to $t_0=10^{-7}$ with an $8$-piece concave/convex tangent bound for $J$ and $S$, certifying $\int_0^1 V(t)\,dt\le I_{\rm ub}$ (for instance $I_{\rm ub}=0.02527$ on $[9999/10000,1]$ and $I_{\rm ub}=1.9561$ on $(0,\frac1{50}]$). Since $V$ is nonincreasing, $\sum_{m\ge1}T_\rho(\frac{m}{bR})\le\frac{bR}{\rho_{\rm lo}}\int_0^1 V(t)\,dt\le\frac{bI_{\rm ub}R}{\rho_{\rm lo}}$, giving $\mathrm{err}_{\rm tv}=b\,I_{\rm ub}R/(4\rho_{\rm lo})$. Abel summation for the remaining discrete-to-integral tail bounds uses the hypothesis $k\alpha-1\le S(k)\le k\alpha$ on the partial sums, which is one of the Lean theorems (`abel_summation_discrete_bound`).

## HF1, HF2 and HF3 {#sec.hf}

**HF1 (moderate energies).** On $\rho\in[\frac1{50},1]$, inequality (5.1) is checked on $30$ strips and $488$ rectangles in $(\rho,\lambda)$, from a strip-dependent start $\lambda_{\rm start}(\rho)$ to $\lambda_{\rm tail}=102400$. The largest start is $11025$ on $[0.02,0.98]$ and $5476$ on $[0.98,1]$.

**HF2 (the tail).** For $\lambda\ge102400$, that is $R\ge R_{\rm tail}=320$, the right-hand side of (5.1) divided by $R^2$ is at least $0.0550828718$ and is monotone in $R$, uniformly in $\rho\in[\frac1{50},1]$.

**HF3 (needles at high energy).** For $\rho\le\frac1{50}$ and $x\ge500$ we use $M_0=13$ in the cylinder bound. Then $\kappa\ge0.1804445050\,\rho^{2/3}$ and the scaled errors are as in Table 3. The minimum of $\rho\cdot\mathrm{net}/x$ is $0.047429$ and it is monotone in $x$. The total variation constant here is $I_{\rm ub}=1.9561$, certified on $814$ boxes.

| Term | $m0$ | $m$-sum | small $m$ | top | tv | bottom |
|:--|--:|--:|--:|--:|--:|--:|
| Scaled size | $0.019597$ | $0.024747$ | $0.033872$ | $0.000308$ | $0.021870$ | $0.032621$ |

: Scaled error terms in HF3, against $\kappa=0.1804445050$. The bottom term contains a $j_0$ part $0.005922$ and an Abel part $0.001779$.

Summing the six scaled losses in Table 3 gives $0.133015$, leaving the certified positive margin $0.047429$ uniformly over all $\rho\in(0,\frac1{50}]$ and $x\ge500$. Figure 1 displays the corresponding margins and overlap ceilings across the remaining regimes $\rho\in[\frac1{50},1]$.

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

**Certified counts.** The count on the right is computed rigorously by separation of variables at the fixed shape $\rho_1$: for each $m$, two-sided interval Sturm sequences for the exact associated-Legendre symmetric tridiagonal matrix truncation of (2.1), with exact rank-1 Schur-complement tail subtraction $e_{N-1}^2/(r_N(r_N+1)-\Lambda_{\rm test})$, give certified lower bounds on all angular eigenvalues below the radial cutoff, and a piecewise-constant Prüfer angle for $w=-pR'/R$, $p=\sinh\mu$, counts radial zeros from above. At the axis the $m=0$ radial equation is singular. We start it with the Riccati equation $w'=q+w^2/p$ and compare with $w_c=zJ_1(z)/J_0(z)$. By the Mittag-Leffler expansion, the Rayleigh sums satisfy $\sigma_1=\frac14$ and $\sigma_n\le4^{-n}$, so $w\le\frac{z^2/2}{1-z^2/4}$ for $z^2\le\frac12$. The starting point $\mu_1$ is halved until this holds.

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

So Lean checks the logical assembly, the algebraic Schwarzian sums of squares, and the seven-regime cover, while the transcendental inequalities and finite-box eigenvalue counts of Sections 3 to 6 enter as rational hypotheses discharged by the C99 and `mpmath.iv` certificates. In addition to `lake build`, every compiled Lean module is re-checked independently by the external kernel verifier `lake env leanchecker Polya3D` (exit status $0$, zero `sorry`, axioms restricted to `propext`, `Quot.sound` and `Classical.choice`). A separate cover check (`code/verify_all_seams_3d.py`), written in exact rational arithmetic, reads the certificate files, verifies that the thresholds of every regime overlap those of its neighbours, audits all seven C99 certifiers for `libm=0`, `FMA=0` and bit-identical `-O0` vs `-O2` output, pins $41$ SHA-256 hashes of the certified scripts, headers and result files, fails closed on any mismatch, and keeps its assertions active when Python is run with `-O`.

# Reproducibility {#sec.repro}

All interval computations use either the standalone zero-`libm` C99 certifiers of Section 3.5 (`code/iv_zerolibm.h`) or outward-rounded interval arithmetic in `mpmath.iv`, and every Pillar 1 constant and compact-grid sample point was obtained by both. The cover check `code/verify_all_seams_3d.py --strict` recomputes every regime boundary from those files with exact fractions, checks all pinned SHA-256 hashes, audits all seven C99 binaries, and runs `lake build` together with `lake env leanchecker Polya3D` under Lean 4 version 4.36.0 with no external libraries. The script `code/build_certs.sh` rebuilds all seven C99 certifiers at `-O0` and `-O2` with `-std=c99 -frounding-math -fno-fast-math -ffp-contract=off -mno-fma -fno-builtin` and no `-lm`, verifies `libm=0` (`readelf -d`), `FMA=0` (`objdump -d`) and byte-identical `-O0` vs `-O2` output (`cmp -s`), and compares the outputs with the pinned files in `results/`; its `--quick` mode runs in minutes and includes the explicit $m=1$ checks. The four figures of this article and its companion introduction are generated by `code/make_figures.py`, the data figures directly from the certificate files.

# Prior work {#sec.prior}

Pólya stated the conjecture in [Pol54] and proved it for planar tiling domains in [Pol61]. Filonov, Levitin, Polterovich and Sher [FLPS23] proved the Dirichlet conjecture for balls in every dimension $d\ge2$, by a careful lattice count under the Bessel phase curves. Our ball transfer and our $m=0$ row use their inequality (3.2) directly.

In 2026, Tang and Wang [TW26] proved a strict Dirichlet Pólya inequality for bounded simply connected planar domains, by transporting the boundary data through a conformal map to the disk and a unitary equivalence. In dimension three, Liouville's theorem leaves only Möbius maps, so a spheroid cannot be transported to a ball in this way. Li [Li26a] proved the Dirichlet conjecture for spherical shells in higher dimensions, and treated the Neumann shell in [Li26b]. The Neumann conjecture for balls in dimension $d\ge3$ was treated by Li [Li26c] and by Filonov, Levitin, Polterovich and Sher [FLPS26]. Other 2026 work treats hyperbolic balls [DZ26], Neumann annuli and sectors [DS26a, DS26b], thin planar networks [LZ26] and related questions [Bau26a, Bau26b].

Our proof differs from these in that the domain is not a ball, shell or sector, the separation is spheroidal rather than spherical, and the angular eigenvalues are not explicit. Theorem B supplies the missing angular information through a certified semiclassical lower bound.

# Concluding remarks {#sec.concluding}

We have established Pólya's conjecture for the Dirichlet Laplacian on every three-dimensional prolate spheroid $E_\rho$, $\rho\in(0,1]$, uniformly across all energies $\lambda\ge0$. The proof combines separation of variables in prolate spheroidal coordinates, certified Langer-Airy bounds for both the radial and angular ODEs, a seven-regime partition of the $(\rho,\lambda)$ quarter plane, standalone zero-`libm` directed-rounding C99 and `mpmath.iv` interval certificates, and a zero-Mathlib Lean 4 assembly verified by `leanchecker`.

The trust boundary is explicit: Lean 4 checks the algebraic Schwarzian identities, discrete Abel inequalities, and the seven-regime cover logic, while the transcendental enclosures and finite-box Sturm counts rest on standalone zero-`libm` IEEE-754 interval arithmetic (`FMA=0`, `-O0 == -O2`) cross-checked by `mpmath.iv` and pinned by SHA-256 digests. Oblate spheroids (where the thin limit is a flat disk rather than a needle) and triaxial ellipsoids (where the classical billiard acquires separatrices) present related spectral problems in three dimensions.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/polya-3d-prolate-spheroids (DOI: 10.5281/zenodo.25026359). The repository contains the standalone zero-`libm` C99 certifiers and Python proof scripts (`code/`), the certificate JSON files (`results/`), the Lean 4 development (`lean/`) and the cover check `code/verify_all_seams_3d.py`, which pins and verifies the SHA-256 hashes of all certified artifacts. The main verification files added across versions 1.1 and 2.0 are:

* `code/iv_zerolibm.h`, the shared standalone zero-`libm` directed-rounding interval header (version 2.0);
* `code/c99_zerolibm_cert.json`, the recorded `libm=0`, `FMA=0` and `-O0 == -O2` build certificate across all seven C99 binaries (version 2.0);
* `code/build_certs.sh`, the build, binary-audit and `-O0 == -O2` comparison script;
* `code/polya_3d_prolate_lemma35_windows_cert.c`;
* `code/polya_3d_prolate_lemma36_riccati_cert.c`;
* `code/polya_3d_prolate_lemma37_angular_floor_cert.c`;
* `code/polya_3d_prolate_defect_cert.c`;
* `code/polya_3d_prolate_prop34_delta_identity_proof.py`;
* `code/polya_3d_prolate_bottom_state_identity_proof.py`;
* `code/polya_3d_prolate_langer_shift_proof.py`;
* the certificate outputs `results/polya_3d_prolate_*_cert.json`.

Running `code/build_certs.sh --quick` followed by `python3 -O code/verify_all_seams_3d.py --strict` reproduces the full hash, binary, rational-seam and Lean `leanchecker` audit from a clean checkout.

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

**Version 2.0 (20 December 2026).** Three statement corrections of version 1.1 and a full standalone zero-`libm` upgrade of the C99 certificate suite: (1) Lemma 3.2 corrects the sign in the Langer potential perturbation $\Delta=+\dot y^{1/2}\frac{d^2}{dz^2}\dot y^{-1/2}$ (previously printed with a minus sign) and replaces the imprecise claim that $\Delta$ itself has fixed sign with the explicit Schwarzian inequalities $4FF_{ww}-5F_w^2<0$ (angular) and $4Q_\tau Q_\tau''-5(Q_\tau')^2<0$ (radial in $\tau$) that control $[-\Delta]_+z^{-1/2}\,dz=[t_1-t_2]_+\,dy$; (2) Section 2.2, Proposition 3.4 and Theorem A separate the scaled parameter $\hat\nu=m/c$ cleanly from the integer azimuthal order $m$ and correct the oscillatory bound from $C_{\rm osc}/\nu$ to $C_{\rm osc}/m$ (and likewise $0.0743/m$ in the companion introduction); (3) all seven C99 certifiers (`polya_3d_prolate_certify.c`, `osc_cert.c`, `tv_cert.c`, `lemma35`, `lemma36`, `lemma37`, `defect`) are upgraded to standalone zero-`libm` IEEE-754 directed-rounding arithmetic via `code/iv_zerolibm.h` (removing the 64-ulp glibc `sin`/`cos`/`sinh`/`cosh`/`atan2` assumption of version 1.1), verified across all seven binaries for `libm=0` (`readelf -d`), `FMA=0` (`objdump -d`) and bit-identical `-O0 == -O2` transcripts. Self-contained proofs of Lemma 3.2, Lemmas 3.5a to 3.5c, Theorem B (parity matching, B1/B2 split and the $l=0$ Riccati lower bound) and the Section 5.2 error formulas $\mathrm{err}_{\rm sm}$ and $\mathrm{err}_{\rm bot}$ are written out explicitly in the text, a Concluding remarks section is added, and the Lean 4 build is additionally audited with `lake env leanchecker Polya3D`. No main theorem, threshold or regime boundary of version 1.1 changed.

**Version 1.1 (11 December 2026).** The paper is now self-contained: full proofs of Proposition 3.4 and Lemmas 3.5 to 3.7, of Lemma 5.1 and of Remark 5.2 are written out in the text. Four new outward-rounded C99 certificates (windows, Riccati allowances, angular floor and Langer defect) and two exact identity scripts back them, and each covers the order $m=1$ explicitly. A new Table 2 lists the small-order allowances for $m=1,\dots,9$, and the row bound for $1\le m<m_s$ in Section 5 uses them. The new script `code/build_certs.sh` checks zero fused multiply add instructions and bit-identical `-O0` and `-O2` output, and the cover check now pins $39$ hashes. No theorem, constant or threshold of version 1.0.1 changed.

**Version 1.0.1 (9 December 2026).** Concept DOI stamped.

**Version 1.0 (9 December 2026).** First public version.
