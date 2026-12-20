---
title: "Can a drum outrun its volume? An introduction to Pólya's conjecture on prolate spheroids"
description: "A plain-language companion introduction to Pólya's Conjecture for the Dirichlet Laplacian on Three-Dimensional Prolate Spheroids."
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
header_title: "Can a drum outrun its volume?"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** This companion introduction explains the ideas behind *Pólya's Conjecture for the Dirichlet Laplacian on Three-Dimensional Prolate Spheroids*: why the planar method stops at dimension two, and how separation of variables, phase counting and a certified seven-regime cover settle Pólya's question for every prolate spheroid.

**Keywords.** Pólya conjecture; drum eigenvalues; three-dimensional prolate spheroids; Weyl volume law; separation of variables; phase counting; seven-regime cover.

*Version 2.0, 2026-12-20. Concept DOI: https://doi.org/10.5281/zenodo.25026359. This text is licensed under CC BY 4.0.*

# The question {#sec.question}

Strike a drum and it sounds a fundamental tone and a ladder of overtones. Mathematically, the drum is a bounded domain $\Omega$, its membrane is clamped at the edge, and the squared frequencies are the eigenvalues
$$0<\lambda_1\le\lambda_2\le\lambda_3\le\cdots$$
of the Dirichlet Laplacian: $-\Delta u=\lambda u$ in $\Omega$, $u=0$ on the boundary. The same question makes sense for a three-dimensional resonator, such as a cavity filled with air or a quantum particle in a box.

How many overtones lie below a given pitch? Write $N(\lambda)$ for the number of eigenvalues at most $\lambda$. In 1911 Hermann Weyl proved that, for large $\lambda$, the count depends only on the volume:
$$N(\lambda)\approx W(\lambda)=\frac{\omega_d\,|\Omega|}{(2\pi)^d}\,\lambda^{d/2},$$
where $\omega_d$ is the volume of the unit ball in dimension $d$. You can hear the volume of a drum.

In 1954 George Pólya asked whether Weyl's formula is not only correct on average but also a ceiling [Pol54]. Can a drum's overtones ever outrun Weyl's volume law? He conjectured that they cannot:
$$N(\lambda)\le W(\lambda)\qquad\text{for every }\lambda\ge0.$$
He proved this for domains that tile the plane, such as squares and hexagons [Pol61]. The general case is still open, in every dimension.

For seventy years the list of curved domains on which the conjecture was known stayed nearly empty. Disks and balls were long resistant because their eigenvalues are zeros of Bessel functions with no closed form. In 2023 Filonov, Levitin, Polterovich and Sher settled the ball in every dimension [FLPS23]. This note explains how the result was extended to a whole family of non-round three-dimensional shapes.

# The result {#sec.result}

A *prolate spheroid* is the solid obtained by spinning an ellipse about its long axis: a rugby ball, a cigar, or in the limit a needle. Its shape is measured by the eccentricity $e\in[0,1)$, or equivalently by the axis ratio $\rho=\sqrt{1-e^2}\in(0,1]$. At $\rho=1$ it is a ball; as $\rho\to0$ it becomes an ever thinner needle.

**Theorem.** *Every prolate spheroid in $\mathbb{R}^3$, of every eccentricity, satisfies Pólya's inequality $N(\lambda)\le W(\lambda)$ for the Dirichlet Laplacian, at every $\lambda\ge0$.*

A search of arXiv and zbMATH as of 9 December 2026 found no earlier proof of Pólya's Dirichlet conjecture for a family of smooth non-spherical domains in three dimensions. The difficulty is uniformity: the statement must hold for the fat, nearly round shapes, for the extremely thin needles and for everything in between, at every energy.

# Why the planar trick does not lift {#sec.rigidity}

In 2026 Tang and Wang proved a strict form of the conjecture for all bounded simply connected planar domains [TW26]. Their key tool is the Riemann mapping theorem: every such domain is the image of the disk under a conformal map, and in two dimensions the Laplacian behaves well under conformal maps. So information about the disk can be transported to any simply connected drum.

In three dimensions this road is closed. Liouville's theorem says that every conformal map between domains of $\mathbb{R}^3$ is a Möbius transformation, built from translations, rotations, dilations and inversions in spheres. A Möbius transformation sends balls to balls (or half-spaces). There is no conformal map from the ball onto a spheroid. Figure 1 shows the contrast.

\begin{figure}[H]
\centering
\includegraphics[width=0.74\linewidth]{figures/fig1_2d_vs_3d.pdf}
\caption{Left: in the plane, a conformal map carries the disk onto any simply connected domain, so results for the disk can be transported. Right: in space, conformal maps are Möbius transformations and send balls to balls, so a spheroid cannot be reached this way.}
\end{figure}

So the spheroid must be attacked directly.

# Coordinates made for the spheroid {#sec.coords}

The saving grace is that the spheroid has its own coordinate system. In *prolate spheroidal coordinates* $(\mu,\eta,\varphi)$ the surfaces $\mu=\text{const}$ are confocal spheroids, the surfaces $\eta=\text{const}$ are hyperboloids, and $\varphi$ is the angle around the axis. The boundary of our domain is a single coordinate surface $\mu=\mu_0$.

In these coordinates the Laplacian *separates*. Every eigenfunction is a product of three one-variable functions: a Fourier mode $e^{im\varphi}$ around the axis, an *angular* function of $\eta$, and a *radial* function of $\mu$. Counting eigenvalues of the three-dimensional problem becomes counting zeros of solutions of ordinary differential equations, one for each pair of indices $(m,l)$.

Two features make this tractable.

* *No separatrix.* For each $m\ge1$ the corresponding classical motion of a billiard ball inside the spheroid is completely regular: its phase space is foliated by invariant tori, with no boundary layer between different kinds of motion. This is what makes a semiclassical count possible. (For the ellipsoid with three different axes, by contrast, such separatrices do occur.)
* *A clean radial equation.* After the substitution $y=\ln\tanh(\mu/2)$, the radial equation is exactly $R''+Q(y)R=0$, with $Q$ tending to the constant $-m^2$ at the axis. It is ready for comparison with Airy functions, without the usual ad hoc corrections.

The angular equation is the prolate spheroidal wave equation, familiar from optics and signal processing. Its eigenvalues have no closed form, which is the main new obstacle compared with the ball.

# Counting by phase {#sec.phase}

How do we count zeros of a solution of $R''+QR=0$? Near a turning point, where $Q$ changes sign, the solution looks like an Airy function. Away from it, the solution oscillates with a phase that grows like $\int\sqrt Q$, the *classical action*. A precise version of this picture, the Langer-Airy comparison, gives

$$\text{number of zeros}\ \le\ \frac1\pi\int\sqrt{Q}\;+\;\frac14\;+\;\text{(small certified error)}.$$

The constant $\frac14$ comes from the Airy function and is exactly the Dirichlet boundary correction in the two-term Weyl law. The small error comes from three sources: the deviation of $Q$ from a linear function near the turning point, the behavior on the forbidden side, and the tail. All three are bounded by explicit constants, computed in interval arithmetic: for instance the oscillatory constant of the radial problem is at most $0.0743/m$, where $m\ge1$ is the azimuthal order. A matching lower bound places every angular eigenvalue at or above its semiclassical value.

Summing these bounds over all $(m,l)$ turns the eigenvalue count into a volume in phase space, which is exactly Weyl's term, minus a positive multiple of $\lambda$ coming from the boundary, plus errors of smaller order. When the energy is large enough, the boundary gain wins and Pólya's inequality follows.

# Seven regimes {#sec.regimes}

"Large enough" depends on the shape, and the analytic bound is wasteful at low energy and for very thin needles. The proof therefore splits the quarter plane of shapes $\rho$ and energies $\lambda$ into seven regimes, shown in Figure 2.

1. *Faber-Krahn.* Below $\lambda=9.86$ there are no eigenvalues at all, because the ball has the lowest fundamental tone among domains of equal volume, and that tone is $\pi^2$.
2. *Ball transfer.* Nearly round spheroids, $\rho\ge0.98$, sit inside a slightly larger ball, so their count is at most the ball's count. Up to $\lambda\approx5790$ this suffices, using $727$ certified ball eigenvalues.
3. *Needle stack.* Very thin needles, $\rho\le\frac1{50}$, at moderate energy, are cut into $32$ slabs, each compared with a thin disk.
4. *High-energy needles.* For the same needles at higher energy the phase bounds win, with a margin of about $4.7$ percent.
5. *Compact grid.* For $\frac1{50}\le\rho\le\frac{49}{50}$ at moderate energy, $273269$ small boxes (plus $27922$ extension boxes that push the covered energy range of each strip upward) in the $(\rho,\lambda)$ plane are each closed by an exact, certified count of eigenvalues on a slightly larger spheroid.
6. *Moderate high energy.* From a shape-dependent start up to $\lambda=102400$, the phase bounds are checked on $488$ rectangles.
7. *The tail.* Above $\lambda=102400$ the phase bounds win uniformly, with net margin at least $0.055\,\lambda$.

Figure 2 maps these seven regions onto the $(\rho,\lambda)$ quarter plane and shows how their boundaries overlap.

\begin{figure}[H]
\centering
\includegraphics[width=0.52\linewidth]{figures/fig2_seven_regimes.pdf}
\caption{The seven regimes covering all shapes $\rho\in(0,1]$ and all energies $\lambda\ge0$, with $\lambda$ on a logarithmic scale. Neighbouring regimes overlap, so no point of the plane is left uncovered. The compact grid ceiling shown includes the extension bands.}
\end{figure}

Every vertical line $\rho\in(0,1]$ in Figure 2 passes from the Faber-Krahn floor through the needle stack, the compact grid or the ball transfer before entering HF1, HF2 or HF3, with explicit overlap bands at every transition.

# Trusting the numbers {#sec.trust}

A proof that rests on hundreds of thousands of numerical checks must make each one rigorous. Three layers do this.

* *Directed rounding.* All seven C99 certifiers compute their enclosures in standalone zero-`libm` IEEE 754 directed rounding using only hardware $+$, $-$, $\times$, $/$ and $\sqrt{\ }$, verified for zero fused multiply-add instructions and bit-identical `-O0` and `-O2` transcripts, and a second interval arithmetic system (`mpmath.iv`) cross-checks every Pillar 1 constant.
* *A cover check.* An exact rational program reads the certificate files, checks that all seven regimes overlap at every seam, audits all seven C99 binaries, and pins every file hash.
* *Lean.* The case split into seven regimes, monotonicity steps and algebraic identities are checked in Lean 4 [dMU21] (including external kernel verification via `leanchecker`) from rational hypotheses, proving the theorem for all $\rho\in(0,1]$ and every $\lambda\ge0$.

Together these three layers separate the logical assembly from the certified numerical bounds so that every transition can be audited independently.

# What next {#sec.next}

The method uses separation of variables in an essential way, so it applies to domains with a separable Laplacian. Oblate spheroids (flattened, like a lentil) are the natural next case; there the angular and radial roles exchange and the thin limit is a disk rather than a needle. Triaxial ellipsoids also separate, but their classical motion has separatrices, and the phase counting must cross them. Pólya's question for general domains, even in the plane without simple connectivity, remains open.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Nikolai Filonov, Michael Levitin, Iosif Polterovich and David Sher, whose proof for Euclidean balls [FLPS23] is the starting point of this work.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full proof, with every constant, certificate and the Lean statement, is in the accompanying research paper, `polya-3d-prolate-spheroids.pdf` (source `paper.md`).

# References {#sec.refs .unnumbered}

[dMU21] L. de Moura, S. Ullrich, "The Lean 4 theorem prover and programming language", in: Automated Deduction, CADE 28, Lecture Notes in Computer Science 12699, Springer, 2021, 625-635. <https://doi.org/10.1007/978-3-030-79876-5_37>

[FLPS23] N. Filonov, M. Levitin, I. Polterovich, D. A. Sher, "Pólya's conjecture for Euclidean balls", Invent. Math. 234 (2023), 129-169. <https://doi.org/10.1007/s00222-023-01198-1>

[Pol54] G. Pólya, "Mathematics and Plausible Reasoning", Princeton University Press, Princeton, 1954.

[Pol61] G. Pólya, "On the eigenvalues of vibrating membranes", Proc. London Math. Soc. (3) 11 (1961), 419-433. <https://doi.org/10.1112/plms/s3-11.1.419>

[TW26] Q. Tang, Z. Wang, "Strict Dirichlet Pólya Inequality for Simply Connected Planar Domains", arXiv:2610.13139 (2026).
