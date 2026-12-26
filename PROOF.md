# PC-090936. Diffusivity of a walker on independent telegraph sites

We answer alternative (2). The fixed-amplitude correction is positive and of square-root order. A separate regenerative formula gives the entire crossover function at fixed positive scaled flip rate. It involves only finite paths in a projected walk and converges with a quantitative truncation bound.

Use \(D_0=a^2 k_0\) as diffusivity unit. Put
\[
 q=e^{-2\gamma},\quad A=(1+q)/2,\quad b=4q/(3+q),\quad d=b/A.
\]
Then \(D_{\rm q}=dD_0\). For each fixed \(0<q<1\),
\[
 \boxed{\quad
 \frac{D_{\rm eff}}{D_0}
 = d+\sqrt{\frac{d\kappa}{2}}\,(1-q)^2
 \left(\frac{4+\sqrt2}{(3+q)^2}+\frac{1}{(1+q)^2}\right)
 +o_q(\sqrt{\kappa}) .\quad}                                      \tag{1}
\]
For any \(s=\kappa/q>0\) held fixed,
\[
 \boxed{\qquad
 \lim_{q\downarrow0}\frac{D_{\rm eff}}{qD_0}
 =\frac{\mathbb E_s Y^2}{2\mathbb E_s \tau}.
 \qquad}                                                        \tag{2}
\]
The pair \((Y,\tau)\) in (2) is specified in Part II below. Its law uses fair bits, Poisson events of rates \(1,2s\) and an explicit uniform or linear absorption rule, with no small parameter left. Both arguments start on the infinite chain. For the inner thermodynamic limit at each fixed time, couple the initial bits and dynamics in a centered interval. A Poisson bound of rate \(2k_0\) on attempted jumps gives convergence also of second moments.

## 1. Product space and two elementary estimates

Write \(X_i=1\) at low sites and \(-1\) at high sites. Use expectation and real inner product for independent fair bits. Let \(T X_i=X_{i+1}\), \(\nabla=T-I\), \(L=\nabla^*\nabla\), and let \(N\) multiply the Walsh monomial \(X_F=\prod_{i\in F}X_i\) by \(2|F|\). The flip generator in units of \(k_0\) is \(-h^2 N\) with \(h=\sqrt{\kappa}\). The site speed weight and right conductance are
\[
 a_0=A+\alpha,\quad \alpha=(1-q)X_0/2,\qquad
 c=\min(a_0,Ta_0),\quad r=1/c,\quad R=\mathbb E r=1/b,\quad \ell=br-1 .
\]
The right and left jump rates are \(c/a_0\) and \((T^{-1}c)/a_0\). All asymptotic constants in this file may depend on fixed \(q\).

Set \(B_h(f)^2=\|\nabla f\|^2+h^2\|N^{1/2}f\|^2\), with \(L^2\) norms. For mean-zero functions, or for functions of \(a_0\)-weighted mean zero, \(\|f\|\le C B_h(f)/h\). We use the following local multiplication estimate. If \(F,G\) have bounded Walsh degrees and \(\xi\) is a fixed centered local polynomial, then
\[
 |\langle F,\xi G\rangle|
 \le C\left(\sqrt{\|F\|\,\|\nabla F\|}\|G\|
     +\sqrt{\|G\|\,\|\nabla G\|}\|F\|\right).                         \tag{3}
\]
Indeed let \(P_i\) select monomials containing \(i\). The sequence \(\|P_0 T^k F\|\) has squared sum at most \(\deg(F)\|F\|^2\) and the squared sum of its differences is at most \(\deg(F)\|\nabla F\|^2\). Telescope its squares from minus infinity, then use Cauchy–Schwarz. Translate to each site supporting \(\xi\). Removing monomials involving those sites from both functions gives zero pairing by independence. When only one degree is bounded, project the other onto degrees up to the sum of the two bounded degrees.

Here and below the same proof covers a family \(F_h\) with \(\|F_h\|=O(M_h)\) and \(\|\nabla F_h\|=o(M_h)\), even if its actual norm is smaller. In particular
\[
 |\langle \xi F_h,g\rangle|=o(M_h/h) B_h(g)                         \tag{4}
\]
when \(g\) is centered. The bound also holds with \(\|g\|\le1/h,\ \|\nabla g\|\le1\) on the left and right side \(o(M_h/h)\), with no centering condition.

For all sufficiently small \(h\) the form
\[
 {\cal A}(g,f)=\langle\nabla g,c\nabla f\rangle+h^2\langle g,a_0 N f\rangle
\]
and its transpose are bounded by \(C B_h(g)B_h(f)\) on the centered space, and
\[
 {\cal A}(f,f)\ge c_q B_h(f)^2                                    \tag{5}
\]
on either centered space just described. For boundedness, multiplication by \(X_0\) changes Walsh degree by just one. For (5) replace \(a_0N\) in the quadratic form by \(N^{1/2}a_0 N^{1/2}\), which contributes at least \(qN\). The symmetric difference on consecutive degrees \(j,j+1\) has multiplier
\((1-q)(\sqrt{2j+2}-\sqrt{2j})^2/4\) times the block of \(X_0\). Above a fixed large degree its form is bounded by \((q/4)\|N^{1/2} f\|^2\), by Cauchy–Schwarz on successive degrees. For the finitely many remaining blocks (3) makes the error after multiplying by \(h^2\) at most \(C_q\sqrt h B_h(f)^2\). This proves (5) also in the presence of the degree-zero block.

## 2. Flux identity for the actual long-time variance

Choose \(u,w\) of ordinary mean zero solving
\[
 j=c(1+\nabla u)=b+p,\quad \nabla^*j=-h^2a_0Nu,\qquad
 z=c\nabla w,\quad \nabla^*z=-h^2N[a_0(1+w)].                       \tag{6}
\]
The centered weak equations have unique solutions by (5) and the coercive form theorem. The second equation has zero constant residual. Reflection about 0 makes \(u\) odd and \(w\) even by uniqueness, hence the first equation also has zero constant residual. Specifically, reflection takes \(\nabla\) to \(\nabla^*\) and \(c\) to \(T^{-1}c\), so the source \(-\nabla^*c\) is odd. It follows that \(\mathbb E z=0\). Both \(u\) and \(a_0(1+w)\) belong to the domain of \(N\) by (6), since \(\nabla\) is bounded and multiplication by \(a_0^{\pm1}\) preserves the form domain.

The backward generator in the walker frame is
\[
 {\cal G}=-a_0^{-1}\nabla^* c\nabla-h^2 N .
\]
Its \(L^2\) semigroup \(P_t\) is well defined by bounded perturbation of the flip generator. Conditioning on the bounded-rate jump attempts gives the same semigroup on cylinder functions. The functional
\(m(f)=\langle a_0(1+w),f\rangle/\mathbb E[a_0(1+w)]\)
is invariant by (6). The denominator tends to \(A>0\) by the estimates below, which use (6) alone. For \(v=P_t f-\mathbb E[a_0P_t f]/A\), differentiation gives
\(\partial_t\langle v,a_0 v\rangle=-2{\cal A}(v,v)\).
Thus \(P_t f\to m(f)\) exponentially in \(L^2\) for each such \(h\), by (5), first on the generator domain and then by density. This argument also gives a uniform in time operator bound at fixed \(h\).

Let \(Jf=(cTf-(T^{-1}c)T^{-1}f)/a_0\) and \(k=(c+T^{-1}c)/(2a_0)\). Starting at 0 in a given environment, the conditional first and half-second displacement moments \(U_t,V_t\) satisfy
\[
 U_t=u-P_tu,\qquad V_t=\int_0^t P_{t-s}(k+JU_s)\,ds .
\]
Indeed \(-{\cal G}u=J1\) and the jump increments of \(n,n^2/2\) give these backward equations. Equivalently, differentiate the bounded jump perturbation with right and left jump terms weighted by \(e^\theta,e^{-\theta}\). The Poisson bound justifies the derivatives. Consequently \(\mathbb E V_t/t\to m(k+Ju)\). Changing variables by \(T\) gives the exact identity, with \(\rho=1+w\),
\[
 \frac{D_{\rm eff}}{D_0}
 =\frac{\mathbb E[(T\rho)j-z(Tu+1/2)]}{A+\mathbb E[\alpha w]} .
                                                                    \tag{7}
\]

## 3. Linear comparison with controlled errors

On positive degrees put \(M=h^2 A R N\). Define
\[
 u_0=\frac{\nabla^*}{L+M}\ell,\qquad p_0=-b\frac{M}{L+M}\ell,\qquad
 w_0=-\frac1A\frac{M}{L+M}\alpha,\qquad z_0=b\nabla w_0.
\]
Thus
\[
 \nabla u_0=\ell+R p_0,\quad \nabla^*p_0=-h^2 A N u_0,\qquad
 \nabla w_0=Rz_0,\quad \nabla^*z_0=-h^2 N(\alpha+A w_0).              \tag{8}
\]
These are finite-degree functions. Their sizes obey
\[
\begin{array}{c|rrrr}
 &u_0&p_0&w_0&z_0\\ \hline
 \|\,\cdot\,\| & O(h^{-1/2}) & O(h^{1/2}) & O(h^{1/2}) & O(h^{3/2})\\
 \|\nabla\,\cdot\,\|&O(1)&O(h^{3/2})&O(h^{3/2})&O(h^2).
\end{array}                                                       \tag{9}
\]
In fact each nonempty Walsh orbit under shifts is a copy of \(\ell^2(\mathbb Z)\). Local inputs have trigonometric polynomial transforms on finitely many orbits. The squared-norm estimates for the first row follow by integrating the squared multipliers with \(L=4\sin^2(\theta/2)\asymp\theta^2\) on \([-\pi,\pi]\). The second row follows from (8) and \(\|\nabla f\|=\|\nabla^*f\|\).

We detail the comparison since bounding all coefficients simply by ellipticity would lose the leading term. For a flux residual \(F=\xi F_h\) as in (4), define
\(v=\nabla^*(L+h^2 I)^{-1}F\). Then \(v\) is centered of bounded degree, and
\[
 \|F-\nabla v\|+h\|N^{1/2}v\|=o(M_h),\qquad
 \|\nabla v\|=O(M_h).                                               \tag{10}
\]
Indeed by (4) on the uncentered test ball,
\(h\|(L+h^2 I)^{-1/2}F\|=o(M_h)\). The two multipliers for (10) are bounded by a constant times \(h/\sqrt{L+h^2}\), and the gradient multiplier is bounded by 1.

For the first pair take \(F=(r-R)p_0\), \(M_h=h^{1/2}\), and apply (10) to correct \(u_0\) to \(u_0+v\). Its flux differs from \(b+p_0\) by \(c(\nabla v-F)\). In the divergence equation the remaining reaction error is \(h^2(\alpha N u_0+a_0Nv)\). Against any centered test \(g\), the first term is \(o(h^{1/2})B_h(g)\) by (4), (9) with \(M_h=h^{-1/2}\). The second has this bound by (10) and boundedness of the multiplication form. Coercivity gives \(B_h(u-u_0-v)=o(h^{1/2})\). For the second pair take \(F=(r-R)z_0\), \(M_h=h^{3/2}\), and correct \(w_0\) by its own \(v\). Now the reaction error is \(h^2N(\alpha w_0+a_0 v)\). For the first summand apply (4) to the bounded-degree projection of \(Ng\) using (9) with \(M_h=h^{1/2}\). For the second use (10). The transposed estimate yields \(B_h(w-w_0-v)=o(h^{3/2})\). Altogether
\[
\begin{split}
 \|N^{1/2}(u-u_0)\|&=o(h^{-1/2}), &\quad\|p-p_0\|&=o(h^{1/2}),\\
 \|N^{1/2}(w-w_0)\|&=o(h^{1/2}), &\|z-z_0\|&=o(h^{3/2}).
\end{split}                                                       \tag{11}
\]
In particular the denominator of (7) tends to \(A\), and \(\|\nabla w\|=O(h^{3/2})\), \(\|\nabla u\|=O(1)\) by (6).

The local mean terms require an extra step. From \(\mathbb E\nabla u=0\), (6) and (8),
\[
 \mathbb E p=-\langle\ell,p\rangle
 =h^2\langle u_0,a_0Nu\rangle+R\langle p_0,p\rangle
 =-\langle\ell,p_0\rangle+o(h).                                    \tag{12}
\]
The last equality follows by (11), then (3) on \(\langle u_0,\alpha Nu_0\rangle\), then (8). Since \(N\alpha=2\alpha\),
\[
 2h^2\langle\alpha,w\rangle
 =-\langle z_0,r z\rangle-h^2 A\langle Nw_0,w\rangle
 =2h^2\langle\alpha,w_0\rangle+o(h^3).                               \tag{13}
\]
Here use (11), (3) on \(\langle z_0,(r-R)z_0\rangle\), then (8). In particular both original mean terms are \(O(h)\), as is also seen from the multipliers below.

## 4. Evaluation and cancellation

By (7) and (9)–(13), using \(\mathbb E z=0\),
\[
 A\left(\frac{D_{\rm eff}}{D_0}-d\right)=
 -\langle\ell,p_0\rangle-\frac bA\langle\alpha,w_0\rangle
 +\langle w_0,p_0\rangle-\langle z_0,u_0\rangle+o(h).                \tag{14}
\]
Shifts on \(w,u\) in (7) cost at most
\(\|\nabla w\|\|p\|+\|z\|\|\nabla u\|=o(h)\).
On degree \(j\), write \(m_j=2j h^2/d\), and normalize Fourier measure as \(d\theta/(2\pi)\). For a polynomial \(F\),
\[
 \int\frac{m_j}{L+m_j} F(\theta)\frac{d\theta}{2\pi}
   =\frac{\sqrt{m_j}}2 F(0)+o(h).
\]
Only degree 1 is common to \(\alpha,\ell\). The last two terms of (14), on that degree, integrate the cross spectrum \(\overline{\widehat\alpha}\widehat\ell\) times
\[
 \frac bA\frac{m_1^2+m_1(e^{-i\theta}-1)^2}{(L+m_1)^2}.
\]
We use \(T\) with multiplier \(e^{i\theta}\). Both integral claims follow by setting \(\theta=\sqrt{m_j}\,x\), using an integrable majorant \(C/(1+x^2)\). For the cross term the scaled multiplier without \(b/A\) tends to \((1-x^2)/(1+x^2)^2\), whose integral over the line vanishes. Thus the cross contribution is \(o(h)\).

Finally
\[
 \ell=-\frac{1-q}{3+q}(X_0+X_1+X_0X_1).
\]
Its squared zero-frequency amplitudes on degrees 1 and 2 are \(4(1-q)^2/(3+q)^2\) and \((1-q)^2/(3+q)^2\). For \(\alpha/A\) the degree-1 value is \((1-q)^2/(1+q)^2\). Substitution into (14) proves (1). This proof gives a two-sided \(o_q(\sqrt\kappa)\) error. The constants need not be uniform near zero temperature. The next argument takes that limit directly.

## Part II. Crossover law at fixed \(s=\kappa/q>0\)

Use time units \(1/(qk_0)\). Each site refreshes to a fresh fair bit at rate \(2s\), including refreshes to its previous value. Each directed edge has an independent rate-one proposal process, used **only** for an uphill jump from low to high. With all bits fixed, every other jump has rate \(1/q\). We call only the latter jumps fast.

Here is an explicit law for the expectations in (2) of Part I. The rule at \(q=0\) below is the desired law. We construct it alongside \(0<q\le1\) to prove uniform integrability and to justify taking the low-temperature limit after the long-time limit.

### 1. Sampling on finite intervals

Reveal the process in time blocks of length 1. At a block boundary store a finite set \(S\) of marked sites and their bits relative to the walker. All other bits are independent and fair conditional on the retained information. Initially \(S\) can be empty. At a successful regeneration it will be exactly the low center with two high neighbors.

When exploring a half block from a fixed walker position, first include the center. Search outwards on either side in disjoint blocks of consecutive sites, starting with the adjacent site. Use the following stopping test on each block of length \(m\ge2\). The bits stay fixed (no refresh), there is a low site followed farther out by a high site, and no rate-one proposal occurs on any internal directed edge during that half block. The walker cannot cross such a block, because it would have to cross a fixed low-to-high edge. Stop on that side when the test succeeds. Reveal bits and half-block events only on the interval so obtained, including both stopping blocks. One may sample the entire finite internal proposal list after filling in any unexamined edges. Reveal no data depending on the walk's fast jumps during the search.

For a fixed finite list of events, evolve the walker between consecutive events by the finite fast transition matrix \(\exp(tF/q)\), where \(F\) has rate one to each neighbor except for low-to-high jumps, which have rate zero. Suppress jumps across the interval endpoints. The stopping test ensures that these endpoints cannot be crossed from the starting position. Apply refreshes or accepted slow jumps at event times. At \(q=0\) use the following matrix for every positive interval of time, independent of its length.

* From a low site, sample uniformly in its maximal low run.
* From a high run, first use the gambler's ruin probabilities to hit the adjacent low sites. In a run of length \(l\), site \(i=1,\ldots,l\) from the left hits the right low site with probability \(i/(l+1)\) when both ends have low sites. Use the unique exit if there is only one. Then sample uniformly in the low run hit. In an entirely high interval sample uniformly in the interval.

This is the long-time limit of the finite fast chain, by absorption followed by mixing of a symmetric finite path. At deterministic observation times we can split a positive time interval into two. Simultaneous Poisson events have probability zero.

### 2. Ordinary block and its drift

Take an integer \(m\ge2\) such that \(a e^{-s}<1\), where \(a=m/(m-1)\). In an ordinary block use length \(m\) for the first half and length 2 for the second. At the midpoint store \(S_1\), the union of \(S\) with the first explored interval, and the midpoint bits on \(S_1\). Call the second explored interval \(I_2\). Store at the end
\[
 S' = I_2\ \cup\ \{i\in S_1:\ i\text{ had no refresh during the second half}\}.
\]
For \(S_1\setminus I_2\) query only the refresh indicator in the second half. A refreshed final bit there is fair and independent of all the data used in the search and walk. The same is true off \(S_1\cup I_2\) by the sequential search. This proves the stated conditional law. Shift coordinates to the new walker position after this update.

We give details of the drift since the fast jump rate is unbounded in the limit. Put \(n=|S|\) and let \(I_1\) be the first explored interval. In each tested length-\(m\) block with at least two unmarked sites, the conditional chance of success is at least
\[
 p=\tfrac14 \exp(-sm-(m-1)).
\]
Indeed prescribe a low and high bit at two such sites in outward order, with no refresh or internal proposal. Blocks with at most one unmarked site use at least \(m-1\) old marks. Consequently, with \(G\) dominated in tail by a sum of two independent geometric variables on \(1,2,\ldots\) of parameter \(p\),
\[
 |S_1|\le an+1+mG,\qquad |I_1|\le an+1+mG.                         \tag{3}
\]
The count \(G\) may be taken as the total number of tested blocks with at least two unmarked sites.

For each deterministic candidate center, a pair in the second search passes the stopping test whenever both sites refreshed in the first half, ended it low and high in the specified order, and had no second-half refresh or internal proposal. Conditional only on the **initial** marks and bits, these sufficient events are independent on disjoint pairs with probability
\[
 p_2=(1-e^{-s})^2 e^{-2s-1}/4 .
\]
Use an underlying field of independent clocks even at unexplored sites for this estimate. For integer \(j\ge1\) put \(B=\lceil an+1+m j\rceil\). A union bound, with the initial walker at 0, gives
\[
 \mathbb P(|I_2|>1+4j)\le \mathbb P(G>j)+2(2B+1)(1-p_2)^j .         \tag{4}
\]
On \(G\le j\) the midpoint center lies in \([-B,B]\). This avoids conditioning the required independent events on the random first search. Thus every fixed \(L^r\) norm of \(|I_2|\) is \(O_{s,r}(\log(2+n))\).

Conditional on all first-half data, the number of sites in \(S_1\) with no second-half refresh is binomial \((|S_1|,e^{-s})\), regardless of overlap with \(I_2\). Its \(L^8\) norm is at most \(e^{-s}an+O_s(\sqrt{1+n})\) by (3) and the eighth centered moment of a binomial. The latter bound follows by expanding the sum of centered indicators, with each surviving index appearing at least twice. By Minkowski and (4), for \(V(n)=1+n^8\) there are \(0<\lambda<1\) and an integer \(K\ge20\), depending only on \(s\), such that
\[
 \mathbb E[V(|S'|)\mid S,\text{bits}]\le\lambda V(n),\quad n>K.     \tag{5}
\]
The eighth moment of the maximal displacement within this block is at most \(C_s V(n)\), since \(|I_1|+|I_2|\) suffices. The bounds are independent of \(q\), including the limiting rule for the recorded positions.

For specificity one can take \(\lambda=(1+(ae^{-s})^8)/2\). To choose \(K\), use \(U=an+1+mG_*\) with \(G_*\) the indicated sum of geometric variables. An upper bound for the eighth norm of the new mark count is
\[
 e^{-s}\|U\|_8+8\sqrt{\|U\|_8}
 +\left(5^8+\sum_{j\ge1}[(5+4j)^8-(1+4j)^8]\,
       \min\{1,\mathbb P(G_*>j)+2(2\lceil an+1+mj\rceil+1)(1-p_2)^j\}\right)^{1/8}.
\]
For the middle term use at most \(8^8 u^4\) surviving tuples for \(u\ge1\) centered indicators. Dropping the minimum in the sum and bounding the ceiling by its argument plus one gives a polynomial of degree at most one under the last root. Also use \(\|U\|_8\le an+1+m\|G_*\|_8\). Thus one can choose any \(K\) large enough for \(1+\) the eighth power of this upper bound to be at most \(\lambda V(n)\) for all \(n>K\).

### 3. Small blocks and regeneration

When \(n\le K\) use the following single-block procedure instead. Set the current site to 0. Choose the orientation by an independent fair coin, interchanging left and right throughout this procedure when indicated. On either side, among the \(K+1\) disjoint pairs at outward distances \((2,3),(4,5),\ldots,(2K+2,2K+3)\), choose the nearest pair disjoint from \(S\). Denote by \(I\) the interval through both pairs, including the endpoints. The following event has probability at least \(\eta_s>0\) uniformly in the state and \(0<q\le1\), as well as for the limiting rule.

1. Each selected pair starts low then high in outward order and has no refresh up to time \(3/4\). Forbid all internal rate-one proposals in \(I\) up to \(3/4\), and all rate-one proposals out of 0 thereafter in this block.
2. Every site between the two inner pair sites refreshes to low exactly once in the first quarter, with no other refresh in that quarter. Keep this low configuration through \(1/2\). Between \(1/2\) and \(3/4\) allow exactly one refresh to high at \(-1\) in \((1/2,5/8)\) and one at \(+1\) in \((5/8,3/4)\), with no other refresh in that interior. Keep the resulting central triple unchanged through time 1.
3. At each of those two changes to high the walker is at 0. In the last quarter every site of \((S\cup I)\setminus\{-1,0,1\}\) gets at least one refresh, without conditioning its final bit.

The clock and bit requirements have a uniform positive probability by the bounded number of sites and the choice of unmarked pairs. For step 3, the first observation is preceded by at least \(1/4\) units of motion on a fixed all-low path with reflecting ends at the two inner pair sites. From every initial point the probability of being at 0 is bounded below uniformly. Indeed the minimum transition probability to 0 at time \(1/4\) for rate-one path motion is positive on these finitely many paths, and it is a lower bound at every later time by the semigroup property. After the first change and conditional on being at 0, motion is symmetric on the remaining right part of the low path. The diagonal probability at 0 is at least the reciprocal path size by the spectral expansion. After the second change the walker is trapped through the block end. The same estimates hold for the limiting rule.

For clarity, evaluate the clock and bit requirements up to \(3/4\) before testing the walk. If they fail, expose the finite data in \(S\cup I\) for the block and extend the interval outwards as needed to static stopping pairs using the same test as in Section 1 for the full unit time. If they pass, the walker through \(3/4\) stays in \(I\). Sample it through that time, retaining the two observations. If the position test or the last-quarter conditions fail, fill in the remaining conditional data and use the same full-block extension for the rest as needed. Retain the final bits in \(S\) and the entire explored interval on failure. Full-block extension has uniformly geometric tails beyond the bounded number of pairs meeting \(S\), by the independent unmarked-pair test with probability \(e^{-4s-2}/4\). In particular the unconditional eighth moments of final mark count and maximum displacement on attempts are uniformly bounded. Tests of the walk made before an extension depend only on the already confined part, so no conditioning on a fast trajectory outside the sampled interval is needed.

On success retain only the central triple. No data used after \(3/4\) needs the final bits at refreshed sites outside that triple. Thus all other sites are independent and fair conditional even on the past sampled walk and the success. This is a regeneration, with the same state at every success. The orientation coin makes the procedure reflection symmetric in distribution.

### 4. Tails, evaluation and order of limits

Start at the central triple. Let \(\tau\) be the first positive number of whole time blocks through a success, \(Y\) the total displacement there. Successive cycles are independent and identically distributed, with \(\mathbb E Y=0\) by reflection. The initial run from empty marks is only a delay. Here are uniform bounds for both starts.

From (5) the time \(H\) to enter \(n\le K\) has \(\mathbb P(H>j)\le\lambda^j V(n)\), by iteration outside the small set. For \(1<z<1/\lambda\) this gives \(\mathbb E z^H\le1+(z-1)V(n)/(1-z\lambda)\). Let \(C_0\) bound the conditional mean of \(V\) just after a small-block attempt. The weighted probability of failure times \(z\) to the power of the time through the next return is at most
\[
 z\big(1-\eta_s+(z-1) C_0/(1-z\lambda)\big).
\]
This is strictly below 1 for \(z\) close enough to 1. Summing the successive attempts proves \(\sup_q\mathbb E z^\tau<\infty\). Also \(\sup_{q,j}\mathbb E V(|S_j|)<\infty\) by (5) and the small-block bound, with the process continued after successes. If \(B_j\) bounds movement in block \(j\) by the lengths of the explored intervals, then \(\sup_{q,j}\mathbb E B_j^8<\infty\). Hence the variation bound \(W=\sum_{j=1}^{\tau}B_j\) has uniformly bounded fourth moment by
\[
 \|W\|_4\le\sum_{j\ge1}\|B_j\|_8\,\mathbb P(\tau\ge j)^{1/8}.
\]
This bounds both the endpoint displacement and the maximum excursion from the start of a cycle, regardless of the number of fast jumps.

For \(q>0\) write \((Y_q,\tau_q)\) for this cycle. For deterministic time \(t\), sum the complete displacement of every cycle **started** before \(t\) after the initial delay. Each inclusion is measurable before that cycle. By independence and zero mean the expected square is \(\mathbb E Y_q^2\) times the expected count. Dividing the count by \(t\) gives \(1/\mathbb E\tau_q\) in mean by the strong law and the bound of \(1+t\) on count. The error from including the unfinished cycle is bounded by twice the largest excursion bound among at most \(1+\lceil t\rceil\) cycles, whose squared expectation is \(O(\sqrt{1+t})\) by the fourth moment. The initial delay contributes bounded second moment. Cauchy–Schwarz now gives
\[
 D_{\rm eff}/(qD_0)=\mathbb E Y_q^2/(2\mathbb E\tau_q).
\]
The time units in Section 1 account for the factor \(q\).

For a fixed finite number of blocks the sampling laws converge to those at \(q=0\). One coupling uses common refresh and proposal data and common uniforms for the entries sampled from the fast transition matrices. At every step of the limiting exploration only finitely many variables are needed almost surely. At positive time gaps the rows converge, so the sampled discrete choices eventually agree almost surely, except on the null event of a uniform hitting a limiting subdivision endpoint. This also applies to the success tests. The limiting cycle is finite almost surely by the same drift and return proof. Thus \((Y_q,\tau_q)\to(Y,\tau)\) in law, and the moment estimates give convergence of both expectations in (2).

Formula (2) is finite and positive. For positivity, start from the triple. On both sides let the sites at distances 2, 3, 4, 5 have bits high, high, low, high respectively. In the interval from \(-5\) to 5 forbid all internal rate-one proposals and all refreshes for the block except a single refresh of site \(+1\) to low. This has positive probability. The selected pairs at distances 2, 3 fail the success test. The extension stops on both sides at distances 4, 5. The final position is \(+1\) with probability one half by uniform sampling in the low pair. All eleven sites are now marked. Since \(K\ge20\) the next block can succeed with no further displacement. This proves \(\mathbb P(Y=1)>0\).

The law is also evaluable by truncation. Keeping only cycles completed by block \(J\) incurs \(O_s(z^{-J/2})\) errors in the numerator and denominator by the moment bounds. For fixed \(J\), cap the explored width of each interval at \(M\), discarding a realization if the search would exceed it. The probability of discard is \(O_s(J/M^8)\) by the bounds on \(B_j\), and the expectation errors are \(O_s(\sqrt J/M^4)\). Finally cap the Poisson counts in the deterministic space-time region of radius \(2JM+2K+4\) and length \(J\), using the ordinary Poisson tail and the same Cauchy–Schwarz bound. On this finite region the limiting rule uses only the order of events within each of finitely many deterministic time slices. Conditional on Poisson counts the orders are uniform. All remaining transition probabilities are rational. These estimates require no empirical fitting or exchange of the original two limits.

## Part III. Quantitative two-sided bounds

Both main asymptotics admit explicit error powers. Constants may depend on the indicated fixed parameter. With \(C(q)\) the coefficient of \(\sqrt\kappa\) in equation (1) of Part I, and \(F(s)\) the ratio in equation (2) of Part I (constructed in Part II), one has
\[
 \left|D_{\rm eff}/D_0-d-C(q)\sqrt\kappa\right|=O_q(\kappa^{5/8}),
 \qquad
 \left|D_{\rm eff}/(qD_0)-F(s)\right|=O_s(q^{1/4})
 \quad(\kappa=sq\text{ in the second bound}).
\]
No optimality of the remainder powers is asserted.

### Fixed amplitude

When \(\|\nabla F_h\|=O(h^{1/2}M_h)\), estimate (3) in the main proof replaces the little-oh in (4) by a relative factor \(O(h^{1/4})\). The other relative factor from the test function is \(O(h^{1/2})\). Each column in (9) satisfies this hypothesis, as does its image under a fixed power of \(N\). Thus (10) and the comparisons through (13) have the same \(O(h^{1/4})\) relative improvement at every little-oh. In particular the remainder in (14) is \(O(h^{5/4})\).

For clarity, write \(m=m_1\). Only constants and \(1+\cos\theta\) occur as real spectra in (14). The substitution \(x=\tan(\theta/2)\) gives
\[
 \int \frac{m}{L+m}\frac{d\theta}{2\pi}=\sqrt{\frac{m}{m+4}},
 \qquad
 I(m)=\int \frac{m(1+\cos\theta)}{L+m}\frac{d\theta}{2\pi}
 =\frac{\sqrt{m(m+4)}-m}{2}.
\]
These formulas apply with \(m_2\) as well. The integrated cross contribution is a constant multiple of
\[
 \int\frac{m(m-L)(1+\cos\theta)}{(L+m)^2}\frac{d\theta}{2\pi}
 =I(m)-2m I'(m)=\frac m2\left(1-\sqrt{\frac{m}{m+4}}\right).
\]
Indeed the cross spectrum is proportional to \(1+e^{i\theta}\), and
\((e^{-i\theta}-1)^2(1+e^{i\theta})=-L(1+e^{-i\theta})\).
Thus all integration remainders are \(O(h^2)\). This proves the first bound.

### Fixed scaled rate

Use the construction and estimates in Part II, with the cycle starting from the triple. Compare \(q>0\) with 0 under common underlying bits, clocks and orientation coins. At each fast transition with a common history, couple the finite rows maximally. The coupling uses no information about future clock values beyond what is used in the finite sampling rule.

For any interval with at most \(M\) sites its fast row over a gap \(t>0\) has total variation distance from the projected row at most
\[
 C\sqrt M\, e^{-c t/(qM^2)} .
\]
In unscaled fast time the mean absorption time from a high run, if any low sites exist, is at most \(2M^2\). This follows by solving the unit-rate path hitting-time equations with one reflecting and one absorbing end. Two absorbing ends only shorten the time. Iterate the Markov inequality in periods of \(4M^2\) to bound the probability of no absorption by time \(t/(2q)\). Conditional on earlier absorption, the remaining time is at least \(t/(2q)\). The symmetric path on the hit run has spectral gap \(2-2\cos(\pi/l)\ge 4/l^2\) for length \(l\ge2\), and the initial density has centered \(L^2\) norm at most \(\sqrt l\) under the uniform law. This proves the bound by mixing to the uniform distribution on that run. The entirely high path and initially low cases need only the mixing estimate.

Take
\[
 J=\lceil C_s\log(1/q)\rceil,\qquad M=\lceil q^{-1/14}\rceil,\qquad \delta=q^{3/4}
\]
with \(C_s\) large. For either chain a cycle exceeding \(J\) has probability \(O_s(q)\). An explored width greater than \(M\) before that cutoff has probability \(O_s(J/M^8)\). Otherwise all needed clocks lie in a deterministic interval of radius \(2JM+2K+4\) about the origin over \([0,J]\). This includes earlier marks and the internal proposal edges. In that interval the combined Poisson rate is \(O_s(JM)\). The probability of some two distinct events within time \(\delta\), or any event within \(\delta\) of a deterministic eighth-block boundary, is
\[
 O_s(J^3M^2\delta)
\]
by counting such pairs and individual events. This estimate is unconditional on the explored path. The expected total number of events in the deterministic region is \(O_s(J^2M)\).

Except on the listed events all positive fast gaps are at least \(\delta\). Before the first discrepancy, the number of transitions is bounded by a constant times \(J\) plus the total clock count in the deterministic region. One may pre-sample the field, stop upon exceeding a cutoff, and condition on that field to apply the row bounds and a union bound. The probability of a mismatch of the cycle data is therefore at most
\[
 O_s\left(q+JM^{-8}+J^3M^2\delta+J^2 M^{3/2} e^{-c\delta/(qM^2)}\right)
 = O_s(q^{1/2}).
\]
The polynomial powers in the two middle terms before logarithms are \(4/7\) and \(17/28\), both strictly above \(1/2\). The exponential has an argument of order \(-q^{-3/28}\). Cauchy–Schwarz with the uniform fourth displacement moment and second time moment now bounds both expectation differences by \(O_s(q^{1/4})\). Both denominators are at least 2. This gives the second bound.
