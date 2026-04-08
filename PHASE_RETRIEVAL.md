# Phase Retrieval: A Deep Dive

## Part I: What Is Phase and Why Does It Matter?

### 1.1 The Fourier Transform Decomposes into Magnitude and Phase

Given a signal $f: \mathbb{R}^d \to \mathbb{C}$ (or its discrete counterpart), the Fourier transform is complex-valued:

$$\hat{f}(\xi) = |\hat{f}(\xi)|\, e^{i\phi(\xi)}$$

where $|\hat{f}(\xi)|$ is the **magnitude** (or amplitude) spectrum and $\phi(\xi) = \arg \hat{f}(\xi)$ is the **phase** spectrum. Together they completely specify $\hat{f}$, and hence $f$. The question is: what happens when you lose one of them?

### 1.2 The Oppenheim–Lim Experiment (1981)

The most vivid demonstration of phase's role comes from a simple image experiment. Take two images $A$ and $B$. Compute their Fourier transforms. Now construct a hybrid: combine the **magnitude** of $A$ with the **phase** of $B$, and invert. What do you see?

You see image $B$.

More precisely, the hybrid image is recognizably $B$ — its spatial structure, edges, and layout are preserved — even though every frequency amplitude came from $A$. The converse hybrid (phase of $A$, magnitude of $B$) looks like $A$.

The conclusion: **phase encodes spatial structure** (where edges are, how regions relate to each other), while magnitude encodes **textural and energetic properties** (how much energy is at each frequency). Phase carries the perceptually dominant information.

This is surprising and sets up the central tension: phase seems to carry "most" of the information, yet as we'll see, magnitude alone is often sufficient for recovery. How can both be true?

### 1.3 Why Phase Gets Lost in Practice

Many physical measurement systems record intensity $|\hat{f}(\xi)|^2$ rather than the complex field $\hat{f}(\xi)$, because detectors respond to photon counts (energy), not electric field amplitude. This happens in:

- **X-ray crystallography:** a crystal diffracts X-rays, and a detector records the diffraction pattern intensity. This is $|\hat{\rho}(\mathbf{k})|^2$ where $\rho$ is the electron density.
- **Electron microscopy:** particularly in coherent diffractive imaging (CDI).
- **Astronomy:** optical interferometry measures visibility amplitudes.
- **Optics and laser physics:** any scenario involving coherent illumination and intensity detection.

In all these cases, the measurement is

$$y(\xi) = |\hat{f}(\xi)|^2,$$

and the goal is to recover $f$. This is the **phase retrieval problem**.


## Part II: When Is Phase Retrieval Possible?

### 2.1 Trivial Ambiguities

Even in the best case, phase retrieval can only recover $f$ up to certain ambiguities that don't change $|\hat{f}|$:

1. **Global phase shift:** $f(x) \to e^{i\theta} f(x)$ gives $\hat{f}(\xi) \to e^{i\theta}\hat{f}(\xi)$, so $|\hat{f}|$ is unchanged.
2. **Spatial translation:** $f(x) \to f(x - x_0)$ gives $\hat{f}(\xi) \to e^{-2\pi i x_0 \cdot \xi} \hat{f}(\xi)$, which only changes the phase.
3. **Conjugate inversion:** $f(x) \to \overline{f(-x)}$ gives $\hat{f}(\xi) \to \overline{\hat{f}(\xi)}$, preserving magnitude.

Any solution method must accept these ambiguities. We say recovery is achieved "up to trivial ambiguities."

### 2.2 The 1D Disaster

In one dimension, phase retrieval from Fourier magnitude is **generically non-unique** (ignoring trivial ambiguities). The reason is algebraic and clean.

Consider a discrete signal $f[0], f[1], \ldots, f[N-1]$. Its $z$-transform is the polynomial

$$F(z) = \sum_{n=0}^{N-1} f[n]\, z^{-n}.$$

The Fourier magnitude $|\hat{f}(\xi)|^2$ on the unit circle determines $F(z) \overline{F(1/\bar{z})}$, which is the **autocorrelation**. Factor $F(z)$ into irreducible factors:

$$F(z) = c \prod_{k} (z - z_k).$$

Then the autocorrelation determines the set of zero pairs $\{z_k, 1/\bar{z}_k\}$, but for each pair, you're free to choose either $z_k$ or $1/\bar{z}_k$ as the zero of $F$. With $M$ zero-pairs, this gives $2^M$ distinct signals sharing the same Fourier magnitude.

**Example.** Let $f = [1, 2, 3]$, so $F(z) = 1 + 2z^{-1} + 3z^{-2}$. The zeros of $F$ are at $z = \frac{-2 \pm \sqrt{4 - 12}}{2} = \frac{-1 \pm i\sqrt{2}}{3}$ (approximately). For each zero $z_k$ inside the unit circle, we can replace it with $1/\bar{z}_k$ outside the unit circle, producing a different signal $g$ with $|\hat{g}| = |\hat{f}|$. In this case $g = [3, 2, 1]$ (the time-reversal, which is the conjugate-inversion ambiguity), but for longer signals the non-trivial ambiguities proliferate.

**The fundamental obstacle in 1D:** the factorization of a univariate polynomial over $\mathbb{C}$ allows independent root-flipping.

### 2.3 The 2D Miracle

In two or more dimensions, the situation changes dramatically. Hayes (1982) proved:

> **Theorem.** For $d \geq 2$, a finite-extent signal $f: \mathbb{Z}^d \to \mathbb{C}$ is determined up to trivial ambiguities by $|\hat{f}|^2$, generically (i.e., for all signals outside a set of measure zero).

The reason: the $z$-transform $F(z_1, z_2)$ is now a polynomial in two variables. Its zero set is a complex curve (codimension 1 in $\mathbb{C}^2$), and factoring a multivariate polynomial is much more constrained than factoring a univariate one. Generically, the only factorizations correspond to the trivial ambiguities.

More precisely: the autocorrelation $F(z_1, z_2) \overline{F(1/\bar{z}_1, 1/\bar{z}_2)}$ typically has a unique factorization (up to trivial factors) because the zero set of a bivariate polynomial is irreducible for generic coefficient choices. The "root-flipping" freedom of 1D does not generalize, because you can't independently flip pieces of a curve the way you flip isolated roots.

**Caveat:** "generic" means this holds for almost all signals, but there exist specific signals (e.g., separable signals $f(x,y) = g(x)h(y)$) where uniqueness fails. In practice, real-world signals like images and molecular densities are never in this degenerate set.

### 2.4 What Additional Constraints Help in 1D?

Since 1D Fourier magnitude alone is insufficient, people impose **additional priors**:

- **Non-negativity:** if $f \geq 0$, the ambiguity is greatly reduced (though not always eliminated).
- **Compact support with known bounds:** knowing that $f$ is zero outside $[0, L]$ restricts the zero-flipping freedom.
- **Minimum phase:** if $f$ is minimum-phase (all zeros of $F(z)$ inside the unit circle), then $|\hat{f}|$ determines $f$ uniquely. This is the basis of cepstral analysis in speech processing.
- **Redundant / structured measurements:** instead of measuring $|\hat{f}(\xi)|^2$ at Nyquist-spaced frequencies, use oversampled, masked, or randomized measurements. This is the modern approach (see Part IV).

### 2.5 Information-Theoretic Counting

A sanity check: a complex signal of length $N$ has $2N$ real degrees of freedom (real and imaginary parts). Fourier magnitude $|\hat{f}|^2$ provides $N$ real measurements (exploiting conjugate symmetry). So we have $N$ measurements for $2N$ unknowns — a factor-of-2 deficit.

But the trivial ambiguities remove some degrees of freedom (1 for global phase, $d$ for translation, 1 for conjugate inversion), and the magnitude measurements are quadratic (not linear) in the signal, which changes the counting. The quadratic structure means the $N$ magnitude measurements carry more information than $N$ linear measurements would.

In 2D, the algebraic constraints from irreducibility of the zero set effectively compensate for the information deficit. In 1D, they don't.


## Part III: Classical Algorithms

### 3.1 Gerchberg–Saxton (1972)

The first iterative phase retrieval algorithm, designed for electron microscopy. The setup: you know $|\hat{f}(\xi)|$ (from the diffraction pattern) and $|f(x)|$ (from a direct image). You want the phase.

**Algorithm:**
1. Start with an initial guess $f_0(x) = |f(x)| e^{i\phi_0(x)}$ with random phases.
2. Fourier transform: $\hat{g}_k = \mathcal{F}[f_k]$.
3. **Fourier constraint:** replace magnitude with the known one: $\hat{g}_k' = |\hat{f}| \cdot e^{i \arg \hat{g}_k}$.
4. Inverse Fourier transform: $f_k' = \mathcal{F}^{-1}[\hat{g}_k']$.
5. **Real-space constraint:** replace magnitude with the known one: $f_{k+1} = |f| \cdot e^{i \arg f_k'}$.
6. Repeat until convergence.

Each step is a **projection** onto a constraint set:
- Step 3 projects onto $\{g : |g(\xi)| = |\hat{f}(\xi)|\}$ in Fourier space.
- Step 5 projects onto $\{g : |g(x)| = |f(x)|\}$ in real space.

This is **alternating projections** between two sets. If both sets were convex, convergence to the intersection would be guaranteed (von Neumann's theorem). But these sets are non-convex (they're magnitude constraints, which define spheres/annuli, not half-spaces). So convergence is not guaranteed and the algorithm can stagnate.

### 3.2 Fienup's Algorithms (1982)

Fienup developed several variants for the harder problem where you know $|\hat{f}|$ but the real-space constraint is only a **support constraint** (you know $f(x) = 0$ outside some region $S$) and possibly non-negativity.

**Error Reduction (ER):**
Same structure as Gerchberg–Saxton, but step 5 becomes: set $f_{k+1}(x) = f_k'(x)$ inside the support $S$, and $f_{k+1}(x) = 0$ outside $S$. This is the projection onto the support constraint. Like Gerchberg–Saxton, it's alternating projections and can stagnate.

**Hybrid Input–Output (HIO):**
The key innovation. Instead of hard projection in real space, use a feedback rule:

$$f_{k+1}(x) = \begin{cases} f_k'(x) & \text{if } x \in S \text{ and } f_k'(x) \text{ satisfies constraints} \\ f_k(x) - \beta f_k'(x) & \text{otherwise} \end{cases}$$

where $\beta \in (0,1)$ is a feedback parameter (typically $\beta \approx 0.9$). This is **not** a projection — it's a "reflect and push" step that prevents stagnation. HIO can escape local minima that trap ER, and it is dramatically more effective in practice.

Fienup showed empirically that HIO converges reliably for 2D signals with compact support, often within a few hundred iterations. Understanding *why* HIO works so well despite the non-convexity was an open problem for decades (and arguably still is).

### 3.3 The Projection Geometry

To understand these algorithms, think about two sets in a high-dimensional space:

- $A = \{f : |\mathcal{F}[f](\xi)| = M(\xi)\ \forall \xi\}$ — the set of signals consistent with measured magnitudes.
- $B = \{f : f(x) = 0 \text{ for } x \notin S\}$ — the set of signals consistent with the support constraint.

$B$ is a linear subspace (convex). $A$ is a non-convex set (it's a product of circles in Fourier space — at each frequency $\xi$, the Fourier coefficient lies on a circle of radius $M(\xi)$).

**ER = alternating projections:** $f_{k+1} = P_B P_A f_k$.

**HIO ≈ Douglas–Rachford:** Bauschke, Combettes, and Luke (2002) showed that HIO is closely related to the Douglas–Rachford (DR) algorithm:

$$f_{k+1} = f_k + P_B(2P_A f_k - f_k) - P_A f_k = f_k + P_B R_A f_k - P_A f_k$$

where $R_A = 2P_A - I$ is the **reflection** operator. DR is known to converge for the intersection of a convex and a non-convex set under mild conditions, and this connection partially explains HIO's superior performance: it explores the geometry more aggressively than simple alternating projections.

### 3.4 Practical Considerations and Failure Modes

**Stagnation.** ER provably decreases the error $\|P_A f - P_B P_A f\|$ at each step, but can converge to a fixed point that is not in $A \cap B$ (a "gap" between the two sets caused by non-convexity). HIO can escape such stagnation but may oscillate.

**Twin image.** In the Fourier phase retrieval setting with centrosymmetric support, the conjugate-inversion ambiguity $f(x) \leftrightarrow \overline{f(-x)}$ creates a "twin image" problem. The algorithm may converge to a superposition of the true image and its twin. Additional asymmetry in the support or oversampling helps resolve this.

**Initialization.** Random initialization works surprisingly often in 2D, but convergence speed depends strongly on the initial guess. Modern methods (see Part IV) use spectral initialization to start close to the solution.

**Oversampling.** Measuring $|\hat{f}|^2$ at more than the Nyquist rate (i.e., on a finer grid than the signal's support would require) provides additional constraints. Miao, Sayre, and Chapman (1998) showed that 2× oversampling in each dimension (4× total in 2D) is generally sufficient for unique recovery, and this has become standard in coherent diffractive imaging.


## Part IV: The Modern Era (2010s–Present)

### 4.1 Reframing: Beyond Fourier Measurements

The modern treatment generalizes the problem. Instead of measuring $|\hat{f}(\xi)|^2$, consider generic quadratic measurements:

$$y_i = |\langle a_i, x \rangle|^2, \qquad i = 1, \ldots, m$$

where $x \in \mathbb{C}^n$ is the signal and $a_1, \ldots, a_m \in \mathbb{C}^n$ are known measurement vectors. The Fourier case corresponds to $a_i$ being rows of the DFT matrix, but allowing general (e.g., random Gaussian) $a_i$ opens up new algorithmic possibilities.

**Key question:** How many measurements $m$ do we need as a function of $n$ for unique recovery?

- **Information-theoretic lower bound:** $m \geq 2n - 1$ for real signals, $m \geq 4n - 4$ for complex signals (Conca et al., 2015).
- **Sufficient for generic measurements:** $m \geq 4n$ (complex) or $m \geq 2n$ (real) with high probability for Gaussian $a_i$.

### 4.2 PhaseLift: Convex Relaxation via Matrix Lifting (2013)

Candès, Strohmer, and Voroninski introduced a beautiful reformulation. Note that

$$y_i = |\langle a_i, x \rangle|^2 = \langle a_i, x \rangle \langle x, a_i \rangle = a_i^* (xx^*) a_i = \operatorname{tr}(a_i a_i^* X)$$

where $X = xx^* \in \mathbb{C}^{n \times n}$ is a rank-1 positive semidefinite matrix. The measurements are **linear in $X$**, even though they were quadratic in $x$.

The phase retrieval problem becomes:

$$\text{find } X \succeq 0 \text{ such that } \operatorname{tr}(A_i X) = y_i,\ i = 1, \ldots, m, \quad \operatorname{rank}(X) = 1.$$

This is still hard (rank constraints are non-convex). But **drop the rank constraint** to get:

$$\text{minimize } \operatorname{tr}(X) \quad \text{subject to } X \succeq 0,\ \operatorname{tr}(A_i X) = y_i.$$

This is a **semidefinite program** (SDP), solvable in polynomial time. The miracle: for Gaussian measurements with $m \geq Cn$ (for a universal constant $C$), the SDP solution is exactly rank-1 and equals $xx^*$. In other words, the convex relaxation is tight.

**The analogy to compressed sensing** is exact: PhaseLift does for quadratic measurements what basis pursuit ($\ell_1$ minimization) does for linear measurements. In both cases, a convex surrogate for a combinatorial objective (rank-1 vs. sparsity) succeeds because of geometric properties of random measurement ensembles.

**Drawback:** PhaseLift requires solving an $n \times n$ SDP, which costs $O(n^3)$ per iteration and $O(n^2)$ storage — prohibitive for large signals (e.g., megapixel images where $n \sim 10^6$).

### 4.3 Wirtinger Flow: Gradient Descent on the Non-Convex Landscape (2015)

Candès, Li, and Soltanmanesh asked: can we just do gradient descent on the natural non-convex loss?

$$\min_{z \in \mathbb{C}^n} \mathcal{L}(z) = \frac{1}{2m} \sum_{i=1}^m \left(|\langle a_i, z \rangle|^2 - y_i\right)^2.$$

This is a quartic polynomial in $z$ — highly non-convex with potentially many critical points. Gradient descent on such a landscape should, by conventional wisdom, get stuck in local minima.

**The surprise:** with a carefully chosen initialization (spectral method, see below) and Gaussian measurements, gradient descent converges to $x$ (up to global phase) at a geometric rate.

**Spectral initialization.** Compute the leading eigenvector of

$$Y = \frac{1}{m} \sum_{i=1}^{m} y_i\, a_i a_i^*.$$

By the law of large numbers, $Y \approx \mathbb{E}[y_i\, a_i a_i^*]$, which is a rank-1 perturbation of a scaled identity. Its leading eigenvector approximates $x$ (up to phase) with error $O(1/\sqrt{m})$.

**Wirtinger gradient.** Since $\mathcal{L}$ is a function of $z$ and $\bar{z}$ (it's real-valued but $z$ is complex), the gradient is computed via Wirtinger calculus:

$$\nabla_{\bar{z}} \mathcal{L}(z) = \frac{1}{m} \sum_{i=1}^{m} \left(|\langle a_i, z \rangle|^2 - y_i\right) \langle a_i, z \rangle\, a_i.$$

**Convergence guarantee:** For $m \geq Cn\log n$ Gaussian measurements, Wirtinger Flow with spectral initialization satisfies

$$\operatorname{dist}(z_k, x) \leq \left(1 - \frac{\mu}{n}\right)^k \operatorname{dist}(z_0, x),$$

converging to machine precision in $O(n \log(1/\epsilon))$ gradient steps, each costing $O(mn)$. Total complexity: $O(mn^2 \log(1/\epsilon))$, or $O(n^3 \log n \log(1/\epsilon))$ since $m = O(n \log n)$.

This is dramatically cheaper than PhaseLift's SDP.

### 4.4 Why Does Non-Convex Optimization Work?

The success of Wirtinger Flow (and subsequent algorithms) prompted a deeper investigation of the loss landscape. Two complementary explanations have emerged:

**No spurious local minima.** Sun, Qu, and Wright (2018) proved that for Gaussian measurements with $m \geq Cn$, the intensity-based loss function

$$\mathcal{L}(z) = \frac{1}{4m} \sum_{i=1}^m \left(|\langle a_i, z \rangle|^2 - |\langle a_i, x \rangle|^2\right)^2$$

has **no spurious local minima**. Every local minimum is a global minimum (equal to $x$ up to global phase). There are saddle points, but they all have a direction of negative curvature, so gradient descent with perturbation escapes them.

**Local strong convexity near the solution.** In a basin around the true signal, the loss function is locally strongly convex (restricted to the appropriate quotient space modulo global phase). Spectral initialization lands within this basin, and gradient descent contracts from there.

This is part of a broader phenomenon: many non-convex problems in signal processing (matrix completion, blind deconvolution, dictionary learning) have "benign" optimization landscapes where local search succeeds despite non-convexity. Understanding when and why this happens is a major theme in contemporary optimization theory.

### 4.5 Subsequent Algorithms and Refinements

After Wirtinger Flow, a rapid sequence of improvements appeared:

**Truncated Wirtinger Flow (TWF):** Chen and Candès (2017) added a truncation step, discarding outlier measurements in each gradient computation. This reduces the sample complexity to $m \geq Cn$ (removing the log factor) and improves robustness to noise.

**Reshaped Wirtinger Flow (RWF):** Zhang and Liang (2016) used a different loss function — the amplitude-based loss $\sum (|\langle a_i, z \rangle| - \sqrt{y_i})^2$ instead of the intensity-based loss. This has better curvature properties and converges faster.

**Truncated Amplitude Flow (TAF):** Wang, Giannakis, and Eldar (2018) combined amplitude-based loss with truncation for optimal sample complexity and computational efficiency.

**Stochastic / incremental methods:** For very large $m$, computing the full gradient is expensive. Stochastic gradient variants (using mini-batches of measurements) converge with per-iteration cost $O(n)$ instead of $O(mn)$.

### 4.6 The Structured Measurement Approach: Coded Diffraction Patterns

In practice, we often can't use Gaussian random measurements — the physics dictates Fourier measurements. But we *can* modify the illumination. In **coded diffraction patterns (CDPs)**, you apply $L$ different known masks $d_\ell[n]$ to the signal before measuring the Fourier magnitude:

$$y_{\ell,k} = \left|\sum_n f[n]\, d_\ell[n]\, e^{-2\pi i kn/N}\right|^2, \qquad \ell = 1, \ldots, L.$$

Each mask gives $N$ intensity measurements, so $L$ masks give $m = LN$ total measurements. With $L \geq 3$ random masks, the signal is determined and algorithms like Wirtinger Flow converge.

This is physically realizable: in optics, the masks can be random phase plates, spatial light modulators, or even just different defocus settings. **Ptychography** is a related technique where the "masks" are overlapping spatial windows (the sample is illuminated at different positions with a localized probe), giving measurements:

$$y_{j,k} = \left|\mathcal{F}\left[f \cdot w(\cdot - r_j)\right](k)\right|^2$$

where $w$ is the probe function and $r_j$ are scan positions. The overlap between adjacent windows provides the redundancy needed for phase retrieval.

Ptychography has become the workhorse of modern coherent X-ray imaging and achieves nanometer-scale resolution. The key insight: **you trade hardware complexity (structured illumination) for algorithmic tractability**.


## Part V: Connections and Broader Perspective

### 5.1 Phase Retrieval and the Moment Problem

The intensity measurement $y = |\hat{f}(\xi)|^2$ is the Fourier transform of the **autocorrelation** $R_f(\tau) = \int f(x) \overline{f(x - \tau)}\, dx$. So phase retrieval is equivalent to: given the autocorrelation of a signal, recover the signal.

This is a classical problem with roots in the **trigonometric moment problem**: given moments $c_k = \int e^{-ik\theta} d\mu(\theta)$, recover the measure $\mu$. The autocorrelation provides $|c_k|^2$, which is a subset of the moment information. The non-uniqueness in 1D phase retrieval is precisely the non-uniqueness of the spectral factorization problem in the theory of stationary processes.

### 5.2 Phase Retrieval and Compressed Sensing

The two fields share deep structural parallels:

| | Compressed Sensing | Phase Retrieval |
|---|---|---|
| Measurements | $y_i = \langle a_i, x \rangle$ (linear) | $y_i = \langle a_i, x \rangle ^2$ (quadratic) |
| Prior on $x$ | Sparse ($\|x\|_0 \leq s$) | Often none (or support) |
| Convex relaxation | $\ell_1$ minimization | PhaseLift (SDP) |
| Sample complexity | $m = O(s \log(n/s))$ | $m = O(n)$ |
| Non-convex success | IHT, CoSaMP | Wirtinger Flow, TAF |
| Landscape benignity | RIP implies no local minima | No spurious local minima for Gaussian |

**Sparse phase retrieval** combines both: recover a sparse signal from phaseless measurements. This requires $m = O(s^2 \log n)$ generic measurements (the quadratic nature makes sparsity harder to exploit) and has its own algorithms (GESPAR, sparse Wirtinger Flow, thresholded WF).

### 5.3 The Role of Redundancy

A unifying theme across all of Part IV: **redundancy in measurements compensates for the loss of phase**. The $O(n)$ measurement threshold means you need roughly $4\times$ oversampling (complex case) relative to the signal dimension. This is strikingly economical — you've lost half the information (the phase), but you only need a constant-factor increase in measurements to get it back.

The deep reason: the magnitude measurements $|\langle a_i, x \rangle|^2$ are not arbitrary quadratics — they're rank-1 quadratics with a special algebraic structure. This structure means they carry much more information than generic quadratic measurements would. In particular, the magnitudes encode all the **relative phases** between pairs of Fourier coefficients (via the polarization identity), so the absolute phases are the only truly lost information — and that's just a single degree of freedom (global phase).

### 5.4 Phase Retrieval in Quantum Mechanics

In quantum mechanics, a pure state $|\psi\rangle \in \mathbb{C}^n$ is only defined up to global phase — physically, $|\psi\rangle$ and $e^{i\theta}|\psi\rangle$ are the same state. Measurements in a basis $\{|a_i\rangle\}$ give probabilities $p_i = |\langle a_i | \psi \rangle|^2$. So **quantum state tomography** is phase retrieval.

The question "how many measurement bases do you need to determine $|\psi\rangle$?" is exactly the question of phase retrieval sample complexity. For $\mathbb{C}^n$, the answer is: $n+1$ orthonormal bases suffice (corresponding to $(n+1)n$ measurements, which is more than $4n$ but uses structured measurements). Designing *optimal* measurement bases is an active area connecting phase retrieval to quantum information, frame theory, and algebraic geometry.

### 5.5 Open Problems and Current Frontiers

**Fourier phase retrieval with minimal oversampling.** For structured (Fourier) measurements, the precise sample complexity is still not fully resolved. How much oversampling is truly necessary and sufficient in 2D? The conjectured answer is $2\times$ in each dimension ($4\times$ total), matching the Miao–Sayre–Chapman condition, but rigorous proofs are limited.

**Robustness to noise.** All practical measurements are noisy. While algorithms like TWF and RWF have noise-tolerance guarantees for Gaussian measurements, the Fourier case (which is what matters physically) has weaker theoretical backing. Bridging the gap between Gaussian theory and Fourier practice is a major open problem.

**Non-convex landscape for structured measurements.** The "no spurious local minima" results are proved for Gaussian measurements. For Fourier measurements (with or without masks), the landscape structure is much less understood. Empirically, algorithms work well, but the theory lags.

**Phase retrieval from correlations.** Instead of $|\hat{f}(\xi)|^2$ (second-order correlations), what if you have access to higher-order correlations like the **bispectrum** $\hat{f}(\xi_1)\hat{f}(\xi_2)\overline{\hat{f}(\xi_1 + \xi_2)}$? The bispectrum preserves phase information (it's phase-sensitive!) and determines $f$ up to translation. This connects to the method of moments in statistics, cryo-electron microscopy (cryo-EM), and multi-reference alignment. The computational complexity of recovering a signal from its bispectrum is an active research area, with connections to invariant theory and computational algebra.

**Phase retrieval meets deep learning.** Learned priors (neural network generators, denoisers, or regularizers) can replace or augment the support/sparsity constraints used in classical algorithms. Early results show that plug-and-play and unrolled algorithms can dramatically improve phase retrieval for natural images, but theoretical understanding is nascent.
