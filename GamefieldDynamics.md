# GamefieldDynamics — Mathematical Foundations

> **Scope:** A self-contained mathematical foundation for describing a structured subclass of dynamical systems on smooth manifolds via state-dependent games on tangent spaces. It separates non-cooperative (classical / unentangled) regimes from cooperative (entangled) regimes, closes the constitutive loopholes that would collapse the theory into a tautology, and proves exactly when the passage between gamefields and dynamical systems is strictly one-way.

---

## 0. Notation and Geometric Preliminaries

This document assumes comfort with abstract mathematics (linear algebra, multivariable calculus, basic category theory) without relying on unstated differential-geometry shorthand. All recurring spaces and operators are fixed here:

- **Smooth manifold ($M$):** A space locally diffeomorphic to $\mathbb{R}^d$. We write $C^\infty(M, \mathbb{R})$ for the space of smooth real-valued functions $F : M \to \mathbb{R}$.
- **Tangent space ($T_m M$) and tangent bundle ($TM$):** At each point (state) $m \in M$, the tangent space $T_m M$ is the $d$-dimensional real vector space of infinitesimal velocities at $m$. The tangent bundle $TM := \bigsqcup_{m \in M} T_m M$ is the disjoint union of all tangent spaces, viewed as a smooth $2d$-dimensional manifold of pairs $(m, v)$ with $v \in T_m M$.
- **Differential / pushforward ($d\phi_m$):** For a smooth map $\phi : M \to N$ between manifolds, its differential at $m \in M$ is the linear map $d\phi_m : T_m M \to T_{\phi(m)} N$ (in local coordinates, multiplication by the Jacobian matrix of $\phi$ at $m$). For a scalar function $F \in C^\infty(M, \mathbb{R})$, $dF(m) : T_m M \to \mathbb{R}$ is the linear functional sending $v \in T_m M$ to the directional derivative of $F$ at $m$ along $v$.
- **Vector field and covector field (1-form):**
  - A smooth **vector field** $X$ on $M$ smoothly assigns a tangent vector $X(m) \in T_m M$ to each $m \in M$.
  - A smooth **covector field** (also called a **1-form**) $\alpha$ on $M$ smoothly assigns a linear functional $\alpha(m) : T_m M \to \mathbb{R}$ to each $m \in M$.
  - A covector field $\alpha$ is **exact** if $\alpha = dF$ for some global smooth function $F \in C^\infty(M, \mathbb{R})$, and **closed** if it is *locally* exact (in local coordinates $\alpha = \sum_a \alpha_a\, dx^a$, this means symmetric mixed partials: $\frac{\partial \alpha_a}{\partial x^b} = \frac{\partial \alpha_b}{\partial x^a}$, i.e., zero curl). Every exact 1-form is closed; on a simply connected space such as $\mathbb{R}^d$, the converse also holds.
- **Closed skew-symmetric 2-form ($\omega$):** A smooth field of bilinear maps $\omega_m : T_m M \times T_m M \to \mathbb{R}$ that is skew-symmetric ($\omega_m(u, v) = -\omega_m(v, u)$) and **closed** (its exterior derivative vanishes, written $d\omega = 0$; in local coordinates $\omega = \frac{1}{2}\sum_{a,b} \omega_{ab}(x)\, dx^a \wedge dx^b$, closedness is the cyclic integrability condition $\frac{\partial \omega_{bc}}{\partial x^a} + \frac{\partial \omega_{ca}}{\partial x^b} + \frac{\partial \omega_{ab}}{\partial x^c} = 0$, automatically satisfied by any constant-coefficient skew-symmetric form such as $\sum_i dq_i \wedge dp_i$). If $\omega_m$ is also nondegenerate at every $m$ (meaning $\omega_m(u, v) = 0$ for all $v$ implies $u = 0$), then $(M, \omega)$ is a **symplectic manifold**.
- **Smooth vector subbundle ($W \subseteq TM$):** A smoothly varying choice of linear subspace $W(m) \subseteq T_m M$ whose dimension is constant on each connected component of $M$.
- **Riemannian metric ($g$):** A smooth field of symmetric, positive-definite inner products $g_m : T_m M \times T_m M \to \mathbb{R}$. On a Riemannian manifold, the **gradient** $\nabla_g F(m) \in T_m M$ of $F \in C^\infty(M, \mathbb{R})$ is the unique tangent vector satisfying $g_m(\nabla_g F(m), v) = dF(m)(v)$ for all $v \in T_m M$.
- **Kähler manifold ($M, g, J, \omega$):** A smooth (necessarily even-dimensional) manifold equipped with a Riemannian inner product $g$, a smooth linear complex structure $J_m : T_m M \to T_m M$ satisfying $J_m^2 = -\mathrm{Id}$ and $g_m(J_m u, J_m v) = g_m(u, v)$, such that the skew-symmetric 2-form $\omega_m(u, v) := g_m(J_m u, v)$ is closed ($d\omega = 0$). Concrete examples are $\mathbb{C}^n$ (with real Euclidean inner product and $J(v) = i v$) and any smooth complex submanifold of $\mathbb{C}^n$.

---

## 1. Core Idea and the Non-Tautology Criterion

Let $M$ be a smooth manifold representing the state space of a system composed of a finite set of interacting subsystems ("players") $P = \{1, \dots, N\}$.

**Core geometric idea:** Assign to each state $m \in M$ a game $g(m)$ whose strategy/outcome space is the tangent space $T_m M$ and whose payoff map assigns a real utility to every player:
$$m \in M \;\longmapsto\; g(m) : T_m M \to \mathbb{R}^P \;\longmapsto\; \dot{m} \in \mathrm{Eq}\big(g(m)\big) \subseteq T_m M.$$
The instantaneous velocity $\dot{m}$ of the dynamical system at state $m$ is determined by solving for the equilibrium set $\mathrm{Eq}(g(m))$ of the tangent-space game at $m$.

**The tautology trap (why unrestricted games are vacuous):**
If $g(m) : T_m M \to \mathbb{R}^P$ is allowed to be an *arbitrary* smooth function of $(m, v) \in TM$, then **every** smooth vector field $X$ on $M$ can be realized trivially: choose any Riemannian metric and splitting $X(m) = \sum_{k=1}^N X_k(m)$, and set
$$u_k^m(v) \;=\; -\frac{1}{2}\,\|v_k - X_k(m)\|^2.$$
That merely wraps a pre-solved ODE inside a quadratic bowl and reads it back out. Even subtler loopholes exist: allowing arbitrary covector fields $\alpha_k$, arbitrary state-dependent cross-velocity couplings $B_k(m)(v_k, v_{-k})$, or unconstrained non-reciprocal potentials paired with a symplectic form can all smuggle arbitrary vector fields back into the theory (Section 4.2 exhibits these loopholes explicitly).

To make the framework genuinely substantive—describing a **structured subclass** of dynamical systems rather than rebranding arbitrary ODEs—we separate two architectural layers:

1. **Kinematic layer ($\mathbf{RawGameField}_P$):** Fixes the exact tangent-bundle geometry of strategies (showing how non-cooperative classical games transition into cooperative games when player subspaces overlap under entanglement) and defines the equilibrium operators $\mathrm{Eq}$.
2. **Constitutive layer ($\mathbf{GameField}_P \subset \mathbf{RawGameField}_P$):** Restricts payoffs to be built exclusively from **intrinsic state-level geometric data on $M$** (global scalar potentials, symmetric positive-semidefinite dissipation forms, closed skew-symmetric 2-forms subject to symplectic reciprocity, and Kähler structures)—never pre-computed velocity fields.

As proved in Section 5, these constitutive axioms strictly restrict which dynamical systems can arise—blocking single-player curl, blocking attracting/repelling limit cycles in shared-energy systems, and proving that **no general reverse functor $\mathbf{Dyn}_{\mathrm{det}} \to \mathbf{GameField}_P$ exists** for any number of players.

---

## 2. Category 1: Dynamical Systems on Manifolds ($\mathbf{Dyn}$ and $\mathbf{Dyn}_{\mathrm{det}}$)

Equilibria of multi-player games—especially cooperative games with conflicting utilities—can be empty, unique, or set-valued. The natural target category is therefore **differential inclusions** on smooth manifolds, which contains ordinary deterministic vector fields as a full subcategory.

### Definition 2.1 (Categories $\mathbf{Dyn}$ and $\mathbf{Dyn}_{\mathrm{det}}$)
- **Objects of $\mathbf{Dyn}$:** Pairs $(M, F)$, where $M$ is a smooth manifold and $F$ assigns to each state $m \in M$ a subset $F(m) \subseteq T_m M$ of admissible velocities (representing the differential inclusion $\dot{m} \in F(m)$).
- **Morphisms of $\mathbf{Dyn}$:** A morphism $\phi : (M, F) \to (N, G)$ is a smooth map $\phi : M \to N$ that pushes admissible velocities forward:
  $$\forall m \in M: \qquad d\phi_m\big(F(m)\big) \;\subseteq\; G\big(\phi(m)\big).$$
  *(Equivalently, $\phi$ maps every differentiable solution curve of $\dot{m} \in F(m)$ to a solution curve of $\dot{n} \in G(n)$.)*
- **Identities and Composition:** The identity map $\mathrm{id}_M$ and ordinary smooth composition $\psi \circ \phi$, valid by the chain rule $d(\psi \circ \phi)_m = d\psi_{\phi(m)} \circ d\phi_m$.
- **Deterministic Subcategory ($\mathbf{Dyn}_{\mathrm{det}} \subset \mathbf{Dyn}$):** The full subcategory of pairs $(M, X)$ where $X$ is a smooth vector field on $M$ and $F(m) = \{X(m)\}$ is a singleton for every $m \in M$. A morphism $\phi : (M, X) \to (N, Y)$ in $\mathbf{Dyn}_{\mathrm{det}}$ is a smooth map for which $d\phi_m(X(m)) = Y(\phi(m))$ for all $m \in M$ (i.e., $X$ and $Y$ are **$\phi$-related**).

---

## 3. Strategy-Space Geometry at $m \in M$: From Non-Cooperative to Cooperative

Fix a finite player set $P = \{1, \dots, N\}$. How should the domain of the game $g(m)$ at a state $m \in M$ be structured so that classical product systems are automatically non-cooperative while entangled quantum systems are automatically cooperative?

### 3.1 Why the Domain Is $T_m M$ with Overlapping Subspaces

Suppose each player $k \in P$ can influence infinitesimal motions along a linear subspace $W_k(m) \subseteq T_m M$, and collectively the players span all legal velocities at $m$:
$$\sum_{k \in P} W_k(m) \;=\; T_m M.$$

- **Classical / unentangled regime:** On a Cartesian product $M = M_1 \times \dots \times M_N$, player $k$ controls $W_k(m) = T_{m_k} M_k$. These subspaces intersect trivially, forming an internal direct sum:
  $$T_m M \;=\; \bigoplus_{k \in P} W_k(m).$$
  The summation map $\Sigma : \prod_{k \in P} W_k(m) \to T_m M$, $(v_1, \dots, v_N) \mapsto \sum_k v_k$, is a **linear isomorphism**. Specifying a system velocity $v \in T_m M$ is therefore identical to specifying an independent strategy profile $(v_1, \dots, v_N) \in \prod_{k \in P} W_k(m)$.

- **Entangled / overlapping regime ($W_j(m) \cap W_k(m) \neq \{0\}$):** When two player subspaces share a nonzero direction $z \in W_1(m) \cap W_2(m)$, the summation map $\Sigma : \prod_{k \in P} W_k(m) \to T_m M$ has a **non-trivial kernel** (for instance, $(z, -z, 0, \dots, 0) \in \ker \Sigma$). Attempting to keep $\prod_{k \in P} W_k(m)$ as a non-cooperative strategy space breaks down in both cases:
  - if players agree along $z$, there is infinite gauge redundancy $(v_1 + \lambda z,\, v_2 - \lambda z)$ yielding the same physical velocity;
  - if players disagree along $z$, they enter an unbounded tug-of-war ($v_1 \to +\infty z$, $v_2 \to -\infty z$) and no equilibrium exists.

**Geometric resolution:** The domain of the game at $m$ is always **$T_m M$ itself**, equipped with a **coalitional decomposition** separating directions controlled privately by a single player from overlap directions controlled jointly by a coalition.

### Definition 3.1 (Coalitional Tangent Structure)
A **coalitional tangent structure** on a smooth manifold $M$ for player set $P = \{1, \dots, N\}$ consists of:
1. a family of smooth vector subbundles $\{W_k\}_{k \in P}$ of $TM$ (player $k$'s accessible velocity directions $W_k(m) \subseteq T_m M$), and
2. an active family of non-empty coalitions $\mathcal{C} \subseteq 2^P \setminus \{\emptyset\}$ together with a smooth direct-sum decomposition of $TM$ into vector subbundles $\{V_C\}_{C \in \mathcal{C}}$,
   $$T_m M \;=\; \bigoplus_{C \in \mathcal{C}} V_C(m) \qquad \forall m \in M,$$
   such that every player's accessible subspace is the direct sum of the fibers of all coalitions containing that player:
   $$W_k(m) \;=\; \bigoplus_{\substack{C \in \mathcal{C} \\ k \in C}} V_C(m) \qquad \forall k \in P,\; \forall m \in M.$$
   *(On stratified manifolds where overlap dimensions jump across strata, $\mathcal{C}(m)$ and the dimensions of $V_C(m)$ are constant on each smooth stratum.)*

Interpretation and projections:
- $V_{\{k\}}(m)$ (for singleton coalitions $|C| = 1$) is player $k$'s **private** velocity subspace.
- $V_C(m)$ (for $|C| \ge 2$) is the **shared overlap** subspace controlled jointly by coalition $C$; it automatically satisfies $V_C(m) \subseteq \bigcap_{k \in C} W_k(m)$.
- Every velocity $v \in T_m M$ decomposes uniquely as $v = \sum_{C \in \mathcal{C}(m)} v_C$ with $v_C \in V_C(m)$.
- For each player $k \in P$, let $\pi_k(m) : T_m M \to W_k(m)$ be the canonical linear projection onto $W_k(m)$ with kernel $\ker(\pi_k(m)) = \bigoplus_{C \not\ni k} V_C(m)$. We write
  $$v_{(k)} \;:=\; \pi_k(m)(v) \in W_k(m), \qquad v_{(-k)} \;:=\; v - v_{(k)} \in \ker(\pi_k(m)).$$

### Proposition 3.2 (Disjointness Criterion & Canonical Commuting-Projector Realization)
Let $(M, \{W_k\}, \{V_C\})$ be a coalitional tangent structure at $m \in M$.
1. **Exact Classical / Non-Cooperative Criterion:** The player subspaces form an internal direct sum $T_m M = \bigoplus_{k \in P} W_k(m)$ **if and only if** $V_C(m) = \{0\}$ for every multi-player coalition $|C| \ge 2$.
2. **Canonical Metric Realization (Commuting Projectors):** Suppose $T_m M$ carries an inner product $g_m$ and $\{W_k(m)\}_{k \in P}$ is any family of subspaces satisfying $\sum_{k \in P} W_k(m) = T_m M$ whose $g_m$-orthogonal projectors $\{P_{W_k(m)}\}_{k \in P}$ commute pairwise ($P_{W_j} P_{W_k} = P_{W_k} P_{W_j}$). Then the operators
   $$P_{V_C(m)} \;:=\; \prod_{k \in C} P_{W_k(m)} \prod_{j \notin C} \big(I - P_{W_j(m)}\big) \qquad (\emptyset \neq C \subseteq P)$$
   are pairwise orthogonal projectors whose images $V_C(m) := \operatorname{im}(P_{V_C(m)})$ yield a unique, canonical, mutually $g_m$-orthogonal coalitional tangent structure satisfying Definition 3.1.

**Proof.**
*(1)* If $V_C = \{0\}$ for all $|C| \ge 2$, then $W_k = V_{\{k\}}$ and $T_m M = \bigoplus_{k \in P} V_{\{k\}} = \bigoplus_{k \in P} W_k$. Conversely, if $T_m M = \bigoplus_{k \in P} W_k$, then any $C$ containing distinct $j, k$ satisfies $V_C \subseteq W_j \cap W_k = \{0\}$.

*(2)* Because the orthogonal projectors $P_{W_k}$ are self-adjoint idempotents ($P_{W_k}^2 = P_{W_k} = P_{W_k}^*$) and commute pairwise, every product $P_{V_C}$ is also a self-adjoint idempotent, i.e., an orthogonal projector. If $C \neq C'$, some player $k$ belongs to one set and not the other, so the factor $P_{W_k}(I - P_{W_k}) = 0$ gives $P_{V_C} P_{V_{C'}} = 0$ (hence $\operatorname{im}(P_{V_C}) \perp \operatorname{im}(P_{V_{C'}})$). Expanding the Boolean partition of unity gives
$$I_{T_m M} \;=\; \prod_{k \in P} \big(P_{W_k} + (I - P_{W_k})\big) \;=\; \sum_{C \subseteq P} P_{V_C}.$$
The empty-set term $P_\emptyset = \prod_{k \in P}(I - P_{W_k})$ projects onto $\bigcap_{k \in P} W_k^\perp = (\sum_{k \in P} W_k)^\perp = \{0\}$, so $\sum_{\emptyset \neq C \subseteq P} P_{V_C} = I_{T_m M}$. Finally,
$$\sum_{C \ni k} P_{V_C} \;=\; P_{W_k} \prod_{j \neq k} \big(P_{W_j} + (I - P_{W_j})\big) \;=\; P_{W_k},$$
so $W_k = \bigoplus_{C \ni k} V_C$. Uniqueness follows because any $g_m$-orthogonal decomposition satisfying Definition 3.1 must have $P_{W_k} = \sum_{C \ni k} P_{V_C}$, which determines $P_{V_C}$ by the same Boolean product. $\blacksquare$

### 3.2 Physical Dichotomy: Classical Products vs. Entangled Quantum States

Proposition 3.2 separates classical and entangled quantum state spaces purely by tangent-bundle geometry:

1. **Classical $N$-body systems ($M = M_1 \times \dots \times M_N$):**
   Taking $W_k(m) = T_{m_k} M_k$, the player subspaces are disjoint ($T_m M = \bigoplus_k W_k(m)$). By Proposition 3.2(1), $V_C(m) = \{0\}$ for all $|C| \ge 2$: **only singletons exist**.

2. **Two-particle quantum mechanics on fixed-Schmidt-rank manifolds ($\mathcal{M}_\chi$):**
   Identify the bipartite Hilbert space $\mathbb{C}^{d_1} \otimes \mathbb{C}^{d_2}$ with the space $\mathbb{C}^{d_1 \times d_2}$ of $d_1 \times d_2$ complex matrices, equipped with the real Hilbert–Schmidt inner product $g(A, B) := \mathrm{Re}\,\operatorname{Tr}(A^\dagger B)$ (where $A^\dagger$ is the conjugate transpose and $\operatorname{Tr}$ is the matrix trace).
   Fix a Schmidt rank $\chi \in \{1, \dots, \min(d_1, d_2)\}$ and consider the smooth complex submanifold of rank-$\chi$ states
   $$\mathcal{M}_\chi \;:=\; \big\{\Psi \in \mathbb{C}^{d_1 \times d_2} : \operatorname{rank}(\Psi) = \chi\big\}.$$
   Write a thin singular value decomposition $\Psi = U \Sigma V^\dagger$, where $U \in \mathbb{C}^{d_1 \times \chi}$ and $V \in \mathbb{C}^{d_2 \times \chi}$ have orthonormal columns ($U^\dagger U = V^\dagger V = I_\chi$, the $\chi \times \chi$ identity matrix) and $\Sigma \in \mathbb{C}^{\chi \times \chi}$ is invertible. Let $P_U := U U^\dagger$ and $P_V := V V^\dagger$ be the orthogonal projectors onto the column and row spaces of $\Psi$.
   Define the two subsystem tangent subspaces at $\Psi$:
   $$W_1(\Psi) := \{ Z V^\dagger \mid Z \in \mathbb{C}^{d_1 \times \chi} \}, \qquad W_2(\Psi) := \{ U Y^\dagger \mid Y \in \mathbb{C}^{d_2 \times \chi} \}.$$
   By standard differentiation of the rank-$\chi$ factorization, $W_1(\Psi) + W_2(\Psi) = T_\Psi \mathcal{M}_\chi$. Their orthogonal projectors on $\mathbb{C}^{d_1 \times d_2}$ are right multiplication $P_{W_1}(Z) = Z P_V$ and left multiplication $P_{W_2}(Z) = P_U Z$, which **commute**:
   $$P_{W_1}\big(P_{W_2}(Z)\big) \;=\; P_U Z P_V \;=\; P_{W_2}\big(P_{W_1}(Z)\big).$$
   By Proposition 3.2(2), the canonical mutually orthogonal decomposition (written with $\oplus^\perp$ for orthogonal direct sum) is:
   $$T_\Psi \mathcal{M}_\chi \;=\; \underbrace{\{(I - P_U) Z P_V\}}_{V_{\{1\}}(\Psi)} \;\oplus^\perp\; \underbrace{\{P_U Z (I - P_V)\}}_{V_{\{2\}}(\Psi)} \;\oplus^\perp\; \underbrace{\{P_U Z P_V\}}_{V_{\{1,2\}}(\Psi)}.$$
   Passing to projective state space $\mathbb{P}(\mathcal{M}_\chi)$ (identifying nonzero states differing by a nonzero complex scalar $\lambda \Psi$, which quotients out the 1-complex-dimensional ray $\mathbb{C}\Psi \subset V_{\{1,2\}}(\Psi)$):
   - **Unentangled ($\chi = 1$, product states $\mathbb{P}(\mathbb{C}^{d_1}) \times \mathbb{P}(\mathbb{C}^{d_2})$):** $\dim_{\mathbb{C}} V_{\{1,2\}} = \chi^2 - 1 = 0$ $\implies$ **purely non-cooperative**.
   - **Partially entangled ($1 < \chi < \min(d_1, d_2)$):** $\dim_{\mathbb{C}} V_{\{1,2\}} = \chi^2 - 1 > 0$ $\implies$ **private directions plus pair coalition**.
   - **Maximally entangled ($\chi = d_1 = d_2$, e.g., a Bell state):** $V_{\{1\}} = V_{\{2\}} = \{0\}$ and $W_1 = W_2 = T_{[\Psi]}\mathbb{P}(\mathcal{M}_\chi)$ $\implies$ **purely cooperative** (only the grand coalition $\{1, 2\}$ moves).

   *(The same commuting-projector decomposition extends directly to $N$-particle Matrix Product States and Tree Tensor Networks, where adjacent sites overlap on their shared bond subspaces $V_{\{u, v\}}$.)*

### 3.3 Equilibrium Concepts on $(T_m M, \{V_C(m)\})$

Given a payoff map $g(m) = (u_1^m, \dots, u_N^m) : T_m M \to \mathbb{R}^P$ at $m \in M$, we define three equilibrium sets for a candidate velocity $v^* \in T_m M$:

1. **Weighted Transferable-Utility ($w$-TU) Coalitional Equilibrium** *(for a fixed vector of positive weights $w = (w_1, \dots, w_N)$ with $w_k > 0$)*:
   $$v^* \in \mathrm{Eq}_{\mathrm{TU}}^w\big(g(m)\big) \;\iff\; \forall C \in \mathcal{C}(m),\; \forall \delta_C \in V_C(m): \quad \sum_{k \in C} w_k\, u_k^m(v^* + \delta_C) \;\le\; \sum_{k \in C} w_k\, u_k^m(v^*).$$
2. **Overlap-Core (Non-Transferable Utility) Coalitional Equilibrium:**
   $$v^* \in \mathrm{Eq}_{\mathrm{Core}}\big(g(m)\big) \;\iff\; \forall C \in \mathcal{C}(m),\; \nexists \delta_C \in V_C(m) \text{ such that } u_k^m(v^* + \delta_C) > u_k^m(v^*) \;\; \forall k \in C.$$
3. **Private (Non-Cooperative) Nash Equilibrium:**
   $$v^* \in \mathrm{Eq}_{\mathrm{Nash}}\big(g(m)\big) \;\iff\; \forall \{k\} \in \mathcal{C}(m),\; \forall \delta_k \in V_{\{k\}}(m): \quad u_k^m(v^* + \delta_k) \;\le\; u_k^m(v^*).$$

> **Why coalition $C$ may deviate only along its exclusive overlap $V_C(m)$:**
> In Aumann's Strong Nash Equilibrium, a coalition $C$ is allowed to coordinate joint deviations across private subspaces $\bigoplus_{k \in C} V_{\{k\}}(m)$ even when the players' subspaces do not overlap. That destroys classical non-cooperative mechanics. For example, in the 1D harmonic oscillator Hamiltonian game of Section 4.4(2) ($u_1(v_q, v_p) = -(q + v_p)v_q$, $u_2(v_q, v_p) = (v_q - p)v_p$) at $(q, p) = (1, 1)$, the Hamiltonian velocity $(v_q^*, v_p^*) = (1, -1)$ gives $u_1 = u_2 = 0$, whereas the joint private deviation $(\delta_q, \delta_p) = (-0.1, -0.1) \in V_{\{1\}} \oplus V_{\{2\}}$ yields $u_1 = +0.09 > 0$ and $u_2 = +0.11 > 0$. Restricting deviations of coalition $C$ strictly to its overlap fiber $V_C(m)$ ensures that **cooperation is triggered if and only if geometric overlap/entanglement exists**.

### Proposition 3.3 (Equilibrium Hierarchy & Exact Classical Collapse)
At every state $m \in M$ and for every positive weight vector $w \in (0, \infty)^P$:
$$\mathrm{Eq}_{\mathrm{TU}}^w\big(g(m)\big) \;\subseteq\; \mathrm{Eq}_{\mathrm{Core}}\big(g(m)\big) \;\subseteq\; \mathrm{Eq}_{\mathrm{Nash}}\big(g(m)\big).$$
Moreover:
1. **Unentangled / Classical Collapse:** If $T_m M = \bigoplus_{k \in P} W_k(m)$ (equivalently, $V_C(m) = \{0\}$ for all $|C| \ge 2$), then all three equilibrium sets coincide identically:
   $$\mathrm{Eq}_{\mathrm{TU}}^w\big(g(m)\big) \;=\; \mathrm{Eq}_{\mathrm{Core}}\big(g(m)\big) \;=\; \mathrm{Eq}_{\mathrm{Nash}}\big(g(m)\big).$$
2. **Unanimous Overlap Collapse:** If $u_j^m = u_k^m$ for all $j, k \in C$ on every active coalition $C \in \mathcal{C}(m)$, then $\mathrm{Eq}_{\mathrm{TU}}^w(g(m)) = \mathrm{Eq}_{\mathrm{Core}}(g(m))$ for all $w \in (0, \infty)^P$.

**Proof.**
If $\delta_C \in V_C(m)$ strictly increased $u_k^m$ for every $k \in C$, multiplying each inequality by $w_k > 0$ and summing would strictly increase $\sum_{k \in C} w_k u_k^m$, establishing $\mathrm{Eq}_{\mathrm{TU}}^w \subseteq \mathrm{Eq}_{\mathrm{Core}}$. Restricting the Core condition to singletons $|C| = 1$ gives $\mathrm{Eq}_{\mathrm{Core}} \subseteq \mathrm{Eq}_{\mathrm{Nash}}$. When only singletons are active, maximizing $w_k u_k^m$ ($w_k > 0$) is identical to maximizing $u_k^m$, collapsing all three sets. When all players in $C$ share the same payoff function, both $\mathrm{Eq}_{\mathrm{TU}}^w$ and $\mathrm{Eq}_{\mathrm{Core}}$ reduce to maximizing that common payoff over $V_C(m)$. $\blacksquare$

---

## 4. Category 2: Kinematic and Constitutive Gamefields

We first define the ambient kinematic category $\mathbf{RawGameField}_P$, then demonstrate the exact tautology loopholes that must be ruled out, and finally define the constitutive category $\mathbf{GameField}_P$.

### 4.1 Kinematic Category ($\mathbf{RawGameField}_P$)

#### Definition 4.1 (Kinematic Category $\mathbf{RawGameField}_P$)
- **Objects:** Tuples $\mathcal{S} = (M, \{W_k\}, \{V_C\}, u)$, where $(M, \{W_k\}, \{V_C\})$ is a smooth manifold equipped with a coalitional tangent structure (Definition 3.1) and $u = (u_1, \dots, u_N) : TM \to \mathbb{R}^P$ is a smooth map. At each state $m \in M$, the tangent-space game is the restriction $g(m) := u|_{T_m M} : T_m M \to \mathbb{R}^P$.
- **Morphisms:** A morphism $\phi : \mathcal{S} \to \mathcal{S}'$ is a smooth map $\phi : M \to N$ satisfying, at every $m \in M$:
  1. **Coalition-Fiber Surjectivity:** For every active coalition $C \in \mathcal{C}'(\phi(m))$, we have $C \in \mathcal{C}(m)$ and $d\phi_m(V_C(m)) \supseteq V'_C(\phi(m))$.
  2. **Positive-Affine Payoff Intertwinement:** There exist a scalar $c_m > 0$ and offsets $b_{k,m} \in \mathbb{R}$ ($k \in P$) such that
     $$u_k'^{\phi(m)}\big(d\phi_m(v)\big) \;=\; c_m\, u_k^m(v) + b_{k,m} \qquad \forall k \in P,\; \forall v \in T_m M.$$
- **Identities and Composition:** $\mathrm{id}_M$ (with $c_m = 1, b_{k,m} = 0$) and smooth composition $\psi \circ \phi$ (with $c''_m = c'_{\phi(m)} c_m > 0$ and $b''_{k,m} = c'_{\phi(m)} b_{k,m} + b'_{k,\phi(m)}$).
- **Disjoint / Classical Subcategory ($\mathbf{RawGameField}_P^{\mathrm{disj}}$):** The full subcategory of objects with no multi-player overlaps ($T_m M = \bigoplus_{k \in P} W_k(m)$).

### 4.2 Closing the Tautology Loopholes

To prevent arbitrary ODEs from being trivially encoded as games, restricting payoffs to quadratic–linear form
$$u_k^m(v) \;=\; -\frac{1}{2}\, g_k(m)\big(v_{(k)}, v_{(k)}\big) \;-\; \alpha_k(m)\big(v_{(k)}\big) \;-\; B_k(m)\big(v_{(k)}, v_{(-k)}\big)$$
is **necessary, but not sufficient**. Three distinct loopholes must all be closed:

1. **Loophole 1 — Arbitrary driving covector fields $\alpha_k$:**
   If $\alpha_k(m) : T_m M \to \mathbb{R}$ were an arbitrary smooth covector field, then for any vector field $X$ and metric $g_k$, setting $\alpha_k(m)(v) := -g_k(m)(X_k(m), v)$ yields equilibrium $v_k^* = X_k(m)$ for *every* $X$.
   - *Closure:* $\alpha_k$ must be derived from a global smooth scalar function on $M$ (either exact potential type $\alpha_k = dF_k$, or Kähler-symplectic type $\alpha_k = -\frac{1}{\hbar} d\mathcal{E}_k \circ J$).

2. **Loophole 2 — Arbitrary cross-velocity bilinear couplings $B_k$:**
   Suppose $B_k(m) : W_k(m) \times \ker(\pi_k(m)) \to \mathbb{R}$ is left as an arbitrary smooth bilinear form. On $M = \mathbb{R}^d \times \mathbb{R}$ with $F_1 = 0$, $F_2(q, s) = -s$ (so player 2 has constant velocity $v_2^* = 1$), and $g_1 = \text{Euclidean}$, setting
   $$B_1(q, s)(v_1, v_2) \;:=\; -\langle X_1(q, s),\, v_1 \rangle \, v_2$$
   makes player 1's payoff at $v_2^* = 1$ equal to $-\frac{1}{2}\|v_1\|^2 + \langle X_1(q, s), v_1 \rangle$, smuggling **any** smooth vector field $X_1$ (with arbitrary curl) into the equilibrium!
   - *Closure:* Cross-velocity coupling must arise from a **single shared, closed, skew-symmetric 2-form** $\omega$ on $M$ ($d\omega = 0$): $B_k(m)(v_{(k)}, v_{(-k)}) = \omega_m(v_{(k)}, v_{(-k)})$.

3. **Loophole 3 — Symplectic coupling combined with arbitrary non-reciprocal potentials ($F_1 \neq F_2$):**
   Even with $g_1 = g_2 = 0$ and the canonical constant symplectic form $\omega = dq \wedge dp$ on $\mathbb{R}^2 = \mathbb{R} \times \mathbb{R}$, if players 1 and 2 are allowed *independent* potentials $F_1 \neq F_2$, then for **any** smooth vector field $X(q, p) = (X_1(q, p), X_2(q, p))$ on $\mathbb{R}^2$ (including arbitrary limit cycles and spirals), setting
   $$F_1(q, p) := -\int_0^q X_2(s, p)\, ds, \qquad F_2(q, p) := \int_0^p X_1(q, s)\, ds$$
   gives $u_1 = (X_2 - v_p) v_q$ and $u_2 = (v_q - X_1) v_p$, whose unique Nash equilibrium is $(v_q^*, v_p^*) = (X_1(q, p), X_2(q, p))$! The symplectic pairing converts player 2's potential into an arbitrary velocity generator for player 1, destroying energy conservation and volume preservation alike.
   - *Closure (Symplectic Reciprocity):* Whenever two players $j, k \in P$ are coupled by $\omega$, they must share the **same** scalar potential ($F_j = F_k$). Physically, conservative symplectic coupling mediates a shared Hamiltonian energy, whereas non-reciprocal potentials $F_j \neq F_k$ drive dissipative/active interactions without symplectic cross-amplification.

### 4.3 Constitutive Gamefields ($\mathbf{GameField}_P$)

Closing all three loopholes yields the constitutive category $\mathbf{GameField}_P$.

#### Definition 4.2 (Constitutive Gamefields — $\mathbf{GameField}_P$)
An object $\mathcal{S} = (M, \{W_k\}, \{V_C\}, \{g_k\}, \{\alpha_k\}, \omega)$ of $\mathbf{GameField}_P$ consists of a smooth manifold $M$ with a coalitional tangent structure (Definition 3.1) together with the following intrinsic state-level geometric data:
1. **Dissipation / Mobility Forms:** For each $k \in P$, a smooth field of symmetric, positive-semidefinite bilinear forms $g_k(m) : W_k(m) \times W_k(m) \to \mathbb{R}$ (so $g_k(m)(w, w) \ge 0$ for all $w \in W_k(m)$).
2. **Closed Conservative Coupling Form:** A single smooth, **closed**, skew-symmetric bilinear 2-form $\omega$ on $M$ ($d\omega = 0$).
3. **Intrinsic Driving Covectors:** For each $k \in P$, a smooth covector field $\alpha_k$ generated by a global smooth scalar function on $M$ in one of two ways:
   - **(Potential type):** $\alpha_k(m)(v) = dF_k(m)(v)$ for a smooth potential $F_k \in C^\infty(M, \mathbb{R})$; or
   - **(Kähler-symplectic type):** when $(M, g, J, \omega_{\mathrm{K}})$ is a Kähler manifold and every $W_k(m)$ is $J_m$-invariant ($J_m(W_k(m)) = W_k(m)$), $\alpha_k(m)(v) = -\frac{1}{\hbar}\, d\mathcal{E}_k(m)(J_m v)$ for a smooth real energy function $\mathcal{E}_k \in C^\infty(M, \mathbb{R})$ (with constant $\hbar > 0$).
4. **Symplectic Reciprocity Axiom:** Whenever two players $j, k \in P$ are coupled by $\omega$ (meaning $\omega_m(v_j, v_k)$ is not identically zero on $W_j \times W_k$), both players must be of potential type and share the same potential ($F_j = F_k$).
5. **Constitutive Payoff Law:** The induced payoff of player $k \in P$ at state $m \in M$ is
   $$u_k^m(v) \;=\; -\frac{1}{2}\, g_k(m)\big(v_{(k)}, v_{(k)}\big) \;-\; \alpha_k(m)\big(v_{(k)}\big) \;-\; \omega_m\big(v_{(k)},\, v_{(-k)}\big).$$

**Morphisms of $\mathbf{GameField}_P$:** Smooth maps $\phi : M \to N$ that are morphisms in $\mathbf{RawGameField}_P$ between the induced kinematic gamefields $(M, \{W_k\}, \{V_C\}, u) \to (N, \{W'_k\}, \{V'_C\}, u')$.

**Key Subcategories:**
- $\mathbf{GameField}_P^{\mathrm{disj}}$: disjoint coalitional structures ($T_m M = \bigoplus_{k \in P} W_k(m)$).
- $\mathbf{GameField}_P^{\mathrm{pot}}$: potential-type constitutive gamefields with $\omega = 0$ and strictly positive-definite $g_k$ ($g_k(m)(w, w) > 0$ for $w \neq 0$).
- $\mathbf{GameField}_P^{\mathrm{shared}}$: potential-type constitutive gamefields where all players share a single potential $F_1 = \dots = F_N = H \in C^\infty(M, \mathbb{R})$ (with arbitrary PSD $g_k \ge 0$ and arbitrary closed 2-form $\omega$).

### 4.4 Four Canonical Physical Realizations in $\mathbf{GameField}_P$

1. **Multi-Potential & Non-Reciprocal Classical Flows ($\mathbf{GameField}_P^{\mathrm{pot}} \cap \mathbf{GameField}_P^{\mathrm{disj}}$):**
   On a product manifold $M = M_1 \times \dots \times M_N$ with Riemannian metrics $g_k$ on $M_k$, smooth potentials $F_k \in C^\infty(M, \mathbb{R})$, and $\omega = 0$:
   $$u_k^m(v) \;=\; -\frac{1}{2}\, g_k(m)(v_k, v_k) - dF_k(m)(v_k) \;\implies\; v_k^*(m) \;=\; -\nabla_{g_k, M_k} F_k(m).$$
   - If $F_1 = \dots = F_N = F$: exact Riemannian gradient flow $\dot{m} = -\nabla_g F$.
   - If $F_k \neq F_j$ (e.g., predator–prey $F_1(q_1, q_2) = \frac{1}{2}|q_1 - q_2|^2$, $F_2(q_1, q_2) = -\frac{1}{2}|q_1 - q_2|^2$ on $\mathbb{R}^d \times \mathbb{R}^d$): genuinely non-reciprocal, non-gradient dynamics $\dot{q}_1 = q_2 - q_1$, $\dot{q}_2 = q_2 - q_1$.

2. **Polarized Symplectic / Hamiltonian Mechanics ($\mathbf{GameField}_2^{\mathrm{shared}} \cap \mathbf{GameField}_2^{\mathrm{disj}}$):**
   Let $(M, \omega)$ be a symplectic manifold with a **bi-Lagrangian splitting** $TM = W_1 \oplus W_2$ (meaning $\omega|_{W_1 \times W_1} = 0$ and $\omega|_{W_2 \times W_2} = 0$; e.g., $M = \mathbb{R}^{2n}$ with position/momentum coordinates $(q, p)$ and canonical form $\omega((v_q, v_p), (w_q, w_p)) = v_q \cdot w_p - v_p \cdot w_q$). Take $g_1 = g_2 = 0$ and shared Hamiltonian $F_1 = F_2 = H \in C^\infty(M, \mathbb{R})$:
   $$u_1^m(v_1, v_2) \;=\; -dH(m)(v_1) - \omega_m(v_1, v_2), \qquad u_2^m(v_1, v_2) \;=\; -dH(m)(v_2) + \omega_m(v_1, v_2).$$
   A linear functional on a vector space attains a finite maximum if and only if it vanishes identically. Thus $v^* = (v_1^*, v_2^*)$ is a Nash equilibrium if and only if
   $$\omega_m(v^*, w) \;=\; dH(m)(w) \qquad \forall w \in T_m M,$$
   uniquely recovering the Hamiltonian vector field $v^* = X_H(m)$ (in canonical coordinates: $\dot{q} = \nabla_p H$, $\dot{p} = -\nabla_q H$).
   *(Geometric note: Not every symplectic manifold admits a global bi-Lagrangian splitting—for instance, the 2-sphere $S^2$ has none—so this realization lives specifically on polarized symplectic manifolds.)*

3. **Damped Hamiltonian / Metriplectic Mechanics ($\mathbf{GameField}_2^{\mathrm{shared}} \cap \mathbf{GameField}_2^{\mathrm{disj}}$):**
   In the same canonical setup $(q, p) \in \mathbb{R}^{2n}$ with $H(q, p) = \frac{1}{2}|p|^2 + V(q)$ and $\omega = \sum_i dq_i \wedge dp_i$, turn on dissipation on player 1 only: $g_1(v_q, v_q) = \gamma |v_q|^2$ ($\gamma > 0$) and $g_2 = 0$:
   $$u_1(v_q, v_p) \;=\; -\frac{1}{2}\gamma |v_q|^2 - \nabla V(q) \cdot v_q - v_q \cdot v_p, \qquad u_2(v_q, v_p) \;=\; -p \cdot v_p + v_q \cdot v_p.$$
   Player 2's equilibrium forces $v_q^* = p$; player 1's stationarity yields $\gamma v_q^* + \nabla V(q) + v_p^* = 0$, recovering the exact damped Hamiltonian equations:
   $$\dot{q} \;=\; p, \qquad \dot{p} \;=\; -\nabla V(q) - \gamma p.$$

4. **Entangled Quantum TDVP on Fixed-Rank Manifolds ($\mathbf{GameField}_2$, Kähler-Symplectic Type):**
   On the fixed-Schmidt-rank complex submanifold $\mathcal{M}_\chi = \{\Psi \in \mathbb{C}^{d_1 \times d_2} : \operatorname{rank}(\Psi) = \chi\}$ with the canonical orthogonal SVD decomposition $T_\Psi \mathcal{M}_\chi = V_{\{1\}} \oplus^\perp V_{\{2\}} \oplus^\perp V_{\{1,2\}}$ from Section 3.2, real Hilbert–Schmidt inner product $g(A, B) = \mathrm{Re}\,\operatorname{Tr}(A^\dagger B)$, complex structure $J(v) = i v$, self-adjoint Hamiltonian operator $\hat{H}$, and shared real energy $\mathcal{E}(\Psi) = \frac{1}{2} g(\Psi, \hat{H}\Psi)$:
   Set $\omega = 0$, $g_k = g|_{W_k}$, and $\alpha_k(\Psi)(w) = -\frac{1}{\hbar} d\mathcal{E}(\Psi)(i w)$. Because $d\mathcal{E}(\Psi)(i w) = g(\hat{H}\Psi, i w) = g(-i\hat{H}\Psi, w)$, each player's payoff is
   $$u_k^\Psi(v) \;=\; -\frac{1}{2}\, g\big(v_{(k)}, v_{(k)}\big) \;+\; g\!\left(-\frac{i}{\hbar}\hat{H}\Psi,\, v_{(k)}\right), \qquad k \in \{1, 2\}.$$
   Because $V_{\{1\}}, V_{\{2\}}, V_{\{1,2\}}$ are mutually orthogonal and $J$-invariant:
   - Non-cooperative Nash equilibrium ($\mathrm{Eq}_{\mathrm{Nash}}$) determines only $v_{\{1\}}^* = P_{V_{\{1\}}}(-\frac{i}{\hbar}\hat{H}\Psi)$ and $v_{\{2\}}^* = P_{V_{\{2\}}}(-\frac{i}{\hbar}\hat{H}\Psi)$, leaving $v_{\{1,2\}} \in V_{\{1,2\}}$ completely free whenever $\chi > 1$.
   - Cooperative equilibrium ($\mathrm{Eq}_{\mathrm{TU}}^w = \mathrm{Eq}_{\mathrm{Core}}$ for all $w_1, w_2 > 0$, by Proposition 3.3(2)) uniquely pins down $v_{\{1,2\}}^* = P_{V_{\{1,2\}}}(-\frac{i}{\hbar}\hat{H}\Psi)$, recovering the exact Dirac–Frenkel / McLachlan Time-Dependent Variational Principle (TDVP) equation:
     $$\dot{\Psi} \;=\; v_{\{1\}}^* + v_{\{2\}}^* + v_{\{1,2\}}^* \;=\; P_{T_\Psi \mathcal{M}_\chi}\!\left(-\frac{i}{\hbar}\hat{H}\Psi\right).$$
   - Unlike a real/imaginary coordinate split, this construction is **completely $\mathbb{C}$-intrinsic**, and every local unitary transformation $U_1 \otimes U_2$ commuting with $\hat{H}$ is a morphism in $\mathbf{GameField}_2$.

---

## 5. Functors, Conservation Laws, and Non-Tautology Obstructions

We now address the central structural question: **Which functors exist between $\mathbf{GameField}_P$ and $\mathbf{Dyn}$?**

**Summary:**
1. There is a canonical **forward** evolution functor $\mathcal{E} : \mathbf{GameField}_P \to \mathbf{Dyn}$ (Theorem 5.1).
2. The constitutive axioms enforce strong **dynamical conservation and dissipation laws** (Proposition 5.2)—ruling out attracting/repelling limit cycles in shared-energy systems even in $\mathbb{R}^2$.
3. There is **no general reverse functor** $\mathcal{G} : \mathbf{Dyn}_{\mathrm{det}} \to \mathbf{GameField}_P$ for **any** player count $N \ge 1$ (Theorem 5.3)—proving that $\mathbf{GameField}_P$ defines a strictly proper, non-tautological subclass of dynamical systems.

---

### Theorem 5.1 (Forward Evolution Functors and Classical Collapse)
For every finite player set $P$ and every positive weight vector $w \in (0, \infty)^P$:
1. **Covariant Functoriality:** The assignments
   $$\mathcal{E}_{\mathrm{TU}}^w(\mathcal{S}) := \big(M,\, m \mapsto \mathrm{Eq}_{\mathrm{TU}}^w(g(m))\big), \quad \mathcal{E}_{\mathrm{Core}}(\mathcal{S}) := \big(M,\, m \mapsto \mathrm{Eq}_{\mathrm{Core}}(g(m))\big), \quad \mathcal{E}_{\mathrm{Nash}}(\mathcal{S}) := \big(M,\, m \mapsto \mathrm{Eq}_{\mathrm{Nash}}(g(m))\big),$$
   acting on morphisms by $\phi \mapsto \phi$, define covariant functors $\mathbf{RawGameField}_P \to \mathbf{Dyn}$ (and by restriction, $\mathbf{GameField}_P \to \mathbf{Dyn}$).
2. **Natural Transformation Hierarchy:** The identity maps $\mathrm{id}_M$ in $\mathbf{Dyn}$ assemble into natural transformations:
   $$\mathcal{E}_{\mathrm{TU}}^w \;\Longrightarrow\; \mathcal{E}_{\mathrm{Core}} \;\Longrightarrow\; \mathcal{E}_{\mathrm{Nash}}.$$
3. **Classical Collapse:** Restricted to the disjoint subcategory $\mathbf{GameField}_P^{\mathrm{disj}}$, both natural transformations become equalities:
   $$\mathcal{E}_{\mathrm{TU}}^w\big|_{\mathbf{GameField}_P^{\mathrm{disj}}} \;=\; \mathcal{E}_{\mathrm{Core}}\big|_{\mathbf{GameField}_P^{\mathrm{disj}}} \;=\; \mathcal{E}_{\mathrm{Nash}}\big|_{\mathbf{GameField}_P^{\mathrm{disj}}}.$$

**Proof.**
Let $\phi : \mathcal{S} \to \mathcal{S}'$ be a morphism in $\mathbf{RawGameField}_P$, fix $m \in M$, and let $v^* \in \mathrm{Eq}_{\mathrm{TU}}^w(g(m))$. For any active coalition $C \in \mathcal{C}'(\phi(m))$ and any deviation $\delta'_C \in V'_C(\phi(m))$, Coalition-Fiber Surjectivity gives $C \in \mathcal{C}(m)$ and $\delta_C \in V_C(m)$ with $d\phi_m(\delta_C) = \delta'_C$. By linearity of $d\phi_m$ and Positive-Affine Payoff Intertwinement ($c_m > 0$):
$$\begin{aligned}
\sum_{k \in C} w_k\, u_k'^{\phi(m)}\big(d\phi_m(v^*) + \delta'_C\big)
&= \sum_{k \in C} w_k\, u_k'^{\phi(m)}\big(d\phi_m(v^* + \delta_C)\big) \\
&= c_m \sum_{k \in C} w_k\, u_k^m(v^* + \delta_C) + \sum_{k \in C} w_k b_{k,m} \\
&\le c_m \sum_{k \in C} w_k\, u_k^m(v^*) + \sum_{k \in C} w_k b_{k,m}
= \sum_{k \in C} w_k\, u_k'^{\phi(m)}\big(d\phi_m(v^*)\big).
\end{aligned}$$
Thus $d\phi_m(\mathrm{Eq}_{\mathrm{TU}}^w(g(m))) \subseteq \mathrm{Eq}_{\mathrm{TU}}^w(g'(\phi(m)))$, so $\phi$ is a morphism in $\mathbf{Dyn}$. The same argument proves functoriality of $\mathcal{E}_{\mathrm{Core}}$ (multiplying by $c_m > 0$ preserves strict inequalities) and $\mathcal{E}_{\mathrm{Nash}}$ (restricting to $|C| = 1$). Preservation of identities and composition is immediate. Parts 2 and 3 follow directly from Proposition 3.3. $\blacksquare$

---

### Proposition 5.2 (Energy-Dissipation Law and Obstruction to Limit Cycles)
The constitutive structure imposes direct dynamical invariants on shared-energy systems:

1. **Energy-Dissipation Law (Disjoint Shared-Potential Systems):**
   Let $\mathcal{S} \in \mathbf{GameField}_P^{\mathrm{shared}} \cap \mathbf{GameField}_P^{\mathrm{disj}}$ have shared potential $H \in C^\infty(M, \mathbb{R})$, symmetric positive-semidefinite forms $\{g_k\}$, and closed skew-symmetric 2-form $\omega$. Then for every state $m \in M$ and every equilibrium velocity $v^* \in \mathrm{Eq}_{\mathrm{Nash}}(g(m))$,
   $$dH(m)(v^*) \;=\; -\sum_{k \in P} g_k(m)\big(v_k^*, v_k^*\big) \;\le\; 0.$$
   In particular, along any differentiable solution $m(t)$ of $\dot{m} \in \mathrm{Eq}_{\mathrm{Nash}}(g(m))$, $H(m(t))$ is monotonically non-increasing (and strictly conserved whenever $g_k = 0$ for all $k$).

2. **No Attracting or Repelling Limit Cycles:**
   If $\mathcal{S} \in \mathbf{GameField}_P^{\mathrm{shared}} \cap \mathbf{GameField}_P^{\mathrm{disj}}$ generates a deterministic vector field $X$ (i.e., $\mathrm{Eq}_{\mathrm{Nash}}(g(m)) = \{X(m)\}$ for all $m \in M$), then $X$ **cannot** possess any asymptotically stable (attracting) or repelling periodic orbit—even on flat $\mathbb{R}^2$.

3. **Exact Energy Conservation (Kähler-Symplectic Systems):**
   Let $\mathcal{S} \in \mathbf{GameField}_P$ be of Kähler-symplectic type on $(M, g, J, \omega_{\mathrm{K}})$ with shared energy $\mathcal{E} \in C^\infty(M, \mathbb{R})$, $g_k = g|_{W_k}$, $\omega = 0$, and mutually $g$-orthogonal $J$-invariant coalition fibers $\{V_C\}$ (as in Section 4.4(4)). Then every cooperative equilibrium $v^* \in \mathrm{Eq}_{\mathrm{TU}}^w(g(m)) = \mathrm{Eq}_{\mathrm{Core}}(g(m))$ satisfies $d\mathcal{E}(m)(v^*) = 0$, so $\mathcal{E}$ is exactly conserved along trajectories.

**Proof.**
*(1)* Because $u_k^m$ is concave and quadratic–linear in $v_k \in W_k(m)$ (since $g_k \ge 0$), $v^* = \sum_{k \in P} v_k^*$ lies in $\mathrm{Eq}_{\mathrm{Nash}}(g(m))$ if and only if its directional derivative along every $\delta_k \in W_k(m)$ vanishes:
$$g_k(m)(v_k^*, \delta_k) + dH(m)(\delta_k) + \omega_m(\delta_k, v_{-k}^*) \;=\; 0 \qquad \forall k \in P,\; \forall \delta_k \in W_k(m).$$
Define the symmetric positive-semidefinite form $G_m(u, v) := \sum_{k \in P} g_k(m)(u_k, v_k)$ and the cross-coupling form $\widetilde{\Omega}_m(u, v) := \sum_{k \in P} \omega_m(u_k, v_{-k}) = \sum_{j \neq k} \omega_m(u_k, v_j)$. Because $\omega_m$ is skew-symmetric, $\widetilde{\Omega}_m$ is also skew-symmetric:
$$\widetilde{\Omega}_m(v, u) \;=\; \sum_{j \neq k} \omega_m(v_k, u_j) \;=\; -\sum_{j \neq k} \omega_m(u_j, v_k) \;=\; -\widetilde{\Omega}_m(u, v),$$
so $\widetilde{\Omega}_m(v, v) = 0$ for all $v \in T_m M$. Summing the player-$k$ stationarity equations over all $k \in P$ gives the equivalent global linear equation:
$$G_m(\delta, v^*) + \widetilde{\Omega}_m(\delta, v^*) \;=\; -dH(m)(\delta) \qquad \forall \delta \in T_m M. \tag{$\star$}$$
Setting $\delta = v^*$ and using $\widetilde{\Omega}_m(v^*, v^*) = 0$ immediately gives $dH(m)(v^*) = -G_m(v^*, v^*) = -\sum_{k \in P} g_k(m)(v_k^*, v_k^*) \le 0$.

*(2)* Suppose for contradiction that $X$ has an attracting periodic orbit $\gamma \subset M$ (the repelling case is identical by reversing time $t \mapsto -t$ and replacing minimum by maximum). Along $\gamma$, $t \mapsto H(\gamma(t))$ is periodic and non-increasing by (1), hence constant: $H|_\gamma \equiv c$. Because $\gamma$ is attracting, every point $m$ in an open neighborhood $U \supset \gamma$ has a forward trajectory converging to $\gamma$; since $H$ is continuous and non-increasing along trajectories, $H(m) \ge c$ for all $m \in U$. Thus $H$ attains a local minimum at every $m \in \gamma$, forcing $dH(m) = 0$.
At any $m \in \gamma$, because the solution set of the linear equation $(\star)$ is the singleton $\{X(m)\}$, the linear map $v \mapsto G_m(\cdot, v) + \widetilde{\Omega}_m(\cdot, v)$ must be injective (otherwise adding any nonzero kernel vector to $X(m)$ would yield a second Nash equilibrium). Since $dH(m) = 0$, equation $(\star)$ reads $G_m(\cdot, X(m)) + \widetilde{\Omega}_m(\cdot, X(m)) = 0$, which by injectivity forces $X(m) = 0$—contradicting that $\gamma$ is a non-constant periodic orbit.

*(3)* By mutual $g$-orthogonality of $\{V_C\}$, for every active $C$ and every $k \in C$, maximizing $u_k^m(v^* + \delta_C)$ over $\delta_C \in V_C(m)$ is equivalent to $g_m(v_C^*, \delta_C) = \frac{1}{\hbar} d\mathcal{E}(m)(J_m \delta_C)$ for all $\delta_C \in V_C(m)$ (independent of $k \in C$). Summing over $C \in \mathcal{C}$ gives $g_m(v^*, \delta) = \frac{1}{\hbar} d\mathcal{E}(m)(J_m \delta)$ for all $\delta \in T_m M$. Setting $\delta = J_m v^* \in T_m M$ and using $J_m^2 = -\mathrm{Id}$ and $g_m(v^*, J_m v^*) = g_m(J_m v^*, J_m^2 v^*) = -g_m(J_m v^*, v^*) = 0$ gives $-\frac{1}{\hbar} d\mathcal{E}(m)(v^*) = g_m(v^*, J_m v^*) = 0$. $\blacksquare$

---

### Theorem 5.3 (Non-Tautology & Universal Obstruction to a Reverse Functor)

1. **Exact Integrability Characterization for $\mathbf{GameField}_P^{\mathrm{pot}}$ (Fixed Metrics):**
   Let $M = M_1 \times \dots \times M_N$ be a product manifold with disjoint player subspaces $W_k = TM_k$ and fixed Riemannian metrics $g_k$ on $M_k$. A smooth vector field $X = (X_1, \dots, X_N)$ on $M$ arises as $X = \mathcal{E}_{\mathrm{Nash}}(\mathcal{S})$ for some $\mathcal{S} \in \mathbf{GameField}_P^{\mathrm{pot}}$ with metrics $\{g_k\}$ **if and only if** for every player $k \in P$ and every fixed choice of the other coordinates $m_{-k} \in \prod_{j \neq k} M_j$, the player-$k$ covector field on $M_k$ defined by
   $$\beta_k(\cdot, m_{-k})(v_k) \;:=\; g_k(m_k)\big(X_k(\cdot, m_{-k}),\, v_k\big)$$
   is **exact** on $M_k$. In particular:
   - **(Local Differential Obstruction):** Whenever $\dim M_k \ge 2$, $\beta_k(\cdot, m_{-k})$ must be closed on $M_k$ (on flat $\mathbb{R}^{d_k}$ with Euclidean $g_k$, this means symmetric intra-player Jacobian: $\frac{\partial X_k^a}{\partial x_k^b} = \frac{\partial X_k^b}{\partial x_k^a}$).
   - **(Global Topological Obstruction):** For every closed loop $\gamma \subset M_k$ (at any fixed $m_{-k}$), the line integral $\oint_\gamma \beta_k(\cdot, m_{-k}) = 0$.

2. **Metric-Independent Dynamical Obstruction for $\mathbf{GameField}_P^{\mathrm{pot}}$:**
   Even if the Riemannian metrics $g_k(m) > 0$ are allowed to be chosen freely (depending smoothly on the full state $m \in M$), a vector field $X = (X_1, \dots, X_N)$ on $M_1 \times \dots \times M_N$ **cannot** arise in $\mathbf{GameField}_P^{\mathrm{pot}}$ if it possesses any non-constant periodic orbit contained inside a single player's leaf $M_k \times \{m_{-k}\}$.
   For example, $X(q_1, q_2) = \big((-y_1, x_1),\, (0, 0)\big)$ on $\mathbb{R}^2 \times \mathbb{R}^2$ cannot be realized in $\mathbf{GameField}_2^{\mathrm{pot}}$ for **any** positive-definite Riemannian metrics $g_1, g_2$.

3. **Strict Hierarchy on Flat Space (Neither Trivial nor Gradient-Only):**
   On flat space $\mathbb{R}^{d_1} \times \dots \times \mathbb{R}^{d_N}$ with Euclidean metrics and $N \ge 2$, $d_k \ge 2$:
   $$\{\text{Gradient Flows}\} \;\subsetneq\; \mathcal{E}_{\mathrm{Nash}}\big(\mathbf{GameField}_P^{\mathrm{pot}}\big) \;\subsetneq\; \mathbf{Dyn}_{\mathrm{det}}.$$
   - *Strictly larger than gradient flows:* $F_1(q_1, q_2) = \frac{1}{2}|q_1 - q_2|^2$, $F_2(q_1, q_2) = -\frac{1}{2}|q_1 - q_2|^2$ yields non-reciprocal chasing $X(q_1, q_2) = (q_2 - q_1,\; q_2 - q_1)$, whose global Jacobian is asymmetric ($\frac{\partial X_1}{\partial q_2} = +I \neq -I = \frac{\partial X_2}{\partial q_1}$).
   - *Strictly smaller than all ODEs:* $X(q_1, q_2) = \big((-y_1, x_1),\, (0, 0)\big)$ fails both Part 1 and Part 2.

   *(Remark on 1D contractible factors: If a flat space $\mathbb{R}^n$ is split into $n$ separate 1-dimensional players $d_k = 1$, every smooth function of a single real variable $x_k$ has an antiderivative on $\mathbb{R}$, so $\mathbf{GameField}_n^{\mathrm{pot}}$ does cover all vector fields on $\mathbb{R}^n$. However, Part 4 below shows that even with arbitrary $N$ and 1-dimensional factors, non-trivial manifold topology still blocks surjectivity for the **entire** category $\mathbf{GameField}_P$.)*

4. **Universal Non-Existence of a Reverse Functor $\mathcal{G} : \mathbf{Dyn}_{\mathrm{det}} \to \mathbf{GameField}_P$ (for ALL of $\mathbf{GameField}_P$ and ANY $N \ge 1$):**
   For **every** finite player count $N = |P| \ge 1$ and **every** equilibrium functor $\mathcal{E} \in \{\mathcal{E}_{\mathrm{TU}}^w, \mathcal{E}_{\mathrm{Core}}, \mathcal{E}_{\mathrm{Nash}}\}$, there is **no** functor $\mathcal{G} : \mathbf{Dyn}_{\mathrm{det}} \to \mathbf{GameField}_P$ satisfying $\mathcal{E} \circ \mathcal{G} = \mathrm{Id}_{\mathbf{Dyn}_{\mathrm{det}}}$.
   Specifically, the circle with unit rotation $(S^1, \partial_\theta) \in \mathbf{Dyn}_{\mathrm{det}}$ does **not** lie in the image of $\mathcal{E}(\mathbf{GameField}_P)$ for **any** coalitional tangent structure $\{W_k\}, \{V_C\}$, **any** symmetric PSD forms $\{g_k\}$, **any** closed 2-form $\omega$, and **any** constitutive driving covectors $\{\alpha_k\}$.

**Proof.**
*(1)* At each $m \in M$, maximizing $u_k^m(v) = -\frac{1}{2} g_k(m_k)(v_k, v_k) - dF_k(m)(v_k)$ over $v_k \in T_{m_k} M_k$ is equivalent to $g_k(m_k)(v_k^*, \cdot) = -d_{M_k} F_k(m)$ (where $d_{M_k} F_k(m)$ denotes the restriction of $dF_k(m)$ to $T_{m_k} M_k$). Thus $X_k$ is the equilibrium velocity iff $\beta_k(\cdot, m_{-k}) = -d_{M_k} F_k(\cdot, m_{-k})$ is exact on $M_k$, which immediately implies closedness on $M_k$ and zero loop integrals. Conversely, if $\beta_k(\cdot, m_{-k})$ is exact on $M_k$ for every $m_{-k}$, choosing a basepoint $p_k \in M_k$ and setting $F_k(m) := -\int_{p_k}^{m_k} \beta_k(\cdot, m_{-k})$ (independent of path on $M_k$ by exactness) defines a smooth $F_k \in C^\infty(M, \mathbb{R})$ realizing $X_k$.

*(2)* Along any non-constant periodic orbit $m(t) = (m_k(t), m_{-k})$ of period $T > 0$ lying in the leaf $M_k \times \{m_{-k}\}$, the chain rule and player-$k$ stationarity give
$$\frac{d}{dt} F_k\big(m(t)\big) \;=\; dF_k(m(t))\big(\dot{m}(t)\big) \;=\; -g_k(m(t))\big(X_k(m(t)), X_k(m(t))\big) \;<\; 0$$
at every $t$, because $X_k(m(t)) \neq 0$ along a non-constant periodic orbit and $g_k(m(t))$ is strictly positive-definite. Integrating over $[0, T]$ gives $0 = F_k(m(T)) - F_k(m(0)) < 0$, a contradiction.

*(3)* Follows directly from (1), (2), and the two explicit examples.

*(4)* Suppose for contradiction that $\mathcal{S} \in \mathbf{GameField}_P$ over $M = S^1$ satisfies $\mathcal{E}(\mathcal{S}) = (S^1, \{\partial_\theta\})$ for some $\mathcal{E} \in \{\mathcal{E}_{\mathrm{TU}}^w, \mathcal{E}_{\mathrm{Core}}, \mathcal{E}_{\mathrm{Nash}}\}$.
- **Subbundle collapse:** Because $S^1$ is connected and 1-dimensional, every smooth vector subbundle $W_k \subseteq TS^1$ has constant dimension $0$ or $1$. Let $C := \{k \in P : \dim W_k = 1\}$. Since $\sum_{k \in P} W_k = TS^1$, $C$ is non-empty and $V_C = TS^1$ is the unique nonzero coalition summand in $TS^1 = \bigoplus_{S \in \mathcal{C}} V_S$. Hence for every $k \in C$, $W_k = TS^1$, $v_{(k)} = v$, and $v_{(-k)} = 0$.
- **Elimination of Kähler and symplectic terms:** Because $\dim S^1 = 1$ is odd, $S^1$ admits no complex structure $J$ ($J^2 = -\mathrm{Id}$ requires even dimension), so every player $k \in C$ must be of potential type: $\alpha_k = dF_k$ for some $F_k \in C^\infty(S^1, \mathbb{R})$. Moreover, $v_{(-k)} = 0$ (and every skew-symmetric bilinear form on a 1D space vanishes identically), so $\omega(v_{(k)}, v_{(-k)}) \equiv 0$.
- **1D payoff reduction:** Writing $v = a\,\partial_\theta$ ($a \in \mathbb{R}$), each player $k \in C$ has payoff
  $$u_k^\theta(a\,\partial_\theta) \;=\; -\frac{1}{2} \gamma_k(\theta)\, a^2 - F'_k(\theta)\, a, \qquad \gamma_k(\theta) := g_k(\theta)(\partial_\theta, \partial_\theta) \ge 0.$$
  Now check all three equilibrium operators at every $\theta \in S^1$:
  - *If $\mathcal{E} = \mathcal{E}_{\mathrm{TU}}^w$:* The coalition objective is $U_\theta(a) = -\frac{1}{2} \gamma(\theta) a^2 - F'(\theta) a$, where $\gamma(\theta) := \sum_{k \in C} w_k \gamma_k(\theta) \ge 0$ and $F := \sum_{k \in C} w_k F_k \in C^\infty(S^1, \mathbb{R})$. For $a = 1$ to be the **unique** maximizer of $U_\theta$ on $\mathbb{R}$, we must have $\gamma(\theta) > 0$ (if $\gamma(\theta) = 0$, a linear function on $\mathbb{R}$ has either no maximizer or all of $\mathbb{R}$ as maximizers, never $\{1\}$). Stationarity gives $F'(\theta) = -\gamma(\theta) < 0$ for all $\theta \in S^1$, contradicting $0 = F(2\pi) - F(0) = \int_0^{2\pi} F'(\theta)\, d\theta < 0$.
  - *If $\mathcal{E} = \mathcal{E}_{\mathrm{Core}}$:* Each $u_k^\theta(a)$ is concave on $\mathbb{R}$ with derivative $r_k(a) := -\gamma_k(\theta) a - F'_k(\theta)$ (non-increasing in $a$). A point $a \in \mathbb{R}$ fails to be in $\mathrm{Eq}_{\mathrm{Core}}(g(\theta))$ if and only if all $r_k(a)$ ($k \in C$) have the same strict sign (if all $r_k(a) > 0$, small $\delta > 0$ strictly improves every $k \in C$; if all $r_k(a) < 0$, small $\delta < 0$ strictly improves every $k \in C$; conversely, if $\min_{k \in C} r_k(a) \le 0 \le \max_{k \in C} r_k(a)$, concavity prevents any $\delta \neq 0$ from strictly improving all $k \in C$). Because $\mathrm{Eq}_{\mathrm{Core}}(g(\theta)) = \{1\}$:
    - for every $a > 1$, we must have $r_k(a) < 0$ for all $k \in C$ (since $r_k$ is non-increasing, it cannot be positive for all $a > 1$ while vanishing or crossing at $1$);
    - for every $a < 1$, we must have $r_k(a) > 0$ for all $k \in C$.
    By continuity of $r_k$, $r_k(1) = 0$ for every $k \in C$, and $r_k(a) < 0$ for $a > 1$ forces $\gamma_k(\theta) > 0$ for every $k \in C$. Hence $F'_k(\theta) = -\gamma_k(\theta) < 0$ for every $k \in C$ and all $\theta \in S^1$, contradicting $\int_0^{2\pi} F'_k(\theta)\, d\theta = 0$.
  - *If $\mathcal{E} = \mathcal{E}_{\mathrm{Nash}}$:* The singleton condition requires $|C| = 1$ (if $|C| \ge 2$, then $V_{\{k\}} = \{0\}$ for all $k$, so $\mathrm{Eq}_{\mathrm{Nash}}(g(\theta)) = T_\theta S^1 \neq \{\partial_\theta\}$), reducing immediately to the case above with $C = \{k_0\}$.

Hence $(S^1, \partial_\theta)$ has no preimage in $\mathbf{GameField}_P$, and no right-inverse functor $\mathcal{G}$ exists. $\blacksquare$

---

> **Remark (What *Does* Exist in the Reverse Direction, and Why Gamefields Carry More Information than Vector Fields):**
> 1. **Structured physical categories map into $\mathbf{GameField}_P$:** While bare $\mathbf{Dyn}_{\mathrm{det}}$ cannot map back into $\mathbf{GameField}_P$, structured physical categories—Riemannian gradient systems ($\mathbf{GradSys}$), polarized symplectic Hamiltonian systems ($\mathbf{SympHam}_{\mathrm{pol}}$), damped Hamiltonian systems, and fixed-rank quantum systems ($\mathbf{Quant}_\chi$)—each admit canonical realization functors $\mathcal{G} : \mathbf{PhysStruct} \to \mathbf{GameField}_P$ factoring their evolution through $\mathcal{E}$:
>    $$\mathbf{PhysStruct} \;\xrightarrow{\;\mathcal{G}\;}\; \mathbf{GameField}_P \;\xrightarrow{\;\mathcal{E}\;}\; \mathbf{Dyn}.$$
> 2. **Strict extra information under constraints:** Even when two distinct gamefields $\mathcal{S}_1, \mathcal{S}_2 \in \mathbf{GameField}_P$ produce the **same** unconstrained vector field $\mathcal{E}(\mathcal{S}_1) = \mathcal{E}(\mathcal{S}_2) = (M, X)$, they encode strictly more physical structure than $(M, X)$ alone. Given an embedded constraint submanifold $\iota : N \hookrightarrow M$, a bare vector field $X$ on $M$ cannot be restricted to $N$ unless $X$ happens to be tangent to $N$. By contrast, a gamefield **can always be pulled back** to $N$ via
>    $$(\iota^* u_k)^n(w) \;:=\; u_k^{\iota(n)}\big(d\iota_n(w)\big) \qquad \forall n \in N,\; \forall w \in T_n N.$$
>    Solving the pulled-back game on $T_n N$ produces different constrained dynamics depending on the underlying constitutive geometry—unifying **Gauss's Principle of Least Constraint**, **Dirac–Frenkel / TDVP projection**, and **Generalized Nash Equilibria** when $T_n N$ couples players.

---

## 6. Clean Extension Points

This foundation is deliberately minimal and designed to extend cleanly along four independent axes without modifying the core definitions:

1. **Contravariant Constraint Pullbacks:** Formalize submanifold restriction $\iota : N \hookrightarrow M$ as a contravariant operation on $\mathbf{GameField}_P$, unifying Gauss's principle of least constraint, TDVP projection onto tensor-network manifolds, and Rosen Generalized Nash Equilibria under coupled velocity constraints.
2. **Open / Monoidal Composition:** Augment objects with boundary effort–flow ports to define subsystem wiring $A \otimes_{\mathrm{wire}} B$ (paralleling port-Hamiltonian systems and Open Games), where functoriality becomes a theorem characterizing when coupling commutes with taking equilibria.
3. **Non-Reciprocity Geometry:** On $\mathbf{GameField}_P^{\mathrm{pot}}$, study the antisymmetric cross-coupling bilinear form comparing how player $j$'s state affects player $k$'s driving force versus the reverse (in local coordinates, $\frac{\partial^2 F_k}{\partial x_j^b \partial x_k^a} - \frac{\partial^2 F_j}{\partial x_k^a \partial x_j^b}$) as the smooth-manifold generalization of potential/harmonic game decompositions and cohomological obstructions.
4. **Finite-Time Strategy Relaxation ($\tau > 0$):** Replace instantaneous equilibrium $\dot{m} \in \mathrm{Eq}(g(m))$ with a fast relaxation ODE $\tau \dot{v} = R(m, v)$ on the tangent bundle so that off-equilibrium payoff landscapes—and differences between gamefields sharing the same $\tau \to 0$ limit—become directly observable.
