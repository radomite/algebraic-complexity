Since the recent VP versus VNP breakthrough, I've been very curious to understand the results and techniques that have suddenly become available. This repository collects AI-generated answers to questions I care about and I am sharing those explorations so that whatever comes to light doesn’t stay buried in a private conversation with ChatGPT. The notes are **not research papers** and I do not claim authorship or priority for the ideas in them. Once the dust settles, I or others might use these notes to write traditional papers.

While I have asked the questions and tried to ensure a minimum of output quality, some arguments may be wrong (but Lean formalizations are planned) and the notes may blatantly miss or misattribute earlier work. If you recognize an issue, please report it via a GitHub issue or send me a mail, and I will correct it as soon as possible. I am also happy about suggestions what to look into, pull requests on GitHub, and collaborators.

## Tensor prices

### VP versus VNP from Euclidean flatness

OpenAI’s flatness theorem assigns each binary tensor wire a cost equal to the Euclidean distance between its endpoints. A 5-page argument shows how this geometry implies a lower bound for the clique polynomial. For cliques of size $k$ on $N$ vertices, the circuit-size exponent in $N$ grows as $\Omega(\sqrt{k})$. This implies $\mathrm{VP}\ne\mathrm{VNP}$ over every field. This is not a new result, merely a self-contained presentation. [Paper](vp-vnp/vp-vnp.pdf)

### When does a field have ports?

This exposition gives an introduction to OpenAI’s work on the geometry of the asymptotic spectrum of tensors. Then it studies *ports*: A field has them if bounded-degree graphs can control the average squared wire price between all pairs of attachment sites by the average along their edges, with a constant independent of graph size. The paper develops a finite test using a projective plane, and explains why the field classification matters to get tight circuit lower bounds. [Paper](ports/ports.pdf)

### Computing Euclidean tensor prices

A single bit shared among rational sites costs the mean width of their convex hull. Moving one site recovers the number of linear extensions of a poset from two price evaluations. High-precision evaluation is therefore #P-hard in growing dimension, and one counting-oracle call suffices. The paper also gives deterministic algorithms in fixed dimension and for explicit tensors on three collinear sites. [Paper](vp-vnp/computing-euclidean-tensor-prices.pdf)

## Sharp bounds under width parameters

### Permanents, independent sets, and the Tutte polynomial
For the bipartite permanent in characteristic $\neq 2$ and for generating bipartite independent sets over every field, graphs on $n$ vertices of pathwidth $p$ admit arithmetic circuits of size $n^{O(1)}2^p$. For every fixed $\alpha>3/4$ and $C\ge 0$, each polynomial admits graphs of arbitrarily large pathwidth requiring more than $n^C2^{p-p^\alpha}$ gates. For the chromatic and multivariate Tutte polynomials, the corresponding bound uses the number of partitions of a bag of $p+1$ vertices into at most $r$ blocks for an effective palette of $r\ge 2$ colors. A multivariate Tutte polynomial gives the full Bell number. The constructions also give size bounds in terms of cutwidth and bandwidth. [Paper](pathwidth/sharp-pathwidth-bases.pdf)

### Hamiltonian cycles

For undirected Hamiltonian cycles, let $\rho$ be the exponential rank growth per path end of the matrix that tests whether two perfect matchings join into one cycle. A pathwidth lower base $2+\rho$ for counting was known under SETH. Over every field, circuit size $n^{O(1)}B^p$ for every fixed pathwidth base $B<2+\rho$ is ruled out unconditionally, and likewise every cutwidth base below $1+\rho$. The pathwidth and bandwidth bases are both $2+\rho$, and the cutwidth base is $1+\rho$. Algorithms attain these bases over every field. In characteristics zero, two and three, $\rho$ equals $4$, $\sqrt{2}$ and $1+2\cos(2\pi/9)$, respectively. For every fixed prime $\ell\ge5$, the rank on even $j$ sites is asymptotic to $c_\ell(2+2\cos(\pi/\ell))^j/\sqrt j$ for a positive constant $c_\ell$. This gives the sharp bases with the [explicit additive loss](pathwidth/sharper-additive-bound.md). [Paper](pathwidth/matching-connectivity-width.pdf)

### Treewidth and pathwidth per edge

Among simple graphs with $k$ edges, some have treewidth at least $(30109/300000)k-O(1)$, and every such graph has pathwidth at most $(5043/40000)k+o(k)$. The lower bound uses a bramble in a random six-regular graph. The upper bound uses a Gaussian vertex ordering. For algebraic complexity, a path decomposition gives arithmetic circuits for fixed-$q$ spin partition polynomials by storing one entry per assignment of $q$ states to the current bag. The pathwidth bound makes these circuits of size $q^{(5043/40000)k+o(k)}$ on graphs without isolated vertices. [Paper](pathwidth/sparse-graph-width.pdf) · [Verification code and certificates](pathwidth/sparse-width-certificates.zip)

For fixed $k$, the $k$-matching polynomial on $K_n$ has symmetric circuit size $\Theta_k(n^{1+T(k)})$ over $\mathbb C$, where $T(k)$ is the maximum treewidth of a simple graph with $k$ edges. Thus for every sufficiently large fixed $k$, circuits invariant under vertex relabeling require $\Omega_k(n^{(30109/300000)k-C})$ gates and wires as $n$ tends to infinity, for an absolute constant $C$. The same lower bound applies to symmetric skew circuits via pathwidth. [Reading graph decompositions from arithmetic circuits](patterns/symmetric-circuit-widths.pdf)

## Small patterns

### Fixed-pattern catalogue

Over every field, the unrestricted circuit exponent for the colorful four-clique lies between $9/4$ and $25/8$. For the colorful five-clique it is between $9/4$ and $3.992353870$. For $K_{3,3}$, the colorful homomorphism polynomial has circuit lower exponent at least $4/\sqrt{3}$ over every field. Various other bounds are shown as well. [Paper](patterns/small-patterns.pdf)

### Approximating homomorphism counts to a fixed graph

Can adding a component to the target make counting colourings easier? Two degree tests give a deterministic approximation scheme and an exact sampler of polynomial expected cost when both tests hold, and #BIS-hardness otherwise. This addresses the mixed targets left open by [Galanis, Goldberg and Jerrum](https://arxiv.org/pdf/1502.01335#page=3).

Requiring all colours to occur lets us recover the ordinary count to any one component. For loopless targets without four-cycles, surjections and compactions have the same FP / #BIS / #SAT classification as [retractions](https://arxiv.org/pdf/1807.00590#page=14). [Paper](patterns/hom-to-right.pdf)

### Counting subgraphs modulo a prime

How many ordinary copies of a pattern occur in a host graph, modulo a fixed prime? The classification resolves the prime cases of an open problem posed by Curticapean, Dell and Husfeldt in [Conjecture 14](https://arxiv.org/pdf/2107.00629#page=12). The proof builds on the [exact-counting framework of Curticapean, Dell and Marx](https://arxiv.org/pdf/1705.01595#page=14).

At parity, fixed-parameter tractability holds when deleting a bounded number of pattern vertices leaves a matching and isolated vertices. At odd primes, the corresponding condition is bounded vertex-cover number. For every recursively enumerable class violating the relevant bound, computing the residue is equivalent to counting cliques modulo the same prime. Each reduction produces one instance with the same answer. [Paper](patterns/modular-subgraph-counting.pdf)

### Subgraph detection for regular patterns

Given a regular graph $H$ and an arbitrary graph $G$, does $G$ contain a copy of $H$? Extra edges are allowed. The parameter is the number of vertices of $H$. For every recursively enumerable class of regular patterns, detection is fixed-parameter tractable if the class has bounded treewidth and W[1]-complete otherwise. The degree can vary across the class.

For hardness it suffices that the regular components have unbounded treewidth, even if the other components are arbitrary. Further cases include dense bipartite graphs, certain subdivisions of cubic graphs and bounded-degree triangulations of surfaces of bounded Euler genus. The general [treewidth conjecture for embeddings](https://arxiv.org/pdf/1703.06423#page=2) remains open here. [Paper](patterns/subgraph-decision.pdf)

### Parameterized sparse patterns

For counting copies of fixed $k$-vertex patterns on $n$-vertex hosts, there are explicit bounded-degree expander families with circuit-size exponent at least $(1/\sqrt{2}-\varepsilon)\sqrt{k}$ over every field. For a matching of $m$ edges the lower exponent is $(1/3-o(1))\sqrt{m}$ in characteristic zero and every odd characteristic. The grid contraction from the counting-ETH refutation gives an upper exponent of $O(k/\sqrt{\log k})$ for every pattern with $O(k)$ edges.

Under Weak #ETH, for every sufficiently large even $k$ there is a simple 3-regular expander on $k$ vertices whose circuit-size exponent in characteristic zero lies between $\Omega(k/\log k)$ and $O(k/\sqrt{\log k})$. The same assumption gives a lower exponent of $\Omega(m/\log m)$ for ordinary $m$-edge matchings.

The proof uses an unconditional metric inequality. For every power of two $N\ge 2$ there is a graph on $N$ vertices of maximum degree at most four such that the mean distance over all pairs is at most $O(\sqrt{\log N})$ times the mean edge length for every placement in every Hadamard space. [Paper](patterns/sparse-patterns.pdf)

### Reading graph decompositions from arithmetic circuits

A graph homomorphism polynomial sums one product of edge variables for each assignment of host labels to the vertices of a pattern graph $H$. Place the edge factors on a derivation tree and put each vertex in the bags along the smallest subtree joining its incident factors. Monotonicity forces shared labels to agree, while symmetry bounds the number of assignments by gate orbit sizes. Counting these assignments gives sharp fixed-pattern size exponents $\mathrm{tw}(H)+1$, $\mathrm{pw}(H)+1$, and $\mathrm{td}(H)$ for circuits, skew circuits, and formulas in both models. One ordinary bipartite homomorphism polynomial family separates consecutive levels of monotone product depth and symmetric support depth. The paper also derives symmetric lower bounds for cliques, matchings, and the permanent. [Paper](patterns/symmetric-circuit-widths.pdf)

### Exact exponents in the tensor contraction model

For counting edge-colorful graph patterns, we consider the complexity in a multilinear tensor network contraction model introduced by Austrin–Kaski–Kubjas. The complexity exponents in this model are $25/8$ for $K_4$ and $4$ for $K_5$. We are far from such exact results for general circuits.

In the tensor contraction model, given a sum of patterns on the same edge colors, one single tree must serve every summand, which may increase the complexity beyond that of its individual terms. Indeed, already two four-edge paths give general circuits an advantage of $2$ versus $9/4$. We consider a setting with several multiplication trees and prove a sharp hierarchy: For every fixed $r\ge 1$ and all sufficiently large $m$, there are $r+1$ paths on the same $m$ edge colors whose sum has exponent $\Theta_r(m)$ on $r$ trees and exactly $2$ on $r+1$ trees, over every field. For a single colorful $K_5$, two trees give an exponent at most $4-1/3200$. [Paper](patterns/akk-exponents.pdf)

## Generalized convolutions

### Rectangle counts for generalized convolutions

In this follow-up to Brand, Curticapean, Li and Pratt, the arithmetic base of a generalized convolution is determined by the growth rate of the minimum number of rectangle counts needed to recover all output totals, together with the number of active inputs. A polynomial-time test decides whether $q$ rectangles suffice on one copy of a table using all $q$ colors. The downloadable lookup gives exact bases or proved intervals for every partial and total table on two or three symbols. [Paper](convolutions/rectangle-counts.pdf) · [Offline lookup (HTML)](convolutions/base-lookup.html)

## Holant classifications

Both papers classify finite families of ordered complex signatures on arbitrary finite domains. With an independent vector of indeterminates at each free end, either every wiring has a linear-size arithmetic circuit or the permanent reduces to planar arrays of one fixed tile for the family. For exact algebraic signatures, the classification is effective on two and three states. [A dichotomy for complex Holant* with arbitrary domain size](holant/holant-returned-spaces.pdf)

With an independent diagonal weight on each edge, planarity can change the complexity. The Boolean exact-one signature, for example, gives the weighted perfect-matching polynomial, which has planar Pfaffian circuits and is permanent-hard on general graphs. The paper gives a support-path test for unrestricted wirings and a planar dichotomy in terms of two kinds of finite disk witnesses. It also shows when edge weights can supply the free vectors needed to apply the Holant* theorem. [A dichotomy for Holant with formal diagonal edge weights](holant/holant-diagonal-weights.pdf)
