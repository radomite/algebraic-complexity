Since the recent VP versus VNP breakthrough, I've been very curious to understand the results and techniques that have suddenly become available. This repository collects **AI-generated answers** to questions I care about and I am sharing those explorations so that whatever comes to light doesn’t stay buried in a private conversation with ChatGPT. The notes are **not research papers** and I do not claim authorship or priority for the ideas in them. Once the dust settles, I or others might use these notes to write traditional papers.

While I have asked the questions and tried to ensure a minimum of output quality, some arguments may be wrong (but Lean formalizations are planned) and the notes may blatantly miss or misattribute earlier work. If you recognize an issue, please report it via a GitHub issue or send me a mail, and I will correct it as soon as possible. I am also happy about suggestions what to look into, pull requests on GitHub, and collaborators.

## Tensor prices

### [VP versus VNP from Euclidean flatness](https://github.com/radomite/algebraic-complexity/blob/main/vp-vnp/vp-vnp.pdf)

This exposition shows how wire prices yield a circuit lower bound for cliques: The weighted $k$-clique polynomial on $N$ vertices requires $N^{\Omega(\sqrt{k})}$ gates, separating $\mathrm{VP}$ from $\mathrm{VNP}$ over every field.

### [When does a field have ports?](https://github.com/radomite/algebraic-complexity/blob/main/ports/ports.pdf)

Can the average squared wire price over all pairs of sites be bounded by a constant times the average along the edges of a bounded-degree graph? A field has *ports* if arbitrarily large regular graphs give this bound for every placement over that field. This paper gives an introduction.

### [Computing Euclidean tensor prices](https://github.com/radomite/algebraic-complexity/blob/main/vp-vnp/computing-euclidean-tensor-prices.pdf)

The price of sharing one bit among several sites is the mean width of their convex hull. Moving one site lets us count the linear extensions of a poset with two price evaluations, making high-precision evaluation #P-hard when the dimension can grow.

## Width parameters

### [Permanents, independent sets, and the Tutte polynomial](https://github.com/radomite/algebraic-complexity/blob/main/pathwidth/sharp-pathwidth-bases.pdf)

On bipartite graphs, the sharp pathwidth base for the permanent is $2$ outside characteristic two. The independent-set polynomial has the same base over every field. The multivariate Tutte bound counts all partitions of a bag, and the chromatic bound with $r$ effective colors counts those with at most $r$ blocks.

### [Hamiltonian cycles](https://github.com/radomite/algebraic-complexity/blob/main/pathwidth/matching-connectivity-width.pdf)

For the undirected Hamiltonian-cycle polynomial, the sharp circuit bases are $2+\rho$ for pathwidth and bandwidth and $1+\rho$ for cutwidth. The field determines $\rho$, the exponential growth rate of the matching connectivity rank per path endpoint. In characteristic zero, the bases are $6$ and $5$.

### [Treewidth and pathwidth per edge](https://github.com/radomite/algebraic-complexity/blob/main/pathwidth/sparse-graph-width.pdf)

Among simple graphs with $k$ edges, some have treewidth at least $0.10262k-O(1)$ and all have pathwidth at most $0.11485543k+o(k)$. For regular graphs the pathwidth bound improves to $0.10939883k+o(k)$. The lower bound uses random five-regular graphs. The upper bound orders edges using Gaussian scores on a covering tree. The [verification archive](pathwidth/sparse-width-certificates.zip) is also attached to the PDF.

## Concrete fixed patterns

### [Fixed-pattern catalogue](https://github.com/radomite/algebraic-complexity/blob/main/patterns/small-patterns.pdf)

Over every field, the unrestricted circuit exponent for colorful cliques lies between $2.2500$ and $3.1250$ for $K_4$ and between $2.2500$ and $3.9924$ for $K_5$. For colorful $K_{3,3}$, the lower bound is $2.3094$.

### [Exact exponents in the tensor contraction model](https://github.com/radomite/algebraic-complexity/blob/main/patterns/akk-exponents.pdf)

In the Austrin–Kaski–Kubjas model, the exact exponents for colorful $K_4$ and $K_5$ are $3.1250$ and $4$ over every field. For every fixed $r\ge 1$, allowing $r+1$ multiplication trees instead of $r$ reduces the exponent from $\Theta_r(m)$ to $2$ for certain sums of $m$-edge paths.

## From the left

### [An obstruction to a dichotomy for approximating induced subgraph counts](patterns/induced-approximation.pdf)

How many sets of $k$ vertices induce a graph with a fixed property? Unless Clique is in randomized FPT, there is a polynomial-time property for which randomized FPT algorithms can neither estimate the count within a factor of two nor use relative estimates of the count to solve Clique. Testing whether the count is positive takes polynomial time even when $k$ is part of the input.

### [Counting subgraphs and hypergraphs modulo an integer](https://github.com/radomite/algebraic-complexity/blob/main/patterns/modular-subgraph-counting.pdf)

For graphs and hypergraphs of bounded edge size, join vertices that share an edge and ask what remains after deleting a bounded number of vertices from each pattern. For fixed $m=2^\ell r$ with $r$ odd, counting copies modulo $m$ is (a) fixed-parameter tractable if all edges can be removed, (b) equivalent to counting cliques modulo $r$ if the edges can be made disjoint but cannot all be removed, and (c) equivalent to counting cliques modulo $m$ otherwise, with both equivalences under constant-query FPT reductions. Similar lower bounds hold unconditionally for algebraic circuits.

### [Subgraph detection for regular patterns](https://github.com/radomite/algebraic-complexity/blob/main/patterns/subgraph-decision.pdf)

Subgraph detection for regular patterns is fixed-parameter tractable at bounded treewidth and W[1]-complete otherwise. The dichotomy extends to certain subdivisions, for which approximate counting also reduces to ordinary detection.

### [Parameterized sparse patterns](https://github.com/radomite/algebraic-complexity/blob/main/patterns/sparse-patterns.pdf)

For some bounded-degree expanders on $k$ vertices, counting copies in an $n$-vertex host requires $n^{\Omega(\sqrt{k})}$ gates over every field. Under deterministic Weak #ETH, the lower bound in characteristic zero rises to $n^{\Omega(k/\log k)}$ for some cubic expanders and for $k$-edge matchings. Every $k$-vertex pattern with $O(k)$ edges has circuit exponent at most $O(k/\sqrt{\log k})$.

### [Reading graph decompositions from arithmetic circuits](https://github.com/radomite/algebraic-complexity/blob/main/patterns/symmetric-circuit-widths.pdf)

For a fixed pattern $H$ without isolated vertices, the homomorphism polynomial has sharp size exponents $\mathrm{tw}(H)+1$, $\mathrm{pw}(H)+1$, and $\mathrm{td}(H)$ for circuits, skew circuits, and formulas, respectively. These bounds hold for monotone computation over the nonnegative reals and symmetric computation in characteristic zero. For $k$-matchings, the symmetric circuit exponent over $\mathbb{C}$ is one plus the largest treewidth of any simple graph with $k$ edges.

## To the right

### [A dichotomy for counting CSPs modulo two](csp/modular-csp.pdf)

On the coordinatewise cube of a finite constraint language, mark the triples with equal first and second entries and those with equal second and third entries separately. Repeatedly take fixed points of involutions preserving the relations and both marks. If only diagonal triples remain, counting solutions modulo two is in polynomial time. Any surviving off-diagonal triple gives parity hardness. A [supplement](csp/odd-primes.pdf) gives partial classifications for odd primes.

### [Approximating homomorphism counts to a fixed graph](https://github.com/radomite/algebraic-complexity/blob/main/patterns/hom-to-right.pdf)

Two degree tests settle the mixed cases left open by Galanis, Goldberg and Jerrum. Targets that pass both tests admit a deterministic approximation scheme and an exact sampler, while failing either test makes approximation #BIS-hard. For loopless targets without four-cycles, surjections and compactions have the same complexity classification as retractions.

### [A dichotomy for complex Holant\* with arbitrary domain size](https://github.com/radomite/algebraic-complexity/blob/main/holant/holant-returned-spaces.pdf)

Give each free end of a wiring its own vector of variables. For every finite family of ordered complex signatures, either all wirings have linear-size circuits or the permanent reduces to planar arrays of a single tile. For algebraic signatures on two or three states, an algorithm decides which case holds.

### [A dichotomy for Holant with formal diagonal edge weights](https://github.com/radomite/algebraic-complexity/blob/main/holant/holant-diagonal-weights.pdf)

With independent weights on each edge, the complexity of a wiring can depend on planarity. The weighted perfect-matching polynomial has polynomial-size Pfaffian circuits on planar graphs and is permanent-hard on general graphs. The note gives separate criteria for planar and unrestricted wirings over any finite domain.

### [A dichotomy for complex Holant with arbitrary domain size](holant/complex-holant.pdf)

Fix a finite set of complex signatures on a finite domain. Sum over all edge colourings of a graph, multiplying the vertex weights given by the ordered incident colours. Can repeated applications of six rules produce a positive definite two-wire gate that does not factor across the wires? If so, exact evaluation is #P-hard. Otherwise it takes polynomial time. For algebraic entries, a terminating search finds either a hardness witness or a polynomial-time algorithm.

## Other

### [Rectangle counts for generalized convolutions](https://github.com/radomite/algebraic-complexity/blob/main/convolutions/rectangle-counts.pdf)

How many rectangle sums suffice to recover the total for each color in a table? This follow-up to Brand, Curticapean, Li and Pratt shows that the growth rate of this number across table powers, together with the cost of reading active inputs, determines the arithmetic base.
