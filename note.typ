#let ink = rgb("#193454")
#let teal = rgb("#006c65")
#let pale = rgb("#edf6f5")
#let small(body) = text(font:"Arial", size:9pt,fill:ink,body)
#let tag(body) = text(font:"Arial",size:9pt,weight:"bold",fill:teal,body)
#set document(title:"When single-edge deletions fail to predict double deletions", description:"Kemeny’s constant under Whitney twists. Draft for discussion.")
#set page(paper:"a4", margin:(x:23mm,y:23mm),
 header:context [#tag[GRAPH THEORY   /   RANDOM WALKS] #h(1fr) #small[REVIEW DRAFT    ·    01] #v(4pt) #line(length:100%,stroke:0.6pt+teal)],
 footer:context [#line(length:100%,stroke:0.5pt+rgb("#b2c9cf")) #v(3pt) #small[Kemeny’s constant under Whitney twists] #h(1fr) #tag[#counter(page).display("1 / 1",both:true)]])
#set text(font:"Libertinus Serif",size:12pt,fill:rgb("#192c40"),lang:"en")
#set par(leading:0.61em,justify:true)
#show heading: set text(font:"Arial",fill:ink)
#show heading.where(level:1): set text(size:21pt)
#show heading.where(level:2): set text(size:13pt,fill:teal)
#let boxnote(body) = block(width:100%,fill:pale,inset:11pt,stroke:(left:2pt+teal),body)
#let tab(..args) = table(stroke:none,fill:(_,r)=>if r==0 {ink} else if calc.odd(r){pale},inset:6pt,align:center+horizon,..args)
#let th(x)=text(font:"Arial",weight:"bold",size:9pt,fill:white,x)
#show link: set text(fill:teal)
#text(font:"Arial",weight:"bold",size:24pt,fill:ink)[When single-edge deletions fail to predict double deletions]
#v(5pt)
#tag[KEMENY’S CONSTANT   /   A TEN-VERTEX EXAMPLE AND AN INFINITE FAMILY]

Can the complete list of changes in a random walk’s Kemeny constant after single-edge failures determine what happens after two failures? Even if we match the edges individually, the answer is no.

#boxnote[*Theorem.* For each $n >= 10$ and each $m in {2n-6, 2n-5}$ there are two connected simple graphs of order $n$ and size $m$ with equal $K$ and equal one-edge profiles under a fixed edge bijection. Their unordered two-edge profiles differ, even after discarding disconnected outcomes. Both graphs have the same number of such outcomes.]

== 1   The smallest pair
#grid(columns:(1fr,1fr),gutter:12pt,
 align(center)[#image("A.svg",width:100%) #tag[A    /    Aligned]],
 align(center)[#image("B.svg",width:100%) #tag[B    /    Twisted]])
#small[*Figure 1.* The filled vertices 8 and 9 are shared. Turn the right-hand piece upside down while keeping the terminals fixed. The orange edges 19 and 38 become 18 and 39. Edges 58 and 59 exchange roles. Here 19 denotes the edge joining vertices 1 and 9.]
#v(5pt)
#tab(columns:(2.1fr,1fr,1fr),th[Quantity],th[Graph A],th[Graph B],
[Initial $K$],[$713/63$],[$713/63$],
[Single deletions],[7 values, twice each],[same 14 entries],
[Connected double deletions],[85 of 91],[85 of 91],
[Largest finite $K$ after two cuts],[$374/23$],[$244/15$])
The maxima alone distinguish the two multisets since $244/15-374/23=2/345$. In A, removing 09 and 28 attains its maximum. In B, removing 28 and 39 gives the larger value. The general proof compares sums, so it requires no optimization over cuts.

#small[*Scope.* These examples have diameter four. The theorem imposes no diameter constraint. Minimality rests on a separate finite search (p. 5). This draft was developed with OpenAI Codex for discussion and makes no claim of priority.]
#pagebreak()
= 2   How a twist changes Kemeny’s constant
For simple random walk on a finite connected undirected graph with unit edge weights, let $d_x$ be the degree at $x$, $V=sum_x d_x$, and $H_(x y)$ the mean time to hit $y$ from $x$, with $H_(y y)=0$. Kemeny’s constant $K=sum_y (d_y/V) H_(x y)$ is independent of $x$. Averaging also over $x$ and using the commute-time identity $H_(x y)+H_(y x)=V R_(x y)$ for effective resistance gives
$ K = 1/V sum_(x<y) d_x d_y R_(x y). $
Define $D_r(G)$ as the multiset of $K(G-F)$ over *unordered* $r$-edge subsets $F$, writing $bot$ for disconnection. Delete the edges outright and recompute all degrees. Let $F_2(G)$ be the sum of the finite entries of $D_2(G)$, with multiplicity.

== Two-terminal networks
Glue edge-disjoint pieces in parallel at terminals $a,b$, with disjoint interiors. Assume the union is connected and every component of every piece meets a terminal. Fix a reference orientation for each piece. Let $u_i$ equal $+1,-1$ at its terminals and be harmonic inside. Define
$ c_i = 1/2 sum_(y in N_i(a)) (1-u_i(y)), quad S_i=sum_x d_i(x) u_i(x), quad C=sum_i c_i. $
The neighbor sum is local to piece $i$, as are the degrees $d_i$, including both terminals. Thus $c_i$ is conductance, possibly zero. A Whitney twist exchanges one piece’s attachments. Its weighted voltage $S_i$ changes sign. Write $epsilon_i=+1$ for the original orientation and $-1$ for the reverse.

#boxnote[*Lemma.* For fixed pieces there is a constant $K_0$ independent of their orientations such that
$ K=K_0 - (sum_i epsilon_i S_i)^2/(4 C V). $]

*Proof.* Let $L$ be the union Laplacian and $B$ the inverse of its interior block, padded by zero terminal rows and columns. The component assumption makes that block positive definite. Modulo constants, potentials split into functions vanishing on both terminals and multiples of the global harmonic voltage $u$. These spaces are orthogonal for the energy form $f^T L g$, and $u^T L u=4C$. For a unit current from $x$ to $y$, the potential solves $L f=e_x-e_y$. Its energy is the voltage drop, hence the resistance. Equivalently this is the squared dual norm of the difference of evaluations. Adding the two orthogonal contributions gives
$ R_(x y)=(e_x-e_y)^T B(e_x-e_y) + (u_x-u_y)^2/(4C). $
Substitution and expansion give $K_0=sum_x d_x B_(x x)-d^T B d/V+sum_x d_x u_x^2/(4C)$. Interior degrees, $B$ and squared voltages are fixed. The terminal degrees have fixed sum and both terminal squares are one. Only $d^T u=sum_i epsilon_i S_i$ can change. $square$
#pagebreak()
= 3   A balanced but asymmetric piece
Take terminals $a=8$, $b=9$ and let $M$ have edges
$ 04, quad 06, quad 09, quad 26, quad 28, quad 48, quad 49. $
Terminal 9 belongs to a triangle and 8 does not, so no automorphism exchanges them. Yet $M$ is electrically balanced in the sense $S=0$. In the order $0,2,4,6$, the interior voltages are $(-3,5,-1,1)/9$, with degrees $(3,2,3,2)$. Their weighted sum vanishes, and the two terminal degrees coincide. The spanning cycle $8–2–6–0–9–4–8$ survives as a spanning path or cycle after any single deletion.

== The response to each deletion
For each edge $e$, let $c_e,S_e$ be the conductance and weighted voltage of $M-e$. To reproduce the table, put $u_8=1$, $u_9=-1$ and solve $d_x u_x=sum_(y in N(x)) u_y$ at the four interior vertices using the surviving neighbors. Then sum the degree-weighted voltages and halve the current leaving vertex 8.
#tab(columns:(1fr,1fr,1fr,1.6fr),th[Deleted edge],th[Conductance],th[Weighted voltage],th[Matched edge in A’s right piece],
[None],[$7/9$],[$0$],[None],
[04],[$3/4$],[$0$],[15],
[06],[$3/5$],[$6/5$],[17],
[09],[$5/9$],[$14/3$],[19],
[26],[$3/5$],[$-2$],[37],
[28],[$3/5$],[$-26/5$],[38],
[48],[$3/11$],[$-42/11$],[58],
[49],[$5/11$],[$38/11$],[59])
For example, after deleting 48, the only edge at 8 is 28. The interior voltages are $(-7,5,-9,-1)/11$ in the same order, giving $c_(48)=(1-5/11)/2=3/11$. This is the unique smallest conductance in the table.

#small[*Check against Figure 1.* In table order, the seven single cuts in the left copy yield 16539/1430, 10307/806, 4295/351, 9411/806, 10979/806, 4157/338 and 1419/122. Each repeats in the right copy of both graphs under the specified matching.]

== Construction for all orders
Place two copies of $M$ in parallel. Relabel the second interior $1,3,5,7$ respectively. Add a piece $P$ consisting of $t >= 0$ internally disjoint paths of length two between the terminals, each with a fresh vertex, together with the terminal edge if $delta=1$, where $delta in {0,1}$. Reflection exchanges the terminals of $P$, so $S_P=0$. Its conductance is $p=t/2+delta$. Allow $P$ to be empty.

Graph A aligns both copies. Graph B reverses the second. They have $n=10+t$ vertices and $m=14+2t+delta$ edges. Match each edge by its identity before gluing. With zero or one deletion, the graph stays connected and at most one piece has nonzero weighted voltage. Its sign disappears upon squaring in the lemma. This proves the two initial equalities.
#pagebreak()
= 4   Why the double deletions separate
Partition the unordered pairs by the pieces containing their edges. All volumes and conductances below refer to the graph *after* deletion.

== Two cuts in one piece
An intact copy of $M$ still connects the terminals. An internal component loses contact with both terminals in one orientation exactly when it does in the other. Otherwise at most one piece has a nonzero weighted voltage, and the lemma gives equal values.

There are exactly $6+t$ disconnections. In each copy, any two cuts along $0–6–2–8$ isolate a segment. With just one cut on that path, the fragments reach 0 or 8, and one further cut cannot destroy both routes $0–9$ and $0–4–8$ or isolate 4. With the path intact, vertex 0 reaches 8 and vertex 4 has three links to vertices with terminal access. In $P$ the only fatal pairs remove both edges of one added path.

== One cut in a copy and one in the auxiliary piece
All outcomes stay connected. If the cut copy keeps its orientation, match both edges as before. If it reverses, also reflect the cut in $P$ by exchanging its terminals. Reflection fixes the optional direct edge. It negates the auxiliary weighted voltage along with that of the cut copy, preserving the square. This bijection gives equal multisets even when the original edge matching gives unequal individual values.

#small[*Example.* Add the path 8–10–9 only. Delete 17 and then either 8–10 or 9–10. In this order A gives 6185/434 and 3079/217. B gives the same two values in reverse order.]

== One cut in each copy
Both damaged copies stay connected. Each ordered pair $(e,f)$ of template edges describes one unordered deletion, since the first and second copies are distinct. Put $V'=2(m-2)$. Subtracting the lemma’s two squares gives the contribution $S_e S_f/(V'(p+c_e+c_f))$. The preceding cases cancel, so
#boxnote[$ V' (F_2(B)-F_2(A)) &= sum_((e,f) in E(M)^2) (S_e S_f)/(p+c_e+c_f) \
  &= integral_0^1 x^(p-1) (sum_e S_e x^(c_e))^2 dif x > 0. $]
Indeed, integrate each of the 49 terms using $integral_0^1 x^(q-1) dif x=1/q$ for $q>0$. The inner sum has leading term $(-42/11)x^(3/11)$ as $x$ tends to zero, by the unique minimum on p. 3. Its square is positive near zero. Even at $p=0$ the integrand behaves like a positive constant times $x^(-5/11)$, which is integrable.

The finite sums differ and their counts agree. Hence the conditional means differ, the full multisets differ, and the graphs cannot be isomorphic. This proves the theorem. $square$

#small[*Numerical check.* At $t=delta=0$, the sum difference is $19285439/68010800$. The particular cut 06 and 17 gives $869/60$ in A and $218/15$ in B. Its difference of $1/20$ alone would not rule out a permutation of outcomes.]
#pagebreak()
= 5   Minimality and reproducibility
The construction proves existence at order ten. To exclude smaller pairs, we examined connected simple graphs up to isomorphism from the #link("https://networkx.org/documentation/stable/reference/generated/networkx.generators.atlas.graph_atlas_g.html")[NetworkX graph atlas] through order seven and #link("https://users.cecs.anu.edu.au/~bdm/data/graphs.html")[Brendan McKay’s connected graph catalogues] at eight and nine. A single vertex gives no pair. The lower bound assumes complete catalogues and correct computation.
#tab(columns:(1fr,1.4fr,1.65fr,1.3fr),th[Order],th[Graphs],th[Ties in K and D₁ (pairs)],th[Different D₂],
[2–6],[142],[0],[0],
[7],[853],[2],[0],
[8],[11,117],[7],[0],
[9],[261,080],[98],[0],
[*Total*],[*273,192*],[*107*],[*0*])
== Why the modular screen retains every true tie
For transition matrix $W$, the ratio of the quadratic to the linear coefficient of $det(z I+I-W)$ equals $K$ by the spectral formula $sum_(j=2)^n 1/(1-lambda_j(W))$, with $lambda_1=1$. For a connected graph the linear coefficient is $V tau / product_x d_x$ by the matrix-tree theorem applied to the principal minors, where $tau$ counts spanning trees.

The prime 10,000,019 exceeds every degree, the volume and the bound $tau <= n^(n-2) <= 9^7$. Thus all required divisions are valid modulo this prime, including after connected deletions. An isolated vertex or vanishing linear coefficient marks disconnection. Group by edge count and the residue of $K$, then by the sorted single-deletion residues with a separate disconnection marker. Equal rational profiles necessarily have the same key. Modular collisions can add candidates. Exact integer characteristic polynomials resolve the remaining ties before comparing double deletions.

== Repeating the checks
With Python 3.12 and the supplied requirements installed, run #raw("python witness.py") to regenerate Figure 1 and the exact CSV for both graphs. Run #raw("python stress.py") to check the lemma and finite examples, then #raw("python certificate.py") for a rational-function check of positivity. For the lower bound, run #raw("python fetch_small.py") and #raw("python minimal.py") with assertions enabled. The download checks SHA-256 digests.

== Related work and a question for review
#link("https://arxiv.org/abs/1901.00053")[Barrett et al. (2019)] analyze resistance across two-vertex separations. #link("https://arxiv.org/abs/2007.03103")[Faught, Kempton and Knudson (2020)] use resistance to compute Kemeny’s constant for flower graphs. #link("https://arxiv.org/abs/2203.06459")[Altafini et al. (2022)] study edge importance through changes in Kemeny’s constant. Here the comparison concerns complete deletion multisets.

#boxnote[*Question for discussion.* Does the same separation occur for graphs of diameter two, or for graphs that stay connected after every double deletion? The present construction leaves both restrictions open.]

