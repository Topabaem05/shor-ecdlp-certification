#set document(title:"Mirrored basis changes in a paired period circuit", keywords:("reversible synthesis","period finding","reproducibility"))
#let navy=rgb("#15314b")
#let teal=rgb("#086b67")
#let gray=rgb("#486073")
#let light=rgb("#eaf4f3")
#set page(paper:"a4",margin:(x:23mm,top:24mm,bottom:24mm),
header:context [#set text(font:"Arial",size:9pt,fill:gray)
*R54*   /   EXPERIMENTAL NOTE #h(1fr) CIRCUIT STUDY   ·   13 DEC 2026
#v(-4pt)#line(length:100%,stroke:0.65pt+teal)],
footer:context [#line(length:100%,stroke:0.4pt+gray)
#set text(font:"Arial",size:9pt,fill:gray)
Research manuscript   /   Draft for review #h(1fr) #counter(page).display("1 / 1",both:true)])
#set text(font:"Libertinus Serif",size:12pt,lang:"en",fill:rgb("#1a2936"))
#set par(justify:true,leading:.79em,spacing:.82em)
#set heading(numbering:"1.")
#show heading.where(level:1): it=>block(above:15pt,below:8pt)[#text(font:"Arial",size:16pt,fill:navy,weight:"bold")[#counter(heading).display()   #it.body]]
#show heading.where(level:2): it=>block(above:12pt,below:6pt)[#text(font:"Arial",size:12.5pt,fill:teal,weight:"bold")[#it.body]]
#let card(body)=block(inset:11pt,width:100%,fill:light,stroke:(left:2pt+teal))[#set text(size:10.5pt);#body]
#let tab(widths,..args)=block(width:100%)[#set text(size:10pt,font:"Arial")
#table(columns:widths,fill:(x,y)=>if y==0 {navy} else if calc.odd(y){light},inset:(x:6pt,y:5pt),stroke:none,align:(x,y)=>if x==0 {left} else {right},..args)]
#let h(x)=text(fill:white,weight:"bold",x)
#let cap(x)=block(above:4pt,below:8pt)[#set text(size:9.6pt,fill:gray);#x]
#text(font:"Arial",size:23pt,weight:"bold",fill:navy)[#set par(justify:false);Mirrored basis changes in a paired period circuit]
#v(5pt)
#card[*Result.* Reversing the first of two compatible basis walks reduced median routed depth from 8,270 to 5,508. The revised circuit recovered both masks in 81,021 of 81,920 simulated trials at the designated phase rate. This meets the depth objective. Recovery and CZ cost miss their respective targets. A later filter raises recovery above 99% on average, with substantial variation across assignment channels.]

= Scope and decision criteria
We test a circuit synthesis change on 11-bit synthetic instances of #link("https://doi.org/10.1137/S0097539796298637")[Simon’s period problem]. A public permutation $P$ and two integer masks define $E(x)=P(x ⊕ a) ⊕ b$, where $1 <= a <1024$ and $0 <= b <1024$. The experiment uses 22 logical qubits. The 1,047,552 allowed pairs describe the size of the test set universe. They do not establish a security level.

#tab((1.85fr,1fr,1fr,1fr),h("Criterion"),h("Target"),h("Carry"),h("Mirror"),
[Median CZ],[≤ 4,000],[6,290],[4,856],
[Median depth],[≤ 6,000],[8,270],[5,508],
[Pair recovery],[≥ 99%],[87.305%],[98.903%])
#cap[Table 1. Criteria fixed in repository commit 6a59cbae before the first run. Compilations use one reference pair. Simulations use 64 separate pairs. No hardware jobs were submitted.]

== Why these instances are easy classically
Work modulo $z^11+z^2+1$, and write $P(x)=x^(t+1)$ for $t=2^k$ and $k=1,…,5$. For any nonzero field element $h$, the linear map $x ↦ h x^t+h^t x$ has kernel $\{0,h\}$. Substitution $x=h u$ gives $u^t=u$, with only zero and one as solutions since $gcd(2^k-1,2^11-1)=1$.

Consequently $P(x) ⊕ E(x)$ has exactly paired preimages $x$ and $x ⊕ a$. But choosing $h=1024$ also makes $E(0) ⊕ E(h)$ unique in $a$ on the permitted low half. The second mask follows from $E(0)$. We verify the classical two-query result for every sampled pair. This excludes a claim of quantum query advantage on these instances.

== Where the 899 primary failures occurred
#let bar(day,n)=grid(columns:(21%,65%,14%),align:(left+horizon,left+horizon,right+horizon),text(size:10pt,font:"Arial",day),block(width:100%,fill:light,height:9pt)[#block(width:n/800*100%,fill:if n>100 {navy}else{teal},height:9pt)],text(size:10pt,font:"Arial",str(n)))
#bar("29 Nov",38)
#v(3pt)
#bar("6 Dec",50)
#v(3pt)
#bar("12 Dec",33)
#v(3pt)
#bar("13 Dec",778)
#cap[Figure 1. Mirror errors per 20,480 trials for each archived 2026 assignment channel. The axis runs from zero to 800 errors. Each channel is a fixed input to the simulation.]
#pagebreak()
= Why mirroring works
For each public table we expand every output bit in linear and quadratic terms. A term has a vector of output coefficients. A row operation on the accumulator changes both the current basis and the remaining coefficients. We choose a minimum-weight column and use one set bit as a pivot to clear its other positions. A single CX or CCX then writes that term.

The earlier Carry algorithm breaks ties by input-pair order and lowest pivot, then restores its basis at the end of each call. Mirror breaks ties by the smallest total remaining column weight, then by the same deterministic order. It also changes how the two walks connect. The comparison measures these changes together.

== Two calls with a shared interface
Let $B$ denote the invertible binary matrix of accumulated row operations. The forward walk at fixed $x$ acts as $A_x(w)=B(w ⊕ P(x))$. Reversing the gates gives $A_x^(-1)(w)=B^(-1) w ⊕ P(x)$. The second walk uses the translated input. The composite operation, including the final encoded mask, is
$ A_(x ⊕ a)(A_x^(-1)(w)) ⊕ B b = w ⊕ B(P(x) ⊕ E(x)). $
The restored input and the invertible output encoding preserve exactly the pairs that interfere. This requires control over both synthetic circuit implementations. A fixed external black box need not expose this interface.

== Phase averaging and assignment
After each logical CX or CCX, every participating wire receives an independent Z with probability $r$. Count the event locations at which paired paths have different bit values as $H(x)$. A fault at each such location contributes a relative minus sign. After averaging and tracing out the accumulator the 11-bit row has law
$ V=1/2048 sum_x (1-2r)^(H(x)), quad Pr(Y=y)=(1+V(-1)^(⟨a,y⟩))/2048. $
At the primary powers the mean accumulator contribution to $H$ falls from 470.625 to 309.609. Input-control counts are unchanged. We sample the corresponding mixture of uniform and even-parity rows, then apply independent bit assignment errors from four archived channels.

#card[*Model boundary.* Fixed assignment sites come from an earlier layout. The simulation omits routed gate noise, idling, leakage, correlated errors and faults within a decomposed logical gate. The rate $r$ is a sensitivity parameter. The routed CZ count is a separate resource estimate.]
#pagebreak()
= Recovery and the follow-up test
For a candidate $c$ the score is the empirical mean of $(-1)^(⟨c,y⟩)$ minus the product of $e_(1 i)-e_(0 i)$ over its set bits, where $e_(j i)$ is the assignment error given bit value $j$. This product is the expected parity sign under a uniform row. We select the highest score over 1 through 1023, breaking ties toward the smaller value. One extra exact output $E(0)$ gives the second estimate $E(0) ⊕ P(c)$. Both masks are graded.

#tab((1fr,1fr,1.1fr,1.1fr,1.5fr),h("Rate"),h("Rows"),h("Carry"),h("Mirror"),h("Mirror + filter"),
[0],[64],[99.948],[99.948],[99.967],
[0],[256],[100.000],[100.000],[100.000],
[0.0005],[64],[81.871],[94.023],[95.592],
[0.0005],[256],[99.957],[99.999],[99.999],
[0.001],[64],[20.890],[50.811],[58.066],
[0.001],[256],[87.305],[98.903],[99.196],
[0.002],[64],[0.986],[4.486],[6.665],
[0.002],[256],[6.437],[36.544],[43.118])
#cap[Table 2. Percent correct. Each cell uses 5 powers × 64 pairs × 4 dates × 64 repetitions. The first 64 draws are a prefix of 256. Common random numbers couple the arms. The last column was introduced after the primary analysis.]

The primary gain is 11.60 percentage points. A paired percentile bootstrap with 20,000 resamples over mask pairs gives a 95% interval of 10.36 to 12.88 points. The interval for Mirror recovery alone is 98.53–99.24%. Powers and dates stay fixed throughout resampling.

== Using the width of the second mask
The extra filter removes candidates requiring $E(0) ⊕ P(c) >= 1024$. This uses the stated prior and the already charged observation. Its first estimate is 99.196%. We fixed a replication plan in commit 38feb0a6 and repeated the comparison using 64 disjoint first masks and fresh random draws.

#tab((1.9fr,1.2fr,1.2fr,1.2fr),h("Replication"),h("Carry"),h("Mirror"),h("With filter"),
[Five primary powers],[87.994],[98.752],[99.111],
[Two extra powers],[82.898],[98.483],[98.901])
#cap[Table 3. Percent correct at 256 rows and rate 0.001. The last column is filtered Mirror. Its five-power bootstrap interval is 98.70–99.46%. The most adverse date gives 96.88%.]
#pagebreak()
= Routing, counterexamples and audit
Qiskit 2.6.3 routes the 22-qubit circuit over a 156-site Kingston coupling graph with RZ, SX, X and CZ. We use (877, 868) and five matched seeds per power. Neither the compiler setting nor the cost-selection budget is pooled across rows.

#tab((2.25fr,1fr,1fr,1fr),h("Circuit"),h("Level"),h("CZ"),h("Depth"),
[Carry],[1],[6,290],[8,270],
[Mirror],[1],[4,856],[5,508],
[Carry],[3],[5,342],[6,375],
[Mirror],[3],[4,441],[4,960],
[Relative phase],[3],[4,140],[4,357],
[Relative, best of 16],[3],[4,041],[4,280])
#cap[Table 4. Median costs across the five primary powers. The last row uses a separate 16-seed search for each power and takes the CZ-minimizing result, breaking ties by depth. Even this search misses 4,000 CZ.]

== A restricted relative-phase substitution
A four-CX block adds phase $(-i)^(u v)$ to CCX for input controls $u,v$. We check all eight computational columns against the matrix identity. Each quadratic term uses the same controls once in each call. The partners exchange the two sets of control values, so the product of phases is the same on both paths. The input marginal survives. The full unitary changes. This proof assumes logical faults occur only at block boundaries.

== Validation and generalization
We check each walk on every input, using zero and the accumulator basis vectors. For fixed input the maps are affine in the accumulator. Additional random initial contents and several mask pairs exercise the composite. Full statevectors check the seven Mirror instances. Nine further simulations at three powers include explicit Z insertions and check the relative-phase variant. An independent packed-path simulation samples 4,096 fault patterns on each of 12 cases. Its maximum absolute visibility discrepancy is 0.0266.

The extra powers 65 and 129 are the 64th and 128th powers of the outputs for exponents 33 and 17 respectively in this field. They test another representation of the same family. They supply no evidence of generalization to unrelated ciphers.

#card[*Review status.* Two independent Codex sessions reviewed supplied code and results. The first requested explicit pair scoring and direct fault tests. The second checked the restricted phase argument and the width filter. These are internal AI reviews. External peer review and experimental hardware validation remain open.]
