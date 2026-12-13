#set document(title:"From phase-fault locations to finite-sample period decisions", keywords:("finite-sample bounds","period finding","reproducibility"))
#let navy=rgb("#15314b")
#let teal=rgb("#086b67")
#let gray=rgb("#486073")
#let light=rgb("#eaf4f3")
#set page(paper:"a4",margin:(x:23mm,top:24mm,bottom:24mm),
header:context [#set text(font:"Arial",size:9pt,fill:gray)
*R55*   /   EXPERIMENTAL NOTE #h(1fr) CIRCUIT STUDY   ·   13 DEC 2026
#v(-4pt)#line(length:100%,stroke:0.65pt+teal)],
footer:context [#line(length:100%,stroke:0.4pt+gray)
#set text(font:"Arial",size:9pt,fill:gray)
Research manuscript   /   Draft for review #h(1fr) #counter(page).display("1 / 1",both:true)])
#set text(font:"Libertinus Serif",size:11.5pt,lang:"en",fill:rgb("#1a2936"))
#set par(justify:true,leading:.79em,spacing:.82em)
#set heading(numbering:"1.")
#show heading.where(level:1): it=>block(above:15pt,below:8pt)[#text(font:"Arial",size:16pt,fill:navy,weight:"bold")[#counter(heading).display()   #it.body]]
#show heading.where(level:2): it=>block(above:12pt,below:6pt)[#text(font:"Arial",size:12.5pt,fill:teal,weight:"bold")[#it.body]]
#let card(body)=block(inset:11pt,width:100%,fill:light,stroke:(left:2pt+teal))[#set text(size:10.5pt);#body]
#let tab(widths,..args)=block(width:100%)[#set text(size:10pt,font:"Arial")
#table(columns:widths,fill:(x,y)=>if y==0 {navy} else if calc.odd(y){light},inset:(x:6pt,y:5pt),stroke:none,align:(x,y)=>if x==0 {left} else {right},..args)]
#let h(x)=text(fill:white,weight:"bold",x)
#let cap(x)=block(above:4pt,below:8pt)[#set text(size:9.6pt,fill:gray);#x]
#text(font:"Arial",size:22pt,weight:"bold",fill:navy)[#set par(justify:false);From phase-fault locations to finite-sample period decisions]
#v(5pt)
#card[*Abstract.* For reversible circuits with exact paired outputs we connect individual phase-fault locations to a distribution on measured rows. We bound the probability that a Walsh decoder selects the true period and test a product approximation. In the prespecified comparison, averaging over 24 calibration periods gave a mean absolute error of 4.47 percentage points, exceeding the 3.82 points of a depth regression. A later population forecast scored 2.38 points on six additional batches. Simpler approximations were equally competitive. All experiments were local simulations.]

= Does placement matter at fixed cost?
We consider the 11-bit educational permutations $P(x)=x^(2^k+1)$ in the binary field modulo $z^11+z^2+1$ for $k=1,…,5$. Each of six implementations evaluates $P(x) ⊕ P(x ⊕ a)$ up to an invertible output map. For nonzero $a$, its linear part has kernel $\{0,a\}$ because $u^(2^k)=u$ only for $u=0,1$. We use $1 <= a <= 1023$ and drop the top measured bit. The endpoint is one period decision using 128 rows.

== A controlled shift in the error budget
Each logical CX or CCX contributes one possible independent Pauli Z fault per participating wire after the gate. Let $N$ count locations. The expected number of faults is $0.001 N$ in each profile of the same circuit. Profile U spreads this evenly. I assigns 80% of the budget to input controls and O assigns 80% to accumulator wires. Within each group rates are equal. Each measured bit flips independently with probability 0.01.

#let bar(name,val,c)=grid(columns:(29%,55%,16%),align:(left+horizon,left+horizon,right+horizon),text(size:10pt,font:"Arial",name),block(width:100%,fill:light,height:11pt)[#block(width:val*1%,fill:c,height:11pt)],text(size:10pt,font:"Arial",str(val)+"%"))
#bar("U   Uniform",65.57,teal)
#v(4pt)
#bar("I    Input-heavy",58.06,navy)
#v(4pt)
#bar("O   Output-heavy",65.26,teal)
#cap[Figure 1. Observed mean success across 12 held-out circuits, 24 periods and 256 decisions per condition. Every bar starts at zero on a 0–100% scale. Cost alone is unchanged within a circuit.]

A distinction matters throughout. A prediction conditional on a specified test period evaluates a circuit diagnostic. A forecast for an unknown draw must average over an assumed distribution of periods.
#pagebreak()
= From a fault location to an observed row
Let $D$ be the number of retained bits and $a$ the nonzero period in that register. Each input path is deterministic between the Hadamard layers. Let $d_j(x)$ be one if the bit after operation at site $j$ differs between inputs $x$ and $x ⊕ a$, and zero otherwise. Work-register outputs coincide precisely on those pairs.

== Proposition 1. Visibility and sensitivity
With independent phase-flip probabilities $r_j$ and independent symmetric readout rates $e_i$, the row distribution is
$ V = bb(E)_x product_j (1-2r_j)^(d_j(x)), quad s= V product_(i:a_i=1) (1-2e_i), $
$ Pr(Y=y) = 2^(-D) (1+s(-1)^(⟨a,y⟩)). $
*Proof.* For a fault pattern $z$ the relative phase of the two paths is the sign of their binary parity $⟨z,d(x)⟩$. Its expectation factors over sites. Tracing out the work register removes cross terms for different outputs. Each input contributes a diagonal term and one surviving partner term. The final Hadamards turn the latter into the character at $a$. Symmetric readout multiplies its coefficient by the expected readout sign. Marginalizing a bit outside the support leaves the character unchanged.

Writing $R$ for the readout factor and taking all rates at most one half, the marginal loss in signal is
$ - (partial s)/(partial r_j) = 2 R bb(E)_x [d_j(x) product_(l != j) (1-2r_l)^(d_l(x))]. $
A location with identical path values has zero effect. Moving a small amount of probability between two sites changes the signal to first order by the difference of their sensitivities times the amount moved.

== Reusing path histories
In this family each prefix of pass two has accumulator state $L w ⊕ g(x)$ with a linear $L$ independent of the input. The paired difference is $L(w_1 ⊕ w_2) ⊕ g(x) ⊕ g(x ⊕ a)$. Exchanging the two second-pass inputs leaves this expression unchanged. This lets us store unshifted wire histories once and use Hamming distances between them. A nonlinear product of input and accumulator bits could invalidate this shortcut.

#card[*Scope.* The model excludes routed-gate noise, idling, leakage, amplitude error and general readout asymmetry. A correlated within-shot Z pattern requires its joint sign expectation. Dropping support bits, extra output collisions or shot correlations can invalidate subsequent steps.]
#pagebreak()
= Finite-sample envelope
The decoder maximizes the count of even parities over $2^D-1$ nonzero masks, favoring smaller integers on ties. For $n$ independent rows the true count $T$ is binomial with parameters $n$ and $(1+s)/2$. Condition first on the complete true parity sequence, with $t$ even positions.

== Proposition 2. Competitor pairs
Pair each wrong candidate $c$ with $c ⊕ a$. Its threshold for displacing the truth is $h(c)=t$ when $c<a$ and $t+1$ otherwise. The even counts of $c$ among the two types of positions are independent fair binomials $U$ and $W$ of sizes $t$ and $n-t$. Hence the probability of a displacement by pair $j$ is
$ q_j = Pr(U+W >= h(c) " or " U+n-t-W >= h(c ⊕ a)). $
Indeed, the two candidates agree on the first subset and disagree on the second. Two representatives from distinct pairs are linearly independent together with $a$ over the binary field. Their parities are consequently independent and fair conditional on the true sequence. The event probabilities depend only on $t$, so pairwise independence survives conditioning on $T=t$. Joint independence need not hold.

Let $Z$ count displacing pairs. Write $S=sum_j q_j$ and $J=(S^2-sum_j q_j^2)/2$. Then $bb(E)Z=S$ and $bb(E)Z^2=S+2J$. The union bound, two-term inclusion-exclusion and Cauchy–Schwarz applied to $Z$ and its positive indicator give
$ max(0,1-S) <= Pr(Z=0 | t) <= 1-max(max_j q_j,S-J,S^2/(S+2J)). $
Use zero for a zero denominator. Average each side over $T$. The product $product_j (1-q_j)$ provides a separate heuristic conditional estimate.

== Rank cap found after testing
Let $k=floor(log_2 a)$. The lowest $k$ sample columns are independent and uniform even after conditioning, since bit $k$ can absorb the parity constraint. Success requires full column rank there. Any nonzero null mask on those columns would be smaller and score $n$. The upper cap is therefore
$ R(n,k) = product_(j=0)^(k-1)(1-2^(j-n)) $
for $n>=k$, and zero otherwise. At $t=n$ this is exact. Any smaller mask with bit $k$ set can tie only if its XOR with $a$ gives a nonzero null mask on the lower columns. The empty product equals one.
#pagebreak()
= Testing on unseen period draws
Commit 545fe581 fixed the initial split. We use 18 circuits at powers 3, 5 and 9 and 24 distinct periods for calibration. Twelve circuits at powers 17 and 33 and 24 other periods form the primary test. The 36 test averages reuse those same periods. Each circuit uses 22 logical qubits. Cost regressions use archived median depth or CZ counts across five R54 compilations on a 156-site graph.

The reference simulator samples a uniform input, actual independent Z sites, the paired sign and then a uniform row with that parity, followed by assignment flips. It computes no predicted success or average visibility. It shares the paired-path model with the theory. We simulated 552,960 decisions across calibration and test. The primary outcome is mean absolute error in percentage points across test averages.

#tab((2.5fr,1fr,1fr,1fr,1fr),h("Predictor"),h("U"),h("I"),h("O"),h("All"),
[Depth regression],[1.86],[7.11],[2.50],[3.82],
[Mean path exposure],[3.09],[6.62],[3.07],[4.26],
[Single competitors],[3.31],[6.61],[3.39],[4.44],
[Paired product],[3.34],[6.64],[3.42],[4.47],
[Uniform rate assumption],[3.34],[10.84],[3.65],[5.94],
[CZ regression],[4.42],[11.60],[4.63],[6.89])
#cap[Table 1. Mechanistic forecasts average over calibration masks. The mean-exposure variant moves the average exponent outside the path sum. The single-competitor variant ignores within-pair dependence. Lower is better.]

The paired model overpredicted every initial test group. It identified the direction of the I versus O shift in 10 of 12 designs. A regression on CZ, depth and event count fitted separately by profile got 12 of 12, with overall error 5.37 points. The paired model’s error minus depth error has a descriptive 95% bootstrap interval of −3.17 to +2.48 points. We resampled mask clusters separately in both splits, refitted the regressions and kept circuits fixed.

== Why the assumed population matters
Calibration masks averaged 4.92 set bits versus 5.29 on the test set. As a diagnostic using the actual test masks, the paired model’s error on group means falls to 0.46 points. This information is unavailable in a blind forecast. A post hoc average over all 838 eligible periods, including the test periods without selecting them, gave 2.91 points. It was then frozen for replication.
#pagebreak()
= Replication and falsification
Commit f030bdd6 fixed forecasts and the follow-up protocol before drawing six disjoint groups of 24 additional periods. The 144 periods were drawn without replacement from the remaining 814. We reused the same circuits and three noise profiles. Each batch supplied 36 means. No coefficient was refitted.

#tab((2.55fr,1.05fr,1.05fr,1fr),h("Predictor"),h("Batch"),h("Pooled"),h("Wins"),
[Depth regression],[4.361],[3.492],[—],
[CZ regression],[5.670],[5.204],[2 / 6],
[Original paired model],[2.837],[2.187],[4 / 6],
[Population, paired],[2.378],[0.651],[6 / 6],
[Population, single],[2.377],[0.629],[6 / 6],
[Population, mean exposure],[2.382],[0.511],[6 / 6])
#cap[Table 2. Mean batch error and error after pooling all 144 periods, in percentage points. Wins count batches beating depth. The forecasts share the same model population. Batches do not represent independent hardware platforms.]

== A failed prediction
For four bits, $n=2$, $a=8$ and $s=1$, the product estimate is 13.35% and exact success is zero. The lowest three columns cannot have rank three. Across 565 small cases, exhaustive enumeration respected both original and refined bounds. The largest point error fell from 13.35 to 6.25 points after clipping and using the exact all-even case. At 128 rows the refinement has negligible effect on point predictions. The original conditional bounds span 6.70 points on average across test instances.

== Same count, different errors
In a five-qubit circuit computing $(x_0 ⊕ x_1,x_2)$, moving one Z site of probability 0.1 from just after the first write to after the second changes signal from 0.8 to 1. Two sites of marginal probability 0.1 give signal 0.64 independently and 1 when they always fire together. An extra collision yields total variation distance 0.5 from the assumed law. Asymmetric readout generates an additional parity component of 0.1.

We verified 1,440 output-pair conditions and ran eight 22-qubit statevectors on actual test designs for fixed error patterns. All output probabilities agreed within $10^(-12)$. These cases have visibility zero or one. They test selected trajectories, leaving the stochastic model and physical transfer open to further experiments.
#pagebreak()
= Research position and review
== What is established
#link("https://arxiv.org/abs/1910.00802")[May, Schlieper and Schwinger] relate noisy Simon measurements to learning parity with noise. #link("https://arxiv.org/abs/2604.27457")[Singkanipa, Kasatkin and Lidar] present a hardware-aware restricted variant of Simon’s problem. The present experiment asks a narrower question about finite-row decisions in a specified synthetic circuit family.

#link("https://arxiv.org/pdf/1503.08767#page=12")[Albash and Lidar] discuss Hamming-distance dependence of dephasing in a different physical regime. R54 already used the two-path interference expression at a uniform rate. The location-dependent product follows from independent signs. We do not claim priority for this observation.

#link("https://arxiv.org/abs/1912.12833")[Hao, Huang, Livshyts and Tikhomirov] analyze minimum distance of random linear codes through independent binomial comparisons. Their result does not justify exact independence of our conditional pair events. #link("https://arxiv.org/abs/1302.2183")[Haim, Kochman and Erez] show why ties matter in finite-blocklength bounds. Our rule fixes the smallest integer, so the rank cap depends on how the candidates are labeled.

#link("https://arxiv.org/abs/2006.00516")[Ramachandra and Natarajan] give sharp union bounds under pairwise independence. We also use a #link("https://doi.org/10.1016/S0012-365X(96)00107-0")[de Caen] lower bound for the probability of displacement. The accompanying theory note spells out these post hoc refinements.

== Candidate contribution
The contribution under review is the combination of a site-specific signal model, a tie-aware conditional pair envelope, an exact rank criterion for the all-even case and a reproducible stress test. The largest practical improvement in replication came from changing the assumed period distribution. The evidence provides no clear accuracy advantage for the pair product over the simpler approximations.

== Review status
Two separate AI sessions examined the mathematics and the experimental design. The second requested checks on the actual circuits and resampling that respects shared masks. We added those checks, retained the initial negative result and separated all population and rank refinements from the primary analysis. The code and source references are included for independent scrutiny.

#card[*Open question.* Does a location-sensitive forecast transfer to circuits outside this quadratic family under independently measured, correlated noise? No hardware execution, external peer review, publication or priority claim is reported here.]
