# R55 · Predicting a finite-sample Walsh decision from fault locations

Let a nonzero binary period a index an exact two-to-one input pairing. A reversible classical network, with Hadamards only at its input and output on the query register, is followed by discarding the work register. At every specified wire after a logical gate, write d_j(x) for the XOR of that wire on the paths from x and x⊕a. Independent Z events have probabilities r_j. Independent symmetric readout flips have probabilities e_i. Different shots are independent.

## 1. Path sensitivity

For each path pair the relative sign due to error pattern Z is (−1) raised to the binary inner product of Z and d(x). Distinct outputs are orthogonal, so only the diagonal and one partner per input survive the partial trace. Character orthogonality for the final Hadamards then gives the following row law on D measured bits, also valid after dropping bits outside the support of a.

    V = mean_x product_j (1−2 r_j) ^ d_j(x)
    s = V product_{i in support(a)} (1−2 e_i)
    Pr(Y=y) = 2^(−D) [1 + s (−1)^<a,y>].

Readout acts by convolution, multiplying precisely the remaining nonconstant character by its expected sign. With correlated Z events within a shot the product in V must be replaced by the joint sign expectation. This expression does not cover amplitude errors, arbitrary extra collisions, or measurement bias. Under symmetric readout and positive s the designated parity has positive expected score. The decoder is fixed even if s differs between masks. No optimality is claimed.

For r_j below one half, the nonnegative marginal loss −∂s/∂r_j equals twice the readout factor times the average of d_j(x) times the product over all other event factors, assuming e_i≤1/2. Thus the cost of moving a small probability mass from one site to another is the difference of their marginal losses to first order. A site whose paired values always agree is insensitive in this model. Uniform fault rates do not make the sites equally important.

## 2. Finite-shot success envelope

For n rows let T count rows having even a-parity. It is binomial with parameters n and (1+s)/2. The decoder maximizes the number of even rows over all nonzero masks and selects the smallest integer on ties. Conditional on T=t, partition the wrong masks into unordered pairs {c,c⊕a}. Define h(c)=t if c<a, and t+1 otherwise. It is the minimum count with which c displaces a.

Conditional on the full a-parity sequence, a representative c outside span(a) has uniform parity, independently per row. Among the t even rows let U count even c-parities. Among the other n−t rows let W count even c-parities. These counts are independent fair binomials with sizes t and n−t. The two competitors score U+W and U+n−t−W. For pair j define

    q_j(t) = Pr[U+W ≥ h(c) or U+n−t−W ≥ h(c⊕a)].

For two different pairs the representatives and a are linearly independent over the binary field. Their two sequences are independent given the a-parity sequence. The event probabilities depend only on t, so pair events remain pairwise independent conditional on T=t. Three pairs need not be jointly independent because the third representative can be the XOR of the first two.

Let S=Σ q_j, J=(S²−Σ q_j²)/2. For the number Z of displacing pairs, E Z=S and E Z²=S+2J. A union bound, the two-term Bonferroni bound, and Cauchy–Schwarz applied to Z and its nonzero indicator yield

    max(0,1−S) ≤ Pr(success | t) ≤ 1−max(max_j q_j, S−J, S²/(S+2J)).

Use zero for the ratio if S=0. Average each side over T. These are probability bounds in the specified model, not sampling intervals. For a fast point estimate use the weighted mean of product_j(1−q_j). The product is a heuristic for D≥4, without a presumption of joint independence. For D=2 there is just one pair. D≥2 throughout.

## 3. What can be predicted

The conditional expression needs the period and path sensitivities of a specified benchmark instance. A separate design-level prediction averages this quantity across the 24 calibration masks without using the 24 test masks or their measured outcomes. Its bounds describe the calibration mixture only. Transferring this value to a different group of masks introduces a distribution error not covered by the conditional bounds. The 128-row decision is one period estimate in a fixed educational circuit, distinct from full key recovery or an experimental processor fidelity.

The trace proof assumes that Z does not change a computational trajectory and that final work outputs collide exactly on the specified pairs. The sign of the derivative uses all rates in [0,1/2]. A transfer of error probability is local and must keep both rates in this domain.
