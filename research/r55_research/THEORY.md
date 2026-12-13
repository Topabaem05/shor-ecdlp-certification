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

## 4. Rank refinement prompted by a failed approximation

This lemma is post hoc. Write k=floor(log₂ a) and L for the subspace of masks supported strictly below bit k. Each nonzero mask in L is smaller than a. A necessary condition for success is that the n rows restricted to these k columns have rank k. Otherwise a smaller nonzero candidate has n even parities. Conditional on any true parity sequence these columns are independent uniform bits, because bit k can always satisfy the parity constraint. Hence the conditional success probability is at most

    R(n,k) = product_{j=0}^{k−1} (1−2^(j−n)) if n≥k and zero otherwise.

This follows by exposing the k independent columns successively. If T=n, rank k also suffices. Every smaller nonzero mask outside L has bit k set and its XOR with a is nonzero in L, so it cannot tie when a is all even and L has full rank. For k=0 the product is one. Thus at t=n the exact conditional answer is R(n,k). Intersect the previous upper bound with R for other t and use equality at t=n. A point estimate may be clipped into this interval. This does not imply that the clipped estimate is generally exact. Keep the originally evaluated product prediction unchanged in the main report. At n=128, D=10, the rank cap differs from one by at most 511/2^128.

## 5. Additional checks and fast computation

For pair events E_j choose a most probable event E_* of mass q*. The union is contained in E_* and all differences E_j minus E_*. Pairwise independence gives a success lower bound 1−S+q*(S−q*). Conversely write the union indicator as the sum of 1_{E_j}/Z with zero on Z=0. Conditional Jensen applied to 1/Z on E_j yields a failure lower bound Σ q_j/(1+S−q_j). These are standard star-tree and de Caen type inequalities. The reported refinement intersects these bounds with the original ones and the rank cap.

For this particular reversible family each prefix of the second pass is affine in its initial accumulator. Its accumulator is Lw ⊕ g(x) for an input-independent linear L. The difference on two paired paths is L(w₁ ⊕ w₂) ⊕ g(x) ⊕ g(x⊕a), unchanged when the two second-pass inputs are exchanged without exchanging the initial accumulators. Thus for the second pass only, the difference can be computed by comparing traces of two *untranslated* runs. The input controls also have unchanged differences. Pack the accumulator trace bits per input once, and use the Hamming distance between two signatures for each a. This acceleration requires the absence of nonlinear input-accumulator products. It does not mean the physical circuit can omit translation.
