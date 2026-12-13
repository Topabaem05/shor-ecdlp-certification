"""Exhaustive finite checks and falsifications of stronger statements."""

import json
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector
from scipy.stats import binom

from predict import curves, forecast
from refined import refine


def exhaustive():
    worst = dict(gap=-1.0)
    refined_gap = 0.0
    cases = 0
    bad_joint = 0
    max_cond = 0
    for d, limit in [(2, 6), (3, 5), (4, 4)]:
        m = 2**d
        val = np.arange(m)
        even = ((np.bitwise_count(val[:, None] & val) % 2) == 0).astype(np.int16)
        for n in range(1, limit + 1):
            sequences = np.arange(m**n)
            scores = np.zeros((len(sequences), m), np.int16)
            for i in range(n):
                scores += even[(sequences >> (d * i)) & (m - 1)]
            winners = 1 + np.argmax(scores[:, 1:], axis=1)
            for a in range(1, m):
                t = scores[:, a]
                count = np.bincount(t, minlength=n + 1)
                exact = np.bincount(t[winners == a], minlength=n + 1) / count
                lo, approx, hi, single = curves(d, n, a)
                assert np.all((lo - 1e-11 <= exact) & (exact <= hi + 1e-11))
                low2, mid2, high2 = refine(d, n, a)
                assert np.all((low2 - 1e-11 <= exact) & (exact <= high2 + 1e-11))
                assert abs(low2[-1] - exact[-1]) < 1e-11
                max_cond = max(max_cond, float(abs(exact - approx).max()))
                if d == 2:
                    assert np.max(abs(exact - approx)) < 1e-11
                if d == 3 and n == 1 and a == 1:
                    # Conditional on the one true parity being odd, c=2,4,6
                    # have fair pairwise independent parity but XOR to zero.
                    parity = 1 - scores[t == 0][:, [2, 4, 6]]
                    assert np.all(parity.mean(0) == 0.5) and np.all(
                        parity.sum(1) % 2 == 0
                    )
                    bad_joint = 1
                for s in (0.0, 0.25, 0.5, 0.75, 1.0):
                    mass = binom.pmf(np.arange(n + 1), n, (1 + s) / 2)
                    true = float(exact @ mass)
                    l, est, h, _ = forecast(s, a, d, n)
                    assert l - 1e-11 <= true <= h + 1e-11
                    if abs(est - true) > worst["gap"]:
                        worst = dict(
                            d=d,
                            n=n,
                            a=a,
                            signal=s,
                            exact=true,
                            product=float(est),
                            lower=float(l),
                            upper=float(h),
                            gap=float(abs(est - true)),
                        )
                    refined_gap = max(refined_gap, float(abs(mid2 @ mass - true)))
                    cases += 1
    assert bad_joint and worst["gap"] > 0.001
    return dict(
        comparisons=cases,
        refined_gap=refined_gap,
        largest_gap=worst,
        max_conditional_gap=max_cond,
    )


def circuit(z1, z2, extra=False):
    # a=011. Working output (x0 xor x1, x2) or, in the counterexample,
    # (x0 xor x1, 0). The two Z sites have different sensitivity.
    q = QuantumCircuit(5)
    q.h([0, 1, 2])
    q.cx(0, 3)
    if z1:
        q.z(3)
    if z2:
        q.z(0)
    q.cx(1, 3)
    if not extra:
        q.cx(2, 4)
    q.h([0, 1, 2])
    return Statevector.from_instruction(q).probabilities([0, 1, 2])


def counterexamples():
    sign = (-1.0) ** np.bitwise_count(np.arange(8) & 3)
    patterns = np.array([circuit(i, j) for i in range(2) for j in range(2)])
    obs = patterns @ sign
    assert np.allclose(obs, [1, -1, -1, 1])
    joint = np.array([0.9, 0.0, 0.0, 0.1]) @ patterns
    iid = np.array([0.81, 0.09, 0.09, 0.01]) @ patterns
    assert np.allclose(joint, (1 + sign) / 8) and np.allclose(
        iid, (1 + 0.64 * sign) / 8
    )
    # Same Z on the very same accumulator after the second write is inert.
    q = QuantumCircuit(5)
    q.h([0, 1, 2])
    q.cx(0, 3)
    q.cx(1, 3)
    q.z(3)
    q.cx(2, 4)
    q.h([0, 1, 2])
    late = Statevector.from_instruction(q).probabilities([0, 1, 2])
    assert np.allclose(late, patterns[0])
    a = 0.9 * patterns[0] + 0.1 * patterns[2]
    b = 0.9 * patterns[0] + 0.1 * late
    assert np.isclose(a @ sign, 0.8) and np.isclose(b @ sign, 1)
    extra = circuit(0, 0, True)
    tv = float(abs(extra - (1 + sign) / 8).sum() / 2)
    assert np.isclose(tv, 0.5)
    # Asymmetric flips generate an extra Walsh component on bit two.
    assert np.isclose(patterns[0] @ ((-1.0) ** (np.arange(8) >> 2)), 0)
    observed = patterns[0].copy()
    observed[:4] = 0.9 * patterns[0, :4] + 0.2 * patterns[0, 4:]
    observed[4:] = 0.1 * patterns[0, :4] + 0.8 * patterns[0, 4:]
    bias = float(observed @ ((-1.0) ** (np.arange(8) >> 2)))
    assert np.isclose(bias, 0.1)
    return dict(
        early_late_signal=[float(a @ sign), float(b @ sign)],
        independent_shared=[float(iid @ sign), float(joint @ sign)],
        extra_collision_TV=tv,
        asymmetric_spurious_parity=bias,
    )


if __name__ == "__main__":
    out = dict(exhaustive=exhaustive(), statevector=counterexamples())
    Path("out/checks.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)
