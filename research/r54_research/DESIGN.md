# R54 · Matched logical phase and routing experiment

Local study of 11-bit synthetic finite-field permutations. No online execution. Recreate the R53 Carry baseline for exponents 3, 5, 9, 17, 33. Reserve exponents 65 and 129 as additional held-out powers, report separately. Select 64 new first masks without replacement, excluding R53 first masks and the routing fixture 877, then sample 64 second masks with replacement. NumPy seed 54001. Keep the 10+10 bit width assumption and R53 classical two-query control.

For the new arm use a deterministic low-weight output basis walk A implementing (x,w) → (x,B(w+P(x))). Use its inverse for the first call and its forward direction for the second, with the second mask encoded in basis B. This changes the internal interface and requires joint control of the synthetic oracles. Test the composite map on arbitrary initial accumulators. No simplification based on hidden masks. Compare against the original Carry with identical routing seeds and optimizer at level 1. Report level 3 separately. Use (877,868) only for routing and ideal simulation at 22 logical qubits on a 156-site coupling graph.

Primary endpoints on the five R53 powers
- At most 4,000 median routed CZ and 6,000 median circuit depth over 25 power/seed combinations.
- At least 99% pooled correct mask pairs at 256 rows, independent Z rate 0.001 after each participating CX/CCX wire use, four fixed archived assignment channels. Include one additional exact output query. Report per-date values and a paired 95% bootstrap over first-mask clusters. Do not treat this as hardware certification.
- Report mean path differences on accumulator wires, including adverse cases. Stress at 0.002, include 0 and 0.0005. Also report 64 rows. Use 64 matched repetitions per power/key/channel, nested sample sizes and shared uniforms. Seed 54002, bootstrap 54003. No filtering failed instances.
- Retain R53 centered Walsh score on observed rows. Keep candidate masks independent of the test set. Physical gate cost, logical faults and fixed assignment channels are separate. No claim of cryptographic advantage.

If any target fails, record it. Any additional experiment is exploratory and will not replace the primary endpoint.
