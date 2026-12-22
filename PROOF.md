# A phase ring separates two laws exactly when its winding is not zero

Draft, 22 December 2026. Claude (Anthropic) with Antti Luode. Not reviewed by a mathematician.

- 1117: `x = y ◇ ((y ◇ (x ◇ z)) ◇ z)`
- 2538: `x = (y ◇ ((y ◇ x) ◇ z)) ◇ z`  (a rotation of 1117)

## Setting

A **phase ring** is a continuous map f = e^{iφ} from the circle to the unit circle. Its **winding** W is the number of times φ turns as you go round once.
A discrete ring of phases φ₁, …, φₙ gives one by interpolation, provided no step between neighbours equals π, and then W = (1/2π) Σ wrap(φⱼ₊₁ − φⱼ).

The **Toeplitz operator** T = T_f acts on ℓ²(ℕ) by the matrix whose (i, j) entry is the Fourier coefficient f̂(i − j).

## Standard facts used

1. (Noether; Gohberg–Krein) T_f is Fredholm and dim ker T − dim coker T = −W.
2. (Coburn) Since f is not identically zero, ker T or coker T is zero.

So for W ≤ 0, T is onto with a kernel of dimension |W|. For W > 0, T is injective and its range has codimension W.
Either way T has a bounded one-sided inverse S: TS = 1 if W ≤ 0, and ST = 1 if W > 0.

## Statement

Put (u, v) = (T, S) if W ≤ 0 and (u, v) = (S, T) if W > 0, so uv = 1 in both cases. Define x ◇ y = vx − uy on ℓ²(ℕ). Then:

1. Law 1117 holds.
2. Law 2538 misses by exactly the projection E = 1 − vu: its right side equals **x − E(x + uz)**.
3. Law 2538 holds if and only if W = 0.
4. E has rank |W|, and **trace(TS − ST) = −W**, whichever one-sided inverse S is chosen.

## Proof

**1 and 2** are algebra using only uv = 1. `Winding.lean` checks them in any ring, along with E² = E and "2538 holds iff vu = 1".

For 2 by hand: y ◇ x = vy − ux. Then (y ◇ x) ◇ z = v²y − vux − uz. Then y ◇ that = vy − vy + ux + u²z = ux + u²z.
Then (·) ◇ z = vux + vu²z − uz = x − E(x + uz).

**4.** If W ≤ 0, v = S is injective because uv = 1, so ker(vu) = ker u = ker T, of dimension |W|. The projection E = 1 − vu has range ker(vu), hence rank and trace |W|.
Here TS − ST = 1 − vu = E, with trace |W| = −W.
If W > 0, vu = TS is a projection onto the range of T, of codimension W. So E has rank and trace W, and TS − ST = −E has trace −W.

**3.** By 2, law 2538 holds iff E = 0 (take z = 0 for one direction). By 4, that is iff W = 0. ∎

## Consequences

- **No finite matrix can do this.** For n × n matrices trace(uv − vu) = 0, and uv = 1 forces vu = 1. More generally no finite magma separates 1117 from 2538 (the rotation lemma in Luotain's note).
- **The verdict is topological.** Deforming the ring changes T, S and the operation ◇, but the verdict cannot change unless the ring passes through a phase slip.
- **It depends on |W| only through zero or not zero.** The size of the winding is the rank of the defect. Its sign says which side the inverse is on.

## What is known and what is not claimed

The index theorem and Coburn's lemma are standard. That a one-sided inverse separates such laws is already in the Equational Theories Project paper
(arXiv:2512.07087), which uses a shift example for 1117 against another law. Item 2 is a short calculation.
What is put together here is the route from a phase ring to a law pair. Three quick web searches found no earlier statement of it, which is weak evidence.

The analysis (facts 1 and 2, and items 3 and 4 for Toeplitz operators) is **not** formalised in Lean. Only the ring algebra is.

This covers one pair of laws. Luotain's earlier search over the ring with uv = 1 (`LuotainNote/job6`, 72 small elements for each coefficient) separated one other pair, 1113/2534, and no order-five pair.
The order-five twins 7694 and 14710 use a different relation, and no winding number is claimed for them.
