# Kierre

*Finnish: a twist, one turn of a spiral.*

**A frozen ring of phases decides whether two laws of algebra agree. They agree exactly when the ring's winding number is zero.**

## The chain

1. Take a ring of phases, for example one frozen by the quench in [RajapintaFable](https://github.com/anttiluode/RajapintaFable).
2. Count how many times the phase turns as you go round. That is the winding W.
3. Let the ring act on an infinite list of rooms (its Toeplitz operator T). If W is not zero, |W| rooms are left empty or lost.
4. T has a one-sided inverse S. Name the two so that uv = 1, and define a new operation x ◇ y = vx − uy.
5. Test two laws from [Luotain](https://github.com/anttiluode/Luotain):
   - 1117: `x = y ◇ ((y ◇ (x ◇ z)) ◇ z)`
   - 2538: `x = (y ◇ ((y ◇ x) ◇ z)) ◇ z`

Law 1117 always holds. Law 2538 misses by exactly (1 − vu)(x + uz), and **trace(TS − ST) = −W**.
No finite table can tell these two laws apart. See [PROOF.md](PROOF.md).

## Results

`ring.py` tests 19 rings: 7 smooth random ones with W from −3 to 3, and 12 frozen by Rajapinta's quench, stopped while still uneven (2.8 to 10.6 radians of ripple). Nobody chose the winding of those 12.

| rings | winding | trace(TS − ST) | error in 1117 | error in 2538 |
|---|---|---|---|---|
| 4 (1 smooth, 3 quenched) | 0 | 0.0000 | below 10⁻¹³ | below 10⁻¹³ |
| 15 (6 smooth, 9 quenched) | ±1, ±2, ±3 | −W to four decimals | below 10⁻¹³ | 0.5 to 3.3 |

All 19 behave as the proof says. The operators are infinite, so the program computes a 1400 × 1400 corner and reads a 300 × 300 part of it, away from the cut.

## The companion measurement: two eyes

`two_eyes.py` asks whether instruments that share no table see the same geometry of laws. Eye A is all 3,340 tables of size 2 and 3. Eye B is 3,996 linear rules mod 5, 7, 11 and 13.

| | |
|---|---:|
| law families both eyes can see | 1,378 |
| correlation of their similarity maps | **0.605** |
| largest value after shuffling laws of similar strength (200 shuffles) | 0.151 |
| the same after removing simple syntax and strength (shuffled maximum) | 0.443 (0.071) |
| "A may imply B" is right: eye A, eye B, both agree, base rate | 37%, 10%, **65%**, 1.3% |

Different finite eyes largely agree on the shape of the space. Yet all finite eyes together call 1117 and 2538 the same law, and a wound ring shows they are not.

## Limits

- The index theorem and Coburn's lemma are standard, and the use of a shift to separate such laws is in the [Equational Theories Project paper](https://arxiv.org/abs/2512.07087). The ring-to-law route may be known too; the search was three quick web queries.
- `Winding.lean` checks the ring algebra (no `sorry`, no Mathlib). The step from winding number to operator is proved on paper only.
- It concerns one pair of laws. Nothing is claimed for Luotain's order-five twins.
- This is mathematics about a ring of phases. It does not show anything about physical time, brains or language models.
- The two-eyes agreement is a correlation over laws that share one known implication map. It illustrates the Platonic Representation Hypothesis in a setting with a known answer; it does not test it for neural networks.
- Not reviewed by a mathematician.

## Run

```
pip install -r requirements.txt
python ring.py
python two_eyes.py ../Luotain
lean Winding.lean
```

`ring.py` needs only numpy and exits with an error if any ring disobeys the proof. `two_eyes.py` needs a checkout of Luotain, including its `note` folder. The Lean file was checked with Lean 4.30.0.
Outputs are in `results/`.

## Licence

[MIT](LICENSE), © 2026 Antti Luode.

*Antti Luode, with Claude (Anthropic), 22 December 2026. The code, the proof and this text were written with Claude.*
