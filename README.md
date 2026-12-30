# Vacuum stress of a massless scalar field in weak gravitational waves

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
Gravitational waves disturb the vacuum of a quantum field, and the vacuum then carries a small energy density. Éanna Flanagan and Robert Wald needed this vacuum stress to second order in the waves in their paper of 1996 on averaged energy in semiclassical gravity ([gr-qc/9602052](https://arxiv.org/abs/gr-qc/9602052)). They called it "not explicitly known" and proposed a condition: its integral along light rays should never be negative.

## The results
1. **A closed formula.** For a free massless scalar field with curvature coupling ξ, in the incoming vacuum,

       T_ab = ħ/(11520 π²) { □⁻¹[ C·∂_a∂_b C − ∂_a C·∂_b C ] − (13/2 − 30ξ)(∂_a∂_b □⁻¹ − η_ab)(C·C) },

   where C is the linearised Weyl tensor of the waves and □⁻¹ the retarded inverse of the wave operator.
2. **Both signs along light rays.** If the polarisation of all waves is rotated by 45 degrees, the stress tensor changes its sign. So the integral along light rays of the background, averaged across the rays with any weight or not averaged, is positive for some waves and negative for others. In this sense the condition does not hold, and the restriction on incoming waves in the positivity result of Flanagan and Wald cannot simply be dropped.
3. **Zero total energy and momentum.** The vacuum stress does not change the mass that is seen from far away, at second order in the waves and first order in ħ.

## What this does not say
- Nothing is said about *achronal* light rays, for which Flanagan and Wald state their general definition. A light ray that is focused by the waves is not achronal. The achronal averaged energy condition of Graham and Olum and the theorem of Kontou and Olum are not touched.
- The effect is smaller than the energy of the waves themselves by the square of the Planck length over the wave length. No wormhole and no negative mass follows.
- All statements are perturbative: weak waves, second order, first order in ħ. Nothing is said about the stability of flat space.

## What was known
- The one-loop action to third order in the curvature: **Barvinsky, Gusev, Vilkovisky, Zhytnikov** ([0911.1168](https://arxiv.org/abs/0911.1168), written 1993). **Mirzabekian, Vilkovisky, Zhytnikov** ([hep-th/9510205](https://arxiv.org/abs/hep-th/9510205)) gave the form of this action that is suitable for incoming gravitational waves. In principle the formula above should be contained there; here it is calculated separately, and the two were not compared.
- **Mirzabekian** and **Vilkovisky** ([gr-qc/9803006](https://arxiv.org/abs/gr-qc/9803006)) stated in words that vacuum polarisation does not change the mass.
- One plane wave does not disturb the vacuum: **Deser** and **Gibbons**, 1975.

We make no claim of priority for the formula. The search for earlier work was limited; the paper says what was read.

## Program
`programs/checks.py` (Python 3.9 or newer, standard library only, a few seconds) checks the algebra with exact rational arithmetic: the tree amplitude for random waves, the loop integral in all components, conservation, the trace anomaly, the light-ray kernel and the sign. It contains controls that it has to reject. The passage from the loop to the tree amplitude, the superposition of waves and the decay estimates are not checked by a program.

    cd programs
    ./run_and_check.sh python3 checks.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have the rigour that is usual in one-loop perturbation theory. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
