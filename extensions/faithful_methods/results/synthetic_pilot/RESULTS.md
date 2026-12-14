# Synthetic pilot (code check, not evidence about liver)

Data: `cells.synthetic(n_rhythmic=300)`, 10 simulated mice, 300 cells each, 6 disjoint 50-cell pools per
mouse. Seeds 0 and 1, 199 permutations, default epochs (CYCLOPS 200, PENN 20/layer + 300). DCPR not
run here (needs TensorFlow 2.12); its preprocessing and unit-id mapping were checked separately and
its pre-order put the simulated units in the correct cyclic order. Command:

```bash
python extensions/faithful_methods/compare.py prepare --source synthetic --out extensions/faithful_methods/results/synthetic_pilot
python extensions/faithful_methods/compare.py run --units-dir extensions/faithful_methods/results/synthetic_pilot --seeds 0 1 --permutations 199 --tag pilot --out extensions/faithful_methods/results/synthetic_pilot
```

| scenario | method | LOMO error (h) | inferred R | ZT0–ZT6 gap (h) | clock peak error (h) |
|---|---|---|---|---|---|
| balanced | pca_angle | 0.22 | 0.01 | – | 0.75 |
| balanced | cyclops_repro | 0.56 | 0.03 | – | 0.81 |
| balanced | penn2024 | **8.38** | **0.96** | – | 1.95 |
| balanced | penn2024_centered | 0.71 | 0.01 | – | 0.89 |
| half_cycle (true R 0.72, gap 6) | pca_angle | 3.61 | 0.20 | 12.0 | 1.29 |
| half_cycle | cyclops_repro | 3.79 | 0.19 | 11.8 | 1.85 |
| half_cycle | penn2024 | 2.83 | 0.93 | 2.4 | 1.84 |
| half_cycle | penn2024_centered | 3.74 | 0.20 | 11.9 | 1.51 |

Full table: `summary.tsv`.

What this shows about the code:

- PENN as published collapses (R ≈ 0.95 whatever the truth), as diagnosed in the README. Its
  `half_cycle` R and gap look closer to the truth only because it collapses everywhere.
- Centring the code fixes the collapse in `balanced`, but in `half_cycle` it spreads the two times
  to 12 h like every other method. Centring is itself a pressure towards a symmetric spread.
- No method reads bunched times correctly from untimed data here, matching the earlier finding;
  only the reference-anchored method in `timed_objectives` did.
- The synthetic clock is strong and clean, so PCA wins; liver will be harder.
