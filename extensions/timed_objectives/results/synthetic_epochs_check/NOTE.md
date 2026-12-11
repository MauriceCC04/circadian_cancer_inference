Training-length check on **synthetic** cells (`cells.synthetic()`, seed 7), `half_cycle`, clock genes,
KNN input, 3 restarts, 200 against 1,000 epochs. Not evidence about real data.

    python extensions/timed_objectives/benchmark.py --source synthetic --scenarios half_cycle \
      --gene-sets clock --poolings knn --epochs {200,1000} --workers 2 --permutations 9

| objective | R at 200 | R at 1,000 | error at 200 (h) | error at 1,000 (h) |
|---|---|---|---|---|
| cyclops_uniformity | 0.31 | 0.34 | 2.87 | 2.30 |
| cyclops_plain | 0.59 | 0.72 | 1.16 | 0.33 |
| cosine_l1 | 0.54 | 0.74 | 1.28 | 0.20 |
| distance_preserving | 0.76 | 0.78 | 0.29 | 0.27 |

True R is 0.72. The evaluation objective moved by about 1% between epochs 200 and 1,000, yet the
plain and cosine arms changed materially. A flat loss is therefore not a sufficient convergence
check here. 1,500 cells at batch 256 give 6 steps per epoch, so 200 epochs are 1,200 steps.

**Follow-up:** the full GSE145197 grid was re-run at 1,000 epochs
(`../droin_epochs1000_v1/RESULTS.md`). No real-data finding changed, so this synthetic warning
did not transfer to the larger real fits (1,600–4,000 steps at 200 epochs).
