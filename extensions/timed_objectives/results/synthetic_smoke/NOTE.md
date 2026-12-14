Software smoke run on **synthetic** cells (`cells.synthetic()`, seed 7), reduced to 60 epochs and
1 restart, KNN input only. It checks that every arm runs end to end and that the readouts behave.
It is not evidence about real biology or about the slides. Command:

    python extensions/timed_objectives/benchmark.py --source synthetic --scenarios balanced half_cycle \
      --gene-sets clock screened --poolings knn --epochs 60 --restarts 1 --workers 4 --permutations 199

In `half_cycle`, five mice give only ten distinct ways to assign ZT0/ZT6 labels, so the smallest
attainable permutation p is about 0.1. Read the error and the concentration readouts there, not p.
