"""Run the official DCPR code (NJAU-CDSIC/DCPR_V1.0, pinned commit) on pooled units.

Run in DCPR's own environment (TensorFlow/Keras 2.12, CosinorPy, umap-learn,
scikit-learn): see README. Nothing in DCPR's model or preprocessing is changed.
What this wrapper does around it:

- Input: the units from ``prepare_units.py`` (clock genes already removed from
  the gene universe), transposed to DCPR's genes x samples table.
- ``--seeds none`` is DCPR's all-gene mode (seed table None: PCA pre-order,
  cosinor screening, top 1,000 genes by q). ``--seeds atger`` passes rhythmic
  genes from an independent timed mouse liver series (Atger 2015; homologous
  species, matched tissue), clock genes excluded, as DCPR's seed table.
- Sample identity is tracked by passing unit indices where DCPR expects
  ``time_all``; DCPR only reorders that vector and never uses its values in
  preprocessing or training (checked at the pinned commit: ``temporal_ordering``
  and ``handle_complex_temporal_case`` receive but do not read it; the training
  callback only returns it).
- ``run.py``'s ``get_corrected_phase`` aligns predictions to the true times
  on all samples. It is NOT called. Raw predicted phases are saved and aligned
  later on training mice only (``score.py``).
- ``--epochs`` overrides DCPR's hard-coded 20,000 full-batch epochs (pilot only;
  must be a multiple of 1,000 because DCPR records predictions every 1,000).
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from units import HELD_OUT_CLOCK, RHYTHMIC_REFERENCE, load_units  # noqa: E402

DCPR_COMMIT = "d148b42456b5d3ba4bf802c8d5b90cbed7581324"


BROKEN = "    else:\n        times = None\n    else:\n        times = None\n"
FIXED = "    else:\n        times = None\n"


def load_preprocess(dcpr):
    """DCPR_codes/preprocess.py at the pinned commit does not parse: load_and_preprocess_data
    has a duplicated ``else: times = None`` (lines 567-570). That function is not used here.
    The duplicate is removed in memory; nothing else is changed."""
    import importlib.util
    import types
    src = (Path(dcpr) / "DCPR_codes/preprocess.py").read_text()
    if BROKEN in src:
        src = src.replace(BROKEN, FIXED, 1)
    import DCPR_codes  # package __init__
    mod = types.ModuleType("DCPR_codes.preprocess")
    mod.__file__ = str(Path(dcpr) / "DCPR_codes/preprocess.py")
    sys.modules["DCPR_codes.preprocess"] = mod
    exec(compile(src, mod.__file__, "exec"), mod.__dict__)
    return mod.read_and_preprocess


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--units", required=True)
    ap.add_argument("--dcpr", required=True, help="clone of NJAU-CDSIC/DCPR_V1.0 at the pinned commit")
    ap.add_argument("--seeds", choices=("none", "atger"), default="none")
    ap.add_argument("--n-seeds", type=int, default=300)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--epochs", type=int, default=20000)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.epochs % 1000:
        raise SystemExit("--epochs must be a multiple of 1000")
    os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")
    commit = os.popen(f"git -C '{a.dcpr}' rev-parse HEAD").read().strip()
    if commit != DCPR_COMMIT:
        print(f"WARNING: DCPR clone at {commit}, expected {DCPR_COMMIT}", file=sys.stderr)
    sys.path.insert(0, a.dcpr)
    import tensorflow as tf
    tf.random.set_seed(a.seed)
    np.random.seed(a.seed)
    if a.epochs != 20000:
        original_fit = tf.keras.Model.fit

        def fit(self, *args, **kw):
            kw["epochs"] = a.epochs
            return original_fit(self, *args, **kw)
        tf.keras.Model.fit = fit
    read_and_preprocess = load_preprocess(a.dcpr)
    from DCPR_codes.base import model_train_single

    u = load_units(a.units)
    x = u["x"]  # units x genes, log CP10k, clock genes already removed
    assert not set(map(str, u["genes"])) & set(HELD_OUT_CLOCK)
    n = len(x)
    table = pd.DataFrame(x.T, columns=[f"col_{i}" for i in range(1, n + 1)])
    table.insert(0, "symbol", u["genes"].astype(str))
    # Same column shuffle as DCPR's load_and_preprocess_data (np.random.seed(42) permutation).
    order = np.random.RandomState(42).permutation(n)
    shuffled = pd.DataFrame(np.column_stack((table["symbol"].to_numpy(), x.T[:, order])))
    shuffled.columns = ["symbol"] + [f"col_{i}" for i in range(1, n + 1)]
    unit_ids = order.astype(float)
    seed_table = None
    if a.seeds == "atger":
        ref = pd.read_csv(RHYTHMIC_REFERENCE, sep="\t")
        ref = ref[~ref.gene.isin(HELD_OUT_CLOCK) & ref.gene.isin(set(map(str, u["genes"])))]
        seed_table = pd.DataFrame({"human Symbol": ref.sort_values("partial_r2", ascending=False).gene.head(a.n_seeds)})
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    processed = read_and_preprocess(shuffled, unit_ids, seed_table, str(out))
    # Component readout: DCPR's own pre-order (PCA angle order placed on an evenly spaced
    # 24 h grid), before any network training. Its spacing is uniform by construction.
    pre_ids = np.asarray(processed[1]).astype(int).ravel()
    pre = np.full(n, np.nan)
    pre[pre_ids] = np.linspace(0, 2 * np.pi, len(pre_ids))
    pd.DataFrame(dict(unit=np.arange(n), mouse=u["unit_mouse"], phase_rad=pre)).to_csv(
        out / "phases_preorder.tsv", sep="\t", index=False)
    pred_hours, ids = model_train_single(processed, [[0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1]])
    ids = np.asarray(ids).astype(int).ravel()
    phase = np.full(n, np.nan)
    phase[ids] = (np.asarray(pred_hours, float).ravel()[:len(ids)] % 24) * np.pi / 12
    pd.DataFrame(dict(unit=np.arange(n), mouse=u["unit_mouse"], phase_rad=phase)).to_csv(out / "phases.tsv", sep="\t", index=False)
    json.dump(dict(method=f"dcpr_{a.seeds}", dcpr_commit=commit, seed=a.seed, epochs=a.epochs, units=a.units,
                   n_units=n, n_input_genes=int(x.shape[1]), n_model_genes=int(processed[0].shape[0]),
                   seed_genes=None if seed_table is None else int(len(seed_table)),
                   loss_parameters=[0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1], tensorflow=tf.__version__,
                   argv=sys.argv), open(out / "run_config.json", "w"), indent=1)


if __name__ == "__main__":
    main()
