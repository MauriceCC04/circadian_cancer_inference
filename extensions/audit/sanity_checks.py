import sys; sys.path.insert(0, "/home/claude/repo/extensions/timed_objectives")
import numpy as np, pandas as pd
import cells, anchored, benchmark
rng = np.random.default_rng(0)
hours = np.array([0,0,0,6,6,12,12,12,18,18], float)

# B. collapsed model (all mice same angle) under LOMO registration
axes = np.zeros((10,10))
pred = benchmark.register(axes, hours[None,:])
print("B collapsed-model LOMO MAE (h):", np.abs((pred-hours+12)%24-12).mean().round(2))
# random angles: chance
m=[]
for _ in range(2000):
    a=rng.uniform(0,2*np.pi,10); ax=np.tile(a,(10,1))
    p=benchmark.register(ax,hours[None,:]); m.append(np.abs((p-hours+12)%24-12).mean())
print("B random-angle LOMO MAE median (h):", np.median(m).round(2))
# two-cluster warp: {ZT18,ZT0}->one angle, {ZT6,ZT12}-> opposite
two = np.where(np.isin(hours,[18,0]), 0.0, np.pi)
p=benchmark.register(np.tile(two,(10,1)),hours[None,:]); print("B two-cluster warp MAE (h):", np.abs((p-hours+12)%24-12).mean().round(2))
# perfect but with true mouse-level jitter sigma, perfect phase readout
for sd in (0.5,1,1.5,2):
    e=[]
    for _ in range(2000):
        true=hours+rng.normal(0,sd,10); ang=true*np.pi/12
        p=benchmark.register(np.tile(ang,(10,1)),hours[None,:]); e.append(np.abs((p-hours+12)%24-12).mean())
    print(f"B perfect readout of mouse with true-time SD {sd} h -> LOMO MAE {np.mean(e):.2f} h")

# C. known-answer through the real anchored pipeline on synthetic cells (true labels vs shuffled vs wrong sign convention)
data = cells.synthetic(seed=3)
ref = anchored.synthetic_reference()
s,_ = anchored.run_arm(data, ref, "balanced", "pseudobulk", "anchored", permutations=199)
print("C anchored synthetic, correct labels: MAE", round(s["abs_mae_hours"],2), "p", s["permutation_p"])
bad = ref.copy(); bad[["a_ln","b_ln"]] = ref[["b_ln","a_ln"]].to_numpy()  # a<->b swap = reflect about ZT3
s2,_ = anchored.run_arm(data, bad, "balanced", "pseudobulk", "anchored", permutations=0)
print("C anchored synthetic, a/b swapped (sign-convention bug): MAE", round(s2["abs_mae_hours"],2))
sh = data.mice.copy(); sh["zt"] = rng.permutation(sh.zt.to_numpy()); d2 = cells.TimedCells(data.counts, data.depth, data.genes, data.mouse, sh, "shuf")
s3,_ = anchored.run_arm(d2, ref, "balanced", "pseudobulk", "anchored", permutations=0)
print("C anchored synthetic, shuffled ZT labels: MAE", round(s3["abs_mae_hours"],2))
# clock gene peak order from the Atger reference
r = pd.read_csv("/home/claude/repo/extensions/timed_objectives/atger_clock_reference.tsv", sep="\t")
print("D Atger peak order:", " < ".join(f"{g}({p:.1f})" for g,p in r[r.partial_r2>=0.5].sort_values("peak_zt")[["gene","peak_zt"]].values))

# E. benchmark arm on synthetic: correct vs shuffled labels (full pipeline: features, pooling, fit, register, null)
s4,_ = benchmark.run_arm(("balanced","clock","random","cyclops_uniformity",1), data, k=20, permutations=199, fit_overrides=dict(epochs=40, restarts=1))
d3 = cells.TimedCells(data.counts, data.depth, data.genes, data.mouse, sh, "shuf")
s5,_ = benchmark.run_arm(("balanced","clock","random","cyclops_uniformity",1), d3, k=20, permutations=199, fit_overrides=dict(epochs=40, restarts=1))
print("E CYCLOPS pipeline synthetic: true labels MAE", round(s4["lomo_mae_hours"],2), "p", s4["permutation_p"], "| shuffled labels MAE", round(s5["lomo_mae_hours"],2), "p", s5["permutation_p"], "null", round(s5["null_median_mae_hours"],2))
