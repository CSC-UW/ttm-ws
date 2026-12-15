"""Accepted spikes per unit under each bank, and where the spikes of each added unit go under the other banks.
Spikes are compared at their trough: frame plus the offset of the unit's template minimum from ``nbefore`` (30)."""
import os, sys, pathlib, numpy as np, pandas as pd
BANKS = os.environ.get("BANKS", "ABC")
cmp = pathlib.Path(sys.argv[1]); nwin = int(sys.argv[2]); w0 = int(sys.argv[3]) if len(sys.argv) > 3 else 0
groups_bad = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else list(range(16))
acc = {}
for t in BANKS:
    fr, un, rs = [], [], []
    for w in range(w0, w0 + nwin):
        z = np.load(cmp / f"carry_{t}" / f"spikes_w{w:02d}.npz")
        fr.append(z["frame"]); un.append(z["unit"]); rs.append(z["reason"])
    fr, un, rs = map(np.concatenate, (fr, un, rs))
    acc[t] = (fr[rs == 0], un[rs == 0], fr, un, rs)
bank = {t: np.load(cmp / f"carry_{t}" / f"bankin_w{w0:02d}.npz") for t in BANKS}
grp = {t: dict(zip(bank[t]["ids"].tolist(), bank[t]["group"].tolist())) for t in BANKS}
off = {t: dict(zip(bank[t]["ids"].tolist(), (bank[t]["T"].min(axis=2).argmin(axis=1) - 30).tolist())) for t in BANKS}
print("template trough minus nbefore, samples (min, max):", {t: (min(off[t].values()), max(off[t].values())) for t in BANKS})
for t in BANKS:
    f, u = acc[t][0], acc[t][1]
    acc[t] = (f + np.array([off[t][x] for x in u], dtype=np.int64),) + acc[t][1:]
rows = []
for t in BANKS:
    f, u, F, U, R = acc[t]
    g = np.array([grp[t][x] for x in U])
    for gg in groups_bad:
        m = g == gg
        rows.append(dict(bank=t, group=gg, units=sum(1 for x, y in grp[t].items() if y == gg),
                         accepted=int((R[m] == 0).sum()), fits=int(m.sum()), refractory=int((R[m] == 3).sum()),
                         shape=int((R[m] == 2).sum()), floor=int((R[m] == 1).sum())))
print(pd.DataFrame(rows).pivot(index="group", columns="bank", values=["units", "accepted", "refractory"]).to_string())
def where(fa, t, g, tol=9):
    f, u = acc[t][0], acc[t][1]
    keep = np.array([grp[t][x] == g for x in u]); f, u = f[keep], u[keep]
    o = np.argsort(f); f, u = f[o], u[o]
    i = np.clip(np.searchsorted(f, fa), 1, len(f) - 1)
    j = np.where(np.abs(f[i - 1] - fa) <= np.abs(f[i] - fa), i - 1, i)
    hit = np.abs(f[j] - fa) <= tol
    s = pd.Series(np.where(hit, u[j], -1)).value_counts()
    return {int(k) if k >= 0 else "none": int(v) for k, v in s.head(4).items()}
for t in BANKS:
    ids = [x for x in bank[t]["ids"].tolist() if x >= 2000]
    print(f"\nbank {t}: accepted spikes of added units over {nwin} windows, and where they go under the other banks")
    f, u = acc[t][0], acc[t][1]
    for x in [i for i in ids if grp[t][i] in groups_bad]:
        fa = f[u == x]
        if fa.size == 0:
            print(f"  {x} (group {grp[t][x]}): 0"); continue
        others = {o: where(fa, o, grp[t][x]) for o in BANKS if o != t}
        print(f"  {x} (group {grp[t][x]}): {fa.size}; " + "; ".join(f"{o}: {v}" for o, v in others.items()))

for gg in (sys.argv[5].split(",") if len(sys.argv) > 5 else []):
    gg = int(gg)
    print(f"\ngroup {gg}: accepted / refractory rejects per unit")
    for t in BANKS:
        F, U, R = acc[t][2], acc[t][3], acc[t][4]
        us = sorted(x for x, y in grp[t].items() if y == gg)
        print(f"  {t}: " + ", ".join(f"{x}: {int(((U == x) & (R == 0)).sum())}/{int(((U == x) & (R == 3)).sum())}" for x in us))
