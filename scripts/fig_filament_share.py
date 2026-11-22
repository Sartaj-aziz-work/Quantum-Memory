"""Figure: filament share of |B| vs sensor stand-off (first estimate in the proposal).

Run:  python scripts/fig_filament_share.py
Output: figures/filament_share.png
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from qmem.fields.biot_savart import filament_share

standoffs = np.logspace(np.log10(5e-9), np.log10(2e-6), 40)
share = np.array([filament_share(standoff=d) for d in standoffs]) * 100

out = Path(__file__).resolve().parents[1] / "figures"
out.mkdir(exist_ok=True)
fig, ax = plt.subplots(figsize=(6, 4))
ax.loglog(standoffs * 1e9, share, lw=2.5)
for d in (10, 200, 1000):
    v = np.interp(np.log(d), np.log(standoffs * 1e9), share)
    ax.plot(d, v, "o")
    ax.annotate(f"{v:.2g}%", (d, v), xytext=(6, 6), textcoords="offset points")
ax.set_xlabel("sensor stand-off (nm)")
ax.set_ylabel("filament share of |B| (%)")
ax.set_title("I = 100 uA, 10 nm filament, 20 um leads")
fig.tight_layout()
fig.savefig(out / "filament_share.png", dpi=200)
print("saved", out / "filament_share.png")
