"""Finite sizes with signs certified by rational comparisons and Arb."""

import json
import matplotlib.pyplot as plt
import numpy as np
from verify import constants, check

with open("levels.json") as f:
    y = np.array(list(map(float, check(json.load(f), constants()))))
x = np.arange(1, len(y) + 1)
a, b, c, d = "#16304a", "#00685e", "#bd4c28", "#dfebef"
fig, ax = plt.subplots(1, 2, figsize=(10.2, 3.3), dpi=180)
for p in ax:
    p.spines[:].set_visible(False)
    p.tick_params(length=0, labelcolor=a, labelsize=9, pad=6)
    p.grid(axis="y", color=d)
    p.set_axisbelow(True)
    p.set_xlabel("Cells before adding one", color=a, fontsize=10, labelpad=5)
ax[0].axhline(0, color=a, lw=1.1)
ax[0].scatter(x, x * y, c=np.where(y > 0, b, "#879bb0"), s=8)
ax[0].annotate(
    "219",
    xy=(219, 219 * y[218]),
    xytext=(245, 0.42),
    color=b,
    fontsize=9,
    arrowprops=dict(arrowstyle="->", color=b),
)
ax[1].step(x, np.maximum(y, 0).cumsum(), where="post", color=b, lw=1.8)
ax[0].set_title(
    "A    Scaled marginal excess  nDₙ",
    loc="left",
    fontweight="bold",
    color=a,
    fontsize=12,
    pad=10,
)
ax[1].set_title(
    "B    Cumulative positive excess",
    loc="left",
    fontweight="bold",
    color=a,
    fontsize=12,
    pad=10,
)
fig.tight_layout(pad=1.3, w_pad=2.4)
fig.savefig("excess.png")
