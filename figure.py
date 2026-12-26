"""Plot a pair of spatial snapshots and the two bounds near a half-period."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from independent import chord, root, eta, b, np

ink = "#16304a"
ocean = "#007b74"
fire = "#b64619"
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": ink,
        "axes.edgecolor": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)
fig, (left, right) = plt.subplots(1, 2, figsize=(10.7, 4.2), width_ratios=[0.95, 1.2])
fig.subplots_adjust(left=0.079, right=0.98, bottom=0.175, top=0.84, wspace=0.35)
left.set_title(
    "A    Projected spatial loops",
    loc="left",
    color=ink,
    fontsize=12,
    pad=13,
    fontweight=700,
)
right.set_title(
    "B    Chord exclusion near half a period",
    loc="left",
    color=ink,
    fontsize=12,
    pad=13,
    fontweight=700,
)
for ax in (left, right):
    ax.grid(color="#d3e0e3", lw=0.7)
    ax.set_axisbelow(True)
w = root()


def curve(t):
    def prim(t, first):
        h = t % 1
        return chord(first, h / 2, h, w)

    return np.array(
        [
            0.5 * (prim(t + s, True) + prim(t - s, False))
            for s in np.linspace(0, 1, 1101)
        ]
    )


for t, color in [(0.025, ocean), (0.06, fire)]:
    c = curve(t)
    left.plot(c[:, 0], c[:, 1], color=color, lw=1.65, label=rf"$t={t:g}$")
left.set(
    xlabel="$X$ coordinate",
    ylabel="$Y$ coordinate",
    xlim=(-0.045, 0.15),
    ylim=(-0.02, 0.31),
    xticks=[0, 0.05, 0.10],
)
left.legend(ncols=2, loc="upper left", fontsize=9)
d = np.linspace(0, 0.56, 257)
h = 0.5 - eta * d
z = (0.99 * eta * (0.5 - h) - b * h) / eta**2
x = (eta * np.sin(np.pi * h) / np.pi - (0.5 - h)) / eta
right.plot(d, x, color=fire, lw=2.4, label=r"$X$ gap divided by $\eta$")
right.plot(d, z, color=ocean, lw=2.4, label=r"$Z$ gap divided by $\eta^2$")
right.axhline(0, color=ink, lw=0.9)
right.fill_between(d, 0, np.maximum(x, z), color="#d2f1ea", zorder=-1)
right.axvline(0.29, color="#637683", ls="--", lw=1.1)
right.text(0.305, 0.235, "switch", ha="left", va="top", color="#51626e")
right.set(
    xlim=(0, 0.56),
    ylim=(-0.28, 0.365),
    xlabel=r"Distance to a half period,  $(1/2-h)/\eta$",
    ylabel="Scaled lower bounds",
)
right.legend(loc="lower center", frameon=False, fontsize=9)
fig.savefig("chords.png", dpi=190)
