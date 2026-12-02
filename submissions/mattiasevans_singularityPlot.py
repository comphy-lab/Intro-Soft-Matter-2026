import os
import numpy as np
import matplotlib.pyplot as plt

outdir = os.path.dirname(os.path.abspath(__file__))

colour1 = "#56B4E9"
colour2 = "#E69F00"

plt.rcParams.update({
    "text.usetex": True,
    "font.family": "serif",
    "font.serif": ["Computer Modern Roman"],
    "font.size": 18,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
})

wavenumber = 0.7
epsilon = 0.01

def readData(filename):
    return np.genfromtxt(filename, delimiter=",", skip_header=1)

# C++ saves floats with 6 dp when saving float to string
filename = f"epsilon={epsilon:.6f},k={wavenumber:.6f}.txt"
filepath = os.path.join(outdir, filename)

# data of form t,h0,h1,h2,...
data = readData(filepath)

times = data[:, 0]
h = data[:, 1:]

# Minimum h over space at each timestep
minH = np.min(h, axis=1)

# Numerical result
logMinH = np.log(1 - minH)

# Theoretical linear growth rate
sigma = wavenumber**2 * (1 - wavenumber**2)

# Theoretical prediction
theory = np.log(epsilon) + sigma * times

fig, ax = plt.subplots(figsize=(8, 5))

# Numerical simulation
ax.plot(
    times,
    logMinH,
    color=colour2,
    linewidth=2,
    label="Numerical"
)

# Linear theory
ax.plot(
    times,
    theory,
    "--",
    color = colour1,
    linewidth=2,
    label=rf"Linear theory"
)

ax.set_xlabel(r"$t$")
ax.set_ylabel(r"$\ln(1-h_{\min})$")

ax.legend()

fig.tight_layout()

savePath = os.path.join(outdir, "growth_comparison.pdf")
fig.savefig(savePath, bbox_inches="tight")

plt.show()
