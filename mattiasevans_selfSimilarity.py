import os
import numpy as np
import matplotlib.pyplot as plt

outdir = os.path.dirname(os.path.abspath(__file__))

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

# Simulation parameters
wavenumber = 0.7
epsilon = 0.01

colour2 = "#56B4E9"

def readData(filename):
    return np.genfromtxt(filename, delimiter=",", skip_header=1)

filename = f"epsilon={epsilon:.6f},k={wavenumber:.6f}.txt"
filepath = os.path.join(outdir, filename)

# Data format:
# t, h0, h1, h2, ...
data = readData(filepath)

times = data[:, 0]
h = data[:, 1:]

numberOfCells = h.shape[1]

wavelength = 2 * np.pi / wavenumber
cellWidth = wavelength / numberOfCells

x = np.arange(numberOfCells) * cellWidth + cellWidth / 2

plotTimes = [12.9, 12.95, 13, 13.05, 13.1, 13.1]

# Find the data row closest to each requested time
indices = []
for targetTime in plotTimes:
    indices.append(np.argmin(np.abs(times - targetTime)))

alphas = np.linspace(0.2, 1.0, len(indices))

fig, ax = plt.subplots(figsize=(8, 5))

for i, alpha in zip(indices, alphas):

    profile = h[i]

    hMin = np.min(profile)

    minIndex = np.argmin(profile)
    xCritical = x[minIndex]

    xShifted = ((x - xCritical + wavelength / 2) % wavelength - wavelength / 2)

    X = xShifted / hMin**2
    Y = profile / hMin

    order = np.argsort(X)
    ax.plot(X[order], Y[order], color=colour2, alpha=alpha, linewidth=2, label=rf"$t={times[i]:.2f}$")

ax.set_xlabel(r"$(x-x_c)/h_{\min}^2$")
ax.set_ylabel(r"$h/h_{\min}$")
ax.legend()
fig.tight_layout()
scaledPath = os.path.join(outdir, "profiles_scaled.pdf")
fig.savefig(scaledPath, bbox_inches="tight")
plt.show()