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

epsilons = [0.01, 0.02, 0.05, 0.1]
wavenumbers = [0.5, 0.6, 0.7, 0.8, 0.9]

targetHMin = 0.3

colour1 = "#E69F00"
colour2 = "#009E73"

def readData(filename):
    return np.genfromtxt(filename, delimiter=",", skip_header=1)

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 5), sharey=True)

alphas = np.linspace(0.2, 1.0, len(epsilons))

for epsilonTest, alpha in zip(epsilons, alphas):

    filename = f"epsilon={epsilonTest:.6f},k={wavenumber:.6f}.txt"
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

    hMins = np.min(h, axis=1)
    i = np.argmin(np.abs(hMins - targetHMin))

    profile = h[i]

    hMin = np.min(profile)

    minIndex = np.argmin(profile)
    xCritical = x[minIndex]

    xShifted = ((x - xCritical + wavelength / 2) % wavelength - wavelength / 2)

    X = xShifted / hMin**2
    Y = profile / hMin

    order = np.argsort(X)
    ax.plot(X[order], Y[order], color=colour1, alpha=alpha, linewidth=2, label=rf"$\epsilon={epsilonTest}$")

ax.set_xlabel(r"$(x-x_c)/h_{\min}^2$")
ax.set_ylabel(r"$h/h_{\min}$")
ax.legend()

alphas = np.linspace(0.2, 1.0, len(wavenumbers))

for wavenumberTest, alpha in zip(wavenumbers, alphas):

    filename = f"epsilon={epsilon:.6f},k={wavenumberTest:.6f}.txt"
    filepath = os.path.join(outdir, filename)

    # Data format:
    # t, h0, h1, h2, ...
    data = readData(filepath)

    times = data[:, 0]
    h = data[:, 1:]

    numberOfCells = h.shape[1]

    wavelength = 2 * np.pi / wavenumberTest
    cellWidth = wavelength / numberOfCells

    x = np.arange(numberOfCells) * cellWidth + cellWidth / 2

    hMins = np.min(h, axis=1)
    i = np.argmin(np.abs(hMins - targetHMin))

    profile = h[i]

    hMin = np.min(profile)

    minIndex = np.argmin(profile)
    xCritical = x[minIndex]

    xShifted = ((x - xCritical + wavelength / 2) % wavelength - wavelength / 2)

    X = xShifted / hMin**2
    Y = profile / hMin

    order = np.argsort(X)
    ax2.plot(X[order], Y[order], color=colour2, alpha=alpha, linewidth=2, label=rf"$k={wavenumberTest}$")

ax2.set_xlabel(r"$(x-x_c)/h_{\min}^2$")
ax2.legend()

fig.tight_layout()
universalityPath = os.path.join(outdir, "universality.pdf")
fig.savefig(universalityPath, bbox_inches="tight")
plt.show()