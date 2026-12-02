import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter, MultipleLocator

filename = "timeSteps_epsilon=0.010000,k=0.700000.txt"

colour1 = "#E69F00"
colour2 = "#56B4E9"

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

data = np.genfromtxt(
    filename,
    delimiter=",",
    skip_header=1
)

timeStep = data[:, 0]
stepFrequency = 1/timeStep
singularityTime = data[:, 2]

meanSingularity = np.mean(singularityTime)
plt.scatter(stepFrequency, singularityTime, color=colour1, s=75)
plt.hlines(meanSingularity, np.min(stepFrequency), np.max(stepFrequency), color=colour2, 
           linestyle="--", linewidth=2.5)
plt.xlabel(r"1/$\Delta t$")
plt.ylabel(r"$t_s$")
plt.margins(x=0, y=0)
plt.gca().yaxis.set_major_locator(MultipleLocator(0.05))
plt.gca().yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
plt.tight_layout()
plt.savefig("timeStepConvergence.pdf", bbox_inches="tight")
plt.show()

# find the standard deviation between 80 and 100
filter = (stepFrequency >= 80) & (stepFrequency <= 100)
subset = singularityTime[filter]

stdSubset = np.std(subset, ddof=1)
print(f"Std dev t_s = {stdSubset:.6f}")