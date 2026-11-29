# Question 1: Is the problem singular?
# Which quantity goes to zero, or diverges, and where or when?

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import LogFormatterMathtext


# ==================================================
# 1. Define the constant in the governing equation
# ==================================================

A = 0.01


# ==================================================
# 2. Define starting points
# ==================================================

# P = 10^-2, 10^-3, ..., 10^-100

P = 10.0 ** (-np.arange(2, 101))


# ==================================================
# 3. Calculate film thickness
# ==================================================

# Near-contact-line approximation:
# h(P) = P

h = P.copy()


# ==================================================
# 4. Calculate the curvature gradient
# ==================================================

# Governing equation:
# h''' = -0.01 / h^2

h_triple_prime = -A / h**2

# Absolute value for logarithmic plotting

h_triple_prime_abs = np.abs(h_triple_prime)


# ==================================================
# 5. Linear fitting in logarithmic coordinates
# ==================================================

log_P = np.log10(P)

log_gradient = np.log10(h_triple_prime_abs)

slope, intercept = np.polyfit(
    log_P,
    log_gradient,
    1
)

# Calculate fitted values

fitted_gradient = 10**intercept * P**slope


# ==================================================
# 6. Print calculation results
# ==================================================

print("=" * 65)
print("Question 1: Singularity at the contact line")
print("=" * 65)

print(f"Number of starting points: {len(P)}")
print(f"Fitted slope: {slope:.6f}")
print(f"Fitted intercept: {intercept:.6f}")

print("\nCalculation results:")

print(
    f"{'Starting point P':>20}"
    f"{'Film thickness':>20}"
    f"{'Curvature gradient':>25}"
)

for i in range(len(P)):

    print(
        f"{P[i]:20.4e}"
        f"{h[i]:20.4e}"
        f"{h_triple_prime[i]:25.4e}"
    )


# ==================================================
# 7. Plot settings
# ==================================================

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 15,
    "axes.labelsize": 18,
    "axes.linewidth": 1.5,
    "xtick.labelsize": 13,
    "ytick.labelsize": 13,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.size": 6,
    "ytick.major.size": 6,
    "xtick.major.width": 1.3,
    "ytick.major.width": 1.3,
    "legend.fontsize": 13,
    "mathtext.fontset": "stix"
})


# ==================================================
# 8. Create figure
# ==================================================

fig, ax = plt.subplots(figsize=(7.5, 6.0))


# Calculated data

ax.loglog(
    P,
    h_triple_prime_abs,
    color="#0072B2",
    marker="o",
    markersize=4.5,
    linestyle="none",
    label="Calculated values",
    zorder=3
)


# Power-law fitting

ax.loglog(
    P,
    fitted_gradient,
    color="black",
    linestyle="--",
    linewidth=1.8,
    label=r"$|h'''(P)|=0.01P^{-2}$",
    zorder=2
)


# ==================================================
# 9. Axis labels
# ==================================================

ax.set_xlabel(
    r"Starting point, $P$",
    labelpad=10
)

ax.set_ylabel(
    r"Curvature gradient magnitude, $|h'''(P)|$",
    labelpad=10
)


# ==================================================
# 10. Axis limits and ticks
# ==================================================

ax.set_xlim(1e-102, 1e0)
ax.set_ylim(1e0, 1e202)

x_ticks = 10.0 ** np.arange(-100, 1, 20)

y_ticks = 10.0 ** np.arange(0, 201, 40)

ax.set_xticks(x_ticks)
ax.set_yticks(y_ticks)

ax.xaxis.set_major_formatter(
    LogFormatterMathtext()
)

ax.yaxis.set_major_formatter(
    LogFormatterMathtext()
)

ax.minorticks_off()

ax.tick_params(
    axis="both",
    which="major",
    top=True,
    right=True
)


# ==================================================
# 11. Annotate fitted slope
# ==================================================

ax.text(
    0.55,
    0.65,
    f"Slope = {slope:.2f}",
    transform=ax.transAxes,
    fontsize=15
)


# ==================================================
# 12. Legend
# ==================================================

ax.legend(
    loc="lower left",
    frameon=True,
    edgecolor="black",
    fancybox=False,
    framealpha=1
)


# ==================================================
# 13. Save figure
# ==================================================

fig.tight_layout()

fig.savefig(
    "Figure_1_Contact_Line_Singularity.png",
    dpi=600,
    bbox_inches="tight"
)

plt.show()

# The governing equation is singular at the contact line (\(x=0\)). As the film thickness approaches zero, the curvature gradient diverges towards negative infinity. Under the near-contact-line approximation, the calculated curvature gradient follows an inverse-square power law, with a log-log slope of −2.
# Figure:Magnitude of the curvature gradient as a function of the starting point \(P\), ranging from \(10^{-2}\) to \(10^{-100}\), under the near-contact-line approximation \(h(P)=P\). The slope of −2 demonstrates the inverse-square divergence as the contact line is approached.