# Question 2: How is the problem regularised ?

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import LogFormatterMathtext


# ==================================================
# 1. Define parameters
# ==================================================

A = 0.01

# Navier slip lengths
slip_lengths = [
    1e-2,
    1e-4,
    1e-6,
    1e-8
]

# Colours for different slip lengths
colours = [
    "#0072B2",
    "#D55E00",
    "#009E73",
    "#9467BD"
]


# ==================================================
# 2. Define governing equations
# ==================================================

# Original equation: No-slip model
# |h'''(P)| = A / P^2

def no_slip(P):

    return A / P**2


# Regularised equation: Navier slip model
# |h'''(P)| = A / [P(P + 3λ)]

def navier_slip(P, slip_length):

    return A / (P * (P + 3 * slip_length))


# ==================================================
# 3. Plot settings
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
# 4. Define plotting function
# ==================================================

def plot_regularisation(
    P,
    x_limits,
    y_limits,
    x_ticks,
    y_ticks,
    panel_label,
    filename
):

    fig, ax = plt.subplots(figsize=(7.5, 6.0))

    # ----------------------------------------------
    # Original equation: No-slip
    # ----------------------------------------------

    ax.loglog(
        P,
        no_slip(P),
        color="black",
        linestyle="--",
        linewidth=2.2,
        label="No-slip",
        zorder=5
    )

    # ----------------------------------------------
    # Regularised equation: Navier slip
    # ----------------------------------------------

    for slip_length, colour in zip(
        slip_lengths,
        colours
    ):

        exponent = int(
            np.round(np.log10(slip_length))
        )

        ax.loglog(
            P,
            navier_slip(P, slip_length),
            color=colour,
            linestyle="-",
            linewidth=2.0,
            label=rf"$\lambda=10^{{{exponent}}}$"
        )

    # ----------------------------------------------
    # Axis labels
    # ----------------------------------------------

    ax.set_xlabel(
        r"Starting point, $P$",
        labelpad=10
    )

    ax.set_ylabel(
        r"Curvature gradient magnitude, $|h'''(P)|$",
        labelpad=10
    )

    # ----------------------------------------------
    # Axis limits and ticks
    # ----------------------------------------------

    ax.set_xlim(x_limits)
    ax.set_ylim(y_limits)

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

    # ----------------------------------------------
    # Panel label
    # ----------------------------------------------

    ax.text(
        0.06,
        0.94,
        panel_label,
        transform=ax.transAxes,
        fontsize=18,
        fontweight="bold",
        va="top"
    )

    # ----------------------------------------------
    # Legend
    # ----------------------------------------------

    ax.legend(
        loc="upper right",
        title="Boundary condition",
        title_fontsize=13,
        frameon=True,
        edgecolor="black",
        fancybox=False,
        framealpha=1,
        handlelength=2.5,
        labelspacing=0.4,
        borderpad=0.6
    )

    # ----------------------------------------------
    # Save figure
    # ----------------------------------------------

    fig.tight_layout()

    fig.savefig(
        filename,
        dpi=600,
        bbox_inches="tight"
    )

    return fig, ax


# ==================================================
# 5. Figure (a): P = 10^-100 to 10^-2
# ==================================================

P_long = 10.0 ** (-np.arange(2, 101))

fig_a, ax_a = plot_regularisation(
    P=P_long,
    x_limits=(1e-102, 1e0),
    y_limits=(1e0, 1e202),
    x_ticks=10.0 ** np.arange(-100, 1, 20),
    y_ticks=10.0 ** np.arange(0, 201, 40),
    panel_label="(a)",
    filename="Regularisation_1E-100.png"
)


# ==================================================
# 6. Figure (b): P = 10^-12 to 10^0
# ==================================================

# More points are used to clearly show the transition
# between the no-slip and slip-dominated regimes.

P_short = np.logspace(-12, 0, 1201)

fig_b, ax_b = plot_regularisation(
    P=P_short,
    x_limits=(1e-12, 1e0),
    y_limits=(1e-2, 1e23),
    x_ticks=10.0 ** np.arange(-12, 1, 2),
    y_ticks=10.0 ** np.arange(-2, 23, 4),
    panel_label="(b)",
    filename="Regularisation_1E-12.png"
)


# ==================================================
# 7. Calculate local power-law exponents
# ==================================================

print("=" * 75)
print("Regularisation of the moving contact line")
print("=" * 75)

print("\nOriginal no-slip model:")

slope, intercept = np.polyfit(
    np.log10(P_long),
    np.log10(no_slip(P_long)),
    1
)

print(f"Power-law exponent = {slope:.6f}")


print("\nNavier slip model:")

for slip_length in slip_lengths:

    # Select the near-contact-line region
    # P << 3λ

    near_mask = P_long <= slip_length * 1e-3

    P_near = P_long[near_mask]

    gradient_near = navier_slip(
        P_near,
        slip_length
    )

    near_slope, near_intercept = np.polyfit(
        np.log10(P_near),
        np.log10(gradient_near),
        1
    )

    print("-" * 75)

    print(f"Slip length = {slip_length:.1e}")

    print(
        f"Near-contact-line exponent = "
        f"{near_slope:.6f}"
    )

    print(
        f"Transition scale P = 3λ = "
        f"{3 * slip_length:.1e}"
    )

    print(
        f"|h'''(P)| at P = 1e-100: "
        f"{navier_slip(1e-100, slip_length):.6e}"
    )


# ==================================================
# 8. Compare no-slip and Navier slip
# ==================================================

print("\n" + "=" * 75)
print("Comparison at selected starting points")
print("=" * 75)

selected_P = [
    1e-2,
    1e-4,
    1e-6,
    1e-8,
    1e-10,
    1e-12,
    1e-50,
    1e-100
]

print(
    f"{'P':>12}"
    f"{'No-slip':>15}"
    f"{'λ = 1e-2':>15}"
    f"{'λ = 1e-4':>15}"
    f"{'λ = 1e-6':>15}"
    f"{'λ = 1e-8':>15}"
)

for P in selected_P:

    print(
        f"{P:12.1e}"
        f"{no_slip(P):15.4e}"
        f"{navier_slip(P, 1e-2):15.4e}"
        f"{navier_slip(P, 1e-4):15.4e}"
        f"{navier_slip(P, 1e-6):15.4e}"
        f"{navier_slip(P, 1e-8):15.4e}"
    )


# ==================================================
# 9. Display figures
# ==================================================

plt.show()

