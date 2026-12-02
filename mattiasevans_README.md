# A Rupturing Film

## The Problem
A thin liquid film on a solid is thinned by van der Waals attraction. In dimensionless form, its thickness h(x,t) obeys:

$$
h_t + (h^3 h_{xxx})_x + \left(\frac{h_x}{h}\right)_x = 0,
$$

on a periodic domain, starting from

$$
h(x,0) = 1+ \varepsilon \cos(kx).
$$
### Questions
1) Is the flat film unstable?
2) Is the rupture singular?
3) Is it self-similar?
4) Is it universal?

## My Approach
I had the following workflow:

1) Learn how finite volume method works using Claude AI.
2) Attempt to write a simulation without AI in C++.
3) Use AI to help debug the simulation and provide suggestions for test to verify the simulation does what it is supposed to do.
4) Use the simulation to answer the 4 questions by writing data to a file and analysing said data using python scripts.

Once I completed stage 3, I approached stage 4 in the following way:

1) Test the film is unstable by perturbing the system, staying in the linear regime, and calculating the decay/growth constant. This was also compared to an analytical result as a way of testing the code was correct.
2) To check the rupture is singular, I first stopped the code when the simulation crosses zero, and recording that time. I then varied the simulation parameters time step and cell width in order to check that h crossed zero for all parameters and that the singularity time converged for a finer grid and smaller time steps. This was to show that crossing zero was not an artefact of some grid/timestep choice but rather a true consequence of the underlying equations.
3) Once I did this, I came up with a model for self-similarity by inserting an ansatz into the PDE to produce a scaling for the width and height of the profile over time. Then I plotted this profile at different times and checked they collapsed onto the same function.
4) To check universality, I varied the initial perturbation, and checked that made no difference to the self-similar profile that was found in the previous question.

## Results

### Stability

A theoretical relationship of $\sigma=k^2-k^4$, where $\sigma$ is the growth/decay rate of the amplitude of the perturbation in the linear regime, was found by substituting $h(x,t)=1+A(t)\cos(kx)$ into the model and only keeping terms up to first order in $A(t)$. A positive $\sigma$ indicates that the perturbation would grow. Therefore, the theory predicts that for values of $k$ between 0 and 1, the perturbation would grow and therefore the film is unstable. This was confirmed by the numerical simulation as seen in Figure 1.

### Singularity

As mentioned in the previous section, convergence tests were run for the case $k=0.7, \varepsilon =  0.01$. This value of $k$ was chosen as it between 0 and 1 and so the perturbation grows. The number of cells was varied between 50 and 200 with $\Delta t=0.1$ kept constand, and the time step was varied between $\Delta t = 0.1\ \mathrm{and}\ \Delta t =0.01$ with the number of cells = 100. The result was that the "singularity" converged on a single time $t_s = 13.16\mathrm{s}$, as seen in Figure 2 and Figure 3, showing that the rupture is predicted to be singular by the model rather than the singularity being some artefact of a choice of grid spacing or time step. The singularity itself can be observed in Figure 4, where $\ln(1-h_{min})$ is plotted against $t$. The initial time graph is linear (due to $\ln$ function) at small times, consistent with the theoretical value of $\sigma$ before become strongly non-linear as it approaches the singularity.

### Self Similarity

Once the singularity was confirmed, it was time to check if the rupture was self similar. To do this, the following ansatz was substitued into the PDE:
$$
h(x,t) \approx H(t)F\left(\frac{x-x_s}{L(t)}\right) \approx \tau^{\alpha}F\left(\frac{x-x_s}{\tau^{\beta}}\right),
$$
where $F$ is the self similar profile and $H(t)\ \mathrm{and}\ L(t)$ are time dependent vertical and horizontal scalings that are assumed to be a power law of $\tau=t_s-t$. It was found that $\alpha = 1/5$ and $\beta = 2/5$. Because $h_{min} \propto H(t) \propto \tau^{1/5}$ and $L(t) \propto \tau^{2/5}$, then $L(t) \propto h_{min}^2$. As such the $Y = h/h_{min}$ was plotted $Y=F(X)\ \forall\ t$ if the rupture is self similar. This is shown in Figure 5 for $k=0.7$, $\varepsilon = 0.01$, where it can be seen that at 6 distinct simulation times close to the singularity and for $X$ values close to the rupture point, $Y\ \mathrm{vs}\ X$ does indeed collapse onto a single function $F$, thus showing that the rupture is self-similar.

### Universality
Once self-similarity was confirmed, the parameters of the simulation, $k,\varepsilon$, were varied and the self-similar profile was plotted on the same axis. This can be seen in Figure 6. Here it can be seen that the self-similar profile is independent of the parameters $k$ and $\varepsilon$, showing that the rupture is universal.

## How to Run the Code
The C++ code requires the eigen library. For my case I included this library explicitly in my c_cpp_properties.json file: 
```json
{
    "configurations": [
        {
            "name": "UCRT64",
            "includePath": [
                "${workspaceFolder}/**",
                "C:/msys64/ucrt64/include/eigen3"
            ],
            "defines": [],
            "compilerPath": "C:/msys64/ucrt64/bin/g++.exe",
            "cStandard": "c17",
            "cppStandard": "c++17",
            "intelliSenseMode":
            "windows-gcc-x64"
        }
    ],
    "version": 4
}
```
The mattiasevans_test.cpp code has the actual tests used commented out as I did wanted to only test one thing at a time, so if you want to run a test, you need to uncomment it. The tests I ran were:
- Check $\sum f_i=0$ due to periodic boundary conditions and no sources/sinks
- To test the Jacobian, I perturbed a state and used finite difference to estimate the Jacobian. I compared this estimate to the analytical Jacobian.
- I checked how 𝜹 falls with iteration in order to test the Newton solver.
- I checked the time integrator by replacing $\mathbf{f}$ with something that has a known answer: $f_i=−h_i^2 \rightarrow h=h_0/(1+h_0 t)$.

For the python code, as long as numpy and matplotlib are installed, they should run no problem.