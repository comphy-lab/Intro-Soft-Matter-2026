#define _USE_MATH_DEFINES
#include <cmath>
#include <iostream>
#include <numeric>
#include <vector>
#include <Eigen/Dense>
#include <fstream>
#include <string>

// for convenience
using std::vector;
using std::cout;
using std::endl;

// simulation parameters
double wavenumber;
double pi = M_PI;
double wavelength;
double epsilon = 0.01; // epsilon is small to begin
int numberOfCells = 100; // more cells means more precise simulation
double cellWidth;
double timeStep = 0.0001;
int cutoff = 1000; // number of timesteps
bool start = true;

struct Stencils {
    /*
    This struct contains all stencils needed to compute fluxes, jacobians
    */
    vector<double> firstDerivative;
    vector<double> narrowAverage;
    vector<double> wideAverage;
    vector<double> thirdDerivative;
};

vector<double> solveLinearSystem(const vector<vector<double>>& J, const vector<double>& G) {
    /*
    This function is AI generated. All other code, unless otherwise stated, are not AI 
    generated, though there may be AI input for debugging.
    */
    int n = G.size();
    Eigen::MatrixXd A(n, n);
    Eigen::VectorXd b(n);
    for (int i = 0; i < n; i++) {
        b(i) = -G[i];
        for (int j = 0; j < n; j++) A(i, j) = J[i][j];
    }
    Eigen::VectorXd d = A.partialPivLu().solve(b);
    return vector<double>(d.data(), d.data() + n);
}

double residualMagnitude(const std::vector<double>& residual) {
    // Dot product of v with itself gives the sum of squares
    double sum_of_squares = std::inner_product(residual.begin(), residual.end(), 
                                               residual.begin(), 0.0);
    return std::sqrt(sum_of_squares);
}

int wrap(int i) {
    /*
    Map any index into [0, numberOfCells-1] to implement periodic boundary conditions.
    */
    return ((i % numberOfCells) + numberOfCells) % numberOfCells;
}

Stencils constructStencils(const vector<double>& hValues) {
    /*
    For each fluxWest, a stencil for the following terms is created:
    
    - h_x = (hValues[index] - hValues[index-1]) / cellWidth
    - h_avg = (hValues[index-1] + hValues[index]) / 2
    - H_avg = (- hValues[index-2] + 9 * hValues[index-1] + 9 * hValues[index] - hValues[index+1])
              / 16
    - H_xxx = (- hValues[index-2] + 3*hValues[index-1] - 3*hValues[index]
              + hValues[index+1]) / (cellWidth*cellWidth*cellWidth)

    Lowercase indicates narrower stencil, uppercase indicates wider stencil. These terms will be 
    used to calculated both fluxes and jacobians.
    */

    // Declare Variables
    int farWestIndex;
    int westIndex;
    int eastIndex;
    int farEastIndex;
    vector<double> h_x(numberOfCells, 0.0);
    vector<double> h_avg(numberOfCells, 0.0);
    vector<double> H_avg(numberOfCells, 0.0);
    vector<double> H_xxx(numberOfCells, 0.0);

    // For each wall find the index of the cell to the far west, west etc. cell in order to index
    // the right h value. than calcuate the different terms on the wall
    for (int i = 0; i < numberOfCells; i++) {
        farWestIndex = wrap(i - 2);
        westIndex = wrap(i - 1);
        eastIndex = wrap(i);
        farEastIndex = wrap(i + 1);
        // for n cells, the centre of each cell is i*cellWidth + cellWidth/2
        h_x[i] = (hValues[eastIndex] - hValues[westIndex]) / cellWidth;
        h_avg[i] = (hValues[westIndex] + hValues[eastIndex]) / 2;
        H_avg[i] = (- hValues[farWestIndex] + 9 * hValues[westIndex] + 9 * hValues[eastIndex]
                    - hValues[farEastIndex]) / 16;
        H_xxx[i] = (- hValues[farWestIndex] + 3*hValues[westIndex] - 3*hValues[eastIndex]
                    + hValues[farEastIndex]) / (cellWidth*cellWidth*cellWidth);
    }
    return {h_x, h_avg, H_avg, H_xxx};
}

vector<double> computeF(const vector<double>& h) {
    /*
    This function computes f(h) by calculating fluxes first
    */
    Stencils s = constructStencils(h);
    vector<double> Fwest(numberOfCells), f(numberOfCells);
    for (int i = 0; i < numberOfCells; i++) {
        Fwest[i] = s.firstDerivative[i] / s.narrowAverage[i]
                 + std::pow(s.wideAverage[i], 3) * s.thirdDerivative[i];
    }
    //double sum = 0; // for f test
    for (int i = 0; i < numberOfCells; i++) {
        f[i] = (Fwest[i]-Fwest[wrap(i+1)])/cellWidth;
        //sum+=f[i];
    }
    //cout<<sum<<endl; //print f test
    return f;
}

vector<vector<double>> constructJacobian(const Stencils& stencils, const bool start) {
    // These D vectors represent derivatives of the flux with respect to a value of h
    vector<double> h_x = stencils.firstDerivative;
    vector<double> h_avg = stencils.narrowAverage;
    vector<double> H_avg = stencils.wideAverage;
    vector<double> H_xxx = stencils.thirdDerivative;
    vector<double> D_minus2(numberOfCells);
    vector<double> D_minus1(numberOfCells);
    vector<double> D_zero(numberOfCells);
    vector<double> D_plus1(numberOfCells);
    for (int i=0;i<numberOfCells;i++) {
        D_minus2[i] = - (3 * H_avg[i] * H_avg[i] * H_xxx[i] / 16) 
                      - (H_avg[i] * H_avg[i] * H_avg[i] / (cellWidth * cellWidth * cellWidth));
        D_minus1[i] = - (1 / (h_avg[i] * cellWidth))
                      - (h_x[i] / (2 * h_avg[i] * h_avg[i])) 
                      + ((27 * H_avg[i] * H_avg[i] * H_xxx[i]) / 16)
                      + ((3 * H_avg[i] * H_avg[i] * H_avg[i]) 
                          / (cellWidth * cellWidth * cellWidth));
        D_zero[i] =  + (1 / (h_avg[i] * cellWidth))
                     - (h_x[i] / (2 * h_avg[i] * h_avg[i])) 
                     + ((27 * H_avg[i] * H_avg[i] * H_xxx[i]) / 16)
                     - ((3 * H_avg[i] * H_avg[i] * H_avg[i]) 
                         / (cellWidth * cellWidth * cellWidth));
        D_plus1[i] = - (3 * H_avg[i] * H_avg[i] * H_xxx[i] / 16) 
                     + (H_avg[i] * H_avg[i] * H_avg[i] / (cellWidth * cellWidth * cellWidth));
    }

    // now we dF_i/dh_j as D_j[i] where F is the flux on the west wall of cell i
    // we can now construct df_i/dh_j = (D_j[i]-D_j[i+1])/cellWidth which is later used in the 
    // jacobian. For each f_i, there are only 5 non zero df_i/dh_j
    int westWall;
    int eastWall;
    vector<double> df_minus2(numberOfCells);
    vector<double> df_minus1(numberOfCells);
    vector<double> df_zero(numberOfCells);
    vector<double> df_plus1(numberOfCells);
    vector<double> df_plus2(numberOfCells);
    for (int i = 0; i < numberOfCells; i++) {
        westWall = wrap(i);
        eastWall = wrap(i+1);
        df_minus2[i] = D_minus2[westWall] / cellWidth;
        df_minus1[i] = (D_minus1[westWall] - D_minus2[eastWall])/cellWidth;
        df_zero[i] = (D_zero[westWall] - D_minus1[eastWall])/cellWidth;
        df_plus1[i] = (D_plus1[westWall] - D_zero[eastWall])/cellWidth;
        df_plus2[i] = ( - D_plus1[eastWall]) / cellWidth;
    }
    vector<vector<double>> jacobian(numberOfCells, vector<double>(numberOfCells));
    // For Euler, J_ij = delta_ij - timeStep * df_i/dh_j
    // For BDF2, J_ij = 3 * delta_ij - 2 * timeStep * df_i/dh_j
    double diag;
    double scale;
    if (start == true) { // euler
        diag = 1.0;
        scale = timeStep;
    } else { // bdf2
        diag = 3.0;
        scale = 2.0 * timeStep;
    }
    for (int i = 0; i<numberOfCells; i++) {
        for (int j = 0; j<numberOfCells; j++) {
            if (j == wrap(i-2)) {
                jacobian[i][j] = - scale * df_minus2[i];
            }
            else if (j == wrap(i-1)) {
                jacobian[i][j] = - scale * df_minus1[i];
            }
            else if (j == i) {
                jacobian[i][j] = diag - scale * df_zero[i];
            }
            else if (j == wrap(i+1)) {
                jacobian[i][j] = - scale * df_plus1[i];
            }
            else if (j == wrap(i+2)) {
                jacobian[i][j] = - scale * df_plus2[i];
            }
        }
    }
    return jacobian;
}

vector<double> calculateResidual(const vector<double>& hNext, const vector<double>& hThis, 
                            const vector<double>& hPast, const vector<double>& f_h, 
                            const bool start){
    vector<double> residualVector(numberOfCells);
    for (int i=0;i<numberOfCells;i++) {
        if (start == false) {
            continue;
        }
        residualVector[i] = hNext[i] - hThis[i] - timeStep * f_h[i];
    }
    for (int i=0;i<numberOfCells;i++) {
        if (start == true) {
            continue;
        }
        residualVector[i] = 3 * hNext[i] - 4 * hThis[i] + hPast[i] - 2 * timeStep * f_h[i];
    }
    return  residualVector;
}

// These functions are all used for testing, and are not core to the simnulation
/*
void testJacobian(const vector<double>& hTest, bool start) {
    
    //Compare the analytical jacobian at a state hTest to a central finite-difference
    //estimate
    
    Stencils test_s = constructStencils(hTest); // construct the Jacobian for this state hTest
    const double eps = 1e-6; // how much the state will be perturbed

    // construct the Jacobian for this state hTest
    vector<vector<double>> J = constructJacobian(test_s, start);

    double maxAbsErr = 0.0; // largest discrepancy between analytical and finite-difference
    int worstI = 0; // these tell us the indices of the matrix element with largest discrepency
    int worstJ = 0;

    for (int j = 0; j < numberOfCells; j++) {
        vector<double> hp = hTest; // perturb h[j] in positive direction
        vector<double> hm = hTest; // perturb h[i] in negative direction
        hp[j] += eps;
        hm[j] -= eps;
        vector<double> fp = computeF(hp);
        vector<double> fm = computeF(hm);
        // calculate residuals at perturbed states.
        vector<double> Gp = calculateResidual(hp, hTest, hTest, fp, start);
        vector<double> Gm = calculateResidual(hm, hTest, hTest, fm, start);
        // now we compare finite difference residual to analytical jacobian
        for (int i = 0; i < numberOfCells; i++) {
            // finite difference estimate of jacobian
            double J_finite_difference = (Gp[i] - Gm[i]) / (2 * eps);
            // comapre to analytical
            double err = std::abs(J_finite_difference - J[i][j]);
            if (err > maxAbsErr) {
                // if this is the largest error, update maxAbsErr, worstI, and worstJ
                maxAbsErr = err; 
                worstI = i; 
                worstJ = j;
            }
        }
    }
    // testing Jacobian for euler and bdf2 methods
    cout << (start ? "Euler" : "BDF2") << ": max error = " << maxAbsErr
         << " at (" << worstI << "," << worstJ << ")" << endl;
}

// This function is identical to above but for the case of a solved ODE in order to check
// that the time stepping is as expected
vector<double> computeF_ODE(const vector<double>& h) {
    vector<double> f(numberOfCells);
    for (size_t i = 0; i < h.size(); i++){
         f[i] = -h[i] * h[i];
    }
    return f;
}

vector<vector<double>> constructJacobian_ODE(const vector<double>& h, bool start) {
    // df_i/dh_j = -2 h_i delta_ij
    double diag;
    double scale;
    if (start == true) { // euler
        diag = 1.0;
        scale = timeStep;
    } else { // bdf2
        diag = 3.0;
        scale = 2.0 * timeStep;
    }
    vector<vector<double>> J(numberOfCells, vector<double>(numberOfCells));
    for (int i = 0; i < numberOfCells; i++) {
        J[i][i] = diag + scale * 2.0 * h[i];
    }
    return J;
}

double runODETest(double dt, double T) {
    
    //Integrate dh/dt = -h^2 from h0 = 1 to time T using same logic
    //as main() and returns error against exact solution: 1/(1+T).
    
    double savedTimeStep = timeStep;
    timeStep = dt;
    int nSteps = (int)std::round(T / dt); // total number of steps of size dt in time T

    // initialize as in main
    vector<double> hNow(numberOfCells);
    vector<double> hPast = hNow;
    vector<double> hPredict = hNow;
    // first run we use Euler
    bool start = true;

    for (int step = 0; step < nSteps; step++) {
        int iter = 0;
        vector<double> delta;
        do {
            vector<double> f_h = computeF_ODE(hPredict);
            vector<vector<double>> J = constructJacobian_ODE(hPredict, start);
            vector<double> G = calculateResidual(hPredict, hNow, hPast, f_h, start);
            delta = solveLinearSystem(J, G);
            for (int i = 0; i < numberOfCells; i++) hPredict[i] += delta[i];
            iter++;
        } while (residualMagnitude(delta) > 1e-12 && iter < 20); // convergence conditions

        hPast = hNow;
        hNow = hPredict;
        for (int i = 0; i < numberOfCells; i++) hPredict[i] = 2 * hNow[i] - hPast[i];
        start = false; // move to bdf2
    }

    double exact = 1.0 / (1.0 + T); // analytical solution
    double err = std::abs(hNow[0] - exact);
    timeStep = savedTimeStep;            // restore
    return err;
}

void testTimeStepper() {
    const double T = 1.0; // final time of simulation
    double prevErr = 0.0; // keeps track of error in previous sun
    for (double dt = 0.1; dt > 0.001; dt /= 2) { // halves time step. expect error to be 4 times less
        double err = runODETest(dt, T);
        cout << "time step = " << dt << ", error = " << err;
        if (prevErr > 0) {
            cout << ", previous Error/ Current Error = " << prevErr / err << endl;
        } else {
            cout << endl;
        }
        prevErr = err;
    }
}
*/

int main()
{
    double minimumWavenumber = 0.1;
    double maximumWavenumber = 1.5;
    double wavenumberStep = 0.1;

    for (wavenumber = minimumWavenumber;
         wavenumber <= maximumWavenumber + 1e-12;
         wavenumber += wavenumberStep) {

        // Avoid accumulated floating-point error in wavenumber
        wavenumber = std::round(wavenumber * 10.0) / 10.0;

        wavelength = 2 * pi / wavenumber;
        cellWidth = wavelength / numberOfCells;
        start = true;

        cout << "Running k = " << wavenumber << endl;

        // create file to save data
        std::string saveName = "epsilon=" + std::to_string(epsilon) + ",k=" 
                               + std::to_string(wavenumber) + ".txt"; 
        std::ofstream filePath(saveName);
        filePath << "time";
        for (int i = 0; i < numberOfCells; i++) {
            filePath << ",h" << i;
        }
        filePath << endl;
        //testTimeStepper();
        //return 0;
        double time = 0;
        double x; // position of the cell

        // This code initialises the thickness of the film
        vector<double> hNow(numberOfCells, 0.0);
        vector<double> hPredict(numberOfCells, 0.0);
        vector<double> hPast(numberOfCells, 0.0);
        filePath << time;
        for (int i = 0; i < numberOfCells; i++) {
            x = i*cellWidth + cellWidth/2;
            hNow[i] = 1 + epsilon*std::cos(wavenumber * x);
            filePath << "," << hNow[i];
        }
        filePath << endl;
        // initial guess + we need an initial value for hPast
        hPredict = hNow;
        hPast = hNow;

        //testJacobian(hNow, true); // test the euler Jacobian
        //testJacobian(hNow, false); // test the BDF2 Jacobian

        // initialise variables so you dont initialise in every for loop
        vector<double> f_h(numberOfCells, 0.0);
        vector<double> G(numberOfCells, 0.0);
        vector<double> delta(numberOfCells, 0.0);
        vector<vector<double>> J(numberOfCells, vector<double>(numberOfCells, 0.0));

        bool negativeThickness = false;

        for (int step = 0; step < cutoff; step++) {
            int iter = 0;
            do {
                // create stencils. stencil[0] is the stencil for the wall west of cell[0]
                Stencils s = constructStencils(hPredict);
                f_h = computeF(hPredict);
                J = constructJacobian(s, start);
                G = calculateResidual(hPredict, hNow, hPast, f_h, start);
                delta = solveLinearSystem(J, G);
                //double absDelta = 0.0;
                //for (int i=0; i<numberOfCells; i++) {
                //   absDelta += delta[i]*delta[i];
                //}
                //cout << std::sqrt(absDelta) <<endl;
                // update hPredict
                for (int i = 0; i < numberOfCells; i++) {
                    hPredict[i] = hPredict[i] + delta[i];
                }
                iter++;
            }
            while (residualMagnitude(delta) > 1e-10 && iter < 20);
            //while (iter < 8)
            hPast = hNow;
            hNow = hPredict;
            for (int i = 0; i < numberOfCells; i++) {
                if (hNow[i] < 0) {
                    cout << "h became negative for k = " << wavenumber
                         << " at t = " << time + timeStep << endl;
                    negativeThickness = true;
                    break;
                }
            }

            if (negativeThickness) {
                break;
            }

            double mass = 0;
            time += timeStep;
            filePath << time;
            for (int i = 0; i < numberOfCells; i++) {
                filePath << "," << hNow[i];
                hPredict[i] = 2*hNow[i] - hPast[i];
                mass += hNow[i] * cellWidth;
            }
            filePath<<endl;
            if (step == 0) {
                start = false;
            }
            
            if ((step + 1) % 100 == 0) {
                cout << "k = " << wavenumber
                     << ", t = " << time << endl;
            }
            
        }
        //for (int i = 0; i < numberOfCells; i++) {
            //cout << "i =" << i << ", h = " << hNow[i] << endl;
        //}

        filePath.close();
    }

    return 0;
}