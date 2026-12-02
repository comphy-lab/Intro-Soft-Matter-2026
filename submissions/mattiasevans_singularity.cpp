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
double wavenumber = 0.9;
double pi = M_PI;
double wavelength = 2 * pi / wavenumber;
double epsilon = 0.01; // epsilon is small to begin

// gives you a standard deviation sigma_tsingularity = 0.01
double timeStep = 0.01;
int cutoff = 100000; // maximum number of timesteps

int numberOfCells = 100;
double cellWidth = wavelength / numberOfCells;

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
    for (int i = 0; i < numberOfCells; i++) {
        f[i] = (Fwest[i]-Fwest[wrap(i+1)])/cellWidth;
    }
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

int main()
{
    start = true;
    // create file to save data
    std::string saveName = "epsilon=" + std::to_string(epsilon) + ",k=" 
                            + std::to_string(wavenumber) + ".txt"; 
    std::ofstream filePath(saveName);
    filePath << "time";
    for (int i = 0; i < numberOfCells; i++) {
        filePath << ",h" << i;
    }
    filePath << endl;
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
            for (int i = 0; i < numberOfCells; i++) {
                hPredict[i] = hPredict[i] + delta[i];
            }
            iter++;
        }
        while (residualMagnitude(delta) > 1e-10 && iter < 20);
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
    filePath.close();
    return 0;
}