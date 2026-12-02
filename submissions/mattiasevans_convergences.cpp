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
double wavenumber = 0.7;
double pi = M_PI;
double wavelength = 2 * pi / wavenumber;
double epsilon = 0.01; // epsilon is small to begin
double cellWidth;

double timeStep;
double minimumTimestep = 0.01;
double maximumTimestep = 0.1;

int numberOfCells;
int minimumNumberOfCells = 15;
int maximumNumberofCells= 50;
int numberOfCellsStep = 1;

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

int wrap(int i, const int& noCells) {
    /*
    Map any index into [0, numberOfCells-1] to implement periodic boundary conditions.
    */
    return ((i % noCells) + noCells) % noCells;
}

Stencils constructStencils(const vector<double>& hValues, const int& noCells) {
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
    vector<double> h_x(noCells);
    vector<double> h_avg(noCells);
    vector<double> H_avg(noCells);
    vector<double> H_xxx(noCells);

    // For each wall find the index of the cell to the far west, west etc. cell in order to index
    // the right h value. than calcuate the different terms on the wall
    for (int i = 0; i < noCells; i++) {
        farWestIndex = wrap(i - 2, noCells);
        westIndex = wrap(i - 1, noCells);
        eastIndex = wrap(i, noCells);
        farEastIndex = wrap(i + 1, noCells);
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

vector<double> computeF(const vector<double>& h, const int& noCells) {
    /*
    This function computes f(h) by calculating fluxes first
    */
    Stencils s = constructStencils(h, noCells);
    vector<double> Fwest(noCells), f(noCells);
    for (int i = 0; i < noCells; i++) {
        Fwest[i] = s.firstDerivative[i] / s.narrowAverage[i]
                 + std::pow(s.wideAverage[i], 3) * s.thirdDerivative[i];
    }
    for (int i = 0; i < noCells; i++) {
        f[i] = (Fwest[i]-Fwest[wrap(i+1, noCells)])/cellWidth;
    }
    return f;
}

vector<vector<double>> constructJacobian(const Stencils& stencils, const bool start, 
                                         const int& noCells) {
    // These D vectors represent derivatives of the flux with respect to a value of h
    vector<double> h_x = stencils.firstDerivative;
    vector<double> h_avg = stencils.narrowAverage;
    vector<double> H_avg = stencils.wideAverage;
    vector<double> H_xxx = stencils.thirdDerivative;
    vector<double> D_minus2(noCells);
    vector<double> D_minus1(noCells);
    vector<double> D_zero(noCells);
    vector<double> D_plus1(noCells);
    for (int i=0;i<noCells;i++) {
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
    vector<double> df_minus2(noCells);
    vector<double> df_minus1(noCells);
    vector<double> df_zero(noCells);
    vector<double> df_plus1(noCells);
    vector<double> df_plus2(noCells);
    for (int i = 0; i < noCells; i++) {
        westWall = wrap(i, noCells);
        eastWall = wrap(i+1, noCells);
        df_minus2[i] = D_minus2[westWall] / cellWidth;
        df_minus1[i] = (D_minus1[westWall] - D_minus2[eastWall])/cellWidth;
        df_zero[i] = (D_zero[westWall] - D_minus1[eastWall])/cellWidth;
        df_plus1[i] = (D_plus1[westWall] - D_zero[eastWall])/cellWidth;
        df_plus2[i] = ( - D_plus1[eastWall]) / cellWidth;
    }
    vector<vector<double>> jacobian(noCells, vector<double>(noCells));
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
    for (int i = 0; i<noCells; i++) {
        for (int j = 0; j<noCells; j++) {
            if (j == wrap(i-2, noCells)) {
                jacobian[i][j] = - scale * df_minus2[i];
            }
            else if (j == wrap(i-1, noCells)) {
                jacobian[i][j] = - scale * df_minus1[i];
            }
            else if (j == i) {
                jacobian[i][j] = diag - scale * df_zero[i];
            }
            else if (j == wrap(i+1, noCells)) {
                jacobian[i][j] = - scale * df_plus1[i];
            }
            else if (j == wrap(i+2, noCells)) {
                jacobian[i][j] = - scale * df_plus2[i];
            }
        }
    }
    return jacobian;
}

vector<double> calculateResidual(const vector<double>& hNext, const vector<double>& hThis, 
                            const vector<double>& hPast, const vector<double>& f_h, 
                            const bool start, const int& noCells){
    vector<double> residualVector(noCells);
    for (int i=0;i<noCells;i++) {
        if (start == false) {
            continue;
        }
        residualVector[i] = hNext[i] - hThis[i] - timeStep * f_h[i];
    }
    for (int i=0;i<noCells;i++) {
        if (start == true) {
            continue;
        }
        residualVector[i] = 3 * hNext[i] - 4 * hThis[i] + hPast[i] - 2 * timeStep * f_h[i];
    }
    return  residualVector;
}

int main()
{
    // create file to save data
    std::string saveName = "singularity_at_epsilon=" + std::to_string(epsilon) 
                         + ",k=" + std::to_string(wavenumber) 
                         + ".txt"; 
    std::ofstream filePath(saveName);
    filePath << "time_step,number_of_cells,singularity_time" << endl;
    for (numberOfCells = minimumNumberOfCells; numberOfCells <= maximumNumberofCells + 1e-12; 
         numberOfCells += numberOfCellsStep) 
    {
        
    //numberOfCells = 100;
    cellWidth = wavelength / numberOfCells;
    //for (double invTimeStep = 1.0 / maximumTimestep;
    //    invTimeStep <= 1.0 / minimumTimestep + 1e-12; invTimeStep += 1.0)
    //{
        //timeStep = 1.0 / invTimeStep;
        timeStep = 0.01;
        start = true;

        double time = 0;
        double x; // position of the cell

        // This code initialises the thickness of the film
        vector<double> hNow(numberOfCells, 0.0);
        vector<double> hPredict(numberOfCells, 0.0);
        vector<double> hPast(numberOfCells, 0.0);
        for (int i = 0; i < numberOfCells; i++) {
            x = i*cellWidth + cellWidth/2;
            hNow[i] = 1 + epsilon*std::cos(wavenumber * x);
        }
        // initial guess + we need an initial value for hPast
        hPredict = hNow;
        hPast = hNow;

        // initialise variables so you dont initialise in every for loop
        vector<double> f_h(numberOfCells, 0.0);
        vector<double> G(numberOfCells, 0.0);
        vector<double> delta(numberOfCells, 0.0);
        vector<vector<double>> J(numberOfCells, vector<double>(numberOfCells, 0.0));
        cout << "hi" << endl;
        bool negativeThickness = false;
        int step = 0;
        while (negativeThickness == false) {
            step += 1;
            int iter = 0;
            do {
                // create stencils. stencil[0] is the stencil for the wall west of cell[0]
                Stencils s = constructStencils(hPredict, numberOfCells);
                f_h = computeF(hPredict, numberOfCells);
                J = constructJacobian(s, start, numberOfCells);
                G = calculateResidual(hPredict, hNow, hPast, f_h, start, numberOfCells);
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
                    cout << "h became negative for timestep = " << timeStep
                            << ", number of cells = " << numberOfCells
                            << " at t = " << time + timeStep << endl;
                    negativeThickness = true;
                    filePath << timeStep << "," << numberOfCells << "," << time + timeStep << endl;
                    break;
                }
            }

            if (negativeThickness) {
                break;
            }

            time += timeStep;
            for (int i = 0; i < numberOfCells; i++) {
                hPredict[i] = 2*hNow[i] - hPast[i];
            }
            if (step == 1) {
                start = false;
            }
            
            if (step % 100 == 0) {
                cout << "time step = " << timeStep
                    << ", number of cells = " << numberOfCells
                    << ", t = " << time 
                    << endl;
            }      
        }    
    //} 
    }
    filePath.close();
    return 0;
}
