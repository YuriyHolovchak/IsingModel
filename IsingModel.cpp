#include <iostream>
#include <random>
#include <fstream>

int main() {
    /* Needed references:
	[1] Fitzpatrick, Richard. “The Ising Model,” The University of Texas at Austin, 2006, 	https://farside.ph.utexas.edu/teaching/329/lectures/node110.html

	[2] Fitzpatrick, Richard. “Monte-Carlo Integration,” The University of Texas at Austin, 2006, 	https://farside.ph.utexas.edu/teaching/329/lectures/node109.html

	[3] Navarro, Daniel. “The Metropolis-Hastings Algorithm,” DJNavarro Blog, 2023, https://blog.djnavarro.net/posts/2023-04-12_metropolis-hastings/

	[4] Lei, Harvey. “Curie Temperature of Iron,” The Physics Factbook, 2005, https://hypertextbook.com/facts/2002/FeliciaLau.shtml#:~:text=The%	20Curie%20temperature%20of%20iron%20is%20about%201043%20K.,magnetic%20domains%20in%20ferromagnetic%20materials.
    */

    // This is the Ising Model. See reference [1] for more information. Also see reference [2] for Monte Carlo sampling below
    // and reference [3] for the Metropolis-Hastings algorithm used to choose which spins to keep flipped or reject.

    std::random_device rd; // Seed
    std::mt19937 gen(rd()); // Mersenne Twister generator
    std::uniform_real_distribution<> dist(0.0, 1.0); // Range [0,1)

    int N = 10;
    double k = 1.38e-23;//1.38e-23; // Boltzman constant.
    double n = 4; // Number of nearest neighbors.
    double Tc = 1043.0; // Tc is the Currie Temperature for the chosen material. See reference [4] for more information.
    double S = 1;
    double J = 3*k*Tc/(2*n*S*(S+1)); // From statistical mechanics textbook. See reference [1] for more information.
    double NumBs = 1000;//1000;
    double maxB = 1000;
    double NumTs = 1000;//1000;
    double maxT = 3000;
    double BigNum = 1000000;
    double gM = 2.1e-23;//2.1e-23, magnetic dipole moment of iron.
    double T;
    double B;
    double** Smatrix = new double*[N+2];
    for (int i = 0; i <= N+1; i++) {
        Smatrix[i] = new double[N+2];
    }
    std::ofstream outfile;
    outfile.open("Outputs.txt");
    outfile << "B" << " " << "T" << " " << "Esum/(BigNum+1)" << " " << "Msum/(BigNum+1)" << " " << "ESqSum/(BigNum+1)"
            << " " << "MSqSum/(BigNum+1)" << std::endl;
    for (int iB = 0; iB <= NumBs; iB++) {
        B = (maxB/NumBs)*iB;
        for (int iT = 1; iT <= NumTs; iT++) {
            T = (maxT/NumTs)*iT;

            for (int i = 0; i <= N+1; i++) {
                for (int j = 0; j <= N+1; j++) {
                    Smatrix[i][j] = 0;
                }
            }
            for (int i = 1; i <= N; i++) {
                for (int j = 1; j <= N; j++) {
                    Smatrix[i][j] = 1;
                }
            }
            double E = 0;
            double M = 0;
            for (int i = 1; i <= N; i++) {
                for (int j = 1; j <= N; j++) {
                    E = E-gM*B*Smatrix[i][j]-J*Smatrix[i][j]*(Smatrix[i+1][j]+Smatrix[i-1][j]+Smatrix[i][j+1]+Smatrix[i][j-1]);
                    M = M+gM*Smatrix[i][j];
                }
            }
            double Esq = E*E;
            double Msq = M*M;
            double Esum = E;
            double Msum = M;
            double MSqSum = Msq;
            double ESqSum = Esq;

            for (int i = 1; i <= BigNum; i++) { // Randomly perturb the system a ton of times, like BigNum = 1 mil.
                double x = dist(gen); // Makes number b/w 0,1. Index version of x and make sure it's not 0,
                int Ix = floor(N*x+1); // like 1 <= floor(Nx+1) <= N.
                double y = dist(gen); // For both dimensions.
                int Iy = floor(N*y+1);
                Smatrix[Ix][Iy] = Smatrix[Ix][Iy]*(-1); // x,y random coords., flip that spin to randomly perturb system.
                double DE = - gM*B*(2*Smatrix[Ix][Iy])-2*J*(Smatrix[Ix+1][Iy]+Smatrix[Ix-1][Iy]+Smatrix[Ix][Iy+1]+
                    Smatrix[Ix][Iy-1])*(2*Smatrix[Ix][Iy]);
                double Prob = exp(-DE/(k*T)); // From p = e^(-deltaE/kT)
                double z = dist(gen); // To randomly decide if we keep this configuration.
                if (z > Prob) { // z outside of probability, won't happen, reject.
                    Smatrix[Ix][Iy] = Smatrix[Ix][Iy]*(-1); // Flip back around to start over.
                    Esum = Esum + E; // Add unchanged config terms to the running sums.
                    Msum = Msum + M;
                    ESqSum = Esq + ESqSum;
                    MSqSum = Msq + MSqSum;
                }
                else { // Accept.
                    E = E + DE; // Create new E, M, E^2, M^2 for new config.
                    M = M + 2*gM*Smatrix[Ix][Iy];
                    Esq = E * E;
                    Msq = M * M;
                    ESqSum = ESqSum + Esq; // Add new terms to the running sums.
                    MSqSum = MSqSum + Msq;
                    Esum = Esum + E;
                    Msum = Msum + M;
                }
            }
            outfile << B << " " << T << " " << Esum/(BigNum+1) << " " << Msum/(BigNum+1) << " " << ESqSum/(BigNum+1)
            << " " << MSqSum/(BigNum+1) << std::endl;
        }
	std::cout << "Ising: " << iB << std::endl;
    }
}

