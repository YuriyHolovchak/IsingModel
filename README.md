# Ising Model of Iron – Monte Carlo Simulation

## Overview

This project implements a two-dimensional Ising model in C++ to simulate the magnetic behavior of iron under different temperatures and external magnetic fields.

The simulation uses the **Metropolis Monte Carlo algorithm** to generate configurations of an interacting spin lattice and calculate statistical averages of physical quantities, including the total energy, magnetic moment, and their respective second moments.

The model is parameterized using the Curie temperature of iron and an approximate magnetic dipole moment. By varying temperature and external magnetic field, the simulation explores how thermal fluctuations and magnetic interactions influence the magnetic ordering of the system.

The implementation combines concepts from statistical mechanics, thermodynamics, probability theory, and computational physics.

## 1. Physical Model

The Ising model describes a magnetic system as a collection of interacting spins arranged on a lattice.

In this implementation, the system consists of a two-dimensional square lattice with:

- **10 × 10 lattice sites**, giving a total of 100 spins.
- Two possible spin orientations: $s_i=+1$ and $s_i=-1$.
- Four nearest neighbors for each interior lattice site.
- An externally applied magnetic field that influences the energy of the system.

The initial configuration consists entirely of spins pointing in the positive direction:

$$
s_{i,j}=+1
$$

The lattice uses **open boundary conditions**. Sites outside the physical lattice are represented by zero-valued boundary cells, meaning that interactions do not wrap around the lattice edges.

### 1.1 Hamiltonian

The total energy of the system is calculated using the Ising Hamiltonian implemented in the source code:

$$
E=-g_M B\sum_i s_i
-J\sum_i\sum_{j\in NN(i)}s_i s_j
$$

where:

- $E$ is the total energy of the system.
- $g_M$ is the magnetic dipole moment associated with an individual spin.
- $B$ is the external magnetic field.
- $s_i$ is the spin at lattice site $i$.
- $J$ is the nearest-neighbor interaction parameter.
- $NN(i)$ represents the nearest neighbors of spin $i$.

**Interaction-counting convention:** The implementation evaluates every site's interaction with all four neighbors. Consequently, each undirected nearest-neighbor pair is counted twice.

Equivalently, the Hamiltonian can be written using each unique pair only once:

$$
E=-g_M B\sum_i s_i
-2J\sum_{\langle i,j\rangle}s_i s_j
$$

where $\langle i,j\rangle$ denotes an unordered nearest-neighbor pair.

The positive interaction parameter favors parallel alignment between neighboring spins, corresponding to ferromagnetic interactions.

### 1.2 Magnetic Moment

The total magnetic moment of the system is calculated as:

$$
M=g_M\sum_i s_i
$$

A positive external magnetic field favors configurations with a positive total magnetic moment, while thermal fluctuations can cause individual spins to change orientation.

The quantity $M$ represents the total magnetic moment of the lattice, rather than a magnetization normalized per lattice site.

## 2. Iron-Specific Parameters

The model is designed around the magnetic properties of iron.

The Curie temperature of iron is approximately:

$$
T_c=1043\text{ K}
$$

This reference value is used to calculate the interaction parameter $J$.

The implementation uses the following parameters:

| Parameter | Value | Description |
|---|---:|---|
| $N$ | 10 | Number of lattice sites per dimension |
| $n$ | 4 | Number of nearest neighbors |
| $k_B$ | $1.38\times10^{-23}$ J/K | Boltzmann constant |
| $T_c$ | 1043 K | Reference Curie temperature of iron |
| $S$ | 1 | Spin parameter used in the interaction calculation |
| $g_M$ | $2.1\times10^{-23}$ J/T | Magnetic dipole moment used for iron |
| $J$ | $2.6988\times10^{-21}$ J | Nearest-neighbor interaction parameter |

The interaction parameter is calculated using:

$$
J=\frac{3k_B T_c}{2nS(S+1)}
$$

Using the default values:

$$
J=\frac{3(1.38\times10^{-23})(1043)}
{2(4)(1)(1+1)}
$$

This gives:

$$
J\approx2.6988\times10^{-21}\text{ J}
$$

The parameter $S$ is used in this coupling calculation. The actual lattice spins in the implementation take only the values $+1$ and $-1$.

### Physical interpretation

The use of iron's Curie temperature and magnetic moment establishes an iron-related parameterization of the model.

However, the implementation is a simplified two-dimensional approximation rather than a complete microscopic model of iron. In particular, iron has a body-centered cubic crystal structure in the temperature range containing its Curie point, whereas this implementation uses a square lattice with four nearest neighbors.

The iron parameters should therefore be understood as reference values for the simulation, not as evidence that the simplified lattice reproduces every physical property of real iron.

## 3. Monte Carlo Simulation

The evolution of the spin configuration is simulated using the **Metropolis algorithm**, a Markov chain Monte Carlo method.

Instead of evaluating every possible spin configuration, the algorithm generates a sequence of configurations through random spin flips and probabilistic acceptance.

### 3.1 Spin-Flip Procedure

Each Monte Carlo attempt follows these steps:

1. Randomly select a lattice site.
2. Flip the selected spin.
3. Calculate the resulting change in the system's energy.
4. Calculate the probability of accepting the proposed configuration.
5. Accept or reject the spin flip using a uniformly distributed random number.

The energy difference associated with a proposed spin flip is:

$$
\Delta E=-2g_M B s_i'
-4J s_i'\sum_{j\in NN(i)}s_j
$$

where $s_i'$ is the spin value after the proposed flip.

### 3.2 Metropolis Acceptance Criterion

The probability of accepting a proposed spin flip is:

$$
P_{\mathrm{accept}}=
\min\left(1,e^{-\frac{\Delta E}{k_B T}}\right)
$$

where:

- $\Delta E$ is the energy change.
- $k_B$ is the Boltzmann constant.
- $T$ is the absolute temperature.

The algorithm follows two cases:

- If $\Delta E\leq0$, the proposed configuration is always accepted.
- If $\Delta E>0$, the proposed configuration is accepted with a probability determined by the Boltzmann factor.

This allows the system to explore energetically unfavorable configurations while favoring configurations with lower energy.

The implementation uses the Mersenne Twister pseudorandom number generator, `std::mt19937`, initialized using `std::random_device`.

## 4. Temperature and Magnetic Field Dependence

The program evaluates the system over a range of external magnetic fields and temperatures.

### 4.1 External Magnetic Field

The magnetic field is varied from:

$$
B_{\min}=0\text{ T}
$$

$$
B_{\max}=1000\text{ T}
$$

The increment is:

$$
\Delta B=1\text{ T}
$$

This produces 1001 magnetic field values.

### 4.2 Temperature

The temperature is varied from:

$$
T_{\min}=3\text{ K}
$$

$$
T_{\max}=3000\text{ K}
$$

The increment is:

$$
\Delta T=3\text{ K}
$$

This produces 1000 temperature values.

For every combination of temperature and magnetic field, the simulation performs:

$$
N_{\mathrm{MC}}=10^6
$$

Monte Carlo spin-flip attempts.

Before each individual simulation, the lattice is reinitialized with all spins pointing in the positive direction.

The complete parameter sweep therefore consists of:

$$
N_{\mathrm{sim}}=1001\times1000
$$

$$
N_{\mathrm{sim}}=1,001,000
$$

individual simulations.

The total number of attempted spin flips is:

$$
N_{\mathrm{attempts}}=1.001\times10^{12}
$$

This makes the default configuration computationally intensive.

## 5. Statistical Observables

During each Monte Carlo simulation, the program accumulates the total energy, total magnetic moment, and their respective squares.

The initial configuration is included in the accumulated values, followed by one observation after every attempted spin flip. Rejected spin flips contribute the unchanged configuration.

The resulting averages are calculated using $N_{\mathrm{MC}}+1$ observations.

### 5.1 Average Energy

$$
\langle E\rangle=
\frac{1}{N_{\mathrm{MC}}+1}
\sum_{i=0}^{N_{\mathrm{MC}}}E_i
$$

### 5.2 Average Magnetic Moment

$$
\langle M\rangle=
\frac{1}{N_{\mathrm{MC}}+1}
\sum_{i=0}^{N_{\mathrm{MC}}}M_i
$$

### 5.3 Average Squared Energy

$$
\langle E^2\rangle=
\frac{1}{N_{\mathrm{MC}}+1}
\sum_{i=0}^{N_{\mathrm{MC}}}E_i^2
$$

### 5.4 Average Squared Magnetic Moment

$$
\langle M^2\rangle=
\frac{1}{N_{\mathrm{MC}}+1}
\sum_{i=0}^{N_{\mathrm{MC}}}M_i^2
$$

The second moments provide additional information about fluctuations in energy and magnetic moment.

These quantities can be used in further thermodynamic analysis to calculate properties such as heat capacity and magnetic susceptibility. These derived quantities are not calculated directly by the current implementation.

## 6. Output and Data Export

The program exports simulation data into a text file named:

`Outputs.txt`

The file contains six space-separated columns:

| Column | Description |
|---|---|
| `B` | External magnetic field |
| `T` | Temperature |
| `Esum/(BigNum+1)` | Average total energy |
| `Msum/(BigNum+1)` | Average total magnetic moment |
| `ESqSum/(BigNum+1)` | Average squared total energy |
| `MSqSum/(BigNum+1)` | Average squared total magnetic moment |

Each row represents one combination of temperature and external magnetic field.

The default parameter sweep generates 1,001,000 data rows.

The exported data can be imported into external plotting or numerical analysis software for further investigation of the system's magnetic behavior.

No precomputed results or plots are included in this repository.

## 7. Implementation Details

The project is written in C++ and uses the standard library.

Key implementation features include:

- Two-dimensional dynamically allocated spin lattice.
- Nearest-neighbor interactions on a square lattice.
- Energy calculation using the Ising Hamiltonian.
- Random single-spin-flip proposals.
- Metropolis probabilistic acceptance.
- Mersenne Twister pseudorandom number generation.
- Monte Carlo averaging of energy and magnetic moment.
- Parameter sweeps over temperature and external magnetic field.
- Export of numerical results for subsequent analysis.

The main implementation uses the following C++ standard library components:

| Header | Purpose |
|---|---|
| `<iostream>` | Console output |
| `<random>` | Random-number generation |
| `<fstream>` | Simulation data export |
| `<cmath>` | Mathematical functions used for the simulation |

The implementation does not require external libraries.

## 8. Model Assumptions and Limitations

Several implementation details are important when interpreting the simulation:

- The lattice is a finite 10 × 10 square lattice with open boundary conditions.
- Each nearest-neighbor interaction is counted twice in the energy calculation. The energy-change calculation follows the same convention.
- Every temperature-field combination starts from the same fully aligned spin configuration.
- No separate equilibration or burn-in phase is implemented. Consequently, the accumulated averages include the initial configuration and the early evolution of the Markov chain.
- The calculated averages represent total system quantities, not quantities normalized per lattice site.
- The random-number generator is initialized using `std::random_device`, so repeated runs do not use an explicitly fixed seed.
- The program does not directly calculate heat capacity, magnetic susceptibility, or statistical uncertainties.
- The 1043 K Curie temperature of iron is used as a parameter in calculating the interaction strength. It should not automatically be interpreted as the critical temperature recovered by this finite two-dimensional simulation.

### Critical-temperature interpretation

For comparison, the infinite, zero-field, square-lattice Ising model with each nearest-neighbor pair counted once has the exact critical-temperature relation:

\begin{equation}
\frac{k_B T_c^{(2D)}}{J_{\mathrm{pair}}}
=
\frac{2}{\ln(1+\sqrt{2})}
\approx 2.269
\end{equation}

In this implementation, the interaction term counts each pair twice, so the equivalent unique-pair coupling is:

$$
J_{\mathrm{pair}}=2J
$$

Using the configured interaction parameter, the corresponding infinite-lattice reference temperature would be approximately:

$$
T_c^{(2D)}\approx887.5\text{ K}
$$

This is a theoretical comparison, not a result produced by the program. The finite lattice, open boundaries, and applied magnetic field influence the observed behavior.

It also illustrates why using iron's 1043 K Curie temperature in the coupling formula does not, by itself, guarantee that the simulated square lattice will reproduce iron's actual Curie temperature.

## 9. Requirements

- C++ compiler supporting C++11 or later.
- Standard C++ library.

No third-party libraries are required.

**Source compatibility note:** The supplied `IsingModel.cpp` uses `floor()` and `exp()` but does not explicitly include `<cmath>`. For portable compilation, add `#include <cmath>` and use `std::floor()` and `std::exp()` for these calls.

## 10. Compilation and Execution

### Compile

From the repository directory, compile the source code using:

```bash
g++ -std=c++11 -O2 -Wall -Wextra -pedantic IsingModel.cpp -o ising_model
```

### Run

**Linux / macOS:**

```bash
./ising_model
```

**Windows (PowerShell):**

```powershell
.\ising_model.exe
```

The program generates `Outputs.txt` in the current working directory.

**Computational note:** The default configuration performs approximately 1.001 trillion attempted spin flips. For initial testing, the values of `NumBs`, `NumTs`, and `BigNum` can be reduced directly in `IsingModel.cpp`.

## 11. Project Structure

The repository is organized as follows:

```text
IsingModel/
├── README.md
└── IsingModel.cpp
└── IsingModelPresentation.pptx
```

## 12. References

1. R. Fitzpatrick, "The Ising Model," The University of Texas at Austin, 2006.

   https://farside.ph.utexas.edu/teaching/329/lectures/node110.html

2. R. Fitzpatrick, "Monte-Carlo Integration," The University of Texas at Austin, 2006.

   https://farside.ph.utexas.edu/teaching/329/lectures/node109.html

3. D. Navarro, "The Metropolis-Hastings Algorithm," DJNavarro Blog, 2023.

   https://blog.djnavarro.net/posts/2023-04-12_metropolis-hastings/

4. "Curie Temperature of Iron," *The Physics Factbook*, 2002.

   https://hypertextbook.com/facts/2002/FeliciaLau.shtml

5. R. A. Robie and B. S. Hemingway, "Thermodynamic Properties of Minerals and Related Substances at 298.15 K and 1 Bar Pressure and at Higher Temperatures," *U.S. Geological Survey Bulletin 2131*, 1995.

   https://pubs.usgs.gov/bul/2131/report.pdf

6. W. Hu, R. R. P. Singh, and R. T. Scalettar, "Discovering Phases, Phase Transitions and Crossovers through Unsupervised Machine Learning: A Critical Examination," *Physical Review E*, vol. 95, 062122, 2017.

   https://doi.org/10.1103/PhysRevE.95.062122

---

**Technologies and concepts:** C++ | Statistical Mechanics | Ising Model | Iron Magnetism | Monte Carlo Simulation | Metropolis Algorithm | Markov Chains | Thermodynamics | Ferromagnetism | Numerical Modeling | Scientific Computing
