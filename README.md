# RabiModel
Static properties and dynamics of states in the Quantum Rabi Model and variants

clone as:


```bash
git clone https://github.com/djuliannader/RabiModel.git
```



## Data 

This repository provides codes and data for the papers


- Resonance-induced quantum non-Gaussian states below criticality, by D. J. Nader, P. Stransky, J. Chavez, P. Cejnar and R. Filip.  https://doi.org/10.48550/arXiv.2611.22640

  For data and figures navigate to Figures/Floquet2026


- Dynamical quantum phase transitions from relative negativity of Wigner function, by D. J. Nader, J. Novotny, P. Stransky, P. Cejnar and R. Filip. https://doi.org/10.48550/arXiv.2611.35918

  For data and figures nativate to Figures/DQPTS2026


- Towards controlling discrete and continuous Wigner negativity in qubit-oscillator systems, by D. J. Nader

  For data and figures navigate to Figures/ControllingNegativity2026

The repository is currently being developed; please await its completion.
The Mathematica notebooks, necessary to recreate the Figures of the articles can be found in the directory Figures/


## Environment Requirements  

To run this repository, please make sure the following environment is available:

- LinearAlgebra (stdlib)  
- DifferentialEquations
- HCubature
- QuantumOptics
- Convex 
- SCS
- PyPlot

## Usage

To run the code, navigate to the /src folder and execute the corresponding file:

- Stationary and Floquet states

  Edit the parameters in input.dat and run:

  ```bash
  julia main.jl
  ```

- Survival amplitude of quench dynamics

  Edit the parameters directly in the file main_dqpts.jl and run:


  ```bash
   julia main_dqpts.jl
   ```

- Survival amplitude of quench dynamics with an initial thermal state and under dissipation

  Edit the parameters directly in the file  main_dqpts_thermal.jl and run:

  ```bash
  julia main_dqpts_thermal.jl
  ```

- Adiabatic ramp for the preparation of Floquet states

  Edit the parameters directly in the file Floquet_ramp.jl and run:

  ```bash
  julia Floquet_ramp.jl
  ```

- Adiabatic ramp for the preparation of stationary states

  Edit the parameters directly in the file Adiabatic_ramp.jl and run:

  ```bash
  julia Adiabatic_ramp.jl
  ```
