![DARSim Logo](Logo/DARSimLogo2.png)

Delft Advanced Reservoir Simulator (TU Delft)

Reservoir simulation framework for CCS and UHS in geological porous media

---

## Overview

DARSim (Delft Advanced Reservoir Simulator) is a research-focused reservoir simulation framework developed at TU Delft. It is written in MATLAB and designed for modeling multiphase flow and transport in porous geological media, with applications in carbon capture and storage (CCS) and underground hydrogen storage (UHS).
DARSim is based on a fully implicit finite volume discretization framework and supports advanced numerical methods including:

- Algebraic Dynamic Multilevel (ADM) methods  
- Projection-based Embedded Discrete Fracture Models (pEDFM)

The simulator is designed for flexibility in grid representation and physical modeling, enabling research into complex subsurface flow systems.

![DARSim GIF](Logo/DARSimLogo.gif)

---

## Key Features

### Numerical Methods
- Fully implicit finite volume formulation
- ADM (Algebraic Dynamic Multilevel) methods
- pEDFM (Projection-based Embedded Discrete Fracture Modeling)

### Grid Support
- Cartesian grids
- Corner-point grids
- General unstructured meshes (externally generated)

### Fluid Models
- CO₂–brine systems (black-oil and compositional)
- H₂–brine systems (black-oil and compositional)
- H₂–CH₄–brine (fully compositional, 3-component systems)

### Physics Options
- Isothermal and non-isothermal simulations
- Diffusion and dispersion (Cartesian grids)

---

## Installation

To install DARSim:

1. Clone repository to your local machine.
2. Open MATLAB.
3. Ensure the Curve Fitting and Parallel Computing toolboxes are installed. 
4. Add `/src` and all subdirectories to the MATLAB path.
5. Execute DARSim from within the `/src` directory.

A more detailed installation guide is provided in the User and Developer Guides inside the `Documentation` directory. 

---

## Running Simulations

DARSim can be executed either via a graphical user interface (GUI) or directly from the MATLAB command window.

### Command-line execution

```matlab
DARSim("<path-to-simulation-files>", "<simulation-file-name.txt>")
```

### Example

DARSim("Examples/<example_name>", "Sim.txt")

Each simulation requires at minimum:

- A main simulation input file (e.g., Sim.txt as found in the included example problems)
- A SimulatorSettings.txt file defining global simulation parameters

### Input and Output
1. Inputs
- Simulation configuration files (TXT format)
- Grid and geometry definitions
- Fluid and rock property definitions
- Boundary and initial conditions, including wells
2. Outputs
- VTK files for visualization
- Results compatible with ParaView

### Example Problems

DARSim includes a suite of example cases demonstrating various scenarios, such as:

- Basic multiphase flow in heterogeneous media
- CO₂ injection scenarios using ADM
- 3-component hydrogen storage systems
- Fractured reservoir simulations
- Unstructured meshes
- Non-isothermal simulations
- Benchmark Fluid Flower simulation

These simulations can be found in the `Examples` directory. Each comes with a short explaination (PDF document) of the simulation and input file. 

---

### Documentation

Please refer to the Documentation directory for full documentation on DARSim, including a User Guide and Developer Guide. 

---

### Usage Disclaimer

DARSim is provided for **research use only**.

The authors and Delft University of Technology assume **no liability** for the use of this software or its results.

### Principal Investigator

- Hadi Hajibeygi (TU Delft)

### Collaborators
- Cornelis Vuik (TU Delft)
- Mohammed Al Kobaisi (Khalifah University)

### Contributors List

Current members of the DARSim development team include (but is not limited to):

- Ryan Haagenson, Research Associate
- Mengjie Zhao, Postdoctoral Scholar
- Amin Masaghi Bonabi, PhD Candidate
- Mathias José Kreutz Erdtmann, PhD Candidate 

Former DARSim simulator development team (part of the full DARSim research team):

-	Matteo Cusini, former PhD Candidate
-	Mousa HosseiniMehr, former PhD Candidate
-	Yuhang Wang, former Postdoc
-	Matei Ţene, former PhD Candidate
-	Artur Castiel, former Postdoc 
-	Ludovica Carciopolo, former visiting Phd Candidate
-	Janio Piguave, former MSc student
-	Thomas Visser, former MSc student
-	Tim van den Dorpel, former MSc student
-	Dan Ris, former MSc student
-	Arjan Marelis, former MSc student
-	Rhadityo Arbarim, former MSc student
-	Jeroen Rijntjes, former MSc student
-	Barnaby Fryer, former MSc student
-	Sander Pluimers, former MSc student
-	Robin Gielisse, former MSc student
-	Swej Shah, former MSc student
-	Meeneesh Kardale, former MSc student


### Citations

If you use DARSim in academic work, please cite the relevant publications associated with the project.

### Contact

For questions or collaboration inquiries, please contact the DARSim development team at TU Delft.

