# Numerical Methods Homework – Final Project

**Author:** 林勁博  
**Course:** Computational Physics via Python

---

## 1. Project Structure

```
Project root directory:
├─ src/
│  └─ main.py
│
├─ data/
│  ├─ prob1/
│  │   ├─ phi_nx10.dat
│  │   ├─ phi_nx100.dat
│  │   └─ phi_nx1000.dat
│  │
│  └─ prob2/
│      ├─ raw_data/
│      │   └─ case.nu*.time.*.dat
│      │
│      └─ plot/
│          ├─ shock_nu1e-3.png
│          └─ compare_viscosity.png
│
├─ requirements.txt
└─ .venv/   (local python virtual environment)
```

## 2. How to Run

From project root directory, run:

```bash
  python src/main.py
```

All output data and plots will be automatically generated under:

    data/prob1/
    data/prob2/raw_data/
    data/prob2/plot/


## 3. Python Environment


This project was developed using a local virtual environment:

    .venv/

If the same project structure is kept, the program can be run directly.
The interpreter version in .venv is 3.13.6.

Alternatively, required packages can be installed using:

    pip install -r requirements.txt


## 4. Dependencies

Main dependencies:

- numpy
- matplotlib

All dependencies are listed in requirements.txt.


## 5. Program Description


The program contains two parts:

--------------------------------
Problem 1: 1D Poisson Equation
--------------------------------

- Finite difference discretization
- Solved using tridiagonal Gaussian elimination (Thomas algorithm)
- Boundary conditions: phi(0) = phi(L) = 0
- Error evaluated using:
    - L-infinity norm
    - L2 norm
- Results are written to data/prob1/


--------------------------------
Problem 2: Burgers Equation
--------------------------------

- Equation solved:

    u_t + u u_x = nu u_xx

- Finite difference method:
    - FTCS scheme
    - Periodic boundary condition
- Two viscosity cases are simulated:
    - nu = 1e-3
    - nu = 1e-1
- Outputs:
    - Raw numerical data saved in data/prob2/raw_data/
    - Shock formation plots saved in data/prob2/plot/

Plots include:
1. Shock formation over time (nu = 1e-3)
2. Comparison of different viscosities at final time



## 6. Notes


- All directory creation is handled automatically by the program.
- The code is written in object-oriented style using:
    - class Problem_1
    - class Problem_2
