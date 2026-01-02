Optimization of Distillation Columns for BTX Separation

Project Overview

Distillation is one of the most energy-intensive processes in the chemical industry. This project develops a rigorous mathematical optimization framework to minimize the Total Annualized Cost (TAC) of a Benzene-Toluene-p-Xylene (BTX) separation unit.

By balancing the trade-off between Capital Expenditure (CAPEX) (column height/diameter) and Operating Expenditure (OPEX) (energy consumption), we identified a design that achieves 99% Benzene purity at the lowest possible global cost.

Key Results

The optimization algorithm successfully converged to a global minimum, providing significant economic improvements over heuristic designs.

1. Operating Pressure

Initial Guess: 5.00 bar

Optimal Solution: 2.19 bar

2. Reflux Ratio

Initial Guess: 1.20

Optimal Solution: 0.91 (Minimizing energy near the thermodynamic limit)

3. Number of Stages

Initial Guess: 40

Optimal Solution: 32 (Reduced capital cost)

4. Total Annualized Cost

Initial Estimate: ~$540,000

Optimal Cost: $482,295 / year

Key Insight: The solver identified 2.19 bar as the optimal pressure (rather than atmospheric). This specific pressure balances the savings from using Low-Pressure steam against the cost of building a wider column to prevent flooding.

Methodology & Technologies

Mathematical Modeling

Thermodynamics: Antoine’s Equation for Vapor-Liquid Equilibrium (VLE).

Separation Physics: Fenske-Underwood-Gilliland (FUG) shortcut methods.

Hydraulics: Souders-Brown equation for column sizing and flooding limits.

Economics: Guthrie’s correlations (2025 CEPCI) and discontinuous utility pricing tiers.

Algorithms

BFGS (Broyden–Fletcher–Goldfarb–Shanno): Implemented a manual Quasi-Newton method to handle non-linear gradients without an analytical Hessian.

Backtracking Line Search: Used the Armijo Condition to determine safe step sizes and prevent solver crashes.

Penalty Function Method: Transformed the constrained MINLP problem into an unconstrained formulation using Quadratic Penalties.

Tools

MATLAB: Core optimization engine and physics simulation.

LaTeX: Technical reporting and documentation.

Visualization

The optimization trajectory showing the descent from the penalty region to the feasible region:

Repository Contents

Code/: Contains the MATLAB source code (optimize_column_detailed_visual.m).

Docs/: Contains the detailed Technical Report and Presentation Slides.

Images/: Contains visualization assets.

How to Run

Clone this repository.

Open MATLAB.

Navigate to the Code directory.

Run optimize_column_detailed_visual.m.

The script will output the optimization log in the console and generate the real-time dashboard figures.
