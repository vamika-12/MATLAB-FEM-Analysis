# MATLAB-Based Finite Element Analysis of 2D Structures

## Project Overview

This project involves the development and implementation of Finite Element Method (FEM) solvers in MATLAB for analysing two-dimensional engineering structures. The project is divided into two parts, covering 2D solid mechanics and planar truss analysis using stiffness-based numerical formulations.

## Part 1: 2D Solid Structure Analysis

**Problem:** Finite Element Analysis of a Rectangular Plate under Plane Strain Conditions.

### Methodology
- Discretisation using Constant Strain Triangle (CST) elements.
- Formulation of element and global stiffness matrices.
- Application of boundary conditions and external loading.
- Computation of nodal displacements and element stresses.
- Evaluation of von Mises stress distribution.

### Key Results
- 24 CST triangular elements.
- 20 nodes and 40 degrees of freedom.
- Maximum absolute nodal displacement: 1.2712 × 10⁻⁴ m.
- Maximum element von Mises stress: 15.187 MPa.

## Part 2: Planar Truss Analysis

**Problem:** Development of a Generalised MATLAB Solver Using the Direct Stiffness Method.

### Methodology
- Generation of element stiffness matrices.
- Transformation from local to global coordinates.
- Assembly of the global stiffness matrix.
- Implementation of boundary conditions.
- Calculation of nodal displacements, support reactions, strains and axial stresses.
- Validation using benchmark and method-of-joints results.

### Structures Analysed
1. Four-bar benchmark truss.
2. Three-bar triangular truss.

### Key Results
- Successful implementation of a generalised planar truss solver.
- Calculation of member forces and support reactions.
- Verification of structural equilibrium and comparison with analytical results.

## Tools and Technologies

- MATLAB
- Finite Element Method (FEM)
- Direct Stiffness Method
- Constant Strain Triangle (CST) Elements
- Numerical Linear Algebra
- Structural Mechanics

## Engineering Concepts Demonstrated

- Matrix formulation and stiffness assembly.
- Numerical solution of structural systems.
- Boundary conditions and load application.
- Stress and displacement analysis.
- Validation and interpretation of numerical results.

## Project Report

The detailed project report containing the formulations, implementation, numerical examples and results is available in this repository.

## Author

**Vamika Mista**  
Mechanical Engineering
