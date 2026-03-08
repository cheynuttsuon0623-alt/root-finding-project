# Root Finding Problem - Numerical Methods Toolbox

## Project Description
This project implements a **Python toolbox for numerical root finding**.  
The goal is to solve equations of the form:

f(x) = 0

using several classical numerical algorithms.

All algorithms are implemented **manually without using external numerical libraries*. The toolbox is built as a Python class called `RootFindingProblem` which provides a unified interface to solve equations using different numerical methods.

The project also demonstrates the use of these algorithms through example scripts.

---

## Implemented Methods

The following numerical root finding methods are implemented:

1. **Bisection Method**
2. **Fixed-Point Iteration**
3. **Newton's Method**
4. **Secant Method**
5. **False Position Method (Regula Falsi)**
6. **Horner’s Method** (for efficient polynomial evaluation)
7. **Muller’s Method** (for finding complex roots)

---

## Algorithms Overview

### Bisection Method
A bracketing method that repeatedly halves an interval `[a, b]` where the function changes sign. It guarantees convergence if the function is continuous.

### Fixed-Point Iteration
Transforms the equation `f(x) = 0` into `x = g(x)` and repeatedly applies the function `g(x)` until convergence.

### Newton's Method
Uses the derivative of the function to iteratively approximate the root:

xₙ₊₁ = xₙ - f(xₙ) / f'(xₙ)

This method converges very quickly when the initial guess is close to the root.

### Secant Method
Similar to Newton’s method but does **not require the derivative**. Instead, it approximates the derivative using two previous points.

### False Position Method (Regula Falsi)
A bracketing method like bisection, but instead of halving the interval it uses a **linear interpolation** between the endpoints.

### Horner’s Method
An efficient algorithm used to evaluate **polynomials** and reduce computational cost.

### Muller’s Method
A method that uses **quadratic interpolation** to approximate roots. It is capable of finding **complex roots**.

---

## Project Structure
root-finding-project/
│
├── root_find.py # Implementation of the RootFindingProblem class
├── examples.py # Example usages of all numerical methods
└── README.md # Project documentation

## How to Run the Examples

1. **Clone the repository**
```bash
git clone https://github.com/cheynuttsuon0623-alt/root-finding-project.git
```
2. **Go to the project folder**
```bash
cd root-finding-project
```
3. **Check that Python is installed**
```bash
python --version
```
This project only uses standard Python libraries, so no additional installation is required.
4. **Run the example script**
```bash
python examples.py
```
5. **View the results**
The script will run demonstrations of all implemented numerical methods (Bisection, Fixed-Point, Newton, Secant, False Position, Horner, and Muller), and the computed roots will be displayed in the terminal.

## A short code example using solve()
from root_finding import RootFindingProblem

### Define the function and its derivative
f = lambda x: x**2 - 2
df = lambda x: 2*x

### Initialize and solve using Newton's Method
p = RootFindingProblem(f=f, df=df)
root = p.solve("newton", x0=1.5)

print(f"The root is: {root}")# root-finding-project
# root-finding-project
# root-finding-project
# root-finding-project
