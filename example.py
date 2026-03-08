from root_find import RootFindingProblem
import math

# 1. Setup functions for Real Root Methods 
# f(x) = x^2 - 2 (Roots are sqrt(2) approx 1.414)
f_real = lambda x: x**2 - 2
df_real = lambda x: 2*x      # Derivative for Newton 
g_real = lambda x: (x + 2/x) / 2  # Fixed-point iteration for sqrt(2)

# Initialize the solver for real methods
p_real = RootFindingProblem(f=f_real, df=df_real, g=g_real)

print("--- Real Function Roots (f(x) = x^2 - 2) ---")

# Bisection Method 
print(f"Bisection: {p_real.solve('bisection', a=1, b=2)}")

# Fixed-Point Method
print(f"Fixed-Point: {p_real.solve('fixed_point', x0=1.5)}")

# Newton's Method
print(f"Newton: {p_real.solve('newton', x0=1.5)}")

# Secant Method
print(f"Secant: {p_real.solve('secant', x0=1, x1=2)}")

# False Position
print(f"False Position: {p_real.solve('false_position', a=1, b=2)}")

print("\n" + "-"*40 + "\n")

# 2. Polynomial Example using Horner's Method
# Polynomial: P(x) = x^3 - 2x^2 - 5
# Coefficients: [1, -2, 0, -5]
coefficient = [1, -2, 0, -5]
p_poly = RootFindingProblem() # No f needed as we use internal _horner via solve
val = p_poly.solve('horner', coeffs=coefficient, x=3)
print(f"Horner's Method (Evaluating P(3) for x^3 - 2x^2 - 5): {val}")

print("\n" + "-"*40 + "\n")

# 3. Complex Root using Muller's Method 
# f(x) = x^2 + 1 (Roots are +i and -i)
f_complex = lambda x: x**2 + 1
p_complex = RootFindingProblem(f=f_complex)

# Muller's requires three initial guesses 
complex_root = p_complex.solve('muller', x0=-1, x1=0, x2=1)
print(f"Muller's Method (Root of x^2 + 1): {complex_root}")

print("\n" + "-"*40 + "\n")

# 4. Demonstrating Error Handling 
print("--- Error Handling Demonstration ---")
try:
    # Newton's without providing df 
    bad_p = RootFindingProblem(f=f_real)
    bad_p.solve('newton', x0=1)
except ValueError as e:
    print(f"Caught Expected Error (Newton missing df): {e}")

try:
    # Bisection with invalid interval 
    p_real.solve('bisection', a=5, b=10)
except ValueError as e:
    print(f"\nCaught Expected Error (Bisection bad interval): {e}")