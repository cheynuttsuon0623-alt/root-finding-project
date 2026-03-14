import cmath

class RootFindingProblem:
    """
    A numerical root-finding toolbox class designed to solve f(x) = 0 using 
    various classical algorithms .
    """

    # The constructor initializes the class with the function, its derivative, 
    # and/or a fixed-point iteration function as needed for different solvers.
    def __init__(self, f=None, df=None, g=None):
        """
        :param f: The primary function whose root is being sought.
        :param df: The derivative of f, required for Newton's method.
        :param g: The fixed-point function, required for fixed-point iteration.
        """
        self.f = f
        self.df = df
        self.g = g

    # The public interface that routes the user request to the appropriate 
    # private numerical method based on the 'method' string provided.
    def solve(self, method, **kwargs):
        """
        Public solver interface.
        Example: p.solve("bisection", a=0, b=1).
        """
        methods = {
            "bisection": self._bisection,
            "fixed_point": self._fixed_point,
            "newton": self._newton,
            "secant": self._secant,
            "false_position": self._false_position,
            "steffensen": self._steffensen, # Corrected naming
            "horner": self._horner,
            "muller": self._muller,
        }
        
        if method not in methods:
            raise ValueError(f"Method '{method}' is not recognized.")
            
        print(f"\n--- Running {method.upper()} ---")
        return methods[method](**kwargs)

    # Bisection algorithm
    def _bisection(self, a, b, tol=1e-7, max_iter=100):
        if self.f(a) * self.f(b) >= 0:
            raise ValueError("Invalid interval: f(a) and f(b) must have opposite signs.")
        
        for i in range(max_iter):
            p = a + (b - a) / 2
            f_p = self.f(p)
            # Added iteration display
            print(f"Iteration {i+1}: p = {p:.8f}, f(p) = {f_p:.8e}")
            
            if abs(f_p) < tol or (b - a) / 2 < tol:
                return p
            if self.f(a) * f_p < 0:
                b = p
            else:
                a = p
        raise RuntimeError("No convergence after max_iter.")

    # PFixed-point iteration
    def _fixed_point(self, x0, tol=1e-7, max_iter=100):
        if self.g is None:
            raise ValueError("Missing fixed-point function g(x).")
        
        x = x0
        for i in range(max_iter):
            x_next = self.g(x)
            # Added iteration display
            print(f"Iteration {i+1}: x = {x_next:.8f}")
            if abs(x_next - x) < tol:
                return x_next
            x = x_next
        raise RuntimeError("No convergence after max_iter.")

    # Newton's method
    def _newton(self, x0, tol=1e-7, max_iter=100):
        if self.df is None:
            raise ValueError("Newton's method requires a derivative df.")
        
        x = x0
        for i in range(max_iter):
            d_val = self.df(x)
            if d_val == 0:
                raise ZeroDivisionError("Division by zero in Newton's method.")
            
            x_next = x - self.f(x) / d_val
            # Added iteration display
            print(f"Iteration {i+1}: x = {x_next:.8f}, f(x) = {self.f(x_next):.8e}")
            
            if abs(x_next - x) < tol:
                return x_next
            x = x_next
        raise RuntimeError("No convergence after max_iter.")

    # Secant method
    def _secant(self, x0, x1, tol=1e-7, max_iter=100):
        for i in range(max_iter):
            f_x1 = self.f(x1)
            f_x0 = self.f(x0)
            if f_x1 - f_x0 == 0:
                raise ZeroDivisionError("Division by zero in secant method.")
            
            x_next = x1 - f_x1 * (x1 - x0) / (f_x1 - f_x0)
            # Added iteration display
            print(f"Iteration {i+1}: x = {x_next:.8f}, f(x) = {self.f(x_next):.8e}")
            
            if abs(x_next - x1) < tol:
                return x_next
            x0, x1 = x1, x_next
        raise RuntimeError("No convergence after max_iter.")

    # Method of False Position (Regula Falsi)
    def _false_position(self, a, b, tol=1e-7, max_iter=100):
        if self.f(a) * self.f(b) >= 0:
            raise ValueError("Invalid interval for false position.")
            
        for i in range(max_iter):
            f_a, f_b = self.f(a), self.f(b)
            if f_b - f_a == 0:
                raise ZeroDivisionError("Division by zero in false position.")
                
            p = b - (f_b * (b - a)) / (f_b - f_a)
            f_p = self.f(p)
            # Added iteration display
            print(f"Iteration {i+1}: p = {p:.8f}, f(p) = {f_p:.8e}")
            
            if abs(f_p) < tol:
                return p
            if self.f(a) * f_p < 0:
                b = p
            else:
                a = p
        raise RuntimeError("No convergence after max_iter.")

    # Steffensen's method (Renamed from _horner to _steffensen)
    def _steffensen(self, x0, tol=1e-7, max_iter=100):
        if self.g is None:
            raise ValueError("Steffensen's method requires g(x).")
        x = x0
        for i in range(max_iter):
            g1 = self.g(x)
            g2 = self.g(g1)
            denom = (g2 - g1) - (g1 - x)
            if denom == 0:
                raise ZeroDivisionError("Division by zero in Steffensen's method.")
            x_next = x - (g1 - x)**2 / denom
            # Added iteration display
            print(f"Iteration {i+1}: x = {x_next:.8f}")
            
            if abs(x_next - x) < tol:
                return x_next
            x = x_next
        raise RuntimeError("No convergence after max_iter.")

    # Horner's method
    def _horner(self, coeffs, x):
        """
        Evaluates polynomial at x using Horner's Method.
        :param coeffs: List of coefficients from highest degree to constant.
        """
        y = coeffs[0]
        # Added step display for polynomial evaluation
        print(f"Initial coefficient: {y}")
        for i in range(1, len(coeffs)):
            y = y * x + coeffs[i]
            print(f"Step {i} (adding coeff {coeffs[i]}): partial value = {y}")
        return y

    # =Muller's method
    def _muller(self, x0, x1, x2, tol=1e-7, max_iter=100):
        for i in range(max_iter):
            f0, f1, f2 = self.f(x0), self.f(x1), self.f(x2)
            h1, h2 = x1 - x0, x2 - x1
            d1, d2 = (f1 - f0) / h1, (f2 - f1) / h2
            d = (d2 - d1) / (h2 + h1)
            
            b = d2 + h2 * d
            # cmath.sqrt used for complex support 
            disc = cmath.sqrt(b**2 - 4 * f2 * d)
            
            den = b + disc if abs(b + disc) > abs(b - disc) else b - disc
            if den == 0:
                raise ZeroDivisionError("Division by zero in Muller's method.")
                
            h = -2 * f2 / den
            p = x2 + h
            # Added iteration display
            print(f"Iteration {i+1}: p = {p}")
            
            if abs(h) < tol:
                return p
            x0, x1, x2 = x1, x2, p
        raise RuntimeError("No convergence after max_iter.")
