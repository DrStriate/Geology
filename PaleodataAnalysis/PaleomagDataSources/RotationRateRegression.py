import numpy as np

# Given data arrays
t = np.array([16.3, 16.3, 16.3, 45, 44.5, 49])  # time samples
R = np.array([15.6, 25, 23.5, 53, 45.3, 67.4])  # total rotation samples

w_0 = 0.6            # known initial rotation rate

# Adjusted average rate samples
y = (R / t) - w_0

# Precompute necessary sums
S2 = np.sum(t ** 2)
S3 = np.sum(t ** 3)
S4 = np.sum(t ** 4)

P1 = np.sum(t * y)
P2 = np.sum((t ** 2) * y)

# Determinant
det = S4 * S2 - S3 ** 2

# Solve for a and b
a = (P2 * S2 - P1 * S3) / det
b = (S4 * P1 - S3 * P2) / det

print(f"Quadatic rate")
print(f"Estimated cubic coefficient a: {a}")
print(f"Estimated quadratic coefficient b: {b}")
print(f"Full rotation model: R(t) = {a}*t^3 + {b}*t^2 + {w_0}*t")

# Closed-form OLS solution for the quadratic coefficient 'a'
numerator = np.sum(R - w_0 * t)
denominator = np.sum(t ** 2)

s = numerator / denominator

print(f"Linear rate")
print(f"Estimated quadratic coefficient a: {s}")
print(f"Total rotation model: R(t) = {s} * t^2 + {w_0} * t")
print(f"Average rate model: R(t)/t = {s} * t + {w_0}")
print(f"Instantaneous rate w(t): w(t) = {2 * s} * t + {w_0}")