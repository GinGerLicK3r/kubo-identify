"""Extract directional q1^2, q1*q2 and q2^2 coefficients of a smooth response.

sample(s,t) evaluates the same response component at q1=s*u and q2=t*v,
with fixed, independently specified directions and field amplitudes.
"""
def quadratic_coefficients(sample, h):
    if h <= 0:
        raise ValueError("A positive wavevector step is required")
    origin = sample(0, 0)
    pure1 = (sample(h, 0) + sample(-h, 0) - 2 * origin) / (2*h*h)
    pure2 = (sample(0, h) + sample(0, -h) - 2 * origin) / (2*h*h)
    mixed = (sample(h, h) - sample(-h, h) - sample(h, -h) + sample(-h, -h)) / (4*h*h)
    return pure1, mixed, pure2
