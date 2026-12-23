def rk4_step(f, t, y, dt):
    """Advance the state by one RK4 step of dt seconds."""
    # f returns the slope of the state y. Sample it at the start, twice
    # at the midpoint using different estimates, and once at the end.
    k1 = f(t, y)
    k2 = f(t + 0.5 * dt, y + 0.5 * dt * k1)
    k3 = f(t + 0.5 * dt, y + 0.5 * dt * k2)
    k4 = f(t + dt, y + dt * k3)

    weighted_sum = k1 + 2 * k2 + 2 * k3 + k4
    y_new = y + (dt / 6) * weighted_sum
    return y_new
