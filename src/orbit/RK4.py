def rk4_step(f, t, y, dt):
    """Advance the state by one RK4 step of dt seconds."""
    k1 = f(t, y)
    k2 = f(t + 0.5 * dt, y + 0.5 * dt * k1)
    k3 = f(t + 0.5 * dt, y + 0.5 * dt * k2)
    k4 = f(t + dt, y + dt * k3)

    y_new = y + (dt / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
    return y_new
