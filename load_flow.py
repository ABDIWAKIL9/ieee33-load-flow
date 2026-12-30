"""Backward/forward sweep load flow for a balanced radial feeder."""
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
BASE_KV = 12.66


def read_feeder(path):
    """Return from_bus, to_bus, z (ohm) and s (kVA). Bus 1 is the source."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    from_bus = [int(r["from_bus"]) for r in rows]
    to_bus = [int(r["to_bus"]) for r in rows]
    z = np.array([complex(float(r["r_ohm"]), float(r["x_ohm"])) for r in rows])
    s = np.array([complex(float(r["p_kw"]), float(r["q_kvar"])) for r in rows])
    return from_bus, to_bus, z, s


def solve(from_bus, to_bus, z, s, base_kv=BASE_KV, tol=1e-10, max_iter=100):
    """Return bus voltages (pu, bus 1 first), total loss (kVA) and iterations.

    Buses are numbered 1..n. s[k] is the constant-power load at to_bus[k].
    """
    seen = {1}
    for a, b in zip(from_bus, to_bus):
        if a not in seen or b in seen:
            raise ValueError(f"Branch {a}-{b}: feeder must be radial, listed from bus 1 outward")
        seen.add(b)
    if seen != set(range(1, len(to_bus) + 2)):
        raise ValueError("Buses must be numbered 1..n without gaps")

    f = np.array(from_bus) - 1
    t = np.array(to_bus) - 1
    # Per unit on a 1000 kVA base
    z_pu = z / (base_kv**2)
    s_pu = s / 1000
    v = np.ones(len(t) + 1, dtype=complex)

    for iteration in range(1, max_iter + 1):
        v_old = v.copy()
        # Backward sweep: add load currents from the feeder ends to the source
        i_bus = np.zeros(len(v), dtype=complex)
        i_bus[t] = np.conj(s_pu / v[t])
        for k in reversed(range(len(t))):
            i_bus[f[k]] += i_bus[t[k]]
        i_branch = i_bus[t]
        # Forward sweep: subtract voltage drops from the source to the ends
        for k in range(len(t)):
            v[t[k]] = v[f[k]] - z_pu[k] * i_branch[k]
        if np.max(np.abs(v - v_old)) < tol:
            loss_kva = np.sum(z_pu * np.abs(i_branch) ** 2) * 1000
            return v, loss_kva, iteration
    raise RuntimeError(f"No convergence in {max_iter} iterations (load may be too high)")


def plot(v, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    vm = np.abs(v)
    fig, ax = plt.subplots(figsize=(7, 3.8), layout="constrained")
    # Break the line where a lateral starts: buses 18-19, 22-23 and 25-26 are not connected
    for i, (a, b) in enumerate([(1, 18), (19, 22), (23, 25), (26, 33)]):
        label = "Main feeder" if i == 0 else f"Lateral {i}"
        ax.plot(range(a, b + 1), vm[a - 1 : b], marker="osD^"[i], ms=4, label=label)
    ax.axhline(0.95, color="0.4", ls="--", lw=1, label="0.95 pu reference")
    ax.set(xlabel="Bus number", ylabel="Voltage magnitude (pu)", xlim=(0, 34))
    ax.grid(alpha=0.3)
    fig.legend(loc="outside upper center", fontsize=8, ncols=5)
    fig.savefig(path, dpi=200)


if __name__ == "__main__":
    v, loss, iterations = solve(*read_feeder(HERE / "feeder33.csv"))
    vm = np.abs(v)
    print(f"Converged in {iterations} iterations")
    print(f"Active loss:     {loss.real:.2f} kW")
    print(f"Reactive loss:   {loss.imag:.2f} kvar")
    print(f"Minimum voltage: {vm.min():.4f} pu at bus {vm.argmin() + 1}")
    print(f"Buses < 0.95 pu: {(vm < 0.95).sum()}")
    plot(v, HERE / "voltage_profile.png")
