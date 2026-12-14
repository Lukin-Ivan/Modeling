import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import scipy.signal
from pathlib import Path
from matplotlib.animation import FuncAnimation


def load_experiment(system_type, experiment_id=None):
    log = pd.read_csv(f"logs/{system_type}.csv", dtype={"id": str})
    if log.empty:
        raise ValueError("Experiment log is empty")
    if experiment_id is None:
        record = log.iloc[-1]
    else:
        results = log[log["id"] == experiment_id]
        if results.empty:
            raise ValueError("Experiment not found")
        record = results.iloc[-1]
    return record.to_dict()


def load_data(params):
    output_filename = Path(params["output_filename"])
    system_type = params["system_type"]
    if system_type == "double":
        N = 2
    else:
        N = 1

    columns = ["t"]
    for i in range(N):
        columns.append(f"q_{i + 1}")
        columns.append(f"v_{i + 1}")
    columns.append("E")

    if output_filename.suffix == ".csv":
        data = pd.read_csv(output_filename)
    elif output_filename.suffix == ".bin":
        raw_data = np.fromfile(output_filename, dtype=np.float64)
        raw_data = raw_data.reshape(-1, 2 * N + 2)
        data = pd.DataFrame(raw_data, columns=columns)
    else:
        raise ValueError("Unknown file type")

    if list(data.columns) != columns:
        raise ValueError("Unexpected data columns")

    if data.empty:
        raise ValueError("Experiment contains no data")

    return data

def fft_analysis(data, params):
    t = data["t"].to_numpy()
    q = data["q_1"].to_numpy()

    mask = t > 50 / params["gamma"]
    t = t[mask]
    q = q[mask]

    q = q - np.mean(q)
    N = len(q)
    dt = np.mean(np.diff(t))
    window = np.hanning(N)

    spectrum = np.fft.rfft(q * window, n=8*N)
    omega = 2 * np.pi * np.fft.rfftfreq(8*N, d=dt)

    amplitude = 2 * np.abs(spectrum) / np.sum(window)
    amplitude[0] /= 2
    amplitude[-1] /= 2

    return omega, amplitude


def plot_results(data, params):
    system_type = params["system_type"]
    solver_type = params["solver_type"]
    dt = params["dt"]

    if system_type == "double":
        N = 2
    else:
        N = 1

    t = data["t"].to_numpy()
    E = data["E"].to_numpy()

    labels = {
        "euler": "Метод Эйлера",
        "heun": "Метод Хойна",
        "rk4": "Метод Рунге-Кутты"
    }
    systems = {
        "math": "Математический маятник",
        "phys": "Физический маятник",
        "double": "Двойной маятник",
        "kapitza": "Маятник Капицы"
    }

    fig, axes = plt.subplots(N + 1, 2, figsize=(10, 3 * (N + 1)), squeeze=False)
    fig.suptitle(f"{systems[system_type]}, {labels[solver_type]}\n"f"$\\Delta t = {dt}$ с, ID: {params['id']}",
                 fontsize=14)

    for i in range(N):
        q = data[f"q_{i + 1}"].to_numpy()
        v = data[f"v_{i + 1}"].to_numpy()

        axes[i, 0].plot(t, q, color="C9", lw=2)
        axes[i, 0].set_xlabel("t, с")
        axes[i, 0].set_ylabel(rf"$\varphi_{i + 1}$, рад")
        axes[i, 1].plot(q, v, color="C4", lw=2)
        axes[i, 1].set_xlabel(rf"$\varphi_{i + 1}$, рад")
        axes[i, 1].set_ylabel(rf"$\dot \varphi_{i + 1}$, рад/с")

    axes[N, 0].plot(t, E, color="C1", lw=2)
    axes[N, 0].set_xlabel("t, с")
    if system_type == "double":
        axes[N, 0].set_ylabel("E, Дж")
    else:
        axes[N, 0].set_ylabel(r"$E/I$, с$^{-2}$")
    axes[N, 0].set_title("Энергия")

    if system_type == "double":
        q1 = data["q_1"].to_numpy()
        v1 = data["v_1"].to_numpy()
        q2 = data["q_2"].to_numpy()
        v2 = data["v_2"].to_numpy()

        j = np.flatnonzero((q2[:-1] < 0) & (q2[1:] >= 0)) + 1
        j = j[v2[j] > 0]

        axes[N, 1].scatter(q1[j], v1[j], color="C4", s=10)
        axes[N, 1].set_xlabel(r"$\varphi_1$, рад")
        axes[N, 1].set_ylabel(r"$\dot \varphi_1$, рад/с")
        axes[N, 1].set_title("Сечение Пуанкаре")
    else:
        # axes[N, 1].axis("off")
        omega, amplitude = fft_analysis(data, params)
        k = np.argmax(amplitude[1:]) + 1
        omega_res, amplitude_res = omega[k], amplitude[k]
        axes[N, 1].plot(omega, amplitude, color="C2", lw=2)
        axes[N, 1].set_xlabel(r"$\omega$, рад/с")
        axes[N, 1].set_ylabel(r"$A$, рад")
        axes[N, 1].set_xlim(0.9 * omega_res, 1.1 * omega_res)

    for ax in axes.flat:
        if not ax.axison:
            continue
        ax.grid(True, which="major", color="black", linestyle=":", linewidth=1, alpha=0.7)
        ax.minorticks_on()
        ax.grid(True, which="minor", color="gray", linestyle=":", linewidth=0.7, alpha=0.7)
        ax.tick_params(which="both", direction="in")
    fig.tight_layout()
    plt.show()


def animate_results(data, params):
    system_type = params["system_type"]

    if system_type == "double":
        N = 2
    else:
        N = 1

    t = data["t"].to_numpy()
    q = data[[f"q_{i + 1}" for i in range(N)]].to_numpy()

    if system_type == "double":
        L = np.array([params["L_1"], params["L_2"]])
    else:
        L = np.array([1.0])

    x = np.cumsum(L * np.sin(q), axis=1)
    y = -np.cumsum(L * np.cos(q), axis=1)

    fig, ax = plt.subplots(figsize=(7, 7))

    limit = np.sum(L) * 1.1
    ax.set_xlim(-limit, limit)
    ax.set_ylim(-limit, limit)
    ax.set_aspect("equal")

    ax.grid(True, which="major", color="black", linestyle=":", linewidth=1, alpha=0.7)
    ax.minorticks_on()
    ax.grid(True, which="minor", color="gray", linestyle=":", linewidth=0.7, alpha=0.7)
    ax.tick_params(which="both", direction="in")

    line, = ax.plot([], [], marker="o", lw=2, markersize=8)
    time_text = ax.text(0.03, 0.95, "", transform=ax.transAxes)

    def update(i):
        line.set_data(np.insert(x[i], 0, 0), np.insert(y[i], 0, 0))
        time_text.set_text(f"t = {t[i]:.2f} с")
        return line, time_text

    stride = 2
    anim = FuncAnimation(fig, update, frames=range(0, len(t), stride), interval=params["dt_output"] * stride * 1000,
                         blit=True, cache_frame_data=False)
    plt.show()
    return anim


if __name__ == "__main__":
    system_type = "math"
    experiment_id = None

    params = load_experiment(system_type, experiment_id)
    data = load_data(params)

    plot_results(data, params)

    # anim = animate_results(data, params)

