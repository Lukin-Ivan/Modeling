import pandas as pd
import json
import uuid
from pathlib import Path
from datetime import datetime
import subprocess

def write_log(experiment_id, params):
    log_path = Path(f"logs/{params['system_type']}.csv")
    record = {
        "id": experiment_id,
        "datetime": datetime.now().isoformat(),
        **params
    }
    df = pd.DataFrame([record])
    df.to_csv(
        log_path,
        mode="a",
        header=not log_path.exists(),
        index=False
    )

Path("data").mkdir(exist_ok=True)
Path("logs").mkdir(exist_ok=True)

t_0 = 10000
dt = 0.001
dt_output = 0.01

q_1_0 = 1.0
# q_2_0 = -1.0
v_1_0 = 0.0
# v_2_0 = 1.0

omega_0 = 1.0
gamma = 0.2
Omega = 1.0
F_0 = 1.0
# m_1 = 1.0
# m_2 = 1.0
# L_1 = 1.0
# L_2 = 1.0
# g = 9.81
# a = 0.1
# nu = 200

solver_type = "rk4"  # euler, heun, rk4
file_type = ".csv"  # .bin, .csv
system_type = "math" # math, phys, kapitza, double

if solver_type not in ("euler", "heun", "rk4"):
    raise ValueError("Unknown solver type")

if file_type not in (".csv", ".bin"):
    raise ValueError("Unknown file type")

if dt <= 0 or dt_output < dt or t_0 <= 0:
    raise ValueError("Invalid time parameters")

experiment_id = uuid.uuid4().hex[:12]
output_filename = f"data/{experiment_id}{file_type}"
params = {
    "output_filename": output_filename,
    "solver_type": solver_type,
    "system_type": system_type,
    "t_0": t_0,
    "dt": dt,
    "dt_output": dt_output,
    "q_1_0": q_1_0,
    "v_1_0": v_1_0
}

if system_type == "double":
    params.update({
        "q_2_0": q_2_0,
        "v_2_0": v_2_0,
        "m_1": m_1,
        "m_2": m_2,
        "L_1": L_1,
        "L_2": L_2,
        "g": g
    })

elif system_type in ("math", "phys"):
    params.update({
        "omega_0": omega_0,
        "gamma": gamma,
        "Omega": Omega,
        "F_0": F_0
    })

elif system_type == "kapitza":
    params.update({
        "g": g,
        "a": a,
        "nu": nu
    })
else:
    raise ValueError(f"Unknown system type: {system_type}")

config_path = "config.json"

with open(config_path, "w", encoding="utf-8") as file:
    json.dump(params, file, indent=4)

executable_path = "./solver.exe"
subprocess.run([executable_path, config_path],check=True)

if not Path(output_filename).is_file():
    raise FileNotFoundError(output_filename)

if Path(output_filename).stat().st_size == 0:
    raise RuntimeError("Output file is empty")

write_log(experiment_id, params)

print(f"Experiment ID: {experiment_id}")
print(f"System: {system_type}")
print(f"Results: {output_filename}")

