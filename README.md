# System Dynamics Modeling and Simulation of Blood Glucose Regulation

Course project, SBE4140 Biomedical Modeling and Simulation.
Models the glucose-insulin system (Bergman minimal model, extended with meal absorption and subcutaneous insulin) and solves it with Euler and RK2.

## Setup
```
pip install -r requirements.txt
```

## Run
```
cd code
python euler_run.py     # Euler results
python rk2_run.py       # RK2 results
python -m pytest -q tests
```

## Folders
- `code/`: models, solvers, metrics, plots, tests
- `figures/`: generated plots
- `results/`: generated CSV tables
- `glucose_project_plan.md`: the full project plan