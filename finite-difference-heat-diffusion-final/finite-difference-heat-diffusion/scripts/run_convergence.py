from pathlib import Path
from heat_diffusion.experiments import run_convergence
print(run_convergence(Path("results")).to_string(index=False))
