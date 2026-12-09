from pathlib import Path
from heat_diffusion.experiments import run_stability
print(run_stability(Path("results")).to_string(index=False))
