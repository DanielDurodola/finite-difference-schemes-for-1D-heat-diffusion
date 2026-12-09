from pathlib import Path
from heat_diffusion.experiments import run_efficiency
print(run_efficiency(Path("results")).to_string(index=False))
