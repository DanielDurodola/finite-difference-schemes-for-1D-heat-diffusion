from dataclasses import dataclass

@dataclass(frozen=True)
class HeatProblem:
    """SI-unit problem definition: x in m, t in s, T in kelvin."""
    length: float = 1.0
    diffusivity: float = 1.0e-4
    amplitude: float = 100.0
    boundary_temperature: float = 300.0
    final_time: float = 1000.0

    def __post_init__(self):
        for name in ("length", "diffusivity", "final_time"):
            if getattr(self, name) <= 0:
                raise ValueError(f"{name} must be positive.")
        if self.amplitude < 0:
            raise ValueError("amplitude must be non-negative.")
