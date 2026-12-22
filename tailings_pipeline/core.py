"""Engineering calculations for pressurized tailings slurry pipelines."""
from __future__ import annotations
from dataclasses import dataclass, asdict
from math import log10, pi, sqrt
from typing import Literal

Method = Literal["РТМ 8-54-87", "ГОСТ Р 70519-2022", "СТО СРО-П 60542948 00054-2018"]
GONCHAROV_W_MM_S = {10.0: 1.099, 15.0: 1.263, 20.0: 1.440}
KINEMATIC_VISCOSITY = {0.0: 1.78e-6, 5.0: 1.52e-6, 10.0: 1.31e-6, 15.0: 1.14e-6, 20.0: 1.01e-6, 30.0: 0.81e-6, 40.0: 0.66e-6}
PIPE_SDR11 = ((250, 22.7), (280, 25.4), (315, 28.6), (355, 32.2), (400, 36.3), (450, 40.9), (500, 45.4), (560, 50.8), (630, 57.2), (710, 64.5))

@dataclass(frozen=True)
class SlurryInput:
    total_flow_m3_h: float
    thread_count: int
    solids_mass_fraction: float
    solids_density_kg_m3: float
    mean_particle_diameter_mm: float = 0.04
    temperature_c: float = 15.0
    pipe_dn_mm: float = 315.0
    wall_mm: float = 28.6

@dataclass(frozen=True)
class MethodResult:
    method: str
    beta: float
    critical_velocity_m_s: float
    critical_diameter_mm: float
    actual_velocity_m_s: float
    velocity_margin_percent: float
    critical_flow_m3_h: float

@dataclass(frozen=True)
class CalculationResult:
    input: dict
    flow_per_thread_m3_h: float
    slurry_density_kg_m3: float
    solids_volume_fraction: float
    goncharov_settling_velocity_m_s: float
    kinematic_viscosity_m2_s: float
    particle_reynolds: float
    warnings: tuple[str, ...]
    methods: tuple[MethodResult, ...]

def _validate(data: SlurryInput) -> None:
    if data.total_flow_m3_h <= 0 or data.thread_count < 1:
        raise ValueError("Расход и число ниток должны быть положительными.")
    if not 0 < data.solids_mass_fraction < 1:
        raise ValueError("Массовая доля твёрдого должна быть от 0 до 1.")
    if data.solids_density_kg_m3 <= 1000:
        raise ValueError("Плотность твёрдого должна быть выше плотности воды.")
    if data.mean_particle_diameter_mm <= 0 or data.pipe_dn_mm <= 0 or data.wall_mm <= 0:
        raise ValueError("Диаметр частицы, DN и стенка должны быть положительными.")
    if data.pipe_dn_mm <= 2 * data.wall_mm:
        raise ValueError("Внутренний диаметр трубы должен быть положительным.")

def _interpolate(points: dict[float, float], x: float) -> tuple[float, bool]:
    ordered = sorted(points.items())
    outside = x < ordered[0][0] or x > ordered[-1][0]
    if x <= ordered[0][0]: left, right = ordered[0], ordered[1]
    elif x >= ordered[-1][0]: left, right = ordered[-2], ordered[-1]
    else:
        for left, right in zip(ordered, ordered[1:]):
            if left[0] <= x <= right[0]: break
    return left[1] + (x - left[0]) / (right[0] - left[0]) * (right[1] - left[1]), outside

def goncharov_w(diameter_mm: float, temperature_c: float) -> tuple[float, bool]:
    if abs(diameter_mm - 0.04) > 1e-12:
        raise ValueError("Таблица Гончарова в первой версии заложена для dср = 0,04 мм.")
    value, outside = _interpolate(GONCHAROV_W_MM_S, temperature_c)
    return value / 1000, outside

def viscosity(temperature_c: float) -> float:
    return _interpolate(KINEMATIC_VISCOSITY, temperature_c)[0]

def beta_for(method: Method, solids_volume_fraction: float) -> float:
    s = solids_volume_fraction
    base = sqrt(20.25 * s**2 + (1 - s) ** 3)
    return base - (4.5 * s if method == "РТМ 8-54-87" else s)

def _method_result(method: Method, data: SlurryInput, rho_p: float, s: float, w: float, nu: float, diameter_m: float, flow_m3_h: float) -> MethodResult:
    beta = beta_for(method, s)
    if beta <= 0:
        raise ValueError(f"Коэффициент стеснения для {method} получился неположительным.")
    d_m = data.mean_particle_diameter_mm / 1000
    re_particle = w * d_m / nu
    factor = 207.14 / (log10(re_particle) + 5.5) * ((1 - 1000 / rho_p) * beta * w) ** (1 / 3)
    critical_velocity = factor * diameter_m ** (1 / 3)
    critical_diameter = (4 * (flow_m3_h / 3600) / (pi * factor)) ** (3 / 7)
    actual_velocity = 4 * (flow_m3_h / 3600) / (pi * diameter_m**2)
    critical_flow = pi * diameter_m**2 / 4 * critical_velocity * 3600
    return MethodResult(method, beta, critical_velocity, critical_diameter * 1000, actual_velocity, (actual_velocity / critical_velocity - 1) * 100, critical_flow)

def calculate_case(data: SlurryInput) -> CalculationResult:
    _validate(data)
    c, rho_w = data.solids_mass_fraction, 1000.0
    rho_p = 1 / (c / data.solids_density_kg_m3 + (1 - c) / rho_w)
    s = (rho_p - rho_w) / (data.solids_density_kg_m3 - rho_w)
    w, extrapolated = goncharov_w(data.mean_particle_diameter_mm, data.temperature_c)
    nu = viscosity(data.temperature_c)
    particle_reynolds = w * data.mean_particle_diameter_mm / 1000 / nu
    flow = data.total_flow_m3_h / data.thread_count
    diameter_m = (data.pipe_dn_mm - 2 * data.wall_mm) / 1000
    warnings = []
    if extrapolated: warnings.append("Температура выходит за табличный диапазон Гончарова 10–20 °C. W получена линейной экстраполяцией.")
    if not 2600 <= data.solids_density_kg_m3 <= 3200: warnings.append("Плотность твёрдого выходит за диапазон 2600–3200 кг/м³, указанный в приложениях РТМ, ГОСТ и СТО.")
    methods = tuple(_method_result(method, data, rho_p, s, w, nu, diameter_m, flow) for method in ("РТМ 8-54-87", "ГОСТ Р 70519-2022", "СТО СРО-П 60542948 00054-2018"))
    return CalculationResult(asdict(data), flow, rho_p, s, w, nu, particle_reynolds, tuple(warnings), methods)

def compare_methods(result: CalculationResult) -> list[dict]:
    return [asdict(item) for item in result.methods]

def pipe_catalog(sdr: str = "SDR 11") -> list[dict]:
    if sdr != "SDR 11": raise ValueError("В первой версии сортамент реализован для SDR 11.")
    return [{"SDR": sdr, "DN_mm": dn, "wall_mm": wall, "internal_diameter_mm": dn - 2 * wall} for dn, wall in PIPE_SDR11]
