"""Modelo didático de leptospirose SEIR com reservatório ambiental."""

from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, cast


State = Tuple[float, float, float, float, float]
STATE_NAMES = ("S", "E", "I", "R", "contaminacao")


@dataclass(frozen=True)
class Parameters:
    """Parâmetros do modelo; taxas estão expressas por dia."""

    max_exposure_rate: float = 0.002
    half_saturation: float = 0.5
    incubation_days: float = 12.0
    infectious_days: float = 14.0
    background_contamination_source: float = 0.02
    contamination_decay_rate: float = 0.1
    flood_start_day: float = 30.0
    flood_duration_days: float = 20.0
    flood_source_rate: float = 0.1

    def validate(self) -> None:
        values = (
            self.max_exposure_rate,
            self.half_saturation,
            self.incubation_days,
            self.infectious_days,
            self.background_contamination_source,
            self.contamination_decay_rate,
            self.flood_start_day,
            self.flood_duration_days,
            self.flood_source_rate,
        )
        if any(not math.isfinite(value) for value in values):
            raise ValueError("Todos os parâmetros devem ser finitos.")
        if self.half_saturation <= 0:
            raise ValueError("O parâmetro de saturação deve ser maior que zero.")
        if self.incubation_days <= 0 or self.infectious_days <= 0:
            raise ValueError("As durações de incubação e infecção devem ser positivas.")
        if self.contamination_decay_rate <= 0:
            raise ValueError("A taxa de decaimento ambiental deve ser positiva.")
        nonnegative = (
            self.max_exposure_rate,
            self.background_contamination_source,
            self.flood_start_day,
            self.flood_duration_days,
            self.flood_source_rate,
        )
        if any(value < 0 for value in nonnegative):
            raise ValueError("Taxas e tempos do modelo não podem ser negativos.")


def derivatives(state: State, time: float, params: Parameters) -> State:
    """Calcula as derivadas das classes humanas e da contaminação ambiental."""
    susceptible, exposed, infectious, recovered, contamination = state
    human_population = susceptible + exposed + infectious + recovered
    if human_population <= 0:
        raise ValueError("A população humana deve ser maior que zero.")

    sigma = 1.0 / params.incubation_days
    gamma = 1.0 / params.infectious_days
    force_of_infection = (
        params.max_exposure_rate
        * contamination
        / (params.half_saturation + contamination)
    )
    flood_active = (
        params.flood_start_day
        <= time
        < params.flood_start_day + params.flood_duration_days
    )
    contamination_input = params.background_contamination_source
    if flood_active:
        contamination_input += params.flood_source_rate

    return (
        -force_of_infection * susceptible,
        force_of_infection * susceptible - sigma * exposed,
        sigma * exposed - gamma * infectious,
        gamma * infectious,
        contamination_input - params.contamination_decay_rate * contamination,
    )


def _add_scaled(state: State, derivative: State, scale: float) -> State:
    return cast(
        State,
        tuple(value + scale * change for value, change in zip(state, derivative)),
    )


def rk4_step(state: State, time: float, step: float, params: Parameters) -> State:
    """Avança o sistema um passo usando Runge–Kutta de quarta ordem."""
    k1 = derivatives(state, time, params)
    k2 = derivatives(_add_scaled(state, k1, step / 2.0), time + step / 2.0, params)
    k3 = derivatives(_add_scaled(state, k2, step / 2.0), time + step / 2.0, params)
    k4 = derivatives(_add_scaled(state, k3, step), time + step, params)
    return cast(
        State,
        tuple(
            value + step * (a + 2.0 * b + 2.0 * c + d) / 6.0
            for value, a, b, c, d in zip(state, k1, k2, k3, k4)
        ),
    )


def simulate(
    days: float = 180.0,
    step: float = 0.25,
    params: Parameters = Parameters(),
    initial_state: Optional[State] = None,
) -> List[Dict[str, float]]:
    """Simula a epidemia e devolve uma linha por instante amostrado."""
    params.validate()
    if not math.isfinite(days) or days <= 0:
        raise ValueError("A duração da simulação deve ser positiva e finita.")
    if not math.isfinite(step) or step <= 0:
        raise ValueError("O passo de integração deve ser positivo e finito.")

    population = 100_000.0
    state = initial_state if initial_state is not None else (
        population - 1.0,
        0.0,
        1.0,
        0.0,
        params.background_contamination_source / params.contamination_decay_rate,
    )
    if len(state) != len(STATE_NAMES) or any(
        not math.isfinite(value) or value < 0 for value in state
    ):
        raise ValueError("O estado inicial deve conter cinco valores finitos não negativos.")
    if sum(state[:4]) <= 0:
        raise ValueError("A população humana inicial deve ser maior que zero.")

    times = [0.0]
    while times[-1] < days:
        next_time = min(times[-1] + step, days)
        if next_time <= times[-1]:
            raise ValueError("O passo de integração é pequeno demais para a duração escolhida.")
        times.append(next_time)

    results: List[Dict[str, float]] = []
    current_time = 0.0
    for next_time in times:
        if next_time > current_time:
            state = rk4_step(state, current_time, next_time - current_time, params)
            if any(not math.isfinite(value) or value < 0 for value in state):
                raise ValueError(
                    "A integração gerou valores inválidos; reduza o passo de integração."
                )
            current_time = next_time
        row = {"dia": next_time}
        row.update(zip(STATE_NAMES, state))
        results.append(row)
    return results


def write_csv(rows: Sequence[Dict[str, float]], output: Path) -> None:
    """Grava as séries temporais em CSV com cabeçalho."""
    with output.open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=("dia",) + STATE_NAMES)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Simula leptospirose SEIR com contaminação ambiental."
    )
    parser.add_argument("--dias", type=float, default=180.0, help="Duração da simulação.")
    parser.add_argument("--passo", type=float, default=0.25, help="Passo de integração em dias.")
    parser.add_argument(
        "--inicio-enchente",
        type=float,
        default=Parameters.flood_start_day,
        help="Dia em que começa o pulso de contaminação.",
    )
    parser.add_argument(
        "--duracao-enchente",
        type=float,
        default=Parameters.flood_duration_days,
        help="Duração do pulso de contaminação em dias.",
    )
    parser.add_argument(
        "--intensidade-enchente",
        type=float,
        default=Parameters.flood_source_rate,
        help="Fonte adicional de contaminação durante o pulso.",
    )
    parser.add_argument(
        "--saida",
        type=Path,
        default=Path("resultados_leptospirose.csv"),
        help="Caminho do CSV de saída.",
    )
    args = parser.parse_args()
    params = Parameters(
        flood_start_day=args.inicio_enchente,
        flood_duration_days=args.duracao_enchente,
        flood_source_rate=args.intensidade_enchente,
    )
    rows = simulate(days=args.dias, step=args.passo, params=params)
    write_csv(rows, args.saida)
    peak = max(rows, key=lambda row: row["I"])
    print(
        "Simulação concluída: "
        f"{len(rows)} registros; pico de infectados de {peak['I']:.0f} "
        f"no dia {peak['dia']:.1f}; arquivo: {args.saida}"
    )


if __name__ == "__main__":
    main()
