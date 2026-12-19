# numerical-methods

`Fortran 90` · `Python 3`

> - **EN** — Standalone library of numerical methods thought for computational physics projects. Originally, they were written in **Fortran 90** for the *Computational Physics* course at the **University of Barcelona (UB)** and later translated to **Python** when incorporated into this repository.
> - **CA** — Llibreria independent de mètodes numèrics pensada per projectes de física computacional. Originalment, van ser programats en **Fortran 90** en el marc de l'assignatura de *Física Computacional* de la **Universitat de Barcelona (UB)** i traduïts posteriorment a **Python** en incorporar-los a aquest repositori.
> - **ES** — Librería independiente de métodos numéricos pensada para proyectos de física computacional. Originalmente, fueron programados en **Fortran 90** en el contexto de la asignatura de *Física Computacional* de la **Universidad de Barcelona (UB)** y traducidos posteriormente a **Python** al incorporarlos a este repositorio.
---

## Modules / Mòduls / Módulos

Every module exists in both `Fortran/` (`.f90`) and `Python/` (`.py`).

| Category | Modules |
| :--- | :--- |
| `integration/` | `trapezoidal`, `simpson`, `simpson_3_8` |
| `interpolation/` | `0_order_interpolation`, `1_order_interpolation` |
| `monte-carlo/` | `crude_monte_carlo`, `sampling_monte_carlo` |
| `ode-solvers/` | `euler`, `improved_euler`, `rk4`, `poisson_2D` |
| `random-variable/` | `box_muller`, `rejection_sampling`, `order_n_central_moment`, `histogram_representation` |
| `root-finding/` | `bisection`, `newton_raphson`, `secant` |