# SOFOpt_Julia

Julia interface of [SOFOpt](https://github.com/andrea993/SOFOpt), a library for structured static output feedback of
continuous-time linear systems. For the plant

```text
dx/dt = A x + B u,   y = C x,   u = -Ky y
```

it computes the gain `Ky` that minimizes the quadratic cost

```text
J = integral of (x' Q x + u' R u) dt,   x(0) = x0,
```

with prescribed values for any entry of `Ky` and a bound on the spectral abscissa of the closed loop. The method is described in
the [SOFOpt README](https://github.com/andrea993/SOFOpt#readme). This package only calls the shared library: there is no
Julia version of the algorithm. For MATLAB and GNU Octave see [SOFOpt_MATLAB](https://github.com/andrea993/SOFOpt_MATLAB).

## Install

Requirements: Julia 1.10, CMake 3.21, a C++17 compiler, Eigen 3, LAPACK, and NLopt.

```sh
git clone --recurse-submodules https://github.com/andrea993/SOFOpt_Julia
```

```julia
using Pkg
Pkg.develop(path="SOFOpt_Julia")
Pkg.build("SOFOpt")   # builds the library
Pkg.test("SOFOpt")
```

Use `Pkg.develop` on the local copy: `Pkg.add` with the address of the repository does not download the submodule with the library.
The package has no dependencies outside the standard library. To use a library built separately, set the environment variable
`SOFOPT_LIBRARY` to its path.

The package is tested on Linux with Julia 1.11, 1.12, and 1.13. On Windows it has not been tested: `Pkg.build` uses the preset `SOFOpt-MSVC` of the SOFOpt README.

## Use

```julia
using LinearAlgebra, SOFOpt

A = [-1 0 1 0; 0 -1 0 -1; -1 0 -1 -1; 0 1 -1 -1]
B = [0 0; 0 0; 1 0; 0 1]
C = [1 1 0 0; 0 1 0 0]
Q, R, x0 = I(4), I(2), ones(4)

result = sofopt(A, B, C, Q, R, x0; rho_alpha=0.5)
println(result.Ky, " ", result.output_cost, " ", result.lqr_cost)
println(eigvals(A - B * result.Ky * C))
```

To prescribe entries of `Ky`, pass a Boolean matrix that selects them and, if they are not zero, their values:

```julia
constraint_gain = Bool[1 0; 0 1]
constraint_values = [0.25 0; 0 0]
result = sofopt(A, B, C, Q, R, x0; constraint_gain, constraint_values)  # Ky[1, 1] = 0.25, Ky[2, 2] = 0
```

| Option | Default | Meaning |
| --- | --- | --- |
| `rho_alpha` | `0.1` | The spectral abscissa must not exceed `rho_alpha` times that of the full-state LQR closed loop. It is the main tuning parameter: a larger value asks for a faster closed loop and can increase the cost. |
| `spectral_measure` | `"energytrace"` | Smooth upper bound of the spectral abscissa. `"energytrace"` is differentiable for every matrix; `"logsumexp"` is not where eigenvalues coalesce, but its gradient is cheaper for large systems. |
| `beta` | `nothing` | Accuracy of the smooth bound. `nothing` selects `1e4` for `"energytrace"` and `100` for `"logsumexp"`. Do not reuse a value tuned for the other measure. |
| `r`, `c` | `1e-5`, `500` | Offset and sharpness of the shift that keeps the cost defined for unstable gains. |
| `use_P_precond` | `true` | Use the LQR Riccati solution as a preconditioner. |
| `Kx0` | `nothing` | Initial full-state gain, also unstable. `nothing` selects the LQR gain, which is recommended. |

The result has the fields

| Field | Meaning |
| --- | --- |
| `Ky` | Static output feedback gain. |
| `Kx` | Equivalent state feedback gain, `Ky C`. |
| `lqr_cost` | Cost of the full-state LQR gain, a lower bound. |
| `output_cost` | Cost of `Ky`. |
| `status` | Message of the optimizer, `"XTOL_REACHED"` when it stops by itself. |

**Check the result.** The problem is not convex, the gain is a local solution, and the optimizer can stop before convergence, with
a warning. Compute the eigenvalues of `A - B*Ky*C` before using the gain. Invalid inputs raise an error.

## Examples

The examples have their own environment, with [ControlSystemsBase](https://github.com/JuliaControl/ControlSystems.jl) for the LQR
gain and the simulations, and Plots:

```sh
julia --project=examples -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=examples examples/COMPleib_AC1.jl
```

| Example | LQR cost | SOFOpt cost | Increase | LQR abscissa | SOFOpt abscissa | Bound |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `COMPleib_AC1`: aircraft model AC1 of COMPleib, compared with a HIFOO gain | 13.4735 | 14.3283 | 6.34 % | -0.5621 | -0.2811 | -0.2810 |
| `COMPleib_AC10`: aeroelastic model AC10 of COMPleib, 55 states and 4 gain entries | 11856.87 | 2571321.13 | 21586 % | -0.08677 | -0.02096 | -0.01735 |
| `COMPleibLIKE_tg1`: model inspired by a turbine generator | 6.7670 | 10.5829 | 56.4 % | -0.1562 | -0.05496 | -0.03124 |
| `LeaderFollower`: eight agents with local measurements, block-diagonal gain | 6133290.86 | 6188934.01 | 0.91 % | -0.03162 | -0.02006 | -0.003162 |
| `RoomTemperature`: ten coupled rooms, three heaters, four sensors | 14.2695 | 14.2706 | 0.008 % | -0.1048 | -0.05316 | -0.05239 |
| `SpringDampers_x25`: chain of 25 masses, 5 forces, 10 measurements | 6.5927 | 6.7425 | 2.27 % | -0.08135 | -0.04118 | -0.04068 |

They are the examples of SOFOpt_MATLAB, with the same results. The chain is sensitive to rounding errors: its cost changes by a few
percent with the compiler and the numerical libraries. `COMPleib_AC10` downloads its data at the first run.

| AC1 | Spring-damper chain |
| --- | --- |
| ![States of AC1 with the LQR, SOFOpt, and HIFOO gains](examples/images/AC1_states.png) | ![Positions of the chain with the LQR and SOFOpt gains](examples/images/Spring-damper_chain_states.png) |

## License

[MIT](LICENSE). The SOFOpt library is under the Mozilla Public License 2.0.
