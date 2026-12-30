"""
Structured static output feedback of continuous-time linear systems.

    using SOFOpt
    result = sofopt(A, B, C, Q, R, x0; rho_alpha=0.5)
    result.Ky

Interface of the SOFOpt library, https://github.com/andrea993/SOFOpt.
"""
module SOFOpt

using Libdl

export sofopt

"""
Values returned by the library.

- `Ky`: static output feedback gain, `u = -Ky*y`
- `Kx`: equivalent state feedback gain, `Ky*C`
- `lqr_cost`: cost of the full-state LQR gain, a lower bound
- `output_cost`: cost of `Ky`
- `status`: message of the optimizer, `"XTOL_REACHED"` when it stops by itself
"""
struct Result
    Ky::Matrix{Float64}
    Kx::Matrix{Float64}
    lqr_cost::Float64
    output_cost::Float64
    status::String
end

struct Output  # OptimOutput_C of SOFOpt_LibItf.h
    Kx::Ptr{Float64}
    Ky::Ptr{Float64}
    init_cost::Float64
    optim_cost::Float64
    result::NTuple{256,UInt8}
end

"""
    sofopt(A, B, C, Q, R, x0; options...) -> Result

Static output feedback `u = -Ky*y` that minimizes the LQR cost from the initial state `x0`.
The plant is `dx/dt = A*x + B*u`, `y = C*x`, and the cost is the integral of `x'*Q*x + u'*R*u`.

Options:

- `constraint_gain`: Boolean matrix, inputs by outputs. Where it is true, the entry of `Ky` is fixed.
- `constraint_values`: values of the fixed entries, zero by default.
- `rho_alpha = 0.1`: the spectral abscissa of the closed loop must not exceed `rho_alpha` times that of the LQR one.
- `spectral_measure = "energytrace"`: smooth upper bound of the spectral abscissa, `"energytrace"` or `"logsumexp"`.
- `beta = nothing`: accuracy of the smooth bound. `nothing` selects `1e4` for `"energytrace"` and `100` for `"logsumexp"`.
- `r = 1e-5`, `c = 500`: offset and sharpness of the shift that keeps the cost defined for unstable gains.
- `use_P_precond = true`: use the LQR Riccati solution as a preconditioner.
- `Kx0 = nothing`: initial full-state gain, also unstable. `nothing` selects the LQR gain, which is recommended.

The problem is not convex, the gain is a local solution, and the optimizer can stop before convergence: check the eigenvalues
of `A - B*Ky*C`.
"""
function sofopt(A::AbstractMatrix{<:Real}, B::AbstractMatrix{<:Real}, C::AbstractMatrix{<:Real}, Q::AbstractMatrix{<:Real},
                R::AbstractMatrix{<:Real}, x0::AbstractVector{<:Real};
                constraint_gain::AbstractMatrix{Bool}=falses(size(B, 2), size(C, 1)),
                constraint_values::AbstractMatrix{<:Real}=zeros(size(constraint_gain)),
                rho_alpha::Real=0.1, spectral_measure::AbstractString="energytrace", beta::Union{Real,Nothing}=nothing,
                r::Real=1e-5, c::Real=500, use_P_precond::Bool=true, Kx0::Union{AbstractMatrix{<:Real},Nothing}=nothing)
    A, B, C, Q, R, constraint_values = Matrix{Float64}.((A, B, C, Q, R, constraint_values))
    x0, constraint_gain = Vector{Float64}(x0), Matrix{Bool}(constraint_gain)
    Kx0 = Kx0 === nothing ? zeros(0, 0) : Matrix{Float64}(Kx0)
    all(M -> all(isfinite, M), (A, B, C, Q, R, x0)) || throw(ArgumentError("the matrices must have finite entries"))

    output = GC.@preserve Kx0 ccall(dlsym(library(), :SOFOpt_Solve_C), Output,
        (Ptr{Float64}, Cint, Cint, Ptr{Float64}, Cint, Cint, Ptr{Float64}, Cint, Cint,
         Ptr{Float64}, Cint, Cint, Ptr{Float64}, Cint, Cint, Ptr{Float64}, Cint,
         Ptr{Float64}, Cint, Cint, Ptr{Bool}, Cint, Cint, Ptr{Float64}, Cint, Cint,
         Bool, Cdouble, Cdouble, Cdouble, Cdouble, Cstring),
        A, size(A, 1), size(A, 2), B, size(B, 1), size(B, 2), C, size(C, 1), size(C, 2),
        Q, size(Q, 1), size(Q, 2), R, size(R, 1), size(R, 2), x0, length(x0),
        isempty(Kx0) ? C_NULL : pointer(Kx0), size(Kx0, 1), size(Kx0, 2),
        constraint_gain, size(constraint_gain, 1), size(constraint_gain, 2),
        constraint_values, size(constraint_values, 1), size(constraint_values, 2),
        use_P_precond, rho_alpha, something(beta, 0), r, c, spectral_measure)
    status = String(collect(Iterators.takewhile(!iszero, output.result)))
    output.Ky == C_NULL && error("SOFOpt: $status")
    status == "XTOL_REACHED" || @warn "SOFOpt stopped with $status: check the gain"
    return Result(take(output.Ky, size(B, 2), size(C, 1)), take(output.Kx, size(B, 2), size(A, 1)), output.init_cost,
                  output.optim_cost, status)
end

# Shared library -------------------------------------------------------------------------------------------------------

function library()
    build = joinpath(dirname(@__DIR__), "SOFOpt", "out", "build")
    default = Sys.iswindows() ? joinpath(build, "SOFOpt-MSVC", "bin", "SOFOpt_Lib.dll") :
              joinpath(build, "SOFOpt-Linux", "lib", "libSOFOpt_Lib." * dlext)
    path = get(ENV, "SOFOPT_LIBRARY", default)
    isfile(path) || error("$path not found. Build it with: using Pkg; Pkg.build(\"SOFOpt\")")
    return dlopen(path)
end

"Copies a matrix allocated by the library and releases it."
function take(data, rows, columns)
    matrix = copy(unsafe_wrap(Array, data, (rows, columns)))
    @static if Sys.iswindows()
        ccall((:free, "ucrtbase"), Cvoid, (Ptr{Cvoid},), data)
    else
        Libc.free(data)
    end
    return matrix
end

end
