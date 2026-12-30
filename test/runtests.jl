using LinearAlgebra, SOFOpt, Test

A = [-1 0 1 0; 0 -1 0 -1; -1 0 -1 -1; 0 1 -1 -1]
B = [0 0; 0 0; 1 0; 0 1]
C = [1 0 0 0; 0 1 0 0]
Q, R, x0 = C' * C, 0.05 * Matrix(1.0I, 2, 2), ones(4)
constraint_gain, constraint_values = Bool[1 0; 0 1], [0.2 0; 0 0]

"Cost of a gain from the Lyapunov equation, infinite if the closed loop is unstable."
function cost(Ky)
    M, K = A - B * Ky * C, Ky * C
    maximum(real, eigvals(M)) >= 0 && return Inf
    return dot(x0, lyap(Matrix(M'), Q + K' * R * K), x0)
end

@testset "Fixed entries and cost: $options" for options in
        [(;), (; spectral_measure="logsumexp"), (; Kx0=zeros(2, 4)), (; use_P_precond=false)]
    result = sofopt(A, B, C, Q, R, x0; constraint_gain, constraint_values, options...)
    @test result.status == "XTOL_REACHED"
    @test result.Ky[constraint_gain] ≈ constraint_values[constraint_gain] atol = 1e-8
    @test result.Kx ≈ result.Ky * C atol = 1e-8
    @test result.output_cost ≈ cost(result.Ky) rtol = 1e-9
    @test result.output_cost ≈ 1.0082220833841467 rtol = 1e-5
    @test result.lqr_cost < result.output_cost
end

@testset "Defaults" begin
    free = sofopt(A, B, C, Q, R, x0)
    diagonal = sofopt(A, B, C, Q, R, x0; constraint_gain=.!Bool[1 0; 0 1])
    @test free.output_cost <= diagonal.output_cost
    @test abs(diagonal.Ky[1, 2]) + abs(diagonal.Ky[2, 1]) <= 1e-8
end

@testset "Invalid inputs" begin
    @test_throws ArgumentError sofopt(A * NaN, B, C, Q, R, x0)
    @test_throws "Inconsistent matrix dimensions" sofopt(A, B, C, Q, R, x0[1:3])
    @test_throws "dimensions" sofopt(A, B, C, Q, R, x0; constraint_gain=trues(3, 3))
    @test_throws "Kx0" sofopt(A, B, C, Q, R, x0; Kx0=zeros(2, 5))
    @test_throws "spectral measure" sofopt(A, B, C, Q, R, x0; spectral_measure="unknown")
end
