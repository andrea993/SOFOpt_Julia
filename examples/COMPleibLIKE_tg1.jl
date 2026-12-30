# Model inspired by a turbine generator, with 10 states and only 4 gain entries. It is not the TG1 model of COMPleib.
# Three electromechanical modes, a slow process, and a weakly damped auxiliary mode, with weak couplings.
include("common.jl")

mode(frequency, damping) = [0 1; -frequency^2 -2*damping*frequency]

A = Matrix(cat(mode(0.75, 0.035), mode(1.45, 0.045), mode(2.40, 0.070), [-0.12 0.08; -0.04 -0.18], mode(0.32, 0.020); dims=(1, 2)))
# Couplings, with the row and the column of each entry. The last one makes the auxiliary mode slightly unstable.
for (i, j, value) in [(2, 3, 0.18), (4, 1, -0.12), (4, 5, 0.16), (6, 3, -0.10), (7, 2, 0.08), (8, 4, -0.06), (9, 7, 0.10),
                      (10, 8, -0.08), (2, 9, 0.06), (4, 9, -0.04), (10, 1, 0.05), (9, 9, 0.035)]
    A[i, j] += value
end
B = [0 0.85 0 0.25 0 0.10 0.35 0.05 0 0.20
     0 0.15 0 0.75 0 0.45 0.05 0.30 0 0.65]'
C = [1.00 0.15 0.35 0.05 0.10 0.00 0.20 0.00 0.15 0.00
     0.15 0.00 0.80 0.12 0.45 0.08 0.00 0.15 0.35 0.05]
Q, R, x0 = Matrix(Diagonal([10, 1, 10, 1, 5, 0.5, 2, 2, 8, 1])), Matrix(0.5I, 2, 2), ones(10) / sqrt(10)

checks(A, B, C)
t = 0:0.01:25
u = zeros(length(t), 2)
u[200:350, 1] .= 1.0
u[600:750, 2] .= -0.6
plot_open_loop(A, B, C, u, t, x0, "TG-like")

rho_alpha = 0.2
K_lqr = lqr(Continuous, A, B, Q, R)
result = sofopt(A, B, C, Q, R, x0; rho_alpha)

report(A, B, C, K_lqr, rho_alpha, result)
plot_closed_loops(A, B, C, ["Full-state LQR" => K_lqr, "SOFOpt" => result.Ky * C], 0:0.01:20, x0, "TG-like")
show_figures()
