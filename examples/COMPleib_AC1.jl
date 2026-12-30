# Aircraft model AC1 of COMPleib, compared with the gain reported for HIFOO in https://arxiv.org/abs/math/0609028.
include("common.jl")

A = [0 0 1.132 0 -1
     0 -0.0538 -0.1712 0 0.0705
     0 0 0 1 0
     0 0.0485 0 -0.8556 -1.013
     0 -0.2909 0 1.053 -0.6859]
B = [0 0 0
     -0.12 1 0
     0 0 0
     4.419 0 -1.665
     1.575 0 -0.0732]
C = Matrix(1.0I, 3, 5)
Q, R, x0 = Matrix(1.0I, 5, 5), Matrix(1.0I, 3, 3), ones(5)

checks(A, B, C)
t = 0:0.01:10
u = zeros(length(t), 3)
u[100:180, 1] .= 1.0
u[250:330, 2] .= -0.5
u[400:460, 3] .= 0.8
plot_open_loop(A, B, C, u, t, x0, "AC1")

rho_alpha = 0.5
K_lqr = lqr(Continuous, A, B, Q, R)
result = sofopt(A, B, C, Q, R, x0; rho_alpha)

# The reference uses u = K*y instead of u = -Ky*y.
Ky_hifoo = -[0.1778 -0.06802 -2.760
             0.6741 -1.402 2.051
             1.463 2.957 -1.568]

report(A, B, C, K_lqr, rho_alpha, result)
@printf("Spectral abscissa of the HIFOO reference %.6g\n", spectral_abscissa(A - B * Ky_hifoo * C))
plot_closed_loops(A, B, C, ["Full-state LQR" => K_lqr, "SOFOpt" => result.Ky * C, "HIFOO reference" => Ky_hifoo * C], t, x0, "AC1")
show_figures()
