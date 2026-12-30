# Chain of 25 masses with springs and dampers: 50 states, 5 forces, and 10 measurements.
include("common.jl")

N = 25
masses = [1 + 0.15 * sin(2pi * i / N) for i in 1:N]
# Weak springs and dampers to the ground, and slightly different ones between neighbours.
stiffness, damping = Matrix(0.08I, N, N), Matrix(0.015I, N, N)
for i in 1:N-1
    stiffness[i:i+1, i:i+1] += (1 + 0.20 * sin(2pi * i / (N - 1))) * [1 -1; -1 1]
    damping[i:i+1, i:i+1] += 0.035 * (1 + 0.20 * cos(2pi * i / (N - 1))) * [1 -1; -1 1]
end

# The state contains the positions and then the velocities. Each force acts on a mass and, less, on its neighbours.
forces = zeros(N, 5)
for (j, mass) in enumerate([2, 7, 13, 19, 24])
    forces[mass-1:mass+1, j] = [0.25, 1, 0.25]
end
A = [zeros(N, N) I; -stiffness./masses -damping./masses]
B = [zeros(N, 5); forces ./ masses]

C = zeros(10, 2N)
C[1, 1:4] = [1.0, 0.6, 0.3, 0.1]  # local positions
for (row, first) in [(2, 5), (3, 10), (4, 15)]
    C[row, first:first+4] = [0.2, 0.5, 1.0, 0.5, 0.2]
end
C[5, 22:25] = [0.1, 0.3, 0.6, 1.0]
for (row, first) in [(6, 3), (7, 11), (8, 20)]  # local velocities
    C[row, N+first:N+first+2] = [0.4, 1.0, 0.4]
end
C[9, 1:N] = range(1.0, 0.3; length=N) / N  # mean position and shape of the chain
C[10, 1:N] = normalize(sin.(pi * (1:N) / N))

Q = Matrix(Diagonal([25.0; fill(10.0, N - 2); 25.0; ones(N)]))
R = Matrix(0.25I, 5, 5)
x0 = [0.15 * sin.(pi * (1:N) / N) + 0.05 * sin.(4pi * (1:N) / N); zeros(N)]

checks(A, B, C; tolerance=1e-8)
t = 0:0.05:30
u = zeros(length(t), 5)
u[80:120, 1] .= 1.0
u[180:230, 5] .= -0.8
plot_open_loop(A, B, C, u, t, x0, "Spring-damper chain"; states=1:N)

rho_alpha = 0.5
K_lqr = lqr(Continuous, A, B, Q, R)
result = sofopt(A, B, C, Q, R, x0; rho_alpha)  # about 10 seconds

report(A, B, C, K_lqr, rho_alpha, result)
plot_closed_loops(A, B, C, ["Full-state LQR" => K_lqr, "SOFOpt" => result.Ky * C], 0:0.02:20, x0, "Spring-damper chain"; states=1:N)
show_figures()
