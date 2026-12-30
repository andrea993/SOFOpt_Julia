# Temperatures of ten coupled rooms, with three heaters and four sensors.
include("common.jl")

n = 10
A = Matrix(-0.2I, n, n)
for (distance, coupling) in [(1, 0.15), (2, 0.05)]
    A .+= diagm(distance => fill(coupling, n - distance), -distance => fill(coupling, n - distance))
end
B = zeros(n, 3)
for heater in 1:3
    B[3heater-2:3heater+1, heater] = [0.8, 0.6, 0.4, 0.2]
end
C = zeros(4, n)
for sensor in 1:3
    C[sensor, 3sensor-2:3sensor] = [1, 0.5, 0.25]
end
C[4, [3, 6, 9, 10]] = [0.25, 0.25, 0.25, 1]
Q, R, x0 = Matrix(1.0I, n, n), Matrix(1.0I, 3, 3), ones(n)

checks(A, B, C)
t = 0:0.1:20
u = zeros(length(t), 3)
u[50:70, 1] .= 1.0
plot_open_loop(A, B, C, u, t, x0, "Room temperature")

rho_alpha = 0.5
K_lqr = lqr(Continuous, A, B, Q, R)
result = sofopt(A, B, C, Q, R, x0; rho_alpha)

report(A, B, C, K_lqr, rho_alpha, result)
plot_closed_loops(A, B, C, ["Full-state LQR" => K_lqr, "SOFOpt" => result.Ky * C], t, x0, "Room temperature")
show_figures()
