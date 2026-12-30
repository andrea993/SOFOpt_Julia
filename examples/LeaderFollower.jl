# A leader and seven followers, each controlled only from its three local measurements.
# The gain is block diagonal: all the other entries are fixed to zero with constraint_gain.
include("common.jl")

agents = 8
agent = Matrix(1.0I, agents, agents)
A = kron(agent, [0 1 0; 0 -0.2 0; 1 0 0])
B = kron(agent, [0, 1, 0])
# Relative position and velocity with respect to the preceding agent, and integral of the relative position.
T = Matrix(1.0I, 3agents, 3agents)
for k in 4:3:3agents
    A[k+2, k-3] = -1
    T[k:k+1, k-3:k-2] = -[1 0; 0 1]
end
position_matrix = kron(agent, [1 0 0])

# In the coordinates T*x every agent measures its own three states.
A, B, C = T * A / T, T * B, Matrix(1.0I, 3agents, 3agents)
constraint_gain = kron(agent, ones(1, 3)) .== 0

Q = Matrix(Diagonal(repeat([100, 1e-6, 0.1], agents)))
R = 0.1 * agent
x0 = repeat([100.0, 1.0, 1.0], agents)
x0[1] = 200

rho_alpha = 0.1
K_lqr = lqr(Continuous, A, B, Q, R)
result = sofopt(A, B, C, Q, R, x0; constraint_gain, rho_alpha)

report(A, B, C, K_lqr, rho_alpha, result)
plot_closed_loops(A, B, position_matrix, ["Full-state LQR" => K_lqr, "SOFOpt" => result.Ky * C], 0:0.02:10, x0, "Leader-follower")
show_figures()
