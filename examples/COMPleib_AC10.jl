# AC10 of COMPleib: aeroelastic model of a Boeing 767 at the flutter condition, with 55 states and only 4 gain entries.
# The data are not included: ac10.mat is downloaded next to this file at the first run.
include("common.jl")
using Downloads

"Real matrices of an uncompressed MAT file of version 5, by name."
function read_mat(path)
    types = Dict(1 => Int8, 2 => UInt8, 3 => Int16, 4 => UInt16, 5 => Int32, 6 => UInt32, 7 => Float32, 9 => Float64)
    function element(io)
        type = read(io, UInt32)
        if type >> 16 != 0  # short element: its size is in the same word
            return reinterpret(types[type & 0xffff], read(io, 4)[1:type>>16])
        end
        bytes = read(io, UInt32)
        data = reinterpret(types[type], read(io, bytes))
        skip(io, mod(-Int(bytes), 8))
        return data
    end
    matrices = Dict{String,Matrix{Float64}}()
    open(path) do io
        seek(io, 128)
        while !eof(io)
            read(io, UInt32) == 14 || error("$path is not an uncompressed MAT file")
            next = read(io, UInt32) + position(io)
            _, dimensions, name, values = (element(io) for _ in 1:4)
            matrices[String(UInt8.(name))] = reshape(values, dimensions...)
            seek(io, next)
        end
    end
    return matrices
end

path = joinpath(@__DIR__, "ac10.mat")
isfile(path) || Downloads.download("https://raw.githubusercontent.com/andrea993/SOFOpt_MATLAB/main/Examples/ac10.mat", path)
data = read_mat(path)
A, B, C = data["A"], data["B"], data["C"]
n, inputs = size(B)
Q, R, x0 = Matrix(1.0I, n, n), Matrix(1.0I, inputs, inputs), ones(n) / sqrt(n)

checks(A, B, C)
t = 0:0.01:5
u = zeros(length(t), inputs)
u[80:130, 1] .= 1.0
u[180:240, 2] .= -0.5
plot_open_loop(A, B, C, u, t, x0, "AC10")

rho_alpha = 0.2
K_lqr = lqr(Continuous, A, B, Q, R; scaling='S')  # badly scaled plant
# A smoother shift than the default c = 500. With "logsumexp" this plant needs beta >= 200.
result = sofopt(A, B, C, Q, R, x0; rho_alpha, c=100)

report(A, B, C, K_lqr, rho_alpha, result)
plot_closed_loops(A, B, C, ["Full-state LQR" => K_lqr, "SOFOpt" => result.Ky * C], 0:0.01:10, x0, "AC10")
show_figures()
