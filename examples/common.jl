# Simulations, figures, and summary shared by the examples.
#
#   julia --project=examples examples/COMPleib_AC1.jl                 shows the figures
#   julia --project=examples examples/COMPleib_AC1.jl --save FOLDER   writes them to PNG files

using ControlSystemsBase, LinearAlgebra, Plots, Printf, SOFOpt

const figures = Pair{String,Plots.Plot}[]

spectral_abscissa(A) = maximum(real, eigvals(A))

"Prints the size of the plant, its spectral abscissa, and the ranks of the Kalman matrices."
function checks(A, B, C; tolerance=1e-9)
    println("States $(size(A, 1)), inputs $(size(B, 2)), outputs $(size(C, 1))")
    @printf("Open-loop spectral abscissa  %.6g\n", spectral_abscissa(A))
    println("Controllability matrix rank  ", rank(ctrb(A, B); atol=tolerance))
    println("Observability matrix rank    ", rank(obsv(A, C); atol=tolerance))
end

"Response of the plant. The input has one row for each time."
simulate(A, B, C, u, t, x0) = lsim(ss(A, B, C, 0), permutedims(u), t; x0)

function plot_open_loop(A, B, C, u, t, x0, title; states=1:size(A, 1))
    response = simulate(A, B, C, u, t, x0)
    outputs = plot(t, response.y'; title="$title: open loop", ylabel="Outputs", legend=false)
    push!(figures, "$title open loop" =>
        plot(outputs, plot(t, response.x[states, :]'; xlabel="Time (s)", ylabel="States", legend=false); layout=(2, 1)))
end

"Free responses with the given full-state gains: outputs in one figure, states in another."
function plot_closed_loops(A, B, C, gains, t, x0, title; states=1:size(A, 1))
    outputs = plot(; title="$title: closed loop", xlabel="Time (s)", ylabel="Outputs")
    panels = map(enumerate(gains)) do (k, (name, K))
        response = simulate(A - B * K, B, C, zeros(length(t), size(B, 2)), t, x0)
        labels = permutedims([name; fill("", size(C, 1) - 1)])
        plot!(outputs, t, response.y'; color=k, linestyle=(:solid, :dash, :dot)[k], label=labels)
        plot(t, response.x[states, :]'; title="$title: $name", ylabel="States", legend=false)
    end
    push!(figures, "$title outputs" => outputs)
    push!(figures, "$title states" => plot(panels...; layout=(length(panels), 1), size=(700, 230 * length(panels))))
end

function report(A, B, C, K_lqr, rho_alpha, result)
    alpha_lqr, alpha = spectral_abscissa(A - B * K_lqr), spectral_abscissa(A - B * result.Ky * C)
    println("\nFull-state LQR gain:")
    show(IOContext(stdout, :limit => true), MIME("text/plain"), K_lqr)
    println("\n\nStatic output feedback gain Ky:")
    show(IOContext(stdout, :limit => true), MIME("text/plain"), result.Ky)
    @printf("\n\n%-18s%16s%20s\n", "", "cost", "spectral abscissa")
    @printf("%-18s%16.10g%20.6g\n", "Full-state LQR", result.lqr_cost, alpha_lqr)
    @printf("%-18s%16.10g%20.6g\n", "SOFOpt", result.output_cost, alpha)
    @printf("%-34s%20.6g\n", "Requested bound", rho_alpha * alpha_lqr)
    @printf("Cost increase %.4g %%, %s\n", 100 * (result.output_cost / result.lqr_cost - 1), result.status)
end

function show_figures()
    save = findfirst(==("--save"), ARGS)
    for (name, figure) in figures
        if save === nothing
            display(figure)
            print("$name. Press Enter to continue.")
            readline()
        else
            savefig(figure, joinpath(mkpath(ARGS[save+1]), replace(name, " " => "_") * ".png"))
        end
    end
    empty!(figures)
end
