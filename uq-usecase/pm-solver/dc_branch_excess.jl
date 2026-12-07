#!/usr/bin/env julia
# Unconstrained DC OPF flows vs original ratings.
#
#   julia --project=pm-solver pm-solver/dc_branch_excess.jl <relaxed.m> <rated.m>
#
# <relaxed.m>: dispatch case with RATE_A relaxed (solved, unconstrained by line limits)
# <rated.m>:   the same case with the original RATE_A values (used only for limits)
# Prints branches whose flow in the relaxed solution exceeds the original rating,
# sorted by excess. These are the candidate binding corridors of the constrained OPF.

using PowerModels, JuMP, Ipopt

PowerModels.silence()

function main(args)
    length(args) == 2 || error("usage: dc_branch_excess.jl <relaxed.m> <rated.m>")
    data = PowerModels.parse_file(args[1])
    rated = PowerModels.parse_file(args[2])
    base = data["baseMVA"]

    opt = optimizer_with_attributes(
        Ipopt.Optimizer, "print_level" => 0, "sb" => "yes", "tol" => 1e-8, "max_iter" => 300,
    )
    result = solve_dc_opf(data, opt)
    println("termination: ", result["termination_status"])
    result["termination_status"] in (JuMP.OPTIMAL, JuMP.LOCALLY_SOLVED) || return

    rows = []
    for (i, br) in data["branch"]
        rate = rated["branch"][i]["rate_a"]
        rate <= 0 && continue
        pf = result["solution"]["branch"][i]["pf"]
        excess = abs(pf) - rate
        excess > 1e-6 || continue
        push!(rows, (i, br["f_bus"], br["t_bus"], abs(pf) * base, rate * base, excess * base))
    end
    sort!(rows, by = r -> -r[6])
    println("overloaded branches under unconstrained DC OPF: ", length(rows))
    println("branch\tfrom\tto\t|pf|_MW\trateA_MW\texcess_MW")
    for r in rows
        println(join((r[1], r[2], r[3], round(r[4], digits = 1), round(r[5], digits = 1), round(r[6], digits = 1)), "\t"))
    end
end

main(ARGS)
