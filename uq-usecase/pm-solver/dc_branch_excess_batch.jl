#!/usr/bin/env julia
# Batch form of dc_branch_excess.jl: relaxes RATE_A in memory, one row per dispatch.
#
#   julia --project=pm-solver pm-solver/dc_branch_excess_batch.jl <list.txt> <out.tsv>
#
# <list.txt>: one dcin.m path per line (original ratings)
# <out.tsv>:  dispatch, termination, n_overloaded, branches as idx:from-to:excess_MW joined by ';'

using PowerModels, JuMP, Ipopt

PowerModels.silence()

const RELAX_PU = 1e4

function solve_one(path)
    rated = PowerModels.parse_file(path)
    data = deepcopy(rated)
    for (_, br) in data["branch"]
        br["rate_a"] = RELAX_PU
    end
    base = rated["baseMVA"]

    opt = optimizer_with_attributes(
        Ipopt.Optimizer, "print_level" => 0, "sb" => "yes", "tol" => 1e-8, "max_iter" => 300,
    )
    result = solve_dc_opf(data, opt)
    term = string(result["termination_status"])
    result["termination_status"] in (JuMP.OPTIMAL, JuMP.LOCALLY_SOLVED) || return term, []

    rows = []
    for (i, br) in data["branch"]
        rate = rated["branch"][i]["rate_a"]
        rate <= 0 && continue
        pf = result["solution"]["branch"][i]["pf"]
        excess = abs(pf) - rate
        excess > 1e-6 || continue
        push!(rows, (i, br["f_bus"], br["t_bus"], excess * base))
    end
    sort!(rows, by = r -> -r[4])
    return term, rows
end

function main(args)
    length(args) == 2 || error("usage: dc_branch_excess_batch.jl <list.txt> <out.tsv>")
    paths = String.(filter(!isempty, strip.(readlines(args[1]))))
    open(args[2], "w") do io
        println(io, "dispatch\ttermination\tn_overloaded\tbranches")
        for path in paths
            dispatch = basename(dirname(path))
            try
                term, rows = solve_one(path)
                blist = join(
                    ["$(r[1]):$(r[2])-$(r[3]):$(round(r[4], digits = 1))" for r in rows], ";",
                )
                println(io, join((dispatch, term, length(rows), blist), "\t"))
            catch err
                println(io, join((dispatch, "error", 0, sprint(showerror, err)), "\t"))
            end
            flush(io)
        end
    end
end

main(ARGS)
