#!/usr/bin/env julia
# AC branch overload check over solved dispatches of a campaign scratch directory.
#
#   julia --project=pm-solver pm-solver/ac_overload_check.jl <scratch_dir> <out.tsv>
#
# For every dispatch directory with a solved ac.m (written only on AC PF convergence),
# computes apparent power at both ends of each branch from the solved voltages
# (PowerModels.calc_branch_flow_ac) and compares to RATE_A. Writes one row per
# dispatch: dispatch, n_overloaded, worst_branch, worst_MVA, rate_MVA, worst_ratio.

using PowerModels

PowerModels.silence()

function main(args)
    length(args) == 2 || error("usage: ac_overload_check.jl <scratch_dir> <out.tsv>")
    root, out = args
    dirs = sort(filter(d -> startswith(d, "h") && isfile(joinpath(root, d, "ac.m")), readdir(root)))
    println("dispatches with ac.m: ", length(dirs))
    open(out, "w") do io
        println(io, "dispatch\tn_overloaded\tn_rated\tworst_branch\tworst_MVA\trate_MVA\tworst_ratio")
        for (k, d) in enumerate(dirs)
            data = PowerModels.parse_file(joinpath(root, d, "ac.m"))
            base = data["baseMVA"]
            flows = PowerModels.calc_branch_flow_ac(data)["branch"]
            n_over = 0
            n_rated = 0
            worst_ratio = 0.0
            worst = ("", 0.0, 0.0)
            for (i, br) in data["branch"]
                rate = br["rate_a"]
                rate <= 0 && continue
                n_rated += 1
                fl = flows[i]
                s = max(hypot(fl["pf"], fl["qf"]), hypot(fl["pt"], fl["qt"]))
                ratio = s / rate
                ratio > 1 + 1e-6 && (n_over += 1)
                if ratio > worst_ratio
                    worst_ratio = ratio
                    worst = ("$(br["f_bus"])-$(br["t_bus"])", s * base, rate * base)
                end
            end
            println(io, join((d, n_over, n_rated, worst[1], round(worst[2], digits = 1),
                              round(worst[3], digits = 1), round(worst_ratio, digits = 4)), "\t"))
            k % 500 == 0 && println("  $(k)/$(length(dirs))")
        end
    end
    println("wrote ", out)
end

main(ARGS)
