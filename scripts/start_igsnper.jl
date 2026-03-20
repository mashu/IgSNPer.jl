#!/usr/bin/env julia

import Pkg
const ROOT = normpath(joinpath(@__DIR__, ".."))
Pkg.activate(ROOT)

using IgSNPer

function main(argv::Vector{String}=ARGS)
    IgSNPer.real_main(argv)
    return 0
end

main()
