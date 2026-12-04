# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

using Test
import Logging
using Numav

include("helpers.jl")

@testset "Numav.jl" begin
    Numav._disable_progress_bar = true
    Logging.with_logger(Logging.NullLogger()) do
        # inputs, one file per step of setting up a simulation
        include("simulation.jl")
        include("frequency.jl")
        include("mesh.jl")
        include("materials.jl")
        include("sources.jl")
        # running and results
        include("run.jl")
        include("output.jl")
        include("physics.jl")
        include("accuracy.jl")
        # internal helpers
        include("utils.jl")
    end
end
