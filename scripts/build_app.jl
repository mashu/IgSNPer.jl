#!/usr/bin/env julia

using PackageCompiler

const ROOT = normpath(joinpath(@__DIR__, ".."))
const BUILD_DIR = joinpath(ROOT, "build")
const APP_DIR = joinpath(BUILD_DIR, "IgSNPerApp")

mkpath(BUILD_DIR)

create_app(
    ROOT,
    APP_DIR;
    executables = ["igsnper" => "julia_main"],
    force = true,
    incremental = true,
)

println("Built app at: $(APP_DIR)")
