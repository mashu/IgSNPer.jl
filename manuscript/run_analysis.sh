#!/bin/bash

# Check if we're in the correct directory
if [ ! -f "Project.toml" ]; then
    echo "Error: Project.toml not found in the current directory."
    echo "Please run this script from the directory containing Project.toml."
    exit 1
fi

# Function to run Julia commands
run_julia_command() {
    if ! julia --project=. -e "$1"; then
        echo "Error: Julia command failed."
        exit 1
    fi
}

# Initialize the project and install dependencies
echo "Initializing project and installing dependencies..."
run_julia_command "using Pkg; Pkg.instantiate(); Pkg.status()"

# Precompile the project
echo "Precompiling the project..."
run_julia_command "using Pkg; Pkg.precompile()"

# Run Analysis-V.jl
echo "Running Analysis-V.jl..."
if ! julia --project=. Analysis-V.jl; then
    echo "Error: Analysis-V.jl failed to run successfully."
    exit 1
fi

# Run Analysis-DJ.jl
echo "Running Analysis-DJ.jl..."
if ! julia --project=. Analysis-DJ.jl; then
    echo "Error: Analysis-DJ.jl failed to run successfully."
    exit 1
fi

echo "Both analysis scripts have been run successfully."
