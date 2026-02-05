using Statistics
using SparseArrays
using Random
using LinearAlgebra


include("HyperEFs.jl")
include("Functions.jl")

if length(ARGS) < 2
	println("""
	Usage:  julia Run_HyperEFs.jl <hypergraph_file> <L> [R]

	  <hypergraph_file>   e.g. Titan05.hgr   (relative or absolute path)
	  <L>                 integer           (e.g. 1)
	  [R]                 float   (optional, default = 1.0)
	""")
	exit(1)
end

filename = ARGS[1]                                  # hypergraph file
L        = parse(Int, ARGS[2])                      # coarse-level count
R        = length(ARGS) ≥ 3 ? parse(Float64, ARGS[3]) : 1.0

# ──────────────────────────────
# 2. Locate the file (relative to this script if a bare name is given)
# ──────────────────────────────
script_dir = @__DIR__                               # directory of this script
data_file  = isabspath(filename) ? filename :
joinpath(script_dir, "..", "data", filename)
# ──────────────────────────────
ar = ReadInp(data_file)             # <– uses your existing ReadInp()
HyperEFs(ar, L, R, filename)
