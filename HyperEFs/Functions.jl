using StatsBase  # for countmap or not
using Statistics
using Base.Threads
# using CUDA


# using Threads
## Input: input dataset in hMetis format
# Outout: hypergraph array
function ReadInp(input)

	io = open(input, "r")

	ar = Any[]
	while !eof(io)
		rr = zeros(Int, 0)
		ln = readline(io)
		sp = split(ln)

		for kk ∈ 1:length(sp)
			r = parse(Int, sp[kk])
			append!(rr, r)
		end #kk
		push!(ar, rr)

	end

	ar = deleteat!(ar, 1)

	return ar

end #end of function


## Input: hypergraph array
# Outout: sparse incidence matrix
function INC(ar)

	col = zeros(Int, 0)
	row = zeros(Int, 0)



	for iter ∈ 1:length(ar)
		cc = (iter) * ones(Int, length(ar[iter]))
		rr = ar[iter]

		append!(col, cc)
		append!(row, rr)
	end

	row = row

	val = ones(Float64, length(row))

	mat = sparse(col, row, val)

	return mat
end

## Input: hypergraph array
# Output: number of nodes in hypergraph
function mxF(ar)

	mx2 = Int(0)
	aa = Int(0)

	for i ∈ 1:length(ar)

		mx2 = max(aa, maximum(ar[i]))
		aa = mx2

	end
	return mx2

end

function CliqueSampler(hyperedge::Vector{Int}, edge_weights::Float64; sample_num::Int = 1)

	len = length(hyperedge)
	I = Int[]
	J = Int[]
	V = Float64[]

	if len < 2
		# raise an error
		error("The number of node in an hyperedge must be at least 2.")
	else
		# Sort the hyperedge node by node weights
		equivalent_node_weights = 2 * edge_weights / (len - 1)
		node_weights = fill(equivalent_node_weights, len)
		cumulative_sum = cumsum(node_weights)
		total_weights = cumulative_sum[end]

		if len == 2
			push!(I, hyperedge[1])
			push!(J, hyperedge[2])
			push!(V, node_weights[1] * node_weights[2] / total_weights)
		else
			o = Base.Order.ord(isless, identity, false, Base.Order.Forward) # for ascending order sorting

			for _ in 1:sample_num

				for i in 1:(len-1)
					new_edeg_weights = node_weights[i] * (total_weights - cumulative_sum[i]) / total_weights / sample_num

					# sample the target node
					r = rand() * (total_weights - cumulative_sum[i]) + cumulative_sum[i]
					j = searchsortedfirst(cumulative_sum, r, 1, len, o)

					i = hyperedge[i]
					j = hyperedge[j]

					if i > j
						temp = j
						j = i
						i = temp
					end


					push!(I, i)
					push!(J, j)
					push!(V, new_edeg_weights)

				end # for

			end # for


		end # if
	end # if

	return I, J, V

end

function CliqueSampling1(ar, W, mx)
	I_list = zeros(Int64, 0)
	J_list = zeros(Int64, 0)
	V_list = zeros(Float32, 0)
	for i in 1:length(ar)
		I, J, V = CliqueSampler(ar[i], W[i]; sample_num = 1)
		append!(I_list, I)
		append!(J_list, J)
		append!(V_list, V)
	end

	adj = sparse(I_list, J_list, V_list, mx, mx)
	AC = adj + adj'
	return AC
end

function CliqueSampling2(ar, W, mx)
	I_list = zeros(Int64, 0)
	J_list = zeros(Int64, 0)
	V_list = zeros(Float32, 0)
	for i in 1:length(ar)
		ax = length(ar[i])
		if ax < 5000
			sample_num = ceil(Int32, 0.02 * ax)  # e.g., 2% of size
			sample_num = max(sample_num, 1)      # Ensure at least 1
		else
			sample_num = 100
		end
		I, J, V = CliqueSampler(ar[i], W[i]; sample_num = sample_num)
		append!(I_list, I)
		append!(J_list, J)
		append!(V_list, V)
	end

	adj = sparse(I_list, J_list, V_list, mx, mx)
	AC = adj + adj'
	return AC
end

function CliqueSampling3(ar, W, mx)
	I_list = zeros(Int64, 0)
	J_list = zeros(Int64, 0)
	V_list = zeros(Float32, 0)
	for i in 1:length(ar)
		ax = length(ar[i])
		if ax < 2500
			sample_num = ceil(Int32, 0.04 * ax)  # e.g., 2% of size
			sample_num = max(sample_num, 1)      # Ensure at least 1
		else
			sample_num = 100
		end
		I, J, V = CliqueSampler(ar[i], W[i]; sample_num = sample_num)
		append!(I_list, I)
		append!(J_list, J)
		append!(V_list, V)
	end

	adj = sparse(I_list, J_list, V_list, mx, mx)
	AC = adj + adj'
	return AC
end

function CliqueSampling4(ar, W, mx)
	I_list = zeros(Int64, 0)
	J_list = zeros(Int64, 0)
	V_list = zeros(Float32, 0)
	for i in 1:length(ar)
		ax = length(ar[i])
		if ax < 1250
			sample_num = ceil(Int32, 0.08 * ax)  # e.g., 2% of size
			sample_num = max(sample_num, 1)      # Ensure at least 1
		else
			sample_num = 100
		end
		I, J, V = CliqueSampler(ar[i], W[i]; sample_num = sample_num)
		append!(I_list, I)
		append!(J_list, J)
		append!(V_list, V)
	end

	adj = sparse(I_list, J_list, V_list, mx, mx)
	AC = adj + adj'
	return AC
end


## Input: a set of random vectors, smoothing steps, star matrix, number of nodes in hypergraph
# index of the first selected smoothed vector, interval among the selected smoothed vectors, total number of smoothed vectors
# Output: a set of smoothed vectors



using SuiteSparseGraphBLAS
using LinearAlgebra, Random


## Input: a set of random vectors, smoothing steps, star matrix, number of nodes in hypergraph
# index of the first selected smoothed vector, interval among the selected smoothed vectors, total number of smoothed vectors
# Output: a set of smoothed vectors
function FilterGB(Ah::SparseMatrixCSC{Float64, Int}, mx;
	k::Int = 300, interval::Int = 20,
	self_loop::Float64 = 0.1, rv::Union{Nothing, AbstractVector{<:Real}} = nothing,
	seed::Int = 1)
	n = size(Ah, 1)
	@assert size(Ah, 1) == size(Ah, 2)

	GA = GBMatrix(Ah)                           # A
	if self_loop != 0.0
		Iidx = 1:n
		GI = GBMatrix(Iidx, Iidx, fill(1.0, n), n, n)
		GA = GA + self_loop .* GI               # A + εI
	end

	dGB   = reduce(+, GA; dims = 1)               # column sums
	d     = vec(Matrix(dGB))
	dinv2 = 1.0 ./ sqrt.(d)
	D     = GBMatrix(1:n, 1:n, dinv2, n, n)     # D^{-1/2}

	sm = if rv === nothing
		Random.seed!(seed)
		GBVector(2 .* rand(n) .- 1)
	else
		@assert length(rv) == n
		GBVector(Array(rv))
	end

	function center_normalize!(x::GBVector)
		μ = reduce(+, x) / n
		x .= x .- μ
		nrm2 = reduce(+, x .* x)
		x .= x ./ sqrt(nrm2)
		return x
	end
	center_normalize!(sm)

	nsnaps = fld(k, interval)
	V = Matrix{Float64}(undef, mx, nsnaps)
	c = 0
	for t in 1:k
		sm = D * (GA * (D * sm))               # sm ← D*A*D*sm
		center_normalize!(sm)
		if t % interval == 0
			c += 1
			V[:, c] = vec(Matrix(extract(sm, 1:mx)))
		end
	end
	return V
end


## Input: hypergraph array, and a set of smoothed vectors
# Output: hyperedge scores
function HSC(ar, SV)
	score = zeros(eltype(SV), length(ar))
	@inbounds Threads.@threads for i in eachindex(ar)
		nodes = ar[i]
		SS = axes(SV, 2)
		for j in axes(SV, 2)
			mx, mn = -Inf, +Inf
			for node in nodes
				x = SV[node, j]
				mx = ifelse(x > mx, x, mx)
				mn = ifelse(x < mn, x, mn)
			end
			score[i] += (mx - mn)^2
		end
	end
	return score
end

# Optimized: Find neighbors only for isolated clusters
function build_isolated_cluster_neighbors(ar_new::Vector{<:AbstractVector{<:Integer}},
	isolated_cluster_ids::Vector{Int})

	# Only allocate for isolated clusters
	isolated_set = Set(isolated_cluster_ids)
	nbrs = Dict{Int, Set{Int}}()

	# Initialize empty neighbor sets for isolated clusters
	for iso_id in isolated_cluster_ids
		nbrs[iso_id] = Set{Int}()
	end

	# Process each hyperedge
	for he in ar_new
		length(he) < 2 && continue

		# Check if this hyperedge contains any isolated clusters
		isolated_in_he = [c for c in he if c in isolated_set]
		isempty(isolated_in_he) && continue

		# For each isolated cluster in this hyperedge, 
		# add all other clusters as neighbors
		for iso_c in isolated_in_he
			for other_c in he
				if iso_c != other_c
					push!(nbrs[iso_c], other_c)
				end
			end
		end
	end

	# Convert to the format expected by your merging code
	# Return a dict mapping isolated_cluster_id -> neighbors
	return Dict(iso => collect(neighbors) for (iso, neighbors) in nbrs)
end

## Input: hypergraph array
# Output: an array showing the hyperedges belong to each node
function HyperNodes(ar)

	H = INC(ar)

	NH1 = Any[]

	rr1 = H.rowval

	cc1 = H.colptr

	for i ∈ 1:size(H, 2)

		st = cc1[i]

		ed = cc1[i+1] - 1

		push!(NH1, rr1[st:ed])

	end

	return NH1

end

## The output file shows the cluster that every nodes belong to it
function CLidx(idx_mat)
	V = 1:maximum(idx_mat[end])
	for ii ∈ 1:length(idx_mat)
		idx1 = idx_mat[end-ii+1]
		idx1 = filter(index -> index <= length(V), idx1)
		if isempty(idx1)  # Check if idx1 becomes empty to avoid errors
			break
		end
		V = V[idx1]
	end
	return V
end
# end # module
