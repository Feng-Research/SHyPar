using Statistics
using Base.Threads
using Base.Threads: atomic_add!

function HyperEFs(ar, L, R, name)

	ar_new = Any[]

	idx_mat = Any[]

	Neff = zeros(Float64, mxF(ar))

	W = ones(Float64, length(ar))

	@inbounds for loop ∈ 1:L

		println("Coarsening level: $loop")

		mx = mxF(ar)
		## expansions

		A1 = CliqueSampling1(ar, W, mx)
		A2 = CliqueSampling2(ar, W, mx)
		A3 = CliqueSampling3(ar, W, mx)
		A4 = CliqueSampling4(ar, W, mx)


		## computing the smoothed vectors
		initial = 0
		SmS = 300
		interval = 20
		Nrv = 1
		Nsm = Int((SmS - initial) / interval)

		Ah1 = SparseMatrixCSC{Float64, Int}(A1)
		Ah2 = SparseMatrixCSC{Float64, Int}(A2)
		Ah3 = SparseMatrixCSC{Float64, Int}(A3)
		Ah4 = SparseMatrixCSC{Float64, Int}(A4)
		Ntot = Nrv * Nsm


		SV1 = zeros(Float64, mx, Ntot)
		for ii ∈ 1:Nrv
			sm = zeros(mx, Nsm)
			Random.seed!(1)
			randstring()
			rv = (rand(Float64, size(A1, 1)) .- 0.5) .* 2
			sm = FilterGB(Ah1, mx; k = 300, interval = 20, self_loop = 0.1, rv = vec(rv))
			SV1[:, ((ii-1)*Nsm+1):(ii*Nsm)] = sm
		end



		SV2 = zeros(Float64, mx, Ntot)
		for ii ∈ 1:Nrv
			sm = zeros(mx, Nsm)
			Random.seed!(1)
			randstring()
			rv = (rand(Float64, size(A2, 1)) .- 0.5) .* 2
			sm = FilterGB(Ah2, mx; k = 300, interval = 20, self_loop = 0.1, rv = vec(rv))
			SV2[:, ((ii-1)*Nsm+1):(ii*Nsm)] = sm
		end



		SV3 = zeros(Float64, mx, Ntot)
		for ii ∈ 1:Nrv
			sm = zeros(mx, Nsm)
			Random.seed!(1)
			randstring()
			rv = (rand(Float64, size(A3, 1)) .- 0.5) .* 2
			sm = FilterGB(Ah3, mx; k = 300, interval = 20, self_loop = 0.1, rv = vec(rv))
			SV3[:, ((ii-1)*Nsm+1):(ii*Nsm)] = sm
		end



		SV4 = zeros(Float64, mx, Ntot)
		for ii ∈ 1:Nrv
			sm = zeros(mx, Nsm)
			Random.seed!(1)
			randstring()
			rv = (rand(Float64, size(A4, 1)) .- 0.5) .* 2
			sm = FilterGB(Ah4, mx; k = 300, interval = 20, self_loop = 0.1, rv = vec(rv))
			SV4[:, ((ii-1)*Nsm+1):(ii*Nsm)] = sm
		end


		SVp = zeros(Float64, mx, 4 * Ntot)
		## Smoothed vectors Pool
		SVp = hcat(SV1, SV2, SV3, SV4)

		## Make all the smoothed vectors orthogonal to each other
		QRpool = qr(SVp)

		SVp = Matrix(QRpool.Q)

		Q_H = zeros(Float64, size(SVp, 2))

		## Computing the ratios

		Eratio_p = zeros(Float64, length(ar), size(SVp, 2))
		for jj ∈ 1:size(SVp, 2)
			hscore = HSC(ar, SVp[:, jj])
			Q_H[jj] = sum(hscore)
			Eratio_p[:, jj] = hscore ./ sum(hscore)
		end

		# ## Approximating the effective resistance of hyperedges
		# ## by selecting the top ratio
		E2 = sort(Eratio_p, dims = 2, rev = true)
		Evec = E2[:, 1]

		if loop == 1
			Rinit = Evec
			Rinit = ((Rinit ./ maximum(Rinit)) .* 20) .+ 2
			open("$name.ER", "w") do io
				for ii in 1:length(Rinit)
					println(io, Rinit[ii])
				end
			end
		end

		# Adding the effective resistance of super nodes from previous levels
		@inbounds for kk ∈ 1:length(ar)
			nd2 = ar[kk]
			Evec[kk] = Evec[kk] + sum(Neff[nd2])
		end


		## Normalizing the ERs
		P = Evec ./ maximum(Evec)

		##
		RT = R * maximum(Evec)

		## Choosing a ratio of the hyperedges for contraction
		Nsample = length(findall(x -> x <= RT, Evec))


		PosP = sortperm(P[:, 1])
		W[PosP[1:Nsample]] = W[PosP[1:Nsample]] .* (1 .+ 1 ./ P[PosP[1:Nsample]])

		Pos = sortperm(W, rev = true)
		## low-ER diameter clustering which starts by contracting
		# the hyperedges with low ER diameter
		flag = falses(mx)

		val = 1

		idx = zeros(Int, mx)

		Neff_new = zeros(Float64, 0)

		@inbounds for ii ∈ 1:Nsample

			nd = ar[Pos[ii]]

			fg = flag[nd]

			fd1 = findall(x -> x == 0, fg)


			if length(fd1) > 1

				nd = nd[fd1]

				idx[nd] .= val

				# flag the discovered nodes
				flag[nd] .= 1

				val += 1

				## creating the super node weights
				new_val = Evec[Pos[ii]] + sum(Neff[nd])

				append!(Neff_new, new_val)

			end # endof if

		end #end of for ii

		## indexing the isolated nodes
		fdz = findall(x -> x == 0, idx)

		V = vec(val:(val+length(fdz)-1))

		idx[fdz] = V
		## Adding the weight of isolated nodes
		append!(Neff_new, Neff[fdz])

		## generating the coarse hypergraph
		ar_new = Any[]
		@inbounds for ii ∈ 1:length(ar)
			nd = ar[ii]
			nd_new = unique(idx[nd])
			push!(ar_new, sort(nd_new))
		end #end of for ii

		## Keeping the edge weights of non unique elements
		fdnu = unique(z -> ar_new[z], 1:length(ar_new))
		W2 = W[fdnu]

		## removing the repeated hyperedges
		ar_new = ar_new[fdnu]

		### removing hyperedges with cardinality of 1
		HH = INC(ar_new)
		ss = sum(HH, dims = 2)
		fd1 = findall(x -> x == 1, ss[:, 1])
		deleteat!(ar_new, fd1)
		deleteat!(W2, fd1)

		## Finding the cluster neighbors
		Neff_atomic = [Atomic{Float64}(w) for w in Neff_new]
		nclusters = maximum(idx)
		# ar_int = Vector{Int}[Int.(e) for e in ar_new]
		ar_int = [Int.(e) for e in ar_new]

		# If no hyperedges remain after filtering, skip local clustering
		if isempty(ar_int)
			println("Warning: No hyperedges remain after filtering at level $loop. Skipping local clustering.")
			break
		end

		isolated_cluster_ids = unique([idx[v] for v in fdz])

		# Only build neighbors for isolated clusters
		isolated_nbrs = build_isolated_cluster_neighbors(ar_int, isolated_cluster_ids)


		dims      = size(SVp, 2)
		centroids = zeros(Float64, nclusters, dims)
		counts    = zeros(Int, nclusters)

		## calculating each cluster's effective resistance
		@inbounds for v in 1:length(idx)
			c               = idx[v]
			centroids[c, :] .+= SVp[v, :]
			counts[c]       += 1
		end
		centroids ./= counts

		mxd = length(idx)
		inc_weight = zeros(Float64, mxd)

		for (he_idx, he) in enumerate(ar)
			w = Evec[he_idx]
			@inbounds for v in he
				inc_weight[v] += w
			end
		end

		invQH = 1.0 ./ Q_H

		## Resistance based Local clustering
		@threads for t in eachindex(fdz)
			v = fdz[t]
			iso_id = idx[v]
			neighIDs = get(isolated_nbrs, iso_id, Int[])

			isempty(neighIDs) && continue

			rowvec = reshape(@view(SVp[v, :]), 1, :)
			Delta = abs.(centroids[neighIDs, :] .- rowvec)
			dists = vec(maximum(Delta .* reshape(invQH, 1, :), dims = 2))
			best = neighIDs[argmin(dists)]#Find minimum distance

			idx[v] = best#Merge with best cluster

			inc_vertex = Neff_atomic[iso_id][]
			# edge_sum = inc_weight[v]
			atomic_add!(Neff_atomic[best], inc_vertex)
		end

		#calculate new supernode effective Resistance
		Neff_new = Float64[x[] for x in Neff_atomic]


		ar_new1 = Any[]
		@inbounds for ii ∈ 1:length(ar)

			nd = ar[ii]
			nd_new = unique(idx[nd])
			push!(ar_new1, sort(nd_new))
		end

		## Keeping the edge weights of non unique elements
		fdnu = unique(z -> ar_new1[z], 1:length(ar_new1))

		W3 = W[fdnu]

		## removing the repeated hyperedges
		ar_new1 = ar_new1[fdnu]

		### removing hyperedges with cardinality of 1
		HH = INC(ar_new1)
		ss = sum(HH, dims = 2)
		fd1 = findall(x -> x == 1, ss[:, 1])
		deleteat!(ar_new1, fd1)
		deleteat!(W3, fd1)

		Neff = Neff_new

		W = W3

		push!(idx_mat, idx)
		idxx = CLidx(idx_mat)
		ar = ar_new1


		filename = "$name.L$(loop).EFs.idx"
		open(filename, "w") do io
			for ii in 1:length(idxx)
				println(io, idxx[ii])
			end
		end
	end #end for loop


end

