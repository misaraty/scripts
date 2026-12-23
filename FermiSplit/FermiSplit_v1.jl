using Dates

const ROOT = @__DIR__
const RESULTS = joinpath(ROOT, "result_v1")
const JOB = get(ENV, "FERMISPLIT_RUN", "")
function cpu_list()
    line=only(
        filter(s->startswith(s, "Cpus_allowed_list:"), readlines("/proc/self/status")),
    )
    ids=Int[]
    for span in split(strip(split(line, ':')[2]), ',')
        z=parse.(Int, split(span, '-'))
        append!(ids, first(z):last(z))
    end
    ids
end
function start_job()
    wall=time_ns()
    Sys.islinux() ||
        error("This release uses Linux CPU affinity. Run on Ubuntu with taskset.")
    cpus=cpu_list()
    freq(i)=joinpath("/sys/devices/system/cpu", "cpu$i", "cpufreq", "cpuinfo_max_freq")
    speed(i)=try
        parse(Int, strip(read(freq(i), String)))
    catch
        0
    end
    cpu=argmax(speed, cpus)
    cpu in cpus || error("CPU $cpu unavailable. Allowed CPUs: $cpus")
    path=joinpath(RESULTS, Dates.format(now(), "yyyymmdd_HHMMSS")*"_"*string(getpid()))
    mkpath(path)
    binary=joinpath(Sys.BINDIR, "julia")
    cmd=`taskset -c $cpu $binary --startup-file=no --threads=1 --gcthreads=1 $(abspath(@__FILE__))`
    vars=Dict(
        "FERMISPLIT_RUN"=>path,
        "FERMISPLIT_CPU"=>string(cpu),
        "JULIA_NUM_THREADS"=>"1",
        "JULIA_NUM_PRECOMPILE_TASKS"=>"1",
        "JULIA_PKG_PRECOMPILE_AUTO"=>"0",
        "OPENBLAS_NUM_THREADS"=>"1",
        "MKL_NUM_THREADS"=>"1",
        "OMP_NUM_THREADS"=>"1",
        "BLIS_NUM_THREADS"=>"1",
    )
    println("FermiSplit | CPU ", cpu, " | ", path)
    open(joinpath(path, "FermiSplit.log"), "w") do log
        proc=run(pipeline(addenv(cmd, vars); stdout = log, stderr = log); wait = false)
        open(joinpath(path, "FermiSplit.log")) do reader
            while process_running(proc)
                n=filesize(joinpath(path, "FermiSplit.log"))-position(reader)
                n>0 && write(stdout, read(reader, n))
                flush(stdout)
                sleep(0.5)
            end
            print(stdout, read(reader, String))
        end
        wait(proc)
        success(proc) || error("Calculation failed. See "*path)
        msg="Total process time including initialization and checks (s) = "*string(
            (time_ns()-wall)*1e-9,
        )
        println(log, msg)
        println(msg)
    end
end
if isempty(JOB)
    start_job()
else
    import Pkg
    function environment()
        @assert cpu_list()==[parse(Int, ENV["FERMISPLIT_CPU"])]
        @assert Threads.nthreads()==1
        dir=joinpath(JOB, "environment")
        Pkg.activate(dir)
        Pkg.add([
            Pkg.PackageSpec(; name = "DFTK", version = "0.8.2"),
            Pkg.PackageSpec(; name = "PseudoPotentialData", version = "0.3.2"),
        ])
    end

    environment()

    using DFTK, PseudoPotentialData, LinearAlgebra, Statistics, Printf, Dates, SHA, Random
    const FAMILY="cp2k.nc.sr.pbe.v0_1.largecore.gth"
    const TEMP=0.01
    const MAXITER=60
    const TOL=1e-6
    const REFERENCE_TOL=1e-8
    const SEED=UInt64(42)
    const HARTREE=27.211386245988
    const BOHR=0.529177210903
    const VARIANTS=(:SharedSolver, :BCR, :DMRC, :FermiSplit)

    DFTK.disable_threading()
    BLAS.set_num_threads(1)
    @assert Threads.nthreads()==DFTK.get_DFTK_threads()==DFTK.FFTW.get_num_threads()==BLAS.get_num_threads()==1
    @assert DFTK.mpi_nprocs(DFTK.MPI.COMM_WORLD)==1

    struct Crystal
        name::String
        material::String
        group::String
        kind::Symbol
        elements::Vector{Symbol}
        a::Float64
        cutoff::Float64
        mesh::NTuple{3, Int}
        cell::NTuple{3, Int}
        role::String
    end

    function crystal(name, group, kind, elements, a, cutoff, k)
        Crystal(name, name, group, kind, elements, a, cutoff, (k, k, k), (1, 1, 1), "main")
    end
    function variant(
        c,
        suffix,
        role;
        cutoff = c.cutoff,
        mesh = c.mesh,
        cell = c.cell,
        kind = c.kind,
    )
        Crystal(
            c.name*"_"*suffix,
            c.name,
            c.group,
            kind,
            c.elements,
            c.a,
            cutoff,
            mesh,
            cell,
            role,
        )
    end
    const DISPLACEMENT_A=0.020
    const GROUPS=("metal", "semiconductor", "insulator")
    const HCP_C=Dict("Mg"=>6.07BOHR*1.623)
    const FAMILY_NAME=Dict(
        "Na"=>"alkali",
        "Mg"=>"alkaline_earth",
        "Ta"=>"group_5",
        "W"=>"group_6",
        "Al"=>"group_13",
    )

    function primary_structures()
        [
            crystal("Al", "metal", :fcc, [:Al], 4.04820566340795, 10, 4),
            crystal("W", "metal", :bcc, [:W], 3.16, 30, 4),
            crystal("Mg", "metal", :hcp, [:Mg], 3.21210567018121, 18, 2),
            crystal("Ta", "metal", :bcc, [:Ta], 3.3, 30, 4),
            crystal("Na", "metal", :bcc, [:Na], 4.23, 15, 4),
            crystal("GaAs", "semiconductor", :zincblende, [:Ga, :As], 5.653, 20, 3),
            crystal("BP", "semiconductor", :zincblende, [:B, :P], 4.5383, 30, 3),
            crystal("InAs", "semiconductor", :zincblende, [:In, :As], 6.0583, 30, 3),
            crystal("Si", "semiconductor", :diamond, [:Si], 5.429358183864779, 10, 4),
            crystal("GaSb", "semiconductor", :zincblende, [:Ga, :Sb], 6.09593, 30, 3),
            crystal("NaH", "insulator", :rocksalt, [:Na, :H], 4.88, 30, 3),
            crystal("BN", "insulator", :zincblende, [:B, :N], 3.6155, 40, 3),
            crystal("AlN", "insulator", :zincblende, [:Al, :N], 4.38, 35, 3),
            crystal("C", "insulator", :diamond, [:C], 3.56665440148622, 20, 3),
            crystal("LiH", "insulator", :rocksalt, [:Li, :H], 4.084, 30, 3),
        ]
    end

    function size_reference(c)
        base=only(d for d in primary_structures() if d.name==c.material)
        base.mesh[1]==4 ? c.material : c.material*"_k4"
    end

    function force_reference(c)
        length(c.elements)==1 && c.kind in (:fcc, :bcc) ? c.material*"_2x1x1" : c.material
    end

    function cases()
        primary=primary_structures()
        @assert all(g->count(c->c.group==g, primary)==5, GROUPS)
        specs=copy(primary)
        for c in primary
            for k in (c.mesh[1]==3 ? (2, 4) : c.mesh[1]==2 ? (4, 6) : (2, 6))
                push!(specs, variant(c, "k$k", "mesh"; mesh = (k, k, k)))
            end
            for offset in (5, 10)
                e=Int(c.cutoff)+offset
                push!(specs, variant(c, "E$e", "cutoff"; cutoff = e))
            end
            for cell in ((2, 1, 1), (2, 2, 1))
                mesh=(4, 4, 4) .÷ cell
                @assert mesh .* cell==(4, 4, 4)
                push!(specs, variant(c, join(cell, "x"), "size"; mesh, cell))
            end
            single=force_reference(c)!=c.name
            push!(
                specs,
                variant(
                    c,
                    "displaced",
                    "force";
                    mesh = single ? (2, 4, 4) : c.mesh,
                    cell = single ? (2, 1, 1) : c.cell,
                ),
            )
        end
        @assert length(unique(x.name for x in specs))==length(specs)==120
        for c in primary
            sub=filter(x->x.material==c.name, specs)
            @assert length(sub)==8
            @assert only(x for x in sub if x.name==size_reference(c)).mesh==(4, 4, 4)
            old=only(x for x in sub if x.name==force_reference(c))
            new=only(x for x in sub if x.role=="force")
            L, E, P=geometry(old)
            M, F, Q=geometry(new)
            @assert old.mesh==new.mesh && old.cell==new.cell && L==M && E==F
            @assert length(P)>1 && P[1:(end - 1)]==Q[1:(end - 1)]
            @assert isapprox(norm(L*(Q[end]-P[end]))*BOHR, DISPLACEMENT_A; atol = 1e-12)
        end
        specs
    end
    function geometry(c)
        a=c.a/BOHR
        k=c.kind
        L=(a/2)*[0.0 1 1; 1 0 1; 1 1 0]
        P=[zeros(3)]
        if k==:bcc
            L=(a/2)*[-1.0 1 1; 1 -1 1; 1 1 -1]
        elseif k==:hcp
            L=a*[1.0 -0.5 0.0; 0.0 sqrt(3)/2 0.0; 0.0 0.0 (HCP_C[c.material]/c.a)]
            P=[zeros(3), [2/3, 1/3, 1/2]]
        elseif k in (:diamond, :zincblende)
            P=[ones(3)/8, -ones(3)/8]
        elseif k==:rocksalt
            P=[zeros(3), fill(0.5, 3)]
        else
            @assert k==:fcc
        end
        E=length(c.elements)==1 ? fill(first(c.elements), length(P)) : copy(c.elements)
        if prod(c.cell)>1
            shifts=vec(collect(Iterators.product((0:(n - 1) for n in c.cell)...)))
            L=L*Diagonal(collect(c.cell))
            P=[(v .+ t) ./ c.cell for t in shifts for v in P]
            E=repeat(E, prod(c.cell))
        end
        if c.role=="force"
            P[end]=P[end]+L\[DISPLACEMENT_A/BOHR, 0.0, 0.0]
        end
        @assert length(P)==length(E)
        L, E, P
    end
    function make_basis(c::Crystal)
        L, E, P=geometry(c)
        fam=PseudoFamily(FAMILY)
        dic=Dict(x=>ElementPsp(x, fam) for x in unique(E))
        m=model_DFT(
            L,
            [dic[x] for x in E],
            P;
            functionals = PBE(),
            temperature = TEMP,
            smearing = DFTK.Smearing.FermiDirac(),
        )
        if length(E)==2 && E[1]!=E[2]
            anchor=m.positions[1]
            for i in eachindex(m.symmetries)
                op=m.symmetries[i]
                fixed=DFTK.SymOp(op.W, anchor-op.W*anchor)
                @assert isapprox(fixed, op; atol = 128eps(Float64))
                m.symmetries[i]=fixed
            end
        end
        PlaneWaveBasis(m; Ecut = c.cutoff, kgrid = collect(c.mesh))
    end

    elapsed(t) = (time_ns()-t)*1e-9

    struct StaticBlock
        idx::Matrix{Int32}
        fixed::Matrix{ComplexF64}
        work::Matrix{ComplexF64}
    end

    function static_block(h, g, rows = Colon())
        n = length(g)
        op = h.nonlocal_op
        if isnothing(op)
            A=zeros(ComplexF64, n, n)
        else
            P=rows isa Colon ? op.P : op.P[rows, :]
            A=P * op.D * P'
        end
        A[diagind(A)] .+= h.fourier_op.multiplier[rows]
        a, b, c = h.basis.fft_size
        idx = Matrix{Int32}(undef, n, n)
        @inbounds for j in 1:n, i in 1:n
            x, y, z = g[i]-g[j]
            idx[i, j] = 1 + mod(x, a) + a*(mod(y, b)+b*mod(z, c))
        end
        StaticBlock(idx, A, similar(A))
    end

    Base.@kwdef mutable struct Storage
        cache::Vector{StaticBlock} = StaticBlock[]
        vg::Vector{ComplexF64} = ComplexF64[]
        calls::Int = 0
        audit::Bool = false
        err::Float64 = 0.0
        dense::Bool = true
    end

    function assemble(block::StaticBlock, vg::Vector{ComplexF64})
        A=block.work
        @inbounds @simd for i in eachindex(A)
            A[i]=block.fixed[i]+vg[block.idx[i]]
        end
        A
    end

    struct Coarse
        rows::Vector{Int}
        u::Matrix{ComplexF64}
        d::Vector{Float64}
        meanV::Float64
    end

    struct Orbitals
        X::Matrix{ComplexF64}
        Y::Matrix{ComplexF64}
    end

    Base.@kwdef mutable struct TimeReversal
        coarse::Vector{Coarse}=Coarse[]
        inner::Storage=Storage()
        enabled::Bool=true
        delta::Bool=false
        gate::Bool=false
        pairing::Bool=false
        partner::Vector{Int}=Int[]
        maps::Vector{Vector{Int}}=Vector{Int}[]
        current::Vector{Any}=Any[]
        pairerr::Float64=0.0
        history::Vector{Orbitals}=Orbitals[]
        prevg::Vector{ComplexF64}=ComplexF64[]
        prior::Array{Float64, 3}=zeros(0, 0, 0)
        dv::Array{Float64, 3}=zeros(0, 0, 0)
        work::Array{ComplexF64, 3}=zeros(ComplexF64, 0, 0, 0)
        use_delta::Bool=false
        incerr::Float64=0.0
        logs::Vector{NTuple{3, Int}}=NTuple{3, Int}[]
        depth::Int=5
        shift::Float64=0.12
        full::Bool=false
        nextfull::Bool=false
        allok::Bool=true
        ratios::Vector{Float64}=Float64[]
        counts::Vector{NTuple{4, Int}}=NTuple{4, Int}[]
        err::Float64=0.0
        eigsecs::Float64=0.0
    end

    function update_block(M, X, kin, nc, tol, depth, shift, C0, avg, Y, cost)
        n, m=size(X)
        B=X
        for it in 0:depth
            F=eigen!(Hermitian(B'*Y))
            V=@view F.vectors[:, 1:m]
            d=F.values[1:m]
            U=B*V
            R=Y*V
            @inbounds for j in 1:m, i in 1:n
                R[i, j]-=U[i, j]*d[j]
            end
            rn=[norm(v) for v in eachcol(R)]
            ids=findall(x -> !(x<tol), view(rn, 1:nc))
            if isempty(ids)
                @inbounds for j in 1:m, i in 1:n
                    R[i, j]+=U[i, j]*d[j]
                end
                return (;
                    X = U,
                    AX = R,
                    λ = d,
                    residual_norms = rn,
                    n_matvec = cost,
                    n_iter = it,
                    converged = true,
                )
            end
            if it==depth || size(B, 2)+length(ids)>n
                return (;
                    X = U,
                    AX = R,
                    λ = d,
                    residual_norms = rn,
                    n_matvec = cost,
                    n_iter = it,
                    converged = false,
                )
            end
            W=R[:, ids]
            Z=C0.u'*W[C0.rows, :]
            @inbounds for j in eachindex(ids)
                λ=d[ids[j]]
                for i in axes(Z, 1)
                    Z[i, j]/=max(C0.d[i]+(avg-C0.meanV)-λ, shift)
                end
                for i in 1:n
                    W[i, j]/=max(kin[i]+avg-λ, shift)
                end
            end
            W[C0.rows, :]=C0.u*Z
            for pass in 1:2
                mul!(W, B, B'*W, -1.0, 1.0)
            end
            C=cholesky!(Hermitian(W'*W); check = false)
            if !issuccess(C) || minimum(abs, diag(C.U))<1e-10*maximum(abs, diag(C.U))
                return (;
                    X = U,
                    AX = R,
                    λ = d,
                    residual_norms = rn,
                    n_matvec = cost,
                    n_iter = it,
                    converged = false,
                )
            end
            rdiv!(W, C.U)
            B=hcat(B, W)
            Y=hcat(Y, M*W)
            cost+=length(ids)
        end
        error("Invalid expansion depth")
    end

    function build_pairs!(a, b)
        for (j, k) in enumerate(b.kpoints)
            push!(a.maps, Int[])
            push!(a.partner, 0)
            push!(a.current, nothing)
            v=DFTK.G_vectors(b, k)
            for i in 1:(j - 1)
                a.partner[i]==0 || continue
                p=b.kpoints[i]
                shift=p.coordinate+k.coordinate
                t=round.(Int, shift)
                norm(t-shift)<1e-12 || continue
                w=DFTK.G_vectors(b, p)
                length(w)==length(v) || continue
                ix=Dict(g=>l for (l, g) in enumerate(w))
                rows=[get(ix, -g-t, 0) for g in v]
                minimum(rows)>0 || continue
                a.maps[j]=rows
                a.partner[j]=i
                break
            end
        end
    end

    function transport(r, idx)
        (;
            X = conj.(r.X[idx, :]),
            λ = copy(r.λ),
            residual_norms = copy(r.residual_norms),
            n_iter = 0,
            n_matvec = 0,
            converged = r.converged,
        )
    end

    const ZM=Matrix{ComplexF64}

    struct OrbitalHistory
        psi::Vector{ZM}
        occ::Vector{Vector{Float64}}
    end

    Base.@kwdef mutable struct Engine
        shared::Bool=true
        response::Bool=true
        depth::Int=12
        rank::Int=100
        maxdense::Int=550
        pair::TimeReversal=TimeReversal()
        common::Vector{Vector{Int}}=Vector{Int}[]
        coarse::Vector{Coarse}=Coarse[]
        grid::Matrix{Int32}=zeros(Int32, 0, 0)
        localmat::ZM=zeros(ComplexF64, 0, 0)
        v::Vector{ComplexF64}=ComplexF64[]
        prev::Vector{ComplexF64}=ComplexF64[]
        diff::Vector{Vector{ComplexF64}}=Vector{ComplexF64}[]
        coeff::Vector{Float64}=Float64[]
        hist::Vector{OrbitalHistory}=OrbitalHistory[]
        calls::Int=0
        eigsecs::Float64=0.0
        respsecs::Float64=0.0
        nresponse::Int=0
        fallbacks::Int=0
        recoveries::Vector{NamedTuple}=NamedTuple[]
        copies::Int=0
        widths::Vector{Int}=Int[]
        mv::Vector{Int}=Int[]
        ratio::Float64=0.0
        audit::Bool=false
        err::Float64=0.0
        orth::Float64=0.0
        ok::Bool=true
        lastfull::Bool=false
    end

    function difftable(b, g)
        a, d, e=b.fft_size
        idx=Matrix{Int32}(undef, length(g), length(g))
        @inbounds for j in eachindex(g), i in eachindex(g)
            x, y, z=g[i]-g[j]
            idx[i, j]=1+mod(x, a)+a*(mod(y, d)+d*mod(z, e))
        end
        idx
    end

    function make_common!(a, b, m)
        build_pairs!(a.pair, b)
        a.pair.inner.dense=maximum(length(p.mapping) for p in b.kpoints)<=a.maxdense &&
                           sum(length(p.mapping)^2 for p in b.kpoints)<=6_000_000
        a.shared || return
        gs=[DFTK.G_vectors(b, k) for k in b.kpoints]
        maps=[Dict(g=>i for (i, g) in enumerate(t)) for t in gs]
        core=[g for g in first(gs) if all(d->haskey(d, g), maps)]
        sort!(core; by = g->sum(abs2, b.model.recip_lattice*g))
        resize!(core, min(length(core), max(min(a.rank, minimum(length, gs)÷3), 5m)))
        @assert length(core)>=m
        a.common=[[d[g] for g in core] for d in maps]
        a.grid=difftable(b, core)
        a.localmat=similar(a.grid, ComplexF64)
    end

    function begin_grid!(a, h, m)
        b=h.basis
        a.calls==1 && make_common!(a, b, m)
        a.v=vec(DFTK.fft(b, h.local_op.potential)) ./ sqrt(b.model.unit_cell_volume)
        if a.calls==1 && a.shared
            @inbounds @simd for j in eachindex(a.grid)
                a.localmat[j]=a.v[a.grid[j]]
            end
        end
        a.response || return
        t=time_ns()
        if !isempty(a.prev)
            dv=a.v-a.prev
            dv[1]=0
            if !isempty(a.diff)
                G=[real(dot(x, y)) for x in a.diff, y in a.diff]
                f=[real(dot(x, dv)) for x in a.diff]
                reg=Diagonal(max.(1e-18, 1e-5*diag(G)))
                a.coeff=clamp.((G+reg)\f, -1.0, 1.0)
            end
            pushfirst!(a.diff, dv)
            length(a.diff)>1 && pop!(a.diff)
        end
        a.prev=a.v
        a.respsecs+=elapsed(t)
    end

    function initialize_space!(a, h, k, X)
        m=size(X, 2)
        if a.shared
            rows=a.common[k]
            V=a.localmat
        else
            kin=h.fourier_op.multiplier
            rows=partialsortperm(
                kin,
                1:min(
                    length(kin),
                    max(
                        min(
                            a.rank,
                            minimum(length(p.mapping) for p in h.basis.kpoints) ÷ 3,
                        ),
                        5m,
                    ),
                ),
            )
            V=a.v[difftable(h.basis, DFTK.G_vectors(h.basis, h.kpoint)[rows])]
        end
        P=h.nonlocal_op.P[rows, :]
        H=V+P*h.nonlocal_op.D*P'
        H[diagind(H)].+=h.fourier_op.multiplier[rows]
        E=eigen!(Hermitian(H))
        push!(a.coarse, Coarse(rows, E.vectors, E.values, real(a.v[1])))
        B=zeros(ComplexF64, size(X))
        B[rows, :]=E.vectors[:, 1:m]
        B
    end

    function recover_block(a, h, X, k, tol, nc, prec)
        n, m=size(X)
        step=cld(a.calls, length(a.pair.partner))
        a.fallbacks+=1
        work=iters=0
        residual=Inf
        best=X
        for pad in (max(4, cld(m, 4)), max(12, cld(m, 2)))
            width=min(m+pad, (n-1)÷3)
            width>=m || break
            rng=MersenneTwister(Int(SEED)+31step+997k+pad)
            U=DFTK.ortho_qr(hcat(best, randn(rng, ComplexF64, n, width-m)))
            r=DFTK.lobpcg_hyper(
                h,
                U;
                prec,
                tol = 0.5tol,
                n_conv_check = nc,
                miniter = 1,
                maxiter = 240,
            )
            iters+=r.n_iter
            work+=r.n_matvec
            all(isfinite, r.X) || continue
            best=r.X[:, 1:m]
            d=real.(r.λ[1:m])
            AX=h*best
            work+=m
            rn=[norm(v) for v in eachcol(AX-best*Diagonal(d))]
            residual=maximum(view(rn, 1:nc))
            accepted=r.converged && residual<tol && norm(best'*best-I)<1e-8
            push!(
                a.recoveries,
                (;
                    step,
                    k,
                    bands = m,
                    required = nc,
                    width,
                    tol,
                    residual,
                    accepted,
                    solver = "LOBPCG",
                    work,
                ),
            )
            if accepted
                return (;
                    X = best,
                    AX,
                    λ = d,
                    residual_norms = rn,
                    n_iter = iters,
                    n_matvec = work,
                    converged = true,
                )
            end
        end
        if n<=3200
            block=static_block(h, DFTK.G_vectors(h.basis, h.kpoint))
            e=eigen!(Hermitian(assemble(block, a.v)), 1:m)
            U=e.vectors
            AX=h*U
            work+=m
            rn=[norm(v) for v in eachcol(AX-U*Diagonal(e.values))]
            residual=maximum(view(rn, 1:nc))
            accepted=residual<tol && norm(U'*U-I)<1e-8
            push!(
                a.recoveries,
                (;
                    step,
                    k,
                    bands = m,
                    required = nc,
                    width = n,
                    tol,
                    residual,
                    accepted,
                    solver = "Dense",
                    work,
                ),
            )
            if accepted
                return (;
                    X = U,
                    AX,
                    λ = e.values,
                    residual_norms = rn,
                    n_iter = iters+1,
                    n_matvec = work,
                    converged = true,
                )
            end
        end
        error(
            "Unresolved eigenblock step=$step k=$k bands=$m required=$nc residual=$residual tol=$tol work=$work",
        )
    end

    function fallback_solve(a, op, h, X, k, tol, nc, prec)
        z=update_block(
            op,
            X,
            h.fourier_op.multiplier,
            nc,
            tol,
            a.depth,
            0.12,
            a.coarse[k],
            real(a.v[1]),
            op*X,
            size(X, 2),
        )
        z.converged && return z
        r=recover_block(a, h, z.X, k, tol, nc, prec)
        merge(r, (; n_matvec = z.n_matvec+r.n_matvec))
    end

    function reduce_time_reversal(b)
        length(b.symmetries)==1 && b.model.n_spin_components==1 || return b
        tr=TimeReversal()
        build_pairs!(tr, b)
        all(iszero, tr.partner) && return b
        keep=findall(iszero, tr.partner)
        w=copy(b.kweights)
        for (k, j) in enumerate(tr.partner)
            j>0 && (w[j]+=w[k])
        end
        grid=ExplicitKpoints([b.kpoints[i].coordinate for i in keep], w[keep])
        c=PlaneWaveBasis(
            b.model;
            Ecut = b.Ecut,
            kgrid = grid,
            fft_size = b.fft_size,
            symmetries_respect_rgrid = true,
        )
        @assert length(c.symmetries)==1 && length(c.kpoints)==length(keep)
        @assert all(
            DFTK.G_vectors(c, c.kpoints[j])==DFTK.G_vectors(b, b.kpoints[i]) for
            (j, i) in enumerate(keep)
        )
        c
    end

    struct RitzFrame
        X::ZM
        Y::ZM
    end

    Base.@kwdef mutable struct Cycle
        core::Engine
        recycle::Bool=true
        skip::Bool=true
        history::Int=3
        trust::Float64=0.5
        fit::Float64=1.0
        weight::Float64=0.2
        ridge::Float64=1e-3
        mult::Float64=1.0
        bank::Vector{Vector{ComplexF64}}=Vector{ComplexF64}[]
        frames::Vector{Vector{ZM}}=Vector{ZM}[]
        beta::Vector{Float64}=Float64[]
        ntrial::Int=0
        screened::Int=0
        accepted::Int=0
        partial::Int=0
        passes::Int=0
        allow::Bool=false
        eligible::Bool=false
        extra_cols::Int=0
        extra_blocks::Int=0
        eligible_cols::Int=0
        gateblocks::Vector{Int}=Int[]
        gatecols::Vector{Int}=Int[]
        gatepass::Vector{Int}=Int[]
        reuseblocks::Vector{Int}=Int[]
        adapt::Bool=true
        reuse::Bool=true
        scale::Float64=0.6
        gate::Float64=1.0
        limit::Float64=15.0
        polish::Float64=13.0
        prev::Float64=Inf
        slope::Float64=1.0
        cache::Vector{Union{Nothing, RitzFrame}}=Union{Nothing, RitzFrame}[]
        idx::Vector{Matrix{Int32}}=Matrix{Int32}[]
        low::Int=0
        corr::Float64=0.05
        v::Vector{Float64}=Float64[]
        delta::Vector{Float64}=Float64[]
        dv::Vector{ComplexF64}=ComplexF64[]
        old::Vector{ComplexF64}=ComplexF64[]
        w::Array{Float64, 3}=zeros(0, 0, 0)
        tmp::Array{ComplexF64, 3}=zeros(ComplexF64, 0, 0, 0)
        mu::Float64=0.0
        val::Vector{Vector{Float64}}=Vector{Float64}[]
        widths::Vector{Int}=Int[]
        used::Vector{Int}=Int[]
        outside::Vector{Float64}=Float64[]
        maxocc::Float64=0.0
        hits::Int=0
        times::Float64=0.0
        error::Float64=0.0
        deltas::Vector{Int}=Int[]
        projections::Vector{Int}=Int[]
        cut::Vector{Float64}=Float64[]
        restored::Vector{Bool}=Bool[]
        eta::Float64=0.0
        guard::Float64=0.0
        reseed::Bool=false
        localized::Bool=false
        terminal::Bool=false
        fullsteps::Int=0
        cooldown::Int=0
        released::Bool=false
        demand::Bool=false
        expanded::Bool=false
        stalls::Int=0
        seed_error::Float64=0.0
        gap::Float64=0.0
    end

    function check_cycle(q, i)
        a=q.core
        r=last(i.history_Δρ)
        needed=maximum(count(>=(i.occupation_threshold), f) for f in i.occupation)
        done=a.lastfull && q.terminal && r<TOL && needed<=i.n_bands_converge
        if q.recycle
            pushfirst!(q.frames, i.ψ)
            if !isempty(q.dv)
                d=copy(q.dv)
                d[1]=0
                pushfirst!(q.bank, d)
            end
            length(q.bank)>q.history && pop!(q.bank)
            length(q.frames)>q.history+1 && pop!(q.frames)
        end
        q.val=i.eigenvalues
        q.mu=i.εF
        q.old=a.v
        nk=length(q.val)
        tail=0.0
        for k in 1:nk
            p=q.used[end - nk + k]
            if p<length(q.val[k])
                tail=max(tail, i.occupation[k][p + 1])
            end
        end
        push!(q.outside, tail)
        q.maxocc=max(q.maxocc, tail)
        q.slope=r/max(q.prev, eps(Float64))
        q.prev=r
        q.eta=clamp(0.02*r, 1e-8, 1e-5)
        q.guard=TEMP*max(q.limit, log(2/q.eta-1))
        if i.n_iter==1
            q.seed_error=r/sqrt(max(1.0, i.basis.model.n_electrons))
            q.localized=q.seed_error>0.15
        end
        q.reseed=i.n_iter==1 && q.localized
        gap=Inf
        for k in eachindex(q.val)
            e=q.val[k]
            j=searchsortedlast(e, q.mu)
            if 0<j<length(e)
                gap=min(gap, e[j + 1]-e[j])
            end
        end
        q.gap=isfinite(gap) ? gap : 0.0
        q.stalls=q.slope>0.85 ? q.stalls+1 : 0
        near=r<q.polish*TOL || r*clamp(q.slope, 0.06, 0.6)<q.gate*TOL
        unsafe=tail>q.eta || (tail>0 && q.slope>1.2)
        incomplete=a.lastfull && needed>i.n_bands_converge
        q.fullsteps=a.lastfull ? q.fullsteps+1 : 0
        forced=i.n_iter>=MAXITER-8
        poor=q.fullsteps>=2 && length(i.history_Δρ)>=3 && r>=0.8*i.history_Δρ[end - 2]
        q.released=poor && r>1.5*q.polish*TOL && !(near || forced || unsafe || incomplete)
        q.cooldown=q.released ? 2 : max(0, q.cooldown-1)
        q.terminal=forced || near || (q.terminal && !q.released && r<=100TOL)
        h=i.history_Δρ
        flat=length(h)>=4 && r>=0.8*h[end - 3]
        rebound=q.slope>1.25
        isolated=rebound &&
                 length(h)>=3 &&
                 h[end - 1]<0.25*h[end - 2] &&
                 h[end - 1]<2*q.polish*TOL &&
                 r<h[end - 2]
        strained=q.localized && (
            (q.expanded && q.stalls>0 && i.n_iter>=3) || (rebound && !isolated) || flat
        )
        q.demand |=
            q.released || q.stalls>=3 || (q.stalls>=2 && (q.localized || flat)) || strained
        repair=unsafe ||
               incomplete ||
               (
                   q.cooldown==0 &&
                   ((q.stalls>=2 && (q.demand || q.localized)) || (q.localized && rebound))
               )
        a.lastfull=q.terminal || repair
        if !q.terminal && (repair || q.cooldown>0)
            q.guard+=max(2TEMP, min(q.gap, 6TEMP))
        end
        done
    end

    const FFTBackend=DFTK.FFTW

    function precondition_tangent(s, k, d, R, U, kin, c, avg, nc)
        p=size(U, 2)
        n=size(U, 1)
        W=copy(R[:, 1:nc])
        L=c.rows
        C=c.u'*U[L, :]
        Z=c.u'*W[L, :]
        A=view(C, 1:p, :)
        if minimum(sum(abs2, A; dims = 2))>0.08
            P=Z[1:p, :]
            S=lu(Matrix(A); check = false)
            if issuccess(S) && minimum(abs, diag(S.U))>0.12
                D=S\P
                mul!(Z, C, D, -1.0, 1.0)
                mul!(W, U, D, -1.0, 1.0)
            end
        end
        for j in 1:nc
            for i in axes(Z, 1)
                Z[i, j]=i<=p ? 0.0 : Z[i, j]/max(0.05, c.d[i]+avg-c.meanV-d[j])
            end
            for i in axes(W, 1)
                W[i, j]/=max(0.12, kin[i]+avg-d[j])
            end
        end
        W[L, :].=c.u*Z
        mul!(W, U, U'*W, -1.0, 1.0)
        W
    end

    Base.@kwdef mutable struct MixingHistory
        track_response::Bool=false
        predicted_ratio::Float64=NaN
        amplification::Float64=1.0
        restart::Bool=false
        lastreset::Int=0
        memory::Int=10
        relax::Float64=1.0
        unscreen::Float64=0.0
        adapt::Bool=true
        history::Bool=true
        beta::Float64=0.025
        limit::Float64=0.08
        power::Float64=-0.8
        d0::Vector{Float64}=Float64[]
        psi::Vector{Vector{ZM}}=Vector{ZM}[]
        coef::Vector{Float64}=Float64[]
        vol::Float64=0.0
        log::Vector{NTuple{6, Float64}}=NTuple{6, Float64}[]
    end

    function history_tangent(s, k, d, R, U, kin, c, avg, nc)
        W=precondition_tangent(s, k, d, R, U, kin, c, avg, nc)
        u=s.model
        if !u.adapt && !u.history
            return W
        end
        η=u.adapt ?
          2sqrt(
            sum(
                sum(abs2, view(W, :, j))*min(1.0, exp((s.q.mu-d[j])/TEMP)) for j in 1:nc
            )/u.vol,
        )/s.q.prev : 0.0
        pred=α=rel=0.0
        if u.history && !isempty(u.coef)
            T=u.psi[2][k]
            m=min(nc, size(T, 2))
            L=view(T, :, 1:m)
            B=L*(L'*view(U, :, 1:nc))
            mul!(B, U, U'*B, -1.0, 1.0)
            α=clamp(real(dot(B, W))/(sum(abs2, B)+1e-26), -0.3, 0.3)
            bound=u.beta*norm(W)/max(norm(B), 1e-20)
            pred=u.coef[1]
            γ=clamp(pred-α, -bound, bound)
            rel=abs(γ)*norm(B)/max(norm(W), 1.e-20)
            W .+= γ .* B
        end
        w=u.adapt ? clamp(u.power*(η-u.limit), -0.045, 0.045) : 0.0
        push!(u.log, (Float64(s.q.core.calls), η, w, pred, α, rel))
        W .*= 1.0+w
        W
    end

    function difference_indices(b, g, L)
        a, d, e=b.fft_size
        idx=Matrix{Int32}(undef, length(g), length(L))
        @inbounds for j in eachindex(L), i in eachindex(g)
            x, y, z=g[i]-g[L[j]]
            idx[i, j]=1+mod(x, a)+a*(mod(y, d)+d*mod(z, e))
        end
        idx
    end

    struct Secant
        pre::ZM
        miss::ZM
    end

    Base.@kwdef mutable struct ThermalGuard
        inverse::Bool=true
        correct::Bool=true
        memory::Int=3
        gain::Float64=0.08
        cap::Float64=0.05
        reg::Float64=0.1
        polish::Bool=true
        relax::Float64=0.003
        lag::Float64=0.5
        guard::Bool=true
        bound::Float64=Inf
        guards::Vector{NTuple{5, Float64}}=NTuple{5, Float64}[]
        start::Int=3
        bank::Vector{Vector{Secant}}=Vector{Secant}[]
        op::Vector{Union{Secant, Nothing}}=Union{Secant, Nothing}[]
        events::Vector{NTuple{7, Float64}}=NTuple{7, Float64}[]
        mixlog::Vector{NTuple{9, Float64}}=NTuple{9, Float64}[]
        train::Float64=0.0
        apply::Float64=0.0
        repair::Float64=0.0
    end

    function fit_grid!(s, k, X, Y, U, HU, d, nc, kin, C0, avg)
        a=s.policy
        t=time_ns()
        C=X'*view(U, :, 1:nc)
        E=view(U, :, 1:nc)-X*C
        R=view(HU, :, 1:nc)-Y*C-E*Diagonal(view(d, 1:nc))
        mul!(R, X, X'*R, -1.0, 1.0)
        F=precondition_tangent(s, k, d, R, X, kin, C0, avg, nc)
        for j in axes(F, 2)
            w=1/max(norm(view(F, :, j)), 1e-10)
            @views F[:, j].*=w
            @views E[:, j].*=w
        end
        bank=a.bank[k]
        push!(bank, Secant(F, E-F))
        length(bank)>a.memory && popfirst!(bank)
        P=hcat((z.pre for z in bank)...)
        L=hcat((z.miss for z in bank)...)
        K=Hermitian(P'*P)
        D=L/cholesky(K+a.reg*I)
        a.op[k]=Secant(P, D)
        push!(a.events, (s.q.core.calls, 0.0, length(bank), size(P, 2), nc, norm(E-F), 0.0))
        a.train+=elapsed(t)
    end

    function apply_grid!(s, k, U, W, wherecode)
        a=s.policy
        Q=a.op[k]
        isnothing(Q) && return W
        t=time_ns()
        Z=Q.miss*(Q.pre'*W)
        mul!(Z, U, U'*Z, -1.0, 1.0)
        zn=norm(Z)
        wn=max(norm(W), 1e-24)
        c=min(a.gain, a.cap*wn/max(zn, 1e-24))
        W .+= c .* Z
        push!(
            a.events,
            (
                s.q.core.calls,
                wherecode,
                length(a.bank[k]),
                size(Q.pre, 2),
                size(W, 2),
                zn/wn,
                c*zn/wn,
            ),
        )
        a.apply+=elapsed(t)
        W
    end

    function correct_tangent(s, k, d, R, U, kin, c, avg, nc)
        W=history_tangent(s, k, d, R, U, kin, c, avg, nc)
        s.policy.inverse && apply_grid!(s, k, U, W, 1.0)
        W
    end

    const GRID_MAPS=(
        ((12, 12, 15), (-1, 5, 4, -5, -4, 0, 2, 2, -6)),
        ((20, 16, 15), (3, 5, -7, 8, 5, -8, -7, -4, -6)),
        ((16, 32, 16), (1, 4, 5, 3, 1, 5, 8, -7, 1)),
        ((20, 24, 32), (-5, -2, -3, -8, -1, 3, 4, -4, -7)),
    )

    const IDENTITY_MAP=(1, 0, 0, 0, 1, 0, 0, 0, 1)

    @inline function fold_grid(g, d, M)
        i, j, k=g
        x=M[1]*i+M[2]*j+M[3]*k
        y=M[4]*i+M[5]*j+M[6]*k
        z=M[7]*i+M[8]*j+M[9]*k
        1+mod(x, d[1])+d[1]*(mod(y, d[2])+d[2]*mod(z, d[3]))
    end

    function layout_grid(b)
        full=b.fft_size
        G=vec(DFTK.G_vectors(b))
        D=findall(g->sum(abs2, b.model.recip_lattice*g)<=8*b.Ecut+1e-8, G)
        spans=ntuple(
            i->maximum(k->begin
                gs=DFTK.G_vectors(b, k)
                maximum(g->g[i], gs)-minimum(g->g[i], gs)
            end, b.kpoints),
            3,
        )
        if all(2 .* spans .< full)
            for (dims, M) in GRID_MAPS
                length(D)<=prod(dims)<prod(full) || continue
                marks=falses(prod(dims))
                legal=true
                for j in D
                    r=fold_grid(G[j], dims, M)
                    if marks[r]
                        legal=false
                        break
                    end
                    marks[r]=true
                end
                legal && return dims, D, [fold_grid(G[j], dims, M) for j in D], M
            end
        end
        I0=collect(eachindex(G))
        return full, I0, I0, IDENTITY_MAP
    end

    struct SamplingGrid{F, B}
        indices::Vector{Vector{Int}}
        orig::Vector{Int}
        small::Vector{Int}
        box::Array{ComplexF64, 3}
        fft::F
        bfft::B
        v::Vector{Float64}
        dv::Vector{Float64}
        samples::Vector{ZM}
        prev::Vector{ZM}
        density::Vector{Float64}
        lastocc::Vector{Vector{Float64}}
    end

    function sampling_grid(b)
        d, orig, small, transform=layout_grid(b)
        box=zeros(ComplexF64, d)
        ids=[[fold_grid(g, d, transform) for g in DFTK.G_vectors(b, k)] for k in b.kpoints]
        @assert all(i->length(i)==length(unique(i)), ids)
        n=length(box)
        SamplingGrid(
            ids,
            orig,
            small,
            box,
            FFTBackend.plan_fft!(box),
            FFTBackend.plan_bfft!(box),
            zeros(n),
            zeros(n),
            [zeros(ComplexF64, n, 0) for _ in ids],
            [zeros(ComplexF64, 0, 0) for _ in ids],
            zeros(n),
            [Float64[] for _ in ids],
        )
    end

    function refresh_grid!(c, v)
        fill!(c.box, 0)
        @inbounds for j in eachindex(c.orig)
            c.box[c.small[j]]=v[c.orig[j]]
        end
        c.bfft*c.box
        a=1/length(c.box)
        @inbounds @simd for j in eachindex(c.v)
            z=real(c.box[j])*a
            c.dv[j]=z-c.v[j]
            c.v[j]=z
        end
    end

    function inverse_grid!(c, idx, X, j)
        fill!(c.box, 0)
        @inbounds for i in eachindex(idx)
            c.box[idx[i]]=X[i, j]
        end
        c.bfft*c.box
    end

    function forward_grid!(Y, c, idx, j)
        c.fft*c.box
        @inbounds for i in eachindex(idx)
            Y[i, j]=c.box[idx[i]]
        end
    end

    Base.@kwdef mutable struct GridState
        realcache::Bool=true
        rankupdate::Bool=true
        compactH::Bool=true
        share::Bool=true
        gridonly::Bool=false
        space::Any=nothing
        counts::Vector{NTuple{10, Int}}=NTuple{10, Int}[]
        log::Vector{Tuple{Int, Int, Int, Int, Float64}}=Tuple{Int, Int, Int, Int, Float64}[]
        updated::Int=0
        reuse::Int=0
        rank::Int=0
        hcols::Int=0
        hshare::Int=0
        timeD::Float64=0.0
        maxrank::Int=64
    end

    struct GridProduct{T}
        c::T
        k::Int
        kin::Vector{Float64}
        P::ZM
        PD::ZM
        opt::GridState
    end

    function Base.:*(o::GridProduct, X::AbstractMatrix)
        c=o.c
        idx=c.indices[o.k]
        Y=similar(X)
        hit=delta_image!(Y, c, o.k, X, size(X, 2), o.opt, c.v)
        o.opt.hshare+=hit
        o.opt.reuse-=hit
        o.opt.hcols+=size(X, 2)
        @inbounds for j in axes(X, 2), i in axes(X, 1)
            Y[i, j]+=o.kin[i]*X[i, j]
        end
        mul!(Y, o.PD, o.P'*X, 1.0, 1.0)
    end

    function delta_image!(Y, c, k, B, np, g, delta)
        idx=c.indices[k]
        saved=c.samples[k]
        prev=c.prev[k]
        n=g.realcache && g.share ? min(np, size(saved, 2), size(prev, 2)) : 0
        if n>0 && view(prev, :, 1:n)!=view(B, :, 1:n)
            n=0
        end
        for j in 1:np
            if j<=n
                @inbounds @simd for i in eachindex(delta)
                    c.box[i]=saved[i, j]*delta[i]
                end
            else
                inverse_grid!(c, idx, B, j)
                @inbounds @simd for i in eachindex(delta)
                    c.box[i]*=delta[i]
                end
            end
            forward_grid!(Y, c, idx, j)
        end
        g.reuse+=n
        n
    end

    function frame_transform(f, B, r)
        r>0 || return nothing
        U=view(f.X, :, 1:r)
        X=view(B, :, 1:r)
        U==X && return I
        size(f.X, 2)==size(B, 2) && return nothing
        C=U'*X
        norm(U*C-X)<=5e-12 || return nothing
        C
    end

    struct LocalFields{T, F, B}
        xc::T
        parent::Vector{Int}
        spectral::Vector{Int}
        grad::NTuple{3, Vector{Float64}}
        coul::Vector{Float64}
        neg::Vector{Float64}
        kerker::Vector{Float64}
        fft::F
        back::B
        R::Array{Float64, 3}
        A::Array{ComplexF64, 3}
        Tbuf::Array{ComplexF64, 3}
        V::Array{ComplexF64, 3}
        d::NTuple{3, Array{Float64, 3}}
        sigma::Array{Float64, 3}
        ids::Vector{Int}
        rep::Vector{Int}
        ionic::Array{Float64, 3}
        potential::Array{Float64, 3}
        nused::Vector{Int}
        e::Vector{Float64}
    end

    function orbits_grid(b)
        d=b.fft_size
        parent=collect(1:prod(d))
        length(b.symmetries)==1 && return parent
        for op in b.symmetries
            W=[op.W[i, j]*d[i]/d[j] for i in 1:3, j in 1:3]
            w=op.w .* collect(d)
            maximum(abs, W .- round.(W))<1e-9 && maximum(abs, w .- round.(w))<1e-9 ||
                continue
            a, h, c, e, f, g, u, v, z=round.(Int, W)
            tx, ty, tz=round.(Int, w)
            nx, ny, nz=d
            t=0
            @inbounds for k in 0:(nz - 1), j in 0:(ny - 1), i in 0:(nx - 1)
                t+=1
                parent[t]==t || continue
                x=mod(a*i+e*j+u*k+tx, nx)
                y=mod(h*i+f*j+v*k+ty, ny)
                zz=mod(c*i+g*j+z*k+tz, nz)
                r=1+x+nx*(y+ny*zz)
                r<t && (parent[t]=parent[r])
            end
        end
        parent
    end

    function local_fields(b, use_sym)
        @assert b.model.n_spin_components==1 && length(b.terms)==8
        xc=only(x for x in b.terms if x isa DFTK.TermXc)
        @assert isnothing(xc.ρcore) && isnothing(xc.τcore) && xc.scaling_factor==1
        hart=only(x for x in b.terms if x isa DFTK.TermHartree)
        localpart=only(x for x in b.terms if x isa DFTK.TermAtomicLocal)
        d=b.fft_size
        R=zeros(d)
        fft=FFTBackend.plan_rfft(R)
        A=fft*R
        back=FFTBackend.plan_brfft(A, d[1])
        n=length(A)
        ids=zeros(Int, n)
        p=use_sym ? orbits_grid(b) : collect(1:prod(d))
        grad=ntuple(_->zeros(n), 3)
        coul=zeros(n);
        kerker=zeros(n);
        neg=zeros(n)
        G=DFTK.G_vectors_cart(b)
        q=0
        @inbounds for k in 0:(d[3] - 1), j in 0:(d[2] - 1), i in 0:(d[1] ÷ 2)
            q+=1
            r=1+i+d[1]*(j+d[2]*k)
            s=1+mod(-i, d[1])+d[1]*(mod(-j, d[2])+d[2]*mod(-k, d[3]))
            ids[q]=r
            for a in 1:3
                grad[a][q]=(G[r][a]-G[s][a])/2
            end
            coul[q]=(hart.poisson_green_coeffs[r]+hart.poisson_green_coeffs[s])/2
            neg[q]=sum(abs2, G[s])
            kerker[q]=sum(abs2, G[r])
        end
        LocalFields(
            xc,
            p,
            ids,
            grad,
            coul,
            neg,
            kerker,
            fft,
            back,
            R,
            A,
            similar(A),
            similar(A),
            ntuple(_->similar(R), 3),
            similar(R),
            similar(p),
            similar(p),
            copy(localpart.potential_values),
            similar(R),
            Int[],
            zeros(2),
        )
    end

    function unpack_grid!(z, w, h, ed, vol)
        ex=0.0
        ind=z.ids
        @inbounds @simd for i in eachindex(ind)
            z.potential[i]=z.ionic[i]+w[ind[i]]
            z.sigma[i]=h[ind[i]]
            ex+=ed[ind[i]]
        end
        z.e[2]=ex*vol
    end

    struct DensityMap{A}
        alg::A
        occupation_threshold::Float64
        index::Matrix{Int32}
        phase::Matrix{ComplexF64}
        targets::Vector{Int}
        audit::Bool
        err::Base.RefValue{Float64}
    end

    function density_map(b, c, audit)
        alg=DFTK.AdaptiveBands(b.model)
        sy=b.symmetries
        ns=length(sy)
        G=vec(DFTK.G_vectors(b))
        if ns==1
            return DensityMap(
                alg,
                alg.occupation_threshold,
                zeros(Int32, 0, 0),
                zeros(ComplexF64, 0, 0),
                c.orig,
                audit,
                Ref(0.0),
            )
        end
        L=LinearIndices(b.fft_size)
        mask=falses(length(G))
        for s in sy
            @inbounds for j in c.orig
                t=DFTK.index_G_vectors(b.fft_size, s.S*G[j])
                isnothing(t) || (mask[L[t]]=true)
            end
        end
        dst=findall(mask)
        idx=zeros(Int32, ns, length(dst))
        z=all(s->iszero(s.τ), sy)
        ph=Matrix{ComplexF64}(undef, ns, z ? 0 : length(dst))
        for j in eachindex(sy)
            S=DFTK.Mat3{Int}(inv(sy[j].S))
            tau=sy[j].τ
            offsets=b.fft_size
            tables=ntuple(a->[DFTK.cis2pi(-u*tau[a]) for u in (-offsets[a]):offsets[a]], 3)
            @inbounds for l in eachindex(dst)
                g=G[dst[l]]
                t=DFTK.index_G_vectors(b.fft_size, S*g)
                idx[j, l]=isnothing(t) ? 0 : L[t]
                if !z
                    x, y, w=g
                    ph[
                        j,
                        l,
                    ]=tables[1][x + offsets[1] + 1]*tables[2][y + offsets[2] + 1]*tables[3][w + offsets[3] + 1]
                end
            end
        end
        DensityMap(alg, alg.occupation_threshold, idx, ph, dst, audit, Ref(0.0))
    end

    function symfourier_grid(b, g::DensityMap, f)
        y=zeros(ComplexF64, size(f))
        ids=g.index
        ns=size(ids, 1)
        @inbounds for l in eachindex(g.targets)
            x=zero(ComplexF64)
            if isempty(g.phase)
                for j in 1:ns
                    r=ids[j, l]
                    r>0 && (x+=f[r])
                end
            else
                for j in 1:ns
                    r=ids[j, l]
                    r>0 && (x+=f[r]*g.phase[j, l])
                end
            end
            y[g.targets[l]]=x/ns
        end
        DFTK.irfft(b, y)
    end

    function stream_grid!(c, b, grid, X, occ, s, pol)
        @assert pol.share
        g=s.g
        t=time_ns()
        rho=c.density
        fill!(rho, 0)
        n=length(rho)
        cnt=0
        for k in eachindex(X)
            ids=c.indices[k]
            p=s.q.core.lastfull ? 0 :
              something(findlast(x->abs(x)>=grid.occupation_threshold, occ[k]), 0)
            if size(c.samples[k], 2)<p
                c.samples[k]=Matrix{ComplexF64}(undef, n, p)
            end
            A=c.samples[k]
            c.prev[k]=X[k][:, 1:p]
            for j in eachindex(occ[k])
                f=occ[k][j]
                abs(f)<grid.occupation_threshold && j>p && continue
                inverse_grid!(c, ids, X[k], j)
                cnt+=1
                v=abs(f)<grid.occupation_threshold ? 0.0 :
                  b.kweights[k]*f/b.model.unit_cell_volume
                if j<=p
                    @inbounds @simd for i in 1:n
                        rho[i]+=v*abs2(c.box[i])
                        A[i, j]=c.box[i]
                    end
                else
                    @inbounds @simd for i in 1:n
                        rho[i]+=v*abs2(c.box[i])
                    end
                end
            end
        end
        copyto!(c.box, 1, rho, 1, n)
        c.fft*c.box
        A=zeros(ComplexF64, b.fft_size..., 1)
        scale=sqrt(b.model.unit_cell_volume)/n
        @inbounds for i in eachindex(c.orig)
            A[c.orig[i]]=scale*c.box[c.small[i]]
        end
        out=isempty(grid.index) ? DFTK.irfft(b, A) : symfourier_grid(b, grid, A)
        dt=elapsed(t)
        g.timeD+=dt
        push!(g.log, (length(g.log)+1, cnt, 0, n, dt))
        if grid.audit
            ref=DFTK.compute_density(b, X, occ; grid.occupation_threshold)
            grid.err[]=max(grid.err[], norm(ref-out)*sqrt(b.dvol))
            @assert grid.err[]<1e-9
        end
        out
    end

    function diagnostics(r)
        res=0.0;
        orth=0.0
        for k in eachindex(r.ψ)
            nc=max(r.n_bands_converge, count(>(1e-6), r.occupation[k]))
            X=r.ψ[k][:, 1:nc]
            Y=r.ham[k]*X-X*Diagonal(r.eigenvalues[k][1:nc])
            res=max(res, maximum(norm, eachcol(Y)))
            orth=max(orth, norm(X'*X-I))
        end
        res, orth
    end

    function control_mixing!(u, q, h, occ)
        n=length(h)
        u.restart=false
        n<5 && return
        plateau=h[end]>=0.8*h[end - 3]
        rebound=q.slope>1.75
        if !q.demand && !q.released && u.lastreset==0
            return
        end
        trouble=q.released ||
                q.stalls>=3 ||
                (q.localized && (rebound || q.stalls>=2 || plateau))
        if trouble && n-u.lastreset>=4
            u.restart=true
            u.lastreset=n
            u.memory=3
            u.relax=rebound ? 0.55 : 0.75
            thermal=maximum(f->maximum(x->abs(x*(1-x/2)), f), occ)
            u.unscreen=q.gap>4TEMP && thermal<0.02 ? 0.25 : 0.0
        elseif u.lastreset>0
            if q.slope<0.7
                u.relax=min(1.0, u.relax+0.1)
                u.memory=min(8, u.memory+1)
            elseif q.slope>1.1
                u.relax=max(0.4, 0.8*u.relax)
                u.memory=max(2, u.memory-1)
            end
        elseif q.localized
            u.memory=q.slope>0.8 ? 4 : 6
        end
    end

    function mix_history(f, x, info, u; maxiter, damping)
        hist=Vector{Float64}[]
        res=Vector{Float64}[]
        A=zeros(maxiter, maxiter)
        ids=Int[]
        for i in 1:maxiter
            fx, info=f(x, info)
            (info.converged || info.timedout) && break
            if u.track_response
                u.predicted_ratio=NaN
                u.amplification=1.0
            end
            if info.reseed
                push!(hist, Float64[])
                push!(res, Float64[])
                continue
            end
            if u.restart
                empty!(ids)
                u.d0=Float64[]
                empty!(u.psi)
                empty!(u.coef)
            end
            while length(ids)>u.memory
                popfirst!(ids)
            end
            r=vec(fx-x)
            y=vec(x)+(damping*u.relax)*r
            A[i, i]=dot(r, r)
            for j in ids
                A[j, i]=A[i, j]=dot(res[j], r)
            end
            push!(hist, y);
            push!(res, r)
            if !isempty(ids)
                small=min(A[i, i], minimum(A[j, j] for j in ids))
                cutoff=u.memory<10 ? 1.e4 : 1.e10
                filter!(j->j==i-1 || A[j, j]<=cutoff*small, ids)
                while !isempty(ids)
                    G=[A[j, k]-A[j, i]-A[k, i]+A[i, i] for j in ids, k in ids]
                    rhs=[A[i, i]-A[j, i] for j in ids]
                    norm0=sqrt.(max.(diag(G), 1e-60))
                    C=G ./ (norm0*norm0')
                    ev=eigvals(Symmetric(C))
                    if !isfinite(ev[1]) || ev[end]<=eps(Float64)
                        empty!(ids)
                        break
                    end
                    if length(ids)>1 && ev[1]<(u.memory<10 ? 1.e-7 : 1.e-10)*ev[end]
                        popfirst!(ids)
                        continue
                    end
                    if ev[1]<1e-7
                        B=reduce(hcat, [res[j]-r for j in ids])
                        beta=-(qr(B)\r)
                    else
                        beta=(cholesky!(Symmetric(C))\(rhs ./ norm0)) ./ norm0
                    end
                    if !all(isfinite, beta) || (u.memory<10 && sum(abs, beta)>8)
                        popfirst!(ids)
                        continue
                    end
                    next=(1-sum(beta))*y
                    for (t, j) in enumerate(ids)
                        axpy!(beta[t], hist[j], next)
                    end
                    if u.memory<10 && sum(j->abs2(next[j]-x[j]), eachindex(next))>16*A[i, i]
                        popfirst!(ids)
                        continue
                    end
                    if u.track_response && A[i, i]>0
                        u.predicted_ratio=sqrt(clamp(1-dot(beta, rhs)/A[i, i], 0.0, 1.0))
                        u.amplification=max(1.0, abs(1-sum(beta))+sum(abs, beta))
                    end
                    y=next
                    break
                end
            end
            push!(ids, i)
            length(ids)>u.memory && popfirst!(ids)
            if u.history && !isempty(u.d0)
                dx=vec(x)-u.d0
                u.coef=[clamp(dot(dx, y-vec(x))/max(1.e-28, sum(abs2, dx)), -0.3, 0.3)]
            end
            u.d0=vec(x)
            pushfirst!(u.psi, info.ψ)
            length(u.psi)>2 && pop!(u.psi)
            x=reshape(y, size(x))
        end
        (; fixpoint = x, info)
    end

    struct XcExpansion
        r::Vector{Float64}
        s::Vector{Float64}
        E::Vector{Float64}
        a::Vector{Float64}
        b::Vector{Float64}
        aa::Vector{Float64}
        ab::Vector{Float64}
        bb::Vector{Float64}
        probe::Vector{Int}
    end

    function refresh_xc!(z, b, rho, A, ids, n, second)
        ar=Matrix{Float64}(undef, 1, n)
        as=similar(ar)
        @inbounds for j in 1:n
            i=ids[j];
            ar[j]=rho[i];
            as[j]=z.sigma[i]
            if second
                A.r[i]=ar[j];
                A.s[i]=as[j]
                A.aa[i]=A.ab[i]=A.bb[i]=0.0
            end
            A.E[i]=A.a[i]=A.b[i]=0.0
        end
        for id in (:gga_x_pbe, :gga_c_pbe)
            fun=DFTK.Libxc.Functional(id; n_spin = 1)
            w=DFTK.Libxc.evaluate(
                fun;
                rho = ar,
                sigma = as,
                derivatives = 0:(second ? 2 : 1),
            )
            gather_grid!(A, ids, n, ar, w, second)
        end
    end

    function gather_grid!(A, ids, n, ar, w, second)
        @inbounds for j in 1:n
            i=ids[j]
            A.E[i]+=w.zk[j]*ar[j]
            A.a[i]+=w.vrho[j]
            A.b[i]+=w.vsigma[j]
            if second
                A.aa[i]+=w.v2rho2[j]
                A.ab[i]+=w.v2rhosigma[j]
                A.bb[i]+=w.v2sigma2[j]
            end
        end
    end

    function gga_grid!(z, b, rho, pol, prev, A::XcExpansion)
        n=length(rho)
        miss=0
        e=0.0
        eps=min(pol.freeze, 0.16sqrt(prev))
        @inbounds for i in 1:n
            x=rho[i]-A.r[i];
            y=z.sigma[i]-A.s[i]
            if A.r[i]>1.e-7 && abs(x)<=eps*A.r[i] && abs(y)<=eps*(A.s[i]+A.r[i]^2)
                da=A.aa[i]*x+A.ab[i]*y
                db=A.ab[i]*x+A.bb[i]*y
                z.potential[i]=z.ionic[i]+A.a[i]+da
                z.sigma[i]=A.b[i]+db
                e+=A.E[i]+(A.a[i]+0.5da)*x+(A.b[i]+0.5db)*y
            else
                miss+=1
                A.probe[miss]=i
            end
        end
        if miss>0
            refresh_xc!(z, b, rho, A, A.probe, miss, true)
            @inbounds for j in 1:miss
                i=A.probe[j]
                z.potential[i]=z.ionic[i]+A.a[i]
                z.sigma[i]=A.b[i]
                e+=A.E[i]
            end
        end
        z.e[2]=e*b.dvol
        push!(z.nused, miss)
        push!(pol.xcstats, (n, miss, n-miss, eps, prev))
        nothing
    end

    function selfenergy_grid!(par, U, d, W, Z, mix, n)
        R=view(Z, :, 1:n)
        C=W'*R
        C=(C+C')*0.5
        C.*=min(mix, 0.01/max(norm(C), 1.e-18))
        par.coupled+=1
        par.maxshift=max(par.maxshift, norm(C))
        T=eigen!(Hermitian(Diagonal(d[1:n])-C))
        @views U[:, 1:n].=(U[:, 1:n]-mix*W)*T.vectors
        d[1:n]=T.values
        accumulate!(max, d, d)
        nothing
    end

    function mix_grid(par, z, b, Δ, mu, vals)
        dos=DFTK.compute_dos(mu, b, vals; DFTK.default_smearing_temperature(b.model)...)
        scaleTF=par.adaptive && isodd(round(Int, b.model.n_electrons)) ? 1.30 : par.screen
        tf2=scaleTF*4π*sum(dos)/b.model.unit_cell_volume
        copyto!(z.R, 1, Δ, 1, length(Δ))
        mul!(z.A, z.fft, z.R)
        scale=1/length(z.R)
        @inbounds @simd for i in eachindex(z.A)
            p=z.kerker[i];
            q=z.spectral[i]
            z.Tbuf[i]=z.A[i]*(scale*0.5)*(p/(p+tf2)+z.neg[i]/(z.neg[i]+tf2))
        end
        z.Tbuf[1]=z.A[1]*scale
        mul!(z.R, z.back, z.Tbuf)
        reshape(copy(z.R), size(Δ))
    end

    function xc_grid!(z, b, rho, pol, prev, exact)
        s=z.sigma
        n=length(s)
        d=z.d
        @inbounds @simd for i in 1:n
            s[i]=d[1][i]^2+d[2][i]^2+d[3][i]^2
        end
        if !exact && prev<0.005 && pol.cache!==nothing
            return gga_grid!(z, b, rho, pol, prev, pol.cache)
        end
        m=0
        map=z.ids
        rep=z.rep
        @inbounds for i in 1:n
            p=z.parent[i]
            if p<i
                h=rep[map[p]]
                if abs(rho[i]-rho[h])<=2e-13*max(1e-5, abs(rho[i])) &&
                   abs(s[i]-s[h])<=2e-12*max(1e-10, s[i])
                    map[i]=map[p]
                    continue
                end
            end
            m+=1
            map[i]=m
            rep[m]=i
        end
        if !exact && prev<0.005 && m>=0.4n
            pol.cache=XcExpansion(ntuple(i->zeros(n), 8)..., zeros(Int, n))
            return gga_grid!(z, b, rho, pol, prev, pol.cache)
        end
        push!(pol.xcstats, (n, m, 0, 0.0, prev))
        push!(z.nused, m)
        ar=Matrix{Float64}(undef, 1, m);
        as=similar(ar)
        @inbounds for j in 1:m
            ar[j]=rho[rep[j]]
            as[j]=s[rep[j]]
        end
        desc=DFTK.LibxcDensities(b, 1, ar, nothing, as, nothing, nothing)
        terms=DFTK.potential_terms(z.xc.functionals, desc)
        unpack_grid!(z, terms.Vρ, terms.Vσ, terms.e, b.dvol)
    end

    function potential!(z, b, rho, pol, prev, exact)
        copyto!(z.R, 1, rho, 1, length(z.R))
        mul!(z.A, z.fft, z.R)
        scale=1/length(z.R)
        eh=0.0
        nx=size(z.R, 1)
        nr=size(z.A, 1)
        @inbounds for j in axes(z.A, 3), k in axes(z.A, 2)
            @simd for l in 1:nr
                i=l+nr*(k-1+size(z.A, 2)*(j-1))
                z.V[i]=z.coul[i]*z.A[i]
                eh+=(l==1 || (iseven(nx) && l==nr) ? 0.5 : 1.0)*z.coul[i]*abs2(z.A[i])
            end
        end
        z.e[1]=eh*b.dvol*scale
        for a in 1:3
            g=z.grad[a]
            @inbounds @simd for i in eachindex(g)
                z.Tbuf[i]=im*(g[i]*scale)*z.A[i]
            end
            mul!(z.d[a], z.back, z.Tbuf)
        end
        xc_grid!(z, b, rho, pol, prev, exact)
        if any(x->abs(x)>z.xc.potential_threshold, z.sigma)
            for a in 1:3
                g=z.grad[a];
                da=z.d[a]
                @inbounds @simd for j in eachindex(z.R)
                    z.R[j]=da[j]*z.sigma[j]
                end
                mul!(z.Tbuf, z.fft, z.R)
                @inbounds @simd for j in eachindex(z.A)
                    z.V[j]-=2im*g[j]*z.Tbuf[j]
                end
            end
        end
        mul!(z.R, z.back, z.V)
        @inbounds @simd for j in eachindex(z.R)
            z.potential[j]+=scale*z.R[j]
        end
        z.potential
    end

    function update_grid(pol, prev, exact, z, b, ρ, ψ, occupation, eigenvalues, εF, th)
        pot=potential!(z, b, ρ, pol, prev, exact)
        kt=DFTK.ene_ops(b.terms[1], b, ψ, occupation)
        nl=DFTK.ene_ops(b.terms[3], b, ψ, occupation)
        rest=sum(
            j->DFTK.ene_ops(
                b.terms[j],
                b,
                ψ,
                occupation;
                ρ,
                eigenvalues,
                εF,
                occupation_threshold = th,
            ).E,
            (2, 4, 5, 8),
        )
        scratch=DFTK._ham_allocate_scratch(b)
        blocks=map(eachindex(b.kpoints)) do k
            pt=b.kpoints[k]
            loc=DFTK.RealSpaceMultiplication(b, pt, pot)
            DFTK.HamiltonianBlock(b, pt, Any[kt.ops[k], loc, nl.ops[k]]; scratch)
        end
        DFTK.Hamiltonian(b, blocks), rest+kt.E+nl.E+sum(z.e)
    end

    Base.@kwdef mutable struct SolverSettings
        mid::Bool=true
        carry::Bool=true
        response::Bool=true
        maxdim::Int=3
        beta::Float64=0.35
        width_pad::Int=0
        lifetime::Int=1
        exactnext::Bool=false
        rank_floor::Float64=0.90
        limiter::Float64=0.5
        stored_images::Vector{Union{Nothing, RitzFrame}}=Union{Nothing, RitzFrame}[]
        retained_energies::Vector{Vector{Float64}}=Vector{Float64}[]
        reused::Int=0
        kept::Int=0
        repeated::Int=0
        pre_count::Int=0
        innovations::Int=0
        retries::Int=0
        cache_error::Float64=0.0
        block_counts::Vector{NTuple{6, Int}}=NTuple{6, Int}[]
        edge::Bool=true
        first::Bool=true
        last::Bool=true
        span::Int=1
        power::Float64=0.95
        stretch::Float64=3.0
        cap::Float64=1.0
        lowrank::Int=0
        rc::Float64=0.90
        seedmix::Float64=0.95
        gate::Float64=0.0
        from::Int=3
        to::Int=100
        approx::Bool=false
        count::Int=0
        ds::Int=0
        total::Int=0
        locks::Int=0
        logs::Vector{NTuple{7, Int}}=NTuple{7, Int}[]
        auto::Bool=false
        resp::Bool=true
        xresp::Bool=true
        rank::Int=100
        boost::Float64=0.015
        damp::Float64=1.0
        screen::Float64=1.0
        eta::Float64=0.6
        wrap::Float64=0.0
        tail::Int=0
        start::Int=3
        compressed::Bool=true
        low::Float64=0.55
        polish::Float64=13.0
        width::Int=0
        early::Float64=0.025
        ratio::Float64=0.2
        freeze::Float64=0.004
        adaptive::Bool=true
        bound::Float64=10.0
        xcstats::Vector{NTuple{5, Float64}}=NTuple{5, Float64}[]
        cache::Any=nothing
        coupled::Int=0
        maxshift::Float64=0.0
        fuse::Bool=true
        sym::Bool=true
        share::Bool=true
        orbital::Bool=false
        hook::Any=nothing
        ms::Float64=0.0
        nused::Vector{Int}=Int[]
        errors::Vector{NTuple{4, Float64}}=NTuple{4, Float64}[]
        fieldtime::Float64=0.0
        energies::Vector{Float64}=Float64[]
        mixerr::Float64=0.0
        maps::Int=0
        tried::Int=0
        lower::Int=0
        lattice::NTuple{9, Int}=IDENTITY_MAP
    end

    block_counters(p)=(p.reused, p.kept, p.repeated, p.pre_count, p.innovations, p.retries)

    function cheap_grid(s)
        p=s.par
        a=s.q.core
        nk=length(a.pair.partner)
        it=cld(a.calls, nk)
        !a.lastfull &&
            (it==1 ? p.edge && p.first : p.mid && p.from<=it<=p.to && s.q.prev>p.gate)
    end

    function dress_grid!(E, d, W, R, mix, n)
        C=W'*view(R, :, 1:n)
        C=(C+C')*(mix/2)
        T=eigen!(Hermitian(Diagonal(d[1:n])-C))
        @views E[:, 1:n].=(E[:, 1:n]-mix*W)*T.vectors
        d[1:n]=T.values
        accumulate!(max, d, d)
    end

    function localdelta_grid!(Y, c, k, U, v)
        fill!(c.box, 0)
        @inbounds for j in eachindex(c.orig)
            c.box[c.small[j]]=v[c.orig[j]]
        end
        c.bfft*c.box
        pot=real.(vec(c.box)) ./ length(c.box)
        ids=c.indices[k]
        D=similar(Y)
        for j in axes(U, 2)
            inverse_grid!(c, ids, U, j)
            @inbounds @simd for i in eachindex(pot)
                c.box[i]*=pot[i]
            end
            forward_grid!(D, c, ids, j)
        end
        Y.+=D
    end

    Base.@kwdef mutable struct InitialSpace
        space::Bool=true
        direct::Bool=true
        start::Int=2
        stop::Int=50
        span::Int=1
        stride::Int=1
        upper::Float64=0.01
        lower::Float64=1.5e-5
        tol::Float64=0.1
        threshold::Float64=0.25
        weight::Float64=0.95
        gamma::Float64=1.5
        gap::Float64=0.0
        cap::Int=60
        merit::Float64=1.1
        maxsteps::Int=0
        live::Bool=true
        minthermal::Float64=0.0
        frozen::Int=0
        skips::Int=0
        trials::Int=0
        accepted::Int=0
        rejected::Int=0
        calls::Int=0
        blocks::Int=0
        ncol::Int=0
        charge::Float64=0.0
        ktime::Float64=0.0
        dtime::Float64=0.0
        time::Float64=0.0
        limit::Float64=Inf
        source::Vector{Float64}=Float64[]
        trace::Vector{Any}=Any[]
        audit::Any=nothing
    end

    function dielectric_mix(g, pol, z, b, Δ, mu, vals)
        n=b.model.n_electrons/b.model.unit_cell_volume
        kf=(3π^2*n)^(1/3)
        base=4*kf^2/3
        c=16π*n
        fxc=g.threshold/(4*kf^2)
        copyto!(z.R, 1, Δ, 1, length(Δ))
        mul!(z.A, z.fft, z.R)
        scale=1/length(z.R)
        @inline function coefficient(t)
            t==0 && return 1.0
            v=t*(base+t)+g.gap
            χ=c*t/v
            r=max(0.4, 1+g.gamma*χ*(1/t-fxc))
            inv(r)
        end
        @inbounds @simd for i in eachindex(z.A)
            z.Tbuf[i]=z.A[i]*(scale*0.5)*(coefficient(z.kerker[i])+coefficient(z.neg[i]))
        end
        mul!(z.R, z.back, z.Tbuf)
        reshape(copy(z.R), size(Δ))
    end

    function initial_ritz(s, h, k, X, nc)
        a=s.q.core
        cfg=s.plan.seed
        c=a.coarse[k]
        m=size(X, 2)
        n=size(X, 1)
        d=c.d[1:m]
        cfg.blocks+=1
        cfg.ncol+=m
        if cfg.cap<=0
            return (;
                X,
                λ = d,
                residual_norms = fill(NaN, m),
                n_matvec = 0,
                n_iter = 0,
                converged = true,
            )
        end
        l=min(cfg.cap, length(c.rows), s.sketch)
        p=min(m, nc+cfg.frozen)
        L=c.rows[1:l]
        P=h.nonlocal_op.P
        R=a.v[view(s.q.idx[k], :, 1:l)]*view(c.u, 1:l, 1:p)
        mul!(R, P, h.nonlocal_op.D*(view(P, c.rows, :)'*view(c.u, :, 1:p)), 1.0, 1.0)
        R[c.rows, :].=0
        kin=h.fourier_op.multiplier
        W=similar(R)
        @inbounds for j in 1:p, i in 1:n
            W[i, j]=R[i, j]/max(0.1, kin[i]+c.meanV-d[j])
        end
        E=copy(X)
        dress_grid!(E, d, W, R, cfg.weight, p)
        rdiv!(E, cholesky!(Hermitian(E'*E)).U)
        s.q.low+=p
        (;
            X = E,
            λ = d,
            residual_norms = fill(NaN, m),
            n_matvec = 0,
            n_iter = 0,
            converged = true,
        )
    end

    function stop_scf(s, i)
        check_cycle(s.q, i) && last(i.history_Δρ)<0.9TOL
    end

    Base.@kwdef mutable struct ResponseFeedback
        pending::Int=0
        pause_until::Int=0
        setbacks::Int=0
        windows::Int=0
        recovery_columns::Int=0
        weight::Float64=1.0
        prior_work::Float64=0.0
        prior_rate::Float64=1.0
        first_work::Float64=0.0
        first_rate::Float64=1.0
        saved::Int=0
        corrected::Int=0
        rejected::Int=0
        anchors::Int=0
    end

    Base.@kwdef mutable struct ResponseForecast
        ready::Bool=false
        rate::Float64=1.0
        residual::Float64=Inf
        work::Float64=0.0
        recovery::Float64=0.0
        weight::Vector{Float64}=Float64[]
        slope::Vector{Float64}=Float64[]
        slope2::Vector{Float64}=Float64[]
        susceptibility::Float64=0.0
        square_sum::Float64=0.0
        risk::Float64=0.0
        credit::Int=0
        evaluated::Int=0
        vetoes::Int=0
        locked::Int=0
        projected::Int=0
        max_shift::Float64=0.0
    end

    Base.@kwdef mutable struct BandPolicy
        clusters::Bool=true
        density::Bool=true
        folded::Bool=false
        active::Bool=false
        sparse::Bool=false
        wide::Bool=false
        seed::InitialSpace=InitialSpace()
        init::Bool=true
        mix::Bool=true
        margin::Float64=0.018
        span::Float64=0.012
        bound::Float64=0.50
        relax::Float64=1.0
        guard::Float64=0.8
        cap::Float64=0.03
        seedrank::Int=100
        grouped::Int=0
        compressed::Int=0
        drops::Int=0
        safety::Int=0
        ntrial::Int=0
        naccept::Int=0
        edge_probes::Int=0
        edge_promotions::Int=0
        response_skips::Int=0
        response_mix::Int=0
        response_vetoes::Int=0
        terminal_tol::Float64=NaN
        tangent_trials::Int=0
        tangent_updates::Int=0
        tangent_reductions::Int=0
        tangent_directions_skipped::Int=0
        feedback::ResponseFeedback=ResponseFeedback()
        forecast::ResponseForecast=ResponseForecast()
        last_tangent::Vector{Int}=Int[]
        lastcount::Vector{Int}=Int[]
        approximate::BitVector=BitVector()
        history::Vector{NTuple{12, Float64}}=NTuple{12, Float64}[]
        input::Any=nothing
        proxy::Float64=0.0
    end

    Base.@kwdef mutable struct OrbitalSolver
        plan::BandPolicy
        par::SolverSettings
        g::GridState=GridState()
        policy::ThermalGuard
        model::MixingHistory
        q::Cycle
        bypass::Bool=true
        joint::Bool=true
        mix::Float64=0.95
        start::Int=3
        maxage::Int=1
        age::Vector{Int}=Int[]
        skiplog::Vector{Int}=Int[]
        anchor::Vector{RitzFrame}=RitzFrame[]
        refv::Vector{Vector{ComplexF64}}=Vector{ComplexF64}[]
        energy::Vector{Vector{Float64}}=Vector{Float64}[]
        raw::Float64=0.0
        interr::Float64=0.0
        evolve::Bool=true
        select::Bool=true
        mult::Float64=10.0
        boost::Float64=0.015
        extra::Int=4
        sketch::Int=40
        maxpre::Float64=0.0
        correct_s::Float64=0.0
        grids::Vector{Any}=Any[]
        dw::Array{Float64, 3}=zeros(0, 0, 0)
        direct::Vector{Int}=Int[]
        evolved::Vector{Int}=Int[]
        firstsel::Vector{Int}=Int[]
        candidates::Vector{Int}=Int[]
        fresh::Int=0
        nsel::Int=0
        ntest::Int=0
        ndirect::Int=0
        build::Float64=0.0
        stages::Vector{Int}=Int[]
        level::Int=0
        blocks::Vector{Int}=Int[]
        audit_error::Float64=0.0
    end

    function density_proxy(d, W, R, mu, n, vol)
        a=0.0
        @inbounds for j in 1:n
            f=2/(1+exp(clamp((d[j]-mu)/TEMP, -40.0, 40.0)))
            w=view(W, :, j)
            df=f*(1-f/2)/TEMP*real(dot(w, view(R, :, j)))
            a+=2*f*f*sum(abs2, w)+df*df
        end
        sqrt(a/vol)
    end

    function cluster_boundary(d, edge, span)
        n=length(d)
        r=clamp(searchsortedlast(d, edge), 1, n)
        while r<n && d[r + 1]-d[r]<=span
            r+=1
        end
        r
    end

    function rotate_residuals(plan, R, d, ids, tol)
        A=R[:, ids]
        T=zeros(ComplexF64, length(ids), length(ids))
        vals=Float64[]
        j=1;
        h=0
        while j<=length(ids)
            b=j
            while b<length(ids) && d[ids[b + 1]]-d[ids[b]]<=plan.span
                b+=1
            end
            if b==j
                h+=1
                T[j, h]=1
                push!(vals, d[ids[j]])
            else
                plan.grouped+=1
                P=view(A, :, j:b)
                J=eigen!(Hermitian(P'*P))
                keep=findall(>(abs2(0.9tol)), J.values)
                isempty(keep) && push!(keep, length(J.values))
                V=J.vectors[:, keep]
                T[j:b, (h + 1):(h + length(keep))]=V
                append!(vals, fill(mean(d[ids[j:b]]), length(keep)))
                h+=length(keep)
            end
            j=b+1
        end
        plan.compressed+=length(ids)-h
        h==length(ids) && all(isone, diag(T)) && return nothing, nothing
        A*view(T, :, 1:h), vals
    end

    function thermal_target(s, k, c, m)
        g=s.plan;
        q=s.q
        edge=q.mu+TEMP*log(2/1.e-6-1)
        d=q.val[k]
        r=cluster_boundary(d, edge+0.005, g.span)
        margin=g.density && !q.expanded ? min(g.margin, 0.5TEMP) : g.margin
        b=cluster_boundary(view(c.d, 1:m), edge+margin, g.span)
        clamp(max(r, b), 1, m)
    end

    function band_policy(m = :FermiSplit)
        @assert m in VARIANTS
        BandPolicy(;
            clusters = m ∉ (:SharedSolver, :DMRC),
            density = m ∉ (:SharedSolver, :BCR),
            bound = 0.025,
            guard = 0.125,
            relax = 1.0,
            margin = 0.04,
        )
    end

    function predict_orbitals(s, k, h, X, p, nc)
        q=s.q
        f=s.anchor[k]
        c=q.core.coarse[k]
        L=c.rows
        m=size(X, 2)
        p=min(p, size(f.Y, 2))
        B=f.X[:, 1:p]
        e=s.energy[k][1:p]
        v=q.core.v-s.refv[k]
        dc=real(v[1])
        v[1]=0
        l=min(length(L), s.sketch)
        V=v[view(q.idx[k], :, 1:l)]
        R=f.Y[:, 1:p]-B*Diagonal(e)
        D=V*B[L[1:l], :]
        R.+=D
        M=B'*D
        A=eigen!(Hermitian((M+M')/2+Diagonal(e)))
        d=A.values .+ dc
        U=B*A.vectors
        Z=R*A.vectors
        mul!(Z, U, U'*Z, -1.0, 1.0)
        W=correct_tangent(s, k, d, Z, U, h.fourier_op.multiplier, c, real(q.core.v[1]), p)
        if s.plan.density &&
           s.age[k]==0 &&
           isnothing(q.cache[k]) &&
           s.plan.last_tangent[k]==length(q.outside)
            feedback=s.plan.feedback
            proxy=density_proxy(d, W, Z, q.mu, p, s.model.vol)
            if feedback.pause_until>=length(q.outside)+1 || !(proxy<=s.plan.guard*q.prev)
                q.low+=p
                feedback.rejected+=1
                return nothing, p
            end
        end
        if s.plan.active || (s.plan.density && q.prev>=s.policy.bound)
            ξ=density_proxy(d, W, Z, s.q.mu, p, s.model.vol)
            s.plan.proxy=ξ
            s.plan.ntrial+=1
            if ξ>s.plan.guard*s.q.prev
                q.low+=p
                s.plan.safety+=1
                return nothing, p
            end
            s.plan.naccept+=1
        end
        a=s.par
        S=a.stored_images[k]
        if a.response && S!==nothing && a.beta>0
            T=S.X
            rhs=T' * Z - S.Y' * W + (T' * W)*Diagonal(d .- dc)
            vals=a.retained_energies[k]
            for j in 1:p, i in 1:length(vals)
                rhs[i, j]/=max(0.10, vals[i]+dc-d[j])
            end
            alpha=min(a.beta, a.limiter*norm(W)/max(1.e-20, norm(rhs)))
            mul!(W, T, rhs, alpha, 1.0)
            mul!(W, U, U'*W, -1.0, 1.0)
            a.reused+=length(vals)
        end
        selfenergy_grid!(s.par, U, d, W, Z, s.mix, p)
        C=p==m ? U : hcat(U, f.X[:, (p + 1):m])
        rdiv!(C, cholesky!(Hermitian(C'*C)).U)
        λ=p==m ? d : vcat(d, max.(d[end], s.energy[k][(p + 1):end] .+ dc))
        s.fresh+=p
        q.low+=p
        s.ntest+=min(p, nc)
        s.ndirect+=1
        (;
            X = C,
            λ,
            residual_norms = fill(NaN, m),
            n_matvec = 0,
            n_iter = 0,
            converged = true,
        ),
        p
    end

    function step_work(q, step)
        partner=q.core.pair.partner
        base=(step-1)*length(partner)
        work=width=0
        for k in eachindex(partner)
            partner[k]>0 && continue
            j=base+k
            work+=q.core.mv[j]+q.deltas[j]
            width+=q.used[j]
        end
        work, max(1, width)
    end

    function response_feedback!(s, h)
        pl=s.plan
        pl.density || return
        f=pl.feedback
        n=length(h)
        n>=4 || return
        q=s.q
        fresh=pl.tangent_directions_skipped-f.saved
        f.saved=pl.tangent_directions_skipped
        if f.pending>0
            w, p=step_work(q, n)
            full=q.restored[n]
            full && (f.recovery_columns+=w)
            rate=sqrt(max(0.0, f.first_rate*q.slope))
            effort=(f.first_work+w/p)/2
            lost=effort>1.15*f.prior_work && rate>0.85*f.prior_rate
            stalled=rate>min(0.8, 1.6*f.prior_rate) || q.slope>=1.0
            repair=(full && q.slope>0.7) || (q.core.lastfull && !q.terminal)
            f.windows+=1
            f.pending=0
            if lost || stalled || repair
                f.setbacks+=1
                f.weight*=0.5
                f.pause_until=n+2
                q.localized && (q.demand=true)
            else
                f.weight=min(1.0, 1.25*f.weight)
            end
        end
        fresh>0 || return
        w1, p1=step_work(q, n-1)
        w2, p2=step_work(q, n-2)
        w, p=step_work(q, n)
        f.prior_work=max(0.5, (w1/p1+w2/p2)/2)
        f.prior_rate=clamp(sqrt(h[n - 1]/max(h[n - 3], eps(Float64))), 0.12, 0.7)
        f.first_rate=q.slope
        f.first_work=w/p
        f.pending=n
        if q.slope>=1.0 || (q.core.lastfull && !q.terminal)
            f.pause_until=n+2
            q.localized && (q.demand=true)
        end
    end

    function forecast_response!(s, h, occ, kw)
        pl=s.plan
        fc=pl.forecast
        fc.ready=false
        fc.risk=0.0
        fc.credit=0
        q=s.q
        n=length(h)
        pl.density && !pl.active && !pl.sparse && n>=3 && occ!==nothing || return
        (q.core.lastfull || q.terminal || q.reseed || q.cooldown>0 || q.stalls>0) && return
        n+1>pl.feedback.pause_until && pl.feedback.pending==0 && pl.feedback.setbacks<2 ||
            return
        upper=q.localized && pl.wide ? 4*pl.cap : pl.cap
        2*q.polish*TOL<q.prev<upper && q.slope<0.8 || return
        q.restored[n] && return
        recent=h[n]/max(h[n - 1], eps(Float64))
        prior=h[n - 1]/max(h[n - 2], eps(Float64))
        rate=clamp(sqrt(recent*clamp(prior, 0.06, 1.0)), 0.08, 0.8)
        predicted=s.model.predicted_ratio
        if isfinite(predicted)
            rate=min(rate, sqrt(rate*clamp(predicted, 0.08, 1.0)))
        end
        rnext=q.prev*min(rate, clamp(recent, 0.08, 0.8))
        rnext>q.polish*TOL || return
        fc.rate=rate
        fc.residual=rnext
        w1, p1=step_work(q, n)
        w2, p2=step_work(q, n-1)
        fc.work=max(1.0, (w1+w2)/2, (p1+p2)/2)
        fc.recovery=max(2.0*max(p1, p2), Float64(max(w1, w2)))
        for t in n:-1:max(2, n - 3)
            if q.restored[t]
                fc.recovery=max(fc.recovery, Float64(first(step_work(q, t))))
                break
            end
        end
        nk=length(occ)
        resize!(fc.weight, nk)
        resize!(fc.slope, nk)
        resize!(fc.slope2, nk)
        scale=sum(kw)
        scale>0 || return
        fill!(fc.weight, 0.0)
        fc.susceptibility=fc.square_sum=0.0
        for k in eachindex(occ)
            owner=q.core.pair.partner[k]
            owner=owner>0 ? owner : k
            fc.weight[owner]+=kw[k]/scale
        end
        for k in eachindex(occ)
            total=squared=0.0
            for f in occ[k]
                g=max(0.0, f*(1-f/2)/TEMP)
                total+=g
                squared+=g*g
            end
            fc.slope[k]=total
            fc.slope2[k]=squared
            fc.susceptibility+=fc.weight[k]*total
            fc.square_sum+=fc.weight[k]*squared
        end
        fc.ready=true
    end

    function forecast_cost(s, k, proxy, saved, width, initial)
        fc=s.plan.forecast
        q=s.q
        fc.evaluated+=1
        gain=s.model.amplification
        increment=gain*fc.weight[k]*proxy
        risk=gain*fc.risk+increment
        rate=fc.rate
        delay=log1p(risk/fc.residual)/(-log(rate))
        margin=max(fc.residual-q.polish*TOL, eps(Float64))
        repair=clamp(risk/margin, 0.0, 1.0)
        charge=delay*fc.work+repair*fc.recovery
        if initial && s.bypass && q.prev<s.policy.bound
            charge+=width*min(1.0, proxy/max(fc.residual*s.plan.guard, eps(Float64)))
        end
        capacity=min(response_budget(s), 0.20*fc.residual*s.plan.feedback.weight)
        accept=isfinite(charge) &&
               risk<=capacity &&
               risk<margin &&
               increment<0.10*fc.residual &&
               saved>0 &&
               charge<0.85*(fc.credit+saved)
        accept || (fc.vetoes+=1)
        accept
    end

    function book_response!(s, k, proxy, saved)
        fc=s.plan.forecast
        fc.risk+=fc.weight[k]*proxy
        fc.credit+=saved
        s.plan.proxy=proxy
    end

    function stable_occupations(s, k, d, expanded = false)
        q=s.q
        pl=s.plan
        pl.density && pl.forecast.ready && !pl.active && !pl.sparse || return false
        (q.core.lastfull || q.reseed || q.cooldown>0 || q.stalls>0) && return false
        cap=expanded && q.localized && pl.wide && q.slope<0.5 ? 4*pl.cap : pl.cap
        q.slope<0.8 && 2*q.polish*TOL<q.prev<cap || return false
        step=length(q.outside)+1
        f=pl.feedback
        f.pending==0 && f.setbacks<2 && step>f.pause_until || return false
        age=step-pl.last_tangent[k]
        step>=4 && (age>1 || (expanded && age==0)) || return false
        old=q.val[k]
        n=searchsortedlast(d, q.mu)
        0<n<=length(d) && n==searchsortedlast(old, q.mu) || return false
        n<length(old) || return false
        m=length(d)
        m<length(old) && old[m + 1]-old[m]<=pl.span && return false
        lower=max(d[n], old[n])
        upper=n<length(d) ? min(old[n + 1], d[n + 1]) : old[n + 1]
        min(q.mu-lower, upper-q.mu)>1.5TEMP || return false
        abs(d[n]-old[n])<0.25*(upper-lower)
    end

    function response_clusters(d, ids, span)
        for j in ids
            j>1 && d[j]-d[j - 1]<=span && !(j-1 in ids) && return false
            j<length(d) && d[j + 1]-d[j]<=span && !(j+1 in ids) && return false
        end
        true
    end

    function response_budget(s)
        pl=s.plan
        fraction=pl.wide || s.q.localized ? pl.bound : pl.guard
        fraction*pl.feedback.weight*s.q.prev
    end

    @inline function fermi_pair(e, mu)
        x=(e-mu)/TEMP
        u=exp(-abs(x))
        f=x>=0 ? 2u/(1+u) : 2/(1+u)
        f, 2u/(TEMP*(1+u)^2)
    end

    @inline function fermi_divdiff(a, b, mu)
        gap=abs(a-b)
        gap<=sqrt(eps(Float64))*TEMP && return -last(fermi_pair((a+b)/2, mu))
        u=exp(-abs((a-mu)/TEMP))
        v=exp(-abs((b-mu)/TEMP))
        factor=exp(-max(0.0, max(mu-max(a, b), min(a, b)-mu)/TEMP))
        2*factor*expm1(-gap/TEMP)/((1+u)*(1+v)*gap)
    end

    function projector_response(s, k, d, R, ids, W, gram)
        q=s.q
        fc=s.plan.forecast
        weight=fc.weight[k]
        weight>0 || return nothing
        r=length(ids)
        S=W'*view(R, :, ids)
        H=-(S+S')*0.5
        norm(H)<=0.25TEMP || return nothing
        occ=Vector{Float64}(undef, r)
        slopes=similar(occ)
        numerator=0.0
        rest=max(0.0, fc.susceptibility-weight*fc.slope[k])
        rest2=max(0.0, fc.square_sum-weight*fc.slope2[k])
        for j in eachindex(q.val[k])
            j in ids && continue
            energy=j<=length(d) ? d[j] : q.val[k][j]
            g=last(fermi_pair(energy, q.mu))
            rest+=weight*g
            rest2+=weight*g*g
        end
        for a in 1:r
            occ[a], slopes[a]=fermi_pair(d[ids[a]], q.mu)
            numerator+=weight*slopes[a]*real(H[a, a])
        end
        chi=rest+weight*sum(slopes)
        shift=chi>eps(Float64) ? numerator/chi : 0.0
        abs(shift)<=0.25TEMP || return nothing
        fc.max_shift=max(fc.max_shift, abs(shift))
        P=similar(H)
        for a in 1:r
            P[a, a]=-slopes[a]*(real(H[a, a])-shift)
            for b in 1:(a - 1)
                P[b, a]=fermi_divdiff(d[ids[b]], d[ids[a]], q.mu)*H[b, a]
                P[a, b]=conj(P[b, a])
            end
        end
        G=2*(Diagonal(occ)*gram*Diagonal(occ))+P'*P
        other=rest2*abs2(shift)/weight
        total=max(0.0, real(tr(G)))+other
        proxy=sqrt(total/s.model.vol)
        isfinite(proxy) || return nothing
        (; G, H, P, occ, shift, other, proxy)
    end

    function response_rank(s, k, d, R, ids, W, gram, initial)
        pl=s.plan
        pl.tangent_trials+=1
        r=length(ids)
        data=projector_response(s, k, d, R, ids, W, gram)
        data===nothing && return r, W, nothing
        if data.proxy<=response_budget(s) && real(tr(gram))<=0.0025
            return 0, W, data
        end
        initial && r>=3 && !s.q.localized && pl.feedback.setbacks==0 || return r, W, nothing
        budget=abs2(response_budget(s))*s.model.vol
        tail=data.other
        tail<0.25budget || return r, W, nothing
        L=eigen!(Hermitian(data.G))
        dropped=0
        risk=Inf
        for a in 1:(r - 1)
            tail+=max(0.0, L.values[a])
            tail<=0.25budget || break
            if L.values[a + 1]>4*max(0.0, L.values[a])
                dropped=a
                risk=sqrt(tail/s.model.vol)
            end
        end
        dropped>=1 || return r, W, nothing
        forecast_cost(s, k, risk, dropped, length(d), false) || return r, W, nothing
        V=view(L.vectors, :, (dropped + 1):r)
        compressed=W*(Diagonal(data.occ)*V)
        r-dropped, compressed, (; proxy = risk)
    end

    function schur_tangent(s, B, Y, F, d, ids, W)
        m=length(d)
        t=size(B, 2)-m
        t>0 || return W
        V=view(F.vectors, :, (m + 1):(m + t))
        e=view(F.values, (m + 1):(m + t))
        e[1]-d[last(ids)]>s.plan.span || return nothing
        C=V'*(Y'*W)
        for j in eachindex(ids), i in eachindex(e)
            C[i, j]/=e[i]-d[ids[j]]
        end
        sum(abs2, C)<=0.25*sum(abs2, W) || return nothing
        D=copy(W)
        mul!(D, B, V*C, -1.0, 1.0)
        D
    end

    function response_proposal(s, k, B, Y, F, U, d, R, ids, W, data, rn, tol)
        pl=s.plan
        m=length(d)
        expanded=size(B, 2)>m
        if expanded &&
           s.bypass &&
           s.q.prev<s.policy.bound &&
           maximum(view(rn, ids))<=3tol &&
           data.proxy<=0.12*pl.forecast.residual
            forecast_cost(s, k, data.proxy, length(ids), m, false) || return nothing
            AX=R+U*Diagonal(d)
            pl.forecast.locked+=1
            return (; X = U, λ = d, AX, proxy = data.proxy)
        end
        D=schur_tangent(s, B, Y, F, d, ids, W)
        D===nothing && return nothing
        if D!==W
            sum(abs2, D)<=0.0025 || return nothing
            data=projector_response(s, k, d, R, ids, D, D'*D)
            data===nothing && return nothing
            data.proxy<=response_budget(s) || return nothing
        end
        forecast_cost(s, k, data.proxy, length(ids), m, true) || return nothing
        X=copy(U)
        @views X[:, ids].-=D
        Q=eigen!(Hermitian(X'*X))
        minimum(Q.values)>0.5 || return nothing
        X=X*(Q.vectors*Diagonal(inv.(sqrt.(Q.values)))*Q.vectors')
        H=Matrix(Diagonal(complex.(d)))
        @views H[ids, ids].+=data.H
        T=eigen!(Hermitian(H))
        e=T.values
        stable_occupations(s, k, e, expanded) || return nothing
        maximum(abs, e-d)<=0.25TEMP || return nothing
        expanded && (pl.feedback.corrected+=1)
        pl.forecast.projected+=1
        (; X = X*T.vectors, λ = e, AX = nothing, proxy = data.proxy)
    end

    function expand_space(s, k, inner, M, X, kin, nc, tol, depth, shift, C0, avg, Y, cost)
        n, m=size(X)
        par=s.par
        B=X
        Y0=Y
        s.select && s.q.core.lastfull && (depth=26)
        update=s.evolve && (inner || par.resp)
        K=update ? B'*Y : zeros(ComplexF64, 0, 0)
        tested=false
        for it in 0:depth
            F=eigen!(Hermitian(update ? copy(K) : B'*Y))
            V=@view F.vectors[:, 1:m]
            d=F.values[1:m]
            U=B*V
            R=Y*V
            @inbounds for j in 1:m, i in 1:n
                R[i, j]-=U[i, j]*d[j]
            end
            rn=[norm(v) for v in eachcol(R)]
            first=s.q.core.calls<=length(s.q.core.pair.partner)
            schur=cheap_grid(s) && (first ? n>350 : inner)
            if s.plan.active &&
               inner &&
               it==0 &&
               !s.q.core.lastfull &&
               maximum(view(rn, 1:nc))>=par.eta*tol
                W=correct_tangent(s, k, d, R, U, kin, C0, avg, nc)
                ξ=density_proxy(d, W, R, s.q.mu, nc, s.model.vol)
                s.plan.proxy=ξ
                s.plan.ntrial+=1
                if ξ<=s.plan.bound*s.q.prev
                    s.plan.naccept+=1
                    E=copy(U)
                    dress_grid!(E, d, W, R, par.power, nc)
                    rdiv!(E, cholesky!(Hermitian(E'*E)).U)
                    par.approx=true
                    s.ntest+=nc;
                    s.ndirect+=1
                    return (;
                        X = E,
                        λ = d,
                        residual_norms = fill(NaN, m),
                        n_matvec = cost,
                        n_iter = 0,
                        converged = true,
                    )
                end
            end
            if s.joint &&
               !(s.plan.density && s.q.expanded && s.q.demand && s.q.slope>0.65) &&
               (inner || schur) &&
               it==0 &&
               (
                   schur ||
                   s.q.prev<min(0.016, s.policy.bound) ||
                   (par.resp && s.q.prev<par.wrap)
               )
                if maximum(
                    view(rn, 1:nc),
                )<=(schur ? (first ? par.cap : par.stretch*tol) : s.mult*tol)
                    tpost=time_ns()
                    W=correct_tangent(s, k, d, R, U, kin, C0, avg, nc)
                    if par.response && !first && par.stored_images[k]!==nothing
                        S=par.stored_images[k]
                        rhs=S.X'*view(R, :, 1:nc)-S.Y'*W+(S.X'*W)*Diagonal(d[1:nc])
                        vals=par.retained_energies[k]
                        for j in 1:nc, i in 1:length(vals)
                            rhs[i, j]/=max(0.10, vals[i]-d[j])
                        end
                        mul!(
                            W,
                            S.X,
                            rhs,
                            min(
                                par.beta*par.limiter,
                                par.limiter*norm(W)/max(1.e-20, norm(rhs)),
                            ),
                            1.0,
                        )
                        mul!(W, U, U'*W, -1.0, 1.0)
                        par.reused+=length(vals)
                    end
                    if schur
                        par.count+=nc
                        par.approx=true
                        par.ds+=first*nc
                    end
                    if par.carry && inner
                        s.anchor[k]=RitzFrame(U, R+U*Diagonal(d))
                        s.refv[k]=s.q.core.v
                    end
                    E=copy(U)
                    if par.resp
                        if schur
                            dress_grid!(E, d, W, R, first ? par.seedmix : par.power, nc)
                        else
                            selfenergy_grid!(par, E, d, W, R, s.mix, nc)
                        end
                    else
                        e=real.(diag(W'*R[:, 1:nc]))
                        E[:, 1:nc].-=s.mix*W
                        d[1:nc].-=clamp.(s.mix*e, 0.0, 0.01)
                        accumulate!(max, d, d)
                    end
                    rdiv!(E, cholesky!(Hermitian(E'*E)).U)
                    s.ntest+=nc
                    s.ndirect+=1
                    s.maxpre=max(s.maxpre, maximum(view(rn, 1:nc))/tol)
                    s.correct_s+=elapsed(tpost)
                    return (;
                        X = E,
                        λ = d,
                        residual_norms = fill(NaN, m),
                        n_matvec = cost,
                        n_iter = 0,
                        converged = true,
                    )
                end
            end
            if s.select && inner && (it==0 || !s.q.core.pair.inner.dense)
                ids=Int[]
                for j in 1:nc
                    e=clamp((d[j]-s.q.mu)/TEMP, -30.0, 30.0)
                    lim=tol*min(1.0, par.eta*sqrt(1+exp(e)))
                    if s.plan.active && rn[j]>=lim
                        f=1/(1+exp(e))
                        ratio=rn[j]*sqrt(f^2+f*(1-f))
                        if ratio<s.plan.relax*tol
                            s.plan.drops+=1
                            continue
                        end
                    end
                    rn[j]>=lim && push!(ids, j)
                end
            else
                bound=s.select && inner ? 0.6*tol : tol
                if s.plan.clusters && s.q.core.lastfull
                    nc=max(nc, cluster_boundary(d, s.q.mu+TEMP*14.55, s.plan.span))
                elseif par.tail == -1 && s.q.core.lastfull && isfinite(s.q.mu)
                    edge=s.q.mu+TEMP*(log(2/1.e-6-1)+0.5)
                    d[nc]<=edge && (nc=m)
                end
                if s.q.terminal && s.plan.folded && s.policy.guards[end][2]>0.01 && nc<m
                    edge=s.q.mu+TEMP*log(2/1.e-6-1)
                    j=searchsortedlast(d, edge)+1
                    if nc<j<=m && d[j]-edge<=max(4TEMP, rn[j])
                        s.plan.edge_promotions+=j-nc
                        nc=j
                    end
                end
                ids=findall(x -> !(x<bound), view(rn, 1:nc))
                if s.q.terminal && nc<m && (isempty(ids) || it==0)
                    limit=s.q.mu+TEMP*log(2/1.e-6-1)
                    upper=nc
                    for j in (nc + 1):m
                        rn[j]<tol && continue
                        gap=d[j]-limit
                        if !s.q.expanded &&
                           s.plan.density &&
                           it==0 &&
                           !isempty(ids) &&
                           gap>4TEMP
                            continue
                        end
                        gap>2TEMP && rn[j]<0.5gap && continue
                        defect=sum(
                            abs2(R[i, j])/max(kin[i]+avg-d[j], 0.12) for i in axes(R, 1)
                        )
                        factor=s.q.expanded ? 2.0 : 1.5
                        if gap<=0.05TEMP || gap<=max(factor*defect, 0.05rn[j])
                            if it<5 && gap>0.05TEMP
                                s.plan.edge_probes+=1
                                push!(ids, j)
                            else
                                upper=max(upper, cluster_boundary(d, d[j], s.plan.span))
                            end
                        end
                    end
                    if upper>nc
                        s.plan.edge_promotions+=upper-nc
                        append!(ids, (j for j in (nc + 1):upper if rn[j]>=tol))
                        sort!(unique!(ids))
                        nc=upper
                    end
                end
            end
            if inner && s.plan.density && !s.q.demand && it<3 && length(ids)>1
                score=0.0
                cap=0.04*min(s.q.prev, 0.05)/max(1.0, s.model.amplification)
                while length(ids)>1
                    j=last(ids)
                    gap=d[j]-s.q.mu
                    gap>5TEMP && rn[j]<0.5gap || break
                    occ, sl=fermi_pair(d[j], s.q.mu)
                    w=rn[j]/max(gap, 0.1)
                    inc=2*(occ*w)^2+(sl*rn[j]*w)^2
                    score+inc<=cap^2*s.model.vol || break
                    score+=inc
                    s.plan.response_skips+=1
                    s.plan.drops+=1
                    pop!(ids)
                end
            end
            if s.plan.clusters && length(ids)>1 && s.q.core.lastfull
                Rmix, Es=rotate_residuals(s.plan, R, d, ids, tol)
            elseif (!s.plan.clusters || !s.q.core.lastfull) &&
                   (
                       (par.mid && inner) ||
                       (par.edge && s.q.core.lastfull) ||
                       (par.carry && inner)
                   ) &&
                   n>350 &&
                   length(ids)>1 &&
                   par.rc>0
                A=R[:, ids]
                J=eigen!(Hermitian(A'*A))
                keep=findall(
                    >(abs2((inner && par.carry ? par.rank_floor : par.rc)*tol)),
                    J.values,
                )
                isempty(keep) && push!(keep, length(ids))
                if length(keep)<length(ids)
                    par.total+=length(ids)-length(keep)
                    Rmix=A*view(J.vectors, :, keep)
                    Es=transpose(abs2.(view(J.vectors, :, keep)))*d[ids]
                else
                    Rmix=nothing
                end
            else
                Rmix=nothing
            end
            if inner && it==0
                s.ntest+=nc
                s.nsel+=length(ids)
                s.ndirect+=isempty(ids)
            end
            if isempty(ids)
                if par.response &&
                   (par.exactnext || isinf(s.policy.bound) || s.q.prev<20*s.policy.bound) &&
                   !s.q.core.lastfull &&
                   !first &&
                   it>0
                    j=min(size(B, 2)-m, par.maxdim)
                    if j>0
                        T=view(F.vectors, :, (m + 1):(m + j))
                        par.stored_images[k]=RitzFrame(B*T, Y*T)
                        par.retained_energies[k]=F.values[(m + 1):(m + j)]
                        par.kept+=j
                    end
                end
                @inbounds for j in 1:m, i in 1:n
                    R[i, j]+=U[i, j]*d[j]
                end
                s.policy.inverse &&
                    it>0 &&
                    !s.q.core.lastfull &&
                    fit_grid!(s, k, X, Y0, U, R, d, nc, kin, C0, avg)
                return (;
                    X = U,
                    AX = R,
                    λ = d,
                    residual_norms = rn,
                    n_matvec = cost,
                    n_iter = it,
                    converged = true,
                )
            end
            if it==depth || size(B, 2)+length(ids)>n
                return (;
                    X = U,
                    AX = R,
                    λ = d,
                    residual_norms = rn,
                    n_matvec = cost,
                    n_iter = it,
                    converged = false,
                )
            end
            if s.select && s.q.core.lastfull
                shift=s.boost
            end
            W=isnothing(Rmix) ? R[:, ids] : Rmix
            rnk=size(W, 2)
            Z=C0.u'*W[C0.rows, :]
            @inbounds for j in 1:rnk
                λ=isnothing(Rmix) ? d[ids[j]] : Es[j]
                for i in axes(Z, 1)
                    Z[i, j]/=max(C0.d[i]+(avg-C0.meanV)-λ, shift)
                end
                for i in 1:n
                    W[i, j]/=max(kin[i]+avg-λ, shift)
                end
            end
            W[C0.rows, :]=C0.u*Z
            if it==0 &&
               par.response &&
               par.stored_images[k]!==nothing &&
               par.beta>0 &&
               !s.q.core.lastfull &&
               (par.exactnext || isinf(s.policy.bound))
                S=par.stored_images[k]
                D=isnothing(Rmix) ? d[ids] : Es
                rhs=S.X' * (isnothing(Rmix) ? R[:, ids] : A*view(J.vectors, :, keep)) -
                    S.Y' * W + (S.X' * W)*Diagonal(D)
                vals=par.retained_energies[k]
                for j in 1:rnk, i in 1:length(vals)
                    rhs[i, j]/=max(0.10, vals[i]-D[j])
                end
                mul!(
                    W,
                    S.X,
                    rhs,
                    min(par.beta, par.limiter*norm(W)/max(1.e-20, norm(rhs))),
                    1.0,
                )
                par.reused+=length(vals)
            end
            s.policy.inverse &&
                s.policy.polish &&
                s.q.core.lastfull &&
                apply_grid!(s, k, U, W, 2.0)
            for pass in 1:2
                mul!(W, B, B'*W, -1.0, 1.0)
            end
            gram=W'*W
            if inner &&
               !tested &&
               isnothing(Rmix) &&
               rnk>=2 &&
               (it>0 || !s.q.localized) &&
               stable_occupations(s, k, d, it>0) &&
               response_clusters(d, ids, s.plan.span)
                pl=s.plan
                rank, directions, data=response_rank(s, k, d, R, ids, W, gram, it==0)
                tested=it>0
                if rank==0
                    proposal=response_proposal(
                        s,
                        k,
                        B,
                        Y,
                        F,
                        U,
                        d,
                        R,
                        ids,
                        W,
                        data,
                        rn,
                        tol,
                    )
                    if proposal!==nothing
                        book_response!(s, k, proposal.proxy, rnk)
                        E, e=proposal.X, proposal.λ
                        pl.last_tangent[k]=length(s.q.outside)+1
                        pl.tangent_updates+=1
                        pl.tangent_directions_skipped+=rnk
                        par.approx=true
                        s.ndirect+=1
                        if proposal.AX!==nothing
                            return (;
                                X = E,
                                AX = proposal.AX,
                                λ = e,
                                residual_norms = rn,
                                n_matvec = cost,
                                n_iter = it,
                                converged = true,
                                exact_image = true,
                            )
                        end
                        anchor=nothing
                        if s.bypass && s.q.prev<s.policy.bound && pl.feedback.setbacks==0
                            @inbounds for j in 1:m, i in 1:n
                                R[i, j]+=U[i, j]*d[j]
                            end
                            anchor=(; X = U, Y = R, λ = d)
                        end
                        return (;
                            X = E,
                            λ = e,
                            residual_norms = fill(NaN, m),
                            n_matvec = cost,
                            n_iter = it,
                            converged = true,
                            anchor,
                        )
                    end
                    pl.feedback.rejected+=1
                elseif rank<rnk && it==0
                    reduced=directions'*directions
                    test=cholesky(Hermitian(reduced); check = false)
                    if issuccess(test) &&
                       minimum(abs, diag(test.U))>1e-9*maximum(abs, diag(test.U))
                        book_response!(s, k, data.proxy, rnk-rank)
                        pl.tangent_reductions+=1
                        pl.tangent_directions_skipped+=rnk-rank
                        pl.last_tangent[k]=length(s.q.outside)+1
                        W=directions
                        gram=reduced
                        rnk=rank
                    end
                end
            end
            C=cholesky!(Hermitian(gram); check = false)
            if !issuccess(C) || minimum(abs, diag(C.U))<1e-10*maximum(abs, diag(C.U))
                return (;
                    X = U,
                    AX = R,
                    λ = d,
                    residual_norms = rn,
                    n_matvec = cost,
                    n_iter = it,
                    converged = false,
                )
            end
            rdiv!(W, C.U)
            HW=M*W
            if update
                l=size(B, 2)
                h=l+rnk
                T=Matrix{ComplexF64}(undef, h, h)
                T[1:l, 1:l].=K
                T[1:l, (l + 1):end].=B'*HW
                T[(l + 1):end, (l + 1):end].=W'*HW
                K=T
            end
            inner && (s.level+=1)
            B=hcat(B, W)
            Y=hcat(Y, HW)
            cost+=rnk
        end
        error("Invalid expansion depth")
    end

    function solve_block(s, q, h, op, X, k, tol, nc, prec, p, canreuse)
        a=q.core
        m=size(X, 2)
        if !s.plan.clusters && s.par.tail == -1 && a.lastfull && !isempty(q.val[k])
            edge=q.mu+TEMP*(log(2/1.e-6-1)+2)
            idx=min(length(q.val[k]), max(1, nc-1))
            if q.val[k][idx]<=edge
                nc=p=m
            end
        end
        B=p==m ? X : X[:, 1:p]
        inner=q.eligible
        par=s.par
        par.approx=false
        f=q.cache[k]
        np=isnothing(f) ? 0 : min(p, size(f.Y, 2), s.g.maxrank)
        C=s.g.rankupdate && np>0 ? frame_transform(f, B, np) : nothing
        if !isnothing(C)
            Y=similar(B)
            t0=time_ns()
            delta_image!(Y, s.g.space, k, f.X, np, s.g, s.g.space.dv)
            @views Y[:, 1:np].+=f.Y[:, 1:np]
            if C!==I
                @views Y[:, 1:np].=Y[:, 1:np]*C
                s.g.updated+=np
            end
            q.hits+=np
            s.g.rank+=np
            s.evolve && inner && (s.fresh+=np)
            q.times+=elapsed(t0)
            cost=p-np
            if np<p
                Y[:, (np + 1):p].=op*B[:, (np + 1):p]
            end
        else
            Y, cost=op*B, p
        end
        if a.audit && !par.approx
            s.audit_error=max(s.audit_error, norm(h*B-Y)/max(1.0, norm(Y)))
            @assert s.audit_error<1e-9
        end
        z=expand_space(
            s,
            k,
            inner,
            op,
            B,
            h.fourier_op.multiplier,
            min(nc, p),
            tol,
            a.depth,
            0.12,
            a.coarse[k],
            real(a.v[1]),
            Y,
            cost,
        )
        extra=0
        if z.converged && p<m
            E=X[:, (p + 1):m]
            mul!(E, z.X, z.X'*E, -1.0, 1.0)
            C=cholesky!(Hermitian(E'*E); check = false)
            if !issuccess(C) || minimum(abs, diag(C.U))<0.1
                extra=z.n_matvec
                z=fallback_solve(a, op, h, X, k, tol, nc, prec)
                p=m
            else
                rdiv!(E, C.U)
                if a.lastfull
                    HE=op*E
                    J=eigen!(Hermitian(E'*HE))
                    extra+=m-p
                    λ=vcat(z.λ, J.values)
                    E=E*J.vectors
                    if J.values[1]<z.λ[end] || J.values[1]<q.mu+q.guard
                        extra+=z.n_matvec
                        z=fallback_solve(a, op, h, X, k, tol, nc, prec)
                        p=m
                        q.cache[k]=nothing
                        return (;
                            X = z.X,
                            λ = z.λ,
                            residual_norms = z.residual_norms,
                            n_iter = z.n_iter,
                            n_matvec = z.n_matvec+extra,
                            converged = z.converged,
                        ),
                        p
                    end
                else
                    e=q.val[k]
                    tail=vcat(e[(p + 1):end], fill(e[end], m-length(e)))
                    λ=vcat(z.λ, max.(z.λ[end], tail .+ real(q.dv[1])))
                end
                z=merge(
                    z,
                    (;
                        X = hcat(z.X, E),
                        λ,
                        residual_norms = vcat(z.residual_norms, fill(NaN, m-p)),
                    ),
                )
            end
        elseif !z.converged
            extra=z.n_matvec
            z=recover_block(a, h, p==m ? z.X : X, k, tol, q.terminal ? m : nc, prec)
            p=m
        end
        anchor=hasproperty(z, :anchor) ? z.anchor : nothing
        if q.reuse
            q.cache[k]=(!par.approx || (hasproperty(z, :exact_image) && z.exact_image)) &&
                       hasproperty(z, :AX) &&
                       z.converged &&
                       size(z.AX, 2)==p ? RitzFrame(z.X, z.AX) : nothing
        end
        (;
            X = z.X,
            λ = z.λ,
            residual_norms = z.residual_norms,
            n_iter = z.n_iter,
            n_matvec = z.n_matvec+extra,
            converged = z.converged,
            anchor,
        ),
        p
    end

    function update_anchor!(s, k, z)
        q=s.q
        if !isnothing(q.cache[k])
            s.anchor[k]=q.cache[k]
            s.refv[k]=q.core.v
            s.energy[k]=z.λ
        elseif hasproperty(z, :anchor) && z.anchor!==nothing
            a=z.anchor
            p=length(a.λ)
            m=length(z.λ)
            if p==m
                X=a.X
            else
                T=z.X[:, (p + 1):m]
                mul!(T, a.X, a.X'*T, -1.0, 1.0)
                C=cholesky!(Hermitian(T'*T); check = false)
                if !issuccess(C) || minimum(abs, diag(C.U))<0.1
                    s.energy[k]=Float64[]
                    return
                end
                X=hcat(a.X, rdiv!(T, C.U))
            end
            s.anchor[k]=RitzFrame(X, a.Y)
            s.refv[k]=q.core.v
            s.energy[k]=p==m ? a.λ : vcat(a.λ, view(z.λ, (p + 1):m))
            s.plan.feedback.anchors+=1
        else
            s.energy[k]=Float64[]
        end
    end

    function (s::OrbitalSolver)(h, X; prec, tol, n_conv_check, kwargs...)
        q=s.q
        s.par.approx=false
        par=s.par
        trace0=block_counters(par)
        count0=par.count;
        ds0=par.ds;
        locks0=par.locks;
        total0=par.total
        i0=s.level;
        e0=s.fresh;
        n0=s.nsel;
        c0=s.ntest;
        d0=s.ndirect
        a=q.core
        pl=s.plan
        t=time_ns()
        pl.proxy=-1.0
        cc0=pl.grouped;
        co0=pl.compressed;
        ss0=pl.safety;
        dd0=pl.drops
        b=h.basis
        nk=length(b.kpoints)
        a.calls+=1
        k=mod1(a.calls, nk)
        @assert h.kpoint.coordinate==b.kpoints[k].coordinate && b.model.n_spin_components==1
        g=s.g
        r0=g.rank
        u0=g.reuse
        h0=g.hcols
        hs0=g.hshare
        qr0=g.updated
        if k==1
            begin_grid!(a, h, size(X, 2))
            g.rankupdate && refresh_grid!(g.space, a.v)
            if s.policy.guard && !isempty(q.val)
                f=[[2/(1+exp(clamp((d-q.mu)/TEMP, -40.0, 40.0))) for d in e] for e in q.val]
                w=b.kweights
                thermal=sum(
                    w[j]*sum(x->x*(2-x), f[j]) for j in eachindex(w)
                )/sum(w .* sum.(f))
                s.policy.bound=thermal<0.05 ? Inf : TOL/thermal^1.5
            else
                thermal=0.0
                s.policy.bound=Inf
            end
            push!(
                s.policy.guards,
                (
                    cld(a.calls, nk),
                    thermal,
                    q.prev,
                    s.policy.bound,
                    Float64(q.prev<s.policy.bound),
                ),
            )
            push!(q.restored, a.lastfull)
            push!(q.cut, q.guard)
            a.calls>1 && (q.dv=a.v-q.old)
        end
        partner=a.pair.partner[k]
        if a.calls<=nk
            push!(q.cache, nothing)
            push!(s.age, 0)
            push!(pl.last_tangent, 0)
            push!(par.stored_images, nothing)
            push!(par.retained_energies, Float64[])
            push!(s.policy.bank, Secant[])
            push!(s.policy.op, nothing)
            push!(s.anchor, RitzFrame(X, X))
            push!(s.refv, ComplexF64[])
            push!(s.energy, Float64[])
            if partner>0
                push!(a.coarse, a.coarse[partner])
                push!(q.idx, q.idx[partner])
                X0=X
            else
                X0=initialize_space!(a, h, k, X)
                push!(
                    q.idx,
                    difference_indices(
                        b,
                        DFTK.G_vectors(b, h.kpoint),
                        a.coarse[k].rows[1:min(end, s.sketch)],
                    ),
                )
            end
        else
            X0=X
        end
        prior=q.hits
        low0=q.low
        if partner>0
            z=transport(a.pair.current[partner], a.pair.maps[k])
            a.copies+=1
            src=length(q.used)-k+1+partner
            p=q.used[src]
            n_conv_check=pl.lastcount[src]
            par.approx=pl.approximate[src]
        else
            P=h.nonlocal_op.P
            op=GridProduct(g.space, k, h.fourier_op.multiplier, P, P*h.nonlocal_op.D, g)
            m=size(X, 2)
            same=a.calls>nk && m==length(q.val[k])
            inner=same && !a.lastfull && !q.reseed
            p=inner && q.adapt ? clamp(count(<(q.mu+q.guard), q.val[k]), 1, m) : m
            grow =
                !a.lastfull &&
                !q.reseed &&
                a.calls>nk &&
                m>length(q.val[k]) &&
                isinf(s.policy.bound)
            if grow
                w=count(<(q.mu+q.guard), q.val[k])
                w<length(q.val[k]) && (p=clamp(w+par.width_pad, 1, m))
            end
            if !pl.clusters && par.edge && par.last && a.lastfull && same
                p=min(m, max(n_conv_check, count(<(q.mu+q.guard), q.val[k])+par.lowrank))
                par.locks+=m-p
            end
            if pl.clusters && a.lastfull
                p=m
                n_conv_check=thermal_target(s, k, a.coarse[k], m)
            end
            q.terminal && (p=m)
            q.eligible=inner
            step=cld(a.calls, nk)
            limit=par.carry ? par.lifetime : s.maxage
            eligible=inner && (q.prev<s.policy.bound)
            pl.active && inner && p>=8 && q.prev<pl.cap && (eligible=true)
            if pl.density && q.expanded && (q.demand || q.stalls>0 || q.slope>0.65)
                pl.response_vetoes+=Int(eligible)
                eligible=false
            end
            if resolve_response(s)
                pl.response_vetoes+=Int(eligible)
                eligible=false
            elseif pl.density &&
                   inner &&
                   !eligible &&
                   !pl.sparse &&
                   !pl.folded &&
                   !q.expanded &&
                   !q.demand &&
                   q.slope<0.65 &&
                   q.prev<0.08 &&
                   s.policy.guards[end][2]<0.1
                previous_block_index=length(q.used)-nk+1
                work=a.mv[previous_block_index]+q.deltas[previous_block_index]
                eligible=work>p
            end
            if pl.init && step==1
                z=initial_ritz(s, h, k, X0, n_conv_check)
                s.age[k]=1;
                par.approx=true;
                a.copies+=1
            elseif s.bypass &&
                   eligible &&
                   step>=s.start &&
                   s.age[k]<limit &&
                   !isempty(s.energy[k]) &&
                   size(s.anchor[k].X, 2)==m &&
                   size(s.anchor[k].Y, 2)>=min(p, n_conv_check)
                t0=time_ns()
                s.age[k]>0 && (par.repeated+=p)
                z, p=predict_orbitals(s, k, h, X0, p, n_conv_check)
                q.times+=elapsed(t0)
                if z===nothing
                    z,
                    p=solve_block(
                        s,
                        q,
                        h,
                        op,
                        X0,
                        k,
                        tol,
                        n_conv_check,
                        prec,
                        p,
                        q.reuse && same,
                    )
                    s.age[k]=0
                    update_anchor!(s, k, z)
                else
                    s.age[k]+=1
                    q.cache[k]=nothing
                    a.copies+=1
                end
            else
                z,
                p=solve_block(
                    s,
                    q,
                    h,
                    op,
                    X0,
                    k,
                    inner ? tol*(s.select ? 1.0 : q.scale) : tol,
                    n_conv_check,
                    prec,
                    p,
                    q.reuse && same && (!a.pair.inner.dense || !a.lastfull),
                )
                s.age[k]=par.carry && inner && isnan(z.residual_norms[1]) ? 1 : 0
                update_anchor!(s, k, z)
            end
            a.pair.current[k]=z
        end
        if z.n_matvec==0 && q.hits==prior && partner==0 && (s.age[k]==0 || q.low==low0)
            a.copies+=1
        end
        push!(par.block_counts, block_counters(par) .- trace0)
        push!(
            par.logs,
            (
                par.count-count0,
                par.ds-ds0,
                par.locks-locks0,
                n_conv_check,
                p,
                Int(par.approx),
                par.total-total0,
            ),
        )
        push!(s.evolved, s.fresh-e0)
        push!(s.stages, s.level-i0)
        push!(s.blocks, Int(s.ntest>c0))
        push!(s.direct, s.ndirect-d0)
        push!(s.firstsel, s.nsel-n0)
        push!(s.candidates, s.ntest-c0)
        push!(q.deltas, q.hits-prior)
        push!(q.projections, q.low-low0)
        push!(q.widths, size(X, 2))
        push!(q.used, a.lastfull ? size(X, 2) : p)
        c=min(p, n_conv_check)
        push!(pl.lastcount, c)
        push!(
            pl.history,
            (
                cld(a.calls, nk),
                k,
                Int(a.lastfull),
                c,
                p,
                pl.grouped-cc0,
                pl.compressed-co0,
                pl.drops-dd0,
                pl.safety-ss0,
                pl.proxy,
                z.n_matvec,
                q.hits-prior,
            ),
        )
        weighted=pl.density &&
                 !a.lastfull &&
                 pl.drops>dd0 &&
                 any(x->x>=tol, view(z.residual_norms, 1:c))
        approx=weighted || s.par.approx || s.age[k]>0 || isnan(z.residual_norms[1])
        push!(pl.approximate, approx)
        push!(s.skiplog, q.low>low0 ? 1 : approx ? 2 : 0)
        approx || (a.ratio=max(a.ratio, maximum(view(z.residual_norms, 1:c))/tol))
        if a.audit
            U=z.X[:, 1:c]
            true_r=maximum(norm, eachcol(h*U-U*Diagonal(z.λ[1:c])))
            if approx
                s.raw=max(s.raw, true_r)
                s.interr=max(s.interr, true_r/tol)
            else
                a.err=max(a.err, true_r/tol)
            end
            if partner==0 && hasproperty(z, :anchor) && z.anchor!==nothing
                r=z.anchor
                ref=h*r.X
                par.cache_error=max(par.cache_error, norm(ref-r.Y)/max(1.0, norm(ref)))
                @assert par.cache_error<1e-9
            end
            if q.reuse && partner==0 && !isnothing(q.cache[k])
                f=q.cache[k]
                ref=h*f.X[:, 1:size(f.Y, 2)]
                q.error=max(q.error, norm(ref-f.Y)/max(1.0, norm(ref)))
                @assert q.error<1e-9
            end
            if partner==0 && par.carry && q.eligible && s.age[k]>0 && q.low==low0
                r=s.anchor[k]
                par.cache_error=max(par.cache_error, norm(h*r.X-r.Y)/max(norm(r.Y), 1.0))
                @assert par.cache_error<1e-9
            end
            if partner==0 && par.kept>trace0[2]
                r=par.stored_images[k]
                par.cache_error=max(par.cache_error, norm(h*r.X-r.Y)/max(norm(r.Y), 1.0))
                @assert par.cache_error<1e-9
            end
            @assert a.err<1+1e-6 (
                k,
                a.calls,
                a.err,
                a.lastfull,
                pl.drops-dd0,
                tol,
                z.residual_norms,
            )
        end
        a.ok &= z.converged
        push!(a.mv, z.n_matvec)
        push!(
            g.counts,
            (
                a.calls,
                g.rank-r0,
                g.reuse-u0,
                g.hcols-h0,
                z.n_matvec,
                q.hits-prior,
                a.lastfull ? size(X, 2) : p,
                size(X, 2),
                g.hshare-hs0,
                g.updated-qr0,
            ),
        )
        a.eigsecs+=elapsed(t)
        (;
            X = z.X,
            λ = z.λ,
            residual_norms = z.residual_norms,
            n_iter = z.n_iter,
            n_matvec = z.n_matvec,
            converged = z.converged,
        )
    end

    function response_bands(alg, occupation, eigenvalues, ψ)
        target=alg.n_bands_converge
        width=max(alg.n_bands_compute, maximum(x->size(x, 2), ψ))
        for k in eachindex(occupation)
            f=occupation[k]
            j=length(f)
            tail=0.0
            while j>0
                w=f[j]
                tail+=abs(w)+abs(w*(1-w/2))
                tail<alg.occupation_threshold || break
                j-=1
            end
            target=max(target, j)
            if j>0
                e=eigenvalues[k]
                width=max(width, searchsortedlast(e, e[j]+alg.gap_min))
            end
        end
        (; n_bands_compute = max(target+3, width), n_bands_converge = target)
    end

    function resolve_response(s)
        q=s.q
        s.plan.density && !s.plan.sparse && !q.localized && q.seed_error>0.09
    end

    function select_response!(s, occ, th)
        pl=s.plan
        q=s.q
        pl.active=false
        if !pl.density || isnothing(occ) || q.reseed
            return
        end
        pl.sparse |= any(f->all(x->abs(x)<th, f), occ)
        q.core.lastfull && return
        q.localized && return
        if pl.sparse || pl.wide
            pl.active=true
            return
        end
        (q.seed_error<0.09 || q.slope>1.2) && return
        nk=length(occ)
        work=0.0
        cost=0.0
        for k in eachindex(occ)
            q.core.pair.partner[k]>0 && continue
            j=length(q.used)-nk+k
            m=q.widths[j]
            p=clamp(searchsortedlast(q.val[k], q.mu+q.guard), 1, m)
            thermal=sum(x->abs(x*(1-x/2)), occ[k])
            work+=max(q.core.mv[j]+q.deltas[j]-p, m-p)/(1+thermal)
            cost+=p*(1+p/length(q.core.coarse[k].rows))
        end
        if pl.ntrial>=2nk
            work*=min(1.0, (pl.naccept+1)/(0.25*pl.ntrial+1))
        end
        pl.active=work>0.35cost
    end

    function step_tolerance(s, alg, info)
        q=s.q
        dt=DFTK.determine_diagtol(alg, info)
        q.reseed && return min(dt, s.par.early/2)
        if resolve_response(s) && !q.core.lastfull && !isempty(info.history_Δρ)
            rate=0.03
            dt=min(dt, max(1.e-8, rate*minimum(info.history_Δρ)))
        end
        if s.plan.density && !q.expanded && !q.core.lastfull && q.demand && q.stalls>0
            dt=min(dt, max(1.e-8, 0.05*minimum(info.history_Δρ)))
        end
        if s.plan.density && q.demand && q.expanded && !q.terminal
            dt=min(dt, max(1.e-8, 0.04*minimum(info.history_Δρ)))
        end
        if q.stalls>=2 || (q.localized && info.n_iter>=2)
            scale=q.gap>4TEMP ? 0.08 : 0.04
            scale/=1+min(q.stalls, 3)
            return min(dt, max(1.e-8, scale*q.prev))
        end
        dt
    end

    function scf_step(b, s, gd, pol, z, input, info, alg, ferm)
        it=info.n_iter+1
        (; ψ, occupation, eigenvalues, εF)=info
        th=gd.occupation_threshold
        t=time_ns()
        exact=s.q.core.lastfull || s.q.reseed
        if it==1
            H,
            _=update_grid(
                pol,
                s.q.prev,
                exact,
                z,
                b,
                input,
                ψ,
                occupation,
                eigenvalues,
                εF,
                th,
            )
        else
            pot=potential!(z, b, input, pol, s.q.prev, exact)
            H=info.ham
            for h in H.blocks
                h.local_op.potential===pot || copyto!(h.local_op.potential, pot)
            end
        end
        pol.fieldtime+=elapsed(t)
        err=ee=0.0
        if gd.audit
            ref=DFTK.energy_hamiltonian(
                b,
                ψ,
                occupation;
                ρ = input,
                eigenvalues,
                εF,
                occupation_threshold = th,
            )
            err=maximum(abs, ref.ham[1].local_op.potential-H[1].local_op.potential)
            ee=0.0
            if !pol.xresp || exact || pol.xcstats[end][3]==0
                @assert err<1e-8 (it, err, ee)
            else
                @assert err<1.e-5 (it, err, ee)
            end
        end
        select_response!(s, occupation, th)
        forecast_response!(s, info.history_Δρ, occupation, b.kweights)
        nb=if s.q.reseed
            pol.width=0
            pol.mid=false
            s.bypass=false
            firstbands=DFTK.determine_n_bands(gd.alg, nothing, nothing, nothing)
            m=firstbands.n_bands_compute
            if size(first(ψ), 2)>m
                ψ=[copy(view(X, :, 1:m)) for X in ψ]
            end
            firstbands
        elseif s.plan.sparse || (s.plan.active && !s.plan.wide)
            response_bands(gd.alg, occupation, eigenvalues, ψ)
        else
            DFTK.determine_n_bands(gd.alg, occupation, eigenvalues, ψ)
        end
        if pol.resp
            nc=nb.n_bands_converge
            if s.q.core.lastfull && occupation!==nothing
                nc=min(nb.n_bands_compute, nc+max(0, pol.tail))
            end
            nb=(;
                n_bands_compute = max(nb.n_bands_compute, pol.width+gd.alg.n_bands_compute),
                n_bands_converge = nc,
            )
        end
        dt=step_tolerance(s, alg, info)
        if s.q.terminal
            dt=s.q.expanded ? min(dt, max(1.e-8, min(0.04*s.q.prev, 0.25TOL))) :
               min(dt, 0.9TOL)
            s.plan.terminal_tol=dt
        end
        diag=DFTK.diagonalize_all_kblocks(
            s,
            H,
            nb.n_bands_compute;
            ψguess = ψ,
            n_conv_check = nb.n_bands_converge,
            miniter = 1,
            tol = dt,
        )
        diag.converged || error("Diagonalization failed")
        occ, mu=DFTK.compute_occupation(b, diag.λ, ferm; tol_n_elec = th)
        if pol.tail == -1 && s.q.core.lastfull
            wanted=[count(>=(th), f) for f in occ]
            checked=all(
                all(<(dt), view(diag.residual_norms[k], 1:wanted[k])) for
                k in eachindex(occ)
            )
            if s.q.terminal
                checked &= all(f->last(f)<th, occ)
            end
            certified=checked ? max(nb.n_bands_converge, maximum(wanted)) : 0
            nb=(; nb.n_bands_compute, n_bands_converge = certified)
        end
        rho=stream_grid!(s.g.space, b, gd, diag.X, occ, s, pol)
        Δ=rho-input
        r=norm(Δ)*sqrt(b.dvol)
        next=(;
            basis = b,
            ham = H,
            ρ = rho,
            ψ = diag.X,
            occupation = occ,
            eigenvalues = diag.λ,
            εF = mu,
            occupation_threshold = th,
            n_iter = it,
            n_matvec = info.n_matvec+diag.n_matvec,
            history_Δρ = vcat(info.history_Δρ, r),
            nb.n_bands_converge,
            timedout = false,
        )
        if s.plan.density && !s.plan.sparse && !s.plan.folded && !s.q.expanded
            seed=it==1 ? r/sqrt(max(1.0, b.model.n_electrons)) : s.q.seed_error
            if seed<=0.09
                response=sum(
                    b.kweights[k]*sum(x->x*(1-x/2), occ[k]) for k in eachindex(occ)
                )/b.model.n_electrons
                s.plan.seed.gamma=1.5+(0.6-1.5)*clamp(1-response/0.03, 0.0, 1.0)
            end
        end
        step=s.plan.mix ? dielectric_mix(s.plan.seed, pol, z, b, Δ, mu, diag.λ) :
             mix_grid(pol, z, b, Δ, mu, diag.λ)
        if gd.audit &&
           !s.plan.mix &&
           pol.screen==1 &&
           !(pol.adaptive && isodd(round(Int, b.model.n_electrons)))
            refmix=DFTK.mix_density(
                DFTK.KerkerDosMixing(),
                b,
                Δ;
                εF = mu,
                eigenvalues = diag.λ,
            )
            pol.mixerr=max(pol.mixerr, norm(step-refmix)*sqrt(b.dvol))
            @assert pol.mixerr<1e-9
        end
        if pol.adaptive && it==1
            w=b.kweights
            therm=sum(
                w[j]*sum(x->x*(2-x), occ[j]) for j in eachindex(w)
            )/sum(w .* sum.(occ))
            s.q.polish=therm<0.005 ? 18.0 : 13.0
        end
        conv=pol.hook===nothing ? check_cycle(s.q, next) : pol.hook(s, next)
        response_feedback!(s, next.history_Δρ)
        if !conv
            control_mixing!(s.model, s.q, next.history_Δρ, occ)
            α=s.model.unscreen
            if s.plan.density
                thermal=sum(
                    b.kweights[k]*sum(x->x*(1-x/2), occ[k]) for k in eachindex(occ)
                )/b.model.n_electrons
                screen=clamp(1-thermal/0.01, 0.0, 1.0)
                density=b.model.n_electrons/b.model.unit_cell_volume
                strength=s.q.expanded ? 0.40 : 0.72
                if !s.q.expanded && s.q.gap<10TEMP
                    screen=0.0
                end
                α=max(α, strength*screen*clamp((0.05-density)/0.02, 0.0, 1.0))
            end
            s.plan.response_mix+=Int(α>s.model.unscreen)
            if s.plan.mix && α>0
                step .+= α .* (Δ .- step)
            end
        end
        gd.audit && push!(pol.errors, (err, ee, gd.err[], r))
        input+step, merge(next, (; converged = conv, reseed = s.q.reseed))
    end

    function scf_cycle(b, s, gd, pol)
        x=DFTK.guess_density(b)
        alg=DFTK.AdaptiveDiagtol(; diagtol_first = pol.early, ratio_ρdiff = pol.ratio)
        ferm=DFTK.default_fermialg(b.model)
        DFTK.seed_task_local_rng!(SEED, b.comm_kpts)
        init=(;
            n_iter = 0,
            n_matvec = 0,
            ψ = nothing,
            occupation = nothing,
            eigenvalues = nothing,
            εF = nothing,
            history_Δρ = Float64[],
        )
        ts=time_ns()
        z=local_fields(b, pol.sym)
        pol.fieldtime+=elapsed(ts)
        pol.nused=z.nused
        fun=(x, i)->scf_step(b, s, gd, pol, z, x, i, alg, ferm)
        xlast, u=mix_history(fun, x, init, s.model; maxiter = MAXITER, damping = pol.damp)
        s.plan.input=xlast
        (; ρ, ψ, occupation, eigenvalues, εF)=u
        hubbard_n=DFTK.compute_hubbard_n(b, ψ, occupation)
        fin=DFTK.energy_hamiltonian(
            b,
            ψ,
            occupation;
            ρ,
            τ = nothing,
            hubbard_n,
            eigenvalues,
            εF,
            exxalg = DFTK.VanillaExx(),
            gd.occupation_threshold,
        )
        merge(
            u,
            (;
                fin.ham,
                fin.energies,
                hubbard_n,
                τ = nothing,
                history_Etot = [fin.energies.total],
            ),
        )
    end

    function fermisplit(spec; plan = band_policy(), audit = false)
        pol=SolverSettings(; carry = false, response = false)
        pol.rank=plan.seedrank
        pol.tail=-1
        pol.hook=stop_scf
        t=time_ns()
        b=reduce_time_reversal(make_basis(spec))
        setup=elapsed(t)
        ts=time_ns()
        a=Engine(; shared = false, response = false, audit, rank = pol.rank, maxdense = 550)
        q=Cycle(; core = a, polish = pol.polish, recycle = false, skip = false)
        policy=ThermalGuard(; inverse = false, correct = false, guard = true)
        model=MixingHistory(; track_response = plan.density)
        model.vol=b.model.unit_cell_volume
        g=GridState()
        s=OrbitalSolver(;
            plan,
            sketch = 60,
            maxage = pol.span,
            par = pol,
            boost = pol.boost,
            start = pol.start,
            mult = pol.bound,
            policy,
            model,
            q,
            g,
        )
        tw=time_ns()
        g.space=sampling_grid(b)
        pol.ms=elapsed(tw)
        gd=density_map(b, g.space, audit)
        pol.width=max(0, ceil(Int, b.model.n_electrons)-gd.alg.n_bands_compute)
        plan.folded=any(op->isone(op.W) && !iszero(op.w), b.model.symmetries)
        plan.wide=pol.width>0
        q.expanded=plan.wide
        grid=gd
        r=scf_cycle(b, s, gd, pol)
        scf=elapsed(ts)
        f=DFTK.compute_forces_cart(r)
        total=elapsed(t)
        nk=length(b.kpoints)
        @assert all(q.used[(end - nk + 1):end] .== q.widths[(end - nk + 1):end])
        @assert all(iszero, s.skiplog[(end - nk + 1):end]) && isfinite(s.maxpre)
        @assert sum(a.mv)==r.n_matvec && a.calls==nk*r.n_iter
        a.respsecs=q.times
        a.nresponse=q.hits+q.low
        (; r, f, total, setup, scf, forces_s = total-setup-scf, a, nk, q, grid, s, pol)
    end

    function occupied_check(r)
        hmax=0.0;
        bad=0;
        worst=0.0
        for k in eachindex(r.ψ)
            nc=max(r.n_bands_converge, count(>=(r.occupation_threshold), r.occupation[k]))
            X=r.ψ[k][:, 1:nc]
            Y=r.ham[k]*X-X*Diagonal(r.eigenvalues[k][1:nc])
            for j in 1:nc
                val=norm(view(Y, :, j))
                occ=r.occupation[k][j]
                occ>=r.occupation_threshold && (hmax=max(hmax, val))
                if val>1.e-4
                    bad+=1
                    worst=max(worst, occ)
                end
            end
        end
        hmax, bad, worst
    end

    function native(c, callback = identity)
        t=time_ns()
        b=make_basis(c)
        setup=elapsed(t)
        r=self_consistent_field(b; seed = SEED, callback)
        scf=elapsed(t)-setup
        f=DFTK.compute_forces_cart(r)
        total=elapsed(t)
        (; r, f, total, setup, scf, forces_s = total-setup-scf)
    end

    isnative(m)=m==:DFTK
    solve(c, m)=isnative(m) ? native(c) : fermisplit(c; plan = band_policy(m))

    mutable struct LastInput
        rho::Any
    end
    function (s::LastInput)(state)
        state.stage==:iterate && state.converged && (s.rho=copy(state.ρin))
        nothing
    end

    function replay(c, m)
        if isnative(m)
            s=LastInput(nothing)
            u=native(c, s)
            input=s.rho
        else
            u=solve(c, m)
            input=u.s.plan.input
        end
        u.r.converged && !isnothing(input) || error("No converged SCF state")
        u, input
    end

    const DENSE_AUDIT_LIMIT=2000
    function reference_spectrum(H, r, nr, force_dense)
        b=r.basis
        nmin=minimum(size(x, 1) for x in r.ψ)
        nmax=maximum(size(x, 1) for x in r.ψ)
        if force_dense || nmax<=DENSE_AUDIT_LIMIT
            v=vec(DFTK.fft(b, H[1].local_op.potential)) ./ sqrt(b.model.unit_cell_volume)
            sp=map(eachindex(r.ψ)) do k
                h=H[k]
                A=assemble(static_block(h, DFTK.G_vectors(b, h.kpoint)), v)
                eigen!(Hermitian(A), 1:nr)
            end
            return [x.vectors for x in sp], [x.values for x in sp], "Dense", nr
        end
        for extra in (8, 20)
            width=min(nr+extra, nmin)
            DFTK.seed_task_local_rng!(SEED+UInt64(extra), b.comm_kpts)
            result=DFTK.diagonalize_all_kblocks(
                DFTK.lobpcg_hyper,
                H,
                width;
                interpolate_kpoints = false,
                n_conv_check = nr,
                tol = 1e-9,
                maxiter = 300,
            )
            result.converged || continue
            X=[copy(view(x, :, 1:nr)) for x in result.X]
            e=[x[1:nr] for x in result.λ]
            err=maximum(
                maximum(norm, eachcol(H[k]*X[k]-X[k]*Diagonal(e[k]))) for k in eachindex(X)
            )
            err<1e-8 && return X, e, "LOBPCG", width
        end
        error("Independent widened eigenproblem did not reach the required residual.")
    end

    function audit_density(r, input, force_dense)
        b=r.basis
        th=r.occupation_threshold
        H=DFTK.energy_hamiltonian(
            b,
            r.ψ,
            r.occupation;
            ρ = input,
            eigenvalues = r.eigenvalues,
            εF = r.εF,
            occupation_threshold = th,
        ).ham
        n=size(first(r.ψ), 2)
        nr=min(n+6, minimum(size(x, 1) for x in r.ψ))
        nr>n || error("No space to widen spectrum")
        X, e, reference_solver, reference_width=reference_spectrum(H, r, nr, force_dense)
        f, mu=DFTK.compute_occupation(b, e, DFTK.default_fermialg(b.model); tol_n_elec = th)
        ref=DFTK.compute_density(b, X, f; occupation_threshold = th)
        scale=sqrt(b.dvol)
        delta2=0.0
        blocks=NamedTuple[]
        for k in eachindex(f)
            rh=maximum(norm, eachcol(H[k]*X[k]-X[k]*Diagonal(e[k])))
            ids=findall(>=(th), f[k])
            crossed=filter(j->j>n || r.occupation[k][j]<th, ids)
            lost=length(crossed)
            js=isempty(crossed) ? "-" : join(crossed, ",")
            low=isempty(crossed) ? "-" :
                join([j>n ? 0.0 : r.occupation[k][j] for j in crossed], ",")
            high=isempty(crossed) ? "-" : join(f[k][crossed], ",")
            df=maximum(abs.([r.occupation[k]; zeros(nr-n)]-f[k]))
            I1=findall(>=(th), r.occupation[k])
            Q=r.ψ[k][:, I1]
            T=X[k][:, ids]
            g=f[k][ids]
            a=r.occupation[k][I1]
            B=Q'*T
            off=T-Q*B
            err=norm(Diagonal(a)-B*Diagonal(g)*B')^2+2norm(B*Diagonal(g)*off')^2+real(
                tr((Diagonal(g)*(off'*off))^2),
            )
            pc=sqrt(max(0.0, err))
            delta2+=b.kweights[k]*pc^2
            push!(
                blocks,
                (;
                    k,
                    weight = b.kweights[k],
                    pw = size(Q, 1),
                    bands = n,
                    widened = nr,
                    occupied = length(ids),
                    lost,
                    threshold = th,
                    indices = js,
                    estimated_occ = low,
                    reference_occ = high,
                    df,
                    ref_H = rh,
                    tail = last(f[k]),
                    deltaP = pc,
                ),
            )
        end
        ri=norm(r.ρ-input)*scale
        rt=norm(ref-input)*scale
        @assert abs(ri-last(r.history_Δρ))<1e-10
        oh, bad, worst=occupied_check(r)
        maxH, orth=diagnostics(r)
        dn=abs(sum(r.ρ)*b.dvol-b.model.n_electrons)
        lost=sum(x->x.lost, blocks)
        refH=maximum(x->x.ref_H, blocks)
        tail=maximum(last, f)
        pass=r.converged &&
             oh<=1.e-4 &&
             rt<=TOL &&
             ri<=TOL &&
             refH<1.e-8 &&
             tail<th &&
             lost==0 &&
             dn<=1e-5 &&
             orth<=1e-7
        (;
            pass,
            reference_solver,
            reference_width,
            reported = ri,
            true_residual = rt,
            missing_states = lost,
            occupied_H_Ha = oh,
            reference_H_Ha = refH,
            tail,
            orth,
            dN = dn,
            buffer_failures = bad,
            worst_buffer_occ = worst,
            global_H_Ha = maxH,
            deltaP = sqrt(delta2),
            density_defect = norm(ref-r.ρ)*scale,
            dmu_Ha = abs(mu-r.εF),
        ),
        blocks
    end

    const PROBLEMS=Ref(0)
    const SCHEMAS=Dict{String, String}()
    const CLOCK0=time_ns()
    stamp(args...) =
        (println(Dates.format(now(), "yyyy-mm-dd HH:MM:SS"), "  ", args...); flush(stdout))
    clean(x)=replace(string(x), r"[\t\n\r]"=>" ")
    function dat(name, r::NamedTuple)
        path=joinpath(JOB, name*".dat")
        header=join(keys(r), '\t')
        firstfile=!haskey(SCHEMAS, name)
        get!(SCHEMAS, name, header)==header || error("Inconsistent columns in $name")
        open(path, firstfile ? "w" : "a") do io
            firstfile && println(io, header)
            println(io, join(clean.(values(r)), '\t'))
        end
    end

    function problem(c, m, phase, e, bt)
        e isa InterruptException && rethrow()
        PROBLEMS[]+=1
        stamp("ERROR ", c.name, " ", m, " ", phase)
        showerror(stdout, e, bt)
        println()
        flush(stdout)
        dat(
            "Failures",
            (system = c.name, method = m, stage = phase, message = sprint(showerror, e)),
        )
    end

    function inputs(specs)
        cpu=only(cpu_list())
        path="/sys/devices/system/cpu/cpu$cpu/topology/core_id"
        info=(;
            cpu,
            core = isfile(path) ? strip(read(path, String)) : "NA",
            processor = Sys.cpu_info()[1].model,
            julia = VERSION,
            dftk = pkgversion(DFTK),
            pspdata = pkgversion(PseudoPotentialData),
            threads = Threads.nthreads(),
            dftk_threads = DFTK.get_DFTK_threads(),
            blas = BLAS.get_num_threads(),
            fft = DFTK.FFTW.get_num_threads(),
            mpi = DFTK.mpi_nprocs(DFTK.MPI.COMM_WORLD),
            backend = BLAS.get_config(),
            family = FAMILY,
            xc = "PBE",
            smearing = "FermiDirac",
            temperature_Ha = TEMP,
            seed = Int(SEED),
            tol = TOL,
            internal_tol = 0.9TOL,
            reference_tol = REFERENCE_TOL,
            sha256 = bytes2hex(sha256(read(@__FILE__))),
        )
        stamp(info)
        for m in (:DFTK, VARIANTS...)
            dat(
                "Methods",
                (;
                    method = m,
                    native = m==:DFTK,
                    band_cluster_refinement = m in (:BCR, :FermiSplit),
                    density_matrix_response_control = m in (:DMRC, :FermiSplit),
                ),
            )
        end
        dat("Environment", info)
        fam=PseudoFamily(FAMILY)
        for x in sort(unique(vcat([c.elements for c in specs]...)))
            p=fam[x]
            dat(
                "Pseudopotentials",
                (
                    element = x,
                    family = FAMILY,
                    file = basename(p),
                    header = readline(p),
                    sha256 = bytes2hex(sha256(read(p))),
                ),
            )
        end
        for c in specs
            L, E, P=geometry(c)
            if c.role=="main"
                x=first(E)
                family=c.group=="metal" ? FAMILY_NAME[c.name] :
                       c.group=="semiconductor" ? (x==:Si ? "group_IV" : "III-V") :
                       c.name in ("BN", "C") ? "wide_gap_covalent" :
                       c.name=="AlN" ? "III-V_nitride" : "alkali_hydride"
                dat(
                    "Materials",
                    (;
                        material = c.name,
                        class = c.group,
                        family,
                        prototype = c.kind,
                        a_A = c.a,
                        c_A = get(HCP_C, c.name, NaN),
                        size_reference = size_reference(c),
                        displacement_reference = force_reference(c),
                    ),
                )
            end
            dat(
                "TableS1_Systems",
                (
                    system = c.name,
                    material = c.material,
                    role = c.role,
                    class = c.group,
                    geometry = c.kind,
                    c_A = get(HCP_C, c.material, NaN),
                    displaced_site = c.role=="force" ? length(E) : 0,
                    shift_x_A = c.role=="force" ? DISPLACEMENT_A : 0.0,
                    reference = c.role=="force" ? force_reference(c) :
                                c.role=="size" ? size_reference(c) : c.material,
                    atoms = length(E),
                    a_A = c.a,
                    Ecut_Ha = c.cutoff,
                    k1 = c.mesh[1],
                    k2 = c.mesh[2],
                    k3 = c.mesh[3],
                    cell = join(c.cell, "x"),
                    ablation = c.role=="main",
                ),
            )
            for j in 1:3
                dat(
                    "Lattice",
                    (
                        system = c.name,
                        column = j,
                        x_bohr = L[1, j],
                        y_bohr = L[2, j],
                        z_bohr = L[3, j],
                    ),
                )
            end
            for j in eachindex(E)
                dat(
                    "Sites",
                    (
                        system = c.name,
                        site = j,
                        element = E[j],
                        fx = P[j][1],
                        fy = P[j][2],
                        fz = P[j][3],
                    ),
                )
            end
        end
        for (j, label) in enumerate((
            "Initialize basis and density",
            "Update potential and recycled orbitals",
            "Estimate density response and select corrections",
            "Test readiness for refinement",
            "Restore block widths and refine local band clusters",
            "Evaluate free energy and forces",
        ))
            dat(
                "Fig1_Workflow",
                (
                    node = j,
                    operation = label,
                    next = j==6 ? 0 : j+1,
                    repeat_to = j in (4, 5) ? 2 : 0,
                ),
            )
        end
    end

    function stateinfo(u, m)
        r=u.r
        b=r.basis
        nat=isnative(m)
        dv=nat ? 0 : u.q.hits
        ok=nat || (u.a.ok && u.a.ratio<=1+1e-7 && u.q.outside[end]==0 && u.q.restored[end])
        (;
            converged = r.converged,
            solver_ok = ok,
            nk = length(b.kpoints),
            iterations = r.n_iter,
            H = r.n_matvec,
            dV = dv,
            H_plus_dV = r.n_matvec+dv,
            projected = nat ? 0 : u.q.low,
            fallbacks = nat ? 0 : u.a.fallbacks,
            energy_Ha = r.energies.total,
            final_residual = last(r.history_Δρ),
            rho_sha256 = bytes2hex(sha256(reinterpret(UInt8, vec(r.ρ)))),
            force_sha256 = bytes2hex(
                sha256(reinterpret(UInt8, vec(reduce(vcat, collect.(u.f))))),
            ),
        )
    end
    function error_metrics(u, ref)
        b=u.r.basis
        dE=abs(u.r.energies.total-ref.r.energies.total)*1000HARTREE/length(b.model.atoms)
        dF=maximum(norm.(u.f-ref.f))*HARTREE/BOHR
        dr=norm(u.r.ρ-ref.r.ρ)*sqrt(b.dvol)
        (;
            max_force_eV_A = maximum(norm.(u.f))*HARTREE/BOHR,
            dE_meV_atom = dE,
            dF_eV_A = dF,
            drho = dr,
            agreement = dE<=0.1 && dF<=0.001 && dr<=5TOL,
        )
    end
    function traces(c, m, u)
        b=u.r.basis
        key=(system = c.name, method = m)
        for (k, kp) in enumerate(b.kpoints)
            x=kp.coordinate
            dat(
                "Kpoints",
                (;
                    key...,
                    k,
                    k1 = x[1],
                    k2 = x[2],
                    k3 = x[3],
                    weight = b.kweights[k],
                    pw = size(u.r.ψ[k], 1),
                    bands = size(u.r.ψ[k], 2),
                ),
            )
        end
        for (step, residual) in enumerate(u.r.history_Δρ)
            dat("FigS2_Convergence", (; key..., step, residual))
        end
        isnative(m) && return
        @assert sum(u.a.mv)==u.r.n_matvec &&
                sum(u.q.deltas)==u.q.hits &&
                sum(u.q.projections)==u.q.low
        @assert length(u.s.plan.history)==length(u.a.mv)
        for (j, z) in enumerate(u.s.plan.history)
            @assert z[11]==u.a.mv[j] && z[12]==u.q.deltas[j]
            step,
            k,
            full,
            requested,
            width,
            groups,
            compressed,
            drops,
            rejected=Int.(z[1:9])
            stage=step==1 ? "initial" :
                  step==u.r.n_iter ? "final" : full==1 ? "restore" : "middle"
            dat(
                "Fig1_BandBlocks",
                (;
                    key...,
                    step,
                    k,
                    stage,
                    full,
                    requested,
                    width,
                    available = u.q.widths[j],
                    groups,
                    compressed,
                    drops,
                    rejected,
                    H = u.a.mv[j],
                    dV = u.q.deltas[j],
                    projected = u.q.projections[j],
                ),
            )
        end
        for event in u.a.recoveries
            dat("BlockRecovery", (; key..., event...))
        end
        pl=u.s.plan
        dat(
            "Mechanisms",
            (;
                key...,
                pl.grouped,
                pl.compressed,
                pl.edge_probes,
                pl.edge_promotions,
                pl.terminal_tol,
                pl.response_skips,
                pl.response_vetoes,
                pl.response_mix,
                pl.drops,
                pl.safety,
                pl.ntrial,
                pl.naccept,
                u.a.fallbacks,
                pl.tangent_trials,
                pl.tangent_updates,
                pl.tangent_reductions,
                pl.tangent_directions_skipped,
                schur_updates = pl.feedback.corrected,
                response_rejections = pl.feedback.rejected,
                predictor_anchors = pl.feedback.anchors,
                feedback_windows = pl.feedback.windows,
                feedback_setbacks = pl.feedback.setbacks,
                following_restore_columns = pl.feedback.recovery_columns,
                forecast_trials = pl.forecast.evaluated,
                forecast_vetoes = pl.forecast.vetoes,
                ritz_reuse = pl.forecast.locked,
                projector_updates = pl.forecast.projected,
                max_response_dmu_Ha = pl.forecast.max_shift,
            ),
        )
    end

    function timedrun(c, m, phase, rep, pos, snapshots)
        GC.gc()
        key=(system = c.name, phase, rep, position = pos, method = m)
        ts=time_ns()
        try
            stats=@timed solve(c, m)
            u=stats.value
            s=stateinfo(u, m)
            row=(;
                key...,
                total_s = stats.time,
                u.setup,
                u.scf,
                u.forces_s,
                gc_s = stats.gctime,
                allocated_bytes = stats.bytes,
                s...,
            )
            if phase!="warmup"
                snapshots[(phase, m, rep)]=(rho = copy(u.r.ρ), forces = copy(u.f))
            end
            dat("Trials", row)
            stamp(
                c.name,
                " ",
                phase,
                " ",
                rep,
                ".",
                pos,
                " ",
                m,
                " ",
                round(stats.time; digits = 5),
                " s  SCF=",
                s.iterations,
                " H=",
                s.H,
                " dV=",
                s.dV,
                " residual=",
                s.final_residual,
            )
            row
        catch e
            dat("FailedTrials", (; key..., elapsed_s = elapsed(ts)))
            problem(c, m, phase, e, catch_backtrace())
            nothing
        end
    end

    function repeatability(c, m, u, rows, metrics, snapshots)
        dE=dF=drho=dres=0.0
        bitwise=work=numerical=!isempty(rows)
        natoms=length(u.f)
        scale=sqrt(u.r.basis.dvol)
        for r in rows
            saved=pop!(snapshots, (r.phase, m, r.rep))
            dE=max(dE, abs(metrics.energy_Ha-r.energy_Ha)*1000HARTREE/natoms)
            dF=max(dF, maximum(norm.(u.f-saved.forces))*HARTREE/BOHR)
            drho=max(drho, norm(u.r.ρ-saved.rho)*scale)
            dres=max(dres, abs(metrics.final_residual-r.final_residual))
            bitwise &=
                r.rho_sha256==metrics.rho_sha256 &&
                r.force_sha256==metrics.force_sha256 &&
                isequal(r.energy_Ha, metrics.energy_Ha) &&
                isequal(r.final_residual, metrics.final_residual)
            work &=
                r.iterations==metrics.iterations &&
                r.nk==metrics.nk &&
                r.H==metrics.H &&
                r.dV==metrics.dV &&
                r.projected==metrics.projected &&
                r.fallbacks==metrics.fallbacks
            numerical &= r.converged && r.solver_ok && r.final_residual<=TOL
        end
        numerical &=
            metrics.converged &&
            metrics.solver_ok &&
            metrics.final_residual<=TOL &&
            dE<=0.1 &&
            dF<=0.001 &&
            drho<=5TOL
        (;
            numerical_repeatable = numerical,
            bitwise_observables = bitwise,
            identical_work = work,
            max_repeat_dE_meV_atom = dE,
            max_repeat_dF_eV_A = dF,
            max_repeat_drho = drho,
            max_repeat_dres = dres,
        )
    end

    function reference_calculation(c)
        t=time_ns()
        b=make_basis(c)
        a=DFTK.AdaptiveBands(b.model)
        n=a.n_bands_converge+4
        bands=DFTK.AdaptiveBands(
            b.model;
            occupation_threshold = 1e-9,
            n_bands_converge = n,
            n_bands_compute = max(n+4, a.n_bands_compute),
        )
        r=self_consistent_field(
            b;
            seed = SEED+UInt64(1),
            callback = identity,
            tol = REFERENCE_TOL,
            maxiter = 100,
            nbandsalg = bands,
            diagtolalg = DFTK.AdaptiveDiagtol(; ratio_ρdiff = 0.04),
        )
        f=DFTK.compute_forces_cart(r)
        residual=last(r.history_Δρ)
        tail=maximum(last, r.occupation)
        ok=r.converged &&
           residual<=REFERENCE_TOL &&
           tail<bands.occupation_threshold &&
           all(isfinite, r.ρ) &&
           isfinite(r.energies.total) &&
           all(x->all(isfinite, x), f)
        dat(
            "ReferenceSCF",
            (;
                system = c.name,
                converged = r.converged,
                valid = ok,
                tolerance = REFERENCE_TOL,
                threshold = bands.occupation_threshold,
                tail,
                steps = r.n_iter,
                residual,
                energy_Ha = r.energies.total,
                time_s = elapsed(t),
            ),
        )
        (; r, f, ok)
    end

    function verify(c, m, ref, standard, rows, snapshots)
        u, input=replay(c, m)
        metrics=stateinfo(u, m)
        delta=error_metrics(u, isnothing(ref) ? u : ref)
        a, blocks=audit_density(u.r, input, c.role=="main")
        key=(system = c.name, method = m)
        for block in blocks
            dat("AuditBlocks", (; key..., block...))
        end
        traces(c, m, u)
        if c.role=="force"
            scale=HARTREE/BOHR
            v=isnothing(ref) ? u : ref
            for j in eachindex(u.f)
                F=u.f[j]*scale
                D=(u.f[j]-v.f[j])*scale
                dat(
                    "ForceComponents",
                    (;
                        key...,
                        site = j,
                        displaced = j==length(u.f),
                        Fx_eV_A = F[1],
                        Fy_eV_A = F[2],
                        Fz_eV_A = F[3],
                        dFx_eV_A = D[1],
                        dFy_eV_A = D[2],
                        dFz_eV_A = D[3],
                        error_eV_A = norm(D),
                    ),
                )
            end
        end
        repeatable=!isempty(rows) && all(
            r->all(f->getproperty(r, f)==getproperty(metrics, f), keys(metrics)),
            rows,
        )
        comparisons=repeatability(c, m, u, rows, metrics, snapshots)
        exact=standard===nothing ? nothing : error_metrics(u, standard)
        reference_ok=standard!==nothing && standard.ok && exact.agreement
        dat(
            "ReferenceErrors",
            (;
                key...,
                reference_ok,
                dE_meV_atom = exact===nothing ? missing : exact.dE_meV_atom,
                dF_eV_A = exact===nothing ? missing : exact.dF_eV_A,
                drho = exact===nothing ? missing : exact.drho,
            ),
        )
        valid=metrics.solver_ok &&
              a.pass &&
              delta.agreement &&
              repeatable &&
              comparisons.numerical_repeatable &&
              reference_ok
        d=(;
            key...,
            valid,
            repeatable,
            reference_ok,
            metrics...,
            delta...,
            a...,
            comparisons...,
        )
        dat("Repeatability", (; key..., trials = length(rows), repeatable, comparisons...))
        dat("TableS2_Accuracy", d)
        stamp(
            "Audit ",
            c.name,
            " ",
            m,
            " valid=",
            valid,
            " independent=",
            a.true_residual,
            " threshold crossings=",
            a.missing_states,
            " dE=",
            delta.dE_meV_atom,
            " dF=",
            delta.dF_eV_A,
            " drho=",
            delta.drho,
        )
        u, d
    end

    function design(c)
        if c.role=="main"
            return (("primary", (:DFTK, :FermiSplit), 8), ("ablation", VARIANTS, 8))
        end
        (("primary", (:DFTK, :FermiSplit), 4),)
    end
    function benchmark(c, index)
        phases=design(c)
        methods=unique([m for (_, arms, _) in phases for m in arms])
        stamp("Start ", c.name)
        rows=NamedTuple[]
        checks=Dict{Symbol, NamedTuple}()
        snapshots=Dict{Tuple{String, Symbol, Int}, NamedTuple}()
        for m in methods
            timedrun(c, m, "warmup", 0, 0, snapshots)
        end
        for (phase, arms, n) in phases
            for rep in 1:n
                if length(arms)==4
                    orders=((1, 2, 4, 3), (2, 3, 1, 4), (3, 4, 2, 1), (4, 1, 3, 2))
                    seq=[arms[j] for j in orders[mod1(index+rep-1, 4)]]
                else
                    seq=circshift(collect(arms), index+rep-2)
                end
                for (i, m) in enumerate(seq)
                    r=timedrun(c, m, phase, rep, i, snapshots)
                    isnothing(r) || push!(rows, r)
                end
            end
        end
        GC.gc()
        standard=try
            reference_calculation(c)
        catch e
            problem(c, :DFTKReference, "reference", e, catch_backtrace())
            nothing
        end
        ref=nothing
        for m in methods
            GC.gc()
            try
                m!=:DFTK && isnothing(ref) && error("No default reference")
                u, d=verify(c, m, ref, standard, filter(r->r.method==m, rows), snapshots)
                checks[m]=d
                m==:DFTK && (ref=u)
            catch e
                problem(c, m, "audit", e, catch_backtrace())
            end
        end
        rows, checks, phases
    end
    function summarize_case(c, rows, checks, phases, aggregate)
        key=(system = c.name, material = c.material, role = c.role, class = c.group)
        for (phase, arms, n) in phases
            times=Dict{Symbol, Vector{Float64}}()
            for m in arms
                rr=filter(r->r.phase==phase && r.method==m, rows)
                complete=length(rr)==n
                valid=complete && haskey(checks, m) && checks[m].valid
                dat(
                    "Coverage",
                    (;
                        key...,
                        phase,
                        method = m,
                        n_expected = n,
                        n_timed = length(rr),
                        complete,
                        valid,
                    ),
                )
                complete || continue
                t=Float64[r.total_s for r in rr]
                times[m]=t
                q=quantile(t, [0.25, 0.5, 0.75])
                med(f)=median([getproperty(r, f) for r in rr])
                dat(
                    "Timing",
                    (;
                        key...,
                        phase,
                        method = m,
                        valid,
                        n,
                        q25_s = q[1],
                        median_s = q[2],
                        q75_s = q[3],
                        setup_s = med(:setup),
                        scf_s = med(:scf),
                        forces_s = med(:forces_s),
                        gc_s = med(:gc_s),
                        allocated_bytes = med(:allocated_bytes),
                    ),
                )
                if phase=="primary" && c.role=="main"
                    dat(
                        "Fig2_Work",
                        (;
                            key...,
                            method = m,
                            valid,
                            nk = med(:nk),
                            iterations = med(:iterations),
                            H = med(:H),
                            dV = med(:dV),
                            H_plus_dV = med(:H_plus_dV),
                            projected = med(:projected),
                            fallbacks = med(:fallbacks),
                            scf_s = med(:scf),
                            total_s = q[2],
                        ),
                    )
                end
                if phase=="ablation" && haskey(times, :SharedSolver)
                    base=median(times[:SharedSolver])
                    dat(
                        "Fig3_Ablation",
                        (;
                            key...,
                            method = m,
                            valid,
                            baseline_valid = haskey(checks, :SharedSolver) &&
                                             checks[:SharedSolver].valid,
                            n,
                            q25_s = q[1],
                            median_s = q[2],
                            q75_s = q[3],
                            relative_time = q[2]/base,
                            saving_pct = 100(1-q[2]/base),
                            iterations = med(:iterations),
                            H = med(:H),
                            dV = med(:dV),
                            projected = med(:projected),
                        ),
                    )
                end
            end
            if phase=="ablation" && all(haskey(times, m) for m in VARIANTS)
                t0, ta, tb, tab=[median(times[m]) for m in VARIANTS]
                dat(
                    "Fig3_Contributions",
                    (;
                        key...,
                        valid = all(haskey(checks, m) && checks[m].valid for m in VARIANTS),
                        A_alone_s = t0-ta,
                        B_alone_s = t0-tb,
                        A_given_B_s = tb-tab,
                        B_given_A_s = ta-tab,
                        joint_s = t0-tab,
                        interaction_s = ta+tb-t0-tab,
                        joint_pct = 100(1-tab/t0),
                        band_given_response_pct = 100(1-tab/tb),
                        response_given_band_pct = 100(1-tab/ta),
                    ),
                )
            end
            for m in arms
                m==:FermiSplit && continue
                haskey(times, m) && haskey(times, :FermiSplit) || continue
                a=times[m]
                f=times[:FermiSplit]
                x=median(a)
                y=median(f)
                v0=haskey(checks, m) && checks[m].valid
                vf=haskey(checks, :FermiSplit) && checks[:FermiSplit].valid
                valid=v0 && vf
                rt=median(a ./ f)
                r=(;
                    key...,
                    phase,
                    baseline = m,
                    n,
                    baseline_valid = v0,
                    fs_valid = vf,
                    valid,
                    base_q25_s = quantile(a, 0.25),
                    base_s = x,
                    base_q75_s = quantile(a, 0.75),
                    fs_q25_s = quantile(f, 0.25),
                    fs_s = y,
                    fs_q75_s = quantile(f, 0.75),
                    speedup = x/y,
                    saving_pct = 100(1-y/x),
                    median_paired_speedup = rt,
                )
                push!(aggregate, (; r..., a, f))
                if phase=="primary"
                    if c.role=="main"
                        dat("Fig2_Speedup", r)
                    end
                    if c.role!="force"
                        for axis in ("mesh", "cutoff", "size")
                            reference=axis=="size" ? size_reference(c) : c.material
                            (c.role==axis || c.name==reference) || continue
                            level=axis=="mesh" ? c.mesh[1] :
                                  axis=="cutoff" ? c.cutoff : prod(c.cell)
                            dat(
                                "FigS1_Sensitivity",
                                (;
                                    r...,
                                    axis,
                                    level,
                                    reference,
                                    is_reference = c.name==reference,
                                    kgrid = join(c.mesh, "x"),
                                    Ecut_Ha = c.cutoff,
                                    replication = join(c.cell, "x"),
                                    atoms = length(geometry(c)[2]),
                                ),
                            )
                        end
                    end
                    if haskey(checks, :FermiSplit) && haskey(checks, m)
                        p=checks[m]
                        z=checks[:FermiSplit]
                        pair=(;
                            key...,
                            valid,
                            baseline_valid = v0,
                            fs_valid = vf,
                            z.dE_meV_atom,
                            z.dF_eV_A,
                            z.drho,
                            base_max_force_eV_A = p.max_force_eV_A,
                            fs_max_force_eV_A = z.max_force_eV_A,
                            base_residual = p.reported,
                            fs_residual = z.reported,
                            base_independent = p.true_residual,
                            fs_independent = z.true_residual,
                            base_crossings = p.missing_states,
                            fs_crossings = z.missing_states,
                            base_occupied_H = p.occupied_H_Ha,
                            fs_occupied_H = z.occupied_H_Ha,
                        )
                        dat("PairedPrecision", pair)
                        if c.role=="force"
                            dat(
                                "TableS3_Displacements",
                                (;
                                    pair...,
                                    reference = force_reference(c),
                                    site = length(geometry(c)[2]),
                                    shift_x_A = DISPLACEMENT_A,
                                    base_s = x,
                                    fs_s = y,
                                    speedup = x/y,
                                    base_steps = p.iterations,
                                    fs_steps = z.iterations,
                                ),
                            )
                        end
                        c.role=="main" && dat(
                            "Table1_Results",
                            (;
                                pair...,
                                base_s = x,
                                fs_s = y,
                                speedup = x/y,
                                base_steps = p.iterations,
                                fs_steps = z.iterations,
                            ),
                        )
                    end
                else
                    dat("AblationPairs", r)
                end
            end
        end
    end
    function pooled(rows)
        x=sum(r->r.base_s, rows)
        y=sum(r->r.fs_s, rows)
        (;
            n = length(rows),
            wins = count(r->r.speedup>1, rows),
            base_s = x,
            fs_s = y,
            speedup = x/y,
            saving_pct = 100(1-y/x),
            geometric_speedup = exp(mean(log(r.speedup) for r in rows)),
            minimum_speedup = minimum(r->r.speedup, rows),
        )
    end
    function interval(rows)
        rng=MersenneTwister(SEED)
        samples=zeros(2000)
        for i in eachindex(samples)
            x=y=0.0
            for r in rows
                ids=rand(rng, 1:r.n, r.n)
                x+=median(r.a[ids])
                y+=median(r.f[ids])
            end
            samples[i]=x/y
        end
        quantile(samples, [0.025, 0.975])
    end
    function report(aggregate, specs)
        mainset=filter(c->c.role=="main", specs)
        for (phase, arms) in (("primary", (:DFTK,)), ("ablation", VARIANTS[1:(end - 1)]))
            for m in arms
                planned=mainset
                rows=filter(r->r.phase==phase && r.baseline==m && r.role=="main", aggregate)
                for group in ("all", GROUPS...)
                    matchgroup(r)=group=="all" || (r isa Crystal ? r.group : r.class)==group
                    nplanned=count(matchgroup, planned)
                    nplanned==0 && continue
                    rr=filter(matchgroup, rows)
                    for scope in ("all_timed", "verified")
                        ss=scope=="verified" ? filter(r->r.valid, rr) : rr
                        key=(;
                            phase,
                            baseline = m,
                            group,
                            scope,
                            nplanned,
                            ntimed = length(rr),
                            nverified = count(r->r.valid, rr),
                        )
                        isempty(ss) && continue
                        p=pooled(ss)
                        lo, hi=interval(ss)
                        tab=phase=="primary" ? "Performance" : "AblationSummary"
                        dat(tab, (; key..., p..., bootstrap_lo = lo, bootstrap_hi = hi))
                        group=="all" || continue
                        stamp(
                            phase,
                            " ",
                            m,
                            " ",
                            scope,
                            " N=",
                            p.n,
                            "/",
                            nplanned,
                            " speedup=",
                            round(p.speedup; digits = 3),
                            " saving %=",
                            round(p.saving_pct; digits = 2),
                        )
                        length(ss)>1 || continue
                        for r in ss
                            others=filter(t->t.system!=r.system, ss)
                            dat(
                                "LeaveOneOut",
                                (; key..., omitted = r.system, pooled(others)...),
                            )
                        end
                    end
                end
            end
        end
    end
    function coverage_report(agg, specs)
        for role in ("main", "mesh", "cutoff", "size", "force", "all")
            for group in ("all", GROUPS...)
                planned=filter(
                    c->(role=="all" || role==c.role) && (group=="all" || group==c.group),
                    specs,
                )
                names=Set(c.name for c in planned)
                timed=filter(r->r.phase=="primary" && r.system in names, agg)
                rows=filter(r->r.valid, timed)
                dat(
                    "ExperimentCoverage",
                    (;
                        role,
                        group,
                        planned = length(planned),
                        timed = length(timed),
                        verified = length(rows),
                        wins = count(r->r.speedup>1, rows),
                    ),
                )
                isempty(rows) && continue
                dat(
                    "ExperimentPerformance",
                    (;
                        role,
                        group,
                        planned = length(planned),
                        timed = length(timed),
                        pooled(rows)...,
                        median_speedup = median([r.speedup for r in rows]),
                    ),
                )
            end
        end
        for group in ("all", GROUPS...)
            material_set=filter(
                c->c.role=="main" && (group=="all" || group==c.group),
                specs,
            )
            for (axis, levels) in (
                ("mesh", ("low", "middle", "high")),
                ("cutoff", ("base", "plus5", "plus10")),
                ("size", ("1x1x1", "2x1x1", "2x2x1")),
            )
                levels_data=[NamedTuple[] for _ in levels]
                for c in material_set
                    anchor=axis=="size" ? size_reference(c) : c.name
                    sub=filter(
                        d->d.material==c.name && (d.role==axis || d.name==anchor),
                        specs,
                    )
                    @assert length(sub)==3
                    sort!(
                        sub;
                        by = d->axis=="mesh" ? d.mesh[1] :
                                axis=="size" ? prod(d.cell) : d.cutoff,
                    )
                    rr=map(sub) do d
                        findfirst(r->r.phase=="primary" && r.system==d.name && r.valid, agg)
                    end
                    any(isnothing, rr) && continue
                    for i in 1:3
                        push!(levels_data[i], agg[rr[i]])
                    end
                end
                for i in 1:3
                    rows=levels_data[i]
                    isempty(rows) && continue
                    dat(
                        "SensitivitySummary",
                        (;
                            group,
                            axis,
                            level = levels[i],
                            planned = length(material_set),
                            pooled(rows)...,
                        ),
                    )
                end
            end
        end
    end

    function paired_audit(c, d, rows, phases)
        primary=first(phases)
        expected=primary[3]
        recorded=all(
            m->count(r->r.method==m && r.phase=="primary", rows)==expected,
            primary[2],
        )
        base=get(d, :DFTK, nothing)
        fs=get(d, :FermiSplit, nothing)
        available=base!==nothing && fs!==nothing
        strict=available && recorded && base.valid && fs.valid
        tag=String[]
        recorded || push!(tag, "incomplete")
        for (prefix, w) in (("DFTK", base), ("FS", fs))
            if isnothing(w)
                push!(tag, prefix*"_no_audit")
                continue
            end
            w.converged && w.solver_ok || push!(tag, prefix*"_solver")
            w.true_residual<=TOL || push!(tag, prefix*"_density")
            w.missing_states==0 || push!(tag, prefix*"_occupations")
            if !w.pass && w.true_residual<=TOL && w.missing_states==0
                push!(tag, prefix*"_independent")
            end
            w.agreement || push!(tag, prefix*"_agreement")
            w.repeatable || push!(tag, prefix*"_replay")
            w.numerical_repeatable || push!(tag, prefix*"_numerical")
            w.reference_ok || push!(tag, prefix*"_reference")
        end
        r=(;
            system = c.name,
            material = c.material,
            role = c.role,
            available,
            recorded,
            native_independent = base!==nothing && base.pass,
            fs_independent = fs!==nothing && fs.pass,
            native_repeatable = base!==nothing && base.repeatable,
            fs_repeatable = fs!==nothing && fs.repeatable,
            fs_missing = isnothing(fs) ? missing : fs.missing_states,
            agreement = available && fs.agreement,
            numerical_replay = available &&
                               base.numerical_repeatable &&
                               fs.numerical_repeatable,
            fs_reference = available && fs.reference_ok,
            native_reference = available && base.reference_ok,
            strict,
            reasons = isempty(tag) ? "ok" : join(tag, ","),
        )
        dat("Verification", r)
        r
    end

    function verification_summary(checks, specs)
        for group in ("all", "main", "mesh", "cutoff", "size", "force")
            include_case(r)=group=="all" || r.role==group
            sub=filter(include_case, checks)
            dat(
                "VerificationSummary",
                (;
                    group,
                    planned = count(include_case, specs),
                    completed = count(r->r.recorded && r.available, sub),
                    native_independent = count(r->r.native_independent, sub),
                    fs_independent = count(r->r.fs_independent, sub),
                    native_repeatable = count(r->r.native_repeatable, sub),
                    fs_repeatable = count(r->r.fs_repeatable, sub),
                    fs_missing = sum(skipmissing([r.fs_missing for r in sub]); init = 0),
                    agreement = count(r->r.agreement, sub),
                    numerical_replay = count(r->r.numerical_replay, sub),
                    strict = count(r->r.strict, sub),
                ),
            )
        end
    end

    function main()
        specs=cases()
        inputs(specs)
        for c in specs
            for (phase, arms, n) in design(c), method in arms
                dat("Schedule", (system = c.name, phase, method, repeats = n))
            end
        end
        agg=NamedTuple[]
        checks=NamedTuple[]
        for (i, c) in enumerate(specs)
            ts=time_ns()
            rows, d, schedule=benchmark(c, i)
            summarize_case(c, rows, d, schedule, agg)
            push!(checks, paired_audit(c, d, rows, schedule))
            stamp("Finished ", c.name, " in ", round(elapsed(ts); digits = 2), " s")
        end
        report(agg, specs)
        coverage_report(agg, specs)
        verification_summary(checks, specs)
        pairs=filter(r->r.phase=="primary", agg)
        primary=filter(r->r.role=="main", pairs)
        ab=filter(r->r.phase=="ablation", agg)
        nmain=count(c->c.role=="main", specs)
        complete=length(pairs)==length(specs) && length(ab)==3nmain && PROBLEMS[]==0
        all_verified=complete && all(r->r.valid, agg)
        status=(;
            complete,
            all_verified,
            verdict = !complete ? "INCOMPLETE" : all_verified ? "PASS" : "REVIEW",
            fs_independent = count(x->x.fs_independent, checks),
            native_independent = count(x->x.native_independent, checks),
            fs_missing = sum(skipmissing([x.fs_missing for x in checks]); init = 0),
            systems = length(specs),
            planned_trials = sum(n*length(ms) for c in specs for (_, ms, n) in design(c)),
            ablation_pairs = length(ab),
            verified_ablation = count(r->r.valid, ab),
            main_pairs = length(primary),
            verified_main = count(r->r.valid, primary),
            verified_all = count(r->r.valid, pairs),
            errors = PROBLEMS[],
            elapsed_s = elapsed(CLOCK0),
        )
        dat("Status", status)
        stamp(status)
        complete || error("Incomplete run. Inspect Failures.dat and Coverage.dat.")
        status.all_verified || stamp(
            "Some comparisons did not pass verification. Inspect TableS2_Accuracy.dat.",
        )
    end
    main()
end
