# SPDX-License-Identifier: MIT
# Stage 1, branching tree evolution. See stage1-protocol.md for the refinement rules.
include("stage0.jl")

const CUTS = Dict(2 => [13,18], 3 => [14,17,15])
const CAPS = [10, 16, 24, 32, 40, 48, 64]

function modebasis(d, nb, rank)
    q = nb/(1+nb)
    p = (1-q) .* q.^(0:d-1)
    p ./= sum(p)
    a = lower(d)
    R = zeros(ComplexF64,rank,d,d)
    order = Int[]
    k = 0
    for degree in 0:(2d-2), m in 0:degree
        n = degree-m
        max(n,m) < d || continue
        v = Matrix(transpose((a'^n)*(a^m)*Diagonal(sqrt.(p))))
        # Twice-reorthogonalized Gram-Schmidt. First row is the purification.
        for _ in 1:2, r in 1:k
            b = view(R,r,:,:)
            v .-= dot(b,v) .* b
        end
        w = norm(v)
        w > 1e-10 || continue
        k += 1
        R[k,:,:] .= v ./ w
        push!(order,degree)
        k == rank && break
    end
    @assert k == rank
    @assert isapprox(vec(sum(abs2,R[1,:,:]; dims=1)),p)
    return R, order
end

function modeop(d, omega, eta)
    b = zeros(ComplexF64,3,1,d,d)
    a = lower(d)
    b[1,1,:,:] .= eye(d)
    b[2,1,:,:] .= omega .* diagm(0:d-1)
    b[3,1,:,:] .= -im*omega*eta .* (a'-a)
    return b
end

function junction(rank, orders)
    state = zeros(ComplexF64,rank,rank,rank,1)
    labels = [(orders[1][a]+orders[2][b], a+b, a,b) for a in 1:rank for b in 1:rank]
    sort!(labels)
    for k in 1:rank
        _,_,a,b = labels[k]
        state[k,a,b,1] = 1
    end
    op = zeros(ComplexF64,3,3,3,1,1)
    op[1,1,1,1,1] = 1
    for j in 2:3
        op[j,1,j,1,1] = op[j,j,1,1,1] = 1
    end
    return state, op
end

function make_tree(p, delta, cuts, rank, shape)
    n = length(cuts)
    @assert n in (2,3)
    split = if n == 2
        @assert shape == "primary"
        [1,2]
    elseif shape == "primary"
        gorder = sortperm(abs.(p.omega .* p.eta);rev=true)
        @assert gorder == [2,3,1]
        [first(gorder),1,3]
    else
        @assert shape == "frequency"
        [1,2,3]
    end
    tree = MD.Tree()
    MD.addchildren!(tree,1,2)
    if n == 3
        MD.addchildren!(tree,3,2)
    end
    modes = n == 2 ? [2,3] : [2,4,5]
    for node in modes
        MD.addchild!(tree,node)
    end
    A = Vector{AbstractArray}(undef,length(tree))
    H = similar(A)
    A[1] = zeros(ComplexF64,1,rank,rank,2)
    A[1][1,1,1,1] = 1
    H[1] = zeros(ComplexF64,1,3,3,2,2)
    spin = ComplexF64[delta/2 p.drive/2; p.drive/2 p.bias-delta/2]
    pd = ComplexF64[0 0; 0 1]
    H[1][1,1,1,:,:] .= 2pi .* spin
    H[1][1,2,1,:,:] .= 2pi .* eye(2)
    H[1][1,1,2,:,:] .= 2pi .* eye(2)
    H[1][1,3,1,:,:] .= 2pi .* pd
    H[1][1,1,3,:,:] .= 2pi .* pd
    degrees = Vector{Int}[]
    for (node,m) in zip(modes,split)
        d = cuts[m]+1
        child = only(tree[node].children)
        A[node], order = modebasis(d,p.nb[m],rank)
        push!(degrees,order)
        H[node] = modeop(d,p.omega[m],p.eta[m])
        A[child] = eye(d)
        H[child] = reshape(eye(d),1,d,d)
    end
    if n == 3
        A[3],H[3] = junction(rank,degrees[2:3])
    end
    check_isometries(A)
    return MD.TreeNetwork(tree,A), MD.TreeNetwork(tree,H), split
end

function check_isometries(A)
    worst = 0.0
    for i in 2:length(A)
        q = reshape(A[i],size(A[i],1),:)
        worst = max(worst, maximum(abs, q*q' - eye(size(q,1))))
    end
    @assert worst < 2e-10
    return worst
end

function check_branch_operator(p,delta,shape)
    n = length(p.nb)
    d = 3
    A,H,split = make_tree(p,delta,fill(d-1,n),4,shape)
    # Compare every matrix element in a 3-level physical basis. Auxiliary actions
    # are explicit identities. Order the dense basis by the chosen tree traversal.
    function subtree(id,alpha)
        children = H.tree[id].children
        if length(children) == 1
            aux = only(children)
            @assert H[aux][1,:,:] == eye(d)
            return H[id][alpha,1,:,:]
        end
        l,r = children
        return sum(kron(H[id][alpha,i,j,:,:],subtree(l,i),subtree(r,j))
                   for i in 1:3 for j in 1:3 if !iszero(H[id][alpha,i,j,:,:]))
    end
    actual = subtree(1,1)
    target = zeros(ComplexF64,2d^n,2d^n)
    for k in 0:(d^n-1)
        occ = reverse(digits(k,base=d,pad=n))
        up = k+1
        down = up+d^n
        energy = dot(occ,p.omega[split])
        target[up,up] = energy+delta/2
        target[down,down] = energy+p.bias-delta/2
        target[down,up] = target[up,down] = p.drive/2
        for (i,m) in enumerate(split)
            occ[i] == d-1 && continue
            next = down + d^(n-i)
            target[next,down] = -im*p.omega[m]*p.eta[m]*sqrt(occ[i]+1)
            target[down,next] = conj(target[next,down])
        end
    end
    diff = maximum(abs,actual-2pi*target)
    @assert diff < 1e-12
    return diff
end

function take_spin(A)
    up = sum(abs2, view(A[1],1,:,:,1))
    down = sum(abs2, view(A[1],1,:,:,2))
    return up-down, abs(up+down-1)
end

function propagate_tree(p, delta, cuts, rank, shape, divisions)
    A,H,split = make_tree(p,delta,cuts,rank,shape)
    @assert MD.physdims(A) == MD.physdims(H)
    @assert take_spin(A)[1] == 1.0
    F = nothing
    z = [1.0]
    drift = 0.0
    dt = 0.1/(p.drive*divisions)
    nt = length(p.x)-1
    for i in 1:nt
        for _ in 1:divisions
            A,F = MD.tdvp1sweep!(dt,A,H,F)
        end
        zi,err = take_spin(A)
        push!(z,zi)
        drift = max(drift,err)
        if i == 2 || i % 30 == 0
            println("  ",i,"/",nt," outputs, RSS high ",round(Sys.maxrss()/2.0^20,digits=1)," MiB")
            flush(stdout)
        end
    end
    iso = check_isometries(A)
    @assert all(isfinite,z) && drift < 1e-7
    return (;z, steps=nt*divisions, norm2_drift=drift, max_isometry_error=iso,
            mode_order=split, bonds=[collect(size(A[i])) for i in 1:length(A)],
            initial_omitted_mass=1-prod(1 .- (p.nb ./ (1 .+ p.nb)).^(cuts.+1)))
end

function input_params(n)
    file = "bench/spin/reference/n$n.json"
    files = [PLAN,file,("bench/spin/tree/" .* ["stage1-protocol.md","Project.toml",
                            "Manifest.toml","stage1.jl","stage0.jl","launch1.py","report.json","check.py"])...]
    input_sha256 = Dict(f => bytes2hex(sha256(read(joinpath(ROOT,f)))) for f in files)
    @assert input_sha256[PLAN] == FROZEN
    ref = JSON.parsefile(joinpath(ROOT,file))
    @assert n == ref["N"]
    p = (;omega=Float64.(ref["omega_MHz"]),eta=Float64.(ref["eta"]),
         drive=ref["drive_MHz"], nb=Float64.(ref["nbar"]), bias=ref["bias_MHz"],
         x=Float64.(ref["x"]))
    @assert isapprox(p.bias, sum(p.omega.*p.eta.^2))
    @assert maximum(abs.(p.x .- collect(0:0.1:13))) < 1e-12
    return p, input_sha256
end

function stage1(n; maxcap=64)
    @assert Threads.nthreads() == 1
    BLAS.set_num_threads(1)
    @assert BLAS.get_num_threads() == 1
    @assert VERSION == v"1.10.14" && pkgversion(MD) == v"1.2.1"
    @assert JSON.parsefile(joinpath(HERE,"report.json"))["pass_stage0"]
    p, input_sha256 = input_params(n)
    environment = (; julia=string(VERSION), package=string(pkgversion(MD)),
                    json=string(pkgversion(JSON)), cpu=Sys.cpu_info()[1].model,
                    machine=Sys.MACHINE, threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads(),
                    startup_s=SCRIPT_SECONDS-START_SECONDS, imports_s=LOADED_SECONDS-SCRIPT_SECONDS,
                    import_compilation_s=LOAD_COMPILE_SECONDS, startup_flags=["--pkgimages=no","-O1"])
    cases = n==2 ? CASES : (CASES[1],)
    shapes = n==2 ? ("primary",) : ("primary","frequency")
    mx = maximum(check_branch_operator(p,delta,shape) for (_,delta) in cases for shape in shapes)
    println("N=", n, " operator checks passed, max matrix-element error ",mx)
    mkpath(joinpath(HERE,"runs$n"))
    function evaluate(label,delta,rank,cuts,divisions,shape)
        id = join(("n$n",label,shape,rank,join(cuts,"-"),divisions), "_")
        out = joinpath("runs$n",id*".json")
        if isfile(joinpath(HERE,out))
            prior = JSON.parsefile(joinpath(HERE,out))
            @assert prior["id"] == id && prior["input_sha256"] == input_sha256
            return Float64.(prior["z"])
        end
        println("Begin ", id, " at ", round(time()-START_SECONDS,digits=1), " seconds")
        flush(stdout)
        t0 = time_ns()
        c0 = compile_seconds()
        result = propagate_tree(p,delta,cuts,rank,shape,divisions)
        seconds = (time_ns()-t0)*1e-9
        compiled = compile_seconds()-c0
        record = (; environment, input_sha256, plan_revision="5a9f6bdc8c2f",
                  id, frame="mapped", n, shape, cap=rank, cutoffs=cuts, step_periods=0.1/divisions,
                  detuning_MHz=delta, mode_MHz=p.omega, drive_MHz=p.drive, eta=p.eta, nbar=p.nb,
                  bias_MHz=p.bias, x=p.x, result..., seconds, compiled_s=compiled, process_elapsed_s=time()-START_SECONDS,
                  process_compile_s=compile_seconds(), peak_process_MiB=Sys.maxrss()/2.0^20,
                  operator_test_max=mx)
        savejson(out,record)
        println(id, " wall ",round(seconds,digits=3),"s, compiled ",round(compiled,digits=3),
                "s, peak RSS ",round(record.peak_process_MiB,digits=1)," MiB")
        flush(stdout)
        return result.z
    end
    for (label,delta) in cases
        cuts = CUTS[n]
        divs = 2
        function solve(k, cs=cuts, d=divs, shape="primary")
            evaluate(label,delta,CAPS[k],cs,d,shape)
        end
        k = 1
        z = solve(k)
        while true
            while k < 3 || maximum(abs, solve(k-1)-z) > 0.001
                if k == length(CAPS) || CAPS[k+1] > maxcap
                    break
                end
                k += 1
                diff = z
                z = solve(k)
                println(label, " cap ", CAPS[k], " change ", maximum(abs,z-diff))
            end
            if k < 3 || maximum(abs,solve(k-1)-z) > 0.001
                println("Cap unresolved for ", label)
                break
            end
            ds = maximum(abs,solve(k,cuts,divs÷2)-z)
            println(label," step change ",ds)
            if ds > 0.001
                divs == 8 && break
                divs *= 2
                z = solve(k)
                continue
            end
            dc = maximum(abs,solve(k,cuts.-2)-z)
            println(label," cutoff change ",dc)
            if dc > 0.001
                cuts == CUTS[n].+4 && break
                cuts = cuts.+2
                z = solve(k)
                continue
            end
            if n==3
                alt = solve(k,cuts,divs,"frequency")
                println(label," shape change ",maximum(abs,alt-z))
            end
            println("Refinements complete ", n," ",label, " cap ", CAPS[k], " levels ",cuts," subdivisions ",divs)
            break
        end
    end
end
if abspath(PROGRAM_FILE) == @__FILE__
    stage1(parse(Int,ARGS[1]); maxcap=parse(Int,get(ENV,"TREE_MAXCAP","64")))
end
