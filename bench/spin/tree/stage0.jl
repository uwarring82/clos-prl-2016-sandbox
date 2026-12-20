# SPDX-License-Identifier: MIT
# Julia 1.10.14, one thread. Use launch.py for startup-inclusive timing.
const START_SECONDS = parse(Float64, get(ENV, "TREE_START", string(time())))
const SCRIPT_SECONDS = time()
Base.cumulative_compile_timing(true)
compile_seconds() = Float64(first(Base.cumulative_compile_time_ns())) * 1.0e-9
using LinearAlgebra, SHA, JSON
import MPSDynamics as MD
const LOADED_SECONDS = time()
const LOAD_COMPILE_SECONDS = compile_seconds()
const HERE = @__DIR__
const ROOT = normpath(joinpath(HERE, "../../.."))
const FROZEN = "494599efbd8c3a35e3d719e046c92b7ab1b538dc186ff454cedc493e69e5e3dc"
const PLAN = "notes/2026-12-19-spin-benchmark-plan.md"
const REF = "bench/spin/reference/stage0.json"
const W = 0.724
const DRIVE = 0.73
const ETA = 0.54
const NB = 0.8
const CASES = (("zero", 0.0), ("plus", 0.7), ("minus", -0.7))
const SWEEP = (("mapped", 8, 22, 2), ("mapped", 16, 22, 2),
               ("mapped", 32, 18, 2), ("mapped", 32, 22, 1),
               ("mapped", 32, 22, 2), ("lab", 32, 22, 2))
const FINE = ("mapped", 32, 22, 2)
eye(n) = Matrix{ComplexF64}(I, n, n)
lower(d) = diagm(1 => ComplexF64.(sqrt.(1:d-1)))
function displacement(d)
    a = lower(d+30)
    return exp(im*ETA*(a + a'))[1:d, 1:d]
end

# Ordered tensor indices are (parent, children..., physical output, physical input).
# The auxiliary has only an incoming edge and a local identity operator.
function hamiltonian(d, delta, frame)
    number = diagm(ComplexF64.(0:d-1))
    z = ComplexF64[1 0; 0 -1]
    sp = ComplexF64[0 1; 0 0]
    pd = ComplexF64[0 0; 0 1]
    terms = if frame == "mapped"
        a = lower(d)
        hs = (DRIVE/2)*(sp + sp') + (delta/2)*z + (W*ETA^2)*pd
        ((hs, eye(d)), (eye(2), W*number), (pd, -im*W*ETA*(a'-a)))
    elseif frame == "lab"
        D = displacement(d)
        (((delta/2)*z, eye(d)), (eye(2), W*number),
         ((DRIVE/2)*sp, D), ((DRIVE/2)*sp', D'))
    else
        error("unknown frame")
    end
    u = zeros(ComplexF64, 1, length(terms), 2, 2)
    v = zeros(ComplexF64, length(terms), 1, d, d)
    for (i,(spin,mode)) in enumerate(terms)
        u[1,i,:,:] .= 2pi .* spin
        v[i,1,:,:] .= mode
    end
    return MD.TreeNetwork(AbstractArray[u, v, reshape(eye(d),1,d,d)])
end

function check_operator(d, delta, frame)
    h = hamiltonian(d, delta, frame)
    assembled = sum(kron(h[1][1,j,:,:],h[2][j,1,:,:]) for j in axes(h[1],2))
    @assert h[3][1,:,:] == eye(d)
    target = zeros(ComplexF64,2d,2d)
    for n in 0:d-1
        target[n+1,n+1] = W*n + delta/2
        target[d+n+1,d+n+1] = W*n - delta/2
        if frame == "mapped"
            target[d+n+1,d+n+1] += W*ETA^2
            target[n+1,d+n+1] = target[d+n+1,n+1] = DRIVE/2
            if n < d-1
                target[d+n+2,d+n+1] = -im*W*ETA*sqrt(n+1)
                target[d+n+1,d+n+2] = im*W*ETA*sqrt(n+1)
            end
        end
    end
    if frame == "lab"
        D = displacement(d)
        target[1:d,d+1:2d] .= (DRIVE/2) .* D
        target[d+1:2d,1:d] .= (DRIVE/2) .* D'
    end
    diff = maximum(abs, assembled - 2pi*target)
    @assert diff < 1e-12 && ishermitian(assembled)
    return diff
end

function initial(d, cap)
    r = min(cap, d)
    q = NB/(1+NB)
    weights = (1-q) .* q.^(0:r-1)
    weights ./= sum(weights)
    root = zeros(ComplexF64, 1, 2, 2)
    root[1,1,1] = 1
    phys = zeros(ComplexF64, 2, r, d)
    aux = zeros(ComplexF64, r, d)
    for j in 1:r
        phys[1,j,j] = sqrt(weights[j])
        aux[j,j] = 1
    end
    phys[2,1,2] = 1  # second orthogonal direction has zero population
    A = MD.TreeNetwork(AbstractArray[root, phys, aux])
    @assert isapprox(reshape(phys,2,:) * reshape(phys,2,:)', eye(2))
    @assert aux * aux' == eye(r)
    p = vec(sum(abs2, phys[1,:,:]; dims=1))
    @assert isapprox(p, [weights; zeros(d-r)])
    @assert isapprox(project(A)[1], 1.0)
    return A, q^r, sum((0:d-1).*p)
end

# Recover the physical and auxiliary wavefunction explicitly for a gauge-independent norm.
function project(A)
    root, phys, aux = A[1], A[2], A[3]
    d = size(phys,3)
    components = transpose(root[1,:,:]) * reshape(phys,2,:)
    up = sum(abs2, transpose(reshape(components[1,:],:,d))*aux)
    dn = sum(abs2, transpose(reshape(components[2,:],:,d))*aux)
    return up-dn, abs(up+dn-1)
end

function propagate(xs, delta, settings)
    frame, cap, nc, divisions = settings
    psi, missing, initial_mean = initial(nc+1, cap)
    H = hamiltonian(nc+1, delta, frame)
    @assert MD.physdims(psi) == MD.physdims(H) == (2,nc+1,nc+1)
    F = nothing
    z = Vector{Float64}(undef, length(xs))
    lo = 0.0
    peak = 0.0
    steps = 0
    for (i,x) in enumerate(xs)
        @assert x >= lo
        count = ceil(Int, (x-lo)*10*divisions-1e-10)
        if count > 0
            dt = (x-lo)/(count*DRIVE)
            for _ in 1:count
                psi, F = MD.tdvp1sweep!(dt, psi, H, F)
            end
        end
        steps += count
        z[i], drift = project(psi)
        peak = max(peak,drift)
        lo = x
    end
    @assert all(isfinite,z) && peak < 1e-7
    @assert size(psi[2]) == (2,min(cap,nc+1),nc+1)
    return (;z, steps, norm2_drift=peak, bonds=[2,min(cap,nc+1)],
            initial_omitted_mass=missing, initial_mean)
end

function savejson(name, obj)
    file = joinpath(HERE,name)
    open(file * ".partial", "w") do io
        JSON.print(io,obj,1)
        println(io)
    end
    mv(file*".partial",file; force=true)
end

function main()
    @assert Threads.nthreads() == 1
    BLAS.set_num_threads(1)
    @assert BLAS.get_num_threads() == 1
    @assert VERSION == v"1.10.14" && pkgversion(MD) == v"1.2.1"
    files = [PLAN, REF, ("bench/spin/tree/" .* ["protocol.md","Project.toml",
                                               "Manifest.toml","stage0.jl","launch.py"])...]
    input_sha256 = Dict(f => bytes2hex(sha256(read(joinpath(ROOT,f)))) for f in files)
    @assert input_sha256[PLAN] == FROZEN
    ref = JSON.parsefile(joinpath(ROOT,REF))
    x = Float64.(ref["x"])
    @assert length(x) == 131 && maximum(abs.(x .- collect(0:0.1:13))) < 1e-12
    archive = Float64.(ref["archive_x"])
    measured = Float64.(ref["measured_x"])
    native = sort(unique(vcat(archive,measured)))
    checks = [check_operator(6,delta,frame) for frame in ("lab","mapped") for (_,delta) in CASES]
    @assert length(archive) == 201 && length(measured) == 99 && minimum(native) == 0
    environment = (; julia=string(VERSION), package=string(pkgversion(MD)),
                    json=string(pkgversion(JSON)), cpu=Sys.cpu_info()[1].model,
                    machine=Sys.MACHINE, threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads(),
                    startup_s=SCRIPT_SECONDS-START_SECONDS, imports_s=LOADED_SECONDS-SCRIPT_SECONDS,
                    import_compilation_s=LOAD_COMPILE_SECONDS, startup_flags=["--pkgimages=no","-O1"])
    println("Imports and operator checks passed, maximum matrix-element deviation ", maximum(checks))
    flush(stdout)
    mkpath(joinpath(HERE,"runs"))
    trace = Dict{String,Vector{Float64}}()
    function run_one(grid, label, delta, setting)
        frame, cap, nc, divisions = setting
        id = join((frame,cap,nc,divisions,label), "_")
        t0 = time_ns()
        c0 = compile_seconds()
        result = propagate(grid,delta,setting)
        seconds = (time_ns()-t0)*1e-9
        compiled = compile_seconds()-c0
        record = (; environment, input_sha256, plan_revision="5a9f6bdc8c2f",
                  id, frame, cap, cutoff=nc, max_step_periods=0.1/divisions,
                  detuning_MHz=delta, mode_MHz=W, drive_MHz=DRIVE, eta=ETA, nbar=NB,
                  x=grid, result..., seconds, compiled_s=compiled, process_elapsed_s=time()-START_SECONDS,
                  process_compile_s=compile_seconds(), peak_process_MiB=Sys.maxrss()/2.0^20,
                  operator_test_max=maximum(checks))
        savejson(joinpath("runs",id*".json"),record)
        println(id, " wall ",round(seconds,digits=3),"s, compiled ",round(compiled,digits=3),
                "s, peak RSS ",round(record.peak_process_MiB,digits=1)," MiB")
        flush(stdout)
        return result.z
    end
    for setting in SWEEP
        for (label,delta) in CASES
            z = run_one(x,label,delta,setting)
            if setting == FINE
                trace[label] = z
            end
        end
    end
    z = run_one(native,"native",0.0,FINE)
    for (name,grid) in (("archive",archive),("measured",measured))
        ids = searchsortedfirst.(Ref(native),grid)
        @assert native[ids] == grid
        trace[name] = z[ids]
    end
    savejson("trace.json",trace)
    println("Total wall since launch ", time()-START_SECONDS, "s. Julia compile total ",compile_seconds(),"s.")
end
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
