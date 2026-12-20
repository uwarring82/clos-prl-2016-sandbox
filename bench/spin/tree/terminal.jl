# SPDX-License-Identifier: MIT
# Optional controls after the primary sweep hits a rank ceiling.
include("stage1.jl")

function terminal(n, label, controls)
    @assert Threads.nthreads() == 1
    BLAS.set_num_threads(1)
    @assert BLAS.get_num_threads() == 1
    @assert VERSION == v"1.10.14" && pkgversion(MD) == v"1.2.1"
    @assert JSON.parsefile(joinpath(HERE,"report.json"))["pass_stage0"]
    p, input_sha256 = input_params(n)
    delta = Dict(CASES)[label]
    @assert n == 2 || (n == 3 && delta == 0.0)
    @assert length(controls) == length(unique(controls))
    baseline = "n$(n)_$(label)_primary_64_$(join(CUTS[n], "-"))_2"
    prev = replace(baseline, "_64_" => "_48_")
    function primary(id)
        f = joinpath(HERE, "runs$n", "$id.json")
        data = JSON.parsefile(f)
        @assert data["id"] == id && data["input_sha256"] == input_sha256
        return Float64.(data["z"])
    end
    raw = primary(baseline)
    gap = maximum(abs,raw-primary(prev))
    @assert gap > 0.001
    for f in ("terminal.jl","terminal.py","terminal-protocol.md",
              "runs$n/$baseline.json","runs$n/$prev.json")
        input_sha256["bench/spin/tree/$f"] = bytes2hex(sha256(read(joinpath(HERE,f))))
    end
    environment = (; julia=string(VERSION), package=string(pkgversion(MD)),
                    json=string(pkgversion(JSON)), cpu=Sys.cpu_info()[1].model,
                    machine=Sys.MACHINE, threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads(),
                    startup_s=SCRIPT_SECONDS-START_SECONDS, imports_s=LOADED_SECONDS-SCRIPT_SECONDS,
                    import_compilation_s=LOAD_COMPILE_SECONDS, startup_flags=["--pkgimages=no","-O1"])
    mkpath(joinpath(HERE,"diagnostics$n"))
    for control in controls
        @assert control in ("step", "cutoff") || (n==3 && control=="shape")
        shape = control == "shape" ? "frequency" : "primary"
        divisions = control == "step" ? 1 : 2
        cuts = control == "cutoff" ? CUTS[n].-2 : CUTS[n]
        opcheck = check_branch_operator(p,delta,shape)
        id = join(("n$n",label,shape,64,join(cuts,"-"),divisions), "_")
        out = "diagnostics$n/$id.json"
        if isfile(joinpath(HERE,out))
            prior = JSON.parsefile(joinpath(HERE,out))
            @assert prior["id"] == id && prior["input_sha256"] == input_sha256
            continue
        end
        println("Begin diagnostic ", control, " ", id, " at ", round(time()-START_SECONDS,digits=1), " seconds")
        flush(stdout)
        t0 = time_ns()
        c0 = compile_seconds()
        result = propagate_tree(p,delta,cuts,64,shape,divisions)
        seconds = (time_ns()-t0)*1e-9
        compiled = compile_seconds()-c0
        record = (; environment, input_sha256, plan_revision="5a9f6bdc8c2f",
                  id, frame="mapped", n, shape, cap=64, cutoffs=cuts, step_periods=0.1/divisions,
                  detuning_MHz=delta, mode_MHz=p.omega, drive_MHz=p.drive, eta=p.eta, nbar=p.nb,
                  bias_MHz=p.bias, x=p.x, result..., seconds, compiled_s=compiled, process_elapsed_s=time()-START_SECONDS,
                  process_compile_s=compile_seconds(), peak_process_MiB=Sys.maxrss()/2.0^20,
                  operator_test_max=opcheck, baseline, control, status="diagnostic", last_rank_change=gap)
        savejson(out, record)
        println(id, " wall ",round(seconds,digits=3),"s, compiled ",round(compiled,digits=3),
                "s, peak RSS ",round(record.peak_process_MiB,digits=1)," MiB")
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    terminal(parse(Int,ARGS[1]),ARGS[2],ARGS[3:end])
end
