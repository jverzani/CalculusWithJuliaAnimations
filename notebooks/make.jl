using Pkg
Pkg.activate("/Users/jverzani/julia/CalculusWithJuliaAnimations.jl/")
Pkg.UPDATED_REGISTRY_THIS_SESSION[] = true

using Snapshot

function (@main)(args)
    if length(args) > 0
        f = first(args)
        if isfile(f)
            println("make single file for $f")
            export_notebook(f; single_file=true)
        end
    else
        # look for differences between .jl/.html
        fs = filter(endswith("jl"), readdir())
        fs = filter(!=("make.jl"), fs)
        for f in fs
            fh = replace(f, ".jl" => ".html")
            if mtime(fh) < mtime(f)
                println("Make single file for $f")
                export_notebook(f; single_file=true)
            end
        end
    end

    0
end
