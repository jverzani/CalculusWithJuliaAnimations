### A Pluto.jl notebook ###
# v0.20.28

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ ae143a57-4ab8-43a2-a4dd-1475a7caedfb
using PlutoUI, WasmMakie

# ╔═╡ 298d6ea8-9595-11f1-a09b-d3f9cf1d216f
md"""
## The fundamental theorem of calculus (part 1)

If ``f`` is continuous and ``F(x) = \int_0^x f(u) du`` then ``F'(x) = f(x)``. 

The top figure shows the graph of ``f(x)`` with the pink area representing the definite integral from ``0`` to ``x``, or ``F(x)``, as defined by the definite integral. The red area is ``F(x+h) - F(x)``. 

The graph of ``F(x)`` appears in the middle figure. As ``f(x) > 0`` this function is increasing, 

The bottom figure shows the graph of ``f(x)`` using a dotted line *and* the graph of ``(F(x+h) - F(x))/h``. As can be seen, this approximate derivative has the same graph of ``f(x)``, the differences being masked by the pixel size.
"""

# ╔═╡ 86d1e533-51a4-47fa-93bf-3087466c7a41
md"""
``c = `` $(@bind cc Slider(0.0:0.1:1.5; show_value=true, default=1.0))
"""

# ╔═╡ 3a4e52b8-d193-460a-a734-7184b270ae7e
begin
    ## Gemini's version of quadgk with no dependencies. For Float64



function quadgk(f, a::Real, b::Real;
		rtol=sqrt(eps(Float64)), atol=zero(Float64),
		maxevals::Integer=10000)

	
    function gk15(f, a, b) # fixed 15 point quadrature

        X::Vector{Float64} = [
            0.0, 0.20778495500189812, 0.40584515137739717,
	        0.58608723546769113, 0.74153118559939444, 0.86486442335976907,
            0.94910791234275852, 0.99145537112081263
	]

        WK::Vector{Float64} = [
            0.20948214108472882, 0.20443294007529889, 0.19035057806478541,
            0.16900472663926790, 0.14065325971552592, 0.10479001032225018,
            0.06309209262997855, 0.02293582241388448
	]

	 WG::Vector{Float64} = [
	     0.41795918367346939, 0.0, 0.38183005050511894,
             0.0, 0.27970539148927666, 0.0,
             0.12948496616886969, 0.0
	]


        m::Float64 = (a + b) / 2
        Δ::Float64 = (b - a) / 2

        ni::Float64 = X[1]
        wk::Float64= WK[1]
	wg::Float64= WG[1]

        dx::Float64 = Δ * ni
        fl ::Float64= f(m)
        fr::Float64 = fl

        ∫k::Float64 = fl * wk
	∫g::Float64 = fl * wg

	for i in 2:8
            ni = X[i]
            wk = WK[i]
	    wg = WG[i]

            dx = Δ * ni
            fl = f(m - dx)
            fr = f(m + dx)

            ∫k = ∫k + fl*wk + fr*wk
	    ∫g = ∫g + fl*wg + fr*wg
        end

        ∫k = ∫k * Δ
	∫g = ∫g * Δ
	return ∫k, abs(∫k - ∫g)
    end
    # main QuadGK algorithm
    T = Float64
    ∫₀, err₀ = gk15(f, T(a), T(b))

    # Store intervals as parallel arrays instead of heap/structs
    intervals_a   = [T(a)]
    intervals_b   = [T(b)]
    intervals_I   = [∫₀]
    intervals_err = [err₀]

    total_I = ∫₀
    total_err = err₀
    eval_count = 15

    while !isempty(intervals_err) &&
	total_err > max(atol, rtol * abs(total_I)) &&
	eval_count < maxevals

        # Find index of the interval with the largest error
        _, idx = findmax(intervals_err)

        # Extract the interval with max error
        a_i   = intervals_a[idx]
        b_i   = intervals_b[idx]
        I_i   = intervals_I[idx]
        err_i = intervals_err[idx]

        # Delete the processed interval in-place
        deleteat!(intervals_a, idx)
        deleteat!(intervals_b, idx)
        deleteat!(intervals_I, idx)
        deleteat!(intervals_err, idx)

        # Subdivide interval at midpoint
        mid = (a_i + b_i) / 2
        I1, err1 = gk15(f, a_i, mid)
        I2, err2 = gk15(f, mid, b_i)

        eval_count += 30

        # Update running global estimates
        total_I += (I1 + I2 - I_i)
        total_err += (err1 + err2 - err_i)

        # Append new sub-intervals
        push!(intervals_a, a_i, mid)
        push!(intervals_b, mid, b_i)
        push!(intervals_I, I1, I2)
        push!(intervals_err, err1, err2)
    end

     # won't compile if we return tuple, named tuple, vector. structure, ...
    return total_I#, total_err

end
nothing
end


# ╔═╡ 1dfcdf57-a739-4aca-9ee5-9fbda70924a2
begin
	f(x) = x^x
	F(x) = quadgk(f, 0, x)
	h::Float64 = 0.001
	dF(x, h) = quadgk(f, x, x + h)/h

	nothing
end

# ╔═╡ 9af78174-b7f9-4536-85fa-abaf6a6b382d
let
	Δ = 1.5
	c = cc
	pink::NTuple{4, Float64} = (255/255, 70/255, 162/255,0.25)
	black = :black #	(0.0, 0.0, 0.0, 0.25)
	xs  = collect(Float64, range(0.0, Δ, 200))
	xs′ = collect(Float64, range(0.0, c, 100)) 

	#xs = range(0.0, Δ, 200)
	#xs′ = range(0.0, 1.0, 100)
	
	fig = Figure(size=(700, 600))
	ax1 = Axis(fig[1,1]; title="f(x)")
	ax2 = Axis(fig[2,1]; title = "F(x) = pink area")
	ax3 = Axis(fig[3,1]; title = "(F(x+h) - F(x))/h ≈ (red area)/h = F'(x)) and f(x)")

	
	xlims!(ax1, 0.0, Δ)
	ylims!(ax1, 0.0, f(Δ))
	
	xlims!(ax2, 0.0, Δ)
	ylims!(ax2, 0.0, F(Δ))
	
	xlims!(ax3, 0.0, Δ)
	ylims!(ax3, 0.0, f(Δ))
	
	
	# fig 1
	ys = Float64[f(x) for x in xs]
	lines!(ax1, xs, ys; color=:black, linewidth=2)

	
	xs′′ = map(identity, xs′)
	pushfirst!(xs′′, 0.0)
	push!(xs′′, c)             # this is just vcat(0.0, xs′, c) but working!

	ys′′ = map(f, xs′)
	pushfirst!(ys′′, 0.0)
	push!(ys′′, 0.0)	
	poly!(ax1, xs′′, ys′′; color=pink, strokecolor=:black)
	

	
	hh::Float64 = 0.05
	xs′′′ = Float64[c, c, c+hh, c+hh]
	ys′′′ = Float64[0.0, f(c), f(c + hh), 0.0]
	poly!(ax1, xs′′′,  ys′′′; color=:red, strokecolor=:black)
	
	
	# fig 2
	
	lines!(ax2, xs′, F; color=(255/255, 70/255, 162/255,1.0), linewidth=5)
	
	

	# fig 3
	lines!(ax3, xs, f; color=:gray, linestyle=:dot)
	ys′′′′ = Float64[dF(x, h) for x in xs′]
	lines!(ax3, xs′, ys′′′′; color=:red, linewidth=5)

	fig

end
	

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
PlutoUI = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
WasmMakie = "782397d3-b2e0-4093-86f4-3070b4a5c6bd"

[compat]
PlutoUI = "~0.7.83"
WasmMakie = "~0.1.3"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.12.0"
manifest_format = "2.0"
project_hash = "ed96a65ac2ea39ef97240be43398759a5bb5caed"

[[deps.AbstractPlutoDingetjes]]
git-tree-sha1 = "6c3913f4e9bdf6ba3c08041a446fb1332716cbc2"
uuid = "6e696c72-6542-2067-7265-42206c756150"
version = "1.4.0"

[[deps.ArgTools]]
uuid = "0dad84c5-d112-42e6-8d28-ef12dabb789f"
version = "1.1.2"

[[deps.Artifacts]]
uuid = "56f22d72-fd6d-98f1-02f0-08ddc0907c33"
version = "1.11.0"

[[deps.Base64]]
uuid = "2a0f44e3-6c83-55bd-87e4-b1978d98bd5f"
version = "1.11.0"

[[deps.ColorTypes]]
deps = ["FixedPointNumbers", "Random"]
git-tree-sha1 = "67e11ee83a43eb71ddc950302c53bf33f0690dfe"
uuid = "3da002f7-5984-5a60-b8a6-cbb66c0b333f"
version = "0.12.1"
weakdeps = ["StyledStrings"]

    [deps.ColorTypes.extensions]
    StyledStringsExt = "StyledStrings"

[[deps.CompilerSupportLibraries_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "e66e0078-7015-5450-92f7-15fbd957f2ae"
version = "1.3.0+1"

[[deps.Dates]]
deps = ["Printf"]
uuid = "ade2ca70-3891-5945-98fb-dc099432e06a"
version = "1.11.0"

[[deps.Downloads]]
deps = ["ArgTools", "FileWatching", "LibCURL", "NetworkOptions"]
uuid = "f43a241f-c20a-4ad4-852c-f6b1247861c6"
version = "1.6.0"

[[deps.FileWatching]]
uuid = "7b1f6079-737a-58dc-b8bc-7a2ca5c1b5ee"
version = "1.11.0"

[[deps.FixedPointNumbers]]
deps = ["Random", "Statistics"]
git-tree-sha1 = "59af96b98217c6ef4ae0dfe065ac7c20831d1a84"
uuid = "53c48c17-4a7d-5ca2-90c5-79b7896eea93"
version = "0.8.6"

[[deps.Hyperscript]]
deps = ["Test"]
git-tree-sha1 = "179267cfa5e712760cd43dcae385d7ea90cc25a4"
uuid = "47d2ed2b-36de-50cf-bf87-49c2cf4b8b91"
version = "0.0.5"

[[deps.HypertextLiteral]]
deps = ["Tricks"]
git-tree-sha1 = "d1a86724f81bcd184a38fd284ce183ec067d71a0"
uuid = "ac1192a8-f4b3-4bfe-ba22-af5b92cd3ab2"
version = "1.0.0"

[[deps.IOCapture]]
deps = ["Logging", "Random"]
git-tree-sha1 = "0ee181ec08df7d7c911901ea38baf16f755114dc"
uuid = "b5f81e59-6552-4d32-b1f0-c071b021bf89"
version = "1.0.0"

[[deps.InteractiveUtils]]
deps = ["Markdown"]
uuid = "b77e0a4c-d291-57a0-90e8-8db25a27a240"
version = "1.11.0"

[[deps.JuliaSyntaxHighlighting]]
deps = ["StyledStrings"]
uuid = "ac6e5ff7-fb65-4e79-a425-ec3bc9c03011"
version = "1.12.0"

[[deps.LibCURL]]
deps = ["LibCURL_jll", "MozillaCACerts_jll"]
uuid = "b27032c2-a3e7-50c8-80cd-2d36dbcbfd21"
version = "0.6.4"

[[deps.LibCURL_jll]]
deps = ["Artifacts", "LibSSH2_jll", "Libdl", "OpenSSL_jll", "Zlib_jll", "nghttp2_jll"]
uuid = "deac9b47-8bc7-5906-a0fe-35ac56dc84c0"
version = "8.11.1+1"

[[deps.LibSSH2_jll]]
deps = ["Artifacts", "Libdl", "OpenSSL_jll"]
uuid = "29816b5a-b9ab-546f-933c-edad1886dfa8"
version = "1.11.3+1"

[[deps.Libdl]]
uuid = "8f399da3-3557-5675-b5ff-fb832c97cbdb"
version = "1.11.0"

[[deps.LinearAlgebra]]
deps = ["Libdl", "OpenBLAS_jll", "libblastrampoline_jll"]
uuid = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
version = "1.12.0"

[[deps.Logging]]
uuid = "56ddb016-857b-54e1-b83d-db4d58db5568"
version = "1.11.0"

[[deps.MIMEs]]
git-tree-sha1 = "c64d943587f7187e751162b3b84445bbbd79f691"
uuid = "6c6e2e6c-3030-632d-7369-2d6c69616d65"
version = "1.1.0"

[[deps.Markdown]]
deps = ["Base64", "JuliaSyntaxHighlighting", "StyledStrings"]
uuid = "d6f4376e-aef5-505a-96c1-9c027394607a"
version = "1.11.0"

[[deps.MozillaCACerts_jll]]
uuid = "14a3606d-f60d-562e-9121-12d972cd8159"
version = "2025.5.20"

[[deps.NetworkOptions]]
uuid = "ca575930-c2e3-43a9-ace4-1e988b2c1908"
version = "1.3.0"

[[deps.OpenBLAS_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "4536629a-c528-5b80-bd46-f80d51c5b363"
version = "0.3.29+0"

[[deps.OpenSSL_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "458c3c95-2e84-50aa-8efc-19380b2a3a95"
version = "3.5.1+0"

[[deps.PlutoUI]]
deps = ["AbstractPlutoDingetjes", "Base64", "ColorTypes", "Dates", "Downloads", "FixedPointNumbers", "Hyperscript", "HypertextLiteral", "IOCapture", "InteractiveUtils", "Logging", "MIMEs", "Markdown", "Random", "Reexport", "URIs", "UUIDs"]
git-tree-sha1 = "e189d0623e7ce9c37389bac17e80aac3b0302e75"
uuid = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
version = "0.7.83"

[[deps.Printf]]
deps = ["Unicode"]
uuid = "de0858da-6303-5e67-8744-51eddeeeb8d7"
version = "1.11.0"

[[deps.Random]]
deps = ["SHA"]
uuid = "9a3f8284-a2c9-5f02-9a11-845980a1fd5c"
version = "1.11.0"

[[deps.Reexport]]
git-tree-sha1 = "45e428421666073eab6f2da5c9d310d99bb12f9b"
uuid = "189a3867-3050-52da-a836-e630ba90ab69"
version = "1.2.2"

[[deps.SHA]]
uuid = "ea8e919c-243c-51af-8825-aaa63cd721ce"
version = "0.7.0"

[[deps.Serialization]]
uuid = "9e88b42a-f829-5b0c-bbe9-9e923198166b"
version = "1.11.0"

[[deps.Statistics]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "ae3bb1eb3bba077cd276bc5cfc337cc65c3075c0"
uuid = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"
version = "1.11.1"

    [deps.Statistics.extensions]
    SparseArraysExt = ["SparseArrays"]

    [deps.Statistics.weakdeps]
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"

[[deps.StyledStrings]]
uuid = "f489334b-da3d-4c2e-b8f0-e476e12c162b"
version = "1.11.0"

[[deps.Test]]
deps = ["InteractiveUtils", "Logging", "Random", "Serialization"]
uuid = "8dfed614-e22c-5e08-85e1-65c5234f0b40"
version = "1.11.0"

[[deps.Tricks]]
git-tree-sha1 = "311349fd1c93a31f783f977a71e8b062a57d4101"
uuid = "410a4b4d-49e4-4fbc-ab6d-cb71b17b3775"
version = "0.1.13"

[[deps.URIs]]
git-tree-sha1 = "5253f44481f18cd938d4559d5e44fa82198408a6"
uuid = "5c2747f8-b7ea-4ff2-ba2e-563bfd36b1d4"
version = "1.6.3"

[[deps.UUIDs]]
deps = ["Random", "SHA"]
uuid = "cf7118a7-6976-5b1a-9a39-7adc72f591a4"
version = "1.11.0"

[[deps.Unicode]]
uuid = "4ec0a83e-493e-50e2-b9ac-8f72acf5a8f5"
version = "1.11.0"

[[deps.WasmMakie]]
deps = ["Base64"]
git-tree-sha1 = "7fe9806ba609b6aca12d7a2ecb30071efa4fc221"
uuid = "782397d3-b2e0-4093-86f4-3070b4a5c6bd"
version = "0.1.3"

[[deps.Zlib_jll]]
deps = ["Libdl"]
uuid = "83775a58-1f1d-513f-b197-d71354ab007a"
version = "1.3.1+2"

[[deps.libblastrampoline_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850b90-86db-534c-a0d3-1478176c7d93"
version = "5.13.1+1"

[[deps.nghttp2_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850ede-7688-5339-a07c-302acd2aaf8d"
version = "1.64.0+1"
"""

# ╔═╡ Cell order:
# ╟─298d6ea8-9595-11f1-a09b-d3f9cf1d216f
# ╟─ae143a57-4ab8-43a2-a4dd-1475a7caedfb
# ╟─1dfcdf57-a739-4aca-9ee5-9fbda70924a2
# ╟─86d1e533-51a4-47fa-93bf-3087466c7a41
# ╟─9af78174-b7f9-4536-85fa-abaf6a6b382d
# ╟─3a4e52b8-d193-460a-a734-7184b270ae7e
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
