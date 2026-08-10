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

# ╔═╡ fa0e2ce2-91e5-11f1-a2ab-27b0f39aa8a2
using PlutoUI, WasmMakie

# ╔═╡ 9329f54e-176e-4308-a917-89c7208f556c
md"""
*Sketching* a graph is taught by identifying key points and from there filling in. The rational function plotted here has two vertical asymptotes a slant asymptote. Adjust the following controls to see this and more.
"""

# ╔═╡ 631dac3d-00b3-40fb-a49f-5e1914c03cbd
begin
	# <-- not used here; we precompute
	f(x) = (x-1)^2*(x+2)*(x-4)^2/ ((x+1) * (x-3) * (x^2 + 1)) + 2
	sl(x) = x - 4 # slant asymptote

	# can't take second derivatives with ForwardDiff
	#D(f::Function) = x -> ForwardDiff.derivative(f, x)
	df(x) = -2*x*(x - 4)^2*(x - 1)^2*(x + 2)/((x - 3)*(x + 1)*(x^2 + 1)^2) + (x - 4)^2*(x - 1)^2/((x - 3)*(x + 1)*(x^2 + 1)) - (x - 4)^2*(x - 1)^2*(x + 2)/((x - 3)*(x + 1)^2*(x^2 + 1)) + (x - 4)^2*(x + 2)*(2*x - 2)/((x - 3)*(x + 1)*(x^2 + 1)) - (x - 4)^2*(x - 1)^2*(x + 2)/((x - 3)^2*(x + 1)*(x^2 + 1)) + (x - 1)^2*(x + 2)*(2*x - 8)/((x - 3)*(x + 1)*(x^2 + 1))

	ddf(x) = 2*(4*x^2*(x - 4)^2*(x - 1)^2*(x + 2)/(x^2 + 1)^2 - 2*x*(x - 4)^2*(x - 1)^2/(x^2 + 1) + 2*x*(x - 4)^2*(x - 1)^2*(x + 2)/((x + 1)*(x^2 + 1)) - 4*x*(x - 4)^2*(x - 1)*(x + 2)/(x^2 + 1) + 2*x*(x - 4)^2*(x - 1)^2*(x + 2)/((x - 3)*(x^2 + 1)) - 4*x*(x - 4)*(x - 1)^2*(x + 2)/(x^2 + 1) - (x - 4)^2*(x - 1)^2*(x + 2)/(x^2 + 1) - (x - 4)^2*(x - 1)^2/(x + 1) + (x - 4)^2*(x - 1)^2*(x + 2)/(x + 1)^2 + 2*(x - 4)^2*(x - 1) - 2*(x - 4)^2*(x - 1)*(x + 2)/(x + 1) + (x - 4)^2*(x + 2) - (x - 4)^2*(x - 1)^2/(x - 3) + (x - 4)^2*(x - 1)^2*(x + 2)/((x - 3)*(x + 1)) - 2*(x - 4)^2*(x - 1)*(x + 2)/(x - 3) + (x - 4)^2*(x - 1)^2*(x + 2)/(x - 3)^2 + 2*(x - 4)*(x - 1)^2 - 2*(x - 4)*(x - 1)^2*(x + 2)/(x + 1) + 4*(x - 4)*(x - 1)*(x + 2) - 2*(x - 4)*(x - 1)^2*(x + 2)/(x - 3) + (x - 1)^2*(x + 2))/((x - 3)*(x + 1)*(x^2 + 1))

	
	g(x) = abs(f(x)) > 50 ? NaN64 : f(x)

	
	zs = [-2.182457390321092,  0.4600718558311068, 2.5791268513842422]
	vas = [-1.0, 3.0]
	cps = [1.0, 4.0]
	fcps = [2.0, 2.0]
	ips = [1.5564386910917813, 1.986497307010234]
	fips = [1.479426331009873, 0.9494142565707773]
	
	#=
	# There were issues just compiling this where Roots/ForwardDiff are loaded
	# *and* issues with using ForwardDiff to find a second derivative, so best to 
	# just preload, as we can't pass a function object anyways.
	z∞s::Vector{Float64}  = find_zeros(f, (a, b))
	zs::Vector{Float64} = filter(x -> abs(f(x)) < 1, z∞s)
	vas::Vector{Float64} = filter(x -> abs(f(x)) > 1, z∞s)

	cps::Vector{Float64}  = find_zeros(df, a, b)
	fcps = f.(cps)
	ips::Vector{Float64}  = find_zeros(ddf, a, b)
	fips = f.(ips)
	=#

	nothing
end

# ╔═╡ 74806018-c00c-4372-8f90-7072394d99ee
md"""
We plot over `[a,b] × [-M, M]`:

``a = `` $(@bind a Slider(-20:1:0; show_value=true, default=-5))  
``b = `` $(@bind b Slider(0:1:20; show_value=true, default=5))

``M = `` $(@bind M Slider(5:5:100; show_value=true, default=20))
"""



# ╔═╡ 0d1a35f1-92bc-4676-b8d5-8b351e5eee5f
md"""
show zero line $(@bind x_axis Switch(false))

show y-axis $(@bind y_axis Switch(false))
"""

# ╔═╡ 3e270859-dbf7-49b9-afa4-07c2740773e9
md"""
show slant asymptote $(@bind slanta Switch(false))

show vertical asymptotes $(@bind verticala Switch(false))
"""

# ╔═╡ 46c9815a-2719-4480-9ab3-29aa879efcdf
md"""
show x-intercept(s) $(@bind x_intercept Switch(false))

show y-intercept $(@bind y_intercept Switch(false))
"""


# ╔═╡ cc9e65e5-3ccc-4bce-9b64-7dce0a353b0f




# ╔═╡ f919cb04-eb16-4f20-9882-3a53e8119237

md"""
show critical points $(@bind critical_points Switch(false))

show inflection points $(@bind inflection_points Switch(false))
"""



# ╔═╡ 8feb9341-9c9f-40bf-b87e-6a4014ce947d


# ╔═╡ 5513deeb-85c8-4bc7-929d-45902028ae27
md"""
show trace of graph: $(@bind show_graph Switch(false))
"""

# ╔═╡ b2d935bd-4023-4eb8-8827-de5fc9bde155
let
	
	
	fig = Figure(size=(600, 400))
	ax = Axis(fig[1,1]; title="Plot of rational function f(x)")
	ylims!(ax, -M, M)
	xlims!(ax, a, b)
	
	cblack = (0/255, 0/255, 0/255, 0.75)

	ts = range(a, b, 2501)

	show_graph && lines!(ax, ts, g; linewidth=2, color=:black)
	
	#--
	x_intercept && scatter!(ax, zs, zero.(zs); 
							markersize=10, color=:green)
	y_intercept && scatter!(ax, Float64[0.0], Float64[f(0.0)]; 
							markersize=10, color=:green)

	slanta && lines!(ax, [-20, 20], sl; color=cblack, linestyle=:dot)
	verticala && vlines!(ax, vas; color=cblack, linestyle=:dot)

	critical_points && scatter!(ax, cps, fcps; markersize=10, color=:blue)
	inflection_points && scatter!(ax, ips, fips; markersize=10, color=:red)

	x_axis && hlines!(ax, [0.0]; color=:black, linestyle=:dash)
	y_axis && vlines!(ax, [0.0]; color=:black, linestyle=:dash)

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
git-tree-sha1 = "3b0738bd7c5645641845da25cbd99800b8718689"
uuid = "5c2747f8-b7ea-4ff2-ba2e-563bfd36b1d4"
version = "1.6.2"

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
# ╟─fa0e2ce2-91e5-11f1-a2ab-27b0f39aa8a2
# ╟─9329f54e-176e-4308-a917-89c7208f556c
# ╟─631dac3d-00b3-40fb-a49f-5e1914c03cbd
# ╟─b2d935bd-4023-4eb8-8827-de5fc9bde155
# ╟─74806018-c00c-4372-8f90-7072394d99ee
# ╟─0d1a35f1-92bc-4676-b8d5-8b351e5eee5f
# ╟─3e270859-dbf7-49b9-afa4-07c2740773e9
# ╟─46c9815a-2719-4480-9ab3-29aa879efcdf
# ╟─cc9e65e5-3ccc-4bce-9b64-7dce0a353b0f
# ╟─f919cb04-eb16-4f20-9882-3a53e8119237
# ╟─8feb9341-9c9f-40bf-b87e-6a4014ce947d
# ╟─5513deeb-85c8-4bc7-929d-45902028ae27
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
