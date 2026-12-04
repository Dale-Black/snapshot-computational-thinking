### A Pluto.jl notebook ###
# v0.20.28

#> [frontmatter]
#> chapter = "3"
#> section = "5"
#> title = "Heat Diffusion in the Ocean"
#> tags = ["lecture", "module3", "track_climate", "numerics", "interactive"]
#> layout = "layout.jlhtml"
#> description = "Drop a patch of warm water in a cold sea and it spreads and fades. This is the diffusion equation — the same PDE behind heat flow everywhere — solved on a grid by hand, with sliders for how fast and how long it spreads, live in your browser as WebAssembly."
#> license = "MIT"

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

# ╔═╡ d5a00002-0000-4000-8000-000000000002
begin
    using PlutoUI, WasmMakie
end

# ╔═╡ d5a00003-0000-4000-8000-000000000003
PlutoUI.TableOfContents(aside = true)

# ╔═╡ d5a00001-0000-4000-8000-000000000001
md"""
# Heat diffusion in the ocean

The ocean moves heat around, and the simplest way it does so is **diffusion**: heat flows from
warm to cold, smoothing out differences. Drop a patch of warm water into a cold sea and it
spreads, flattens, and fades. The rule governing it is the **diffusion equation**, one of the
most important partial differential equations in all of science:

$\frac{\partial T}{\partial t} = D\,\frac{\partial^2 T}{\partial x^2}.$

We can't solve a PDE symbolically in general, so we **discretize**: chop space into a grid,
approximate the curvature `∂²T/∂x²` by differences between neighbours, and step time forward.
Below, a warm block diffuses along a line — set the diffusivity and the elapsed time and watch
it spread, computed live on a grid in WebAssembly.
"""

# ╔═╡ d5a00004-0000-4000-8000-000000000004
md"""
diffusivity = $(@bind diffi Slider(10:10:220, show_value=true, default=120)) ÷100

time steps elapsed = $(@bind nsteps Slider(0:20:1200, show_value=true, default=400))
"""

# ╔═╡ d5a00005-0000-4000-8000-000000000005
let
    # finite-difference heat equation on a 1-D grid. The bonds (diffusivity, time) become
    # locals before the loops; the update uses only the local D, so the nested time/space
    # stepping stays cleanly wasm-compilable.
    nx = 61
    D = Float64(diffi) / 100.0
    dt = 0.2
    xs = Vector{Float64}(undef, nx)
    T0 = Vector{Float64}(undef, nx)
    T = Vector{Float64}(undef, nx)
    Tn = Vector{Float64}(undef, nx)
    Tmid = Vector{Float64}(undef, nx)
    for i in 1:nx
        xs[i] = Float64(i)
        v = 0.0
        if i > 20
            if i < 42
                v = 1.0          # a warm block in the middle third
            end
        end
        T0[i] = v
        T[i] = v
        Tmid[i] = v
    end
    half = div(nsteps, 2)
    for step in 1:nsteps
        for i in 2:(nx - 1)
            Tn[i] = T[i] + D * dt * (T[i + 1] - 2.0 * T[i] + T[i - 1])
        end
        Tn[1] = 0.0
        Tn[nx] = 0.0
        for i in 1:nx
            T[i] = Tn[i]
        end
        if step == half
            for i in 1:nx
                Tmid[i] = T[i]
            end
        end
    end

    fig = Figure(size = (620, 340))
    ax = Axis(fig[1, 1])
    lines!(ax, xs, T0)      # the initial warm block
    lines!(ax, xs, Tmid)    # halfway through
    lines!(ax, xs, T)       # fully spread out
    fig
end

# ╔═╡ d5a00006-0000-4000-8000-000000000006
diff_peak = let
    # the final center temperature in a SEPARATE bond-dependent cell so the markdown
    # below interpolates it live (values inside a markdown cell's own `let` bake to the
    # slider defaults).
    nx = 61
    D = Float64(diffi) / 100.0
    dt = 0.2
    T = Vector{Float64}(undef, nx)
    Tn = Vector{Float64}(undef, nx)
    for i in 1:nx
        v = 0.0
        if i > 20
            if i < 42
                v = 1.0
            end
        end
        T[i] = v
    end
    for step in 1:nsteps
        for i in 2:(nx - 1)
            Tn[i] = T[i] + D * dt * (T[i + 1] - 2.0 * T[i] + T[i - 1])
        end
        Tn[1] = 0.0
        Tn[nx] = 0.0
        for i in 1:nx
            T[i] = Tn[i]
        end
    end
    floor(T[31] * 1000.0) / 1000.0
end

# ╔═╡ d5a00016-0000-4000-8000-000000000016
md"""**The peak (center) temperature has fallen to $(diff_peak)** from
its starting value of 1.0 as the heat spread outward. Raise the diffusivity or let more
time pass and the block flattens faster -- diffusion never piles heat up, it only ever
smooths it out. Push diffusivity past about 2.5 and the simple scheme goes unstable (the
numbers blow up) -- a first taste of why choosing the time step matters in PDE solvers.
"""

# ╔═╡ d5a00007-0000-4000-8000-000000000007
md"""
## From a grid to a climate

This little solver is the seed of a real ocean model. Add a flow that *carries* heat along
(**advection**) and you get the advection-diffusion equation that moves warmth from the tropics
toward the poles. Do it on a 2-D or 3-D grid, couple it to the atmosphere, and you have the
circulation models behind climate projections.

The technique you just used — replace derivatives with differences between grid points, then
march forward in time — is how essentially *every* PDE in physics and engineering gets solved
on a computer. And the stability catch you can trigger with the slider is a real and famous
constraint (the CFL condition) that every such solver must respect.
"""

# ╔═╡ d5a00008-0000-4000-8000-000000000008
md"""
## Appendix

A hand-written finite-difference solver for the 1-D diffusion equation, marched forward on a
61-point grid and drawn with **WasmMakie** — entirely in-browser WebAssembly, no `Plots.jl` and
no PDE library. The method and the stability limit are the standard ones from the MIT
advection-diffusion lecture.
"""

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
PlutoUI = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
WasmMakie = "782397d3-b2e0-4093-86f4-3070b4a5c6bd"

[compat]
PlutoUI = "~0.7.83"
WasmMakie = "0.3.2"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.12.7"
manifest_format = "2.0"
project_hash = "2c1acdc36688ac6235be714d576f28c31ccd00d5"

[[deps.AbstractPlutoDingetjes]]
git-tree-sha1 = "e71ee7b4aa06b045259a7d6101e1cb45ad140bce"
uuid = "6e696c72-6542-2067-7265-42206c756150"
version = "1.4.1"

[[deps.ArgTools]]
uuid = "0dad84c5-d112-42e6-8d28-ef12dabb789f"
version = "1.1.2"

[[deps.Artifacts]]
uuid = "56f22d72-fd6d-98f1-02f0-08ddc0907c33"
version = "1.11.0"

[[deps.Base64]]
uuid = "2a0f44e3-6c83-55bd-87e4-b1978d98bd5f"
version = "1.11.0"

[[deps.Binaryen_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "e249aa8bb57ada48a924e5bb02d141369c691a58"
uuid = "a54ac8ab-712d-5a0e-8e11-9296c0d3c20e"
version = "0.130.0+0"

[[deps.ColorTypes]]
deps = ["FixedPointNumbers", "Random"]
git-tree-sha1 = "af523e59de94de05b9b367a2ca4d63233aacd222"
uuid = "3da002f7-5984-5a60-b8a6-cbb66c0b333f"
version = "0.12.5"
weakdeps = ["StyledStrings"]

    [deps.ColorTypes.extensions]
    StyledStringsExt = "StyledStrings"

[[deps.CompilerSupportLibraries_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "e66e0078-7015-5450-92f7-15fbd957f2ae"
version = "1.3.1+2"

[[deps.Dates]]
deps = ["Printf"]
uuid = "ade2ca70-3891-5945-98fb-dc099432e06a"
version = "1.11.0"

[[deps.Downloads]]
deps = ["ArgTools", "FileWatching", "LibCURL", "NetworkOptions"]
uuid = "f43a241f-c20a-4ad4-852c-f6b1247861c6"
version = "1.7.0"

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

[[deps.JLLWrappers]]
deps = ["Artifacts", "Preferences"]
git-tree-sha1 = "7204148362dafe5fe6a273f855b8ccbe4df8173e"
uuid = "692b3bcd-3c85-4b1f-b108-f13ce0eb3210"
version = "1.8.0"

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
version = "8.15.0+0"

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
version = "2025.11.4"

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
version = "3.5.6+0"

[[deps.PlutoUI]]
deps = ["AbstractPlutoDingetjes", "Base64", "ColorTypes", "Dates", "Downloads", "FixedPointNumbers", "Hyperscript", "HypertextLiteral", "IOCapture", "InteractiveUtils", "Logging", "MIMEs", "Markdown", "Random", "Reexport", "URIs", "UUIDs"]
git-tree-sha1 = "9869376035f47756b8b8e711fd0d06a06d51da6f"
uuid = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
version = "0.7.84"

[[deps.Preferences]]
deps = ["TOML"]
git-tree-sha1 = "aef1987d90dcc2e2cbd919ad10b2d25bcce4f418"
uuid = "21216c6a-2e73-6563-6e65-726566657250"
version = "1.6.1"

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
git-tree-sha1 = "e2b53ce13a53367e96601081e33d34746b571bad"
uuid = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"
version = "1.11.5"

    [deps.Statistics.extensions]
    SparseArraysExt = ["SparseArrays"]

    [deps.Statistics.weakdeps]
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"

[[deps.StyledStrings]]
uuid = "f489334b-da3d-4c2e-b8f0-e476e12c162b"
version = "1.11.0"

[[deps.TOML]]
deps = ["Dates"]
uuid = "fa267f1f-6049-4f14-aa54-33bafae1ed76"
version = "1.0.3"

[[deps.Test]]
deps = ["InteractiveUtils", "Logging", "Random", "Serialization"]
uuid = "8dfed614-e22c-5e08-85e1-65c5234f0b40"
version = "1.11.0"

[[deps.Tricks]]
git-tree-sha1 = "311349fd1c93a31f783f977a71e8b062a57d4101"
uuid = "410a4b4d-49e4-4fbc-ab6d-cb71b17b3775"
version = "0.1.13"

[[deps.URIs]]
deps = ["Serialization"]
git-tree-sha1 = "eb3b85ca904a1d1647b15acc091b113b8874b648"
uuid = "5c2747f8-b7ea-4ff2-ba2e-563bfd36b1d4"
version = "1.7.3"

[[deps.UUIDs]]
deps = ["Random", "SHA"]
uuid = "cf7118a7-6976-5b1a-9a39-7adc72f591a4"
version = "1.11.0"

[[deps.Unicode]]
uuid = "4ec0a83e-493e-50e2-b9ac-8f72acf5a8f5"
version = "1.11.0"

[[deps.WasmMakie]]
deps = ["Base64", "WasmTarget"]
git-tree-sha1 = "34f7021f495b0f1bb13dfbdc188a00ab5b6a828c"
uuid = "782397d3-b2e0-4093-86f4-3070b4a5c6bd"
version = "0.3.2"

    [deps.WasmMakie.extensions]
    WasmMakiePlutoExt = "AbstractPlutoDingetjes"
    WasmMakieTherapyExt = "Therapy"

    [deps.WasmMakie.weakdeps]
    AbstractPlutoDingetjes = "6e696c72-6542-2067-7265-42206c756150"
    Therapy = "b2c3d4e5-f6a7-8901-bcde-f12345678901"

[[deps.WasmTarget]]
deps = ["Binaryen_jll", "LinearAlgebra", "Random"]
git-tree-sha1 = "53271062efb2c51bec3eaa29267f818a8c9d5495"
uuid = "9f3a1415-1112-405b-ae89-c61daf9872bd"
version = "0.7.1"

[[deps.Zlib_jll]]
deps = ["Libdl"]
uuid = "83775a58-1f1d-513f-b197-d71354ab007a"
version = "1.3.1+2"

[[deps.libblastrampoline_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850b90-86db-534c-a0d3-1478176c7d93"
version = "5.15.0+0"

[[deps.nghttp2_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850ede-7688-5339-a07c-302acd2aaf8d"
version = "1.64.0+1"
"""

# ╔═╡ Cell order:
# ╟─d5a00001-0000-4000-8000-000000000001
# ╠═d5a00002-0000-4000-8000-000000000002
# ╠═d5a00003-0000-4000-8000-000000000003
# ╟─d5a00004-0000-4000-8000-000000000004
# ╠═d5a00005-0000-4000-8000-000000000005
# ╠═d5a00006-0000-4000-8000-000000000006
# ╟─d5a00016-0000-4000-8000-000000000016
# ╟─d5a00007-0000-4000-8000-000000000007
# ╟─d5a00008-0000-4000-8000-000000000008
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
