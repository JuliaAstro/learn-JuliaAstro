### A Pluto.jl notebook ###
# v1.1.1

#> [frontmatter]
#> tags = ["WCS", "ASDF", "file I/O"]
#> title = "GWCS transforms"
#> description = "Read, build, and modify the transforms in a GWCS pipeline."
#> date = "2026-12-14"
#> layout = "layout.jlhtml"
#> image = "/assets/gwcs-transforms.png"

using Markdown
using InteractiveUtils

# ╔═╡ 0a1d142b-e962-4dcd-889a-e1075de9e1e9
begin
    using ASDF: load
    using GWCS
    using GWCS: CelestialFrame, Frame2D, GnomonicProjection, IntermediateToNative,
        NativeToCelestial, RemapAxes, Scale, Shift, Step
    using Logging: NullLogger, with_logger
    using PlutoUI
    using StaticArrays: SVector
    import YAML
end

# ╔═╡ 514caabd-c086-43da-88b6-39e10f080cd3
md"""
# GWCS transforms

This notebook is modified from the ASDF tutorial [ASDF and World Coordinate Systems](https://github.com/asdf-format/tutorials/blob/main/notebooks/ASDF_and_World_Coordinate_Systems.ipynb). It follows [Intro to GWCS](https://learn.juliaastro.org/tutorials/intro-to-gwcs/) and uses the same example file.

!!! tip "Learning goals"
    - Read a GWCS pipeline: what `|`, `&`, and `RemapAxes` do
    - Build a WCS with an intermediate frame from simple transforms
    - Evaluate a pipeline between any two of its frames
    - Add a correction to one step of a WCS, and save the result
"""

# ╔═╡ 538f437e-3016-444e-8bb6-fee1e1f08579
md"""
## Summary

A GWCS is a pipeline of steps, each a coordinate frame and the transform to the next frame. Each transform is built from simpler ones: shifts, scales, projections, rotations, polynomials. ASDF saves these transforms as they are, instead of a fixed set of FITS keywords, so a WCS read from a file can be inspected, adjusted, and saved again without special software.

Developing the WCS model of an instrument takes a deep understanding of it, and is best left to experts. Here we read existing models and make small changes to them, such as adding a correction.
"""

# ╔═╡ 55f9f141-6b48-47a4-aeb0-825aa627f59b
md"""
### Packages 📦
"""

# ╔═╡ f8218d2e-af90-46db-94b8-0803a04c073d
md"""
## Load data

We use the same file as in [Intro to GWCS](https://learn.juliaastro.org/tutorials/intro-to-gwcs/):
"""

# ╔═╡ d79f61a3-ac31-49cc-b9da-018aade40fdc
fname = download("https://github.com/icweaver/gwcs/raw/refs/heads/docs/asdf-example-file/docs/gwcs/wcs_examples.asdf")

# ╔═╡ 1a332364-849d-4d07-a770-ddd0ed548d55
# ASDF.jl warns about each GWCS tag it doesn't know, but `parse_wcs` reads them anyway
af = with_logger(NullLogger()) do
    load(fname; extensions = true)
end

# ╔═╡ 6b66d2b3-a394-4eeb-86e9-b5ce8661269c
md"""
## Reading a pipeline

Displaying a WCS shows each step: its frame, then the transform to the next frame. The image WCS has just two frames, `detector` and `icrs`:
"""

# ╔═╡ ae7c301b-aac9-448c-b604-9368d021a74b
wcs_img = af["image_wcs"] |> parse_wcs

# ╔═╡ b512f4de-5e08-4f73-8ba5-d484a8102c5e
md"""
Two operators combine the transforms in it:

- `|` feeds the outputs of one transform into the inputs of the next, so the number of outputs must match the number of inputs. It is displayed as `ComposedTransform (|)`.
- `&` places transforms side by side, adding their dimensions. The first transform takes the first inputs and the second takes the rest, each independently of the other. It is displayed as `ParallelTransform (&)`.

The `AnnotatedTransform` lines hold the input and output names stored in the file. Without them, the pipeline is `(Shift & Shift) | (Scale & Scale) | projection | rotation`:

1. Shift `x` and `y` each by -500 pixels, so they are relative to the reference pixel.
2. Scale each by 2.78 × 10⁻⁵ degrees (0.1″) per pixel.
3. Project from the tangent plane to native spherical coordinates, with the gnomonic (TAN) projection.
4. Rotate the native coordinates to RA and Dec, with the reference pixel at (30°, 45°).
"""

# ╔═╡ a19dba87-8333-4288-8490-288c2eaffd8f
md"""
### Building transforms by hand

The same operators build transforms in Julia:
"""

# ╔═╡ ae28d9df-8366-487c-9cdd-05020fee9d96
shift_scale = Shift(1.0) & Scale(2.0)

# ╔═╡ 38b01b16-f322-4665-8e64-3c08f900746b
md"""
GWCS.jl fuses neighboring shifts, scales, and affines into one `AffineTransform` as soon as they are combined, so a hand-built transform doesn't display its structure. Transforms read from a file keep it. Calling the transform on a static vector shows what it does, `x + 1` and `2y`:
"""

# ╔═╡ ea0b0c74-8810-4b64-8575-80dc61f74614
shift_scale(SVector(3.0, 4.0))

# ╔═╡ b11deb64-f32f-48b5-a6da-ded1047b65df
md"""
With `|`, the outputs of `shift_scale` become the inputs of the next transform, here `10x` and `y - 8`:
"""

# ╔═╡ 653af9e3-bbd0-4c43-8102-5da8942e65f1
(shift_scale | (Scale(10.0) & Shift(-8.0)))(SVector(3.0, 4.0))

# ╔═╡ d43ed799-4f1b-4c69-90d8-e04a057e4bc8
md"""
Mismatched dimensions are an error: `(Shift(1.0) & Shift(2.0)) | Scale(2.0)` throws `DimensionMismatch: transform 1 has 2 outputs but transform 2 has 1 inputs`.

Transforms also combine with `+`, `-`, `*`, `/`, and `^`, which evaluate both transforms on the same inputs and combine their outputs.
"""

# ╔═╡ 26b474bf-faf3-455c-ae87-a200e7620708
md"""
### Remapping axes

`RemapAxes` is a switchboard between inputs and outputs, the equivalent of astropy's `Mapping`: its output `i` is input `mapping[i]`. Its indices start at 1, so Python's `Mapping((0, 1, 0, 1))` is `RemapAxes{2}((1, 2, 1, 2))`. It takes two inputs and returns four: the first and third are the first input, and the second and fourth are the second input:
"""

# ╔═╡ 88aa5a69-d9ac-4b25-b807-76244e5c89c5
RemapAxes{2}((1, 2, 1, 2))(SVector(3.0, 4.0))

# ╔═╡ 706eb05b-702b-463f-bbc7-3ff850f0d229
md"""
This is how a distortion model feeds both `x` and `y` to two 2D polynomials, one for each output: `RemapAxes{2}((1, 2, 1, 2)) | (px & py)`. `RemapAxes` can also swap axes, with `(2, 1)`, or drop them, with `(1,)`.
"""

# ╔═╡ 0104b170-e8ea-40d3-a936-3f7dcaab4c75
md"""
### Rebuilding the image WCS

These pieces are enough to rebuild the image WCS. This time we split it into two steps, with an intermediate frame `tangent_plane` for the projection-plane coordinates in degrees, much as a JWST imaging WCS goes from the detector to the telescope's V2/V3 focal plane and then to the sky. `IntermediateToNative(GnomonicProjection())` is the TAN projection, and `NativeToCelestial(30.0, 45.0, 180.0)` is the rotation that puts the reference point at RA, Dec = (30°, 45°).

A `WCS` is a sequence of `Step`s, each a frame and the transform from it to the next frame. The output frame has no transform:
"""

# ╔═╡ e9c4787a-34f4-45b3-9806-09ef65b714e1
my_wcs_img = WCS(
    Step(
        Frame2D(name = "detector", unit = ("pixel", "pixel")),
        (Shift(-500.0) & Shift(-500.0)) | (Scale(0.1 / 3600) & Scale(0.1 / 3600)),
    ),
    Step(
        Frame2D(name = "tangent_plane", unit = ("deg", "deg")),
        IntermediateToNative(GnomonicProjection()) | NativeToCelestial(30.0, 45.0, 180.0),
    ),
    Step(CelestialFrame(name = "icrs")),
)

# ╔═╡ b3ba864c-e3b7-49ae-8783-80a9c3d04af9
md"""
The shifts and scales of the first step were fused into one affine transform. It agrees with the WCS from the file:
"""

# ╔═╡ 4a635973-9f5f-4753-8db8-76191aa6fa94
pixel_to_world(my_wcs_img, 700, 300) ≈ pixel_to_world(wcs_img, 700, 300)

# ╔═╡ 834305ae-5af8-4eb3-803a-756897e85e52
md"""
## Intermediate frames

`GWCS.transform` evaluates a pipeline between any two of its frames, not just from input to output. Pixel `(700, 300)` is 200 pixels from the reference pixel on each axis, or 20″ ≈ 0.0056° in the tangent plane:
"""

# ╔═╡ 464b13ba-aac0-42b4-8b15-8136428004ce
tangent_coords = GWCS.transform(my_wcs_img, "detector", "tangent_plane", 700, 300)

# ╔═╡ a0078e61-cad5-4bf4-a5f0-2e4b2f013bcf
md"""
The rest of the pipeline takes it to the sky:
"""

# ╔═╡ 8c28cb4a-a1d6-44ed-82b2-a092d1d7601b
GWCS.transform(my_wcs_img, "tangent_plane", "icrs", tangent_coords...)

# ╔═╡ 52467d2f-4428-4716-b1ab-582cc0f896c7
md"""
## Modifying a WCS

Any transform in a WCS can be changed or replaced, and new ones added. Real pipelines apply corrections as separate transforms. The NIRSpec WCS from the intro, for example, has a step `((Scale & Scale) | (Shift & Shift)) & Identity`, which corrects its V2/V3 coordinates for velocity aberration, the apparent shift of sources caused by the telescope's motion, and passes the wavelength through unchanged.

As a somewhat contrived example, say the plate scale of our WCS doesn't include velocity aberration. We want to add a correction of 1.00008 as its own transform, separate from the existing plate scale. `GWCS.get_transform` returns the transform of the second step:
"""

# ╔═╡ 05c8ec43-430a-4aa1-a03f-372cfbf0de50
step2 = GWCS.get_transform(my_wcs_img, "tangent_plane", "icrs")

# ╔═╡ ebba6d90-2d1d-4c82-8a64-6d9c1f9993c6
md"""
`(Scale(c) & Scale(c)) | step2` applies the correction first, and `GWCS.set_transform` returns a new WCS with the step replaced. WCSs are immutable in GWCS.jl, so `my_wcs_img` itself doesn't change:
"""

# ╔═╡ 1a9f37ee-62be-4044-b0d7-f0b8a2cc1068
my_wcs_va = let c = 1.00008
    GWCS.set_transform(my_wcs_img, "tangent_plane", "icrs", (Scale(c) & Scale(c)) | step2)
end

# ╔═╡ d4212810-63dd-4255-8c4d-849696b7d3b6
md"""
`GWCS.insert_transform(my_wcs_img, "tangent_plane", Scale(c) & Scale(c); after = true)` does the same in one call. The correction moves the sky position of pixel `(0, 0)`, about 71″ from the reference pixel, by a few milliarcseconds (ΔRA, ΔDec):
"""

# ╔═╡ 351f4543-66b9-47f9-8bae-bc7d62cca52a
3.6e6 * (pixel_to_world(my_wcs_va, 0, 0) - pixel_to_world(my_wcs_img, 0, 0))

# ╔═╡ 79aa450e-ed69-4002-8335-0b774df47ee5
md"""
Other editing functions insert, remove, and rename frames. See the GWCS.jl guide to [editing a pipeline](https://juliaastro.org/GWCS.jl/dev/pipelines/#Editing-a-pipeline).
"""

# ╔═╡ 9f1cc030-602e-4d9c-960c-a68e13227229
md"""
## Saving the modified WCS

ASDF saves the modified WCS like any other, whatever transforms it contains:
"""

# ╔═╡ b43a0d59-1a39-4b09-b161-d125efd2c1b1
fname_va = let
    path = joinpath(mktempdir(), "modified_wcs.asdf")
    write_asdf(path, my_wcs_va)
    path
end

# ╔═╡ 7a4e66de-ef24-460f-b934-c19af928e9e3
my_wcs_va2 = with_logger(NullLogger()) do
    load(fname_va; extensions = true)["wcs"] |> parse_wcs
end;

# ╔═╡ 02a5a401-7cc5-4427-a139-5db7db648efb
pixel_to_world(my_wcs_va2, 0, 0) ≈ pixel_to_world(my_wcs_va, 0, 0)

# ╔═╡ 090f7b0c-64fd-4ab0-b373-0aec3ed5ddf9
md"""
In the file, the WCS is a tree of tagged YAML nodes. `GWCS.to_metadata` returns the tree that `write_asdf` writes, which YAML.jl can print:
"""

# ╔═╡ 30eb6019-e723-48b2-bc6d-a5b1391bce6c
my_wcs_va |> GWCS.to_metadata |> YAML.write |> Text

# ╔═╡ 09a2bb8e-5147-4aca-bdec-7e0d3e25566e
md"""
It is longer and harder to read than the displayed WCS, but it shows that ASDF stores arbitrary combinations of transforms, and that saving and reading them takes no extra work.
"""

# ╔═╡ 23d41b0f-b99f-4045-b950-f7e2b166b1a2
md"""
## Exercises
"""

# ╔═╡ 696c4c16-4f3d-4a08-85a1-a0bfcd57e2f1
let
    sol = details(
        "Example solution",
        md"""
        ```julia
        wcs_gal = GWCS.with_celestial_system(wcs_img, :galactic)
        pixel_to_world(wcs_gal, 700, 300)
        ```
        """
    )

    md"""
    !!! tip "Exercise 1"
        Get Galactic coordinates from the image WCS instead of ICRS. Hint: see `GWCS.with_celestial_system`.

        $(sol)
    """
end

# ╔═╡ 9c560266-191a-4587-a187-7f0121d54279
# Enter here

# ╔═╡ 4f4dde31-c3d9-4f92-8b80-09556799ffb9
let
    sol = details(
        "Example solution",
        md"""
        ```julia
        wcs_shifted = GWCS.prepend_transform(wcs_img, Shift(1.0) & Shift(1.0))
        write_asdf(joinpath(mktempdir(), "shifted_wcs.asdf"), wcs_shifted)
        ```
        """
    )

    md"""
    !!! tip "Exercise 2"
        Shift the pixel coordinates of the image WCS by 1 pixel in both `x` and `y`, and save the new WCS to a file.

        $(sol)
    """
end

# ╔═╡ e6923a6d-23d9-4c4e-acd4-56f8dcf3cce9
# Enter here

# ╔═╡ fec5281d-9f7a-4244-ad72-63fb0561ac27
md"""
# Notebook setup
"""

# ╔═╡ dc719b5c-cacb-41ce-a360-285a0f35635f
TableOfContents()

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
ASDF = "686f71d1-807d-59a4-a860-28280ea06d7b"
GWCS = "17a4e446-17b6-4e6e-99b0-ac92d3d7deb5"
Logging = "56ddb016-857b-54e1-b83d-db4d58db5568"
PlutoUI = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
StaticArrays = "90137ffa-7385-5640-81b9-e52037218182"
YAML = "ddb6d928-2868-570f-bddf-ab3f9cf99eb6"

[sources]
GWCS = {rev = "jwst-spectroscopic-transforms", url = "https://github.com/JuliaAstro/GWCS.jl"}

[compat]
ASDF = "~2.2.0"
GWCS = "~0.1.1"
PlutoUI = "~0.7.84"
StaticArrays = "~1.9.26"
YAML = "~0.4.18"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.13.5"
manifest_format = "2.1"
project_hash = "7614278e0006a59be3dcdea59f3972d7173dff8e"

[[deps.ASDF]]
deps = ["AbstractTrees", "ChunkCodecLibBlosc", "ChunkCodecLibBzip2", "ChunkCodecLibLz4", "ChunkCodecLibLzma", "ChunkCodecLibZlib", "ChunkCodecLibZstd", "Dates", "FileIO", "MD5", "OrderedCollections", "PkgVersion", "StridedViews", "YAML"]
git-tree-sha1 = "9b805bbda4e6f207c7251950126b611d3faf9340"
registries = "General"
uuid = "686f71d1-807d-59a4-a860-28280ea06d7b"
version = "2.2.0"

[[deps.AbstractPlutoDingetjes]]
git-tree-sha1 = "e71ee7b4aa06b045259a7d6101e1cb45ad140bce"
registries = "General"
uuid = "6e696c72-6542-2067-7265-42206c756150"
version = "1.4.1"

[[deps.AbstractTrees]]
git-tree-sha1 = "2d9c9a55f9c93e8887ad391fbae72f8ef55e1177"
registries = "General"
uuid = "1520ce14-60c1-5f80-bbc7-55ef81b5835c"
version = "0.4.5"

[[deps.ArgTools]]
uuid = "0dad84c5-d112-42e6-8d28-ef12dabb789f"
version = "1.1.2"

[[deps.Artifacts]]
uuid = "56f22d72-fd6d-98f1-02f0-08ddc0907c33"
version = "1.11.0"

[[deps.Base64]]
uuid = "2a0f44e3-6c83-55bd-87e4-b1978d98bd5f"
version = "1.11.0"

[[deps.Blosc_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl", "Lz4_jll", "Zlib_jll", "Zstd_jll"]
git-tree-sha1 = "37b6026a10d828f720288059f3471e675a06bb13"
registries = "General"
uuid = "0b7ba130-8d10-5ba8-a3d6-c5182647fed9"
version = "1.21.8+0"

[[deps.Bzip2_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "4d0b66ab0ba8ed6fccfd82631775b22fc1f6823a"
registries = "General"
uuid = "6e34b625-4abd-537c-b88f-471c36dfa7a0"
version = "1.0.10"

[[deps.ChunkCodecCore]]
git-tree-sha1 = "3496e2b359c27793d12bec54ec94be7983a6ceb2"
registries = "General"
uuid = "0b6fb165-00bc-4d37-ab8b-79f91016dbe1"
version = "1.0.2"

[[deps.ChunkCodecLibBlosc]]
deps = ["Blosc_jll", "ChunkCodecCore"]
git-tree-sha1 = "e527558ebb9ac43f84195f347c08bb2509f391d6"
registries = "General"
uuid = "c6a955be-ab7f-4fbb-b38f-caf93db6b928"
version = "1.0.0"

[[deps.ChunkCodecLibBzip2]]
deps = ["Bzip2_jll", "ChunkCodecCore"]
git-tree-sha1 = "73594a612fc24d40d0fdaa5dae69bc96bb455709"
registries = "General"
uuid = "2b723af9-f480-4e8d-a1e4-4a9f5a906122"
version = "1.0.0"

[[deps.ChunkCodecLibLz4]]
deps = ["ChunkCodecCore", "Lz4_jll"]
git-tree-sha1 = "0a4d7695ef98ab714efe5aef26fc35c3b0b4c1ee"
registries = "General"
uuid = "7e9cc85e-5614-42a3-ad86-b78f920b38a5"
version = "1.0.0"

[[deps.ChunkCodecLibLzma]]
deps = ["ChunkCodecCore", "XZ_jll"]
git-tree-sha1 = "bbea711e51a0eb261fa7bcfe3eacf0545ccb02fa"
registries = "General"
uuid = "e95d29e5-19c5-4afd-ae0f-beb790efacdf"
version = "1.0.0"

[[deps.ChunkCodecLibZlib]]
deps = ["ChunkCodecCore", "Zlib_jll"]
git-tree-sha1 = "d4101e848e8d3f585d61d244c2fe0c80a70e6b3b"
registries = "General"
uuid = "4c0bbee4-addc-4d73-81a0-b6caacae83c8"
version = "1.1.0"

[[deps.ChunkCodecLibZstd]]
deps = ["ChunkCodecCore", "Zstd_jll"]
git-tree-sha1 = "34d9873079e4cb3d0c62926a225136824677073f"
registries = "General"
uuid = "55437552-ac27-4d47-9aa3-63184e8fd398"
version = "1.0.0"

[[deps.ColorTypes]]
deps = ["FixedPointNumbers", "Random"]
git-tree-sha1 = "af523e59de94de05b9b367a2ca4d63233aacd222"
registries = "General"
uuid = "3da002f7-5984-5a60-b8a6-cbb66c0b333f"
version = "0.12.5"
weakdeps = ["StyledStrings"]

    [deps.ColorTypes.extensions]
    StyledStringsExt = "StyledStrings"

[[deps.CommonSubexpressions]]
deps = ["MacroTools"]
git-tree-sha1 = "cda2cfaebb4be89c9084adaca7dd7333369715c5"
registries = "General"
uuid = "bbf7d656-a473-5ed7-a52c-81e309532950"
version = "0.3.1"

[[deps.CompilerSupportLibraries_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "e66e0078-7015-5450-92f7-15fbd957f2ae"
version = "1.5.5+2"

[[deps.Dates]]
deps = ["Printf"]
uuid = "ade2ca70-3891-5945-98fb-dc099432e06a"
version = "1.11.0"

[[deps.DiffResults]]
deps = ["StaticArraysCore"]
git-tree-sha1 = "782dd5f4561f5d267313f23853baaaa4c52ea621"
registries = "General"
uuid = "163ba53b-c6d8-5494-b064-1a9d43ac40c5"
version = "1.1.0"

[[deps.DiffRules]]
deps = ["IrrationalConstants", "LogExpFunctions", "NaNMath", "Random", "SpecialFunctions"]
git-tree-sha1 = "b01a2fc5a3eded561ebf5c48d1ba002e229757e5"
registries = "General"
uuid = "b552c78f-8df3-52c6-915a-8e097449b14b"
version = "1.18.1"

[[deps.DocStringExtensions]]
git-tree-sha1 = "7442a5dfe1ebb773c29cc2962a8980f47221d76c"
registries = "General"
uuid = "ffbed154-4ef7-542d-bbb7-c09d3a79fcae"
version = "0.9.5"

[[deps.Downloads]]
deps = ["ArgTools", "FileWatching", "LibCURL", "NetworkOptions"]
uuid = "f43a241f-c20a-4ad4-852c-f6b1247861c6"
version = "1.7.0"

[[deps.FileIO]]
deps = ["Pkg", "Requires", "UUIDs"]
git-tree-sha1 = "6621fef488e496356c9c9625d0562c12a6070819"
registries = "General"
uuid = "5789e2e9-d7fb-5bc7-8068-2c6fae9b9549"
version = "1.20.0"

    [deps.FileIO.extensions]
    HTTPExt = "HTTP"

    [deps.FileIO.weakdeps]
    HTTP = "cd3eb016-35fb-5094-929b-558a96fad6f3"

[[deps.FileWatching]]
uuid = "7b1f6079-737a-58dc-b8bc-7a2ca5c1b5ee"
version = "1.11.0"

[[deps.FixedPointNumbers]]
deps = ["Random", "Statistics"]
git-tree-sha1 = "59af96b98217c6ef4ae0dfe065ac7c20831d1a84"
registries = "General"
uuid = "53c48c17-4a7d-5ca2-90c5-79b7896eea93"
version = "0.8.6"

[[deps.ForwardDiff]]
deps = ["CommonSubexpressions", "DiffResults", "DiffRules", "LinearAlgebra", "LogExpFunctions", "NaNMath", "Preferences", "Printf", "Random", "SpecialFunctions"]
git-tree-sha1 = "ba05449e1d19e1ddcfcaa9aa9e2831a47e730d10"
registries = "General"
uuid = "f6369f11-7733-5829-9624-2563aa707210"
version = "1.5.1"
weakdeps = ["StaticArrays"]

    [deps.ForwardDiff.extensions]
    ForwardDiffStaticArraysExt = "StaticArrays"

[[deps.GWCS]]
deps = ["ForwardDiff", "LinearAlgebra", "PrecompileTools", "StaticArrays", "YAML"]
git-tree-sha1 = "6f13d2c91e567a777e9ccbc815d489657a23a97d"
repo-rev = "jwst-spectroscopic-transforms"
repo-url = "https://github.com/JuliaAstro/GWCS.jl"
uuid = "17a4e446-17b6-4e6e-99b0-ac92d3d7deb5"
version = "0.1.1"

    [deps.GWCS.extensions]
    GWCSASDFExt = "ASDF"
    GWCSFITSFilesExt = "FITSFiles"
    GWCSFITSIOExt = "FITSIO"

    [deps.GWCS.weakdeps]
    ASDF = "686f71d1-807d-59a4-a860-28280ea06d7b"
    FITSFiles = "358a0a88-3548-4ad6-b652-8bdbf64af8e5"
    FITSIO = "525bcba6-941b-5504-bd06-fd0dc1a4d2eb"

[[deps.Hyperscript]]
deps = ["Test"]
git-tree-sha1 = "179267cfa5e712760cd43dcae385d7ea90cc25a4"
registries = "General"
uuid = "47d2ed2b-36de-50cf-bf87-49c2cf4b8b91"
version = "0.0.5"

[[deps.HypertextLiteral]]
deps = ["Tricks"]
git-tree-sha1 = "d1a86724f81bcd184a38fd284ce183ec067d71a0"
registries = "General"
uuid = "ac1192a8-f4b3-4bfe-ba22-af5b92cd3ab2"
version = "1.0.0"

[[deps.IOCapture]]
deps = ["Logging", "Random"]
git-tree-sha1 = "0ee181ec08df7d7c911901ea38baf16f755114dc"
registries = "General"
uuid = "b5f81e59-6552-4d32-b1f0-c071b021bf89"
version = "1.0.0"

[[deps.InteractiveUtils]]
deps = ["Markdown"]
uuid = "b77e0a4c-d291-57a0-90e8-8db25a27a240"
version = "1.11.0"

[[deps.IrrationalConstants]]
git-tree-sha1 = "d22e8bdb3f03c300a103ff23c0dd5a654c6701de"
registries = "General"
uuid = "92d709cd-6900-40b7-9082-c6be49f344b6"
version = "0.2.7"

[[deps.JLLWrappers]]
deps = ["Artifacts", "Preferences"]
git-tree-sha1 = "7204148362dafe5fe6a273f855b8ccbe4df8173e"
registries = "General"
uuid = "692b3bcd-3c85-4b1f-b108-f13ce0eb3210"
version = "1.8.0"

[[deps.JuliaSyntaxHighlighting]]
deps = ["StyledStrings"]
uuid = "ac6e5ff7-fb65-4e79-a425-ec3bc9c03011"
version = "1.12.0"

[[deps.LazyJLLWrappers]]
deps = ["Artifacts", "Libdl", "Pkg", "Preferences", "TOML"]
git-tree-sha1 = "4753919f2a12d14862eab9e4e4cfa2ed08af48d3"
registries = "General"
uuid = "21706172-204c-4d4f-5420-656854206f44"
version = "1.2.7"

[[deps.LibCURL]]
deps = ["LibCURL_jll", "MozillaCACerts_jll"]
uuid = "b27032c2-a3e7-50c8-80cd-2d36dbcbfd21"
version = "1.0.0"

[[deps.LibCURL_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "LibSSH2_jll", "Libdl", "OpenSSL_jll", "Zlib_jll", "Zstd_jll", "nghttp2_jll"]
uuid = "deac9b47-8bc7-5906-a0fe-35ac56dc84c0"
version = "8.23.0+0"

[[deps.LibGit2]]
deps = ["LibGit2_jll", "NetworkOptions", "Printf", "SHA"]
uuid = "76f85450-5226-5b5a-8eaa-529ad045b433"
version = "1.11.0"

[[deps.LibGit2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "LibSSH2_jll", "Libdl", "OpenSSL_jll", "PCRE2_jll", "Zlib_jll"]
uuid = "e37daf67-58a4-590a-8e99-b0245dd2ffc5"
version = "1.9.7+0"

[[deps.LibSSH2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl", "OpenSSL_jll", "Zlib_jll"]
uuid = "29816b5a-b9ab-546f-933c-edad1886dfa8"
version = "1.11.104+0"

[[deps.Libdl]]
uuid = "8f399da3-3557-5675-b5ff-fb832c97cbdb"
version = "1.11.0"

[[deps.Libiconv_jll]]
deps = ["Artifacts", "LazyJLLWrappers", "Libdl"]
git-tree-sha1 = "7b395350a0ba7cf31fd533af9f59ebc8eb144e08"
registries = "General"
uuid = "94ce4f54-9a6c-5748-9c1c-f9c7231a4531"
version = "1.18.1"

[[deps.LinearAlgebra]]
deps = ["Libdl", "OpenBLAS_jll", "libblastrampoline_jll"]
uuid = "37e2e46d-f89d-539d-b4ee-838fcccc9c8e"
version = "1.13.0"

[[deps.LogExpFunctions]]
deps = ["DocStringExtensions", "IrrationalConstants", "LinearAlgebra"]
git-tree-sha1 = "52847246e86dd3dd88c39716748c57fd2bc43dce"
registries = "General"
uuid = "2ab3a3ac-af41-5b50-aa03-7779005ae688"
version = "1.0.6"

    [deps.LogExpFunctions.extensions]
    LogExpFunctionsChainRulesCoreExt = "ChainRulesCore"
    LogExpFunctionsChangesOfVariablesExt = "ChangesOfVariables"
    LogExpFunctionsInverseFunctionsExt = "InverseFunctions"

    [deps.LogExpFunctions.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    ChangesOfVariables = "9e997f8a-9a97-42d5-a9f1-ce6bfc15e2c0"
    InverseFunctions = "3587e190-3f89-42d0-90ee-14403ec27112"

[[deps.Logging]]
uuid = "56ddb016-857b-54e1-b83d-db4d58db5568"
version = "1.11.0"

[[deps.Lz4_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "7dc3b0621d7942324cc3ed3272b4a491fd5cffa7"
registries = "General"
uuid = "5ced341a-0733-55b8-9ab6-a4889d929147"
version = "1.11.1+0"

[[deps.MD5]]
deps = ["Random", "SHA"]
git-tree-sha1 = "08432995d2023b73b8b84d44729b219671ae8091"
registries = "General"
uuid = "6ac74813-4b46-53a4-afec-0b5dc9d7885c"
version = "0.2.4"

[[deps.MIMEs]]
git-tree-sha1 = "c64d943587f7187e751162b3b84445bbbd79f691"
registries = "General"
uuid = "6c6e2e6c-3030-632d-7369-2d6c69616d65"
version = "1.1.0"

[[deps.MacroTools]]
git-tree-sha1 = "8411b920f59d8c0e5bab56748e0619275dc13bbb"
registries = "General"
uuid = "1914dd2f-81c6-5fcd-8719-6d5c9610ff09"
version = "0.5.17"

[[deps.Markdown]]
deps = ["Base64", "JuliaSyntaxHighlighting", "StyledStrings"]
uuid = "d6f4376e-aef5-505a-96c1-9c027394607a"
version = "1.11.0"

[[deps.MozillaCACerts_jll]]
uuid = "14a3606d-f60d-562e-9121-12d972cd8159"
version = "2026.12.3"

[[deps.NaNMath]]
deps = ["OpenLibm_jll"]
git-tree-sha1 = "676c0f1c1c34224d6869675047a54b42fdc7b8c5"
registries = "General"
uuid = "77ba4419-2d1f-58cd-9bb1-8ffee604a2e3"
version = "1.1.5"

[[deps.NetworkOptions]]
uuid = "ca575930-c2e3-43a9-ace4-1e988b2c1908"
version = "1.3.0"

[[deps.OpenBLAS_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "4536629a-c528-5b80-bd46-f80d51c5b363"
version = "0.3.30+1"

[[deps.OpenLibm_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "05823500-19ac-5b8b-9628-191a04bc5112"
version = "0.8.7+0"

[[deps.OpenSSL_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "458c3c95-2e84-50aa-8efc-19380b2a3a95"
version = "3.5.10+0"

[[deps.OpenSpecFun_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "JLLWrappers", "Libdl"]
git-tree-sha1 = "1346c9208249809840c91b26703912dff463d335"
registries = "General"
uuid = "efe28fd5-8261-553b-a9e1-b2916fc3738e"
version = "0.5.6+0"

[[deps.OrderedCollections]]
git-tree-sha1 = "b079a6affebde167dad8ffe0d670b53917fbcb68"
registries = "General"
uuid = "bac558e1-5e72-5ebc-8fee-abe8a469f55d"
version = "2.0.3"

[[deps.PCRE2_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "efcefdf7-47ab-520b-bdef-62a2eaa19f15"
version = "10.49.1+0"

[[deps.Pkg]]
deps = ["Artifacts", "Dates", "Downloads", "FileWatching", "LibGit2", "Libdl", "Logging", "Markdown", "Printf", "Random", "SHA", "TOML", "Tar", "UUIDs", "Zstd_jll", "p7zip_jll"]
uuid = "44cfe95a-1eb2-52ea-b672-e2afdf69b78f"
version = "1.13.0"

    [deps.Pkg.extensions]
    REPLExt = "REPL"

    [deps.Pkg.weakdeps]
    REPL = "3fa0cd96-eef1-5676-8a61-b3b8758bbffb"

[[deps.PkgVersion]]
deps = ["TOML"]
git-tree-sha1 = "beee5793d3b7d70905b851ab46342ea13f4a2e5f"
registries = "General"
uuid = "eebad327-c553-4316-9ea0-9fa01ccd7688"
version = "0.3.4"

[[deps.PlutoUI]]
deps = ["AbstractPlutoDingetjes", "Base64", "ColorTypes", "Dates", "Downloads", "FixedPointNumbers", "Hyperscript", "HypertextLiteral", "IOCapture", "InteractiveUtils", "Logging", "MIMEs", "Markdown", "Random", "Reexport", "URIs", "UUIDs"]
git-tree-sha1 = "9869376035f47756b8b8e711fd0d06a06d51da6f"
registries = "General"
uuid = "7f904dfe-b85e-4ff6-b463-dae2292396a8"
version = "0.7.84"

[[deps.PrecompileTools]]
deps = ["Preferences"]
git-tree-sha1 = "1e697ad6f68af89cd3651bbe9b4a7b5d800adf5a"
registries = "General"
uuid = "aea7be01-6a6a-4083-8856-8a6e6704d82a"
version = "1.4.0"

[[deps.Preferences]]
deps = ["TOML"]
git-tree-sha1 = "aef1987d90dcc2e2cbd919ad10b2d25bcce4f418"
registries = "General"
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
registries = "General"
uuid = "189a3867-3050-52da-a836-e630ba90ab69"
version = "1.2.2"

[[deps.Requires]]
deps = ["UUIDs"]
git-tree-sha1 = "62389eeff14780bfe55195b7204c0d8738436d64"
registries = "General"
uuid = "ae029012-a4dd-5104-9daa-d747884805df"
version = "1.3.1"

[[deps.SHA]]
uuid = "ea8e919c-243c-51af-8825-aaa63cd721ce"
version = "1.0.0"

[[deps.Serialization]]
uuid = "9e88b42a-f829-5b0c-bbe9-9e923198166b"
version = "1.11.0"

[[deps.SpecialFunctions]]
deps = ["IrrationalConstants", "LogExpFunctions", "OpenLibm_jll", "OpenSpecFun_jll"]
git-tree-sha1 = "d1a08b3cb5d1470a2b6dc98ba644f1436d5a740f"
registries = "General"
uuid = "276daf66-3868-5448-9aa4-cd146d93841b"
version = "2.9.2"

    [deps.SpecialFunctions.extensions]
    SpecialFunctionsChainRulesCoreExt = "ChainRulesCore"

    [deps.SpecialFunctions.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"

[[deps.StaticArrays]]
deps = ["LinearAlgebra", "PrecompileTools", "Random", "StaticArraysCore"]
git-tree-sha1 = "e2d2ac3446375f17ddd340b197c2ea9fffbb6daa"
registries = "General"
uuid = "90137ffa-7385-5640-81b9-e52037218182"
version = "1.9.26"

    [deps.StaticArrays.extensions]
    StaticArraysChainRulesCoreExt = "ChainRulesCore"
    StaticArraysStatisticsExt = "Statistics"

    [deps.StaticArrays.weakdeps]
    ChainRulesCore = "d360d2e6-b24c-11e9-a2a3-2a2ae2dbcce4"
    Statistics = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"

[[deps.StaticArraysCore]]
git-tree-sha1 = "bf7e2d0d9ed9ac2a652fd598c0f784910cc759f2"
registries = "General"
uuid = "1e83bf80-4336-4d27-bf5d-d5a4f845583c"
version = "1.4.5"

[[deps.Statistics]]
deps = ["LinearAlgebra"]
git-tree-sha1 = "e2b53ce13a53367e96601081e33d34746b571bad"
registries = "General"
uuid = "10745b16-79ce-11e8-11f9-7d13ad32a3b2"
version = "1.11.5"

    [deps.Statistics.extensions]
    SparseArraysExt = ["SparseArrays"]

    [deps.Statistics.weakdeps]
    SparseArrays = "2f01184e-e22b-5df5-ae63-d93ebab69eaf"

[[deps.StridedViews]]
deps = ["LinearAlgebra", "PrecompileTools"]
git-tree-sha1 = "4b99068be7eb34cf87a3ba36c7db0b00d8ee0067"
registries = "General"
uuid = "4db3bf67-4bd7-4b4e-b153-31dc3fb37143"
version = "0.5.8"

    [deps.StridedViews.extensions]
    StridedViewsAMDGPUExt = "AMDGPU"
    StridedViewsAdaptExt = "Adapt"
    StridedViewsCUDACoreExt = "CUDACore"
    StridedViewsFiniteDifferencesExt = "FiniteDifferences"
    StridedViewsJLArraysExt = "JLArrays"
    StridedViewsMetalExt = "Metal"
    StridedViewsPtrArraysExt = "PtrArrays"

    [deps.StridedViews.weakdeps]
    AMDGPU = "21141c5a-9bdb-4563-92ae-f87d6854732e"
    Adapt = "79e6a3ab-5dfb-504d-930d-738a2a938a0e"
    CUDACore = "bd0ed864-bdfe-4181-a5ed-ce625a5fdea2"
    FiniteDifferences = "26cc04aa-876d-5657-8c51-4c34ba976000"
    JLArrays = "27aeb0d3-9eb9-45fb-866b-73c2ecf80fcb"
    Metal = "dde4c033-4e86-420c-a63e-0dd931031962"
    PtrArrays = "43287f4e-b6f4-7ad1-bb20-aadabca52c3d"

[[deps.StringEncodings]]
deps = ["Libiconv_jll"]
git-tree-sha1 = "b765e46ba27ecf6b44faf70df40c57aa3a547dcb"
registries = "General"
uuid = "69024149-9ee7-55f6-a4c4-859efe599b68"
version = "0.3.7"

[[deps.StyledStrings]]
uuid = "f489334b-da3d-4c2e-b8f0-e476e12c162b"
version = "1.11.0"

[[deps.TOML]]
deps = ["Dates"]
uuid = "fa267f1f-6049-4f14-aa54-33bafae1ed76"
version = "1.0.3"

[[deps.Tar]]
deps = ["ArgTools", "SHA"]
uuid = "a4e569a6-e804-4fa4-b0f3-eef7a1d5b13e"
version = "1.10.0"

[[deps.Test]]
deps = ["InteractiveUtils", "Logging", "Random", "Serialization"]
uuid = "8dfed614-e22c-5e08-85e1-65c5234f0b40"
version = "1.11.0"

[[deps.Tricks]]
git-tree-sha1 = "311349fd1c93a31f783f977a71e8b062a57d4101"
registries = "General"
uuid = "410a4b4d-49e4-4fbc-ab6d-cb71b17b3775"
version = "0.1.13"

[[deps.URIs]]
deps = ["Serialization"]
git-tree-sha1 = "eb3b85ca904a1d1647b15acc091b113b8874b648"
registries = "General"
uuid = "5c2747f8-b7ea-4ff2-ba2e-563bfd36b1d4"
version = "1.7.3"

[[deps.UUIDs]]
deps = ["Random", "SHA"]
uuid = "cf7118a7-6976-5b1a-9a39-7adc72f591a4"
version = "1.11.0"

[[deps.Unicode]]
uuid = "4ec0a83e-493e-50e2-b9ac-8f72acf5a8f5"
version = "1.11.0"

[[deps.XZ_jll]]
deps = ["Artifacts", "JLLWrappers", "Libdl"]
git-tree-sha1 = "fa1ee5ad9fa54c034e5b076efb2040a271bfd891"
registries = "General"
uuid = "ffd25f8a-64ca-5728-b0f7-c24cf3aae800"
version = "5.8.5+0"

[[deps.YAML]]
deps = ["Base64", "Dates", "Printf", "StringEncodings"]
git-tree-sha1 = "8dbf6e221a110f5943d39b39d4aa0d0e0d169bdd"
registries = "General"
uuid = "ddb6d928-2868-570f-bddf-ab3f9cf99eb6"
version = "0.4.18"

[[deps.Zlib_jll]]
deps = ["Libdl"]
uuid = "83775a58-1f1d-513f-b197-d71354ab007a"
version = "1.4.0+0"

[[deps.Zstd_jll]]
deps = ["CompilerSupportLibraries_jll", "Libdl"]
uuid = "3161d3a3-bdf6-5164-811a-617609db77b4"
version = "1.6.0+1"

[[deps.libblastrampoline_jll]]
deps = ["Artifacts", "Libdl"]
uuid = "8e850b90-86db-534c-a0d3-1478176c7d93"
version = "5.15.0+0"

[[deps.nghttp2_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "8e850ede-7688-5339-a07c-302acd2aaf8d"
version = "1.70.0+0"

[[deps.p7zip_jll]]
deps = ["Artifacts", "CompilerSupportLibraries_jll", "Libdl"]
uuid = "3f19e933-33d8-53b3-aaab-bd5110c3b7a0"
version = "17.8.5+0"

[registries.General]
url = "https://github.com/JuliaRegistries/General.git"
uuid = "23338594-aafe-5451-b93e-139f81909106"
"""

# ╔═╡ Cell order:
# ╟─514caabd-c086-43da-88b6-39e10f080cd3
# ╟─538f437e-3016-444e-8bb6-fee1e1f08579
# ╟─55f9f141-6b48-47a4-aeb0-825aa627f59b
# ╠═0a1d142b-e962-4dcd-889a-e1075de9e1e9
# ╟─f8218d2e-af90-46db-94b8-0803a04c073d
# ╠═d79f61a3-ac31-49cc-b9da-018aade40fdc
# ╠═1a332364-849d-4d07-a770-ddd0ed548d55
# ╟─6b66d2b3-a394-4eeb-86e9-b5ce8661269c
# ╠═ae7c301b-aac9-448c-b604-9368d021a74b
# ╟─b512f4de-5e08-4f73-8ba5-d484a8102c5e
# ╟─a19dba87-8333-4288-8490-288c2eaffd8f
# ╠═ae28d9df-8366-487c-9cdd-05020fee9d96
# ╟─38b01b16-f322-4665-8e64-3c08f900746b
# ╠═ea0b0c74-8810-4b64-8575-80dc61f74614
# ╟─b11deb64-f32f-48b5-a6da-ded1047b65df
# ╠═653af9e3-bbd0-4c43-8102-5da8942e65f1
# ╟─d43ed799-4f1b-4c69-90d8-e04a057e4bc8
# ╟─26b474bf-faf3-455c-ae87-a200e7620708
# ╠═88aa5a69-d9ac-4b25-b807-76244e5c89c5
# ╟─706eb05b-702b-463f-bbc7-3ff850f0d229
# ╟─0104b170-e8ea-40d3-a936-3f7dcaab4c75
# ╠═e9c4787a-34f4-45b3-9806-09ef65b714e1
# ╟─b3ba864c-e3b7-49ae-8783-80a9c3d04af9
# ╠═4a635973-9f5f-4753-8db8-76191aa6fa94
# ╟─834305ae-5af8-4eb3-803a-756897e85e52
# ╠═464b13ba-aac0-42b4-8b15-8136428004ce
# ╟─a0078e61-cad5-4bf4-a5f0-2e4b2f013bcf
# ╠═8c28cb4a-a1d6-44ed-82b2-a092d1d7601b
# ╟─52467d2f-4428-4716-b1ab-582cc0f896c7
# ╠═05c8ec43-430a-4aa1-a03f-372cfbf0de50
# ╟─ebba6d90-2d1d-4c82-8a64-6d9c1f9993c6
# ╠═1a9f37ee-62be-4044-b0d7-f0b8a2cc1068
# ╟─d4212810-63dd-4255-8c4d-849696b7d3b6
# ╠═351f4543-66b9-47f9-8bae-bc7d62cca52a
# ╟─79aa450e-ed69-4002-8335-0b774df47ee5
# ╟─9f1cc030-602e-4d9c-960c-a68e13227229
# ╠═b43a0d59-1a39-4b09-b161-d125efd2c1b1
# ╠═7a4e66de-ef24-460f-b934-c19af928e9e3
# ╠═02a5a401-7cc5-4427-a139-5db7db648efb
# ╟─090f7b0c-64fd-4ab0-b373-0aec3ed5ddf9
# ╠═30eb6019-e723-48b2-bc6d-a5b1391bce6c
# ╟─09a2bb8e-5147-4aca-bdec-7e0d3e25566e
# ╟─23d41b0f-b99f-4045-b950-f7e2b166b1a2
# ╟─696c4c16-4f3d-4a08-85a1-a0bfcd57e2f1
# ╠═9c560266-191a-4587-a187-7f0121d54279
# ╟─4f4dde31-c3d9-4f92-8b80-09556799ffb9
# ╠═e6923a6d-23d9-4c4e-acd4-56f8dcf3cce9
# ╟─fec5281d-9f7a-4244-ad72-63fb0561ac27
# ╠═dc719b5c-cacb-41ce-a360-285a0f35635f
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
