# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# Draws the Numav logos into docs/src/assets/:
# - logo.svg: the tetrahedron alone (the standard logo);
# - logo-horizontal-lightmode.svg and logo-horizontal-darkmode.svg: the
#   tetrahedron with "Numav.jl" written to its right, for light and dark
#   backgrounds.
#
# "Numav.jl" uses the font of the package name in the sidebar of the
# documentation: Documenter asks for "Lato Medium" with weight 700, but that
# family only has weight 400, so the browser emboldens Lato Medium itself.
# The script downloads the same Lato Medium file the documentation loads,
# shapes the text with HarfBuzz (the shaper browsers use, so kerning matches)
# and draws its glyph outlines as paths, so the SVGs need no font installed.
#
# Run from the root of the repository, in an environment that has Luxor,
# FreeType2_jll and HarfBuzz_jll:
#     julia docs/logo.jl

using Luxor
using Downloads
using SHA
using FreeType2_jll: libfreetype
using HarfBuzz_jll: libharfbuzz, libharfbuzz_handle
using Libdl

# Julia-style palette, plus blue to complete the tetrahedron
const BLUE   = (0.251, 0.388, 0.847)  # #4063D8
const RED    = (0.796, 0.235, 0.200)  # #CB3C33
const GREEN  = (0.220, 0.596, 0.149)  # #389826
const PURPLE = (0.584, 0.345, 0.698)  # #9558B2

# Colors of the package name in Documenter's light and dark themes
const TEXT_LIGHTMODE = "#0a0a0a"
const TEXT_DARKMODE  = "#ffffff"

# Lato Medium as loaded by the documentation (lato-font 3.0.0 on cdnjs)
const FONT_URL = "https://cdnjs.cloudflare.com/ajax/libs/lato-font/3.0.0/" *
    "fonts/lato-medium/lato-medium.woff"
const FONT_SHA256 =
    "2f6aff50fadac80607e8051511d9a97497d70a80d9bc5b942763d079c0f783eb"

const D = 100      # size of the tetrahedron
const MARGIN = 2   # room for the edges, which stick out of the faces

# Horizontal logo layout, as fractions of D
const FONT_SIZE = 0.6  # em size of the text
const GAP = 0.25       # space between the tetrahedron and the text

# Width of the stroke that emboldens the text, as a fraction of the em size.
# It follows Skia (the graphics library of Chrome and Edge), which strokes
# synthetic bold glyphs with textsize * 1/24 at 9 px and 1/32 at 36 px,
# interpolated linearly in between: 24 px (1.5rem) gives about 0.0359.
const FAKE_BOLD = 1/24 + (24 - 9)/(36 - 9) * (1/32 - 1/24)

# Draws the tetrahedron with its bottom-left corner at the current origin,
# y pointing up.
function draw_tetrahedron()
    L = D * sqrt(2)/2

    # Vertex positions (front triangle + back vertex tucked toward center)
    p1 = Point(0, 0)
    p2 = Point(L/2, L*sqrt(3)/2)
    p3 = Point(D-L, D)
    p4 = Point(L, 0)
    p5 = Point(D, D)
    p6 = Point(D-L/2, D-L*sqrt(3)/2)

    # Faces
    sethue(RED...)
    poly([p1, p2, p3], :fill, close=true)
    sethue(PURPLE...)
    poly([p2, p3, p6], :fill, close=true)
    sethue(GREEN...)
    poly([p2, p4, p6], :fill, close=true)
    sethue(BLUE...)
    poly([p4, p5, p6], :fill, close=true)

    # Edges
    setdash("solid")
    setlinecap("round")
    setline(1)
    sethue(0, 0, 0)
    line(p1, p2, :stroke)
    line(p2, p3, :stroke)
    line(p2, p4, :stroke)
    line(p3, p1, :stroke)
    line(p2, p6, :stroke)
    line(p3, p6, :stroke)
    line(p4, p5, :stroke)
    line(p4, p6, :stroke)
    line(p5, p6, :stroke)
end

# ---------------------------------------------------------------------------
# Text outlines

# Path of a text, in font units, y pointing up, baseline at y = 0
mutable struct _Outline
    commands::Vector{Tuple{Symbol, Vector{Float64}}}
    pen::NTuple{2, Float64}  # pen position of the shaped glyph being drawn
    last::NTuple{2, Float64}  # current point, for the quadratic curves
end

_outline(data) = unsafe_pointer_to_objref(data)::_Outline
_at(o, x, y) = (o.pen[1] + x, o.pen[2] + y)

function _move_to(::Ptr{Cvoid}, data::Ptr{Cvoid}, ::Ptr{Cvoid},
                  x::Cfloat, y::Cfloat, ::Ptr{Cvoid})
    o = _outline(data)
    o.last = _at(o, x, y)
    push!(o.commands, (:move, [o.last...]))
    return nothing
end

function _line_to(::Ptr{Cvoid}, data::Ptr{Cvoid}, ::Ptr{Cvoid},
                  x::Cfloat, y::Cfloat, ::Ptr{Cvoid})
    o = _outline(data)
    o.last = _at(o, x, y)
    push!(o.commands, (:line, [o.last...]))
    return nothing
end

# A quadratic curve is drawn as the cubic curve that is equal to it
function _quadratic_to(::Ptr{Cvoid}, data::Ptr{Cvoid}, ::Ptr{Cvoid},
                       cx::Cfloat, cy::Cfloat, x::Cfloat, y::Cfloat,
                       ::Ptr{Cvoid})
    o = _outline(data)
    p0 = o.last
    c = _at(o, cx, cy)
    p = _at(o, x, y)
    c1 = p0 .+ 2/3 .* (c .- p0)
    c2 = p .+ 2/3 .* (c .- p)
    push!(o.commands, (:curve, [c1..., c2..., p...]))
    o.last = p
    return nothing
end

function _cubic_to(::Ptr{Cvoid}, data::Ptr{Cvoid}, ::Ptr{Cvoid},
                   c1x::Cfloat, c1y::Cfloat, c2x::Cfloat, c2y::Cfloat,
                   x::Cfloat, y::Cfloat, ::Ptr{Cvoid})
    o = _outline(data)
    o.last = _at(o, x, y)
    push!(o.commands,
          (:curve, [_at(o, c1x, c1y)..., _at(o, c2x, c2y)..., o.last...]))
    return nothing
end

function _close_path(::Ptr{Cvoid}, data::Ptr{Cvoid}, ::Ptr{Cvoid},
                     ::Ptr{Cvoid})
    push!(_outline(data).commands, (:close, Float64[]))
    return nothing
end

# Downloads Lato Medium and checks it is the expected file
function _download_font()
    path = Downloads.download(FONT_URL)
    if bytes2hex(open(sha256, path)) != FONT_SHA256
        error("$FONT_URL is not the expected file")
    end
    return path
end

# Shapes `text` with HarfBuzz and returns its outline in font units, and the
# units per em of the font.
function _text_outline(text, font_path)
    library = Ref{Ptr{Cvoid}}()
    ccall((:FT_Init_FreeType, libfreetype), Cint,
          (Ptr{Ptr{Cvoid}},), library) == 0 || error("FreeType failed")
    face = Ref{Ptr{Cvoid}}()
    ccall((:FT_New_Face, libfreetype), Cint,
          (Ptr{Cvoid}, Cstring, Clong, Ptr{Ptr{Cvoid}}),
          library[], font_path, 0, face) == 0 ||
        error("FreeType could not open $font_path")

    font = ccall((:hb_ft_font_create_referenced, libharfbuzz), Ptr{Cvoid},
                 (Ptr{Cvoid},), face[])
    hb_face = ccall((:hb_font_get_face, libharfbuzz), Ptr{Cvoid},
                    (Ptr{Cvoid},), font)
    upem = ccall((:hb_face_get_upem, libharfbuzz), Cuint,
                 (Ptr{Cvoid},), hb_face)
    # Size the font so that one unit of HarfBuzz (1/64 of a pixel, as in
    # FreeType) is 1/64 of a font unit, and turn hinting off, like browsers
    ccall((:FT_Set_Char_Size, libfreetype), Cint,
          (Ptr{Cvoid}, Clong, Clong, Cuint, Cuint),
          face[], 0, 64 * upem, 72, 72) == 0 || error("FreeType failed")
    ccall((:hb_ft_font_changed, libharfbuzz), Cvoid, (Ptr{Cvoid},), font)
    ccall((:hb_ft_font_set_load_flags, libharfbuzz), Cvoid,
          (Ptr{Cvoid}, Cint), font, 2)  # FT_LOAD_NO_HINTING

    buffer = ccall((:hb_buffer_create, libharfbuzz), Ptr{Cvoid}, ())
    ccall((:hb_buffer_add_utf8, libharfbuzz), Cvoid,
          (Ptr{Cvoid}, Cstring, Cint, Cuint, Cint), buffer, text, -1, 0, -1)
    ccall((:hb_buffer_guess_segment_properties, libharfbuzz), Cvoid,
          (Ptr{Cvoid},), buffer)
    ccall((:hb_shape, libharfbuzz), Cvoid,
          (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Cuint),
          font, buffer, C_NULL, 0)

    count = Ref{Cuint}()
    # hb_glyph_info_t and hb_glyph_position_t are both 5 32-bit fields
    infos = ccall((:hb_buffer_get_glyph_infos, libharfbuzz), Ptr{UInt32},
                  (Ptr{Cvoid}, Ptr{Cuint}), buffer, count)
    positions = ccall((:hb_buffer_get_glyph_positions, libharfbuzz),
                      Ptr{Int32}, (Ptr{Cvoid}, Ptr{Cuint}), buffer, count)

    funcs = ccall((:hb_draw_funcs_create, libharfbuzz), Ptr{Cvoid}, ())
    for (name, f) in (
        (:hb_draw_funcs_set_move_to_func, @cfunction(_move_to, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Cfloat, Cfloat,
             Ptr{Cvoid}))),
        (:hb_draw_funcs_set_line_to_func, @cfunction(_line_to, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Cfloat, Cfloat,
             Ptr{Cvoid}))),
        (:hb_draw_funcs_set_quadratic_to_func, @cfunction(_quadratic_to,
            Cvoid, (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Cfloat, Cfloat,
                    Cfloat, Cfloat, Ptr{Cvoid}))),
        (:hb_draw_funcs_set_cubic_to_func, @cfunction(_cubic_to, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Cfloat, Cfloat, Cfloat,
             Cfloat, Cfloat, Cfloat, Ptr{Cvoid}))),
        (:hb_draw_funcs_set_close_path_func, @cfunction(_close_path, Cvoid,
            (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}))),
    )
        ccall(Libdl.dlsym(libharfbuzz_handle, name), Cvoid,
              (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}),
              funcs, f, C_NULL, C_NULL)
    end

    outline = _Outline([], (0.0, 0.0), (0.0, 0.0))
    x = 0.0
    y = 0.0
    GC.@preserve outline for i in 1:count[]
        glyph = unsafe_load(infos, 5(i - 1) + 1)
        x_advance, y_advance, x_offset, y_offset =
            (unsafe_load(positions, 5(i - 1) + j) for j in 1:4)
        outline.pen = (x + x_offset, y + y_offset)
        ccall((:hb_font_draw_glyph, libharfbuzz), Cvoid,
              (Ptr{Cvoid}, Cuint, Ptr{Cvoid}, Ptr{Cvoid}),
              font, glyph, funcs, pointer_from_objref(outline))
        x += x_advance
        y += y_advance
    end

    ccall((:hb_draw_funcs_destroy, libharfbuzz), Cvoid, (Ptr{Cvoid},), funcs)
    ccall((:hb_buffer_destroy, libharfbuzz), Cvoid, (Ptr{Cvoid},), buffer)
    ccall((:hb_font_destroy, libharfbuzz), Cvoid, (Ptr{Cvoid},), font)
    ccall((:FT_Done_FreeType, libfreetype), Cint, (Ptr{Cvoid},), library[])
    # From 1/64 of a font unit to font units
    commands = [(kind, v ./ 64) for (kind, v) in outline.commands]
    return commands, Int(upem)
end

# Bounding box of the points of an outline (control points included, which
# can only make it larger than the ink, and never for Lato's "Numav.jl")
function _bounds(commands)
    xs = Float64[]
    ys = Float64[]
    for (_, v) in commands
        append!(xs, v[1:2:end])
        append!(ys, v[2:2:end])
    end
    return extrema(xs), extrema(ys)
end

# Adds an outline to the current path, scaled by `s`
function _add_outline(commands, s)
    for (kind, v) in commands
        p = s .* v
        if kind == :move
            move(Point(p[1], p[2]))
        elseif kind == :line
            line(Point(p[1], p[2]))
        elseif kind == :curve
            curve(Point(p[1], p[2]), Point(p[3], p[4]), Point(p[5], p[6]))
        else
            closepath()
        end
    end
end

# ---------------------------------------------------------------------------
# Logos

function draw_logo(file)
    Drawing(D + MARGIN, D + MARGIN, file)
    translate(MARGIN/2, D + MARGIN/2)
    scale(1, -1)
    draw_tetrahedron()
    finish()
end

function draw_horizontal_logo(file, commands, upem, text_color)
    s = FONT_SIZE * D / upem  # drawing units per font unit
    stroke = FAKE_BOLD * FONT_SIZE * D
    (xmin, xmax), (ymin, ymax) = _bounds(commands)
    # The capitals are centered on the tetrahedron. Their height is the
    # height of "N", the first glyph, whose outline ends at the first close.
    n_end = findfirst(c -> c[1] == :close, commands)
    cap_height = maximum(commands[i][2][2] for i in 1:n_end-1
                         if commands[i][1] != :close)
    baseline = (D - s * cap_height) / 2

    left = MARGIN/2 + D + GAP * D - s * xmin + stroke/2
    width = left + s * xmax + stroke/2 + MARGIN/2
    # The text may go below the tetrahedron ("j") or above it
    bottom = min(0.0, baseline + s * ymin - stroke/2)
    top = max(Float64(D), baseline + s * ymax + stroke/2)
    height = top - bottom + MARGIN

    Drawing(width, height, file)
    translate(MARGIN/2, top + MARGIN/2)
    scale(1, -1)
    draw_tetrahedron()

    translate(left - MARGIN/2, baseline)
    newpath()
    _add_outline(commands, s)
    sethue(text_color)
    setline(stroke)
    setlinejoin("miter")
    fillstroke()
    finish()
end

draw_logo("docs/src/assets/logo.svg")

commands, upem = _text_outline("Numav.jl", _download_font())
draw_horizontal_logo("docs/src/assets/logo-horizontal-lightmode.svg",
                     commands, upem, TEXT_LIGHTMODE)
draw_horizontal_logo("docs/src/assets/logo-horizontal-darkmode.svg",
                     commands, upem, TEXT_DARKMODE)
