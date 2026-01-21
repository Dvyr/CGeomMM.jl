using GeometryBasics
using CairoMakie

# ============================================================
# PLOTTING UTILITIES
# ============================================================

"""
Define the bounding box that contains all given points.
"""
function bounding_box(points::Vector{Point2f})
    xs = getindex.(points, 1)
    ys = getindex.(points, 2)
    return minimum(xs), maximum(xs), minimum(ys), maximum(ys)
end

#===========================================================#
# PLOTTING API
#===========================================================#
"""
    plot_points(points::Vector{Point2f}; kwargs...) -> Figure

Plot 2D points.
"""
function plot_points(points::Vector{Point2f};
    color=:black,
    markersize=6,
    axis=true)

    fig = Figure()
    ax = Axis(fig[1,1])

    scatter!(ax, getindex.(points,1), getindex.(points,2);
    color=color,
    markersize=markersize)

    axis || hidespines!(ax)

    return fig
end

"""
    plot_polygon(points; closed=true)

    Plot a polygon or polyline.
"""
function plot_polygon(points::Vector{Point2f};
                      closed=true,
                      linewidth=2,
                      color=:blue)

    fig = Figure()
    ax = Axis(fig[1,1])

    xs = getindex.(points, 1)
    ys = getindex.(points, 2)

    if closed
        xs = vcat(xs, xs[1])
        ys = vcat(ys, ys[1])
    end

    lines!(ax, xs, ys;
           linewidth=linewidth,
           color=color)

    return fig
end

"""
    plot_convex_hull(points, hull)

Plot points and convex hull together.
"""
function plot_convex_hull(points::Vector{Point2f},
                           hull::Vector{Point2f})

    fig = Figure()
    ax = Axis(fig[1,1])

    scatter!(ax,
             getindex.(points,1),
             getindex.(points,2),
             color=:black)

    xs = getindex.(hull,1)
    ys = getindex.(hull,2)

    lines!(ax,
           vcat(xs, xs[1]),
           vcat(ys, ys[1]),
           color=:red,
           linewidth=2)

    return fig
end

"""
    save_figure(fig, filename)

Save figure to SVG, PDF, or PNG.
"""
function save_figure(fig::Figure, filename::AbstractString)
    save(filename, fig)
end