
using GeometryBasics, Distances

# ============================================================
# I/O UTILITIES
# ============================================================

"""
Read 2D points from a CSV file.

Expected format per line:
    x,y

- Empty lines are ignored
- Lines starting with `#` are treated as comments
"""
function read_points(filename::AbstractString):: Vector{Point2f}
    points = Point2f[]

    open(filename, "r") do io
        for line in eachline(io)
            line = strip(line)

            isempty(line) && continue
            startswith(line, "#") && continue

            fields = split(line, ",")
            length(fields) == 2 || (@warn "Skipping malformed line: $line"; continue)

            try
                x = parse(Float32, fields[1])
                y = parse(Float32, fields[2])
                push!(points, Point2f(x, y))
            catch err
                @warn "Skipping line due to parse error" line exception=err
            end
        end
    end

    return points
end


"Print points one per line."
function print_points(points::Vector{Point2f})::Nothing
    for p in points
        println(p)
    end
end

# ============================================================
# LOW-LEVEL GEOMETRY PRIMITIVES (internal)
# ============================================================

@inline function swap_elements!(v::Vector, i::Int, j::Int)
    v[i], v[j] = v[j], v[i]
end

"""
Return:
- `+1` if p0 → p1 → p2 is a left turn
- `-1` if right turn
- `0` if colinear
"""
@inline function area_sign(p0::Point2f, p1::Point2f, p2::Point2f)
    area2 = (p1[1] - p0[1]) * (p2[2] - p0[2]) -
            (p2[1] - p0[1]) * (p1[2] - p0[2])
    area2 > 0 ? 1 : area2 < 0 ? -1 : 0
end

@inline is_left(a::Point2f, b::Point2f, c::Point2f) =
    area_sign(a, b, c) > 0

"""
@inline function dist2(p::Point2f, q::Point2f)
    dx = p[1] - q[1]
    dy = p[2] - q[2]
    dx*dx + dy*dy
end
"""

@inline function is_colinear(p, q, r; atol=1f-6)
    abs(area_sign(p, q, r)) ≤ atol
end

# ============================================================
# PREPROCESSING: PIVOT, SORTING, COLINEAR FILTERING
# ============================================================

"""
Swap the rightmost lowest point into index 1.
It will be used as the pivot for sorting by polar angle.
"""
function find_rightmost_lowest_point!(points::Vector{Point2f}):: Vector{Point2f}
    isempty(points) && throw(ArgumentError("Points vector is empty"))

    idx = 1
    for i in 2:length(points)
        if (points[i][2] < points[idx][2]) ||
           (points[i][2] == points[idx][2] && points[i][1] > points[idx][1])
            idx = i
        end
    end

    swap_elements!(points, 1, idx)
    return points
end

@inline function polar_less(p::Point2f, q::Point2f, p0::Point2f)
    vp_x = p[1] - p0[1]
    vp_y = p[2] - p0[2]
    vq_x = q[1] - p0[1]
    vq_y = q[2] - p0[2]

    cross = vp_x * vq_y - vp_y * vq_x

    abs(cross) > 1f-6 ?
        cross > 0 :
        sqeuclidean(p, p0) < sqeuclidean(q, p0)
end

"""
Sort in place points[2:end] by polar angle around the pivot point.
"""
function sort_by_polar_angle!(points::Vector{Point2f})
    n = length(points)
    n ≤ 2 && return points

    p0 = points[1]

    # Insertion sort for clarity
    for i in 3:n
        key = points[i]
        j = i - 1
        while j ≥ 2 && polar_less(key, points[j], p0)
            points[j+1] = points[j]
            j -= 1
        end
        points[j+1] = key
    end

    return points
end

"""
Remove colinear points w.r.t. points[1], keeping only the farthest.
"""
function filter_colinear_points!(points::Vector{Point2f})
    n = length(points)
    n < 3 && return points

    p0 = points[1]
    write_idx = 2
    i = 2

    while i ≤ n
        j = i + 1
        while j ≤ n && is_colinear(p0, points[i], points[j])
            j += 1
        end

        max_idx = i
        max_d2 = sqeuclidean(points[i], p0)
        for k in i+1:j-1
            d2 = sqeuclidean(points[k], p0)
            if d2 > max_d2
                max_d2 = d2
                max_idx = k
            end
        end

        points[write_idx] = points[max_idx]
        write_idx += 1
        i = j
    end

    resize!(points, write_idx - 1)
    return points
end

# ============================================================
# PUBLIC API: GRAHAM SCAN
# ============================================================

"""
    convex_hull_graham(points::Vector{Point2f}) -> Vector{Point2f}

Compute the convex hull using Graham's scan.

Returns hull vertices in counterclockwise order.
"""
function convex_hull_graham(points::Vector{Point2f})
    length(points) ≤ 2 && return copy(points)

    pts = copy(points)

    find_rightmost_lowest_point!(pts)
    sort_by_polar_angle!(pts)
    filter_colinear_points!(pts)

    length(pts) ≤ 2 && return pts

    hull = Point2f[pts[1], pts[2]]

    for i in 3:length(pts)
        while length(hull) ≥ 2 &&
              area_sign(hull[end-1], hull[end], pts[i]) ≤ 0
            pop!(hull)
        end
        push!(hull, pts[i])
    end

    return hull
end

