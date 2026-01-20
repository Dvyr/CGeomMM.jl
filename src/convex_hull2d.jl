using GeometryBasics
using DataStructures

"""
    read_points(filename::AbstractString) -> Vector{Point2f}

Read 2D points from a CSV file.

Expected format per line:
    x,y

- Empty lines are ignored
- Lines starting with `#` are treated as comments
"""
function read_points(filename::AbstractString)
    points = Vector{Point2f}() 

    open(filename, "r") do io
        for line in eachline(io)
            line = strip(line)

            isempty(line) && continue
            startswith(line, "#") && continue

            fields = split(line, ",")

            if length(fields) != 2
                @warn "Skipping malformed line (expected 2 columns): $line"
                continue
            end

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

"Print the points in a readable format."
function print_points(points)
    for p in points
        println("Point: ($p)")
    end
end

function swap_elements!(points::Vector{T}, index1::Int, index2::Int) where T
    if index1 < 1 || index2 < 1 || index1 > length(points) || index2 > length(points)
        throw(ArgumentError("Invalid indices"))
    end

    temp = points[index1]
    points[index1] = points[index2]
    points[index2] = temp
end

"""
Find the rightmost lowest point and swaps with 1st.
The lowest point has the min y-coord, and amongst those, the
max x-coord: so it is rightmost among the lowest.
"""
function find_rightmost_lowest_point!(points::Vector{Point2f})
    if isempty(points)
        throw(ArgumentError("Points vector is empty"))
    end

    rightmost_lowest_index = 1
    for i in 2:length(points)
        if (points[i][2] < points[rightmost_lowest_index][2]) ||
           (points[i][2] == points[rightmost_lowest_index][2] && points[i][1] > points[rightmost_lowest_index][1])
            rightmost_lowest_index = i
        end
    end

    # Swap the found point with the first point
    # println("Rightmost lowest point found at index $rightmost_lowest_index: $(points[rightmost_lowest_index])")
    swap_elements!(points, 1, rightmost_lowest_index)
    return points
end

"Return area sign of triangle p0,p1,p2."
function area_sign(p0::Point2f, p1::Point2f, p2::Point2f)
    area2 = (p1[1] - p0[1]) * (p2[2] - p0[2]) - (p2[1] - p0[1]) * (p1[2] - p0[2])
    if area2 > 0
        return 1
    elseif area2 < 0
        return -1
    else
        return 0
    end
end

"""
Return true iff c is strictly to the left of the directed
line through a to b.
"""
function is_left(a::Point2f, b::Point2f, c::Point2f)
    return area_sign(a, b, c) > 0
end

@inline function dist2(p::Point2f, q::Point2f)
    dx = p[1] - q[1]
    dy = p[2] - q[2]
    dx*dx + dy*dy
end

@inline function polar_less(p::Point2f, q::Point2f, p0::Point2f)
    vp_x = p[1] - p0[1]
    vp_y = p[2] - p0[2]
    vq_x = q[1] - p0[1]
    vq_y = q[2] - p0[2]

    cross = vp_x * vq_y - vp_y * vq_x

    if abs(cross) > 1f-6
        return cross > 0
    else
        # same direction → sort by distance
        return dist2(p, p0) < dist2(q, p0)
    end
end

"""
    sort_by_polar_angle!(points::Vector{Point2f})

Sort points[2:end] in-place by polar angle around points[1].
For equal angles, points are ordered by increasing distance.

Uses a simple insertion sort for clarity.
"""
function sort_by_polar_angle!(points::Vector{Point2f})
    n = length(points)
    n ≤ 2 && return points

    p0 = points[1]

    # Insertion sort on indices 2:n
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



@inline function is_colinear(p, q, r; atol=1f-6)
    abs(area_sign(p, q, r)) ≤ atol
end

"""
    filter_colinear_points!(points::Vector{Point2f})

Remove colinear points with respect to `points[1]` in place.
For each colinear direction, only the farthest point is retained.

Assumes points are already ordered so that colinear points are consecutive.
"""
function filter_colinear_points!(points::Vector{Point2f})
    n = length(points)
    n < 3 && return points

    p0 = points[1]

    write_idx = 2
    i = 2

    while i ≤ n
        j = i + 1

        # find maximal colinear segment [i, j-1]
        while j ≤ n && is_colinear(p0, points[i], points[j])
            j += 1
        end

        # find farthest point in this segment
        max_idx = i
        max_d2 = dist2(points[i], p0)

        for k in i+1:j-1
            d2 = dist2(points[k], p0)
            if d2 > max_d2
                max_d2 = d2
                max_idx = k
            end
        end

        # keep only the farthest point
        points[write_idx] = points[max_idx]
        write_idx += 1

        i = j
    end

    resize!(points, write_idx - 1)
    return points
end

"""
    convex_hull_graham(points::Vector{Point2f}) -> Vector{Point2f}

Compute the convex hull of a 2D point set using Graham's scan.

- Returns hull vertices in counterclockwise order
- First point is the pivot (rightmost lowest point)
- Colinear interior points are removed
"""
function convex_hull_graham(points::Vector{Point2f})
    n = length(points)

    # Trivial cases
    n ≤ 2 && return copy(points)

    # Work on a copy to avoid mutating input
    pts = copy(points)

    # 1. Choose pivot
    find_rightmost_lowest_point!(pts)

    # 2. Sort by polar angle around pivot
    sort_by_polar_angle!(pts)

    # 3. Remove colinear points along same ray
    filter_colinear_points!(pts)

    # If hull is degenerate after filtering
    length(pts) ≤ 2 && return pts

    # 4. Initialize hull stack
    hull = Vector{Point2f}()
    push!(hull, pts[1])
    push!(hull, pts[2])

    # 5. Main Graham scan loop
    for i in 3:length(pts)
        while length(hull) ≥ 2 &&
              area_sign(hull[end-1], hull[end], pts[i]) ≤ 0
            pop!(hull)
        end
        push!(hull, pts[i])
    end

    return hull
end
