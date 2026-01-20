using CGeomMM
using Test
using GeometryBasics
using DataStructures

@testset "CGeomMM.jl" begin
    @testset "read_points_from_csv" begin
        # Create a temporary CSV file for testing
        temp_filename = tempname() * ".csv"
        open(temp_filename, "w") do io
            write(io, """
            # This is a comment
            1.0,2.0
            3.0,4.0

            5.0,6.0
            123ala, bela34
            7.0,8.0
            """)
        end

        points = read_points(temp_filename)
        # print_points(points)
        @test length(points) == 4
        @test points[1] == Point2f(1.0, 2.0)
        @test points[2] == Point2f(3.0, 4.0)
        @test points[3] == Point2f(5.0, 6.0)
        @test points[4] == Point2f(7.0, 8.0)

        # Clean up temporary file
        rm(temp_filename)

        # Test swap_elements!
        pts = [Point2f(1.0, 2.0), Point2f(3.0, 4.0), Point2f(5.0, 6.0)]
        CGeomMM.swap_elements!(pts, 1, 3)
        @test pts[1] == Point2f(5.0, 6.0)
        @test pts[3] == Point2f(1.0, 2.0)
    end
    @testset "point geometry tests" begin
        # Test find_rightmost_lowest_point!
        points = [Point2f(1.0, 2.0), Point2f(3.0, 1.0), Point2f(2.0, 1.0), Point2f(4.0, 3.0)]

        CGeomMM.find_rightmost_lowest_point!(points)
        @test points[1] == Point2f(3.0, 1.0)
        # Test is_left function
        p0 = Point2f(0.0, 0.0)
        p1 = Point2f(1.0, 1.0)
        @test CGeomMM.is_left(p0, p1, Point2f(0.0, 1.0)) == true
        @test CGeomMM.is_left(p0, p1, Point2f(1.0, 0.0)) == false
    end
end
