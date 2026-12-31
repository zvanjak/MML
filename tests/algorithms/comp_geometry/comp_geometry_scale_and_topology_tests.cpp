///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///  Tests:       Computational geometry at any scale, and topology of its results     ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                         ///
///  License:     MIT License (see LICENSE.md)                                         ///
///////////////////////////////////////////////////////////////////////////////////////////
#include <catch2/catch_all.hpp>

#include "../../TestPrecision.h"

#ifndef MML_SINGLE_HEADER_INCLUDE
#include <mml/algorithms/ComputationalGeometry.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <random>
#include <vector>

using namespace MML;
using namespace MML::Testing;
using namespace MML::CompGeometry;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace MML::Tests::Algorithms::CompGeometry::ScaleAndTopologyTests {

namespace {
	const std::array<Real, 4> Scales{Real(1e-12), Real(1e-6), Real(1), Real(1e6)};
	const Real Tolerance = TOL(1e-10, 2e-4);

	Polygon2D Square(Real x, Real y, Real side, Real scale = 1) {
		return Polygon2D({{x * scale, y * scale}, {(x + side) * scale, y * scale},
			{(x + side) * scale, (y + side) * scale}, {x * scale, (y + side) * scale}});
	}

	Polygon2D Regular(int n, Real x, Real y, Real radius, Real angle) {
		std::vector<Point2Cartesian> points;
		for (int i = 0; i < n; i++) {
			const Real t = angle + 2 * Constants::PI * i / n;
			points.push_back({x + radius * std::cos(t), y + radius * std::sin(t)});
		}
		return Polygon2D(points);
	}

	Real TotalArea(const std::vector<Polygon2D>& polygons) {
		Real area = 0;
		for (const auto& polygon : polygons) area += polygon.Area();
		return area;
	}

	void CheckHull(const ConvexHull3D& hull, const std::vector<Point3Cartesian>& points) {
		REQUIRE(hull.NumFaces() == 2 * hull.NumVertices() - 4);
		REQUIRE(hull.neighbors.size() == hull.faces.size());
		int notReciprocal = 0, outside = 0, notContained = 0;
		for (int f = 0; f < hull.NumFaces(); f++) {
			const auto& face = hull.faces[f];
			for (int e = 0; e < 3; e++) {
				const int other = hull.neighbors[f][e];
				bool found = false;
				for (int k = 0; k < 3; k++)
					found = found || (hull.neighbors[other][k] == f
						&& hull.faces[other][k] == face[(e + 1) % 3] && hull.faces[other][(k + 1) % 3] == face[e]);
				if (!found) notReciprocal++;
			}
			for (const auto& p : points)
				if (RobustPredicates::Orientation3D(hull.vertices[face[0]], hull.vertices[face[1]], hull.vertices[face[2]], p) < 0)
					outside++;
		}
		for (const auto& p : points)
			if (!hull.Contains(p, 0) && !hull.Contains(p)) notContained++;
		CHECK(notReciprocal == 0);
		CHECK(outside == 0);
		CHECK(notContained == 0);
	}
}

TEST_CASE("Planar hulls, segments and polygons do not depend on the unit of length",
	"[ComputationalGeometry][scale]") {
	for (Real s : Scales) {
		CAPTURE(s);
		CHECK(ConvexHull2D::Compute(std::vector<Point2Cartesian>{{0, 0}, {s, 0}, {0, s}, {s / 4, s / 4}}).NumVertices() == 3);

		const auto crossing = SegmentLine2D({0, 0}, {2 * s, 2 * s}).Intersection(SegmentLine2D({0, 2 * s}, {2 * s, 0}));
		REQUIRE(crossing.type == SegmentIntersectionType::Point);
		CHECK_THAT(crossing.point.X() / s, WithinAbs(1, Tolerance));
		CHECK_THAT(crossing.point.Y() / s, WithinAbs(1, Tolerance));
		CHECK(SegmentLine2D({0, 0}, {2 * s, 0}).Intersection(SegmentLine2D({s, 0}, {s, s})).type == SegmentIntersectionType::Point);
		CHECK(SegmentLine2D({0, 0}, {2 * s, 0}).Intersection(SegmentLine2D({s, 0}, {3 * s, 0})).type == SegmentIntersectionType::Overlap);
		CHECK(SegmentLine2D({0, 0}, {2 * s, 0}).Intersection(SegmentLine2D({3 * s, 0}, {4 * s, 0})).type == SegmentIntersectionType::Collinear);
		CHECK_FALSE(SegmentLine2D({0, 0}, {2 * s, 0}).Intersects(SegmentLine2D({s, s / 10}, {s, s})));
		CHECK_FALSE(SegmentLine2D({0, 0}, {2 * s, 0}).Intersects(SegmentLine2D({0, s / 10}, {2 * s, s / 10})));
		CHECK_FALSE(SegmentLine2D({0, 0}, {2 * s, 0}).Intersects(SegmentLine2D({s, s / 10}, {s, s / 10})));

		CHECK(Square(0, 0, 1, s).IsConvex());
		CHECK_FALSE(Polygon2D({{0, 0}, {4 * s, 0}, {s, s}, {0, 4 * s}}).IsConvex());
		CHECK_THAT(Square(1, 2, 2, s).Centroid().X() / s, WithinAbs(2, Tolerance));
		CHECK_THAT(Square(1, 2, 2, s).Centroid().Y() / s, WithinAbs(3, Tolerance));

		const auto a = Square(0, 0, 2, s), b = Square(1, 1, 2, s);
		CHECK_THAT(TotalArea(PolygonOps::PolygonIntersectionApprox(a, b)) / (s * s), WithinAbs(1, Tolerance));
		CHECK_THAT(TotalArea(PolygonOps::PolygonUnionApprox(a, b)) / (s * s), WithinAbs(7, Tolerance));
		CHECK_THAT(TotalArea(PolygonOps::PolygonDifferenceApprox(a, b)) / (s * s), WithinAbs(3, Tolerance));
	}
}

TEST_CASE("Almost collinear segments that cross at a small angle still meet", "[ComputationalGeometry][scale]") {
	const Real h = TOL(1e-8, 1e-4);
	const auto result = SegmentLine2D({0, 0}, {4, h}).Intersection(SegmentLine2D({0, h}, {4, 0}));
	REQUIRE(result.type == SegmentIntersectionType::Point);
	CHECK_THAT(result.point.X(), WithinAbs(2, TOL(1e-6, 1e-2)));
}

TEST_CASE("Rays hit triangles of any size, with directions of any length", "[ComputationalGeometry][RayTriangle][scale]") {
	for (Real s : Scales)
		for (Real speed : Scales) {
			CAPTURE(s, speed);
			const Point3Cartesian v0(0, 0, 0), v1(4 * s, 0, 0), v2(0, 4 * s, 0);
			const auto hit = Intersections::IntersectRayTriangle({s, s, 2 * s}, Vector3Cartesian(0, 0, -speed), v0, v1, v2);
			REQUIRE(hit.hit);
			CHECK_THAT(hit.t * speed / s, WithinAbs(2, Tolerance));
			CHECK_THAT(hit.u, WithinAbs(0.25, Tolerance));
			CHECK_THAT(hit.v, WithinAbs(0.25, Tolerance));
			CHECK_FALSE(Intersections::IntersectRayTriangle({s, s, 2 * s}, Vector3Cartesian(speed, speed, 0), v0, v1, v2).hit);
			CHECK_FALSE(Intersections::IntersectRayTriangle({3 * s, 3 * s, 2 * s}, Vector3Cartesian(0, 0, -speed), v0, v1, v2).hit);
			CHECK(Intersections::IntersectRayTriangle({s, s, 2 * s}, Vector3Cartesian(0, 0, -speed), v0, v1, v2, true).hit);
			CHECK_FALSE(Intersections::IntersectRayTriangle({s, s, 2 * s}, Vector3Cartesian(0, 0, -speed), v0, v2, v1, true).hit);
		}
}

TEST_CASE("Convexity needs a single turn around", "[Polygon2D][IsConvex]") {
	Polygon2D pentagram;
	for (int i = 0; i < 5; i++) pentagram.AddVertex(Regular(5, 0, 0, 1, 0)[2 * i % 5]);
	CHECK_FALSE(pentagram.IsConvex());
	CHECK(Regular(5, 0, 0, 1, 0).IsConvex());
	CHECK(Regular(100, 3, -4, 1, Real(0.3)).IsConvex());
	auto clockwise = Square(0, 0, 1);
	clockwise.Reverse();
	CHECK(clockwise.IsConvex());
	CHECK(Polygon2D({{0, 0}, {1, 0}, {2, 0}, {2, 0}, {2, 2}, {0, 2}, {0, 1}}).IsConvex()); // points on edges, one repeated
	CHECK_FALSE(Polygon2D({{0, 0}, {1, 1}, {2, 2}}).IsConvex());                            // no area
	CHECK_FALSE(Polygon2D({{0, 0}, {3, 0}, {2, 0}, {2, 2}, {0, 2}}).IsConvex());            // spike
	CHECK_FALSE(Polygon2D({{0, 0}, {0, 0}, {1, 1}}).IsConvex());
}

TEST_CASE("Area and centroid keep their digits far from the origin", "[Polygon2D][scale]") {
	const Real offset = TOL(1e8, 4096), side = Real(0.125);
	const auto square = Square(offset, -offset, side);
	CHECK_THAT(square.SignedArea(), WithinRel(side * side, Tolerance));
	CHECK(square.IsCounterClockwise());
	CHECK_THAT(square.Centroid().X() - offset, WithinAbs(side / 2, side / 100));
	CHECK_THAT(square.Centroid().Y() + offset, WithinAbs(side / 2, side / 100));
	CHECK_THROWS_AS(Polygon2D({{0, 0}, {1, 1}, {3, 3}}).Centroid(), GeometryError);
	CHECK_THROWS_AS(Polygon2D({{1, 1}, {1, 1}, {1, 1}}).Centroid(), GeometryError);
}

TEST_CASE("Clipping accepts either orientation of the clip region", "[ComputationalGeometry][PolygonClipping]") {
	auto region = Square(1, 1, 2);
	region.Reverse();
	CHECK_THAT(PolygonOps::ClipPolygon(Square(0, 0, 2), region).Area(), WithinAbs(1, Tolerance));
	CHECK(PolygonOps::ClipPolygon(Square(0, 0, 1), Square(1, 0, 1)).NumVertices() == 0); // only a common edge

	// One convex polygon is enough for the exact intersection, whichever it is
	const Polygon2D corner({{0, 0}, {4, 0}, {4, 1}, {1, 1}, {1, 4}, {0, 4}});
	CHECK_THAT(TotalArea(PolygonOps::PolygonIntersectionApprox(corner, Square(0, 0, 2))), WithinAbs(3, Tolerance));
	CHECK_THAT(TotalArea(PolygonOps::PolygonIntersectionApprox(Square(0, 0, 2), corner)), WithinAbs(3, Tolerance));
	CHECK_THAT(TotalArea(PolygonOps::PolygonDifferenceApprox(corner, Square(0, 0, 2))), WithinAbs(4, Tolerance));
}

TEST_CASE("Unions and differences of convex polygons are exact", "[ComputationalGeometry][BooleanOps]") {
	SECTION("Known areas") {
		CHECK(PolygonOps::PolygonUnionApprox(Square(0, 0, 1), Square(5, 5, 1)).size() == 2);
		CHECK_THAT(TotalArea(PolygonOps::PolygonDifferenceApprox(Square(0, 0, 4), Square(1, 1, 2))), WithinAbs(12, Tolerance));
		CHECK(PolygonOps::PolygonDifferenceApprox(Square(1, 1, 2), Square(0, 0, 4)).empty());
		CHECK_THAT(TotalArea(PolygonOps::PolygonDifferenceApprox(Square(0, 0, 1), Square(5, 5, 1))), WithinAbs(1, Tolerance));
		CHECK_THAT(TotalArea(PolygonOps::PolygonUnionApprox(Square(0, 0, 2), Square(0, 0, 2))), WithinAbs(4, Tolerance));
		CHECK_THAT(TotalArea(PolygonOps::PolygonUnionApprox(Square(0, 0, 4), Square(1, 1, 2))), WithinAbs(16, Tolerance));
	}
	SECTION("Inclusion and exclusion on a grid, where edges and vertices often coincide") {
		for (int x = -4; x <= 4; x++)
			for (int y = -4; y <= 4; y++)
				for (int side = 1; side <= 4; side++)
					for (bool clockwise : {false, true}) {
						const auto a = Square(0, 0, 3);
						auto b = Square(Real(x), Real(y), Real(side));
						if (clockwise) b.Reverse();
						const Real common = TotalArea(PolygonOps::PolygonIntersectionApprox(a, b));
						const Real width = Real(std::max(0, std::min(3, x + side) - std::max(0, x)));
						const Real height = Real(std::max(0, std::min(3, y + side) - std::max(0, y)));
						REQUIRE_THAT(common, WithinAbs(width * height, Tolerance));
						REQUIRE_THAT(TotalArea(PolygonOps::PolygonUnionApprox(a, b)), WithinAbs(9 + side * side - common, Tolerance));
						REQUIRE_THAT(TotalArea(PolygonOps::PolygonDifferenceApprox(a, b)), WithinAbs(9 - common, Tolerance));
					}
	}
	SECTION("Inclusion and exclusion for random polygons") {
		std::mt19937 random(7);
		std::uniform_real_distribution<double> unit(0, 1);
		const auto next = [&] { return static_cast<Real>(unit(random)); };
		for (int i = 0; i < 300; i++) {
			const auto a = Regular(3 + i % 9, next(), next(), Real(0.2) + next(), 6 * next());
			const auto b = Regular(3 + i % 7, next(), next(), Real(0.2) + next(), 6 * next());
			const Real common = TotalArea(PolygonOps::PolygonIntersectionApprox(a, b));
			const auto joined = PolygonOps::PolygonUnionApprox(a, b);
			REQUIRE_THAT(TotalArea(joined), WithinAbs(a.Area() + b.Area() - common, Tolerance));
			REQUIRE(joined.size() == (common > 0 ? 1u : 2u));
			REQUIRE_THAT(TotalArea(PolygonOps::PolygonDifferenceApprox(a, b)), WithinAbs(a.Area() - common, Tolerance));
		}
	}
}

TEST_CASE("Spatial hulls have corners only, outward faces and reciprocal neighbors", "[ComputationalGeometry][ConvexHull3D][topology]") {
	std::mt19937 random(3);
	std::uniform_real_distribution<double> unit(-1, 1);
	const auto next = [&] { return static_cast<Real>(unit(random)); };

	SECTION("Grid with many points on edges and faces") {
		for (Real s : Scales)
			for (int seed = 0; seed < 5; seed++) {
				CAPTURE(s, seed);
				std::vector<Point3Cartesian> points;
				for (int i = 0; i < 125; i++)
					points.push_back({(i % 5) * s, (i / 5 % 5) * s, (i / 25) * s});
				std::shuffle(points.begin(), points.end(), random);
				const auto hull = ConvexHull3DComputer::Compute(points);
				CHECK(hull.NumVertices() == 8);
				CheckHull(hull, points);
				CHECK_THAT(hull.Volume() / (s * s * s), WithinRel(Real(64), Tolerance));
				CHECK_THAT(hull.SurfaceArea() / (s * s), WithinRel(Real(96), Tolerance));
				CHECK_THAT(hull.Centroid().X() / s, WithinAbs(2, Tolerance));
			}
	}
	SECTION("Random points in a ball and on a sphere") {
		for (bool onSphere : {false, true}) {
			std::vector<Point3Cartesian> points;
			while (points.size() < 300) {
				const Real x = next(), y = next(), z = next();
				const Real r = std::sqrt(x * x + y * y + z * z);
				if (r > 1 || r < Real(0.1)) continue;
				points.push_back(onSphere ? Point3Cartesian(x / r, y / r, z / r) : Point3Cartesian(x, y, z));
			}
			const auto hull = ConvexHull3DComputer::Compute(points);
			if (onSphere) CHECK(hull.NumVertices() == 300);
			CheckHull(hull, points);
		}
	}
	SECTION("Small coordinates on a grid, with duplicates and coplanar points") {
		std::uniform_int_distribution<int> digit(0, 2);
		for (int round = 0; round < 200; round++) {
			std::vector<Point3Cartesian> points;
			for (int i = 0; i < 4 + round % 12; i++)
				points.push_back({Real(digit(random)), Real(digit(random)), Real(digit(random))});
			const auto hull = ConvexHull3DComputer::Compute(points);
			if (hull.NumFaces() > 0) CheckHull(hull, points);
			else for (const auto& p : points) CHECK(hull.Contains(p));
		}
	}
	SECTION("More points than fit a quadratic iteration count in an int") {
		std::vector<Point3Cartesian> points;
		for (int i = 0; i < 60000; i++) points.push_back({next(), next(), next()});
		CHECK(ConvexHull3DComputer::Compute(points).Volume() > Real(7.9));
	}
}

TEST_CASE("Measurements of spatial hulls", "[ComputationalGeometry][ConvexHull3D]") {
	SECTION("The centroid is the center of mass") {
		const auto pyramid = ConvexHull3DComputer::Compute({{1, 1, 0}, {-1, 1, 0}, {-1, -1, 0}, {1, -1, 0}, {0, 0, 4}});
		CHECK_THAT(pyramid.Centroid().Z(), WithinAbs(1, Tolerance));
		CHECK_THAT(pyramid.Centroid().X(), WithinAbs(0, Tolerance));
	}
	SECTION("The volume does not depend on the position") {
		const Real d = TOL(1e8, 4096);
		const auto cube = ConvexHull3DComputer::Compute({{d, d, d}, {d + 1, d, d}, {d, d + 1, d}, {d + 1, d + 1, d},
			{d, d, d + 1}, {d + 1, d, d + 1}, {d, d + 1, d + 1}, {d + 1, d + 1, d + 1}});
		CHECK_THAT(cube.Volume(), WithinAbs(1, Tolerance));
	}
	SECTION("The tolerance of Contains is a distance") {
		const Real s = Real(1e-3);
		const auto cube = ConvexHull3DComputer::Compute({{0, 0, 0}, {s, 0, 0}, {0, s, 0}, {s, s, 0},
			{0, 0, s}, {s, 0, s}, {0, s, s}, {s, s, s}});
		CHECK_FALSE(cube.Contains({s + s / 50, s / 2, s / 2}));
		CHECK(cube.Contains({s + s / 50, s / 2, s / 2}, s / 25));
		CHECK(cube.Contains({s / 2, s / 2, s / 2}, 0));
	}
}

TEST_CASE("Hulls without volume", "[ComputationalGeometry][ConvexHull3D][EdgeCase]") {
	SECTION("Coplanar points give their polygon with two sides, in any plane") {
		const std::array<std::array<Real, 3>, 4> slopes{{{0, 0, 1}, {0, 1, 0}, {1, 0, 0}, {1, 1, 1}}};
		for (const auto& n : slopes) {
			std::vector<Point3Cartesian> points;
			for (int i = 0; i <= 3; i++)
				for (int j = 0; j <= 3; j++) {
					const Real u = Real(i), v = Real(j);
					if (n[2] != 0) points.push_back({u, v, 5 - n[0] * u - n[1] * v});
					else if (n[1] != 0) points.push_back({u, 5, v});
					else points.push_back({5, u, v});
				}
			const auto hull = ConvexHull3DComputer::Compute(points);
			CHECK(hull.IsFlat());
			CHECK(hull.NumVertices() == 4);
			CheckHull(hull, points);
			CHECK_THAT(hull.SurfaceArea(), WithinRel(18 * std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]), Tolerance));
			CHECK_THAT(hull.Volume(), WithinAbs(0, Tolerance));
			const auto center = hull.Centroid();
			CHECK(hull.Contains(center, TOL(1e-10, 1e-4)));
			CHECK_FALSE(hull.Contains({center.X() + n[0], center.Y() + n[1], center.Z() + n[2]}));
			// Outside the polygon, in its plane
			CHECK_FALSE(hull.Contains(points[15] + Vector3Cartesian(points[0], points[15])));
		}
	}
	SECTION("Three points") {
		const auto hull = ConvexHull3DComputer::Compute({{0, 0, 1}, {3, 0, 1}, {0, 3, 1}});
		CHECK(hull.NumFaces() == 2);
		CHECK_THAT(hull.Centroid().X(), WithinAbs(1, Tolerance));
		CHECK(hull.Contains({1, 1, 1}));
		CHECK_FALSE(hull.Contains({2, 2, 1}));
	}
	SECTION("Segment, point and nothing") {
		const auto segment = ConvexHull3DComputer::Compute({{1, 1, 1}, {0, 0, 0}, {3, 3, 3}, {2, 2, 2}, {3, 3, 3}});
		CHECK(segment.NumVertices() == 2);
		CHECK(segment.NumFaces() == 0);
		CHECK(segment.Contains({2, 2, 2}));
		CHECK_FALSE(segment.Contains({4, 4, 4}));
		CHECK_FALSE(segment.Contains({1, 0, 0}));
		CHECK_THAT(segment.Centroid().Y(), WithinAbs(1.5, Tolerance));
		const auto point = ConvexHull3DComputer::Compute({{1, 2, 3}, {1, 2, 3}});
		CHECK(point.NumVertices() == 1);
		CHECK(point.Contains({1, 2, 3}));
		CHECK_FALSE(point.Contains({1, 2, 4}));
		CHECK_FALSE(ConvexHull3DComputer::Compute({}).Contains({0, 0, 0}));
	}
	SECTION("Nonfinite coordinates") {
		CHECK_THROWS_AS(ConvexHull3DComputer::Compute({{0, 0, std::numeric_limits<Real>::quiet_NaN()}}), GeometryError);
	}
}

TEST_CASE("Voronoi cells list all their vertices counter-clockwise", "[ComputationalGeometry][Voronoi][topology]") {
	std::mt19937 random(1);
	std::uniform_real_distribution<double> unit(0, 1);
	int incomplete = 0, broken = 0, clockwise = 0, wrongArea = 0, bounded = 0;
	for (int round = 0; round < 60; round++) {
		std::vector<Point2Cartesian> sites;
		for (int i = 0; i < 20; i++)
			sites.push_back({static_cast<Real>(unit(random)), static_cast<Real>(unit(random))});
		const auto diagram = Voronoi::ComputeVoronoi(sites);
		const auto mesh = Triangulation::ComputeDelaunay(sites);
		for (int s = 0; s < 20; s++) {
			const auto& cell = diagram.cells[s];
			const auto count = std::count_if(mesh.triangles.begin(), mesh.triangles.end(), [&](const auto& t) {
				return std::find(t.begin(), t.end(), s) != t.end();
			});
			if (static_cast<std::ptrdiff_t>(cell.size()) != count) incomplete++;
			// Consecutive vertices are the ends of a finite edge of the site
			for (std::size_t i = 0; i + (diagram.cellIsInfinite[s] ? 1 : 0) < cell.size(); i++) {
				const int from = cell[i], to = cell[(i + 1) % cell.size()];
				if (std::none_of(diagram.edges.begin(), diagram.edges.end(), [&](const VoronoiEdge& e) {
					return (e.site1 == s || e.site2 == s) && ((e.v1 == from && e.v2 == to) || (e.v1 == to && e.v2 == from));
				})) broken++;
			}
			if (diagram.cellIsInfinite[s]) continue;
			bounded++;
			const auto polygon = diagram.GetCell(s);
			if (!polygon.IsCounterClockwise()) clockwise++;
			auto box = polygon.getBoundingBox();
			const Real area = diagram.GetClippedCell(s, box.minX - 1, box.minY - 1, box.maxX + 1, box.maxY + 1).Area();
			if (std::abs(polygon.SignedArea() - area) > TOL(1e-8, 1e-2) * area) wrongArea++;
		}
	}
	CHECK(bounded > 100);
	CHECK(incomplete == 0);
	CHECK(broken == 0);
	CHECK(clockwise == 0);
	CHECK(wrongArea == 0);
}

TEST_CASE("The smallest enclosing circle handles many points", "[ComputationalGeometry][MinimumEnclosingCircle]") {
	std::mt19937 random(5);
	std::uniform_real_distribution<double> unit(-1, 1);
	std::vector<Point2Cartesian> points{{3, 4}, {-3, -4}};
	while (points.size() < 300000)
		points.push_back({static_cast<Real>(unit(random)), static_cast<Real>(unit(random))});
	const auto circle = Circles::MinimumEnclosingCircle(points);
	CHECK_THAT(circle.Radius(), WithinAbs(5, Tolerance));
	CHECK_THAT(circle.Center().X(), WithinAbs(0, Tolerance));
}

} // namespace MML::Tests::Algorithms::CompGeometry::ScaleAndTopologyTests
