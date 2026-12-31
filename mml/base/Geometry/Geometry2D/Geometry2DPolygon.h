///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Geometry2DPolygon.h                                                 ///
///  Description: 2D Polygon class with computational geometry operations            ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                        ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_GEOMETRY_2D_POLYGON_H
#define MML_GEOMETRY_2D_POLYGON_H

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <vector>

#include <mml/MMLBase.h>
#include <mml/base/Vector/VectorTypes2D.h>
#include <mml/base/Geometry/Geometry.h>
#include <mml/base/Geometry/Geometry2D/Geometry2DLines.h>
#include <mml/base/Geometry/Geometry2D/Geometry2DTriangle.h>
#include <mml/base/Geometry/GeometryBase/GeometryPredicates.h>

namespace MML
{
	/// @brief 2D polygon defined by an ordered sequence of vertices
	/// @details Professional computational geometry polygon class supporting
	///          simple and convex polygons. Provides comprehensive operations
	///          including area (shoelace formula), centroid, bounding box,
	///          point containment (ray casting and winding number), convexity test,
	///          simplicity test, and basic triangularization.
	class Polygon2D
	{
	private:
		std::vector<Point2Cartesian> _vertices;

		static bool InSegmentBounds(const Point2Cartesian& point,
			const Point2Cartesian& first, const Point2Cartesian& second)
		{
			return point.X() >= std::min(first.X(), second.X()) && point.X() <= std::max(first.X(), second.X())
				&& point.Y() >= std::min(first.Y(), second.Y()) && point.Y() <= std::max(first.Y(), second.Y());
		}

		static bool SegmentsIntersect(const Point2Cartesian& p1, const Point2Cartesian& p2,
		                              const Point2Cartesian& p3, const Point2Cartesian& p4)
		{
			if (std::max(p1.X(), p2.X()) < std::min(p3.X(), p4.X())
				|| std::max(p3.X(), p4.X()) < std::min(p1.X(), p2.X())
				|| std::max(p1.Y(), p2.Y()) < std::min(p3.Y(), p4.Y())
				|| std::max(p3.Y(), p4.Y()) < std::min(p1.Y(), p2.Y()))
				return false;
			const int d1 = detail::GeometryOrientation2D::Sign(p1, p2, p3);
			const int d2 = detail::GeometryOrientation2D::Sign(p1, p2, p4);
			const int d3 = detail::GeometryOrientation2D::Sign(p3, p4, p1);
			const int d4 = detail::GeometryOrientation2D::Sign(p3, p4, p2);
			return (d1 * d2 < 0 && d3 * d4 < 0)
				|| (d1 == 0 && InSegmentBounds(p3, p1, p2))
				|| (d2 == 0 && InSegmentBounds(p4, p1, p2))
				|| (d3 == 0 && InSegmentBounds(p1, p3, p4))
				|| (d4 == 0 && InSegmentBounds(p2, p3, p4));
		}

	public:
		/// @brief Default constructor - creates empty polygon
		Polygon2D() {}
		
		/// @brief Constructs polygon from vector of vertices
		/// @param vertices The vertices in order
		Polygon2D(const std::vector<Point2Cartesian>& vertices) : _vertices(vertices) {}
		
		/// @brief Constructs polygon from initializer list
		/// @param list The vertices in order
		Polygon2D(std::initializer_list<Point2Cartesian> list) : _vertices(list) {}

		/// @brief Gets the number of vertices
		int NumVertices() const { return static_cast<int>(_vertices.size()); }
		
		/// @brief Gets const reference to vertices vector
		const std::vector<Point2Cartesian>& Vertices() const { return _vertices; }
		/// @brief Gets mutable reference to vertices vector
		std::vector<Point2Cartesian>& Vertices() { return _vertices; }
		
		/// @brief Index operator for vertex access (const)
		const Point2Cartesian& operator[](int i) const { return _vertices[i]; }
		/// @brief Index operator for vertex access (mutable)
		Point2Cartesian& operator[](int i) { return _vertices[i]; }
		
		/// @brief Gets vertex by index with bounds checking
		/// @throws VectorAccessBoundsError if index out of range
		const Point2Cartesian& Vertex(int i) const { 
			if (i < 0 || i >= NumVertices())
				throw VectorAccessBoundsError("Polygon2D::Vertex - index out of range", i, NumVertices());
			return _vertices[i]; 
		}
		
		/// @brief Adds a vertex to the polygon
		void AddVertex(const Point2Cartesian& p) { _vertices.push_back(p); }
		
		/// @brief Removes all vertices (STL spelling)
		void clear() { _vertices.clear(); }
		/// @deprecated Use clear() (CONTRACT_POLICY §11: STL-shaped protocol).
		[[deprecated("use clear()")]]
		void Clear() { clear(); }

		/// @brief Gets edge as a segment
		/// @param i Edge index (0 to NumVertices-1)
		/// @throws VectorAccessBoundsError if index out of range
		SegmentLine2D Edge(int i) const {
			if (i < 0 || i >= NumVertices())
				throw VectorAccessBoundsError("Polygon2D::Edge - index out of range", i, NumVertices());
			return SegmentLine2D(_vertices[i], _vertices[(i + 1) % NumVertices()]);
		}

		/// @brief Calculates the perimeter
		Real Perimeter() const {
			if (NumVertices() < 2) return 0.0;
			
			Real perimeter = 0.0;
			int n = NumVertices();
			for (int i = 0; i < n; i++) {
				perimeter += _vertices[i].Dist(_vertices[(i + 1) % n]);
			}
			return perimeter;
		}

		/// @brief Calculates the signed area using shoelace formula
		/// @return Positive for CCW, negative for CW orientation
		Real SignedArea() const {
			if (NumVertices() < 3) return 0.0;
			
			// Relative to the first vertex: products of global coordinates cancel far from the origin
			Real area = 0.0;
			for (int i = 2; i < NumVertices(); i++) {
				const Vector2Cartesian u(_vertices[0], _vertices[i - 1]), v(_vertices[0], _vertices[i]);
				area += u.X() * v.Y() - u.Y() * v.X();
			}
			return area / MML::Real(2.0);
		}

		/// @brief Calculates the unsigned area
		Real Area() const {
			return std::abs(SignedArea());
		}

		/// @brief Calculates the centroid (geometric center)
		/// @throws GeometryError if polygon is empty, or if its area is zero up to roundoff relative to its size
		Point2Cartesian Centroid() const {
			if (NumVertices() == 0)
				throw GeometryError("Polygon2D::Centroid - empty polygon");
			
			if (NumVertices() == 1)
				return _vertices[0];
			
			if (NumVertices() == 2)
				return Point2Cartesian((_vertices[0].X() + _vertices[1].X()) / MML::Real(2.0),
				                      (_vertices[0].Y() + _vertices[1].Y()) / MML::Real(2.0));
			
			// Area-weighted mean of the triangles from the first vertex, in units of the polygon's size
			const Point2Cartesian& origin = _vertices[0];
			Real size = 0.0;
			for (const auto& vertex : _vertices)
				size = std::max({size, std::abs(vertex.X() - origin.X()), std::abs(vertex.Y() - origin.Y())});

			Real cx = 0.0, cy = 0.0, doubleArea = 0.0;
			if (size > 0) {
				for (int i = 2; i < NumVertices(); i++) {
					const Vector2Cartesian u = Vector2Cartesian(origin, _vertices[i - 1]) / size;
					const Vector2Cartesian v = Vector2Cartesian(origin, _vertices[i]) / size;
					const Real cross = u.X() * v.Y() - u.Y() * v.X();
					doubleArea += cross;
					cx += (u.X() + v.X()) * cross;
					cy += (u.Y() + v.Y()) * cross;
				}
			}
			if (!(std::abs(doubleArea) > Precision::RoundoffZeroThreshold))
				throw GeometryError("Polygon2D::Centroid - degenerate polygon (zero area)");

			const Real scale = size / (MML::Real(3.0) * doubleArea);
			return Point2Cartesian(origin.X() + cx * scale, origin.Y() + cy * scale);
		}

		/// @brief Axis-aligned bounding box structure
		struct BoundingBox {
			Real minX, maxX, minY, maxY;
			
			/// @brief Gets the width of the bounding box
			Real Width() const { return maxX - minX; }
			/// @brief Gets the height of the bounding box
			Real Height() const { return maxY - minY; }
			/// @brief Gets the center of the bounding box
			Point2Cartesian Center() const { return Point2Cartesian((minX + maxX) / MML::Real(2.0), (minY + maxY) / MML::Real(2.0)); }
		};
		
		/// @brief Computes the axis-aligned bounding box
		/// @throws GeometryError if polygon is empty
		BoundingBox getBoundingBox() const {
			if (NumVertices() == 0)
				throw GeometryError("Polygon2D::getBoundingBox - empty polygon");
			
			BoundingBox box;
			box.minX = box.maxX = _vertices[0].X();
			box.minY = box.maxY = _vertices[0].Y();
			
			for (int i = 1; i < NumVertices(); i++) {
				box.minX = std::min(box.minX, _vertices[i].X());
				box.maxX = std::max(box.maxX, _vertices[i].X());
				box.minY = std::min(box.minY, _vertices[i].Y());
				box.maxY = std::max(box.maxY, _vertices[i].Y());
			}
			
			return box;
		}
		/// @deprecated Use getBoundingBox() (CONTRACT_POLICY §11: accessors are getX()).
		[[deprecated("use getBoundingBox()")]]
		BoundingBox GetBoundingBox() const { return getBoundingBox(); }

		/// @brief Tests if vertices are ordered counter-clockwise
		bool IsCounterClockwise() const {
			return SignedArea() > 0.0;
		}
		
		/// @brief Tests if vertices are ordered clockwise
		bool IsClockwise() const {
			return SignedArea() < 0.0;
		}

		/// @brief Reverses the vertex order
		void Reverse() {
			std::reverse(_vertices.begin(), _vertices.end());
		}

		/// @brief Tests strict stored-coordinate topology with implicit closing.
		/// @details Rejects zero-length edges, retracing and non-adjacent touching.
		///          Collinear subdivisions are allowed; nonfinite coordinates throw GeometryError.
		bool IsSimple() const {
			for (const auto& vertex : _vertices)
				detail::ValidateGeometryCoordinates({vertex.X(), vertex.Y()}, "Polygon2D::IsSimple");
			const std::size_t n = _vertices.size();
			if (n < 3) return false;
			for (std::size_t i = 0; i < n; ++i) {
				const auto& first = _vertices[i];
				const auto& shared = _vertices[(i + 1) % n];
				const auto& last = _vertices[(i + 2) % n];
				if (first.X() == shared.X() && first.Y() == shared.Y())
					return false;
				if (detail::GeometryOrientation2D::Sign(first, shared, last) == 0
					&& !InSegmentBounds(shared, first, last))
					return false;
				for (std::size_t j = i + 2; j < n; ++j) {
					if (i == 0 && j == n - 1) continue;
					if (SegmentsIntersect(first, shared, _vertices[j], _vertices[(j + 1) % n]))
						return false;
				}
			}
			return true;
		}

		/// @brief Tests if the polygon is convex, with exact orientation signs
		/// @details Collinear subdivisions and repeated consecutive vertices are allowed.
		///          Self-overlapping polygons (such as a pentagram) and polygons without area
		///          are not convex. Nonfinite coordinates throw GeometryError.
		bool IsConvex() const {
			std::vector<Point2Cartesian> corners;
			for (const auto& vertex : _vertices)
				if (corners.empty() || vertex.X() != corners.back().X() || vertex.Y() != corners.back().Y())
					corners.push_back(vertex);
			while (corners.size() > 1 && corners.front().X() == corners.back().X() && corners.front().Y() == corners.back().Y())
				corners.pop_back();
			const std::size_t n = corners.size();
			if (n < 3) return false;

			const auto goesUp = [](const Point2Cartesian& from, const Point2Cartesian& to) {
				return to.X() > from.X() || (to.X() == from.X() && to.Y() > from.Y());
			};
			int turn = 0, reversals = 0;
			for (std::size_t i = 0; i < n; ++i) {
				const auto& first = corners[i];
				const auto& second = corners[(i + 1) % n];
				const auto& third = corners[(i + 2) % n];
				const bool reverses = goesUp(first, second) != goesUp(second, third);
				const int sign = detail::GeometryOrientation2D::Sign(first, second, third);
				if (sign == 0) {
					if (reverses) return false; // goes back along the same line
					continue;
				}
				if (turn != 0 && sign != turn) return false;
				turn = sign;
				// Going around once reverses the lexicographic direction exactly twice
				if (reverses && ++reversals > 2) return false;
			}
			return turn != 0;
		}

		/// @brief Tests if a point is inside the polygon using ray-casting
		/// @details Works for simple polygons (both convex and non-convex)
		/// @param point The point to test
		/// @return True if point is inside the polygon
		bool Contains(const Point2Cartesian& point) const {
			int n = NumVertices();
			if (n < 3) return false;
			
			// Ray casting: count intersections of horizontal ray from point to the right
			int intersections = 0;
			
			for (int i = 0; i < n; i++) {
				Point2Cartesian p1 = _vertices[i];
				Point2Cartesian p2 = _vertices[(i + 1) % n];
				
				// Check if ray intersects edge
				if ((p1.Y() > point.Y()) != (p2.Y() > point.Y())) {
					// Compute x-coordinate of intersection
					Real xIntersect = p1.X() + (point.Y() - p1.Y()) * (p2.X() - p1.X()) / (p2.Y() - p1.Y());
					
					if (point.X() < xIntersect)
						intersections++;
				}
			}
			
			// Odd number of intersections = inside
			return (intersections % 2) == 1;
		}

		/// @brief Computes the winding number for a point
		/// @details More robust than ray-casting for complex polygons
		/// @param point The point to test
		/// @return Winding number (non-zero means inside)
		int WindingNumber(const Point2Cartesian& point) const {
			int n = NumVertices();
			if (n < 3) return 0;
			
			int wn = 0; // winding number counter
			
			for (int i = 0; i < n; i++) {
				Point2Cartesian p1 = _vertices[i];
				Point2Cartesian p2 = _vertices[(i + 1) % n];
				
				if (p1.Y() <= point.Y()) {
					if (p2.Y() > point.Y()) {
						// Upward crossing
						Real cross = (p2.X() - p1.X()) * (point.Y() - p1.Y()) - (point.X() - p1.X()) * (p2.Y() - p1.Y());
						if (cross > 0) {
							wn++; // Point is left of edge
						}
					}
				} else {
					if (p2.Y() <= point.Y()) {
						// Downward crossing
						Real cross = (p2.X() - p1.X()) * (point.Y() - p1.Y()) - (point.X() - p1.X()) * (p2.Y() - p1.Y());
						if (cross < 0) {
							wn--; // Point is right of edge
						}
					}
				}
			}
			
			return wn;
		}

		/// @brief Decomposes polygon into triangles
		/// @details Uses fan triangulation (works correctly for convex polygons)
		/// @return Vector of triangles covering the polygon
		std::vector<Triangle2D> Triangularization() const {
			std::vector<Triangle2D> triangles;
			int n = NumVertices();
			
			if (n < 3) return triangles;
			if (n == 3) {
				triangles.push_back(Triangle2D(_vertices[0], _vertices[1], _vertices[2]));
				return triangles;
			}
			
			// Simple fan triangulation from first vertex (works for convex polygons)
			// For non-convex, this is a placeholder - full ear clipping would be more complex
			for (int i = 1; i < n - 1; i++) {
				triangles.push_back(Triangle2D(_vertices[0], _vertices[i], _vertices[i + 1]));
			}
			
			return triangles;
		}
	};

} // namespace MML

#endif // MML_GEOMETRY_2D_POLYGON_H
