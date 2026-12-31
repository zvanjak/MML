#ifndef MML_CONVEX_HULL_3D_H
#define MML_CONVEX_HULL_3D_H

/////////////////////////////////////////////////////////////////////////////////////////
///  @file      ConvexHull3D.h
///  @brief     3D Convex Hull computation using Quickhull with exact predicates
///  @details   Part of the MML Computational Geometry module
/////////////////////////////////////////////////////////////////////////////////////////

#include <mml/MMLBase.h>
#include <mml/algorithms/CompGeometry/ConvexHull.h>
#include <mml/algorithms/CompGeometry/RobustPredicates.h>
#include <mml/base/Geometry/Geometry3D.h>
#include <mml/base/Vector/VectorN.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <utility>
#include <vector>

namespace MML::CompGeometry {

//////////////////////////////////////////////////////////////////////////////////////////
/// @brief 3D Convex Hull structure
/// 
/// Represents the convex hull of a set of 3D points as a collection of
/// triangular faces. Each face is defined by three vertex indices with
/// outward-pointing normal (CCW winding when viewed from outside).
//////////////////////////////////////////////////////////////////////////////////////////
struct ConvexHull3D {
	std::vector<Point3Cartesian> vertices;           ///< Hull vertices: the corners of the hull
	std::vector<std::array<int, 3>> faces;           ///< Triangular faces (vertex indices, CCW from outside)
	std::vector<std::array<int, 3>> neighbors;       ///< neighbors[f][e]: face across the edge from faces[f][e] to faces[f][(e+1)%3]

	int NumVertices() const { return static_cast<int>(vertices.size()); }
	int NumFaces() const { return static_cast<int>(faces.size()); }

	/// @brief Check if a point is inside or on the convex hull
	/// @param p The point
	/// @param tolerance Distance to the hull up to which a point outside still counts
	/// @details Also works for hulls without volume: a flat polygon, a segment or a point.
	bool Contains(const Point3Cartesian& p, Real tolerance = Precision::GeometryEpsilon) const {
		if (faces.empty()) {
			if (vertices.empty()) return false;
			return DistanceToSegment(p, vertices.front(), vertices.back()) <= tolerance;
		}

		for (const auto& face : faces) {
			const Point3Cartesian& a = vertices[face[0]];
			const Point3Cartesian& b = vertices[face[1]];
			const Point3Cartesian& c = vertices[face[2]];
			// The normal of a very thin face can be inaccurate, so the exact sign has the last word
			if (!(ScalarProduct(UnitNormal(a, b, c), Vector3Cartesian(a, p)) <= tolerance)
				&& RobustPredicates::Orientation3D(a, b, c, p) < 0)
				return false;
		}
		if (!IsFlat()) return true;

		// In the plane of a flat hull: it has to be in one of the triangles
		for (const auto& face : faces) {
			const Vector3Cartesian normal = UnitNormal(vertices[face[0]], vertices[face[1]], vertices[face[2]]);
			bool inside = true;
			for (int e = 0; e < 3 && inside; e++) {
				const Point3Cartesian& start = vertices[face[e]];
				const Vector3Cartesian edge = Direction(start, vertices[face[(e + 1) % 3]]);
				inside = ScalarProduct(VectorProduct(edge, normal), Vector3Cartesian(start, p)) <= tolerance;
			}
			if (inside) return true;
		}
		return false;
	}

	/// @brief True if all vertices are in one plane, so that the hull has no volume
	bool IsFlat() const {
		if (faces.empty()) return true;
		const auto& face = faces[0];
		return std::all_of(vertices.begin(), vertices.end(), [&](const Point3Cartesian& v) {
			return RobustPredicates::Orientation3D(vertices[face[0]], vertices[face[1]], vertices[face[2]], v) == 0;
		});
	}

	/// @brief Compute the volume of the convex hull
	Real Volume() const {
		if (NumFaces() == 0) return 0.0;
		
		// Signed tetrahedra from a vertex: relative to the origin they cancel for a hull far away
		Real volume = 0.0;
		for (const auto& face : faces)
			volume += SixfoldVolume(face) / MML::Real(6.0);
		return std::abs(volume);
	}

	/// @brief Compute the surface area of the convex hull
	/// @details A flat hull has two sides, and both count.
	Real SurfaceArea() const {
		Real area = 0.0;
		for (const auto& face : faces)
			area += FaceArea(face);
		return area;
	}

	/// @brief Get a face as Triangle3D
	Triangle3D GetFace(int index) const {
		if (index < 0 || index >= NumFaces()) {
			return Triangle3D(Point3Cartesian(0,0,0), Point3Cartesian(1,0,0), Point3Cartesian(0,1,0));
		}
		return Triangle3D(vertices[faces[index][0]], 
		                  vertices[faces[index][1]], 
		                  vertices[faces[index][2]]);
	}

	/// @brief Get the centroid of the convex hull
	/// @details Center of mass of the solid; of the polygon for a flat hull, and of the segment
	///          for collinear points.
	Point3Cartesian Centroid() const {
		if (vertices.empty()) return Point3Cartesian(0, 0, 0);

		// Weighted mean of tetrahedra from the first vertex, or of the triangles of a flat hull, in
		// units of the hull's size: products of four small lengths underflow
		const Point3Cartesian& origin = vertices[0];
		Real size = 0.0;
		for (const auto& v : vertices)
			size = std::max({size, std::abs(v.X() - origin.X()), std::abs(v.Y() - origin.Y()), std::abs(v.Z() - origin.Z())});
		if (size == 0) return origin;

		const bool isFlat = IsFlat();
		Vector3Cartesian sum(0, 0, 0);
		Real weights = 0.0;
		for (const auto& face : faces) {
			const Vector3Cartesian a = Vector3Cartesian(origin, vertices[face[0]]) / size;
			const Vector3Cartesian b = Vector3Cartesian(origin, vertices[face[1]]) / size;
			const Vector3Cartesian c = Vector3Cartesian(origin, vertices[face[2]]) / size;
			const Real weight = isFlat ? VectorProduct(b - a, c - a).NormL2() : ScalarProduct(a, VectorProduct(b, c));
			sum = sum + (a + b + c) * weight;
			weights += weight;
		}
		if (weights > 0)
			return origin + sum * (size / (weights * (isFlat ? 3 : 4)));

		for (const auto& v : vertices)
			sum = sum + Vector3Cartesian(origin, v);
		return origin + sum / static_cast<Real>(vertices.size());
	}

private:
	static Vector3Cartesian Direction(const Point3Cartesian& from, const Point3Cartesian& to) {
		return Normalized(Vector3Cartesian(from, to));
	}

	// Zero for a zero vector; scaled first, because squares of small lengths underflow
	static Vector3Cartesian Normalized(const Vector3Cartesian& v) {
		const Real size = std::max({std::abs(v.X()), std::abs(v.Y()), std::abs(v.Z())});
		if (size == 0) return v;
		const Vector3Cartesian scaled = v / size;
		return scaled / scaled.NormL2();
	}

	static Vector3Cartesian UnitNormal(const Point3Cartesian& a, const Point3Cartesian& b, const Point3Cartesian& c) {
		return Normalized(VectorProduct(Direction(a, b), Direction(a, c)));
	}

	static Real DistanceToSegment(const Point3Cartesian& p, const Point3Cartesian& a, const Point3Cartesian& b) {
		const Vector3Cartesian direction = Direction(a, b);
		const Real along = std::clamp(ScalarProduct(Vector3Cartesian(a, p), direction),
			Real(0), Vector3Cartesian(a, b).NormL2());
		return (Vector3Cartesian(a, p) - direction * along).NormL2();
	}

	Real SixfoldVolume(const std::array<int, 3>& face) const {
		const Point3Cartesian& origin = vertices[0];
		return ScalarProduct(Vector3Cartesian(origin, vertices[face[0]]),
			VectorProduct(Vector3Cartesian(origin, vertices[face[1]]), Vector3Cartesian(origin, vertices[face[2]])));
	}

	Real FaceArea(const std::array<int, 3>& face) const {
		const Point3Cartesian& a = vertices[face[0]];
		return MML::Real(0.5) * VectorProduct(Vector3Cartesian(a, vertices[face[1]]), Vector3Cartesian(a, vertices[face[2]])).NormL2();
	}
};

//////////////////////////////////////////////////////////////////////////////////////////
/// @brief 3D Convex Hull computation
/// @details Quickhull with exact predicates: typically O(n log n), O(n²) worst case.
///          A face sees a point if the point is strictly above it. Decided exactly, the faces
///          that see a point are always one connected piece of the surface, also when the
///          point is in the plane of other faces.
//////////////////////////////////////////////////////////////////////////////////////////
class ConvexHull3DComputer {
public:
	/// @brief Compute the 3D convex hull
	///
	/// 1. Start with an initial tetrahedron from 4 non-coplanar points
	/// 2. While a face still sees points: take the farthest of them, remove all faces that
	///    see it, and connect the edge of the hole to it
	///
	/// Points without volume give a degenerate hull: coplanar points their polygon, covered by
	/// triangles on both sides; collinear points the two ends; equal points one vertex. The
	/// last two have no faces.
	///
	/// @param points Input points
	/// @return ConvexHull3D structure with the corners of the hull, its faces and their neighbors
	/// @throws GeometryError if coordinates are nonfinite
	static ConvexHull3D Compute(std::vector<Point3Cartesian> points) {
		if (points.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() / 4))
			throw ArgumentError("ConvexHull3DComputer - too many points for integer indices");
		for (const auto& p : points)
			MML::detail::ValidateGeometryCoordinates({p.X(), p.Y(), p.Z()}, "ConvexHull3DComputer");

		ConvexHull3D hull;
		if (points.empty()) return hull;

		// The first and the last point in lexicographic order are corners of the hull
		const auto [minimum, maximum] = std::minmax_element(points.begin(), points.end(), [](const auto& a, const auto& b) {
			if (a.X() != b.X()) return a.X() < b.X();
			return a.Y() != b.Y() ? a.Y() < b.Y() : a.Z() < b.Z();
		});
		const int first = static_cast<int>(minimum - points.begin()), second = static_cast<int>(maximum - points.begin());
		const Point3Cartesian& a = points[first];
		const Point3Cartesian& b = points[second];
		hull.vertices.push_back(a);
		if (a.X() == b.X() && a.Y() == b.Y() && a.Z() == b.Z()) return hull;

		const int third = FarthestFromLine(points, a, b);
		if (third < 0) {
			hull.vertices.push_back(b);
			return hull;
		}
		const int fourth = FarthestFromPlane(points, a, b, points[third]);
		if (fourth < 0) return FlatHull(points, a, b, points[third]);

		Builder builder(points);
		builder.Build(first, second, third, fourth);

		// A point added early can end up in the middle of an edge or a face. Without those, the
		// hull has corners only.
		const std::vector<int> corners = builder.Corners();
		if (corners.size() == builder.NumVertices()) return builder.Result();
		std::vector<Point3Cartesian> cornerPoints;
		cornerPoints.reserve(corners.size());
		for (int v : corners) cornerPoints.push_back(points[v]);
		return Compute(std::move(cornerPoints));
	}

private:
	enum class Plane { XY, XZ, YZ };

	static Point2Cartesian Project(const Point3Cartesian& p, Plane plane) {
		return plane == Plane::XY ? Point2Cartesian(p.X(), p.Y())
			: plane == Plane::XZ ? Point2Cartesian(p.X(), p.Z()) : Point2Cartesian(p.Y(), p.Z());
	}

	static bool AreCollinear(const Point3Cartesian& a, const Point3Cartesian& b, const Point3Cartesian& c, Plane plane) {
		return RobustPredicates::Orientation2D(Project(a, plane), Project(b, plane), Project(c, plane)) == 0;
	}

	static int FarthestFromLine(const std::vector<Point3Cartesian>& points, const Point3Cartesian& a, const Point3Cartesian& b) {
		const Vector3Cartesian direction(a, b);
		int best = -1;
		Real bestSize = 0;
		for (std::size_t i = 0; i < points.size(); i++) {
			const Real size = VectorProduct(Vector3Cartesian(a, points[i]), direction).NormL2();
			if (best >= 0 && !(size > bestSize)) continue;
			if (AreCollinear(a, b, points[i], Plane::XY) && AreCollinear(a, b, points[i], Plane::XZ)
				&& AreCollinear(a, b, points[i], Plane::YZ)) continue;
			best = static_cast<int>(i);
			bestSize = size;
		}
		return best;
	}

	static int FarthestFromPlane(const std::vector<Point3Cartesian>& points, const Point3Cartesian& a,
		const Point3Cartesian& b, const Point3Cartesian& c) {
		const Vector3Cartesian normal = VectorProduct(Vector3Cartesian(a, b), Vector3Cartesian(a, c));
		int best = -1;
		Real bestSize = 0;
		for (std::size_t i = 0; i < points.size(); i++) {
			const Real size = std::abs(ScalarProduct(Vector3Cartesian(a, points[i]), normal));
			if (best >= 0 && !(size > bestSize)) continue;
			if (RobustPredicates::Orientation3D(a, b, c, points[i]) == 0) continue;
			best = static_cast<int>(i);
			bestSize = size;
		}
		return best;
	}

	// Coplanar points: their hull after leaving out one coordinate, covered by triangles on both sides
	static ConvexHull3D FlatHull(const std::vector<Point3Cartesian>& points, const Point3Cartesian& a,
		const Point3Cartesian& b, const Point3Cartesian& c) {
		const Plane plane = !AreCollinear(a, b, c, Plane::XY) ? Plane::XY
			: !AreCollinear(a, b, c, Plane::XZ) ? Plane::XZ : Plane::YZ;
		std::map<std::pair<Real, Real>, Point3Cartesian> original;
		std::vector<Point2Cartesian> projected;
		projected.reserve(points.size());
		for (const auto& p : points) {
			projected.push_back(Project(p, plane));
			original.emplace(std::make_pair(projected.back().X(), projected.back().Y()), p);
		}

		ConvexHull3D hull;
		const Polygon2D outline = ConvexHull2D::Compute(std::move(projected));
		for (const auto& p : outline.Vertices())
			hull.vertices.push_back(original.at({p.X(), p.Y()}));

		// Triangle i of the front is (0, i + 1, i + 2); the same one of the back has index count + i
		const int count = hull.NumVertices() - 2;
		for (int i = 0; i < count; i++) {
			hull.faces.push_back({0, i + 1, i + 2});
			hull.neighbors.push_back({i == 0 ? count : i - 1, count + i, i == count - 1 ? count + i : i + 1});
		}
		for (int i = 0; i < count; i++) {
			hull.faces.push_back({0, i + 2, i + 1});
			hull.neighbors.push_back({i == count - 1 ? i : count + i + 1, i, i == 0 ? 0 : count + i - 1});
		}
		return hull;
	}

	class Builder {
		struct Face {
			std::array<int, 3> vertices{};
			std::array<int, 3> neighbors{-1, -1, -1};
			std::vector<int> outside;  // Points that this face sees and that are not on the hull yet
			bool removed = false;
		};
		struct HorizonEdge { int face; int edge; };

		const std::vector<Point3Cartesian>& _points;
		std::vector<Face> _faces;
		std::vector<int> _free;     // Indices of removed faces, to use again
		std::vector<int> _pending;  // Faces that see points

	public:
		explicit Builder(const std::vector<Point3Cartesian>& points) : _points(points) {}

		void Build(int a, int b, int c, int d) {
			// d below the plane, so that a, b, c are counter-clockwise from outside
			if (RobustPredicates::Orientation3D(_points[a], _points[b], _points[c], _points[d]) < 0) std::swap(b, c);
			std::vector<int> created{AddFace(a, b, c), AddFace(a, d, b), AddFace(b, d, c), AddFace(c, d, a)};
			for (int i = 0; i < 3; i++) {
				Link(created[0], i, created[i + 1], 2);
				Link(created[i + 1], 1, created[(i + 1) % 3 + 1], 0);
			}
			std::vector<int> unassigned(_points.size());
			std::iota(unassigned.begin(), unassigned.end(), 0);
			Assign(unassigned, created);

			std::vector<int> visible, starts(_points.size(), -1);
			std::vector<HorizonEdge> horizon;
			while (!_pending.empty()) {
				const int face = _pending.back();
				_pending.pop_back();
				if (_faces[face].removed || _faces[face].outside.empty()) continue;
				const int point = Farthest(_faces[face]);
				FindVisible(face, point, visible, horizon);

				unassigned.clear();
				for (int f : visible) {
					unassigned.insert(unassigned.end(), _faces[f].outside.begin(), _faces[f].outside.end());
					_faces[f].outside.clear();
				}

				// A cone from the edges of the hole to the new point
				created.clear();
				for (const auto& [beyond, edge] : horizon) {
					const int start = _faces[beyond].vertices[(edge + 1) % 3], end = _faces[beyond].vertices[edge];
					created.push_back(AddFace(start, end, point));
					Link(created.back(), 0, beyond, edge);
					starts[start] = created.back();
				}
				for (int f : created) Link(f, 1, starts[_faces[f].vertices[1]], 2);
				_free.insert(_free.end(), visible.begin(), visible.end());
				Assign(unassigned, created);
			}
		}

		std::size_t NumVertices() const {
			std::set<int> used;
			for (const auto& face : _faces)
				if (!face.removed) used.insert(face.vertices.begin(), face.vertices.end());
			return used.size();
		}

		// Vertices where at least three edges with an angle meet; an edge between faces in one plane has none
		std::vector<int> Corners() const {
			std::map<int, int> edges;
			for (const auto& face : _faces) {
				if (face.removed) continue;
				for (int e = 0; e < 3; e++) {
					const Face& neighbor = _faces[face.neighbors[e]];
					const int opposite = neighbor.vertices[(IndexOf(neighbor, face.vertices[(e + 1) % 3]) + 2) % 3];
					if (Orientation(face, opposite) != 0) edges[face.vertices[e]]++;
				}
			}
			std::vector<int> corners;
			for (const auto& [vertex, count] : edges)
				if (count >= 3) corners.push_back(vertex);
			return corners;
		}

		ConvexHull3D Result() const {
			ConvexHull3D hull;
			std::vector<int> faceIndex(_faces.size(), -1), vertexIndex(_points.size(), -1);
			int count = 0;
			for (std::size_t f = 0; f < _faces.size(); f++)
				if (!_faces[f].removed) faceIndex[f] = count++;
			for (const auto& face : _faces) {
				if (face.removed) continue;
				std::array<int, 3> vertices{}, neighbors{};
				for (int e = 0; e < 3; e++) {
					int& index = vertexIndex[face.vertices[e]];
					if (index < 0) {
						index = hull.NumVertices();
						hull.vertices.push_back(_points[face.vertices[e]]);
					}
					vertices[e] = index;
					neighbors[e] = faceIndex[face.neighbors[e]];
				}
				hull.faces.push_back(vertices);
				hull.neighbors.push_back(neighbors);
			}
			return hull;
		}

	private:
		int AddFace(int a, int b, int c) {
			Face face;
			face.vertices = {a, b, c};
			if (_free.empty()) {
				_faces.push_back(std::move(face));
				return static_cast<int>(_faces.size()) - 1;
			}
			const int index = _free.back();
			_free.pop_back();
			_faces[index] = std::move(face);
			return index;
		}

		void Link(int first, int firstEdge, int second, int secondEdge) {
			_faces[first].neighbors[firstEdge] = second;
			_faces[second].neighbors[secondEdge] = first;
		}

		int Orientation(const Face& face, int point) const {
			return RobustPredicates::Orientation3D(_points[face.vertices[0]], _points[face.vertices[1]],
				_points[face.vertices[2]], _points[point]);
		}

		bool Sees(const Face& face, int point) const { return Orientation(face, point) < 0; }

		static int IndexOf(const Face& face, int vertex) {
			return face.vertices[0] == vertex ? 0 : face.vertices[1] == vertex ? 1 : 2;
		}

		// Points that no face sees are inside the hull and drop out; corners of a face are never seen
		void Assign(const std::vector<int>& points, const std::vector<int>& faces) {
			for (int point : points)
				for (int f : faces)
					if (Sees(_faces[f], point)) {
						_faces[f].outside.push_back(point);
						break;
					}
			for (int f : faces)
				if (!_faces[f].outside.empty()) _pending.push_back(f);
		}

		int Farthest(const Face& face) const {
			const Point3Cartesian& a = _points[face.vertices[0]];
			const Vector3Cartesian normal = VectorProduct(
				Vector3Cartesian(a, _points[face.vertices[1]]), Vector3Cartesian(a, _points[face.vertices[2]]));
			int best = face.outside[0];
			Real bestSize = -std::numeric_limits<Real>::infinity();
			for (int point : face.outside) {
				const Real size = ScalarProduct(Vector3Cartesian(a, _points[point]), normal);
				if (size > bestSize) {
					best = point;
					bestSize = size;
				}
			}
			return best;
		}

		// The faces that see the point, and the edges around them as seen from the faces beyond
		void FindVisible(int start, int point, std::vector<int>& visible, std::vector<HorizonEdge>& horizon) {
			visible.assign(1, start);
			horizon.clear();
			_faces[start].removed = true;
			for (std::size_t i = 0; i < visible.size(); i++)
				for (int neighbor : _faces[visible[i]].neighbors)
					if (!_faces[neighbor].removed && Sees(_faces[neighbor], point)) {
						_faces[neighbor].removed = true;
						visible.push_back(neighbor);
					}
			for (int f : visible)
				for (int e = 0; e < 3; e++) {
					const int beyond = _faces[f].neighbors[e];
					if (!_faces[beyond].removed)
						horizon.push_back({beyond, IndexOf(_faces[beyond], _faces[f].vertices[(e + 1) % 3])});
				}
		}
	};
};

} // namespace MML::CompGeometry

#endif // MML_CONVEX_HULL_3D_H
