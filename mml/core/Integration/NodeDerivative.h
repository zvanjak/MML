///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        NodeDerivative.h                                                    ///
///  Description: Derivatives of curves and surfaces at the nodes of the G7K15 rule,  ///
///               from their values at the same nodes                                 ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                        ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#ifndef MML_NODE_DERIVATIVE_H
#define MML_NODE_DERIVATIVE_H

#include <array>

#include <mml/MMLBase.h>
#include <mml/base/Vector/VectorN.h>
#include <mml/core/Integration/GaussKronrod.h>

namespace MML::IntegrationDetail
{
	/// The G7K15 rule on [-1, 1] with ascending nodes, and the derivative of the polynomial that interpolates
	/// values at these nodes. A curve or surface is then evaluated only where its integrand is, never outside
	/// the interval, and there is no step to choose: dividing the interval makes the derivatives accurate too.
	struct NodeRule {
		static constexpr int Count = 2 * Integration::GK15_N - 1;
		using Row = std::array<Real, Count>;

		Row nodes{}, kronrodWeights{};
		Row gaussWeights{};							///< 0 for nodes that belong only to the Kronrod rule
		std::array<Row, Count> fromKronrod{};		///< Row i gives the derivative at node i from all nodes
		std::array<Row, Count> fromGauss{};			///< The same from the Gauss nodes alone, for Gauss nodes
		Row atEnd{};								///< Gives the interpolating polynomial at 1

		static const NodeRule& Get() {
			static const NodeRule rule;
			return rule;
		}

	private:
		NodeRule() {
			for (int i = 0; i < Count; ++i) {
				const int offset = i - (Integration::GK15_N - 1), k = std::abs(offset);
				nodes[i] = offset < 0 ? -Integration::xGK15[k] : Integration::xGK15[k];
				kronrodWeights[i] = Integration::wGK15[k];
				gaussWeights[i] = k % 2 == 0 ? Integration::wG7[k / 2] : Real(0);
			}
			Row all;
			all.fill(1);
			Differentiate(all, fromKronrod);
			Differentiate(gaussWeights, fromGauss);
			for (int i = 0; i < Count; ++i) {
				atEnd[i] = 1;
				for (int j = 0; j < Count; ++j)
					if (j != i) atEnd[i] *= (1 - nodes[j]) / (nodes[i] - nodes[j]);
			}
		}

		// Barycentric form of the derivative of the interpolating polynomial through the used nodes
		void Differentiate(const Row& used, std::array<Row, Count>& rows) const {
			Row weights{};
			for (int i = 0; i < Count; ++i) {
				if (used[i] == 0) continue;
				weights[i] = 1;
				for (int j = 0; j < Count; ++j)
					if (j != i && used[j] != 0) weights[i] /= nodes[i] - nodes[j];
			}
			for (int i = 0; i < Count; ++i)
				for (int j = 0; j < Count; ++j) {
					if (j == i || used[i] == 0 || used[j] == 0) continue;
					rows[i][j] = weights[j] / weights[i] / (nodes[i] - nodes[j]);
					rows[i][i] -= rows[i][j];
				}
		}
	};

	/// Rounding error of a tangent, relative to machine epsilon and to the size of the points.
	inline constexpr Real NodeTangentRounding = Real(0.1);

	/// Relative accuracy that an integral with tangents from the points of a curve or surface can reach.
	inline constexpr Real NodeTangentAccuracy = 1000 * Constants::Eps; // tol-ok: rounding of the node weights
}

#endif // MML_NODE_DERIVATIVE_H
