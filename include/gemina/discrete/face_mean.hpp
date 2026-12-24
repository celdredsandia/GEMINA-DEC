/**
 * @file face_mean.hpp
 * @brief Arithmetic face means of cell values, on rectilinear and mapped grids.
 */
#pragma once

#include <memory>

#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"

namespace gemina {

/**
 * @brief The face mean (phi_A + phi_B) / 2 of cell point values phi on the
 *        faces between two cells, and its transpose.
 *
 * Built from DecLib++'s centered interior product of the unit field with a
 * density, divided by the same applied to the cell volumes:
 * mean(phi) = avg(V phi) / avg(V). On a mapped grid the unit field has a
 * vanishing flux through faces normal to (1, ..., 1), so the operators are
 * built on the rectilinear reference manifold (DecContext::reference_manifold()),
 * whose interior product of the unit field is |f| on every face; the run's
 * forms are copied in and out (the layouts agree). On boundary faces the mean
 * is the value of the cell inside. The mean is applied as a sparse matrix with
 * at most two entries per row.
 */
class FaceMean {
public:
    /**
     * @param ctx   The run's discrete setting.
     * @param U     The velocity space (vector 0-forms, the dual of m).
     * @param C     The density space (twisted scalar n-forms on primal cells).
     * @param face  The face space of the run (range of the interior product on @p C).
     * @param scheme The interior product's scheme (a centered extrusion).
     * @throws declib::Error from DecLib++.
     */
    FaceMean(const DecContext& ctx, const declib::SpacePtr& U, const declib::SpacePtr& C, const declib::SpacePtr& face,
             std::shared_ptr<const declib::InteriorScheme> scheme);
    ~FaceMean();
    FaceMean(const FaceMean&) = delete;
    FaceMean& operator=(const FaceMean&) = delete;

    /// @brief Face means of the point values @p cell (a form of C) into @p face (a form of the face space).
    void mean(const declib::Form& cell, declib::Form& face) const;
    /// @brief The transpose of mean().
    void mean_transpose(const declib::Form& face, declib::Form& cell) const;
    /// @brief mean() as a new sparse matrix of type @p type (two entries per row); the caller destroys it.
    [[nodiscard]] Mat assemble(MatType type) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

/// @brief @p fm as a DecLib++ linear operator from the cell space @p C to the face space @p F, for
///        expression graphs (it holds @p fm by reference, which must outlive it).
[[nodiscard]] declib::OpPtr face_mean_operator(const FaceMean& fm, declib::SpacePtr C, declib::SpacePtr F);

} // namespace gemina
