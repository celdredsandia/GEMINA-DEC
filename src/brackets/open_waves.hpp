#pragma once
/**
 * @file open_waves.hpp
 * @brief The characteristic condition of the Lie-Poisson bracket at an open side (`open_condition: characteristic`). Internal to it.
 */
#include <memory>
#include <utility>
#include <vector>

#include <declib/declib.hpp>

namespace gemina::detail {

/**
 * @brief The exterior velocity and energy derivative with which the face of an open side takes from outside only the waves that
 *        travel inward.
 *
 * With the mean of the cell c inside and the exterior cell g, a face sends back a wave that leaves. Let d = (.)_c - (.)_r be the
 * deviation of that cell from the undisturbed flow r: with an exterior state (`inflow`) that state in the cell c itself, on a
 * `transmissive` side the flow in the next cell inside. With n the outward normal, u_n = n . u, Z = rho c and the pressure
 * dp = sum_a a dB_a + m . du (Gibbs-Duhem), the waves u_n +- c of the deviation carry dp +- Z du_n. Those that leave (u_n +- c >= 0)
 * count twice in the face and those that enter not at all:
 *
 *     u_f . n = (u_c + u_g) . n / 2 + (alpha du_n + beta dp / Z) / 2,        p_f = (p_c + p_g) / 2 + (alpha dp + beta Z du_n) / 2,
 *
 * alpha = 0 and beta = 1 for |u_n| < c, alpha = +-1 and beta = 0 where the flow leaves or enters faster than c (0 where it enters
 * so through a `transmissive` side, where nothing is known of it). In a steady exterior flow d vanishes, whatever its gradients and
 * the bottom. At rest the energy falls at the rate |f| (dp^2 / Z + Z du_n^2) / 2.
 *
 * The bracket reads the face from the derivatives of the exterior cell, so the condition is
 *
 *     u_g += n U,   B_rho,g += (P - (n . m) U) / rho,   U = alpha du_n + beta dp / Z,   P = alpha dp + beta Z du_n.
 */
class OpenWaves {
public:
    /// The exterior state (@p inflow) as parameters, or the state itself: the velocity, the momentum and for each density its value
    /// and its derivative.
    struct Flow {
        declib::Expr u, m;
        std::vector<declib::Expr> a, B;
    };

    /// @p normal: the outward unit normal in the cells beside the side (@p axis, @p low), 0 elsewhere, in the layout of the velocity;
    /// @p density: the index in the list of densities of the mass.
    OpenWaves(declib::SpacePtr M, const std::vector<declib::SpacePtr>& densities, const std::vector<declib::SpacePtr>& derivatives,
              std::size_t density, std::shared_ptr<const declib::Form> normal, const declib::Form& cell_volumes, int axis, bool low,
              bool inflow);

    /// The changes of u_g and of B_rho,g with the flow @p x inside, the undisturbed flow @p r and the sound speed @p c.
    [[nodiscard]] std::pair<declib::Expr, declib::Expr> operator()(const Flow& x, const Flow& r, const declib::Expr& c) const;

    /// @brief The index of the mass in the lists of densities.
    [[nodiscard]] std::size_t density() const noexcept { return density_; }

private:
    std::size_t density_;
    bool inflow_;
    std::unique_ptr<declib::Form> inverse_volume_;
    std::shared_ptr<const declib::StencilOperator> speed_, jump_, momentum_, pressure_, to_velocity_;
    declib::OpPtr to_derivative_;
};

} // namespace gemina::detail
