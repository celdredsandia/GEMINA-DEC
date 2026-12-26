#include "gemina/discrete/face_mean.hpp"

#include <array>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <petscmat.h>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

/// The mean over the cells beside each face: the sum of their values over the number of those inside.
std::shared_ptr<const declib::StencilOperator> mean_stencil(const declib::SpacePtr& C, const declib::SpacePtr& F)
{
    const auto ones = std::make_shared<declib::Form>(C->zeros());
    ones->fill(1);
    return declib::StencilOperator::create(
        {C}, F,
        [](declib::Stencil& s) {
            if (s.components(0) != 1 || s.range_components() != 1 || s.strata(0).size() != 1)
                throw Error("face mean: needs scalar cell values and scalar face values");
            const unsigned cell = s.strata(0).front();
            for (const unsigned face : s.range_strata()) {
                std::array<int, 3> before{0, 0, 0};
                int normals = 0;
                for (std::size_t a = 0; a < 3; ++a)
                    if (((cell ^ face) >> a) & 1u) {
                        before[a] = -1;
                        ++normals;
                    }
                if (normals != 1) throw Error("face mean: the range is not a space on the faces of the cells");
                // Reads beyond a wall are zero.
                const auto inside = s.coefficient(0, cell, before) + s.coefficient(0, cell);
                s.assign(face, (s.read(0, cell, before) + s.read(0, cell)) / inside);
            }
        },
        "face mean", {ones});
}

class FaceMean final : public declib::LinearOperator {
public:
    FaceMean(declib::SpacePtr C, declib::SpacePtr F)
        : C_(std::move(C)), F_(std::move(F)), mean_(mean_stencil(C_, F_)), at_(C_->zeros()), linear_(mean_->derivative(0, {&at_}))
    {
    }
    [[nodiscard]] const declib::SpacePtr& domain() const override { return C_; }
    [[nodiscard]] const declib::SpacePtr& range() const override { return F_; }
    void apply(const declib::Form& x, declib::Form& y) const override { mean_->apply({&x}, y); }
    void apply_transpose(const declib::Form& y, declib::Form& x) const override { linear_->apply_transpose(y, x); }
    [[nodiscard]] Mat assemble(MatType type) const override { return linear_->assemble(type); }
    [[nodiscard]] std::string name() const override { return "face mean"; }
    /// The stencil's statements, for the graphs that fuse them.
    [[nodiscard]] bool lower(declib::ir::NodeBuilder& b) const override { return mean_->lower(b); }

private:
    declib::SpacePtr C_, F_;
    std::shared_ptr<const declib::StencilOperator> mean_;
    declib::Form at_;      // where linear_ is taken (anywhere: the mean is linear)
    declib::OpPtr linear_; // the mean as a linear operator
};

} // namespace

declib::OpPtr face_mean_operator(declib::SpacePtr C, declib::SpacePtr F)
{
    return std::make_shared<const FaceMean>(std::move(C), std::move(F));
}

} // namespace gemina
