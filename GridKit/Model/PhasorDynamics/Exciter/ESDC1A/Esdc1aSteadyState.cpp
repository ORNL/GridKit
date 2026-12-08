#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "Esdc1aImpl.hpp"

namespace GridKit::PhasorDynamics::Exciter
{
  template <typename scalar_type, typename index_type>
  bool Esdc1a<scalar_type, index_type>::validSteadyState(const ScalarT* y, const ScalarT* wb, const ScalarT* ws) const
  {
    const auto multiplier = 1.0 + spd_on_ * ws[static_cast<size_t>(Esdc1aSignalInputs::speed)];
    const auto field      = y[static_cast<size_t>(Esdc1aSignalOutputs::efd)] / multiplier;
    const auto regulator  = Ke_ == 0.0 ? Vrmax_ / 10.0 : Ke_ * field + SB_ * Math::qramp(field - SA_);
    return std::hypot(wb[0], wb[1]) > 0.0 && multiplier > 0.0 && (!exclim_ || field >= 0.0)
           && (Ke_ != 0.0 || field != 0.0) && regulator >= Vrmin_ && regulator <= Vrmax_;
  }

  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int Esdc1a<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT* wb, const ScalarT* ws, ScalarT* f)
  {
    using Rows    = Esdc1aSteadyStateEquations;
    using Inputs  = Esdc1aSignalInputs;
    using Outputs = Esdc1aSignalOutputs;

    const auto voltage                      = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
    const auto field                        = y[static_cast<size_t>(Outputs::efd)] / (1.0 + spd_on_ * ws[static_cast<size_t>(Inputs::speed)]);
    const auto regulator                    = Ke_ == 0.0 ? Vrmax_ / 10.0 : Ke_ * field + SB_ * Math::qramp(field - SA_);
    const auto uel                          = ws[static_cast<size_t>(Inputs::vuel)];
    const auto high                         = regulator / Ka_;
    const auto error                        = UEL_ < 2 ? uel + inverseRamp(high - uel) : high;
    f[static_cast<size_t>(Rows::REFERENCE)] = ws[static_cast<size_t>(Inputs::vref)] - voltage - error
                                              + ws[static_cast<size_t>(Inputs::vs)] + uel_on_ * uel;
    return 0;
  }
} // namespace GridKit::PhasorDynamics::Exciter

namespace GridKit::PhasorDynamics
{
  void bindSteadyState(SteadyStateLayout& layout, Exciter::Esdc1a<double, size_t>& model, const Exciter::Esdc1aData<double, size_t>& data)
  {
    using Rows    = Exciter::Esdc1aSteadyStateEquations;
    using Inputs  = Exciter::Esdc1aSignalInputs;
    using Outputs = Exciter::Esdc1aSignalOutputs;

    layout.requireConnection(data, Outputs::efd);
    layout.fixWhenDisconnected(data, Inputs::speed);
    layout.fixWhenDisconnected(data, Inputs::vs);
    layout.fixWhenDisconnected(data, Inputs::vuel);
    layout.component<Rows>(model);
  }
} // namespace GridKit::PhasorDynamics
