#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "RegcaImpl.hpp"

namespace GridKit::PhasorDynamics::Converter
{
  template <typename scalar_type, typename index_type>
  bool Regca<scalar_type, index_type>::validSteadyState(const ScalarT*, const ScalarT* wb, const ScalarT* ws) const
  {
    const auto voltage = std::hypot(wb[0], wb[1]);
    const auto ceiling = Math::linseg(voltage, VL0_, VL1_, ONE<RealT> * IL1_) + KL_ * Math::ramp(voltage - VL1_);
    return voltage > 0.0 && voltage >= VA1_ && voltage < Vhvmax_
           && (!sL_ || this->toComponentBase(ws[static_cast<size_t>(RegcaSignalInputs::ipcmd)]) <= ceiling);
  }

  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int Regca<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT* wb, const ScalarT* ws, ScalarT* f)
  {
    using Rows    = RegcaSteadyStateEquations;
    using Inputs  = RegcaSignalInputs;
    using Outputs = RegcaSignalOutputs;

    const auto vr = wb[0], vi = wb[1];
    const auto voltage = std::sqrt(vr * vr + vi * vi);
    const auto active = y[static_cast<size_t>(Outputs::pbranch)], reactive = y[static_cast<size_t>(Outputs::qbranch)];
    const auto gain                        = Math::linseg(voltage, VA0_, VA1_, ONE<RealT>);
    const auto margin                      = Vhvmax_ - voltage;
    f[static_cast<size_t>(Rows::ACTIVE)]   = active - vr * y[static_cast<size_t>(Outputs::ir)] - vi * y[static_cast<size_t>(Outputs::ii)];
    f[static_cast<size_t>(Rows::REACTIVE)] = reactive - vi * y[static_cast<size_t>(Outputs::ir)] + vr * y[static_cast<size_t>(Outputs::ii)];
    f[static_cast<size_t>(Rows::IPCMD)]    = ws[static_cast<size_t>(Inputs::ipcmd)] * voltage * gain - active;
    f[static_cast<size_t>(Rows::IQCMD)]    = ws[static_cast<size_t>(Inputs::iqcmd)] - reactive / voltage - this->toSystemBase(margin - iramp(margin));
    return 0;
  }
} // namespace GridKit::PhasorDynamics::Converter

namespace GridKit::PhasorDynamics
{
  void bindSteadyState(SteadyStateLayout& layout, Converter::Regca<double, size_t>& model, const Converter::RegcaData<double, size_t>& data)
  {
    using Rows = Converter::RegcaSteadyStateEquations;

    const auto                      t = layout.terminal(0, "ir", "ii", true);
    const Model::InitialValueReader state(data, "Regca");
    if (!state.readBool(Converter::RegcaInitialValues::in_service).value_or(true))
    {
      layout.fix(t.ir, 0.0);
      layout.fix(t.ii, 0.0);
    }
    using Inputs  = Converter::RegcaSignalInputs;
    using Outputs = Converter::RegcaSignalOutputs;
    const auto p = layout.field(Outputs::pbranch), q = layout.field(Outputs::qbranch);
    layout.component<Rows>(model, {}, {{p, t.ir, t.ii, t.vr, t.vi}, {q, t.ir, t.ii, t.vr, t.vi}, {layout.field(Inputs::ipcmd), p, t.vr, t.vi}, {layout.field(Inputs::iqcmd), q, t.vr, t.vi}});
  }
} // namespace GridKit::PhasorDynamics
