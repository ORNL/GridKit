#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "RepcaImpl.hpp"

namespace GridKit::PhasorDynamics::Controller
{
  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int Repca<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT* wb, const ScalarT* ws, ScalarT* f)
  {
    using Rows    = RepcaSteadyStateEquations;
    using Inputs  = RepcaSignalInputs;
    using Outputs = RepcaSignalOutputs;

    const auto vr = wb[0], vi = wb[1];
    const auto ir = this->toComponentBase(ws[static_cast<size_t>(Inputs::ir)]), ii = this->toComponentBase(ws[static_cast<size_t>(Inputs::ii)]);
    const auto real = vr - Rc_ * ir + Xc_ * ii, imag = vi - Rc_ * ii - Xc_ * ir;
    const auto voltage = vcomp_on_ * std::sqrt(real * real + imag * imag)
                         + vcomp_off_ * (std::sqrt(vr * vr + vi * vi) + Kc_ * this->toComponentBase(ws[static_cast<size_t>(Inputs::q)]));
    ScalarT deadband{}, reactive_error{}, frequency_error{}, active_error{};
    if (!invertClamp(ScalarT{}, emin_, emax_, deadband) || !invertDeadband(deadband, dbdlow_, dbdupper_, reactive_error)
        || !invertDeadband(ScalarT{}, fdbd1_, fdbd2_, frequency_error) || !invertClamp(ScalarT{}, femin_, femax_, active_error))
    {
      for (auto row : Utilities::enum_values<Rows>())
        f[static_cast<size_t>(row)] = std::numeric_limits<RealT>::quiet_NaN();
      return 1;
    }
    f[static_cast<size_t>(Rows::VREF)]    = ws[static_cast<size_t>(Inputs::vref)] - voltage - (RefFlag_ ? reactive_error : 0.0);
    f[static_cast<size_t>(Rows::PREF)]    = ws[static_cast<size_t>(Inputs::pref)] - ws[static_cast<size_t>(Inputs::p)] - this->toSystemBase(active_error - droop(ScalarT{}, Ddn_, Dup_));
    f[static_cast<size_t>(Rows::QREF)]    = ws[static_cast<size_t>(Inputs::qref)] - ws[static_cast<size_t>(Inputs::q)] - (RefFlag_ ? 0.0 : this->toSystemBase(reactive_error));
    f[static_cast<size_t>(Rows::FREQREF)] = ws[static_cast<size_t>(Inputs::freqref)] - ws[static_cast<size_t>(Inputs::freq)] - frequency_error;
    f[static_cast<size_t>(Rows::PEXT)]    = y[static_cast<size_t>(Outputs::pext)];
    return 0;
  }
} // namespace GridKit::PhasorDynamics::Controller

namespace GridKit::PhasorDynamics
{
  void bindSteadyState(SteadyStateLayout& layout, Controller::Repca<double, size_t>& model, const Controller::RepcaData<double, size_t>& data)
  {
    using Rows   = Controller::RepcaSteadyStateEquations;
    using Inputs = Controller::RepcaSignalInputs;

    for (auto key : {Inputs::ir, Inputs::ii, Inputs::p, Inputs::q})
      layout.requireConnection(data, key);
    layout.fixWhenDisconnected(data, Inputs::freq, 1.0);
    const Model::ParameterReader params(data, "Repca");
    const bool                   voltage   = params.readBool(Controller::RepcaParameters::RefFlag).value_or(true);
    const bool                   frequency = params.readBool(Controller::RepcaParameters::Freqflag).value_or(false);
    const auto                   field     = [&](Inputs port)
    { return layout.field(port); };
    layout.component<Rows>(model, {}, {{field(Inputs::vref), layout.voltage(0, BusInitialValues::Vr), layout.voltage(0, BusInitialValues::Vi), field(Inputs::ir), field(Inputs::ii), field(Inputs::q)}, {field(Inputs::pref), field(Inputs::p)}, {field(Inputs::qref), field(Inputs::q)}, {field(Inputs::freqref), field(Inputs::freq)}, {layout.field(Controller::RepcaSignalOutputs::pext)}}, {voltage || !data.signal_inputs.contains(Inputs::vref), frequency || !data.signal_inputs.contains(Inputs::pref), !voltage || !data.signal_inputs.contains(Inputs::qref), frequency || !data.signal_inputs.contains(Inputs::freqref), !frequency});
  }
} // namespace GridKit::PhasorDynamics
