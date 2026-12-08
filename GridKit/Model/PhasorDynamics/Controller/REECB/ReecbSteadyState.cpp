#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyStateEnzyme.hpp>

#include "ReecbImpl.hpp"

namespace GridKit::PhasorDynamics::Controller
{
  template <typename scalar_type, typename index_type>
  bool Reecb<scalar_type, index_type>::validSteadyState(const ScalarT* y, const ScalarT* wb, const ScalarT*) const
  {
    return std::hypot(wb[0], wb[1]) > 0.0 && y[static_cast<size_t>(ReecbSignalOutputs::ipcmd)] >= 0.0;
  }

  template <typename scalar_type, typename index_type>
  __attribute__((always_inline)) inline int Reecb<scalar_type, index_type>::evaluateSteadyStateResidual(
      const ScalarT* y, const ScalarT*, const ScalarT* wb, const ScalarT* ws, ScalarT* f)
  {
    using Rows    = ReecbSteadyStateEquations;
    using Inputs  = ReecbSignalInputs;
    using Outputs = ReecbSignalOutputs;

    const auto voltage = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
    const auto safe    = Math::max(voltage, VMEAS_MINIMUM);
    const auto ip = this->toComponentBase(y[static_cast<size_t>(Outputs::ipcmd)]), iq = this->toComponentBase(y[static_cast<size_t>(Outputs::iqcmd)]);
    const auto pe = this->toComponentBase(ws[static_cast<size_t>(Inputs::pe)]), qgen = this->toComponentBase(ws[static_cast<size_t>(Inputs::qgen)]);
    const auto injection = Math::clamp(kqv_ * Math::deadband2((Vref0_given_ ? Vref0_ : voltage) - voltage, dbd1_, dbd2_), Iql1_, Iqh1_);
    const auto abs_iq    = std::abs(iq);
    const auto need      = abs_iq + (QFlag_ && abs_iq > 0 ? std::numbers::ln2_v<RealT> / Math::MU<RealT> + INITIALIZATION_TOLERANCE : 0.0);
    const auto high = Pqflag_ ? ip : abs_iq, low = Pqflag_ ? need : ip;
    const auto total    = initialCurrentLimit(std::max({Imax_, high, low, need}), high, low);
    const auto capacity = sqrtramp(circleSquare(total, high));
    const auto ipmax = Pqflag_ ? total : capacity, iqmax = Pqflag_ ? capacity : total;
    const auto reference               = PfFlag_ ? pe * std::tan(ws[static_cast<size_t>(Inputs::pfaref)]) : this->toComponentBase(ws[static_cast<size_t>(Inputs::qext)]);
    f[static_cast<size_t>(Rows::PE)]   = ws[static_cast<size_t>(Inputs::pe)] - y[static_cast<size_t>(Outputs::ipcmd)] * safe;
    f[static_cast<size_t>(Rows::QGEN)] = ws[static_cast<size_t>(Inputs::qgen)] - y[static_cast<size_t>(Outputs::iqcmd)] * safe;
    f[static_cast<size_t>(Rows::PREF)] = Math::clamp(this->toComponentBase(ws[static_cast<size_t>(Inputs::pref)]) / safe, ZERO<RealT>, ipmax) - ip;
    const auto qmin = std::min(Qmin_, qgen), qmax = std::max(Qmax_, qgen);
    const auto vmin = std::min(Vmin_, voltage), vmax = std::max(Vmax_, voltage);
    const auto error                     = QFlag_ ? (VFlag_ ? Math::clamp(reference, qmin, qmax) - qgen : Math::clamp(ws[static_cast<size_t>(Inputs::qext)], vmin, vmax) - voltage)
                                                  : Math::clamp(reference / safe + injection, -iqmax, iqmax) - iq;
    const bool pf                        = PfFlag_ && (!QFlag_ || VFlag_);
    f[static_cast<size_t>(Rows::QEXT)]   = pf ? ws[static_cast<size_t>(Inputs::qext)] : error;
    f[static_cast<size_t>(Rows::PFAREF)] = pf ? error : ws[static_cast<size_t>(Inputs::pfaref)];
    return 0;
  }
} // namespace GridKit::PhasorDynamics::Controller

namespace GridKit::PhasorDynamics
{
  void bindSteadyState(SteadyStateLayout& layout, Controller::Reecb<double, size_t>& model, const Controller::ReecbData<double, size_t>& data)
  {
    using Rows    = Controller::ReecbSteadyStateEquations;
    using Inputs  = Controller::ReecbSignalInputs;
    using Outputs = Controller::ReecbSignalOutputs;

    const Model::ParameterReader    params(data, "Reecb");
    const Model::InitialValueReader state(data, "Reecb");
    const bool                      pf = params.readBool(Controller::ReecbParameters::PfFlag).value_or(false)
                    && (!params.readBool(Controller::ReecbParameters::QFlag).value_or(false) || params.readBool(Controller::ReecbParameters::VFlag).value_or(false));
    auto local = [&](Inputs port, Controller::ReecbInitialValues key)
    {
      if (data.signal_inputs.contains(port))
        return false;
      if (auto value = state.readReal(key))
      {
        layout.fix(layout.field(port), *value);
        return false;
      }
      return true;
    };
    layout.guess(layout.field(Outputs::ipcmd), 0.2);
    const auto                       vr = layout.voltage(0, BusInitialValues::Vr), vi = layout.voltage(0, BusInitialValues::Vi);
    const auto                       ip = layout.field(Outputs::ipcmd), iq = layout.field(Outputs::iqcmd);
    const auto                       pe = layout.field(Inputs::pe), qgen = layout.field(Inputs::qgen);
    const auto                       qext = layout.field(Inputs::qext), angle = layout.field(Inputs::pfaref);
    const SteadyStateLayout::Indices reactive{pf ? angle : qext, vr, vi, ip, iq, pe, qgen};
    layout.component<Rows>(model, {}, {{pe, ip, vr, vi}, {qgen, iq, vr, vi}, {layout.field(Inputs::pref), ip, iq, vr, vi}, pf ? SteadyStateLayout::Indices{qext} : reactive, pf ? reactive : SteadyStateLayout::Indices{angle}}, {local(Inputs::pe, Controller::ReecbInitialValues::pe), local(Inputs::qgen, Controller::ReecbInitialValues::qgen), true, !pf || !data.signal_inputs.contains(Inputs::qext), pf || !data.signal_inputs.contains(Inputs::pfaref)});
  }
} // namespace GridKit::PhasorDynamics
