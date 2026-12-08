#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSource.hpp>
#include <GridKit/Model/PhasorDynamics/SteadyState/SteadyState.hpp>

namespace GridKit::PhasorDynamics
{
  void addSteadyState(SteadyState& flow, const ConstantSignalSourceData<double, size_t>& data, const std::array<std::optional<size_t>, 0>&)
  {
    using Outputs = ConstantSignalSourceSignalOutputs;
    const ConstantSignalSource<double, size_t> source(data);
    const auto&                                id = data.disambiguation_string;
    flow.fix(flow.field(id, Outputs::sr), source.real());
    flow.fix(flow.field(id, Outputs::si), source.imag());
  }
} // namespace GridKit::PhasorDynamics
