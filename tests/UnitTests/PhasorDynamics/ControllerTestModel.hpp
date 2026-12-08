#pragma once

#include <GridKit/Model/PhasorDynamics/Component.hpp>

namespace GridKit::Testing
{
  /// Obtain the standalone equilibrium references for tests that attach independent sources.
  template <typename ModelT, typename ScalarT, typename IdxT>
  class ControllerTestModel : public ModelT
  {
  public:
    using ModelT::ModelT;

    template <typename Inputs, typename Values>
    bool initializeWithReferenceSources(std::initializer_list<Inputs> references, Values& sources)
    {
      const auto supplied = sources;
      if (this->initialize() != 0 || sources != supplied)
      {
        return false;
      }

      auto&      ports     = this->getPorts().in;
      const auto connected = ports;
      for (auto reference : references)
      {
        ports[reference] = {};
      }
      const int status = this->evaluateResidual();
      for (auto reference : references)
      {
        if (connected[reference])
        {
          const auto index = static_cast<size_t>(reference);
          sources[index]   = PhasorDynamics::Component<ScalarT, IdxT>::ws_.getData()[index];
        }
      }
      ports = connected;
      return status == 0;
    }
  };
} // namespace GridKit::Testing
