#include <GridKit/Model/OptimalPowerFlow/ComponentEnzyme.hpp>

#include "CoupledComponent.hpp"
#include "SteadyStateTests.hpp"

namespace GridKit
{
  namespace Testing
  {
    int CoupledComponent::evaluateGradient()
    {
      return Component::evaluateGradient(*this);
    }

    int CoupledComponent::evaluateJacobian()
    {
      return Component::evaluateJacobian(*this);
    }

    int CoupledComponent::evaluateHessian(RealT sigma)
    {
      return Component::evaluateHessian(*this, sigma);
    }

    int SteadyStateTests::Controls::evaluateGradient()
    {
      return Component::evaluateGradient(*this);
    }

    int SteadyStateTests::Controls::evaluateHessian(double sigma)
    {
      return Component::evaluateHessian(*this, sigma);
    }
  } // namespace Testing
} // namespace GridKit
