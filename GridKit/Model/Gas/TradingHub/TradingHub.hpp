#pragma once

#include <GridKit/Model/Gas/Junction/Junction.hpp>
#include <GridKit/Model/Gas/TradingHub/TradingHubData.hpp>

namespace GridKit::Gas
{
  /// A trading hub balances any number of connections at a common pressure.
  template <typename scalar_type, typename index_type>
  class TradingHub final : public Junction<scalar_type, index_type>
  {
  public:
    using Junction<scalar_type, index_type>::Junction;

    Model::ConfigurationChecks verify() const override
    {
      Model::ConfigurationChecks checks("TradingHub");
      checks.check(this->initialPressure() > 0, "initial pressure must be positive");
      this->verifyStorage(checks);
      return checks;
    }
  };
} // namespace GridKit::Gas
