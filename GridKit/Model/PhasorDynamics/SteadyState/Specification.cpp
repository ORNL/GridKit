#include "SteadyStateEnzyme.hpp"

namespace GridKit::PhasorDynamics
{
  struct BoundarySpecification
  {
    Specification kind;
    size_t        size;
    double        value, second;

    bool validSteadyState(const double* y, const double*, const double*) const
    {
      return kind != Specification::angle || y[0] * value + y[1] * second > 0;
    }

    [[gnu::always_inline]] inline void evaluateSteadyStateResidual(
        const double* y, const double*, const double*, const double*, double* f) const
    {
      switch (kind)
      {
      case Specification::current:
      {
        double sum{};
        for (size_t i = 0; i < size; ++i)
          sum += (i + 1 == size ? value : 1.0) * y[i];
        f[0] = sum;
        break;
      }
      case Specification::voltage:
        f[0] = y[0] - y[1];
        break;
      case Specification::magnitude:
        f[0] = y[0] * y[0] + y[1] * y[1] - value * value;
        break;
      case Specification::angle:
        f[0] = y[1] * value - y[0] * second;
        break;
      case Specification::active:
        f[0] = y[0] * y[2] + y[1] * y[3] - value;
        break;
      case Specification::reactive:
        f[0] = y[1] * y[2] - y[0] * y[3] - value;
        break;
      case Specification::share:
        f[0] = (1.0 - value) * (y[1] * y[2] - y[0] * y[3]) - value * (y[1] * y[4] - y[0] * y[5]);
        break;
      }
    }
  };
} // namespace GridKit::PhasorDynamics

namespace GridKit::Model
{
  template <>
  struct EvaluatorTraits<PhasorDynamics::BoundarySpecification>
  {
    using ScalarT = double;
    using RealT   = double;
    using IdxT    = size_t;
  };
} // namespace GridKit::Model

namespace GridKit::PhasorDynamics
{
  void SteadyState::specification(std::string name, Specification kind, std::vector<IdxT> variables, RealT value, RealT second)
  {
    if (!equation_names_.insert(name).second)
      throw std::invalid_argument("Duplicate steady-state equation: " + name);
    BoundarySpecification equation{kind, variables.size(), value, second};
    auto                  block = std::make_unique<SteadyStateComponent<BoundarySpecification, BoundarySpecification>>(equation);
    block->check                = name + " is on the opposite branch";
    block->y                    = variables;
    block->rows.push_back({std::move(name), std::move(variables)});
    blocks_.push_back(std::move(block));
  }
} // namespace GridKit::PhasorDynamics
