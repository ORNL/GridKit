#pragma once

#include <array>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <vector>

#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>

namespace GridKit::PhasorDynamics
{
  /// Boundary equations on system-base terminal currents, bus voltages and signals.
  class SteadyState
  {
  public:
    using IdxT   = std::size_t;
    using RealT  = double;
    using DataT  = SystemModelData<RealT, IdxT>;
    using Values = std::span<const RealT>;

    struct Terminal
    {
      IdxT vr, vi, ir, ii;
    };

    struct Solution
    {
      DataT              data;   ///< Ready for dynamic system construction.
      std::vector<RealT> values; ///< Boundary values indexed as in the assembled system.
    };

    explicit SteadyState(const DataT& data);

    IdxT bus(IdxT number, BusInitialValues key) const;
    IdxT field(const std::string& device, std::string_view name) const;

    template <Utilities::SizedEnum Enum>
    IdxT field(const std::string& device, Enum port) const
    {
      return field(device, Utilities::enum_name(port));
    }

    void fix(IdxT variable, RealT value);
    void voltageMagnitude(IdxT bus, RealT magnitude);
    void voltageAngle(IdxT bus, RealT radians);
    void activePower(const std::string& device, RealT p);
    void reactivePower(const std::string& device, RealT q);
    void shareReactivePower(const std::string& first, const std::string& second, RealT fraction);

    /// Evaluate a scalar equation on its declared variables. The indices also
    /// describe its structural Jacobian row.
    template <class Function, class... Indices>
    void equation(std::string name, Function evaluate, Indices... indices)
    {
      addEquation(std::move(name), {indices...}, [=](Values x)
                  { return evaluate(x[indices]...); });
    }

    Solution solve(RealT tolerance = 1e-10) const;

    /// Component assembly interface. Current is positive into the connected bus.
    IdxT     variable(const std::string& name, RealT guess);
    Terminal terminal(IdxT bus, const std::string& device, std::string_view ir, std::string_view ii);
    void     connectBuses(IdxT first, IdxT second);
    void     check(std::string name, std::function<bool(Values)> valid);
    void     setPowerTerminal(const std::string& device, Terminal terminal);

    RealT frequencyBase() const
    {
      return data_.freq_base;
    }

    RealT powerBase() const
    {
      return data_.va_base;
    }

  private:
    struct Bus
    {
      IdxT                             vr, vi;
      bool                             slack;
      std::vector<std::array<IdxT, 2>> currents;
      std::vector<IdxT>                neighbors;
    };

    struct Equation
    {
      std::string                  name;
      std::vector<IdxT>            variables;
      std::function<RealT(Values)> evaluate;
    };

    void addEquation(std::string name, std::vector<IdxT> variables, std::function<RealT(Values)> evaluate);
    void assemble(const DataT& data, std::set<IdxT> visible);
    void writeValues(DataT& data, Values values) const;
    void checkReferences(const std::vector<std::optional<RealT>>& fixed) const;

    DataT                                                            data_;
    std::vector<std::string>                                         names_;
    std::vector<RealT>                                               guesses_;
    std::vector<std::optional<RealT>>                                fixed_;
    std::map<IdxT, Bus>                                              buses_;
    std::map<std::string, std::map<std::string, IdxT, std::less<>>>  fields_;
    std::map<std::string, Terminal>                                  power_terminals_;
    std::set<IdxT>                                                   angle_references_;
    std::set<std::string>                                            equation_names_;
    std::vector<Equation>                                            equations_;
    std::vector<std::pair<std::string, std::function<bool(Values)>>> checks_;
  };
} // namespace GridKit::PhasorDynamics
