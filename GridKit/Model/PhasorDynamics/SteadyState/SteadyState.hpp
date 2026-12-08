#pragma once

#include <array>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <vector>

#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>

namespace GridKit::PhasorDynamics
{
  enum class Specification;
  class SteadyStateLayout;
  struct SteadyStateBlock;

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

    ~SteadyState();

    IdxT bus(IdxT number, BusInitialValues key) const;
    IdxT field(const std::string& device, std::string_view name) const;

    template <Utilities::SizedEnum Enum>
    IdxT field(const std::string& device, Enum port) const
    {
      return field(device, Utilities::enum_name(port));
    }

    void fix(IdxT variable, RealT value);

    void guess(IdxT variable, RealT value)
    {
      guesses_.at(variable) = value;
    }

    void voltageMagnitude(IdxT bus, RealT magnitude);
    void voltageAngle(IdxT bus, RealT radians);
    void activePower(const std::string& device, RealT p);
    void reactivePower(const std::string& device, RealT q);
    void shareReactivePower(const std::string& first, const std::string& second, RealT fraction);

    Solution solve(RealT tolerance = 1e-10) const;

  private:
    friend class SteadyStateLayout;
    struct Assembly;

    IdxT     variable(const std::string& name, RealT guess);
    Terminal terminal(IdxT bus, const std::string& device, std::string_view ir, std::string_view ii);
    void     connectBuses(IdxT first, IdxT second);

    void specification(std::string name, Specification kind, std::vector<IdxT> variables, RealT value = 0.0, RealT second = 0.0);

    struct Bus
    {
      IdxT                                              vr, vi;
      bool                                              slack;
      std::optional<std::array<std::optional<IdxT>, 2>> current_outputs;
      std::vector<std::array<IdxT, 2>>                  currents;
      std::vector<IdxT>                                 neighbors;
    };

    void writeValues(DataT& data, Values values) const;
    void checkReferences(const std::vector<std::optional<RealT>>& fixed) const;

    DataT                                                           data_;
    std::vector<std::string>                                        names_;
    std::vector<RealT>                                              guesses_;
    std::vector<std::optional<RealT>>                               fixed_;
    std::map<IdxT, Bus>                                             buses_;
    std::map<std::string, std::map<std::string, IdxT, std::less<>>> fields_;
    std::map<std::string, Terminal>                                 power_terminals_;
    std::set<IdxT>                                                  angle_references_;
    std::set<std::string>                                           equation_names_;
    std::unique_ptr<SystemModel<RealT, IdxT>>                       system_;
    std::vector<std::unique_ptr<SteadyStateBlock>>                  blocks_;
  };
} // namespace GridKit::PhasorDynamics
