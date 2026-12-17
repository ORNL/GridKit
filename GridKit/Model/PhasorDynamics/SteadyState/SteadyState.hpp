#pragma once

#include <memory>
#include <string_view>

#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>

namespace GridKit::PhasorDynamics
{
  /// Solve a specified operating point in system-base boundary coordinates.
  class SteadyState
  {
  public:
    using IdxT  = size_t;
    using RealT = double;
    using DataT = SystemModelData<RealT, IdxT>;

    struct Solution
    {
      DataT              data;
      std::vector<RealT> values; ///< Indexed by bus() and field().
    };

    explicit SteadyState(const DataT& data);
    ~SteadyState();

    IdxT bus(IdxT number, BusInitialValues key) const;
    IdxT field(const std::string& device, std::string_view name) const;

    template <Utilities::SizedEnum Enum>
    IdxT field(const std::string& device, Enum key) const
    {
      return field(device, Utilities::enum_name(key));
    }

    void fix(IdxT variable, RealT value);
    /// Solve for a disconnected branch tap or phase using the study constraints.
    void free(IdxT variable);
    void guess(IdxT variable, RealT value);
    void voltageMagnitude(IdxT bus, RealT magnitude);
    void voltageAngle(IdxT bus, RealT radians);
    void activePower(const std::string& device, RealT p);
    void reactivePower(const std::string& device, RealT q);

    /// Return a complete state only after successful dynamic initialization.
    Solution solve(RealT tolerance = 1e-11) const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
  };
} // namespace GridKit::PhasorDynamics
