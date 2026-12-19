/**
 * @file WtgtbData.hpp
 * @brief Modeling data for WTGTB.
 */
#pragma once
#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      enum class WtgtbParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Turbine power base
        Ht,     ///< \f$H_\mathrm{t}\f$ Turbine inertia constant
        Hg,     ///< \f$H_\mathrm{g}\f$ Generator inertia constant
        Dshaft, ///< \f$D_\mathrm{shaft}\f$ Shaft damping coefficient
        Kshaft, ///< \f$K_\mathrm{shaft}\f$ Shaft stiffness per integrated speed difference
        Tp,     ///< \f$T_\mathrm{p}\f$ Electrical-power filter time constant
      };

      enum class WtgtbBuses : size_t
      {
      };

      enum class WtgtbSignalInputs : size_t
      {
        pe, ///< Electrical power on system base
      };

      enum class WtgtbSignalOutputs : size_t
      {
        tspeed, ///< Turbine speed deviation
        speed,  ///< Generator speed deviation
      };

      enum class WtgtbMonitorableVariables : size_t
      {
        tspeed,     ///< Turbine speed deviation
        speed,      ///< Generator speed deviation
        shaftangle, ///< Shaft twist
        pmech,      ///< Filtered electrical power
      };

      enum class WtgtbInitialValues : size_t
      {
        pe,     ///< Electrical power on system base
        tspeed, ///< Turbine speed deviation
        speed,  ///< Generator speed deviation
      };

      template <typename real_type, typename index_type>
      using WtgtbData = ComponentData<real_type, index_type, WtgtbParameters, WtgtbBuses, WtgtbSignalInputs, WtgtbSignalOutputs, WtgtbMonitorableVariables, WtgtbInitialValues>;

      using WtgtbManifest = ComponentManifest<WtgtbParameters,
                                              WtgtbBuses,
                                              WtgtbSignalInputs,
                                              WtgtbSignalOutputs,
                                              WtgtbMonitorableVariables,
                                              WtgtbInitialValues>;

      inline constexpr WtgtbManifest WTGTB_MANIFEST{
          .class_name     = "Wtgtb",
          .description    = "WTGTB emulates the Type 4 drivetrain using filtered electrical power.",
          .parameters     = {{
              {WtgtbParameters::mva, "MVA", "S^\\mathrm{base}", "Turbine power base"},
              {WtgtbParameters::Ht, "s", "H_\\mathrm{t}", "Turbine inertia constant"},
              {WtgtbParameters::Hg, "s", "H_\\mathrm{g}", "Generator inertia constant"},
              {WtgtbParameters::Dshaft, "p.u.", "D_\\mathrm{shaft}", "Shaft damping coefficient"},
              {WtgtbParameters::Kshaft, "p.u./s", "K_\\mathrm{shaft}", "Shaft stiffness per integrated speed difference"},
              {WtgtbParameters::Tp, "s", "T_\\mathrm{p}", "Electrical-power filter time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {WtgtbSignalInputs::pe, "Electrical power on system base"},
          }},
          .outputs        = {{
              {WtgtbSignalOutputs::tspeed, "Turbine speed deviation"},
              {WtgtbSignalOutputs::speed, "Generator speed deviation"},
          }},
          .monitors       = {{
              {WtgtbMonitorableVariables::tspeed, "p.u.", "Turbine speed deviation"},
              {WtgtbMonitorableVariables::speed, "p.u.", "Generator speed deviation"},
              {WtgtbMonitorableVariables::shaftangle, "rad", "Shaft twist"},
              {WtgtbMonitorableVariables::pmech, "p.u.", "Filtered electrical power"},
          }},
          .initial_values = {{
              {WtgtbInitialValues::pe, "p.u.", "Electrical power on system base"},
              {WtgtbInitialValues::tspeed, "p.u.", "Turbine speed deviation"},
              {WtgtbInitialValues::speed, "p.u.", "Generator speed deviation"},
          }},
      };
      static_assert(WTGTB_MANIFEST.complete());
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
