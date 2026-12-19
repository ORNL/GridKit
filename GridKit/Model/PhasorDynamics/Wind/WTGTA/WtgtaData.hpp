/**
 * @file WtgtaData.hpp
 * @brief Modeling data for WTGTA.
 */
#pragma once
#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      enum class WtgtaParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Turbine power base
        Ht,     ///< \f$H_\mathrm{t}\f$ Turbine inertia constant
        Hg,     ///< \f$H_\mathrm{g}\f$ Generator inertia constant
        Dshaft, ///< \f$D_\mathrm{shaft}\f$ Shaft damping coefficient
        Kshaft, ///< \f$K_\mathrm{shaft}\f$ Shaft stiffness per integrated speed difference
      };

      enum class WtgtaBuses : size_t
      {
      };

      enum class WtgtaSignalInputs : size_t
      {
        pe,    ///< Electrical power on system base
        pmech, ///< Mechanical power on system base
      };

      enum class WtgtaSignalOutputs : size_t
      {
        tspeed, ///< Turbine speed deviation
        speed,  ///< Generator speed deviation
      };

      enum class WtgtaMonitorableVariables : size_t
      {
        tspeed,     ///< Turbine speed deviation
        speed,      ///< Generator speed deviation
        shaftangle, ///< Shaft twist
        delta,      ///< Generator angle relative to initial speed
      };

      enum class WtgtaInitialValues : size_t
      {
        pe,     ///< Electrical power on system base
        pmech,  ///< Mechanical power on system base
        tspeed, ///< Turbine speed deviation
        speed,  ///< Generator speed deviation
      };

      template <typename real_type, typename index_type>
      using WtgtaData = ComponentData<real_type, index_type, WtgtaParameters, WtgtaBuses, WtgtaSignalInputs, WtgtaSignalOutputs, WtgtaMonitorableVariables, WtgtaInitialValues>;

      using WtgtaManifest = ComponentManifest<WtgtaParameters,
                                              WtgtaBuses,
                                              WtgtaSignalInputs,
                                              WtgtaSignalOutputs,
                                              WtgtaMonitorableVariables,
                                              WtgtaInitialValues>;

      inline constexpr WtgtaManifest WTGTA_MANIFEST{
          .class_name     = "Wtgta",
          .description    = "WTGTA represents the turbine and generator inertias of a Type 3 wind turbine.",
          .parameters     = {{
              {WtgtaParameters::mva, "MVA", "S^\\mathrm{base}", "Turbine power base"},
              {WtgtaParameters::Ht, "s", "H_\\mathrm{t}", "Turbine inertia constant"},
              {WtgtaParameters::Hg, "s", "H_\\mathrm{g}", "Generator inertia constant"},
              {WtgtaParameters::Dshaft, "p.u.", "D_\\mathrm{shaft}", "Shaft damping coefficient"},
              {WtgtaParameters::Kshaft, "p.u./s", "K_\\mathrm{shaft}", "Shaft stiffness per integrated speed difference"},
          }},
          .buses          = {},
          .inputs         = {{
              {WtgtaSignalInputs::pe, "Electrical power on system base"},
              {WtgtaSignalInputs::pmech, "Mechanical power on system base"},
          }},
          .outputs        = {{
              {WtgtaSignalOutputs::tspeed, "Turbine speed deviation"},
              {WtgtaSignalOutputs::speed, "Generator speed deviation"},
          }},
          .monitors       = {{
              {WtgtaMonitorableVariables::tspeed, "p.u.", "Turbine speed deviation"},
              {WtgtaMonitorableVariables::speed, "p.u.", "Generator speed deviation"},
              {WtgtaMonitorableVariables::shaftangle, "rad", "Shaft twist"},
              {WtgtaMonitorableVariables::delta, "rad", "Generator angle relative to initial speed"},
          }},
          .initial_values = {{
              {WtgtaInitialValues::pe, "p.u.", "Electrical power on system base"},
              {WtgtaInitialValues::pmech, "p.u.", "Mechanical power on system base"},
              {WtgtaInitialValues::tspeed, "p.u.", "Turbine speed deviation"},
              {WtgtaInitialValues::speed, "p.u.", "Generator speed deviation"},
          }},
      };
      static_assert(WTGTA_MANIFEST.complete());
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
