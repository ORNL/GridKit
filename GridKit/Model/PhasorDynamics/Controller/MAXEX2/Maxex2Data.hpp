/**
 * @file Maxex2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the MAXEX2 limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the MAXEX2 limiter model.
      enum class Maxex2Parameters : size_t
      {
        EorIField,  ///< \f$s_I\f$ Limited quantity
        FieldRated, ///< \f$F^\mathrm{rate}\f$ Rated field voltage or current
        Field1,     ///< \f$F_1\f$ Field point 1
        Time1,      ///< \f$T_1\f$ Allowed time at point 1
        Field2,     ///< \f$F_2\f$ Field point 2
        Time2,      ///< \f$T_2\f$ Allowed time at point 2
        Field3,     ///< \f$F_3\f$ Field point 3
        Time3,      ///< \f$T_3\f$ Allowed time at point 3 and above
        FieldDes,   ///< \f$F^\mathrm{des}\f$ Desired field voltage or current
        Kmx,        ///< \f$K_\mathrm{mx}\f$ Integrator gain
        Vlow,       ///< \f$V^\mathrm{low}\f$ Minimum limiter output
      };

      /// Buses for the MAXEX2 limiter model.
      enum class Maxex2Buses : size_t
      {
      };

      /// Signal inputs for the MAXEX2 limiter model.
      enum class Maxex2SignalInputs : size_t
      {
        efd, ///< Optional machine field voltage signal ID
        ifd, ///< Optional machine field current signal ID
      };

      /// Signal outputs for the MAXEX2 limiter model.
      enum class Maxex2SignalOutputs : size_t
      {
        voel, ///< Required over-excitation limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Maxex2MonitorableVariables : size_t
      {
        voel,  ///< Limiter output
        timer, ///< Timer
      };

      /// Initial values for the MAXEX2 limiter model.
      enum class Maxex2InitialValues : size_t
      {
        voel, ///< Over-excitation limiter output
        efd,  ///< Machine field voltage
        ifd,  ///< Machine field current
      };

      /**
       * @brief Model data for MAXEX2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Maxex2
       */
      template <typename real_type, typename index_type>
      using Maxex2Data =
          ComponentData<real_type,
                        index_type,
                        Maxex2Parameters,
                        Maxex2Buses,
                        Maxex2SignalInputs,
                        Maxex2SignalOutputs,
                        Maxex2MonitorableVariables,
                        Maxex2InitialValues>;

      /// Type of the manifest of the MAXEX2 data
      using Maxex2Manifest = ComponentManifest<Maxex2Parameters,
                                               Maxex2Buses,
                                               Maxex2SignalInputs,
                                               Maxex2SignalOutputs,
                                               Maxex2MonitorableVariables,
                                               Maxex2InitialValues>;

      /// Units, symbols and descriptions of the MAXEX2 data
      inline constexpr Maxex2Manifest MAXEX2_MANIFEST{
          .class_name     = "Maxex2",
          .description    = "Over-excitation limiter model with an inverse-time characteristic",
          .parameters     = {{
              {Maxex2Parameters::EorIField, "boolean", "s_I", "Limited quantity"},
              {Maxex2Parameters::FieldRated, "p.u.", "F^\\mathrm{rate}", "Rated field voltage or current"},
              {Maxex2Parameters::Field1, "p.u.", "F_1", "Field point 1"},
              {Maxex2Parameters::Time1, "s", "T_1", "Allowed time at point 1"},
              {Maxex2Parameters::Field2, "p.u.", "F_2", "Field point 2"},
              {Maxex2Parameters::Time2, "s", "T_2", "Allowed time at point 2"},
              {Maxex2Parameters::Field3, "p.u.", "F_3", "Field point 3"},
              {Maxex2Parameters::Time3, "s", "T_3", "Allowed time at point 3 and above"},
              {Maxex2Parameters::FieldDes, "p.u.", "F^\\mathrm{des}", "Desired field voltage or current"},
              {Maxex2Parameters::Kmx, "p.u./s", "K_\\mathrm{mx}", "Integrator gain"},
              {Maxex2Parameters::Vlow, "p.u.", "V^\\mathrm{low}", "Minimum limiter output"},
          }},
          .buses          = {},
          .inputs         = {{
              {Maxex2SignalInputs::efd, "Machine field voltage"},
              {Maxex2SignalInputs::ifd, "Machine field current"},
          }},
          .outputs        = {{
              {Maxex2SignalOutputs::voel, "Over-excitation limiter output"},
          }},
          .monitors       = {{
              {Maxex2MonitorableVariables::voel, "p.u.", "Limiter output"},
              {Maxex2MonitorableVariables::timer, "p.u.", "Timer"},
          }},
          .initial_values = {{
              {Maxex2InitialValues::voel, "p.u.", "Over-excitation limiter output"},
              {Maxex2InitialValues::efd, "p.u.", "Machine field voltage"},
              {Maxex2InitialValues::ifd, "p.u.", "Machine field current"},
          }},
      };

      static_assert(MAXEX2_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
