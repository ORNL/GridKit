/**
 * @file GasBusBase.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Interface that gas devices use to reach a gas bus.
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/Component.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Gas
    {
      inline constexpr double PASCALS_PER_MPA = 1.0e6;

      /// Model-supplied absolute tolerance for pressure [Pa].
      inline constexpr double PRESSURE_ABS_TOL_PA = 1.0e-3;

      /**
       * @brief Gas bus interface seen by connected devices.
       *
       * A gas bus owns the pressure that connected devices read and the
       * mass-flow balance that they add their mass flows to.
       */
      template <typename scalar_type, typename index_type>
      class GasBusBase : public Component<scalar_type, index_type>
      {
      public:
        using ScalarT = scalar_type;
        using IdxT    = index_type;
        using RealT   = typename Component<ScalarT, IdxT>::RealT;

        virtual ~GasBusBase() = default;

        /// Bus pressure [Pa]
        virtual ScalarT p() const = 0;

        /// Bus pressure derivative [Pa/s]
        ScalarT pressureDerivative() const
        {
          if (this->size_ == 0)
          {
            return ScalarT{0.0};
          }
          return PASCALS_PER_MPA * this->yp().getData()[0];
        }

        /// Mass-flow balance that connected devices add to [kg/s]
        virtual ScalarT& q() = 0;

        /// Set the prescribed mass injection [kg/s], positive into the bus.
        virtual int setInjection(RealT /* q */)
        {
          Log::error() << "Cannot prescribe injection at a fixed-pressure gas bus\n";
          return 1;
        }

        IdxT busID() const
        {
          return bus_id_;
        }

        int setGridKitComponentID(IdxT component_id) override
        {
          this->gridkit_component_id_ = component_id;
          return 0;
        }

      protected:
        IdxT bus_id_{0};
      };
    } // namespace Gas
  } // namespace PhasorDynamics
} // namespace GridKit
