/**
 * @file Tgov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @author Wiktoria Zielinska (zielinskawa@ORNL.gov)
 * @brief Declaration of the TGOV1 turbine-governor model.
 *
 */

#pragma once

#include <cmath>
#include <cstring>
#include <limits>
#include <optional>
#include <type_traits>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/IeeestData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Tgov1`
      enum class Tgov1InternalVariables : size_t
      {
        PTX, ///< \f$P_t\f$ Turbine-block output
        PV,  ///< \f$P_v\f$ Valve position
        PM,  ///< \f$P_m\f$ Mechanical-power output
      };

      /// External variables of a `Tgov1`
      enum class Tgov1ExternalVariables : size_t
      {
        DELTAOMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,       ///< \f$P_\mathrm{ref}\f$ Governor reference on system base
      };

      template <typename scalar_type, typename index_type>
      class Tgov1 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::time_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::va_system_base_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::allocated_;

      private:
        using ScalarT        = scalar_type;
        using IdxT           = index_type;
        using RealT          = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT     = Tgov1Data<RealT, IdxT>;
        using SignalNodeSetT = SignalNodeSet<ScalarT, IdxT>;
        using SignalNodeT    = SignalNodeSetT::SignalNodeT;
        using SignalPortsT   = SignalPorts<ScalarT, ModelDataT>;

      public:
        Tgov1(const ModelDataT& data);
        ~Tgov1() = default;

        int setGridKitComponentID(IdxT) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT) override final;
        int evaluateResidual() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        // Still to be implemented
        int evaluateJacobian() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

      public:
        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT*, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

      private:
        // Input parameters
        RealT Trate_{static_cast<RealT>(100.0)};
        RealT R_{static_cast<RealT>(0.05)};
        RealT Pvmin_{ZERO<RealT>};
        RealT Pvmax_{ONE<RealT>};
        RealT T1_{static_cast<RealT>(0.5)};
        RealT T2_{static_cast<RealT>(2.5)};
        RealT T3_{static_cast<RealT>(7.5)};
        RealT Dt_{ZERO<RealT>};

        // Input States (which can be parameters)
        ScalarT pref_set_{0}; ///< Governor reference on system base

        // Optional initial values from the state
        std::optional<RealT> pmech_init_;
        std::optional<RealT> pref_init_;

        /// Last value this governor placed in its pmech output; unseededPmech() when undetermined
        RealT pmech_seed_{unseededPmech()};

        /// Whether the last initialization took pmech from a connected machine
        bool pmech_from_machine_{false};

        // Component ports
        SignalPortsT ports_;

        // Parameter initialization function
        void initializeParameters(const ModelDataT& data);
        void setDerivedParams();

        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        /// Relative tolerance for agreement between redundant initial values
        static constexpr RealT INITIAL_VALUE_TOLERANCE = static_cast<RealT>(1.0e-8);
        static bool            agrees(RealT a, RealT b);

        /// NaN with a distinctive payload, so a NaN a machine writes differs bitwise
        static RealT unseededPmech()
        {
          if constexpr (std::is_same_v<RealT, float>)
          {
            return std::nanf("4660");
          }
          else if constexpr (std::is_same_v<RealT, long double>)
          {
            return std::nanl("4660");
          }
          else
          {
            return static_cast<RealT>(std::nan("4660"));
          }
        }

        /// Bitwise equality, so NaN payloads and signed zeros are distinguished
        static bool sameBits(RealT a, RealT b)
        {
          return std::memcmp(&a, &b, sizeof(RealT)) == 0;
        }

        std::optional<RealT> machineSeededPmech();

        bool hasStateInitialValues() const
        {
          return pmech_init_.has_value() || pref_init_.has_value();
        }
      };

    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
