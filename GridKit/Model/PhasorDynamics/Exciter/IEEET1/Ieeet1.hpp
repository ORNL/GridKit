/**
 * @file   Ieeet1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 *
 * @brief Declaration of a IEEET1 Exciter Model.
 *
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET1/Ieeet1Data.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ieeet1`
      enum class Ieeet1InternalVariables : size_t
      {
        VTS,  ///< Sensed term voltage
        VR,   ///< Voltage regulation
        EFDP, ///< Efd (pre multiplication)
        VFX,  ///< Exciter feedback
        VTR,  ///< Terminal voltage error
        VF,   ///< Feedback voltage
        VE,   ///< Exciter control voltage
        KSAT, ///< \f$E_{\mathrm{fd}}'S(E_{\mathrm{fd}}')\f$ Scaled-quadratic saturation contribution
      };

      /// External variables of a `Ieeet1`
      enum class Ieeet1ExternalVariables : size_t
      {
        OMEGA, ///< Generator speed deviation
        VREAL, ///< Real bus voltage
        VIMAG, ///< Imaginary bus voltage
        VREF,  ///< Voltage reference
        VS,    ///< Stabilizer output signal
        VUEL,  ///< Under-excitation limiter signal
        VOEL,  ///< Over-excitation limiter signal
      };

      enum class Ieeet1CouplingTerms : size_t
      {
        EFD, ///< Efd
      };

      template <typename scalar_type, typename index_type>
      class Ieeet1 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::time_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::f_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;

      private:
        using ScalarT             = scalar_type;
        using IdxT                = index_type;
        using RealT               = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT          = typename Ieeet1Data<RealT, IdxT>::View;
        using SignalConnectorSetT = Signals::SignalConnectorSet<ScalarT, IdxT>;
        using SignalPortsT        = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT            = Model::VariableMonitor<Ieeet1, Ieeet1Data>;

        static constexpr auto VTS  = static_cast<size_t>(Ieeet1InternalVariables::VTS);
        static constexpr auto VR   = static_cast<size_t>(Ieeet1InternalVariables::VR);
        static constexpr auto EFDP = static_cast<size_t>(Ieeet1InternalVariables::EFDP);
        static constexpr auto VFX  = static_cast<size_t>(Ieeet1InternalVariables::VFX);
        static constexpr auto VTR  = static_cast<size_t>(Ieeet1InternalVariables::VTR);
        static constexpr auto VF   = static_cast<size_t>(Ieeet1InternalVariables::VF);
        static constexpr auto VE   = static_cast<size_t>(Ieeet1InternalVariables::VE);
        static constexpr auto KSAT = static_cast<size_t>(Ieeet1InternalVariables::KSAT);

        static constexpr auto OMEGA = static_cast<size_t>(Ieeet1ExternalVariables::OMEGA);
        static constexpr auto VREAL = static_cast<size_t>(Ieeet1ExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Ieeet1ExternalVariables::VIMAG);
        static constexpr auto VREF  = static_cast<size_t>(Ieeet1ExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Ieeet1ExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Ieeet1ExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Ieeet1ExternalVariables::VOEL);

        static constexpr auto EFD = static_cast<size_t>(Ieeet1CouplingTerms::EFD);

      public:
        static constexpr const auto& manifest = IEEET1_MANIFEST;

        explicit Ieeet1(const ModelDataT& data);

        BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
        {
          return bus_ports_;
        }

        const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
        {
          return bus_ports_;
        }

        ~Ieeet1();

        int  setGridKitComponentID(IdxT) override final;
        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setAbsoluteTolerance(RealT rel_tol) override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

        __attribute__((always_inline)) inline int evaluateCouplingResidual(
            const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

      private:
        static constexpr RealT TIME_CONSTANT_MINIMUM = static_cast<RealT>(1.0e-3);
        static void            logTimeConstantWarning();

        // Signal pointers
        BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;

        // Model Input parameters
        RealT Tr_{0.0};      ///< Time constant for voltage sensing
        RealT Ka_{50.0};     ///< Coefficient for voltage regulation
        RealT Ta_{0.04};     ///< Time constant for voltage regulation
        RealT Ke_{-0.06};    ///< Coefficient for excitation system
        RealT Te_{0.6};      ///< Time constant for excitation system
        RealT Kf_{0.09};     ///< Coefficient for feedback
        RealT Tf_{1.46};     ///< Time constant for feedback
        RealT Vrmin_{-1.0};  ///< LL to voltage regulation
        RealT Vrmax_{1.0};   ///< HH to voltage regulation
        RealT E1_{2.8};      ///< Saturation parameter
        RealT E2_{3.73};     ///< Saturation parameter
        RealT Se1_{0.04};    ///< Saturation parameter
        RealT Se2_{0.33};    ///< Saturation parameter
        RealT Ispdlim_{0.0}; ///< Speed limit flag indicator

        // Model Derived parameters
        RealT Ke_eff_{Ke_};

        // Saturation coefficients derived from E1, E2, Se1, and Se2.
        RealT SA_{0};
        RealT SB_{0};

        // Runtime connection masks keep the summing junction Enzyme sparse-solvable
        RealT uel_on_{0};
        RealT oel_on_{0};

        /// Component ports
        SignalPortsT ports_;

        /// Variable monitor
        std::unique_ptr<MonitorT> monitor_;

        // Parameter initialization function
        void initializeParameters(const ModelDataT& data);
        void setDerivedParameters();

        /// Associate variable getter functions with enum values
        void initializeMonitor();

        /// Device operating point on system base.
        RealT efd_{0};
        RealT speed_{0};
        RealT vs_{0};
        RealT vuel_{0};
        RealT voel_{0};
        RealT vref_{0};
      };

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
