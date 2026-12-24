/**
 * @file Wt2e1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT2E1 rotor-resistance control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT2E1/Wt2e1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Wt2e1`.
      enum class Wt2e1InternalVariables : size_t
      {
        XR,   ///< \f$x_R\f$ Resistance integrator
        SF,   ///< \f$\omega_\mathrm{f}\f$ Filtered speed deviation
        PF,   ///< \f$P_\mathrm{f}\f$ Filtered electrical power (component base)
        ERR,  ///< \f$e\f$ Power error (component base)
        REXT, ///< \f$R_\mathrm{ext}\f$ External rotor resistance (component base)
      };

      /// External variables of a `Wt2e1`.
      enum class Wt2e1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Generator speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
      };

      enum class Wt2e1CouplingTerms : size_t
      {
      };

      /**
       * @brief Rotor-resistance control model of a type 2 wind turbine.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt2e1 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Wt2e1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt2e1, Wt2e1Data>;

        static constexpr auto XR   = static_cast<size_t>(Wt2e1InternalVariables::XR);
        static constexpr auto SF   = static_cast<size_t>(Wt2e1InternalVariables::SF);
        static constexpr auto PF   = static_cast<size_t>(Wt2e1InternalVariables::PF);
        static constexpr auto ERR  = static_cast<size_t>(Wt2e1InternalVariables::ERR);
        static constexpr auto REXT = static_cast<size_t>(Wt2e1InternalVariables::REXT);

        static constexpr auto OMEGA = static_cast<size_t>(Wt2e1ExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(Wt2e1ExternalVariables::PELEC);

      public:
        static constexpr const auto& manifest = WT2E1_MANIFEST;

        explicit Wt2e1(const ModelDataT& data);
        ~Wt2e1() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        /// Power reference of the power-slip curve.
        __attribute__((always_inline)) inline ScalarT powerSlip(ScalarT slip) const;

        RealT rext_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tsp_{static_cast<RealT>(0.05)};
        RealT Tpe_{static_cast<RealT>(0.05)};
        RealT Ti_{ONE<RealT>};
        RealT Kp_{static_cast<RealT>(0.05)};
        RealT Rmax_{static_cast<RealT>(0.1)};
        RealT Rmin_{ZERO<RealT>};
        RealT Power_Ref_1_{ZERO<RealT>};
        RealT Power_Ref_2_{static_cast<RealT>(0.25)};
        RealT Power_Ref_3_{static_cast<RealT>(0.5)};
        RealT Power_Ref_4_{static_cast<RealT>(0.75)};
        RealT Power_Ref_5_{ONE<RealT>};
        RealT Slip_1_{ZERO<RealT>};
        RealT Slip_2_{static_cast<RealT>(0.005)};
        RealT Slip_3_{static_cast<RealT>(0.012)};
        RealT Slip_4_{static_cast<RealT>(0.025)};
        RealT Slip_5_{static_cast<RealT>(0.045)};

        /// Derived from the parameters and the initial operating point
        RealT dR_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
