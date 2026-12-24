/**
 * @file Exbbc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXBBC exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXBBC/ExbbcData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exbbc`.
      enum class ExbbcInternalVariables : size_t
      {
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XB,  ///< \f$x_B\f$ Regulator feedback state
        EV,  ///< \f$e_V\f$ Voltage error
        VR,  ///< \f$VREAL\f$ Regulator output
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Exbbc`.
      enum class ExbbcExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class ExbbcCouplingTerms : size_t
      {
      };

      /**
       * @brief Static transformer-fed excitation-system model with transient gain reduction in the regulator feedback.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exbbc : public Component<scalar_type, index_type>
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

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename ExbbcData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exbbc, ExbbcData>;

        static constexpr auto VC  = static_cast<size_t>(ExbbcInternalVariables::VC);
        static constexpr auto XLL = static_cast<size_t>(ExbbcInternalVariables::XLL);
        static constexpr auto XB  = static_cast<size_t>(ExbbcInternalVariables::XB);
        static constexpr auto EV  = static_cast<size_t>(ExbbcInternalVariables::EV);
        static constexpr auto VR  = static_cast<size_t>(ExbbcInternalVariables::VR);
        static constexpr auto EFD = static_cast<size_t>(ExbbcInternalVariables::EFD);

        static constexpr auto IFD   = static_cast<size_t>(ExbbcExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(ExbbcExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(ExbbcExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(ExbbcExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(ExbbcExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(ExbbcExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(ExbbcExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXBBC_MANIFEST;

        explicit Exbbc(const ModelDataT& data);
        ~Exbbc() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        BusPortsT& getBusPorts()
        {
          return bus_ports_;
        }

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

        RealT efd_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT Tf_{static_cast<RealT>(0.02)};
        RealT T1_{static_cast<RealT>(10.0)};
        RealT T2_{ONE<RealT>};
        RealT T3_{static_cast<RealT>(0.05)};
        RealT T4_{static_cast<RealT>(0.02)};
        RealT K_{static_cast<RealT>(200.0)};
        RealT Vrmin_{static_cast<RealT>(-5.0)};
        RealT Vrmax_{static_cast<RealT>(6.0)};
        RealT Eefmin_{static_cast<RealT>(-4.5)};
        RealT Eefmax_{static_cast<RealT>(5.5)};
        RealT Xe_{static_cast<RealT>(0.05)};
        IdxT  Sisig_{0};

        /// Derived from the parameters and the initial operating point
        RealT sig1_{ZERO<RealT>};
        RealT Kt_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
