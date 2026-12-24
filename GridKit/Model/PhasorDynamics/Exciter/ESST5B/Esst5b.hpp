/**
 * @file Esst5b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESST5B exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST5B/Esst5bData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Esst5b`.
      enum class Esst5bInternalVariables : size_t
      {
        XE,  ///< \f$x_E\f$ Field-voltage state
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        X1,  ///< \f$x_1\f$ First regulator lead-lag state
        X2,  ///< \f$x_2\f$ Second regulator lead-lag state
        XU1, ///< \f$x_{U1}\f$ First under-excitation lead-lag state
        XU2, ///< \f$x_{U2}\f$ Second under-excitation lead-lag state
        XO1, ///< \f$x_{O1}\f$ First over-excitation lead-lag state
        XO2, ///< \f$x_{O2}\f$ Second over-excitation lead-lag state
        ER,  ///< \f$e_R\f$ Gated control error
        VR,  ///< \f$VREAL\f$ Regulator output
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Esst5b`.
      enum class Esst5bExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Esst5bCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE ST5B static excitation-system model with limiter-dependent lead-lag compensation.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esst5b : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Esst5bData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Esst5b, Esst5bData>;

        static constexpr auto XE  = static_cast<size_t>(Esst5bInternalVariables::XE);
        static constexpr auto VC  = static_cast<size_t>(Esst5bInternalVariables::VC);
        static constexpr auto X1  = static_cast<size_t>(Esst5bInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(Esst5bInternalVariables::X2);
        static constexpr auto XU1 = static_cast<size_t>(Esst5bInternalVariables::XU1);
        static constexpr auto XU2 = static_cast<size_t>(Esst5bInternalVariables::XU2);
        static constexpr auto XO1 = static_cast<size_t>(Esst5bInternalVariables::XO1);
        static constexpr auto XO2 = static_cast<size_t>(Esst5bInternalVariables::XO2);
        static constexpr auto ER  = static_cast<size_t>(Esst5bInternalVariables::ER);
        static constexpr auto VR  = static_cast<size_t>(Esst5bInternalVariables::VR);
        static constexpr auto EFD = static_cast<size_t>(Esst5bInternalVariables::EFD);

        static constexpr auto IFD   = static_cast<size_t>(Esst5bExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Esst5bExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Esst5bExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Esst5bExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Esst5bExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Esst5bExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Esst5bExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ESST5B_MANIFEST;

        explicit Esst5b(const ModelDataT& data);
        ~Esst5b() override;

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

        /// Smooth anti-windup derivative between moving limits.
        static __attribute__((always_inline)) inline ScalarT antiwindupMoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper);

        RealT efd_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Kr_{static_cast<RealT>(200.0)};
        RealT T1_{static_cast<RealT>(0.004)};
        RealT Kc_{static_cast<RealT>(0.004)};
        RealT Vrmax_{static_cast<RealT>(5.0)};
        RealT Vrmin_{static_cast<RealT>(-4.0)};
        RealT Tc1_{static_cast<RealT>(0.8)};
        RealT Tb1_{static_cast<RealT>(6.0)};
        RealT Tc2_{static_cast<RealT>(0.08)};
        RealT Tb2_{static_cast<RealT>(0.01)};
        RealT Toc1_{static_cast<RealT>(0.1)};
        RealT Tob1_{static_cast<RealT>(2.0)};
        RealT Toc2_{static_cast<RealT>(0.08)};
        RealT Tob2_{static_cast<RealT>(0.08)};
        RealT Tuc1_{static_cast<RealT>(2.0)};
        RealT Tub1_{static_cast<RealT>(10.0)};
        RealT Tuc2_{static_cast<RealT>(0.1)};
        RealT Tub2_{static_cast<RealT>(0.05)};

        /// Derived from the parameters and the initial operating point
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
