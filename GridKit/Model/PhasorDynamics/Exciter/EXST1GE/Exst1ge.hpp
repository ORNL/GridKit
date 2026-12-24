/**
 * @file Exst1ge.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXST1GE exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST1GE/Exst1geData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exst1ge`.
      enum class Exst1geInternalVariables : size_t
      {
        VA,   ///< \f$V_A\f$ Voltage-regulator output
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XLL,  ///< \f$x_\mathrm{LL}\f$ First lead-lag state
        XF,   ///< \f$x_F\f$ Rate feedback state
        XLL1, ///< \f$x_\mathrm{LL1}\f$ Second lead-lag state
        VI,   ///< \f$VIMAG\f$ Limited voltage error
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Exst1ge`.
      enum class Exst1geExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Exst1geCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type ST1 potential-source static excitation-system model, PSLF form.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exst1ge : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Exst1geData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exst1ge, Exst1geData>;

        static constexpr auto VA   = static_cast<size_t>(Exst1geInternalVariables::VA);
        static constexpr auto VC   = static_cast<size_t>(Exst1geInternalVariables::VC);
        static constexpr auto XLL  = static_cast<size_t>(Exst1geInternalVariables::XLL);
        static constexpr auto XF   = static_cast<size_t>(Exst1geInternalVariables::XF);
        static constexpr auto XLL1 = static_cast<size_t>(Exst1geInternalVariables::XLL1);
        static constexpr auto VI   = static_cast<size_t>(Exst1geInternalVariables::VI);
        static constexpr auto EFD  = static_cast<size_t>(Exst1geInternalVariables::EFD);

        static constexpr auto IFD   = static_cast<size_t>(Exst1geExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Exst1geExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Exst1geExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Exst1geExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Exst1geExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Exst1geExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Exst1geExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXST1GE_MANIFEST;

        explicit Exst1ge(const ModelDataT& data);
        ~Exst1ge() override;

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
        RealT Tr_{static_cast<RealT>(0.01)};
        RealT ViMax_{static_cast<RealT>(0.2)};
        RealT ViMin_{static_cast<RealT>(-0.2)};
        RealT Tc_{ONE<RealT>};
        RealT Tb_{static_cast<RealT>(10.0)};
        RealT Ka_{static_cast<RealT>(200.0)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT Vrmax_{static_cast<RealT>(6.43)};
        RealT Vrmin_{static_cast<RealT>(-6.0)};
        RealT Kc_{static_cast<RealT>(0.038)};
        RealT Kf_{ZERO<RealT>};
        RealT Tf_{ONE<RealT>};
        RealT Tc1_{ONE<RealT>};
        RealT Tb1_{ONE<RealT>};
        RealT VaMax_{static_cast<RealT>(10.0)};
        RealT VaMin_{static_cast<RealT>(-10.0)};
        RealT Xe_{static_cast<RealT>(0.04)};
        RealT Ilr_{static_cast<RealT>(4.4)};
        RealT Klr_{static_cast<RealT>(4.54)};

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
