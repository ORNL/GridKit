/**
 * @file Bpagwtw.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAGWTW governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGWTW/BpagwtwData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Bpagwtw`.
      enum class BpagwtwInternalVariables : size_t
      {
        XT,    ///< \f$x_T\f$ Penstock state (component base)
        X1,    ///< \f$x_1\f$ First droop lag state (component base)
        X2,    ///< \f$x_2\f$ Second droop lag state (component base)
        PGV,   ///< \f$P_\mathrm{GV}\f$ Limited gate power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Bpagwtw`.
      enum class BpagwtwExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class BpagwtwCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type W hydro governor with a type W linear penstock turbine.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpagwtw : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpagwtwData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpagwtw, BpagwtwData>;

        static constexpr auto XT    = static_cast<size_t>(BpagwtwInternalVariables::XT);
        static constexpr auto X1    = static_cast<size_t>(BpagwtwInternalVariables::X1);
        static constexpr auto X2    = static_cast<size_t>(BpagwtwInternalVariables::X2);
        static constexpr auto PGV   = static_cast<size_t>(BpagwtwInternalVariables::PGV);
        static constexpr auto PMECH = static_cast<size_t>(BpagwtwInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(BpagwtwExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(BpagwtwExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(BpagwtwExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = BPAGWTW_MANIFEST;

        explicit Bpagwtw(const ModelDataT& data);
        ~Bpagwtw() override;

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

        RealT pmech_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT K_{static_cast<RealT>(20.0)};
        RealT T1_{static_cast<RealT>(30.0)};
        RealT T2_{static_cast<RealT>(5.0)};
        RealT T3_{static_cast<RealT>(0.5)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT Tw_{ONE<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
