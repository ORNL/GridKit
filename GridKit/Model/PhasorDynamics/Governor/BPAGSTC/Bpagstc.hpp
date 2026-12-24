/**
 * @file Bpagstc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAGSTC governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGSTC/BpagstcData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Bpagstc`.
      enum class BpagstcInternalVariables : size_t
      {
        PGV,   ///< \f$P_\mathrm{GV}\f$ Valve power (component base)
        XLL,   ///< \f$x_\mathrm{LL}\f$ Governor lead-lag state (component base)
        Y3,    ///< \f$y_3\f$ Steam chest power (component base)
        Y4,    ///< \f$y_4\f$ First reheater power (component base)
        Y5,    ///< \f$y_5\f$ Second reheater power (component base)
        Y6,    ///< \f$y_6\f$ Crossover power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Bpagstc`.
      enum class BpagstcExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class BpagstcCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type S steam governor with a tandem-compound double-reheat turbine.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpagstc : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpagstcData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpagstc, BpagstcData>;

        static constexpr auto PGV   = static_cast<size_t>(BpagstcInternalVariables::PGV);
        static constexpr auto XLL   = static_cast<size_t>(BpagstcInternalVariables::XLL);
        static constexpr auto Y3    = static_cast<size_t>(BpagstcInternalVariables::Y3);
        static constexpr auto Y4    = static_cast<size_t>(BpagstcInternalVariables::Y4);
        static constexpr auto Y5    = static_cast<size_t>(BpagstcInternalVariables::Y5);
        static constexpr auto Y6    = static_cast<size_t>(BpagstcInternalVariables::Y6);
        static constexpr auto PMECH = static_cast<size_t>(BpagstcInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(BpagstcExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(BpagstcExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(BpagstcExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = BPAGSTC_MANIFEST;

        explicit Bpagstc(const ModelDataT& data);
        ~Bpagstc() override;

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
        RealT K1_{static_cast<RealT>(20.0)};
        RealT T1_{static_cast<RealT>(0.2)};
        RealT T2_{ZERO<RealT>};
        RealT T3_{static_cast<RealT>(0.1)};
        RealT Pup_{static_cast<RealT>(0.1)};
        RealT Pdown_{static_cast<RealT>(-0.2)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT Tch_{static_cast<RealT>(0.3)};
        RealT Fvhp_{static_cast<RealT>(0.22)};
        RealT Trh1_{static_cast<RealT>(8.0)};
        RealT Fhp_{static_cast<RealT>(0.22)};
        RealT Trh2_{static_cast<RealT>(8.0)};
        RealT Fip_{static_cast<RealT>(0.3)};
        RealT Tco_{static_cast<RealT>(0.4)};
        RealT Flp_{static_cast<RealT>(0.26)};

        /// Derived from the parameters and the initial operating point
        RealT ftotal_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
