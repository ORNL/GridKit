/**
 * @file Oel5c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the OEL5C limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL5C/Oel5cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Oel5c`.
      enum class Oel5cInternalVariables : size_t
      {
        IPU,  ///< \f$I_\mathrm{pu}\f$ Filtered field signal
        VFEF, ///< \f$V_\mathrm{FE,f}\f$ Filtered exciter field current
        XLL,  ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XPI,  ///< \f$x_\mathrm{PI}\f$ PI controller integral state
        XV,   ///< \f$x_\mathrm{V}\f$ Regulator integral state
        XT,   ///< \f$x_T\f$ Timer
        EI,   ///< \f$e_\mathrm{I}\f$ Field-current error
        VPI,  ///< \f$V_\mathrm{PI}\f$ Limited PI controller output
        VVFE, ///< \f$V_\mathrm{V}\f$ Limited regulator output
        VOEL, ///< \f$V_\mathrm{oel}\f$ Limiter output
      };

      /// External variables of a `Oel5c`.
      enum class Oel5cExternalVariables : size_t
      {
        IFD, ///< \f$I_\mathrm{fd}\f$ Machine field current
        EFD, ///< \f$E_\mathrm{fd}\f$ Machine field voltage
        VFE, ///< \f$V_\mathrm{FE}\f$ Exciter field-current signal
      };

      enum class Oel5cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE OEL5C takeover over-excitation limiter model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Oel5c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Oel5cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Oel5c, Oel5cData>;

        static constexpr auto IPU  = static_cast<size_t>(Oel5cInternalVariables::IPU);
        static constexpr auto VFEF = static_cast<size_t>(Oel5cInternalVariables::VFEF);
        static constexpr auto XLL  = static_cast<size_t>(Oel5cInternalVariables::XLL);
        static constexpr auto XPI  = static_cast<size_t>(Oel5cInternalVariables::XPI);
        static constexpr auto XV   = static_cast<size_t>(Oel5cInternalVariables::XV);
        static constexpr auto XT   = static_cast<size_t>(Oel5cInternalVariables::XT);
        static constexpr auto EI   = static_cast<size_t>(Oel5cInternalVariables::EI);
        static constexpr auto VPI  = static_cast<size_t>(Oel5cInternalVariables::VPI);
        static constexpr auto VVFE = static_cast<size_t>(Oel5cInternalVariables::VVFE);
        static constexpr auto VOEL = static_cast<size_t>(Oel5cInternalVariables::VOEL);

        static constexpr auto IFD = static_cast<size_t>(Oel5cExternalVariables::IFD);
        static constexpr auto EFD = static_cast<size_t>(Oel5cExternalVariables::EFD);
        static constexpr auto VFE = static_cast<size_t>(Oel5cExternalVariables::VFE);

      public:
        static constexpr const auto& manifest = OEL5C_MANIFEST;

        explicit Oel5c(const ModelDataT& data);
        ~Oel5c() override;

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

        RealT voel_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT efd_{ZERO<RealT>};
        RealT vfe_{ZERO<RealT>};
        IdxT  OELInput_{0};
        RealT IFDpu_{static_cast<RealT>(1.05)};
        RealT IFDlim_{static_cast<RealT>(5.0)};
        RealT VOELmax1_{static_cast<RealT>(6.0)};
        RealT Toel_{ONE<RealT>};
        RealT KIFDT_{ZERO<RealT>};
        RealT K_{ONE<RealT>};
        RealT TCoel_{ZERO<RealT>};
        RealT TBoel_{ZERO<RealT>};
        RealT IFDpulev_{static_cast<RealT>(0.95)};
        RealT TIFDlev_{ZERO<RealT>};
        RealT TFDref1_{static_cast<RealT>(1.4)};
        RealT TFDref2_{ONE<RealT>};
        RealT KPoel_{static_cast<RealT>(5.0)};
        RealT KIoel_{static_cast<RealT>(2.0)};
        RealT VOELmax_{static_cast<RealT>(10.0)};
        RealT VOELmin_{ZERO<RealT>};
        RealT KPvfe_{ONE<RealT>};
        RealT KIvfe_{ONE<RealT>};
        RealT VVFEmax_{static_cast<RealT>(10.0)};
        RealT VVFEmin_{ZERO<RealT>};
        RealT Kscale1_{static_cast<RealT>(0.37)};
        RealT TF1_{static_cast<RealT>(0.02)};
        RealT Kscale2_{static_cast<RealT>(0.2)};
        RealT TF2_{static_cast<RealT>(0.02)};
        RealT VFEref_{static_cast<RealT>(1.2)};
        IdxT  SW1_{1};
        RealT Ibias_{static_cast<RealT>(10.0)};
        IdxT  K1_{1};

        /// Derived from the parameters and the initial operating point
        RealT ifd_on_{ZERO<RealT>};
        RealT efd_on_{ZERO<RealT>};
        RealT vfe_on_{ZERO<RealT>};
        RealT sq_on_{ZERO<RealT>};
        RealT reg_on_{ZERO<RealT>};
        RealT kT_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
