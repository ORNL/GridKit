/**
 * @file Wtgptb.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WTGPTB pitch-control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGPTB/WtgptbData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Wtgptb`.
      enum class WtgptbInternalVariables : size_t
      {
        THETA,    ///< \f$\theta\f$ Blade pitch angle
        XW,       ///< \f$x_\omega\f$ Pitch-control integrator
        XC,       ///< \f$x_c\f$ Pitch-compensation integrator
        EP,       ///< \f$e_P\f$ Power-order error (component base)
        EW,       ///< \f$e_\omega\f$ Speed error
        THETAREF, ///< \f$\theta_\mathrm{ref}\f$ Pitch command
      };

      /// External variables of a `Wtgptb`.
      enum class WtgptbExternalVariables : size_t
      {
        OMEGAT, ///< \f$\omega_t\f$ Turbine speed, absolute per unit
        WREF,   ///< \f$\omega_\mathrm{ref}\f$ Speed reference, absolute per unit
        PORD,   ///< \f$P_\mathrm{ord}\f$ Active-power order on system base
        PREF,   ///< \f$P_\mathrm{ref}\f$ Active-power reference on system base
      };

      enum class WtgptbCouplingTerms : size_t
      {
      };

      /**
       * @brief Wind-turbine pitch controller with speed control and power compensation.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wtgptb : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename WtgptbData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wtgptb, WtgptbData>;

        static constexpr auto THETA    = static_cast<size_t>(WtgptbInternalVariables::THETA);
        static constexpr auto XW       = static_cast<size_t>(WtgptbInternalVariables::XW);
        static constexpr auto XC       = static_cast<size_t>(WtgptbInternalVariables::XC);
        static constexpr auto EP       = static_cast<size_t>(WtgptbInternalVariables::EP);
        static constexpr auto EW       = static_cast<size_t>(WtgptbInternalVariables::EW);
        static constexpr auto THETAREF = static_cast<size_t>(WtgptbInternalVariables::THETAREF);

        static constexpr auto OMEGAT = static_cast<size_t>(WtgptbExternalVariables::OMEGAT);
        static constexpr auto WREF   = static_cast<size_t>(WtgptbExternalVariables::WREF);
        static constexpr auto PORD   = static_cast<size_t>(WtgptbExternalVariables::PORD);
        static constexpr auto PREF   = static_cast<size_t>(WtgptbExternalVariables::PREF);

      public:
        static constexpr const auto& manifest = WTGPTB_MANIFEST;

        explicit Wtgptb(const ModelDataT& data);
        ~Wtgptb() override;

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

        RealT theta_{ZERO<RealT>};
        RealT speedt_{ONE<RealT>};
        RealT wref_{ONE<RealT>};
        RealT pord_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT Tp_{static_cast<RealT>(0.3)};
        RealT Kpp_{static_cast<RealT>(150.0)};
        RealT Kip_{static_cast<RealT>(25.0)};
        RealT Kpc_{static_cast<RealT>(3.0)};
        RealT Kic_{static_cast<RealT>(30.0)};
        RealT ThetaMin_{ZERO<RealT>};
        RealT ThetaMax_{static_cast<RealT>(27.0)};
        RealT RThetaMin_{static_cast<RealT>(-10.0)};
        RealT RThetaMax_{static_cast<RealT>(10.0)};
        RealT Kcc_{ZERO<RealT>};
        RealT MVABase_{static_cast<RealT>(100.0)};
        RealT ThetaWMin_{ZERO<RealT>};
        RealT ThetaWMax_{static_cast<RealT>(27.0)};
        RealT ThetaCMin_{ZERO<RealT>};
        RealT ThetaCMax_{static_cast<RealT>(27.0)};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
