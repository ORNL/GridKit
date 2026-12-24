/**
 * @file Wndtrb.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WNDTRB governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WNDTRB/WndtrbData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Wndtrb`.
      enum class WndtrbInternalVariables : size_t
      {
        XR,    ///< \f$x_R\f$ Speed regulator state
        THETA, ///< \f$\theta\f$ Blade angle
        FP,    ///< \f$f_\theta\f$ Blade pitch factor
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Wndtrb`.
      enum class WndtrbExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Rotor speed deviation
        WREF,  ///< \f$\omega_\mathrm{ref}\f$ Speed reference, deviation from synchronous speed
      };

      enum class WndtrbCouplingTerms : size_t
      {
      };

      /**
       * @brief Wind-turbine blade-pitch governor.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wndtrb : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename WndtrbData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wndtrb, WndtrbData>;

        static constexpr auto XR    = static_cast<size_t>(WndtrbInternalVariables::XR);
        static constexpr auto THETA = static_cast<size_t>(WndtrbInternalVariables::THETA);
        static constexpr auto FP    = static_cast<size_t>(WndtrbInternalVariables::FP);
        static constexpr auto PMECH = static_cast<size_t>(WndtrbInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(WndtrbExternalVariables::OMEGA);
        static constexpr auto WREF  = static_cast<size_t>(WndtrbExternalVariables::WREF);

      public:
        static constexpr const auto& manifest = WNDTRB_MANIFEST;

        explicit Wndtrb(const ModelDataT& data);
        ~Wndtrb() override;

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
        RealT wref_{ZERO<RealT>};
        RealT Ta_{static_cast<RealT>(0.1)};
        RealT Kp_{static_cast<RealT>(100.0)};
        RealT T1_{static_cast<RealT>(5.0)};
        RealT T2_{ONE<RealT>};
        RealT BPRmx_{static_cast<RealT>(10.0)};
        RealT Pwo_{ONE<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
