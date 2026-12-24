/**
 * @file Wtgtrqa.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WTGTRQA torque-control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGTRQA/WtgtrqaData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Wtgtrqa`.
      enum class WtgtrqaInternalVariables : size_t
      {
        WREF, ///< \f$\omega_\mathrm{ref}\f$ Speed reference
        PF,   ///< \f$P_\mathrm{f}\f$ Filtered electrical power (component base)
        XT,   ///< \f$x_T\f$ Torque integrator (component base)
        ERR,  ///< \f$e\f$ Controller error
        TE,   ///< \f$T_\mathrm{e}\f$ Torque command (component base)
        PREF, ///< \f$P^\mathrm{ref}\f$ Active-power reference (system base)
      };

      /// External variables of a `Wtgtrqa`.
      enum class WtgtrqaExternalVariables : size_t
      {
        PELEC,  ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        OMEGAG, ///< \f$\omega_g\f$ Generator speed, absolute per unit
        PREF0,  ///< \f$P_\mathrm{ref0}\f$ Active-power reference of the turbine on system base
        SDIP,   ///< \f$s_\mathrm{dip}\f$ Voltage-dip gate
      };

      enum class WtgtrqaCouplingTerms : size_t
      {
      };

      /**
       * @brief Wind-turbine torque controller with a power-dependent speed reference.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wtgtrqa : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename WtgtrqaData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wtgtrqa, WtgtrqaData>;

        static constexpr auto WREF = static_cast<size_t>(WtgtrqaInternalVariables::WREF);
        static constexpr auto PF   = static_cast<size_t>(WtgtrqaInternalVariables::PF);
        static constexpr auto XT   = static_cast<size_t>(WtgtrqaInternalVariables::XT);
        static constexpr auto ERR  = static_cast<size_t>(WtgtrqaInternalVariables::ERR);
        static constexpr auto TE   = static_cast<size_t>(WtgtrqaInternalVariables::TE);
        static constexpr auto PREF = static_cast<size_t>(WtgtrqaInternalVariables::PREF);

        static constexpr auto PELEC  = static_cast<size_t>(WtgtrqaExternalVariables::PELEC);
        static constexpr auto OMEGAG = static_cast<size_t>(WtgtrqaExternalVariables::OMEGAG);
        static constexpr auto PREF0  = static_cast<size_t>(WtgtrqaExternalVariables::PREF0);
        static constexpr auto SDIP   = static_cast<size_t>(WtgtrqaExternalVariables::SDIP);

      public:
        static constexpr const auto& manifest = WTGTRQA_MANIFEST;

        explicit Wtgtrqa(const ModelDataT& data);
        ~Wtgtrqa() override;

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

        /// Speed reference of the power lookup table.
        __attribute__((always_inline)) inline ScalarT speedCurve(ScalarT power) const;

        RealT pref_{ZERO<RealT>};
        RealT wref_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT speedg_{ONE<RealT>};
        RealT pref0_{ZERO<RealT>};
        RealT sdip_{ONE<RealT>};
        IdxT  Flag_{0};
        RealT Kip_{static_cast<RealT>(0.6)};
        RealT Kpp_{static_cast<RealT>(3.0)};
        RealT Tp_{static_cast<RealT>(0.05)};
        RealT Twref_{static_cast<RealT>(60.0)};
        RealT Temax_{static_cast<RealT>(1.2)};
        RealT Temin_{ZERO<RealT>};
        RealT P1_{static_cast<RealT>(0.2)};
        RealT Speed1_{static_cast<RealT>(0.58)};
        RealT P2_{static_cast<RealT>(0.4)};
        RealT Speed2_{static_cast<RealT>(0.72)};
        RealT P3_{static_cast<RealT>(0.6)};
        RealT Speed3_{static_cast<RealT>(0.86)};
        RealT P4_{static_cast<RealT>(0.8)};
        RealT Speed4_{ONE<RealT>};
        RealT MVABase_{static_cast<RealT>(100.0)};

        /// Derived from the parameters and the initial operating point
        RealT power_on_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
