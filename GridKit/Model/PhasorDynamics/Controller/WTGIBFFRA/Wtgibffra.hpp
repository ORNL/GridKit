/**
 * @file Wtgibffra.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WTGIBFFRA controller model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGIBFFRA/WtgibffraData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Wtgibffra`.
      enum class WtgibffraInternalVariables : size_t
      {
        FFILT, ///< \f$f_\mathrm{f}\f$ Filtered frequency
        XT,    ///< \f$x_T\f$ Time since the start of the event
        S,     ///< \f$s\f$ Event flag
      };

      /// External variables of a `Wtgibffra`.
      enum class WtgibffraExternalVariables : size_t
      {
        FREQ,  ///< \f$f\f$ Bus frequency, absolute per unit
        PELEC, ///< \f$P_\mathrm{e}\f$ Generator electrical power on system base
      };

      /// Coupling terms of a `Wtgibffra`.
      enum class WtgibffraCouplingTerms : size_t
      {
        PAUX, ///< \f$P^\mathrm{aux}\f$ Auxiliary power output
      };

      /**
       * @brief WTGIBFFRA is the WECC inertial-based fast-frequency response WTGIBFFR_A of wind turbines.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wtgibffra : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename WtgibffraData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wtgibffra, WtgibffraData>;

        static constexpr auto FFILT = static_cast<size_t>(WtgibffraInternalVariables::FFILT);
        static constexpr auto XT    = static_cast<size_t>(WtgibffraInternalVariables::XT);
        static constexpr auto S     = static_cast<size_t>(WtgibffraInternalVariables::S);

        static constexpr auto FREQ  = static_cast<size_t>(WtgibffraExternalVariables::FREQ);
        static constexpr auto PELEC = static_cast<size_t>(WtgibffraExternalVariables::PELEC);

        static constexpr auto PAUX = static_cast<size_t>(WtgibffraCouplingTerms::PAUX);

        static constexpr size_t SETS = 6;

      public:
        static constexpr const auto& manifest = WTGIBFFRA_MANIFEST;

        explicit Wtgibffra(const ModelDataT& data);
        ~Wtgibffra() override;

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

        __attribute__((always_inline)) inline int evaluateCouplingResidual(const ScalarT* y, ScalarT* h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        __attribute__((always_inline)) inline ScalarT profile(ScalarT xt) const;

        RealT                   paux_{ZERO<RealT>};
        RealT                   freq_{ONE<RealT>};
        RealT                   pelec_{ZERO<RealT>};
        RealT                   mvab_{static_cast<RealT>(100.0)};
        RealT                   db_{static_cast<RealT>(0.0017)};
        std::array<RealT, SETS> p_{0.3, 0.5, 0.6, 0.7, 0.8, 0.9};
        std::array<RealT, SETS> dP_{0.06, 0.06, 0.06, 0.06, 0.06, 0.06};
        std::array<RealT, SETS> dPmin_{0.05, 0.05, 0.04, 0.02, 0.02, 0.02};
        std::array<RealT, SETS> Trise_{0.2, 0.2, 0.2, 0.2, 0.2, 0.2};
        std::array<RealT, SETS> Tpeak_{2.0, 2.0, 2.0, 2.0, 2.0, 2.0};
        std::array<RealT, SETS> Tfall_{0.5, 0.5, 0.5, 0.5, 0.5, 0.5};
        std::array<RealT, SETS> Trec_{};
        RealT                   Tflt_{static_cast<RealT>(0.05)};
        RealT                   Tlapse_{static_cast<RealT>(120.0)};

        /// Derived from the parameters and the initial operating point
        RealT                   s_lapse_{ZERO<RealT>};
        RealT                   s_power_{ZERO<RealT>};
        RealT                   P0_{ZERO<RealT>};
        size_t                  set_{0};
        std::array<RealT, SETS> t1_{};
        std::array<RealT, SETS> t2_{};
        std::array<RealT, SETS> t3_{};
        std::array<RealT, SETS> t4_{};
        std::array<RealT, SETS> t5_{};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
